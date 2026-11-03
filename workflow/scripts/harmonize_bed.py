"""
Rename the chromosomes of a BED file so they match the alignment.

Handles the usual UCSC <-> Ensembl differences ('chr1' <-> '1', 'chrM' <-> 'MT').
Regions on chromosomes absent from the alignment are dropped. The rule fails if
fewer than half of the regions can be matched: this almost always means the BED
and the genome are from different assemblies, and continuing would silently
produce zero counts.
"""

import sys

bed_path = snakemake.input.bed
sizes_path = snakemake.input.sizes
out_path = snakemake.output[0]
log = open(snakemake.log[0], "w")

with open(sizes_path) as fh:
    target = {line.split("\t")[0] for line in fh if line.strip()}

MITO = {"chrM", "chrMT", "M", "MT"}


def candidates(chrom):
    yield chrom
    if chrom.startswith("chr"):
        yield chrom[3:]
    else:
        yield "chr" + chrom
    if chrom in MITO:
        yield from MITO


kept, dropped = 0, {}
with open(bed_path) as fin, open(out_path, "w") as fout:
    for line in fin:
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        fields = line.rstrip("\n").split("\t")
        match = next((c for c in candidates(fields[0]) if c in target), None)
        if match is None:
            dropped[fields[0]] = dropped.get(fields[0], 0) + 1
            continue
        fields[0] = match
        fout.write("\t".join(fields) + "\n")
        kept += 1

total = kept + sum(dropped.values())
print(f"{bed_path}: kept {kept}/{total} regions", file=log)
if dropped:
    print(f"Dropped (chromosome not in alignment): {dropped}", file=log)

if total == 0 or kept / total < 0.5:
    sys.exit(
        f"Only {kept}/{total} regions of {bed_path} match the alignment chromosomes. "
        "Check that the BED file and the genome use the same assembly."
    )
