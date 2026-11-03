"""
Greenlist size factors using the median-of-ratios method.

For each region i and sample j with counts k_ij:
    reference_i = geometric mean of k_ij over samples (regions with a zero are skipped)
    size_factor_j = median_i( k_ij / reference_i )
This is exactly DESeq2::estimateSizeFactorsForMatrix (Anders & Huber, 2010), as used
in de Mello et al. (2024). Tracks are then multiplied by scale_factor = 1 / size_factor.
"""

import math
import statistics
import sys

sample_names = list(snakemake.params.samples)
count_files = list(snakemake.input.counts)
log = open(snakemake.log[0], "w")

# Read one count file per sample: region<TAB>count
regions, columns = None, []
for path in count_files:
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    these_regions = [r[0] for r in rows]
    if regions is None:
        regions = these_regions
    elif these_regions != regions:
        sys.exit(f"Region order differs in {path}")
    columns.append([int(r[1]) for r in rows])

# Count matrix (kept as an output for transparency)
with open(snakemake.output.matrix, "w") as out:
    out.write("region\t" + "\t".join(sample_names) + "\n")
    for i, region in enumerate(regions):
        out.write(region + "\t" + "\t".join(str(col[i]) for col in columns) + "\n")

totals = [sum(col) for col in columns]
for name, total in zip(sample_names, totals):
    print(f"{name}: {total} fragments in greenlist regions", file=log)
    if total == 0:
        sys.exit(
            f"Sample {name} has no fragment in greenlist regions: normalization is impossible. "
            "Check chromosome naming and sequencing depth."
        )

usable = [i for i in range(len(regions)) if all(col[i] > 0 for col in columns)]
print(f"{len(usable)}/{len(regions)} regions have non-zero counts in every sample", file=log)
if not usable:
    sys.exit("Every greenlist region has a zero count in at least one sample.")
if len(usable) < 20:
    print("WARNING: fewer than 20 usable regions, size factors may be unstable", file=log)

log_ref = [sum(math.log(col[i]) for col in columns) / len(columns) for i in usable]
size_factors = [
    math.exp(statistics.median(math.log(col[i]) - lr for i, lr in zip(usable, log_ref)))
    for col in columns
]

with open(snakemake.output.factors, "w") as out:
    out.write("sample\tnorm_group\tgreenlist_fragments\tsize_factor\tscale_factor\n")
    for name, total, sf in zip(sample_names, totals, size_factors):
        out.write(f"{name}\t{snakemake.wildcards.group}\t{total}\t{sf:.6f}\t{1 / sf:.6f}\n")
        print(f"{name}: size factor {sf:.4f}, scale factor {1 / sf:.4f}", file=log)
