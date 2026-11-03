"""
Generate a tiny synthetic CUT&RUN dataset for continuous integration.

- Genome: two 150 kb chromosomes with Ensembl names ('1', '2').
- Greenlist: 40 regions written with UCSC names ('chr1'), to exercise the
  chromosome-name harmonization.
- Samples: 5 paired-end libraries in two normalization groups. Group A has an
  IgG control, group B uses SEACR's numeric threshold. Libraries differ in
  depth and FA has half the peak signal of CTL, so greenlist normalization
  should bring CTL and FA background to the same level while preserving the
  peak difference.

Run from the repository root:  python .test/make_test_data.py
"""

import gzip
import random
from pathlib import Path

rng = random.Random(42)
OUT = Path(__file__).parent / "data"
OUT.mkdir(parents=True, exist_ok=True)

CHROMS = {"1": 150_000, "2": 150_000}
READ_LEN = 50
ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
COMP = str.maketrans("ACGT", "TGCA")

genome = {c: "".join(rng.choice("ACGT") for _ in range(n)) for c, n in CHROMS.items()}
with gzip.open(OUT / "genome.fa.gz", "wt") as fh:
    for c, seq in genome.items():
        fh.write(f">{c}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i : i + 60] + "\n")


def non_overlapping(n, width, taken):
    regions = []
    while len(regions) < n:
        c = rng.choice(list(CHROMS))
        s = rng.randrange(1_000, CHROMS[c] - width - 1_000)
        if all(not (c == tc and s < te + 500 and s + width > ts - 500) for tc, ts, te in taken):
            regions.append((c, s, s + width))
            taken.append((c, s, s + width))
    return regions


taken = []
greenlist = non_overlapping(40, 1_000, taken)
peaks = non_overlapping(25, 400, taken)

with open(OUT / "greenlist.bed", "w") as fh:
    for c, s, e in sorted(greenlist):
        fh.write(f"chr{c}\t{s}\t{e}\tGreenlist_region\n")
with open(OUT / "true_peaks.bed", "w") as fh:
    for c, s, e in sorted(peaks):
        fh.write(f"{c}\t{s}\t{e}\n")

# sample: (relative peak signal, number of fragments = sequencing depth)
SAMPLES = {
    "CTL_A": (1.0, 9_000),
    "FA_A": (0.5, 14_000),
    "IgG_A": (0.0, 6_000),
    "CTL_B": (1.0, 10_000),
    "FA_B": (0.5, 6_000),
}


def fragment_length():
    # Short fragments (< read length) make cutadapt trim adapters.
    return rng.randint(30, 45) if rng.random() < 0.05 else int(rng.gauss(150, 30))


def draw_fragment(kind):
    flen = max(30, fragment_length())
    if kind == "background":
        c = rng.choice(list(CHROMS))
        s = rng.randrange(0, CHROMS[c] - flen)
    else:
        c, rs, re_ = rng.choice(greenlist if kind == "greenlist" else peaks)
        centre = rng.randint(rs, re_)
        s = min(max(0, centre - flen // 2), CHROMS[c] - flen)
    return genome[c][s : s + flen]


def read_pair(frag):
    r1 = frag[:READ_LEN]
    r2 = frag.translate(COMP)[::-1][:READ_LEN]
    if len(frag) < READ_LEN:
        r1 = (r1 + ADAPTER_R1 + "A" * READ_LEN)[:READ_LEN]
        r2 = (r2 + ADAPTER_R2 + "A" * READ_LEN)[:READ_LEN]
    return r1, r2


for name, (signal, n) in SAMPLES.items():
    # Greenlist and background noise have fixed weights, so their counts follow
    # sequencing depth. Background is sparse, as in real CUT&RUN.
    weights = {"greenlist": 0.25, "peak": 1.0 * signal, "background": 0.15}
    kinds, w = zip(*weights.items())
    with gzip.open(OUT / f"{name}_1.fq.gz", "wt") as f1, gzip.open(OUT / f"{name}_2.fq.gz", "wt") as f2:
        for i in range(n):
            r1, r2 = read_pair(draw_fragment(rng.choices(kinds, w)[0]))
            q = "I" * READ_LEN
            f1.write(f"@{name}.{i}/1\n{r1}\n+\n{q}\n")
            f2.write(f"@{name}.{i}/2\n{r2}\n+\n{q}\n")

print(f"Test data written to {OUT}")
