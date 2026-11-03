"""
Check the pipeline outputs on the synthetic test dataset.

The simulation (make_test_data.py) gives every library the same share of
greenlist and background noise, while FA has half the peak signal of CTL and
libraries differ in depth. After greenlist normalization we therefore expect:
  - background signal equal across samples of a group,
  - FA peak signal about half of CTL,
  - peaks matching the simulated ones, and FRiP higher in CTL than in FA.

Run from the repository root after the test workflow:  python .test/check_outputs.py
"""

import csv
import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).parent
RES = ROOT / "results"
failures = []


def check(condition, message):
    print(("PASS  " if condition else "FAIL  ") + message)
    if not condition:
        failures.append(message)


def read_bed(path):
    with open(path) as fh:
        return [(f[0], int(f[1]), int(f[2])) for f in (l.split("\t") for l in fh if l.strip())]


def overlaps(region, regions):
    c, s, e = region
    return any(c == rc and s < re_ and e > rs for rc, rs, re_ in regions)


def read_tsv(path):
    with open(path) as fh:
        return {row["sample"]: row for row in csv.DictReader(fh, delimiter="\t")}


samples = read_tsv(ROOT / "config" / "samples.tsv")
controls = {r["control"] for r in samples.values()} - {"-", ""}
targets = [s for s in samples if s not in controls]

# 1. Expected files -----------------------------------------------------------
expected = [RES / "qc" / "multiqc_report.html", RES / "qc" / "correlation_heatmap.png",
            RES / "qc" / "pca.png", RES / "qc" / "frip.tsv",
            RES / "normalization" / "size_factors.tsv"]
expected += [RES / "tracks" / f"{s}.greenlist.bw" for s in samples]
expected += [RES / "peaks" / f"{s}.peaks.bed" for s in targets]
missing = [str(p.relative_to(ROOT)) for p in expected if not p.exists() or p.stat().st_size == 0]
check(not missing, f"all {len(expected)} expected outputs exist and are non-empty {missing or ''}")
check(not any((RES / "peaks" / f"{c}.peaks.bed").exists() for c in controls),
      "control samples are not peak-called")

# 2. Chromosome-name harmonization -------------------------------------------
n_green_in = len(read_bed(ROOT / "data" / "greenlist.bed"))
green = read_bed(RES / "genome" / "greenlist.bed")
check(len(green) == n_green_in and all(not c.startswith("chr") for c, _, _ in green),
      f"greenlist converted from UCSC to Ensembl names ({len(green)}/{n_green_in} regions)")

# 3. Normalization ------------------------------------------------------------
true_peaks = read_bed(ROOT / "data" / "true_peaks.bed")
factors = read_tsv(RES / "normalization" / "size_factors.tsv")


def signal(sample):
    """Normalized fragment counts in peaks and in background (outside peaks and greenlist)."""
    peak = background = 0
    with gzip.open(RES / "fragments" / f"{sample}.fragments.bed.gz", "rt") as fh:
        for line in fh:
            c, s, e = line.split("\t")
            centre = (c, (int(s) + int(e)) // 2, (int(s) + int(e)) // 2 + 1)
            if overlaps(centre, true_peaks):
                peak += 1
            elif not overlaps(centre, green):
                background += 1
    scale = float(factors[sample]["scale_factor"])
    return peak * scale, background * scale


sig = {s: signal(s) for s in samples}
for group in sorted({r["norm_group"] for r in samples.values()}):
    members = [s for s in samples if samples[s]["norm_group"] == group]
    ref = next(s for s in members if samples[s]["condition"] == "CTL")
    for s in members:
        if s == ref:
            continue
        ratio = sig[s][1] / sig[ref][1]
        check(0.85 <= ratio <= 1.15,
              f"group {group}: normalized background {s}/{ref} = {ratio:.2f} (expected ~1)")
    for s in (m for m in members if samples[m]["condition"] == "FA"):
        ratio = sig[s][0] / sig[ref][0]
        check(0.35 <= ratio <= 0.65,
              f"group {group}: normalized peak signal {s}/{ref} = {ratio:.2f} (expected ~0.5)")

# 4. Peaks and FRiP -----------------------------------------------------------
for s in (t for t in targets if samples[t]["condition"] == "CTL"):
    called = read_bed(RES / "peaks" / f"{s}.peaks.bed")
    recall = sum(overlaps(p, called) for p in true_peaks) / len(true_peaks)
    precision = sum(overlaps(p, true_peaks) for p in called) / max(len(called), 1)
    check(recall >= 0.8, f"{s}: {recall:.0%} of simulated peaks recovered")
    check(precision >= 0.8, f"{s}: {precision:.0%} of called peaks are true peaks ({len(called)} peaks)")

frip = read_tsv(RES / "qc" / "frip.tsv")
for group in sorted({r["norm_group"] for r in samples.values()}):
    ctl = [s for s in targets if samples[s]["norm_group"] == group and samples[s]["condition"] == "CTL"]
    fa = [s for s in targets if samples[s]["norm_group"] == group and samples[s]["condition"] == "FA"]
    for c in ctl:
        for f in fa:
            check(float(frip[c]["frip"]) > float(frip[f]["frip"]),
                  f"group {group}: FRiP {c} ({frip[c]['frip']}) > {f} ({frip[f]['frip']})")

print()
if failures:
    sys.exit(f"{len(failures)} check(s) failed")
print("All checks passed")
