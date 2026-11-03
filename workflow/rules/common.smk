import pandas as pd

# ---------------------------------------------------------------------------
# Sample sheet
# ---------------------------------------------------------------------------

REQUIRED_COLUMNS = ["sample", "condition", "norm_group", "control", "fq1", "fq2"]

samples = (
    pd.read_csv(config["samples"], sep="\t", dtype=str, comment="#")
    .fillna("")
    .apply(lambda col: col.str.strip())
)

missing = [c for c in REQUIRED_COLUMNS if c not in samples.columns]
if missing:
    raise ValueError(f"Sample sheet {config['samples']} is missing columns: {missing}")
if samples["sample"].duplicated().any():
    dups = samples.loc[samples["sample"].duplicated(), "sample"].tolist()
    raise ValueError(f"Duplicated sample names in sample sheet: {dups}")

samples = samples.set_index("sample", drop=False)
SAMPLES = samples["sample"].tolist()

unknown_controls = set(samples["control"]) - set(SAMPLES) - {"", "-"}
if unknown_controls:
    raise ValueError(
        f"Controls not found in the sample sheet: {sorted(unknown_controls)}"
    )

# Samples used as a control (e.g. IgG) are processed but not peak-called.
CONTROLS = sorted(set(samples["control"]) - {"", "-"})
TARGETS = [s for s in SAMPLES if s not in CONTROLS]
NORM_GROUPS = sorted(samples["norm_group"].unique())


wildcard_constraints:
    sample="|".join(SAMPLES),
    group="|".join(NORM_GROUPS),
    read="R1|R2",


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def get_fastq(wildcards):
    row = samples.loc[wildcards.sample]
    return {"r1": row["fq1"], "r2": row["fq2"]}


def get_control(sample):
    ctrl = samples.loc[sample, "control"]
    return None if ctrl in ("", "-") else ctrl


def group_samples(group):
    return samples.loc[samples["norm_group"] == group, "sample"].tolist()


def group_of(sample):
    return samples.loc[sample, "norm_group"]


def bowtie2_index_prefix():
    prebuilt = config["genome"].get("bowtie2_index") or ""
    return prebuilt if prebuilt else "resources/bowtie2_index/genome"


def bowtie2_index_flag():
    # Prebuilt index: depend on its first file. Otherwise: built by the workflow.
    prebuilt = config["genome"].get("bowtie2_index") or ""
    return f"{prebuilt}.1.bt2" if prebuilt else "resources/bowtie2_index/.built"


def scale_factor(wildcards, input):
    table = pd.read_csv(input.factors, sep="\t", index_col="sample")
    return table.loc[wildcards.sample, "scale_factor"]


def seacr_inputs(wildcards):
    inputs = {"target": f"results/tracks/{wildcards.sample}.greenlist.bedgraph"}
    ctrl = get_control(wildcards.sample)
    if ctrl:
        inputs["control"] = f"results/tracks/{ctrl}.greenlist.bedgraph"
    return inputs


def seacr_control_arg(wildcards, input):
    # With a control (e.g. IgG): compare target vs control.
    # Without: keep the top fraction of signal blocks (numeric threshold).
    if "control" in input.keys():
        return input.control
    return config["peaks"]["seacr_threshold"]


def all_outputs():
    out = [
        "results/qc/multiqc_report.html",
        "results/normalization/size_factors.tsv",
        "results/qc/frip.tsv",
    ]
    out += expand("results/tracks/{sample}.greenlist.bw", sample=SAMPLES)
    out += expand("results/peaks/{sample}.peaks.bed", sample=TARGETS)
    if len(SAMPLES) >= 2:
        out += [
            "results/qc/correlation_heatmap.png",
            "results/qc/pca.png",
        ]
    return out
