"""Concatenate per-sample/per-group TSV tables and write a MultiQC custom-content copy."""

TITLES = {
    "frip": ("frip", "Fraction of fragments in peaks (FRiP)",
             "Share of fragments overlapping SEACR peaks. Higher is better; "
             "low values point to weak enrichment."),
    "size_factors": ("greenlist_size_factors", "Greenlist normalization",
                     "Median-of-ratios size factors computed on greenlist regions. "
                     "Tracks are multiplied by scale_factor = 1 / size_factor."),
}

header, rows = None, []
for path in snakemake.input:
    with open(path) as fh:
        lines = [line.rstrip("\n") for line in fh if line.strip()]
    if header is None:
        header = lines[0]
    rows.extend(lines[1:])

with open(snakemake.output.table, "w") as out:
    out.write("\n".join([header] + rows) + "\n")

key = "frip" if "frip" in snakemake.output.table else "size_factors"
section_id, name, description = TITLES[key]
with open(snakemake.output.mqc, "w") as out:
    out.write(f"# id: '{section_id}'\n")
    out.write(f"# section_name: '{name}'\n")
    out.write(f"# description: '{description}'\n")
    out.write("# plot_type: 'table'\n")
    out.write("\n".join([header] + rows) + "\n")
