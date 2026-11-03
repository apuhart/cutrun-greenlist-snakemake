rule harmonize_greenlist:
    """
    Rename greenlist chromosomes to match the alignment (e.g. UCSC 'chr1' ->
    Ensembl '1', 'chrM' -> 'MT'). Fails loudly if most regions cannot be matched,
    instead of silently producing zero counts.
    """
    input:
        bed=config["greenlist"],
        sizes="results/genome/chrom.sizes",
    output:
        "results/genome/greenlist.bed",
    log:
        "logs/normalization/harmonize_greenlist.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/harmonize_bed.py"


rule harmonize_blacklist:
    input:
        bed=config["peaks"]["blacklist"] or [],
        sizes="results/genome/chrom.sizes",
    output:
        "results/genome/blacklist.bed",
    log:
        "logs/peaks/harmonize_blacklist.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/harmonize_bed.py"


rule greenlist_counts:
    """Count fragment centres falling in each greenlist region."""
    input:
        fragments="results/fragments/{sample}.fragments.bed.gz",
        greenlist="results/genome/greenlist.bed",
    output:
        "results/normalization/counts/{sample}.tsv",
    log:
        "logs/normalization/counts_{sample}.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        """
        set -o pipefail
        zcat {input.fragments} \
        | awk -F '\\t' -v OFS='\\t' '{{ c = int(($2 + $3) / 2); print $1, c, c + 1 }}' \
        | bedtools intersect -a {input.greenlist} -b stdin -c 2> {log} \
        | awk -F '\\t' -v OFS='\\t' '{{ print $1 ":" $2 "-" $3, $NF }}' \
        > {output}
        """


rule size_factors:
    """
    Median-of-ratios size factors (Anders & Huber 2010; identical to
    DESeq2::estimateSizeFactorsForMatrix) computed on greenlist counts,
    separately for each normalization group.
    """
    input:
        counts=lambda wc: expand(
            "results/normalization/counts/{sample}.tsv", sample=group_samples(wc.group)
        ),
    output:
        matrix="results/normalization/{group}.greenlist_counts.tsv",
        factors="results/normalization/{group}.size_factors.tsv",
    params:
        samples=lambda wc: group_samples(wc.group),
    log:
        "logs/normalization/{group}.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/size_factors.py"


rule merge_size_factors:
    input:
        expand("results/normalization/{group}.size_factors.tsv", group=NORM_GROUPS),
    output:
        table="results/normalization/size_factors.tsv",
        mqc="results/normalization/size_factors_mqc.tsv",
    log:
        "logs/normalization/merge_size_factors.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/merge_tables.py"


rule normalized_bedgraph:
    """Fragment pile-up scaled by the greenlist factor (1 / size factor)."""
    input:
        fragments="results/fragments/{sample}.fragments.bed.gz",
        sizes="results/genome/chrom.sizes",
        factors=lambda wc: f"results/normalization/{group_of(wc.sample)}.size_factors.tsv",
    output:
        temp("results/tracks/{sample}.greenlist.bedgraph"),
    params:
        scale=scale_factor,
    log:
        "logs/tracks/{sample}.bedgraph.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        """
        bedtools genomecov -bg -i {input.fragments} -g {input.sizes} \
            -scale {params.scale} 2> {log} \
        | LC_ALL=C sort -k1,1 -k2,2n > {output}
        """


rule bigwig:
    input:
        bedgraph="results/tracks/{sample}.greenlist.bedgraph",
        sizes="results/genome/chrom.sizes",
    output:
        "results/tracks/{sample}.greenlist.bw",
    log:
        "logs/tracks/{sample}.bigwig.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        "bedGraphToBigWig {input.bedgraph} {input.sizes} {output} > {log} 2>&1"
