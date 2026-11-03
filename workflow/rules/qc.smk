rule fastqc:
    """FastQC on raw reads; outputs are renamed to a stable {sample}_{read} scheme."""
    input:
        lambda wc: get_fastq(wc)["r1" if wc.read == "R1" else "r2"],
    output:
        html="results/qc/fastqc/{sample}_{read}_fastqc.html",
        zip="results/qc/fastqc/{sample}_{read}_fastqc.zip",
    log:
        "logs/fastqc/{sample}_{read}.log",
    threads: 2
    conda:
        "../envs/qc.yaml"
    shadow:
        "minimal"
    shell:
        """
        mkdir -p fastqc_tmp
        ln -s "$(realpath {input})" fastqc_tmp/{wildcards.sample}_{wildcards.read}.fastq.gz
        fastqc --threads {threads} --outdir fastqc_tmp \
            fastqc_tmp/{wildcards.sample}_{wildcards.read}.fastq.gz > {log} 2>&1
        mv fastqc_tmp/{wildcards.sample}_{wildcards.read}_fastqc.html {output.html}
        mv fastqc_tmp/{wildcards.sample}_{wildcards.read}_fastqc.zip {output.zip}
        """


rule samtools_stats:
    """Alignment statistics, including the fragment (insert) size distribution."""
    input:
        "results/bam/{sample}.bam",
    output:
        "results/qc/samtools/{sample}.stats",
    log:
        "logs/samtools_stats/{sample}.log",
    conda:
        "../envs/align.yaml"
    shell:
        "samtools stats {input} > {output} 2> {log}"


rule correlation:
    """Spearman correlation and PCA of greenlist-normalized tracks."""
    input:
        expand("results/tracks/{sample}.greenlist.bw", sample=SAMPLES),
    output:
        npz=temp("results/qc/bigwig_summary.npz"),
        heatmap="results/qc/correlation_heatmap.png",
        pca="results/qc/pca.png",
    params:
        labels=SAMPLES,
        bin_size=config["qc"]["correlation_bin_size"],
    log:
        "logs/deeptools/correlation.log",
    threads: 4
    conda:
        "../envs/deeptools.yaml"
    shell:
        """
        multiBigwigSummary bins -b {input} --labels {params.labels} \
            --binSize {params.bin_size} -p {threads} -o {output.npz} > {log} 2>&1
        plotCorrelation -in {output.npz} --corMethod spearman --skipZeros \
            --whatToPlot heatmap --plotNumbers --colorMap viridis \
            --plotTitle "Spearman correlation (greenlist-normalized)" \
            -o {output.heatmap} >> {log} 2>&1
        plotPCA -in {output.npz} --plotTitle "PCA (greenlist-normalized)" \
            -o {output.pca} >> {log} 2>&1
        """


rule multiqc:
    input:
        expand("results/qc/fastqc/{sample}_{read}_fastqc.zip", sample=SAMPLES, read=["R1", "R2"]),
        expand("logs/cutadapt/{sample}.log", sample=SAMPLES),
        expand("logs/bowtie2/{sample}.log", sample=SAMPLES),
        expand("logs/markdup/{sample}.txt", sample=SAMPLES),
        expand("results/qc/samtools/{sample}.stats", sample=SAMPLES),
        "results/qc/frip_mqc.tsv",
        "results/normalization/size_factors_mqc.tsv",
    output:
        "results/qc/multiqc_report.html",
    params:
        config="config/multiqc_config.yaml",
    log:
        "logs/multiqc.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc --force --config {params.config} \
            --outdir results/qc --filename multiqc_report.html \
            {input} > {log} 2>&1
        """
