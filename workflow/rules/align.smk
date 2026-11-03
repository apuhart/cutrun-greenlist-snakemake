rule bowtie2_build:
    """Build the Bowtie2 index (only if no prebuilt index is given in the config)."""
    input:
        config["genome"]["fasta"],
    output:
        touch("resources/bowtie2_index/.built"),
    params:
        prefix="resources/bowtie2_index/genome",
    log:
        "logs/bowtie2_build.log",
    threads: 8
    conda:
        "../envs/align.yaml"
    shell:
        "bowtie2-build --threads {threads} {input} {params.prefix} > {log} 2>&1"


rule bowtie2_align:
    """
    Align, fix mate information, coordinate-sort and mark duplicates.
    Duplicates are marked, not removed: removal is decided when building fragments.
    """
    input:
        r1="results/trimmed/{sample}_R1.fq.gz",
        r2="results/trimmed/{sample}_R2.fq.gz",
        index=bowtie2_index_flag(),
    output:
        bam="results/bam/{sample}.bam",
        bai="results/bam/{sample}.bam.bai",
    params:
        index=bowtie2_index_prefix(),
        extra=config["alignment"]["bowtie2_extra"],
        tmp="results/bam/{sample}.tmp",
    log:
        bowtie2="logs/bowtie2/{sample}.log",
        markdup="logs/markdup/{sample}.txt",
    threads: 8
    conda:
        "../envs/align.yaml"
    shell:
        """
        set -o pipefail
        bowtie2 {params.extra} -p {threads} -x {params.index} \
            -1 {input.r1} -2 {input.r2} 2> {log.bowtie2} \
        | samtools fixmate -m -u - - \
        | samtools sort -u -@ {threads} -T {params.tmp} - \
        | samtools markdup -s -f {log.markdup} -@ {threads} - {output.bam}
        samtools index {output.bam}
        """


rule chrom_sizes:
    """
    Chromosome sizes taken from the BAM header, restricted to the chromosomes
    of interest. Using the BAM itself guarantees that naming (Ensembl '1' vs
    UCSC 'chr1') always matches the alignment.
    """
    input:
        f"results/bam/{SAMPLES[0]}.bam",
    output:
        "results/genome/chrom.sizes",
    params:
        regex=config["genome"]["keep_chromosomes"],
    log:
        "logs/chrom_sizes.log",
    conda:
        "../envs/align.yaml"
    shell:
        """
        samtools view -H {input} 2> {log} \
        | awk -v re='{params.regex}' -F '\\t' '$1 == "@SQ" {{
              sub("SN:", "", $2); sub("LN:", "", $3);
              if ($2 ~ re) print $2 "\\t" $3 }}' \
        > {output}
        test -s {output} || {{ echo "No chromosome matches keep_chromosomes" >> {log}; exit 1; }}
        """
