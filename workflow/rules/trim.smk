rule cutadapt:
    """Adapter and quality trimming of paired-end reads."""
    input:
        unpack(get_fastq),
    output:
        r1=temp("results/trimmed/{sample}_R1.fq.gz"),
        r2=temp("results/trimmed/{sample}_R2.fq.gz"),
    params:
        a1=config["trimming"]["adapter_r1"],
        a2=config["trimming"]["adapter_r2"],
        min_len=config["trimming"]["min_length"],
        extra=config["trimming"]["extra"],
    log:
        "logs/cutadapt/{sample}.log",
    threads: 4
    conda:
        "../envs/cutadapt.yaml"
    shell:
        """
        cutadapt -a {params.a1} -A {params.a2} -m {params.min_len} {params.extra} \
            --cores {threads} -o {output.r1} -p {output.r2} \
            {input.r1} {input.r2} > {log} 2>&1
        """
