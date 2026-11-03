rule seacr:
    """
    SEACR peak calling. Tracks are already greenlist-normalized, so SEACR's
    own normalization is switched off ('non').
    """
    input:
        unpack(seacr_inputs),
    output:
        "results/peaks/seacr/{sample}.bed",
    params:
        control=seacr_control_arg,
        mode=config["peaks"]["seacr_mode"],
        prefix="results/peaks/seacr/{sample}",
    log:
        "logs/peaks/{sample}.seacr.log",
    conda:
        "../envs/seacr.yaml"
    shell:
        """
        SEACR_1.3.sh {input.target} {params.control} non {params.mode} {params.prefix} > {log} 2>&1
        mv {params.prefix}.{params.mode}.bed {output}
        """


rule filter_peaks:
    """Remove peaks overlapping the blacklist (if one is configured)."""
    input:
        peaks="results/peaks/seacr/{sample}.bed",
        blacklist="results/genome/blacklist.bed" if config["peaks"]["blacklist"] else [],
    output:
        "results/peaks/{sample}.peaks.bed",
    log:
        "logs/peaks/{sample}.filter.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        """
        if [ -n "{input.blacklist}" ]; then
            bedtools intersect -v -a {input.peaks} -b {input.blacklist} > {output} 2> {log}
        else
            cp {input.peaks} {output}
        fi
        """


rule frip:
    """Fraction of fragments in peaks — the main enrichment metric for CUT&RUN."""
    input:
        fragments="results/fragments/{sample}.fragments.bed.gz",
        peaks="results/peaks/{sample}.peaks.bed",
    output:
        "results/qc/frip/{sample}.tsv",
    log:
        "logs/frip/{sample}.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        """
        total=$(zcat {input.fragments} | wc -l)
        n_peaks=$(wc -l < {input.peaks})
        if [ "$n_peaks" -gt 0 ]; then
            in_peaks=$(bedtools intersect -u -a {input.fragments} -b {input.peaks} 2> {log} | wc -l)
        else
            in_peaks=0
        fi
        awk -v s={wildcards.sample} -v t=$total -v p=$in_peaks -v n=$n_peaks 'BEGIN {{
            OFS = "\\t"
            print "sample", "fragments", "fragments_in_peaks", "n_peaks", "frip"
            print s, t, p, n, (t > 0 ? sprintf("%.4f", p / t) : "NA") }}' > {output}
        """


rule merge_frip:
    input:
        expand("results/qc/frip/{sample}.tsv", sample=TARGETS),
    output:
        table="results/qc/frip.tsv",
        mqc="results/qc/frip_mqc.tsv",
    log:
        "logs/frip/merge.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/merge_tables.py"
