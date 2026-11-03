rule fragments:
    """
    Convert read pairs to fragments (chrom, start, end) — the unit CUT&RUN
    signal is built from. Pairs are kept when both mates are mapped on the same
    chromosome, the pair MAPQ (minimum of both mates) passes the threshold and
    the fragment is shorter than max_length.
    """
    input:
        bam="results/bam/{sample}.bam",
        sizes="results/genome/chrom.sizes",
    output:
        "results/fragments/{sample}.fragments.bed.gz",
    params:
        # 4 unmapped, 8 mate unmapped, 256 secondary, 512 QC fail (+1024 duplicates)
        exclude=1804 if config["alignment"]["remove_duplicates"] else 780,
        min_mapq=config["alignment"]["min_mapq"],
        max_len=config["fragments"]["max_length"],
        tmp="results/fragments/{sample}.tmp",
    log:
        "logs/fragments/{sample}.log",
    threads: 4
    conda:
        "../envs/bedtools.yaml"
    shell:
        """
        set -o pipefail
        samtools view -u -f 2 -F {params.exclude} {input.bam} \
        | samtools sort -n -u -@ {threads} -T {params.tmp} - \
        | bedtools bamtobed -bedpe -i stdin 2> {log} \
        | awk -v q={params.min_mapq} -v maxlen={params.max_len} -F '\\t' -v OFS='\\t' '
              NR == FNR {{ keep[$1] = 1; next }}
              $1 == $4 && ($1 in keep) && $8 >= q {{
                  start = ($2 < $5 ? $2 : $5); end = ($3 > $6 ? $3 : $6);
                  if (end - start <= maxlen) print $1, start, end }}' \
              {input.sizes} - \
        | LC_ALL=C sort -k1,1 -k2,2n -S 1G \
        | gzip > {output}
        """
