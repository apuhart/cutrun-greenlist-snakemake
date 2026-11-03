# CUT&RUN greenlist pipeline

[![CI](https://github.com/apuhart/cutrun-greenlist-snakemake/actions/workflows/ci.yml/badge.svg)](https://github.com/apuhart/cutrun-greenlist-snakemake/actions/workflows/ci.yml)
[![Snakemake](https://img.shields.io/badge/snakemake-≥8.0-039475.svg)](https://snakemake.github.io)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A reproducible Snakemake workflow for paired-end **CUT&RUN** data, from raw FASTQ files to
normalized signal tracks and peaks. Samples are normalized with the **CUT&RUN greenlist**
([de Mello *et al.*, 2024](https://doi.org/10.1093/bib/bbad538)): genomic regions of
consistent background noise used as an internal reference, which avoids the need for an
*E. coli* or yeast spike-in.

Developed for the comparison of Friedreich's ataxia (FA) and control cell lines.

## Workflow

```mermaid
flowchart LR
    A[FASTQ] --> B[FastQC]
    A --> C[cutadapt]
    C --> D[Bowtie2<br/>local, very sensitive]
    D --> E[fixmate · sort<br/>markdup]
    E --> F[Fragments<br/>MAPQ, size filter]
    F --> G[Greenlist counts]
    G --> H[Size factors<br/>median of ratios]
    F --> I[Scaled bedGraph]
    H --> I
    I --> J[bigWig]
    I --> K[SEACR peaks]
    K --> L[FRiP]
    J --> M[Correlation · PCA]
    B & C & D & E & L & H --> N[MultiQC report]
```

| Step | Tool | Output |
|---|---|---|
| Read QC | FastQC | `results/qc/fastqc/` |
| Adapter trimming | cutadapt | temporary |
| Alignment | Bowtie2 (`--local --very-sensitive --no-mixed --no-discordant -I 10 -X 700`) | `results/bam/*.bam` |
| Duplicate marking | samtools markdup | `results/bam/*.bam` |
| Fragment extraction | samtools, bedtools | `results/fragments/*.fragments.bed.gz` |
| Greenlist normalization | bedtools, Python | `results/normalization/size_factors.tsv` |
| Signal tracks | bedtools, bedGraphToBigWig | `results/tracks/*.greenlist.bw` |
| Peak calling | SEACR 1.3 | `results/peaks/*.peaks.bed` |
| Enrichment QC | bedtools | `results/qc/frip.tsv` |
| Sample similarity | deepTools | `results/qc/correlation_heatmap.png`, `pca.png` |
| Summary report | MultiQC | `results/qc/multiqc_report.html` |

## Quick start

**Requirements:** [conda/mamba](https://github.com/conda-forge/miniforge) and Snakemake ≥ 8.
Every tool is installed automatically in its own pinned environment (`workflow/envs/`).

```bash
git clone https://github.com/apuhart/cutrun-greenlist-snakemake.git
cd cutrun-greenlist-snakemake
mamba create -n snakemake -c conda-forge -c bioconda snakemake pandas
mamba activate snakemake

# 1. Try it on the bundled test dataset (≈ 2 MB, a few minutes)
snakemake --directory .test --use-conda --cores 4

# 2. Run on your data: edit config/config.yaml and config/samples.tsv, then
snakemake --use-conda --cores 16
```

On a SLURM cluster, add `--executor slurm` (plugin `snakemake-executor-plugin-slurm`).
An interrupted run restarts where it stopped: just launch the same command again.

## Configuration

### Sample sheet — `config/samples.tsv`

| Column | Description |
|---|---|
| `sample` | Unique sample name |
| `condition` | Biological condition (e.g. `CTL`, `FA`, `IgG`) |
| `norm_group` | Samples normalized together (see below) |
| `control` | Name of the control sample (e.g. IgG) used for peak calling, or `-` |
| `fq1`, `fq2` | Paths to the paired-end FASTQ files |

Samples referenced in the `control` column are processed and normalized but not peak-called.
File names no longer need to follow a naming convention.

### Parameters — `config/config.yaml`

The main settings are the reference genome (FASTA or a prebuilt Bowtie2 index), alignment
filters (minimum MAPQ, duplicate removal, maximum fragment length) and SEACR options.
Every parameter is documented in the file.

## Methods and design choices

**Fragments as the unit of signal.** Read pairs are converted to fragments (both mates on the
same chromosome, pair MAPQ ≥ 10, length ≤ 1 kb). Tracks, normalization, peaks and FRiP are
all derived from the same fragment file, so every output describes the same reads.

**Greenlist normalization.** For each sample, fragment centres are counted in the greenlist
regions, and size factors are computed with the median-of-ratios method
(Anders & Huber, 2010 — identical to `DESeq2::estimateSizeFactorsForMatrix`).
Tracks are multiplied by `1 / size_factor`. The count matrix and factors are kept in
`results/normalization/` for inspection.

**Normalization groups.** Size factors are computed within each `norm_group`. Samples in the
same group are directly comparable; samples in different groups are not. Put every sample in a
single group to compare all of them, or one group per FA/control pair when pairs were processed
in separate batches.

**Chromosome naming.** The greenlist is distributed with UCSC names (`chr1`), while Ensembl
genomes use `1`. Names are matched to the alignment automatically (including `chrM` / `MT`),
and the workflow stops with an explicit error if most regions cannot be matched, instead of
silently producing zero counts.

**Duplicates** are marked but kept by default (`remove_duplicates: false`): in CUT&RUN,
MNase cuts at preferred sites, so identical fragments are often genuine. The duplication rate is
reported in MultiQC.

**Peak calling.** SEACR runs on the greenlist-normalized bedGraphs with its own normalization
switched off. With a control (IgG), peaks are called against it; without one, the top 1 % of
signal blocks are kept (`seacr_threshold`).

### Limitations

- The bundled greenlist is for **human hg38 / GRCh38** only. For other genomes, provide your own
  greenlist BED in `config.yaml`.
- No blacklist is applied by default; an ENCODE blacklist can be set in `peaks.blacklist`.
- SEACR's numeric threshold assumes a sizeable fraction of the genome is background, which holds
  for real data but can be rough on very small genomes.

## Testing

`.test/` contains a small synthetic dataset (two 150 kb chromosomes with Ensembl names, a
greenlist with UCSC names, five libraries of different depths including an IgG control),
regenerated with `python .test/make_test_data.py`. On every push, GitHub Actions lints the
workflow, runs it end to end on this dataset and checks the outputs with
`.test/check_outputs.py`. The simulation gives every library the same share of noise but FA
half the peak signal of CTL, so after normalization the checks expect equal background across
samples, FA peak signal ≈ 0.5 × CTL, ≥ 80 % of simulated peaks recovered with ≥ 80 % precision,
and a higher FRiP in CTL than in FA.

## Repository structure

```
├── config/                # config.yaml, samples.tsv, multiqc_config.yaml
├── resources/             # hg38 CUT&RUN greenlist
├── workflow/
│   ├── Snakefile
│   ├── rules/             # one file per stage
│   ├── envs/              # pinned conda environments
│   └── scripts/           # greenlist harmonization, size factors, tables
├── .test/                 # synthetic dataset and output checks
└── .github/workflows/     # continuous integration
```

## References

- de Mello FN, Tahira AC, Berzoti-Coelho MG, Verjovski-Almeida S. *The CUT&RUN greenlist: genomic
  regions of consistent noise are effective normalizing factors for quantitative epigenome
  mapping.* Briefings in Bioinformatics 25(2), bbad538 (2024).
- Meers MP, Tenenbaum D, Henikoff S. *Peak calling by Sparse Enrichment Analysis for CUT&RUN
  chromatin profiling.* Epigenetics & Chromatin 12, 42 (2019).
- Anders S, Huber W. *Differential expression analysis for sequence count data.* Genome Biology
  11, R106 (2010).
- Mölder F *et al.* *Sustainable data analysis with Snakemake.* F1000Research 10, 33 (2021).

## Author

A-P. Uhart — [GitHub](https://github.com/apuhart)

## License

MIT — see [LICENSE](LICENSE).
