# CUT&Tag Scripts

Shell and Python workflows for paired-end CUT&Tag analysis, including read QC, trimming, alignment, mitochondrial/NUMT read filtering, peak calling, coverage track generation, structural variant calling, and cross-caller SV comparison.

## Overview

This repository contains modular scripts for running a two-sample CUT&Tag analysis with a control sample and a treated sample. The default sample names are `090-control` and `090-ETO-L189`, and the default reference paths target the CHM13 v2.0 genome.

The workflow is organized into independent stages:

| Stage | Script | Main outputs |
|---|---|---|
| Read QC and trimming | `qc.sh` | FastQC reports, MultiQC summaries, fastp-trimmed FASTQ files |
| Alignment | `align.sh` | Bowtie2 BAMs, BWA-MEM markdup BAMs, BAM stats, optional bigWig tracks |
| Peak analysis | `peaks.sh` | MACS3 narrow peaks, optional broad peaks, union peak counts, log2FC table |
| SV calling | `sv.sh` | Manta, DELLY, and/or LUMPY SV calls |
| SV comparison | `compare_sv.sh` / `compare_sv_vcfs.py` | Normalized calls, pairwise matches, caller overlap summaries, report, Venn SVG |

## Expected Layout

The scripts are written to operate from a project root that contains inputs, references, and output folders. By default, `PROJECT_DIR` is the current working directory, so run the workflow from the project root or pass `--project-dir`.

```text
your-project/
  raw_data/
  ref/
    genome/
    annotation/
  main.sh
  common.sh
  ...
```

If the scripts live outside the data project, call `main.sh` by path and provide `--project-dir /path/to/your-project`.

## Inputs

Default input paths are configured in `common.sh`:

```text
raw_data/090-control_R1.fq
raw_data/090-control_R2.fq
raw_data/090-ETO-L189_R1.fq
raw_data/090-ETO-L189_R2.fq
ref/genome/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna
ref/annotation/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf
```

Override sample names, FASTQ paths, reference paths, and output directories through environment variables before running the workflow.

## Dependencies

Install the tools required by the stages you plan to run:

- QC: `fastqc`, `multiqc`, `fastp`
- Alignment: `bowtie2`, `bowtie2-build`, `bwa`, `samtools`, `bedtools`
- Alignment QC and tracks: `bamPEFragmentSize`, `bamCoverage`
- Peak analysis: `macs3`, `bedtools`, `bigwigCompare`
- SV calling: `samtools`, `bcftools`, `docker`, plus optional `delly`, `lumpy`, `lumpyexpress`
- SV comparison: `python3`

Manta is run through Docker by default with `dceoy/manta:latest`.

## Quick Start

Run the full default workflow:

```bash
bash main.sh --steps all --threads 8
```

Run selected stages:

```bash
bash main.sh --steps qc,align,peaks --threads 16
```

Run alignment without mitochondrial/NUMT filtering:

```bash
bash main.sh --steps align --no-filter-mt
```

Skip alignment QC and bigWig generation:

```bash
bash main.sh --steps align --skip-align-qc
```

Run narrow and broad peak calling:

```bash
bash main.sh --steps peaks --run-broad
```

Run SV calling with all supported callers:

```bash
bash main.sh --steps sv --sv-callers all
```

Compare SV VCF files from a summary directory:

```bash
bash main.sh \
  --steps compare \
  --sv-summary-dir data/sv/summary \
  --compare-out data/sv/summary/comparison
```

## Main Options

| Option | Description |
|---|---|
| `--steps LIST` | Comma-separated stages: `qc`, `align`, `peaks`, `sv`, `compare`, or `all` |
| `--threads N` | Number of worker threads |
| `--project-dir DIR` | Project root containing inputs, references, and outputs |
| `--run-broad` | Also run MACS3 broad peak calling |
| `--sv-callers LIST` | SV callers: `manta`, `delly`, `lumpy`, `all`, or `none` |
| `--manta-mode MODE` | Manta mode: `somatic` or `joint` |
| `--no-filter-mt` | Disable mitochondrial/NUMT read-pair filtering during alignment |
| `--mt-exclude-bed FILE` | Use a precomputed mitochondrial exclusion BED |
| `--skip-align-qc` | Skip fragment size QC and bigWig generation after alignment |
| `--compare-distance N` | Breakpoint distance tolerance for SV comparison |
| `--compare-min-ro X` | Minimum reciprocal overlap for interval SV comparison |

## Key Environment Variables

| Variable | Default | Purpose |
|---|---|---|
| `CONTROL_ID` | `090-control` | Control sample ID |
| `ETO_ID` | `090-ETO-L189` | Treated sample ID |
| `PREFIX` | `${CONTROL_ID}_vs_${ETO_ID}` | Prefix for comparison outputs |
| `GENOME_FA` | `ref/genome/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna` | Reference FASTA |
| `ANNOT_GTF` | `ref/annotation/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf` | Reference annotation |
| `BT2_INDEX_PREFIX` | `ref/bowtie2/chm13v2.0` | Bowtie2 index prefix |
| `FILTER_MT` | `1` | Enable mitochondrial/NUMT read filtering |
| `MT_EXCLUDE_BED` | `ref/annotation/mt_exclude.bed` | BED used to remove MT/NUMT-overlapping reads |
| `MT_FILTER_PADDING` | `0` | Padding around MT exclusion intervals |
| `RUN_ALIGNMENT_QC` | `1` | Enable fragment size QC and bigWig generation |
| `MANTA_DOCKER_IMAGE` | `dceoy/manta:latest` | Docker image used for Manta |
| `LUMPY_PYTHON` | `python2` | Python 2 executable with `pysam` and `numpy` for LUMPY |
| `LUMPY_CONDA_ENV` | unset | Optional conda environment; uses `${LUMPY_CONDA_ENV}/bin/python2` when `LUMPY_PYTHON` is unset |
| `LUMPY_SCRIPTS_DIR` | resolved from `PATH` | LUMPY helper script directory containing `pairend_distro.py` |

## Outputs

Common output directories include:

```text
qc/
trimmed/
align/
bam/
bw/
counts/
peaks/macs3/
sv/
logs/pipeline/
```

The SV comparison step writes:

```text
normalized_calls.tsv
pairwise_matches.tsv
pairwise_summary.tsv
cluster_summary.tsv
cluster_calls.tsv
unique_calls.tsv
shared_by_all_callers.tsv
venn_counts.tsv
venn_diagram.svg
summary_report.md
```

## Notes

- Bowtie2 outputs are used by default for peak calling.
- BWA-MEM markdup BAMs are used by default for SV calling.
- Mitochondrial/NUMT filtering builds `MT_EXCLUDE_BED` from the FASTA index and GTF annotation when a custom BED is not provided.
- The Manta Docker workflow only accepts files under `PROJECT_DIR`, because paths are mounted into the container at `/work`.
