#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="${PROJECT_DIR:-$(pwd -P)}"
THREADS="${THREADS:-8}"
RUN_ALIGNMENT_QC="${RUN_ALIGNMENT_QC:-1}"

GENOME_FA="${GENOME_FA:-ref/genome/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna}"
ANNOT_GTF="${ANNOT_GTF:-ref/annotation/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf}"
BT2_INDEX_PREFIX="${BT2_INDEX_PREFIX:-ref/bowtie2/chm13v2.0}"
FILTER_MT="${FILTER_MT:-1}"
MT_EXCLUDE_BED="${MT_EXCLUDE_BED:-${ANNOT_GTF%/*}/mt_exclude.bed}"
MT_GENE_REGEX="${MT_GENE_REGEX:-^(MT-|MTATP[0-9]*P?[0-9]*$|MTCO[0-9]*P?[0-9]*$|MTCYBP?[0-9]*$|MTND[0-9A-Z]*P?[0-9]*$|MTRNR[0-9A-Z]*L?[0-9]*$)}"
MT_FILTER_PADDING="${MT_FILTER_PADDING:-0}"

CONTROL_ID="${CONTROL_ID:-090-control}"
ETO_ID="${ETO_ID:-090-ETO-L189}"
PREFIX="${PREFIX:-${CONTROL_ID}_vs_${ETO_ID}}"

CONTROL_R1_RAW="${CONTROL_R1_RAW:-raw_data/${CONTROL_ID}_R1.fq}"
CONTROL_R2_RAW="${CONTROL_R2_RAW:-raw_data/${CONTROL_ID}_R2.fq}"
ETO_R1_RAW="${ETO_R1_RAW:-raw_data/${ETO_ID}_R1.fq}"
ETO_R2_RAW="${ETO_R2_RAW:-raw_data/${ETO_ID}_R2.fq}"

CONTROL_R1="${CONTROL_R1:-trimmed/${CONTROL_ID}_R1.trim.fq.gz}"
CONTROL_R2="${CONTROL_R2:-trimmed/${CONTROL_ID}_R2.trim.fq.gz}"
ETO_R1="${ETO_R1:-trimmed/${ETO_ID}_R1.trim.fq.gz}"
ETO_R2="${ETO_R2:-trimmed/${ETO_ID}_R2.trim.fq.gz}"

REF_BT2_DIR="${REF_BT2_DIR:-ref/bowtie2}"
ALIGN_BT2_DIR="${ALIGN_BT2_DIR:-align/bowtie2}"
ALIGN_BWA_DIR="${ALIGN_BWA_DIR:-align/bwa}"
BAM_BT2_DIR="${BAM_BT2_DIR:-bam/bowtie2}"
BAM_BWA_DIR="${BAM_BWA_DIR:-bam/bwa}"
QC_DIR="${QC_DIR:-qc}"
BW_DIR="${BW_DIR:-bw}"
COUNT_DIR="${COUNT_DIR:-counts}"
PEAK_DIR="${PEAK_DIR:-peaks/macs3}"
SV_DIR="${SV_DIR:-sv}"
SV_SUMMARY_DIR="${SV_SUMMARY_DIR:-data/sv/summary}"
SV_COMPARE_DIR="${SV_COMPARE_DIR:-${SV_SUMMARY_DIR}/comparison}"

CONTROL_BT2_BAM="${CONTROL_BT2_BAM:-${BAM_BT2_DIR}/${CONTROL_ID}.bowtie2.sorted.bam}"
ETO_BT2_BAM="${ETO_BT2_BAM:-${BAM_BT2_DIR}/${ETO_ID}.bowtie2.sorted.bam}"
CONTROL_BWA_BAM="${CONTROL_BWA_BAM:-${BAM_BWA_DIR}/${CONTROL_ID}.bwa.markdup.sorted.bam}"
ETO_BWA_BAM="${ETO_BWA_BAM:-${BAM_BWA_DIR}/${ETO_ID}.bwa.markdup.sorted.bam}"

enter_project_root() {
  if [[ ! -d "$PROJECT_DIR" ]]; then
    echo "[ERROR] Project directory not found: $PROJECT_DIR" >&2
    exit 1
  fi

  PROJECT_DIR="$(cd "$PROJECT_DIR" && pwd -P)"
  cd "$PROJECT_DIR"
}

check_command() {
  local cmd="$1"

  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "[ERROR] Command not found: $cmd" >&2
    exit 1
  fi
}

check_file() {
  local file="$1"

  if [[ ! -f "$file" ]]; then
    echo "[ERROR] File not found: $file" >&2
    exit 1
  fi
}

check_script() {
  local script="$1"

  if [[ ! -f "$script" ]]; then
    echo "[ERROR] Script not found: $script" >&2
    exit 1
  fi
}

prepare_reference_index() {
  if [[ ! -f "${GENOME_FA}.fai" ]]; then
    echo "[INFO] Building FASTA index..."
    samtools faidx "$GENOME_FA"
  else
    echo "[INFO] FASTA index already exists."
  fi
}

prepare_bam_index() {
  local bam_file="$1"

  if [[ ! -f "${bam_file}.bai" && ! -f "${bam_file%.bam}.bai" ]]; then
    echo "[INFO] Building BAM index: $bam_file"
    samtools index -@ "$THREADS" "$bam_file"
  else
    echo "[INFO] BAM index already exists: $bam_file"
  fi
}
