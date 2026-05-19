#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/common.sh"

REF="${REF:-$GENOME_FA}"
CONTROL_BAM="${CONTROL_BAM:-$CONTROL_BWA_BAM}"
ETO_BAM="${ETO_BAM:-$ETO_BWA_BAM}"

BASE_OUTDIR="${OUTDIR:-$SV_DIR}"
OUTDIR="${BASE_OUTDIR}/delly"
LOGDIR="${OUTDIR}/logs"

RAW_BCF="${OUTDIR}/${PREFIX}.delly.raw.bcf"
RAW_VCF="${OUTDIR}/${PREFIX}.delly.raw.vcf.gz"

prepare_directories() {
  mkdir -p "$OUTDIR" "$LOGDIR"
}

prepare_delly_reference_index() {
  if [[ ! -f "${REF}.fai" ]]; then
    echo "[INFO] Building reference index..."
    samtools faidx "$REF"
  fi
}

check_dependencies() {
  echo "[INFO] Checking commands..."
  check_command samtools
  check_command bcftools
  check_command delly
}

check_input_files() {
  echo "[INFO] Checking input files..."
  check_file "$REF"
  check_file "$CONTROL_BAM"
  check_file "$ETO_BAM"
}

run_delly() {
  echo "[INFO] Running DELLY SV calling..."

  delly call \
    -g "$REF" \
    -o "$RAW_BCF" \
    "$CONTROL_BAM" \
    "$ETO_BAM" \
    > "${LOGDIR}/delly.call.stdout.log" \
    2> "${LOGDIR}/delly.call.stderr.log"
}

index_and_convert_results() {
  echo "[INFO] Indexing raw BCF..."
  bcftools index -f "$RAW_BCF"

  echo "[INFO] Converting raw BCF to VCF.GZ..."
  bcftools view \
    -Oz \
    -o "$RAW_VCF" \
    "$RAW_BCF" \
    > "${LOGDIR}/delly.bcf_to_vcf.stdout.log" \
    2> "${LOGDIR}/delly.bcf_to_vcf.stderr.log"

  bcftools index -f "$RAW_VCF"
}

main() {
  enter_project_root
  prepare_directories
  check_dependencies
  check_input_files

  prepare_delly_reference_index
  prepare_bam_index "$CONTROL_BAM"
  prepare_bam_index "$ETO_BAM"

  run_delly
  index_and_convert_results

  echo "[INFO] DELLY finished successfully."
  echo "[INFO] Raw BCF: $RAW_BCF"
  echo "[INFO] Raw VCF: $RAW_VCF"
}

main "$@"
