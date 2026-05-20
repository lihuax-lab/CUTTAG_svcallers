#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/common.sh"

FASTQC_RAW_DIR="${QC_DIR}/fastqc_raw"
MULTIQC_RAW_DIR="${QC_DIR}/multiqc_raw"
FASTP_DIR="${QC_DIR}/fastp"
FASTQC_TRIMMED_DIR="${QC_DIR}/fastqc_trimmed"
MULTIQC_TRIMMED_DIR="${QC_DIR}/multiqc_trimmed"

check_dependencies() {
  check_command fastqc
  check_command multiqc
  check_command fastp
}

check_input_files() {
  check_file "$CONTROL_R1_RAW"
  check_file "$CONTROL_R2_RAW"
  check_file "$ETO_R1_RAW"
  check_file "$ETO_R2_RAW"
}

run_raw_fastqc() {
  echo "[INFO] Running FastQC for raw reads..."

  mkdir -p "$FASTQC_RAW_DIR"
  fastqc \
    "$CONTROL_R1_RAW" \
    "$CONTROL_R2_RAW" \
    "$ETO_R1_RAW" \
    "$ETO_R2_RAW" \
    -o "$FASTQC_RAW_DIR"
}

run_multiqc_raw() {
  echo "[INFO] Summarizing raw FastQC reports..."

  mkdir -p "$MULTIQC_RAW_DIR"
  multiqc "$FASTQC_RAW_DIR" -o "$MULTIQC_RAW_DIR"
}

run_fastp_sample() {
  local sample_id="$1"
  local r1_in="$2"
  local r2_in="$3"
  local r1_out="$4"
  local r2_out="$5"

  echo "[INFO] Running fastp for ${sample_id}..."

  mkdir -p "$(dirname "$r1_out")" "$(dirname "$r2_out")" "$FASTP_DIR"
  fastp \
    -i "$r1_in" \
    -I "$r2_in" \
    -o "$r1_out" \
    -O "$r2_out" \
    --detect_adapter_for_pe \
    --thread "$THREADS" \
    --html "${FASTP_DIR}/${sample_id}.fastp.html" \
    --json "${FASTP_DIR}/${sample_id}.fastp.json"
}

run_trimmed_fastqc() {
  echo "[INFO] Running FastQC for trimmed reads..."

  mkdir -p "$FASTQC_TRIMMED_DIR" "$MULTIQC_TRIMMED_DIR"
  fastqc \
    "$CONTROL_R1" \
    "$CONTROL_R2" \
    "$ETO_R1" \
    "$ETO_R2" \
    -o "$FASTQC_TRIMMED_DIR"

  multiqc "$FASTQC_TRIMMED_DIR" -o "$MULTIQC_TRIMMED_DIR"
}

main() {
  enter_project_root
  check_dependencies
  check_input_files

  run_raw_fastqc
  run_multiqc_raw
  run_fastp_sample "$CONTROL_ID" "$CONTROL_R1_RAW" "$CONTROL_R2_RAW" "$CONTROL_R1" "$CONTROL_R2"
  run_fastp_sample "$ETO_ID" "$ETO_R1_RAW" "$ETO_R2_RAW" "$ETO_R1" "$ETO_R2"
  run_trimmed_fastqc

  echo "[INFO] QC finished successfully."
}

main "$@"
