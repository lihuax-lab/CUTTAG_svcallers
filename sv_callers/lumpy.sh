#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/common.sh"

CONTROL_BAM="${CONTROL_BAM:-$CONTROL_BWA_BAM}"
ETO_BAM="${ETO_BAM:-$ETO_BWA_BAM}"

BASE_OUTDIR="${OUTDIR:-$SV_DIR}"
OUTDIR="${BASE_OUTDIR}/lumpy"
LOGDIR="${OUTDIR}/logs"
TMPDIR="${OUTDIR}/tmp"

CONTROL_DISCORDANTS="${TMPDIR}/${CONTROL_ID}.discordants.bam"
ETO_DISCORDANTS="${TMPDIR}/${ETO_ID}.discordants.bam"
CONTROL_SPLITTERS="${TMPDIR}/${CONTROL_ID}.splitters.bam"
ETO_SPLITTERS="${TMPDIR}/${ETO_ID}.splitters.bam"
RAW_VCF="${OUTDIR}/${PREFIX}.lumpy.raw.vcf"

LUMPY_SCRIPTS_DIR="${LUMPY_SCRIPTS_DIR:-/Users/nick/lumpy-sv/scripts}"
export PATH="${LUMPY_SCRIPTS_DIR}:$PATH"

prepare_directories() {
  mkdir -p "$OUTDIR" "$LOGDIR" "$TMPDIR"
}

check_dependencies() {
  echo "[INFO] Checking commands..."
  check_command samtools
  check_command lumpyexpress
  check_command extractSplitReads_BwaMem
}

check_input_files() {
  echo "[INFO] Checking input files..."
  check_file "$CONTROL_BAM"
  check_file "$ETO_BAM"
}

extract_discordants() {
  local sample_id="$1"
  local bam_file="$2"
  local out_bam="$3"

  echo "[INFO] Extracting discordant read pairs for ${sample_id}..."

  samtools view \
    -@ "$THREADS" \
    -b \
    -F 1294 \
    "$bam_file" \
    | samtools sort \
        -@ "$THREADS" \
        -o "$out_bam" \
    > "${LOGDIR}/${sample_id}.discordants.stdout.log" \
    2> "${LOGDIR}/${sample_id}.discordants.stderr.log"

  samtools index -@ "$THREADS" "$out_bam"
}

extract_splitters() {
  local sample_id="$1"
  local bam_file="$2"
  local out_bam="$3"

  echo "[INFO] Extracting split reads for ${sample_id}..."

  samtools view \
    -h \
    "$bam_file" \
    | extractSplitReads_BwaMem \
        -i stdin \
    | samtools view \
        -@ "$THREADS" \
        -bS - \
    | samtools sort \
        -@ "$THREADS" \
        -o "$out_bam" \
    > "${LOGDIR}/${sample_id}.splitters.stdout.log" \
    2> "${LOGDIR}/${sample_id}.splitters.stderr.log"

  samtools index -@ "$THREADS" "$out_bam"
}

run_lumpy() {
  echo "[INFO] Running LUMPY SV calling..."

  lumpyexpress \
    -B "${CONTROL_BAM},${ETO_BAM}" \
    -S "${CONTROL_SPLITTERS},${ETO_SPLITTERS}" \
    -D "${CONTROL_DISCORDANTS},${ETO_DISCORDANTS}" \
    -o "$RAW_VCF" \
    > "${LOGDIR}/lumpy.call.stdout.log" \
    2> "${LOGDIR}/lumpy.call.stderr.log"
}

main() {
  enter_project_root
  prepare_directories
  check_dependencies
  check_input_files

  prepare_bam_index "$CONTROL_BAM"
  prepare_bam_index "$ETO_BAM"

  extract_discordants "$CONTROL_ID" "$CONTROL_BAM" "$CONTROL_DISCORDANTS"
  extract_discordants "$ETO_ID" "$ETO_BAM" "$ETO_DISCORDANTS"

  extract_splitters "$CONTROL_ID" "$CONTROL_BAM" "$CONTROL_SPLITTERS"
  extract_splitters "$ETO_ID" "$ETO_BAM" "$ETO_SPLITTERS"

  run_lumpy

  echo "[INFO] LUMPY finished successfully."
  echo "[INFO] Raw VCF: $RAW_VCF"
  echo "[INFO] Discordants:"
  echo "[INFO]   $CONTROL_DISCORDANTS"
  echo "[INFO]   $ETO_DISCORDANTS"
  echo "[INFO] Splitters:"
  echo "[INFO]   $CONTROL_SPLITTERS"
  echo "[INFO]   $ETO_SPLITTERS"
}

main "$@"
