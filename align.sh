#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/common.sh"

prepare_directories() {
  mkdir -p \
    "$REF_BT2_DIR" \
    "$ALIGN_BT2_DIR" \
    "$ALIGN_BWA_DIR" \
    "$BAM_BT2_DIR" \
    "$BAM_BWA_DIR" \
    "$QC_DIR" \
    "$BW_DIR"
}

check_dependencies() {
  check_command bowtie2
  check_command bowtie2-build
  check_command bwa
  check_command samtools
  check_command bamPEFragmentSize
  check_command bamCoverage
}

check_input_files() {
  check_file "$GENOME_FA"
  check_file "$CONTROL_R1"
  check_file "$CONTROL_R2"
  check_file "$ETO_R1"
  check_file "$ETO_R2"
}

build_bowtie2_index() {
  if compgen -G "${BT2_INDEX_PREFIX}"'*.bt2*' > /dev/null; then
    echo "[INFO] Bowtie2 index already exists. Skip building."
  else
    echo "[INFO] Building Bowtie2 index..."
    bowtie2-build "$GENOME_FA" "$BT2_INDEX_PREFIX" \
      > "${ALIGN_BT2_DIR}/bowtie2-build.stdout.log" \
      2> "${ALIGN_BT2_DIR}/bowtie2-build.stderr.log"
  fi
}

build_bwa_index() {
  if [[ -f "${GENOME_FA}.bwt" ]]; then
    echo "[INFO] BWA index already exists. Skip building."
  else
    echo "[INFO] Building BWA index..."
    bwa index "$GENOME_FA" \
      > "${ALIGN_BWA_DIR}/bwa-index.stdout.log" \
      2> "${ALIGN_BWA_DIR}/bwa-index.stderr.log"
  fi
}

run_bowtie2_sample() {
  local sample_id="$1"
  local r1="$2"
  local r2="$3"
  local out_bam="${BAM_BT2_DIR}/${sample_id}.bowtie2.sorted.bam"
  local log_file="${ALIGN_BT2_DIR}/${sample_id}.bowtie2.log"

  echo "[INFO] Running Bowtie2 for ${sample_id}..."

  bowtie2 \
    --local \
    --very-sensitive-local \
    --no-unal \
    -I 10 \
    -X 700 \
    -p "$THREADS" \
    -x "$BT2_INDEX_PREFIX" \
    -1 "$r1" \
    -2 "$r2" \
    2> "$log_file" \
    | samtools view -@ "$THREADS" -bS - \
    | samtools sort -@ "$THREADS" -o "$out_bam"

  samtools index -@ "$THREADS" "$out_bam"
}

run_bwa_sample() {
  local sample_id="$1"
  local r1="$2"
  local r2="$3"
  local name_sorted_bam="${BAM_BWA_DIR}/${sample_id}.bwa.name_sorted.bam"
  local fixmate_bam="${BAM_BWA_DIR}/${sample_id}.bwa.fixmate.bam"
  local coord_sorted_bam="${BAM_BWA_DIR}/${sample_id}.bwa.coord_sorted.bam"
  local markdup_bam="${BAM_BWA_DIR}/${sample_id}.bwa.markdup.sorted.bam"
  local log_file="${ALIGN_BWA_DIR}/${sample_id}.bwa.log"

  echo "[INFO] Running BWA-MEM for ${sample_id}..."

  bwa mem \
    -t "$THREADS" \
    -R "@RG\tID:${sample_id}\tSM:${sample_id}\tPL:ILLUMINA\tLB:${sample_id}\tPU:${sample_id}" \
    "$GENOME_FA" \
    "$r1" \
    "$r2" \
    2> "$log_file" \
    | samtools view -@ "$THREADS" -bS - \
    | samtools sort -@ "$THREADS" -n -o "$name_sorted_bam"

  samtools fixmate \
    -@ "$THREADS" \
    -m \
    "$name_sorted_bam" \
    "$fixmate_bam"

  samtools sort \
    -@ "$THREADS" \
    -o "$coord_sorted_bam" \
    "$fixmate_bam"

  samtools markdup \
    -@ "$THREADS" \
    "$coord_sorted_bam" \
    "$markdup_bam"

  samtools index -@ "$THREADS" "$markdup_bam"

  rm -f "$name_sorted_bam" "$fixmate_bam" "$coord_sorted_bam"
}

run_bam_stats() {
  local bam_file="$1"
  local prefix="$2"

  echo "[INFO] Generating BAM statistics for ${prefix}..."

  samtools flagstat \
    -@ "$THREADS" \
    "$bam_file" \
    > "${prefix}.flagstat.txt"

  samtools idxstats \
    "$bam_file" \
    > "${prefix}.idxstats.txt"
}

run_fragment_size_qc() {
  echo "[INFO] Generating fragment size plot..."

  bamPEFragmentSize \
    --bamfiles \
      "$CONTROL_BT2_BAM" \
      "$ETO_BT2_BAM" \
    --histogram "${QC_DIR}/fragment_size.png" \
    --maxFragmentLength 1000 \
    --samplesLabel control ETO-L189 \
    --numberOfProcessors "$THREADS"
}

run_bam_coverage_sample() {
  local sample_id="$1"
  local in_bam="${BAM_BT2_DIR}/${sample_id}.bowtie2.sorted.bam"
  local out_rpkm_bw="${BW_DIR}/${sample_id}.RPKM.bw"
  local out_cpm_bw="${BW_DIR}/${sample_id}.CPM.bw"

  echo "[INFO] Generating bigWig for ${sample_id} using RPKM..."

  bamCoverage \
    -b "$in_bam" \
    -o "$out_rpkm_bw" \
    --normalizeUsing RPKM \
    --binSize 10 \
    --extendReads \
    -p "$THREADS"

  echo "[INFO] Generating bigWig for ${sample_id} using CPM..."

  bamCoverage \
    -b "$in_bam" \
    -o "$out_cpm_bw" \
    --normalizeUsing CPM \
    --binSize 10 \
    --extendReads \
    -p "$THREADS"
}

main() {
  enter_project_root
  prepare_directories
  check_dependencies
  check_input_files

  build_bowtie2_index
  build_bwa_index

  run_bowtie2_sample "$CONTROL_ID" "$CONTROL_R1" "$CONTROL_R2"
  run_bowtie2_sample "$ETO_ID" "$ETO_R1" "$ETO_R2"

  run_bwa_sample "$CONTROL_ID" "$CONTROL_R1" "$CONTROL_R2"
  run_bwa_sample "$ETO_ID" "$ETO_R1" "$ETO_R2"

  run_bam_stats "$CONTROL_BT2_BAM" "${BAM_BT2_DIR}/${CONTROL_ID}.bowtie2"
  run_bam_stats "$ETO_BT2_BAM" "${BAM_BT2_DIR}/${ETO_ID}.bowtie2"
  run_bam_stats "$CONTROL_BWA_BAM" "${BAM_BWA_DIR}/${CONTROL_ID}.bwa"
  run_bam_stats "$ETO_BWA_BAM" "${BAM_BWA_DIR}/${ETO_ID}.bwa"

  run_fragment_size_qc
  run_bam_coverage_sample "$CONTROL_ID"
  run_bam_coverage_sample "$ETO_ID"

  echo "[INFO] Alignment finished successfully."
}

main "$@"
