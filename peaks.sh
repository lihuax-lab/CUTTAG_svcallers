#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/common.sh"

CONTROL_BAM="${PEAK_CONTROL_BAM:-$CONTROL_BT2_BAM}"
ETO_BAM="${PEAK_ETO_BAM:-$ETO_BT2_BAM}"

NARROW_DIR="${PEAK_DIR}/narrow"
BROAD_DIR="${PEAK_DIR}/broad"
LOG_DIR="${LOG_DIR:-logs/peaks}"

CONTROL_BW_CPM="${BW_DIR}/${CONTROL_ID}.CPM.bw"
ETO_BW_CPM="${BW_DIR}/${ETO_ID}.CPM.bw"
LOG2_BW="${BW_DIR}/${ETO_ID}_vs_${CONTROL_ID}.log2.CPM.bw"

UNION_NARROW_BED="${NARROW_DIR}/union.narrow.bed"
RAW_COUNTS="${COUNT_DIR}/union.narrow.raw_counts.tsv"
QUANT_COUNTS="${COUNT_DIR}/union.narrow.quant.tsv"
SORTED_QUANT_COUNTS="${COUNT_DIR}/union.narrow.quant.sorted_desc.tsv"

RUN_BROAD="${RUN_BROAD:-0}"

prepare_directories() {
  mkdir -p \
    "$NARROW_DIR" \
    "$BROAD_DIR" \
    "$BW_DIR" \
    "$COUNT_DIR" \
    "$LOG_DIR"
}

check_dependencies() {
  check_command samtools
  check_command macs3
  check_command bedtools
  check_command bamCoverage
  check_command bigwigCompare
}

check_input_files() {
  check_file "$GENOME_FA"
  check_file "$CONTROL_BAM"
  check_file "$ETO_BAM"
}

get_effective_genome_size() {
  awk '{sum += $2} END {print sum}' "${GENOME_FA}.fai"
}

call_narrow_peak_sample() {
  local sample_id="$1"
  local bam_file="$2"
  local effective_genome_size="$3"

  echo "[INFO] Calling narrow peaks for ${sample_id}..."

  macs3 callpeak \
    -t "$bam_file" \
    -f BAMPE \
    -g "$effective_genome_size" \
    -n "$sample_id" \
    --outdir "$NARROW_DIR" \
    -q 0.01 \
    > "${LOG_DIR}/${sample_id}.narrow.macs3.stdout.log" \
    2> "${LOG_DIR}/${sample_id}.narrow.macs3.stderr.log"
}

call_broad_peak_sample() {
  local sample_id="$1"
  local bam_file="$2"
  local effective_genome_size="$3"

  echo "[INFO] Calling broad peaks for ${sample_id}..."

  macs3 callpeak \
    -t "$bam_file" \
    -f BAMPE \
    -g "$effective_genome_size" \
    -n "${sample_id}.broad" \
    --outdir "$BROAD_DIR" \
    --broad \
    --broad-cutoff 0.1 \
    > "${LOG_DIR}/${sample_id}.broad.macs3.stdout.log" \
    2> "${LOG_DIR}/${sample_id}.broad.macs3.stderr.log"
}

build_union_narrow_peaks() {
  echo "[INFO] Building union narrow peak set..."

  cat \
    "${NARROW_DIR}/${CONTROL_ID}_peaks.narrowPeak" \
    "${NARROW_DIR}/${ETO_ID}_peaks.narrowPeak" \
    | LC_ALL=C sort -k1,1 -k2,2n \
    | bedtools merge -d 100 \
    > "$UNION_NARROW_BED"
}

compare_bigwig_log2() {
  echo "[INFO] Generating log2 bigWig comparison..."

  bigwigCompare \
    -b1 "$ETO_BW_CPM" \
    -b2 "$CONTROL_BW_CPM" \
    --operation log2 \
    --pseudocount 1 \
    -o "$LOG2_BW" \
    -p "$THREADS" \
    > "${LOG_DIR}/bigwigCompare.stdout.log" \
    2> "${LOG_DIR}/bigwigCompare.stderr.log"
}

count_reads_in_union_peaks() {
  echo "[INFO] Counting reads in union narrow peaks..."

  bedtools multicov \
    -bams "$CONTROL_BAM" "$ETO_BAM" \
    -bed "$UNION_NARROW_BED" \
    > "$RAW_COUNTS"
}

calculate_log2fc() {
  echo "[INFO] Calculating log2FC..."

  awk 'BEGIN{
    OFS="\t";
    print "chrom","start","end","width","control_count","eto_count","log2FC"
  }
  {
    width=$3-$2;
    control=$4;
    eto=$5;
    log2fc=log((eto+1)/(control+1))/log(2);
    print $1,$2,$3,width,control,eto,log2fc
  }' "$RAW_COUNTS" \
  > "$QUANT_COUNTS"

  {
    head -n 1 "$QUANT_COUNTS"
    tail -n +2 "$QUANT_COUNTS" | sort -t $'\t' -k7,7gr
  } > "$SORTED_QUANT_COUNTS"
}

print_top_candidates() {
  echo "[INFO] Top candidate regions with total count >= 10:"

  awk '
    NR > 1 && ($5 + $6) >= 10 {
      print $1 ":" $2 "-" $3
      n++
      if (n >= 20) {
        exit 0
      }
    }
  ' "$SORTED_QUANT_COUNTS"
}

sort_gtf() {
  local input_gtf="$1"
  local output_gtf="${input_gtf%.gtf}.sorted.gtf"

  echo "[INFO] Sorting GTF..."

  {
    grep '^#' "$input_gtf" || true
    grep -v '^#' "$input_gtf" | LC_ALL=C sort -t $'\t' -k1,1 -k4,4n -k5,5n
  } > "$output_gtf"
}

main() {
  enter_project_root
  prepare_directories
  check_dependencies
  check_input_files

  prepare_reference_index
  prepare_bam_index "$CONTROL_BAM"
  prepare_bam_index "$ETO_BAM"

  local effective_genome_size
  effective_genome_size="$(get_effective_genome_size)"
  echo "[INFO] Effective genome size: ${effective_genome_size}"

  call_narrow_peak_sample "$CONTROL_ID" "$CONTROL_BAM" "$effective_genome_size"
  call_narrow_peak_sample "$ETO_ID" "$ETO_BAM" "$effective_genome_size"

  if [[ "$RUN_BROAD" -eq 1 ]]; then
    call_broad_peak_sample "$CONTROL_ID" "$CONTROL_BAM" "$effective_genome_size"
    call_broad_peak_sample "$ETO_ID" "$ETO_BAM" "$effective_genome_size"
  fi

  build_union_narrow_peaks
  compare_bigwig_log2
  count_reads_in_union_peaks
  calculate_log2fc
  print_top_candidates

  echo "[INFO] Peak analysis finished successfully."
}

main "$@"
