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

  if [[ "${RUN_ALIGNMENT_QC:-1}" == "1" ]]; then
    check_command bamPEFragmentSize
    check_command bamCoverage
  fi

  if [[ "${FILTER_MT:-1}" == "1" ]]; then
    check_command bedtools
  fi
}

check_input_files() {
  check_file "$GENOME_FA"
  check_file "$CONTROL_R1"
  check_file "$CONTROL_R2"
  check_file "$ETO_R1"
  check_file "$ETO_R2"

  if [[ "${FILTER_MT:-1}" == "1" && ! -s "$MT_EXCLUDE_BED" ]]; then
    check_file "$ANNOT_GTF"
  fi
}

filter_mt_enabled() {
  [[ "${FILTER_MT:-1}" == "1" ]]
}

build_mt_exclude_bed() {
  if ! filter_mt_enabled; then
    return 0
  fi

  prepare_reference_index

  if [[ -s "$MT_EXCLUDE_BED" ]]; then
    echo "[INFO] MT exclusion BED already exists: $MT_EXCLUDE_BED"
    return 0
  fi

  echo "[INFO] Building MT exclusion BED: $MT_EXCLUDE_BED"

  mkdir -p "$(dirname "$MT_EXCLUDE_BED")"

  local raw_bed
  raw_bed="$(mktemp "${MT_EXCLUDE_BED}.raw.XXXXXX")"

  awk 'BEGIN{OFS="\t"}
    $1 ~ /^(chr)?M(T)?$/ || tolower($1) ~ /mitochond/ || $1 == "NC_012920.1" {
      print $1, 0, $2, "mt_contig"
    }
  ' "${GENOME_FA}.fai" > "$raw_bed"

  awk -v re="$MT_GENE_REGEX" 'BEGIN{FS=OFS="\t"}
    $0 !~ /^#/ && $3 == "gene" {
      gene=$9
      if (gene ~ /gene "/) {
        sub(/^.*gene "/, "", gene)
        sub(/".*$/, "", gene)
      } else {
        gene=""
      }

      gene_id=$9
      if (gene_id ~ /gene_id "/) {
        sub(/^.*gene_id "/, "", gene_id)
        sub(/".*$/, "", gene_id)
      } else {
        gene_id=""
      }

      description=$9
      if (description ~ /description "/) {
        sub(/^.*description "/, "", description)
        sub(/".*$/, "", description)
      } else {
        description=""
      }

      name=(gene != "" ? gene : gene_id)
      if (name ~ re || description ~ /MT-(ATP|CO|CYB|ND|RNR|T[[:alpha:]])/) {
        start=$4 - 1
        if (start < 0) {
          start=0
        }
        print $1, start, $5, name
      }
    }
  ' "$ANNOT_GTF" >> "$raw_bed"

  if [[ -s "$raw_bed" ]]; then
    if [[ "$MT_FILTER_PADDING" -gt 0 ]]; then
      bedtools slop \
        -i "$raw_bed" \
        -g "${GENOME_FA}.fai" \
        -b "$MT_FILTER_PADDING" \
        | cut -f1-3 \
        | LC_ALL=C sort -k1,1 -k2,2n \
        | bedtools merge -i - \
        > "$MT_EXCLUDE_BED"
    else
      cut -f1-3 "$raw_bed" \
        | LC_ALL=C sort -k1,1 -k2,2n \
        | bedtools merge -i - \
        > "$MT_EXCLUDE_BED"
    fi
  else
    : > "$MT_EXCLUDE_BED"
  fi

  rm -f "$raw_bed"

  local interval_count
  interval_count="$(wc -l < "$MT_EXCLUDE_BED" | tr -d ' ')"
  echo "[INFO] MT exclusion intervals: ${interval_count}"
}

filter_mt_bam() {
  local in_bam="$1"
  local out_bam="$2"
  local label="$3"
  local sort_mode="$4"

  if ! filter_mt_enabled || [[ ! -s "$MT_EXCLUDE_BED" ]]; then
    if [[ "$in_bam" != "$out_bam" ]]; then
      mv "$in_bam" "$out_bam"
    fi
    return 0
  fi

  local drop_names
  drop_names="$(mktemp "${out_bam}.mt_read_names.XXXXXX")"

  echo "[INFO] Filtering MT/NUMT-overlapping read pairs from ${label}..."

  bedtools intersect \
    -abam "$in_bam" \
    -b "$MT_EXCLUDE_BED" \
    -bed \
    | cut -f4 \
    | awk '{ print; sub(/\/[12]$/, "", $0); print }' \
    | LC_ALL=C sort -u \
    > "$drop_names"

  local drop_count
  drop_count="$(wc -l < "$drop_names" | tr -d ' ')"
  echo "[INFO] ${label}: removing ${drop_count} read names with MT/NUMT overlap."

  if [[ "$drop_count" -eq 0 ]]; then
    mv "$in_bam" "$out_bam"
  elif [[ "$sort_mode" == "name" ]]; then
    samtools view -@ "$THREADS" -h "$in_bam" \
      | awk -v names="$drop_names" '
          BEGIN {
            while ((getline name < names) > 0) {
              drop[name]=1
            }
          }
          /^@/ { print; next }
          !($1 in drop) { print }
        ' \
      | samtools view -@ "$THREADS" -b - \
      | samtools sort -@ "$THREADS" -n -o "$out_bam"
  else
    samtools view -@ "$THREADS" -h "$in_bam" \
      | awk -v names="$drop_names" '
          BEGIN {
            while ((getline name < names) > 0) {
              drop[name]=1
            }
          }
          /^@/ { print; next }
          !($1 in drop) { print }
        ' \
      | samtools view -@ "$THREADS" -b - \
      | samtools sort -@ "$THREADS" -o "$out_bam"
  fi

  rm -f "$drop_names"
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
  local unfiltered_bam="${BAM_BT2_DIR}/${sample_id}.bowtie2.unfiltered.sorted.bam"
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
    | samtools sort -@ "$THREADS" -o "$unfiltered_bam"

  filter_mt_bam "$unfiltered_bam" "$out_bam" "${sample_id} Bowtie2 BAM" "coord"

  samtools index -@ "$THREADS" "$out_bam"

  rm -f "$unfiltered_bam"
}

run_bwa_sample() {
  local sample_id="$1"
  local r1="$2"
  local r2="$3"
  local name_sorted_bam="${BAM_BWA_DIR}/${sample_id}.bwa.name_sorted.bam"
  local filtered_name_sorted_bam="${BAM_BWA_DIR}/${sample_id}.bwa.name_sorted.mt_filtered.bam"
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

  filter_mt_bam \
    "$name_sorted_bam" \
    "$filtered_name_sorted_bam" \
    "${sample_id} BWA name-sorted BAM" \
    "name"

  samtools fixmate \
    -@ "$THREADS" \
    -m \
    "$filtered_name_sorted_bam" \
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

  rm -f "$name_sorted_bam" "$filtered_name_sorted_bam" "$fixmate_bam" "$coord_sorted_bam"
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
  build_mt_exclude_bed

  run_bowtie2_sample "$CONTROL_ID" "$CONTROL_R1" "$CONTROL_R2"
  run_bowtie2_sample "$ETO_ID" "$ETO_R1" "$ETO_R2"

  run_bwa_sample "$CONTROL_ID" "$CONTROL_R1" "$CONTROL_R2"
  run_bwa_sample "$ETO_ID" "$ETO_R1" "$ETO_R2"

  run_bam_stats "$CONTROL_BT2_BAM" "${BAM_BT2_DIR}/${CONTROL_ID}.bowtie2"
  run_bam_stats "$ETO_BT2_BAM" "${BAM_BT2_DIR}/${ETO_ID}.bowtie2"
  run_bam_stats "$CONTROL_BWA_BAM" "${BAM_BWA_DIR}/${CONTROL_ID}.bwa"
  run_bam_stats "$ETO_BWA_BAM" "${BAM_BWA_DIR}/${ETO_ID}.bwa"

  if [[ "${RUN_ALIGNMENT_QC:-1}" == "1" ]]; then
    run_fragment_size_qc
    run_bam_coverage_sample "$CONTROL_ID"
    run_bam_coverage_sample "$ETO_ID"
  else
    echo "[INFO] Skipping alignment QC and bigWig generation."
  fi

  echo "[INFO] Alignment finished successfully."
}

main "$@"
