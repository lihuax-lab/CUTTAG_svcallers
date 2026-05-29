#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/common.sh"

STEPS="qc,align,peaks,sv"
RUN_BROAD="${RUN_BROAD:-0}"
SV_CALLERS="${SV_CALLERS:-manta}"
MANTA_MODE="${MANTA_MODE:-somatic}"
PIPELINE_LOG_DIR="${PIPELINE_LOG_DIR:-logs/pipeline}"
SV_COMPARE_DISTANCE="${SV_COMPARE_DISTANCE:-500}"
SV_COMPARE_MIN_RECIPROCAL_OVERLAP="${SV_COMPARE_MIN_RECIPROCAL_OVERLAP:-0.5}"

usage() {
  cat <<EOF
Usage: bash main.sh [options]

Options:
  --steps LIST        Comma-separated steps: qc,align,peaks,sv,compare,all (default: all)
  --threads N         Number of threads (default: ${THREADS})
  --run-broad         Also run MACS3 broad peak calling
  --sv-callers LIST   Comma-separated SV callers: manta,delly,lumpy,all,none (default: manta)
  --manta-mode MODE   Manta mode: somatic or joint (default: somatic)
  --project-dir DIR   Project root directory (default: current working directory)
  --no-filter-mt      Disable mitochondrial/NUMT read filtering during alignment
  --mt-exclude-bed FILE
                      Use a precomputed mitochondrial exclusion BED
  --skip-align-qc     Skip fragment size QC and bigWig generation during alignment
  --sv-summary-dir DIR
                      Directory with VCF files for compare step (default: ${SV_SUMMARY_DIR})
  --compare-out DIR   Output directory for compare step (default: ${SV_COMPARE_DIR})
  --compare-distance N
                      Breakpoint distance tolerance in bp (default: ${SV_COMPARE_DISTANCE})
  --compare-min-ro X  Minimum reciprocal overlap for interval SVs (default: ${SV_COMPARE_MIN_RECIPROCAL_OVERLAP})
  -h, --help          Show this help
EOF
}

normalize_list() {
  local value="$1"
  echo "${value// /}" | tr '[:upper:]' '[:lower:]'
}

has_item() {
  local list=",$1,"
  local item="$2"
  [[ "$list" == *",$item,"* ]]
}

parse_args() {
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --steps)
        STEPS="$(normalize_list "${2:?Missing value for --steps}")"
        shift 2
        ;;
      --threads)
        THREADS="${2:?Missing value for --threads}"
        shift 2
        ;;
      --run-broad)
        RUN_BROAD=1
        shift
        ;;
      --sv-callers)
        SV_CALLERS="$(normalize_list "${2:?Missing value for --sv-callers}")"
        shift 2
        ;;
      --manta-mode)
        MANTA_MODE="${2:?Missing value for --manta-mode}"
        shift 2
        ;;
      --project-dir)
        PROJECT_DIR="${2:?Missing value for --project-dir}"
        shift 2
        ;;
      --sv-summary-dir)
        SV_SUMMARY_DIR="${2:?Missing value for --sv-summary-dir}"
        shift 2
        ;;
      --compare-out)
        SV_COMPARE_DIR="${2:?Missing value for --compare-out}"
        shift 2
        ;;
      --compare-distance)
        SV_COMPARE_DISTANCE="${2:?Missing value for --compare-distance}"
        shift 2
        ;;
      --compare-min-ro)
        SV_COMPARE_MIN_RECIPROCAL_OVERLAP="${2:?Missing value for --compare-min-ro}"
        shift 2
        ;;
      --no-filter-mt)
        FILTER_MT=0
        shift
        ;;
      --mt-exclude-bed)
        MT_EXCLUDE_BED="${2:?Missing value for --mt-exclude-bed}"
        shift 2
        ;;
      --skip-align-qc)
        RUN_ALIGNMENT_QC=0
        shift
        ;;
      -h|--help)
        usage
        exit 0
        ;;
      *)
        echo "[ERROR] Unknown option: $1" >&2
        usage >&2
        exit 1
        ;;
    esac
  done

  if [[ "$STEPS" == "all" ]]; then
    STEPS="qc,align,peaks,sv"
  fi

  if [[ "$SV_CALLERS" == "all" ]]; then
    SV_CALLERS="delly,lumpy,manta"
  elif [[ "$SV_CALLERS" == "none" ]]; then
    SV_CALLERS=""
  fi
}

validate_args() {
  if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] --threads must be a positive integer." >&2
    exit 1
  fi

  if ! [[ "$SV_COMPARE_DISTANCE" =~ ^[0-9]+$ ]]; then
    echo "[ERROR] --compare-distance must be a non-negative integer." >&2
    exit 1
  fi

  if ! [[ "$SV_COMPARE_MIN_RECIPROCAL_OVERLAP" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)$ ]]; then
    echo "[ERROR] --compare-min-ro must be a numeric value." >&2
    exit 1
  fi

  local step
  IFS=',' read -r -a step_array <<< "$STEPS"
  for step in "${step_array[@]}"; do
    case "$step" in
      qc|align|peaks|sv|compare) ;;
      *)
        echo "[ERROR] Unsupported step: $step" >&2
        exit 1
        ;;
    esac
  done

  local caller
  IFS=',' read -r -a caller_array <<< "$SV_CALLERS"
  for caller in "${caller_array[@]}"; do
    [[ -z "$caller" ]] && continue
    case "$caller" in
      delly|lumpy|manta) ;;
      *)
        echo "[ERROR] Unsupported SV caller: $caller" >&2
        exit 1
        ;;
    esac
  done

  case "$MANTA_MODE" in
    somatic|joint) ;;
    *)
      echo "[ERROR] Unsupported Manta mode: $MANTA_MODE" >&2
      exit 1
      ;;
  esac
}

run_step() {
  local name="$1"
  local script="$2"
  local log_file="${PIPELINE_LOG_DIR}/${name}.log"

  check_script "$script"
  mkdir -p "$PIPELINE_LOG_DIR"

  echo "[INFO] Running ${name}..."

  if bash "$script" > "$log_file" 2>&1; then
    echo "[INFO] Finished ${name}. Log: ${log_file}"
  else
    echo "[ERROR] ${name} failed. Check log: ${log_file}" >&2
    exit 1
  fi
}

export_pipeline_env() {
  export PROJECT_DIR THREADS RUN_BROAD MANTA_MODE
  export SV_SUMMARY_DIR SV_COMPARE_DIR
  export SV_COMPARE_DISTANCE SV_COMPARE_MIN_RECIPROCAL_OVERLAP
  export RUN_ALIGNMENT_QC FILTER_MT MT_EXCLUDE_BED MT_GENE_REGEX MT_FILTER_PADDING

  RUN_DELLY=0
  RUN_LUMPY=0
  RUN_MANTA=0

  if has_item "$SV_CALLERS" "delly"; then
    RUN_DELLY=1
  fi
  if has_item "$SV_CALLERS" "lumpy"; then
    RUN_LUMPY=1
  fi
  if has_item "$SV_CALLERS" "manta"; then
    RUN_MANTA=1
  fi

  export RUN_DELLY RUN_LUMPY RUN_MANTA
}

main() {
  parse_args "$@"
  validate_args
  export_pipeline_env
  enter_project_root

  if has_item "$STEPS" "qc"; then
    run_step "qc" "${SCRIPT_DIR}/qc.sh"
  fi
  if has_item "$STEPS" "align"; then
    run_step "align" "${SCRIPT_DIR}/align.sh"
  fi
  if has_item "$STEPS" "peaks"; then
    run_step "peaks" "${SCRIPT_DIR}/peaks.sh"
  fi
  if has_item "$STEPS" "sv"; then
    run_step "sv" "${SCRIPT_DIR}/sv.sh"
  fi
  if has_item "$STEPS" "compare"; then
    run_step "compare" "${SCRIPT_DIR}/compare_sv.sh"
  fi

  echo "[INFO] Pipeline finished successfully."
}

main "$@"
