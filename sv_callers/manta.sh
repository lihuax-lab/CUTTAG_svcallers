#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/common.sh"

REF="${REF:-$GENOME_FA}"
CONTROL_BAM="${CONTROL_BAM:-$CONTROL_BWA_BAM}"
ETO_BAM="${ETO_BAM:-$ETO_BWA_BAM}"
OUTDIR="${OUTDIR:-$SV_DIR}"

: "${REF:?REF is not set}"
: "${CONTROL_BAM:?CONTROL_BAM is not set}"
: "${ETO_BAM:?ETO_BAM is not set}"
: "${OUTDIR:?OUTDIR is not set}"

MANTA_OUTDIR="${OUTDIR}/manta"
MANTA_LOGDIR="${MANTA_OUTDIR}/logs"
MANTA_RUN_DIR="${MANTA_OUTDIR}/run"

DOCKER_IMAGE="${MANTA_DOCKER_IMAGE:-dceoy/manta:latest}"
DOCKER_PLATFORM="${DOCKER_PLATFORM:-linux/amd64}"
MANTA_MODE="${MANTA_MODE:-somatic}"

prepare_directories() {
  mkdir -p "$MANTA_OUTDIR" "$MANTA_LOGDIR"
}

to_host_path() {
  local path="$1"

  if [[ "$path" = /* ]]; then
    echo "$path"
  else
    echo "${PROJECT_DIR}/${path#./}"
  fi
}

to_docker_path() {
  local path="$1"
  local host_path

  host_path="$(to_host_path "$path")"

  case "$host_path" in
    "$PROJECT_DIR"/*)
      echo "/work/${host_path#"$PROJECT_DIR"/}"
      ;;
    "$PROJECT_DIR")
      echo "/work"
      ;;
    *)
      echo "[ERROR] Path is outside PROJECT_DIR: $host_path" >&2
      exit 1
      ;;
  esac
}

docker_run_manta_config() {
  docker run \
    --rm \
    --platform "$DOCKER_PLATFORM" \
    -v "${PROJECT_DIR}:/work" \
    -w /work \
    "$DOCKER_IMAGE" \
    "$@"
}

docker_run_manta_workflow() {
  docker run \
    --rm \
    --platform "$DOCKER_PLATFORM" \
    -v "${PROJECT_DIR}:/work" \
    -w /work \
    --entrypoint "" \
    "$DOCKER_IMAGE" \
    "$@"
}

run_manta_config() {
  local docker_ref
  local docker_control_bam
  local docker_eto_bam
  local docker_run_dir

  docker_ref="$(to_docker_path "$REF")"
  docker_control_bam="$(to_docker_path "$CONTROL_BAM")"
  docker_eto_bam="$(to_docker_path "$ETO_BAM")"
  docker_run_dir="$(to_docker_path "$MANTA_RUN_DIR")"

  echo "[INFO] Configuring Manta workflow..."
  echo "[INFO] Manta mode: $MANTA_MODE"

  rm -rf "$(to_host_path "$MANTA_RUN_DIR")"

  if [[ "$MANTA_MODE" == "somatic" ]]; then
    docker_run_manta_config \
      --referenceFasta "$docker_ref" \
      --normalBam "$docker_control_bam" \
      --tumorBam "$docker_eto_bam" \
      --runDir "$docker_run_dir" \
      > "${MANTA_LOGDIR}/manta.config.stdout.log" \
      2> "${MANTA_LOGDIR}/manta.config.stderr.log"
  elif [[ "$MANTA_MODE" == "joint" ]]; then
    docker_run_manta_config \
      --referenceFasta "$docker_ref" \
      --bam "$docker_control_bam" \
      --bam "$docker_eto_bam" \
      --runDir "$docker_run_dir" \
      > "${MANTA_LOGDIR}/manta.config.stdout.log" \
      2> "${MANTA_LOGDIR}/manta.config.stderr.log"
  else
    echo "[ERROR] Unsupported MANTA_MODE: $MANTA_MODE" >&2
    echo "[ERROR] Supported values: somatic, joint" >&2
    exit 1
  fi
}

run_manta_workflow() {
  local docker_run_dir

  docker_run_dir="$(to_docker_path "$MANTA_RUN_DIR")"

  echo "[INFO] Running Manta workflow..."

  docker_run_manta_workflow \
    "${docker_run_dir}/runWorkflow.py" \
    -j "$THREADS" \
    > "${MANTA_LOGDIR}/manta.workflow.stdout.log" \
    2> "${MANTA_LOGDIR}/manta.workflow.stderr.log"
}

main() {
  enter_project_root
  prepare_directories

  echo "[INFO] Running Manta..."

  run_manta_config
  run_manta_workflow

  echo "[INFO] Manta finished."
  echo "[INFO] Manta run directory: $MANTA_RUN_DIR"

  if [[ "$MANTA_MODE" == "somatic" ]]; then
    echo "[INFO] Main result: ${MANTA_RUN_DIR}/results/variants/somaticSV.vcf.gz"
  else
    echo "[INFO] Main result: ${MANTA_RUN_DIR}/results/variants/diploidSV.vcf.gz"
  fi
}

main "$@"
