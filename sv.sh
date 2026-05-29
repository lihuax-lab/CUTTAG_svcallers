#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/common.sh"

REF="${REF:-$GENOME_FA}"
CONTROL_BAM="${SV_CONTROL_BAM:-$CONTROL_BWA_BAM}"
ETO_BAM="${SV_ETO_BAM:-$ETO_BWA_BAM}"
OUTDIR="${OUTDIR:-$SV_DIR}"
LOGDIR="${LOGDIR:-${OUTDIR}/logs}"

RUN_DELLY="${RUN_DELLY:-1}"
RUN_LUMPY="${RUN_LUMPY:-1}"
RUN_MANTA="${RUN_MANTA:-1}"
MANTA_DOCKER_IMAGE="${MANTA_DOCKER_IMAGE:-dceoy/manta:latest}"

CALLER_DIR="${SCRIPT_DIR}/sv_callers"
DELLY_SCRIPT="${CALLER_DIR}/delly.sh"
LUMPY_SCRIPT="${CALLER_DIR}/lumpy.sh"
MANTA_SCRIPT="${CALLER_DIR}/manta.sh"

prepare_directories() {
  mkdir -p "$OUTDIR" "$LOGDIR"
}

prepare_sv_reference_index() {
  if [[ ! -f "${REF}.fai" ]]; then
    echo "[INFO] Reference index not found. Running samtools faidx..."
    samtools faidx "$REF"
  else
    echo "[INFO] Reference index already exists."
  fi
}

run_caller_script() {
  local name="$1"
  local script="$2"
  local stdout_log="${LOGDIR}/${name}.stdout.log"
  local stderr_log="${LOGDIR}/${name}.stderr.log"

  echo "[INFO] Running ${name}..."

  bash "$script" \
    > "$stdout_log" \
    2> "$stderr_log"

  echo "[INFO] ${name} finished."
}

check_dependencies() {
  echo "[INFO] Checking commands..."
  check_command samtools
  check_command bcftools

  if [[ "$RUN_DELLY" -eq 1 ]]; then
    check_command delly
    check_script "$DELLY_SCRIPT"
  fi

  if [[ "$RUN_LUMPY" -eq 1 ]]; then
    check_command lumpyexpress
    check_script "$LUMPY_SCRIPT"
  fi

  if [[ "$RUN_MANTA" -eq 1 ]]; then
    check_command docker
    check_script "$MANTA_SCRIPT"

    if ! docker info >/dev/null 2>&1; then
      echo "[ERROR] Docker is required for Manta but is not accessible." >&2
      echo "[ERROR] Start Docker or run this pipeline in an environment that can access the Docker socket." >&2
      exit 1
    fi

    echo "[INFO] Checking Manta Docker image..."
    if ! docker image inspect "$MANTA_DOCKER_IMAGE" >/dev/null 2>&1; then
      echo "[INFO] Manta Docker image not found locally. Pulling..."
      if ! docker pull "$MANTA_DOCKER_IMAGE"; then
        echo "[ERROR] Failed to pull Manta Docker image: $MANTA_DOCKER_IMAGE" >&2
        echo "[ERROR] Pull the image manually or set MANTA_DOCKER_IMAGE to an available local image." >&2
        exit 1
      fi
    fi
  fi
}

check_input_files() {
  echo "[INFO] Checking input files..."
  check_file "$REF"
  check_file "$CONTROL_BAM"
  check_file "$ETO_BAM"
}

export_sv_env() {
  export THREADS
  export REF
  export CONTROL_BAM
  export ETO_BAM
  export OUTDIR
  export LOGDIR
  export PROJECT_DIR
  export PREFIX
  export MANTA_DOCKER_IMAGE
}

main() {
  enter_project_root
  prepare_directories
  export_sv_env

  check_dependencies
  check_input_files

  prepare_sv_reference_index
  prepare_bam_index "$CONTROL_BAM"
  prepare_bam_index "$ETO_BAM"

  echo "[INFO] Starting SV caller workflow..."

  if [[ "$RUN_DELLY" -eq 1 ]]; then
    run_caller_script "delly" "$DELLY_SCRIPT"
  else
    echo "[INFO] Skipping DELLY."
  fi

  if [[ "$RUN_LUMPY" -eq 1 ]]; then
    run_caller_script "lumpy" "$LUMPY_SCRIPT"
  else
    echo "[INFO] Skipping LUMPY."
  fi

  if [[ "$RUN_MANTA" -eq 1 ]]; then
    run_caller_script "manta" "$MANTA_SCRIPT"
  else
    echo "[INFO] Skipping Manta."
  fi

  echo "[INFO] SV caller workflow finished successfully."
}

main "$@"
