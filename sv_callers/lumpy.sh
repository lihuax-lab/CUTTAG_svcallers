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
LUMPY_CONFIG="${OUTDIR}/lumpyexpress.python2.config"

CONTROL_DISCORDANTS="${TMPDIR}/${CONTROL_ID}.discordants.bam"
ETO_DISCORDANTS="${TMPDIR}/${ETO_ID}.discordants.bam"
CONTROL_SPLITTERS="${TMPDIR}/${CONTROL_ID}.splitters.bam"
ETO_SPLITTERS="${TMPDIR}/${ETO_ID}.splitters.bam"
RAW_VCF="${OUTDIR}/${PREFIX}.lumpy.raw.vcf"

LUMPY_CONDA_ENV="${LUMPY_CONDA_ENV:-}"
LUMPY_SCRIPTS_DIR="${LUMPY_SCRIPTS_DIR:-}"

prepare_directories() {
  mkdir -p "$OUTDIR" "$LOGDIR" "$TMPDIR"
}

resolve_lumpy_python() {
  local python_cmd="${LUMPY_PYTHON:-}"

  if [[ -z "$python_cmd" && -n "$LUMPY_CONDA_ENV" ]]; then
    python_cmd="${LUMPY_CONDA_ENV}/bin/python2"
  fi

  python_cmd="${python_cmd:-python2}"

  if [[ -x "$python_cmd" ]]; then
    echo "$python_cmd"
    return
  fi

  if command -v "$python_cmd" >/dev/null 2>&1; then
    command -v "$python_cmd"
    return
  fi

  echo "[ERROR] Command not found: $python_cmd" >&2
  echo "[ERROR] LUMPY requires Python 2 with pysam and numpy. Set LUMPY_PYTHON=/path/to/python2 or LUMPY_CONDA_ENV=/path/to/env." >&2
  exit 1
}

resolve_lumpy_scripts_dir() {
  local scripts_dir="${LUMPY_SCRIPTS_DIR:-}"
  local pairend_distro

  if [[ -n "$scripts_dir" ]]; then
    scripts_dir="${scripts_dir%/}"
    if [[ -d "$scripts_dir" && -f "${scripts_dir}/pairend_distro.py" ]]; then
      cd "$scripts_dir" && pwd -P
      return
    fi

    echo "[ERROR] LUMPY_SCRIPTS_DIR is invalid: $LUMPY_SCRIPTS_DIR" >&2
    echo "[ERROR] It must point to the lumpy-sv scripts directory containing pairend_distro.py." >&2
    exit 1
  fi

  pairend_distro="$(command -v pairend_distro.py || true)"
  if [[ -n "$pairend_distro" ]]; then
    cd "$(dirname "$pairend_distro")" && pwd -P
    return
  fi

  echo "[ERROR] Unable to locate LUMPY helper scripts." >&2
  echo "[ERROR] Add the lumpy-sv scripts directory to PATH or set LUMPY_SCRIPTS_DIR=/path/to/lumpy-sv/scripts." >&2
  exit 1
}

ensure_lumpy_scripts_dir() {
  LUMPY_SCRIPTS_DIR="$(resolve_lumpy_scripts_dir)"
  export LUMPY_SCRIPTS_DIR

  case ":$PATH:" in
    *":${LUMPY_SCRIPTS_DIR}:"*) ;;
    *) export PATH="${LUMPY_SCRIPTS_DIR}:$PATH" ;;
  esac
}

check_lumpy_python_modules() {
  local python_bin="$1"
  local missing_modules=()
  local module

  for module in pysam numpy; do
    if ! "$python_bin" -c "import ${module}" >/dev/null 2>&1; then
      missing_modules+=("$module")
    fi
  done

  if ((${#missing_modules[@]} > 0)); then
    echo "[ERROR] Missing Python 2 module(s) for LUMPY: ${missing_modules[*]}" >&2
    echo "[ERROR] Install them into $python_bin, or set LUMPY_PYTHON=/path/to/python2 with these modules available." >&2
    exit 1
  fi
}

check_dependencies() {
  echo "[INFO] Checking commands..."
  check_command samtools
  check_command lumpy
  check_command lumpyexpress
  ensure_lumpy_scripts_dir
  check_command extractSplitReads_BwaMem
  check_file "${LUMPY_SCRIPTS_DIR}/pairend_distro.py"
  check_file "${LUMPY_SCRIPTS_DIR}/bamkit/bamlibs.py"
  check_file "${LUMPY_SCRIPTS_DIR}/bamkit/bamfilterrg.py"
  check_file "${LUMPY_SCRIPTS_DIR}/bamkit/bamgroupreads.py"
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

prepare_lumpy_config() {
  local python_bin="${1:-}"
  local lumpy_bin
  local samblaster_bin
  local sambamba_bin
  local samtools_bin
  local hexdump_bin

  if [[ -z "$python_bin" ]]; then
    python_bin="$(resolve_lumpy_python)"
  fi
  ensure_lumpy_scripts_dir

  lumpy_bin="$(command -v lumpy || true)"
  samblaster_bin="$(command -v samblaster || true)"
  sambamba_bin="$(command -v sambamba || true)"
  samtools_bin="$(command -v samtools || true)"
  hexdump_bin="$(command -v hexdump || true)"

  cat > "$LUMPY_CONFIG" <<EOF
#!/usr/bin/env bash

LUMPY_HOME="${LUMPY_SCRIPTS_DIR%/scripts}"
HEXDUMP="${hexdump_bin}"
LUMPY="${lumpy_bin}"
SAMBLASTER="${samblaster_bin}"
SAMBAMBA="${sambamba_bin}"
SAMTOOLS="${samtools_bin}"
PYTHON="${python_bin}"
PAIREND_DISTRO="${LUMPY_SCRIPTS_DIR}/pairend_distro.py"
BAMGROUPREADS="${LUMPY_SCRIPTS_DIR}/bamkit/bamgroupreads.py"
BAMFILTERRG="${LUMPY_SCRIPTS_DIR}/bamkit/bamfilterrg.py"
BAMLIBS="${LUMPY_SCRIPTS_DIR}/bamkit/bamlibs.py"
EOF
}

run_lumpy() {
  local python_bin="${1:-}"

  echo "[INFO] Running LUMPY SV calling..."

  if [[ -z "$python_bin" ]]; then
    python_bin="$(resolve_lumpy_python)"
  fi

  check_lumpy_python_modules "$python_bin"
  prepare_lumpy_config "$python_bin"

  lumpyexpress \
    -B "${CONTROL_BAM},${ETO_BAM}" \
    -S "${CONTROL_SPLITTERS},${ETO_SPLITTERS}" \
    -D "${CONTROL_DISCORDANTS},${ETO_DISCORDANTS}" \
    -K "$LUMPY_CONFIG" \
    -o "$RAW_VCF" \
    > "${LOGDIR}/lumpy.call.stdout.log" \
    2> "${LOGDIR}/lumpy.call.stderr.log"
}

main() {
  local lumpy_python
  lumpy_python="$(resolve_lumpy_python)"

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

  run_lumpy "$lumpy_python"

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
