#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/common.sh"

SV_COMPARE_DISTANCE="${SV_COMPARE_DISTANCE:-500}"
SV_COMPARE_MIN_RECIPROCAL_OVERLAP="${SV_COMPARE_MIN_RECIPROCAL_OVERLAP:-0.5}"
SV_COMPARE_MIN_INS_LENGTH_RATIO="${SV_COMPARE_MIN_INS_LENGTH_RATIO:-0.5}"

main() {
  enter_project_root

  python3 "${SCRIPT_DIR}/compare_sv_vcfs.py" \
    --input-dir "$SV_SUMMARY_DIR" \
    --output-dir "$SV_COMPARE_DIR" \
    --distance "$SV_COMPARE_DISTANCE" \
    --min-reciprocal-overlap "$SV_COMPARE_MIN_RECIPROCAL_OVERLAP" \
    --min-ins-length-ratio "$SV_COMPARE_MIN_INS_LENGTH_RATIO"
}

main "$@"
