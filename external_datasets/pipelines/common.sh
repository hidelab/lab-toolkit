#!/usr/bin/env bash
# Shared helpers for external_datasets/pipelines/run_*.sh
# shellcheck disable=SC2034

set -euo pipefail

_PIPELINES_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "$_PIPELINES_DIR/.." && pwd)"
# Prefer SC_ROOT alias for older docs
SC_ROOT="$PKG_ROOT"
LIB="$PKG_ROOT/lib"

# shellcheck source=../lib/paths.sh
source "$LIB/paths.sh"

PYTHON="${PYTHON:-python}"
PROV_PY="$LIB/provenance.py"
CONVERT_PY="$LIB/convert_to_h5ad.py"
ADD_META_PY="$LIB/add_metadata.py"
CHECK_PY="$LIB/check_h5ad.py"
ATTACH_DUMITRU_PY="$LIB/attach_dumitru_metadata.py"
BUILD_THOMPSON_PY="$LIB/build_thompson_master_metadata.py"

export PYTHONPATH="${LIB}${PYTHONPATH:+:$PYTHONPATH}"

# --- flags populated by parse_pipeline_args ---
DO_DOWNLOAD=0
DO_STAGE=0
DO_CONVERT=0
DO_ATTACH=0
DO_CHECK=0
DRY_RUN=0
OVERWRITE=0
SKIP_DOWNLOAD=0

parse_pipeline_args() {
  local any_stage=0
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --download) DO_DOWNLOAD=1; any_stage=1 ;;
      --stage) DO_STAGE=1; any_stage=1 ;;
      --convert) DO_CONVERT=1; any_stage=1 ;;
      --attach-meta) DO_ATTACH=1; any_stage=1 ;;
      --check) DO_CHECK=1; any_stage=1 ;;
      --all)
        DO_DOWNLOAD=1; DO_STAGE=1; DO_CONVERT=1; DO_ATTACH=1; DO_CHECK=1
        any_stage=1
        ;;
      --skip-download) SKIP_DOWNLOAD=1 ;;
      --dry-run) DRY_RUN=1 ;;
      --overwrite) OVERWRITE=1 ;;
      -h|--help) return 2 ;;
      *)
        echo "Unknown argument: $1" >&2
        return 1
        ;;
    esac
    shift
  done
  if [[ "$any_stage" -eq 0 ]]; then
    # default: stage + convert + attach + check (no download)
    DO_STAGE=1; DO_CONVERT=1; DO_ATTACH=1; DO_CHECK=1
  fi
  if [[ "$SKIP_DOWNLOAD" -eq 1 ]]; then
    DO_DOWNLOAD=0
  fi
  return 0
}

# Usage in run_*.sh:
#   parse_pipeline_args "$@"
#   case $? in 2) print_pipeline_help …; exit 0;; 1) print_pipeline_help …; exit 1;; esac

prov_init() {
  PROV_FILE="$("$PYTHON" "$PROV_PY" init --dataset "$DATASET_ID" --out-dir "$OUT_DIR")"
  echo "[prov] $PROV_FILE"
}

prov_stage() {
  local name="$1"
  shift
  local start end rc=0
  start=$(date +%s)
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[dry-run] $*"
    rc=0
  else
    "$@" || rc=$?
  fi
  end=$(date +%s)
  local argv_json
  argv_json="$("$PYTHON" -c 'import json,sys; print(json.dumps(sys.argv[1:]))' -- "$@")"
  "$PYTHON" "$PROV_PY" stage \
    --prov "$PROV_FILE" \
    --name "$name" \
    --argv "$argv_json" \
    --cwd "$(pwd)" \
    --exit "$rc" \
    --seconds "$((end - start))"
  return "$rc"
}

prov_input() {
  local role="$1" path="$2"
  [[ -e "$path" ]] || return 0
  "$PYTHON" "$PROV_PY" input --prov "$PROV_FILE" --path "$path" --role "$role"
}

prov_output() {
  local path="$1"
  [[ -e "$path" ]] || return 0
  "$PYTHON" "$PROV_PY" output --prov "$PROV_FILE" --path "$path"
}

prov_finish() {
  local caveats="${1:-}"
  if [[ -n "$caveats" ]]; then
    "$PYTHON" "$PROV_PY" finish --prov "$PROV_FILE" --caveats "$caveats"
  else
    "$PYTHON" "$PROV_PY" finish --prov "$PROV_FILE"
  fi
}

run_fetch_processed() {
  local id="$1"
  (
    cd "$DATA_REPO"
    ./tools/external_intake/fetch_processed.sh "$id"
    ./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external" || true
  )
}

run_check_dir() {
  local target="$1"
  local summary="$OUT_DIR/provenance/checks.tsv"
  if [[ -f "$target" ]]; then
    prov_stage check "$PYTHON" "$CHECK_PY" "$target" --deep \
      --summary-tsv "$summary"
  else
    prov_stage check "$PYTHON" "$CHECK_PY" "$target" --recursive --deep \
      --summary-tsv "$summary"
  fi
}

print_pipeline_help() {
  local name="$1"
  cat <<EOF
Usage: bash pipelines/${name} [options]

Options:
  --download       Fetch via data_repo intake tools (RNAseq_align_qc)
  --stage          Build staging intermediates
  --convert        Convert matrices / RDS to h5ad
  --attach-meta    Attach cell/donor metadata
  --check          Run check_h5ad.py
  --all            All stages including download
  --skip-download  Force-disable download even with --all
  --dry-run        Print convert/attach commands without writing
  --overwrite      Pass overwrite where supported

Env:
  DATA_REPO, EXT, OUT_H5AD_ROOT, OUT_DIR_OVERRIDE, PYTHON, ALLOW_ARCHIVE_WRITE=1

Default (no stage flags): --stage --convert --attach-meta --check
Outputs go to: \$OUT_H5AD_ROOT/<dataset>/  (never _h5ad_test unless ALLOW_ARCHIVE_WRITE=1)

Package root: $PKG_ROOT
EOF
}
