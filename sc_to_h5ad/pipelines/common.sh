#!/usr/bin/env bash
# Shared helpers for sc_to_h5ad/pipelines/run_*.sh
# shellcheck disable=SC2034

set -euo pipefail

_PIPELINES_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SC_ROOT="$(cd "$_PIPELINES_DIR/.." && pwd)"
LIB="$SC_ROOT/lib"

DATA_REPO="${DATA_REPO:-/data/work/HideLab/data_repo}"
EXT="${EXT:-$DATA_REPO/external}"
OUT_H5AD_ROOT="${OUT_H5AD_ROOT:-$EXT/h5ad}"
ARCHIVE_H5AD="${ARCHIVE_H5AD:-$EXT/_h5ad_test}"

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

require_not_archive_out() {
  local out="$1"
  local resolved
  resolved="$(cd "$(dirname "$out")" 2>/dev/null && pwd)/$(basename "$out")" || resolved="$out"
  if [[ "$resolved" == "$ARCHIVE_H5AD"* || "$out" == *"/_h5ad_test"* || "$out" == */_h5ad_test ]]; then
    if [[ "${ALLOW_ARCHIVE_WRITE:-0}" != "1" ]]; then
      echo "ERROR: refusing to write into frozen archive $ARCHIVE_H5AD" >&2
      echo "Set OUT under $OUT_H5AD_ROOT or ALLOW_ARCHIVE_WRITE=1" >&2
      return 1
    fi
  fi
}

dataset_paths() {
  # sets: DATASET_ID, MODALITY_ROOT, PROJECT_ROOT, OUT_DIR, DOWNLOAD_DIR, CUSTOM_DIR, STAGING_DIR
  DATASET_ID="$1"
  MODALITY_ROOT="${2:-snrna_seq}"
  PROJECT_ROOT="$EXT/$MODALITY_ROOT/$DATASET_ID"
  OUT_DIR="${OUT_DIR_OVERRIDE:-$OUT_H5AD_ROOT/$DATASET_ID}"
  DOWNLOAD_DIR="$PROJECT_ROOT/download"
  CUSTOM_DIR="$PROJECT_ROOT/custom"
  STAGING_DIR="$PROJECT_ROOT/staging"
}

ensure_out_dir() {
  require_not_archive_out "$OUT_DIR"
  mkdir -p "$OUT_DIR/provenance"
}

# Fallback layout helpers: prefer new subdirs, else project root (pre-migration)
resolve_path() {
  # resolve_path preferred fallback1 fallback2 ...
  local p
  for p in "$@"; do
    if [[ -e "$p" ]]; then
      echo "$p"
      return 0
    fi
  done
  echo "$1"
  return 1
}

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
EOF
}
