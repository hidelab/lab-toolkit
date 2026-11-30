#!/usr/bin/env bash
# Shared DATA_REPO / vault / download|files / h5ad path helpers for external_datasets.
# Source from pipelines/common.sh and intake/*.sh — not meant to be run alone.
# shellcheck disable=SC2034

_PATHS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "$_PATHS_DIR/.." && pwd)"

# Prefer DATA_REPO; otherwise detect from known lab paths or a parent that looks like data_repo.
if [[ -z "${DATA_REPO:-}" ]]; then
  if [[ -d /data/work/HideLab/data_repo/metadata ]]; then
    DATA_REPO=/data/work/HideLab/data_repo
  elif [[ -d /Users/Shared/Remote/data/work/HideLab/data_repo/metadata ]]; then
    DATA_REPO=/Users/Shared/Remote/data/work/HideLab/data_repo
  else
    echo "FATAL: set DATA_REPO to the data_repo root, e.g. export DATA_REPO=/data/work/HideLab/data_repo" >&2
    return 2 2>/dev/null || exit 2
  fi
fi

EXTERNAL_ROOT="${EXTERNAL_ROOT:-$DATA_REPO/external}"
EXT="${EXT:-$EXTERNAL_ROOT}"
CHECKSUM_ROOT="${CHECKSUM_ROOT:-$DATA_REPO/checksums/external}"
META_DIR="${META_DIR:-$DATA_REPO/metadata}"
OUT_H5AD_ROOT="${OUT_H5AD_ROOT:-$EXT/h5ad}"
ARCHIVE_H5AD="${ARCHIVE_H5AD:-$EXT/_h5ad_test}"

require() {
  command -v "$1" >/dev/null 2>&1 || {
    echo "FATAL: $1 not on PATH" >&2
    return 127 2>/dev/null || exit 127
  }
}

# Look up vault_path for a dataset_id from datasets_external.tsv (relative to DATA_REPO).
dataset_vault_path() {
  local ds="$1"
  local path
  local tsv="${META_DIR}/datasets_external.tsv"
  if [[ ! -f "$tsv" ]]; then
    echo "FATAL: missing $tsv" >&2
    return 1
  fi
  path="$(awk -F'\t' -v ds="$ds" '
    NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
    $h["dataset_id"]==ds { print $h["vault_path"]; exit }
  ' "$tsv")"
  if [[ -z "$path" ]]; then
    echo "FATAL: dataset_id '$ds' not found in ${tsv}" >&2
    return 1
  fi
  printf '%s\n' "$path"
}

dataset_dest_dir() {
  printf '%s/%s\n' "$DATA_REPO" "$(dataset_vault_path "$1")"
}

# Prefer files/ (future canonical verbatim tree), else download/ (current lab layout).
verbatim_dir() {
  local root="$1"
  if [[ -d "$root/files" ]]; then
    printf '%s\n' "$root/files"
  elif [[ -d "$root/download" ]]; then
    printf '%s\n' "$root/download"
  else
    printf '%s\n' "$root/download"
  fi
}

# sets: DATASET_ID, MODALITY_ROOT, PROJECT_ROOT, OUT_DIR, DOWNLOAD_DIR, CUSTOM_DIR, STAGING_DIR, FILES_DIR
# Pass modality (e.g. snrna_seq) from pipelines; omit to resolve PROJECT_ROOT from datasets_external.tsv.
dataset_paths() {
  DATASET_ID="$1"
  MODALITY_ROOT="${2:-}"
  if [[ -z "$MODALITY_ROOT" ]]; then
    PROJECT_ROOT="$(dataset_dest_dir "$DATASET_ID")"
    MODALITY_ROOT="$(basename "$(dirname "$PROJECT_ROOT")")"
  else
    PROJECT_ROOT="$EXT/$MODALITY_ROOT/$DATASET_ID"
  fi
  OUT_DIR="${OUT_DIR_OVERRIDE:-$OUT_H5AD_ROOT/$DATASET_ID}"
  FILES_DIR="$(verbatim_dir "$PROJECT_ROOT")"
  DOWNLOAD_DIR="$FILES_DIR"
  CUSTOM_DIR="$PROJECT_ROOT/custom"
  STAGING_DIR="$PROJECT_ROOT/staging"
}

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

ensure_out_dir() {
  require_not_archive_out "$OUT_DIR"
  mkdir -p "$OUT_DIR/provenance"
}

# Fallback layout helpers: prefer new subdirs, else project root (pre-migration)
resolve_path() {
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

vault_has_content() {
  # True if download/, files/, or legacy flat non-sidecar files exist under the vault.
  local root="$1"
  local d
  for d in "$root/files" "$root/download"; do
    if [[ -d "$d" ]] && find "$d" -type f ! -name '.*' 2>/dev/null | head -1 | grep -q .; then
      return 0
    fi
  done
  # Legacy flat: any file that is not a known sidecar
  if find "$root" -maxdepth 1 -type f \
    ! -name 'dataset_manifest.json' \
    ! -name 'samplesheet.csv' \
    ! -name 'checksums.sha256' \
    ! -name 'PROVENANCE.md' \
    ! -name '.*' 2>/dev/null | head -1 | grep -q .; then
    return 0
  fi
  return 1
}
