#!/usr/bin/env bash
# Backfill top-level vault sidecars for existing external downloads (no re-fetch).
# Usage:
#   bash intake/backfill_sidecars.sh [--dataset-id ID]... [--force] [--dry-run] [--skip-hash]
set -euo pipefail

INTAKE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "$INTAKE_DIR/.." && pwd)"
# shellcheck source=../lib/paths.sh
source "$PKG_ROOT/lib/paths.sh"

PYTHON="${PYTHON:-python3}"
WRITE_PY="$PKG_ROOT/lib/write_sidecars.py"
HASH_SH="$INTAKE_DIR/hash_dataset.sh"

FORCE=0
DRY=0
SKIP_HASH=0
IDS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dataset-id)
      shift
      [[ $# -gt 0 ]] || { echo "--dataset-id needs a value" >&2; exit 1; }
      IDS+=("$1")
      ;;
    --force) FORCE=1 ;;
    --dry-run) DRY=1 ;;
    --skip-hash) SKIP_HASH=1 ;;
    -h|--help)
      sed -n '2,6p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown arg: $1" >&2
      exit 1
      ;;
  esac
  shift
done

args=(--backfill-existing)
[[ "$FORCE" -eq 1 ]] && args+=(--force)
[[ "$DRY" -eq 1 ]] && args+=(--dry-run)
if [[ ${#IDS[@]} -gt 0 ]]; then
  for id in "${IDS[@]}"; do
    args+=(--dataset-id "$id")
  done
fi

echo "[backfill] DATA_REPO=$DATA_REPO"
"$PYTHON" "$WRITE_PY" "${args[@]}"

if [[ "$DRY" -eq 1 || "$SKIP_HASH" -eq 1 ]]; then
  echo "[backfill] skip hashing"
  exit 0
fi

# Resolve which vaults have samplesheet.csv (written or pre-existing)
list_ids="$("$PYTHON" -c "
import csv, sys
from pathlib import Path
repo = Path(r'''$DATA_REPO''')
wanted = set('''${IDS[*]}'''.split()) if '''${IDS[*]}''' else set()
tsv = repo / 'metadata' / 'datasets_external.tsv'
with tsv.open(encoding='utf-8-sig', newline='') as fh:
    for row in csv.DictReader(fh, delimiter='\t'):
        ds = row['dataset_id']
        if wanted and ds not in wanted:
            continue
        vault = repo / row['vault_path']
        if (vault / 'samplesheet.csv').is_file():
            print(ds)
")"

while IFS= read -r ds; do
  [[ -z "$ds" ]] && continue
  if [[ "$FORCE" -eq 1 ]]; then
    bash "$HASH_SH" "$ds" --force
  else
    bash "$HASH_SH" "$ds"
  fi
done <<< "$list_ids"

echo "[backfill] done"
