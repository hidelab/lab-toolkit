#!/usr/bin/env bash
# Write checksums.sha256 for one external dataset vault (verbatim tree + samplesheet.csv).
# Usage: bash intake/hash_dataset.sh <dataset_id> [--force]
set -euo pipefail

INTAKE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "$INTAKE_DIR/.." && pwd)"
# shellcheck source=../lib/paths.sh
source "$PKG_ROOT/lib/paths.sh"

FORCE=0
DATASET_ID=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --force) FORCE=1 ;;
    -h|--help)
      echo "Usage: bash intake/hash_dataset.sh <dataset_id> [--force]"
      exit 0
      ;;
    *)
      if [[ -z "$DATASET_ID" ]]; then DATASET_ID="$1"
      else echo "Unexpected arg: $1" >&2; exit 1
      fi
      ;;
  esac
  shift
done

if [[ -z "$DATASET_ID" ]]; then
  echo "Usage: bash intake/hash_dataset.sh <dataset_id> [--force]" >&2
  exit 1
fi

dataset_paths "$DATASET_ID"
VAULT="$PROJECT_ROOT"
OUT="$VAULT/checksums.sha256"

if [[ ! -d "$VAULT" ]]; then
  echo "FATAL: vault missing: $VAULT" >&2
  exit 1
fi
if [[ -f "$OUT" && "$FORCE" -ne 1 ]]; then
  echo "SKIP  $DATASET_ID (checksums.sha256 exists; pass --force)"
  exit 0
fi
if [[ ! -f "$VAULT/samplesheet.csv" ]]; then
  echo "FATAL: $VAULT/samplesheet.csv missing — run write_sidecars.py first" >&2
  exit 1
fi

VERBATIM="$(verbatim_dir "$VAULT")"
if [[ ! -d "$VERBATIM" ]]; then
  echo "WARN  no verbatim dir at $VERBATIM — hashing samplesheet only" >&2
fi

if command -v sha256sum >/dev/null 2>&1; then
  HASH=(sha256sum)
else
  HASH=(shasum -a 256)
fi

TMP="$(mktemp "${TMPDIR:-/tmp}/checksums.XXXXXX")"
cleanup() { rm -f "$TMP"; }
trap cleanup EXIT

(
  cd "$VAULT"
  if [[ -d "$VERBATIM" ]]; then
    rel="${VERBATIM#"$VAULT"/}"
    # Stable relative paths from vault root (e.g. download/foo.tar)
    find "$rel" -type f ! -name '.*' | LC_ALL=C sort | while IFS= read -r f; do
      "${HASH[@]}" "$f"
    done
  fi
  "${HASH[@]}" samplesheet.csv
) >"$TMP"

# cp+rm avoids SMB/AFP "unable to move extended attributes" warnings from mv
cp "$TMP" "$OUT"
rm -f "$TMP"
trap - EXIT
n="$(wc -l <"$OUT" | tr -d ' ')"
echo "OK    $DATASET_ID wrote $OUT ($n entries)"
