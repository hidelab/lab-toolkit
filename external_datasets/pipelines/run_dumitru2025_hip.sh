#!/usr/bin/env bash
# Dumitru 2025: fetch → stage extract → all-triplets → attach donor (stem→ID)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_dumitru2025_hip.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths dumitru2025_hip snrna_seq
ensure_out_dir
prov_init

# MTX input: staging after extract, else project root (current flat layout)
MTX_DIR="$(resolve_path "$STAGING_DIR" "$PROJECT_ROOT" || true)"
PATIENT="$(resolve_path \
  "$CUSTOM_DIR/metadata_from_supplementary.csv" \
  "$PROJECT_ROOT/metadata_from_supplementary.csv" || true)"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "cd '$DATA_REPO' && ./tools/external_intake/fetch_processed.sh dumitru2025_hip && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

if [[ "$DO_STAGE" -eq 1 ]]; then
  mkdir -p "$STAGING_DIR"
  # Extract archives into staging if present and staging looks empty of mtx
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[dry-run] extract dumitru archives into $STAGING_DIR if needed"
  else
    shopt -s nullglob
    zips=("$PROJECT_ROOT"/*.zip "$DOWNLOAD_DIR"/*.zip)
    tars=("$PROJECT_ROOT"/*.tar.gz "$DOWNLOAD_DIR"/*.tar.gz)
    if [[ ${#zips[@]} -gt 0 || ${#tars[@]} -gt 0 ]]; then
      for z in "${zips[@]:-}"; do
        [[ -f "$z" ]] || continue
        prov_stage "unzip:$(basename "$z")" unzip -n -d "$STAGING_DIR" "$z"
      done
      for t in "${tars[@]:-}"; do
        [[ -f "$t" ]] || continue
        prov_stage "untar:$(basename "$t")" tar -xzf "$t" -C "$STAGING_DIR"
      done
    fi
    # If triplets already sit in project root, point MTX_DIR there
    if compgen -G "$PROJECT_ROOT/*_matrix.mtx*" > /dev/null; then
      MTX_DIR="$PROJECT_ROOT"
    elif compgen -G "$STAGING_DIR/*_matrix.mtx*" > /dev/null; then
      MTX_DIR="$STAGING_DIR"
    else
      # search one level down
      found="$(find "$STAGING_DIR" "$PROJECT_ROOT" -maxdepth 3 -name '*_matrix.mtx*' 2>/dev/null | head -1 || true)"
      if [[ -n "$found" ]]; then
        MTX_DIR="$(dirname "$found")"
      fi
    fi
  fi
  echo "[dumitru] MTX_DIR=$MTX_DIR"
fi

if [[ "$DO_CONVERT" -eq 1 ]]; then
  [[ -d "$MTX_DIR" ]] || { echo "ERROR: MTX dir missing: $MTX_DIR" >&2; exit 1; }
  cmd=(
    "$PYTHON" "$CONVERT_PY" --format 10x_3p
    --input "$MTX_DIR"
    --output "$OUT_DIR"
    --all-triplets
  )
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  prov_stage convert-all-triplets "${cmd[@]}"
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  [[ -f "$PATIENT" ]] || { echo "ERROR: missing $PATIENT" >&2; exit 1; }
  cmd=(
    "$PYTHON" "$ATTACH_DUMITRU_PY"
    --h5-dir "$OUT_DIR"
    --patient-meta "$PATIENT"
    --out-dir "$OUT_DIR"
  )
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  [[ "$DRY_RUN" -eq 1 ]] && cmd+=(--dry-run)
  prov_input custom "$PATIENT"
  "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key joins \
    --value '{"obs_key":"donor_id","patient_key":"ID","mapping":"strip_replicate_suffix"}'
  prov_stage attach-dumitru "${cmd[@]}"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  run_check_dir "$OUT_DIR"
fi

prov_finish
echo "[dumitru] done → $OUT_DIR"
