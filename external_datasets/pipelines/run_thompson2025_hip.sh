#!/usr/bin/env bash
# Thompson 2025: fetch → extract RAW → all-triplets → master meta → per-sample attach
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_thompson2025_hip.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths thompson2025_hip snrna_seq
ensure_out_dir
prov_init

RAW_TAR="$(resolve_path \
  "$DOWNLOAD_DIR/GSE264624_RAW.tar" \
  "$PROJECT_ROOT/GSE264624_RAW.tar" || true)"
RAW_FILES="$(resolve_path \
  "$STAGING_DIR/raw_files" \
  "$PROJECT_ROOT/raw_files" || true)"
CELL_META="$(resolve_path \
  "$STAGING_DIR/sce_colData_full.csv" \
  "$PROJECT_ROOT/sce_colData_full.csv" || true)"
SAMPLE_META="$(resolve_path \
  "$CUSTOM_DIR/sample_metadata_from_sce.csv.gz" \
  "$STAGING_DIR/sample_metadata_from_sce.csv.gz" \
  "$PROJECT_ROOT/sample_metadata_from_sce.csv.gz" || true)"
DONOR_META="$(resolve_path \
  "$CUSTOM_DIR/donor_metadata_from_sce.csv.gz" \
  "$STAGING_DIR/donor_metadata_from_sce.csv.gz" \
  "$PROJECT_ROOT/donor_metadata_from_sce.csv.gz" || true)"
MASTER_DIR="$(resolve_path \
  "$STAGING_DIR/metadata_master" \
  "$PROJECT_ROOT/metadata_master" || true)"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "cd '$DATA_REPO' && ./tools/external_intake/fetch_processed.sh thompson2025_hip && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

if [[ "$DO_STAGE" -eq 1 ]]; then
  mkdir -p "$STAGING_DIR/raw_files"
  if [[ -f "$RAW_TAR" ]]; then
    if [[ "$DRY_RUN" -eq 1 ]]; then
      echo "[dry-run] tar -xvf $RAW_TAR -C $STAGING_DIR/raw_files"
    else
      # only extract if empty
      if [[ -z "$(ls -A "$STAGING_DIR/raw_files" 2>/dev/null || true)" ]]; then
        prov_stage extract-raw tar -xvf "$RAW_TAR" -C "$STAGING_DIR/raw_files"
      else
        echo "[thompson] staging/raw_files already populated"
      fi
      RAW_FILES="$STAGING_DIR/raw_files"
    fi
    prov_input download "$RAW_TAR"
  fi
  # decompress sce colData into staging if only .gz exists
  if [[ ! -f "$CELL_META" ]]; then
    gz="$(resolve_path "$PROJECT_ROOT/sce_colData_full.csv.gz" "$DOWNLOAD_DIR/sce_colData_full.csv.gz" || true)"
    if [[ -f "$gz" ]]; then
      if [[ "$DRY_RUN" -eq 0 ]]; then
        gzip -dc "$gz" > "$STAGING_DIR/sce_colData_full.csv"
        CELL_META="$STAGING_DIR/sce_colData_full.csv"
      fi
    fi
  fi
  MASTER_DIR="$STAGING_DIR/metadata_master"
  if [[ -f "$CELL_META" && -f "$SAMPLE_META" && -f "$DONOR_META" ]]; then
    cmd=(
      "$PYTHON" "$BUILD_THOMPSON_PY"
      --cell-meta "$CELL_META"
      --sample-meta "$SAMPLE_META"
      --donor-meta "$DONOR_META"
      --out-dir "$MASTER_DIR"
      --require-full-match
    )
    prov_input staging "$CELL_META"
    prov_input custom "$SAMPLE_META"
    prov_input custom "$DONOR_META"
    prov_stage build-master-meta "${cmd[@]}"
  else
    echo "[thompson] WARN: skipping master meta build (missing cell/sample/donor tables)" >&2
  fi
fi

if [[ "$DO_CONVERT" -eq 1 ]]; then
  [[ -d "$RAW_FILES" ]] || { echo "ERROR: raw_files missing: $RAW_FILES" >&2; exit 1; }
  cmd=(
    "$PYTHON" "$CONVERT_PY" --format 10x_3p
    --input "$RAW_FILES"
    --output "$OUT_DIR"
    --all-triplets
  )
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  prov_stage convert-all-triplets "${cmd[@]}"
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  BY_SAMPLE="$MASTER_DIR/by_sample"
  [[ -d "$BY_SAMPLE" ]] || { echo "ERROR: missing $BY_SAMPLE (run --stage)" >&2; exit 1; }
  # Inline attach (adapted from old/attach_thompson_metadata.sh); never overwrite raw
  shopt -s nullglob
  n_ok=0
  n_fail=0
  for csv in "$BY_SAMPLE"/*.csv; do
    short="$(basename "$csv" .csv)"
    matches=()
    for cand in "$OUT_DIR"/*_"${short}".h5ad; do
      base="$(basename "$cand" .h5ad)"
      [[ "$base" == *"_with_metadata" ]] && continue
      matches+=("$cand")
    done
    if [[ ${#matches[@]} -ne 1 ]]; then
      echo "[thompson-attach] SKIP $short (matches=${#matches[@]})" >&2
      n_fail=$((n_fail + 1))
      continue
    fi
    h5="${matches[0]}"
    stem="$(basename "$h5" .h5ad)"
    out="$OUT_DIR/${stem}_with_metadata.h5ad"
    cmd=(
      "$PYTHON" "$ADD_META_PY"
      --input "$h5"
      --cell-meta "$csv"
      --cell-barcode-col Barcode
      --subset-to-cell-meta
      --output "$out"
    )
    [[ -e "$out" || "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
    [[ "$DRY_RUN" -eq 1 ]] && cmd+=(--dry-run)
    if prov_stage "attach:$short" "${cmd[@]}"; then
      n_ok=$((n_ok + 1))
      prov_output "$out"
    else
      n_fail=$((n_fail + 1))
    fi
  done
  "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key joins \
    --value "{\"cell_barcode_col\":\"Barcode\",\"subset_to_cell_meta\":true,\"ok\":$n_ok,\"failed\":$n_fail}"
  [[ "$n_fail" -eq 0 ]]
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  run_check_dir "$OUT_DIR"
fi

prov_finish
echo "[thompson] done → $OUT_DIR"
