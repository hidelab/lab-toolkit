#!/usr/bin/env bash
# Franjic 2022: fetch → stage features/barcodes → 10x_3p → cell + donor meta
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_franjic2022_hip.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths franjic2022_hip snrna_seq
ensure_out_dir
prov_init

MATRIX="$(resolve_path \
  "$DOWNLOAD_DIR/GSE186538_Human_counts.mtx.gz" \
  "$PROJECT_ROOT/GSE186538_Human_counts.mtx.gz" || true)"
GENES="$(resolve_path \
  "$DOWNLOAD_DIR/GSE186538_Human_genes.txt.gz" \
  "$PROJECT_ROOT/GSE186538_Human_genes.txt.gz" || true)"
CELL_META="$(resolve_path \
  "$DOWNLOAD_DIR/GSE186538_Human_cell_meta.txt.gz" \
  "$PROJECT_ROOT/GSE186538_Human_cell_meta.txt.gz" || true)"
DONOR="$(resolve_path \
  "$CUSTOM_DIR/donor_metadata.csv" \
  "$PROJECT_ROOT/donor_metadata.csv" || true)"
FEATURES="$STAGING_DIR/GSE186538_Human_features.tsv.gz"
BARCODES="$STAGING_DIR/GSE186538_Human_barcodes.tsv.gz"
# pre-migration fallbacks
[[ -f "$FEATURES" ]] || FEATURES="$(resolve_path "$PROJECT_ROOT/GSE186538_Human_features.tsv.gz" "$FEATURES" || true)"
[[ -f "$BARCODES" ]] || BARCODES="$(resolve_path "$PROJECT_ROOT/GSE186538_Human_barcodes.tsv.gz" "$BARCODES" || true)"

RAW_H5="$OUT_DIR/franjic2022_hip.h5ad"
META_H5="$OUT_DIR/franjic2022_hip_with_meta.h5ad"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "cd '$DATA_REPO' && ./tools/external_intake/fetch_processed.sh franjic2022_hip && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

if [[ "$DO_STAGE" -eq 1 ]]; then
  mkdir -p "$STAGING_DIR"
  [[ -f "$GENES" && -f "$CELL_META" ]] || { echo "ERROR: need genes + cell_meta to stage" >&2; exit 1; }
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[dry-run] build $FEATURES and $BARCODES"
  else
    prov_stage stage-features bash -lc "
      zcat '$GENES' | awk 'BEGIN{OFS=\"\\t\"} {print \$1,\$1,\"Gene Expression\"}' | gzip > '$FEATURES'
      zcat '$CELL_META' | tail -n +2 | cut -f1 | gzip > '$BARCODES'
    "
  fi
  prov_input staging "$FEATURES"
  prov_input staging "$BARCODES"
fi

if [[ "$DO_CONVERT" -eq 1 ]]; then
  [[ -f "$MATRIX" && -f "$FEATURES" && -f "$BARCODES" ]] || {
    echo "ERROR: need matrix/features/barcodes (run --stage first)" >&2
    exit 1
  }
  # convert_to_h5ad expects files under --input dir; use staging or project dir
  in_dir="$(dirname "$MATRIX")"
  feat_name="$(basename "$FEATURES")"
  bc_name="$(basename "$BARCODES")"
  # If features live in staging but matrix in download, copy/symlink into staging for one input dir
  work="$STAGING_DIR"
  mkdir -p "$work"
  if [[ "$(dirname "$MATRIX")" != "$work" ]]; then
    ln -sfn "$MATRIX" "$work/$(basename "$MATRIX")"
  fi
  if [[ "$(dirname "$FEATURES")" != "$work" ]]; then
    ln -sfn "$FEATURES" "$work/$feat_name"
  fi
  if [[ "$(dirname "$BARCODES")" != "$work" ]]; then
    ln -sfn "$BARCODES" "$work/$bc_name"
  fi
  cmd=(
    "$PYTHON" "$CONVERT_PY" --format 10x_3p
    --input "$work"
    --matrix "$(basename "$MATRIX")"
    --features "$feat_name"
    --barcodes "$bc_name"
    --output "$RAW_H5"
    --sample franjic2022_hip
  )
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  prov_input download "$MATRIX"
  prov_stage convert "${cmd[@]}"
  prov_output "$RAW_H5"
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  [[ -f "$CELL_META" && -f "$DONOR" ]] || { echo "ERROR: need cell_meta + donor_metadata" >&2; exit 1; }
  # Step A: cell meta
  tmp="$OUT_DIR/franjic2022_hip_cellmeta_tmp.h5ad"
  cmd_a=(
    "$PYTHON" "$CONVERT_PY" --attach-meta
    --input "$RAW_H5"
    --cell-meta "$CELL_META"
    --cell-meta-index cell_name
    --require-full-overlap
    --output "$tmp"
  )
  [[ "$OVERWRITE" -eq 1 || -e "$tmp" ]] && cmd_a+=(--overwrite)
  prov_stage attach-cell-meta "${cmd_a[@]}"
  # Step B: donor
  cmd_b=(
    "$PYTHON" "$ADD_META_PY"
    --input "$tmp"
    --cell-meta "$CELL_META"
    --patient-meta "$DONOR"
    --cell-barcode-col cell_name
    --cell-patient-key projid
    --patient-key individual
    --cell-cols projid
    --require-full-barcode-overlap
    --require-full-patient-match
    --output "$META_H5"
  )
  [[ "$OVERWRITE" -eq 1 || -e "$META_H5" ]] && cmd_b+=(--overwrite)
  [[ "$DRY_RUN" -eq 1 ]] && cmd_b+=(--dry-run)
  prov_input download "$CELL_META"
  prov_input custom "$DONOR"
  "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key joins \
    --value '{"cell_barcode_col":"cell_name","cell_patient_key":"projid","patient_key":"individual"}'
  prov_stage attach-donor "${cmd_b[@]}"
  prov_output "$META_H5"
  # remove temp unless dry-run skipped write
  [[ "$DRY_RUN" -eq 0 && -f "$tmp" ]] && rm -f "$tmp"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  target="$META_H5"
  [[ -f "$target" ]] || target="$RAW_H5"
  run_check_dir "$target"
fi

prov_finish
echo "[franjic] done → $OUT_DIR"
