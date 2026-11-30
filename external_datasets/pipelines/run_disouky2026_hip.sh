#!/usr/bin/env bash
# Disouky 2026 multiome: fetch + GEO ATAC → multiome h5ad → cell+donor meta
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_disouky2026_hip.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths disouky2026_hip multiome_rna_atac
ensure_out_dir
prov_init

# Prefer download/ if migrated; else project root
IN_DIR="$PROJECT_ROOT"
[[ -d "$DOWNLOAD_DIR" ]] && IN_DIR="$DOWNLOAD_DIR"

CELL_META="$(resolve_path \
  "$CUSTOM_DIR/seurat_metadata.csv" \
  "$PROJECT_ROOT/seurat_metadata.csv" || true)"
PATIENT="$(resolve_path \
  "$CUSTOM_DIR/1a_Metadata_donor_integraion_Disouky.csv" \
  "$PROJECT_ROOT/1a_Metadata_donor_integraion_Disouky.csv" || true)"
RAW_H5="$OUT_DIR/disouky.h5ad"
META_H5="$OUT_DIR/disouky_with_metadata.h5ad"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "
    cd '$DATA_REPO'
    ./tools/external_intake/fetch_processed.sh disouky2026_hip
    dest='$PROJECT_ROOT'
    [[ -d '$DOWNLOAD_DIR' ]] && dest='$DOWNLOAD_DIR'
    cd \"\$dest\"
    curl -fL --retry 5 --retry-delay 10 -C - \
      -o GSE268609_Aggregated_atac_fragments.tsv.gz \
      'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268609/suppl/GSE268609_Aggregated_atac_fragments.tsv.gz'
    curl -fL --retry 5 --retry-delay 10 \
      -o GSE268609_recall_peaks.bed.gz \
      'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268609/suppl/GSE268609_recall_peaks.bed.gz'
    cd '$DATA_REPO'
    ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'
  "
fi

if [[ "$DO_CONVERT" -eq 1 ]]; then
  cmd=(
    "$PYTHON" "$CONVERT_PY" --format multiome
    --input "$IN_DIR"
    --output "$OUT_DIR/disouky"
    --modality both
  )
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  prov_stage convert "${cmd[@]}"
  # multiome may write disouky.h5ad or disouky_rna.h5ad
  if [[ ! -f "$RAW_H5" && -f "$OUT_DIR/disouky_rna.h5ad" ]]; then
    ln -sfn disouky_rna.h5ad "$RAW_H5"
  fi
  prov_output "$RAW_H5"
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  [[ -f "$CELL_META" && -f "$PATIENT" ]] || { echo "ERROR: need seurat_metadata + donor csv" >&2; exit 1; }
  [[ -f "$RAW_H5" ]] || { echo "ERROR: missing $RAW_H5 (run --convert)" >&2; exit 1; }
  cmd=(
    "$PYTHON" "$ADD_META_PY"
    --input "$RAW_H5"
    --cell-meta "$CELL_META"
    --patient-meta "$PATIENT"
    --cell-barcode-col 0
    --cell-patient-key orig.ident
    --patient-key individual
    --require-full-barcode-overlap
    --require-full-patient-match
    --subset-to-cell-meta
    --output "$META_H5"
  )
  [[ "$OVERWRITE" -eq 1 || -e "$META_H5" ]] && cmd+=(--overwrite)
  [[ "$DRY_RUN" -eq 1 ]] && cmd+=(--dry-run)
  prov_input custom "$CELL_META"
  prov_input custom "$PATIENT"
  "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key joins \
    --value '{"cell_barcode_col":"0","cell_patient_key":"orig.ident","patient_key":"individual","subset_to_cell_meta":true}'
  prov_stage attach-meta "${cmd[@]}"
  prov_output "$META_H5"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  target="$META_H5"
  [[ -f "$target" ]] || target="$RAW_H5"
  run_check_dir "$target"
fi

prov_finish
echo "[disouky] done → $OUT_DIR"
