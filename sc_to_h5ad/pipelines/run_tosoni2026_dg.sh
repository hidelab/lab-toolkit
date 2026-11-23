#!/usr/bin/env bash
# Tosoni 2026 DG: fetch → adultgc + fetal RDS→h5ad → sample→individual
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_tosoni2026_dg.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths tosoni2026_dg snrna_seq
ensure_out_dir
prov_init

ADULT_RDS="$(resolve_path \
  "$DOWNLOAD_DIR/adultgc_filtered.RDS" \
  "$PROJECT_ROOT/adultgc_filtered.RDS" \
  "$PROJECT_ROOT/GSE325391_adultgc_filtered.RDS" || true)"
FETAL_RDS="$(resolve_path \
  "$DOWNLOAD_DIR/fetal_filtered.RDS" \
  "$PROJECT_ROOT/fetal_filtered.RDS" \
  "$PROJECT_ROOT/GSE325391_fetal_filtered.RDS" || true)"
PATIENT="$(resolve_path \
  "$CUSTOM_DIR/1a_Metadata_donor_integraion_Tosoni.csv" \
  "$PROJECT_ROOT/1a_Metadata_donor_integraion_Tosoni.csv" || true)"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "cd '$DATA_REPO' && ./tools/external_intake/fetch_processed.sh tosoni2026_dg && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

convert_one() {
  local rds="$1" out="$2" sample="$3"
  [[ -f "$rds" ]] || { echo "ERROR: missing $rds" >&2; return 1; }
  prov_input download "$rds"
  local cmd=("$PYTHON" "$CONVERT_PY" --format rds --input "$rds" --output "$out" --sample "$sample" --assay RNA)
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  prov_stage "convert:$sample" "${cmd[@]}"
  prov_output "$out"
}

attach_one() {
  local inp="$1" out="$2"
  [[ -f "$PATIENT" ]] || { echo "ERROR: missing patient meta: $PATIENT" >&2; return 1; }
  local cmd=(
    "$PYTHON" "$ADD_META_PY"
    --input "$inp"
    --patient-meta "$PATIENT"
    --obs-patient-key sample
    --patient-key individual
    --require-full-patient-match
    --output "$out"
  )
  [[ "$OVERWRITE" -eq 1 || -e "$out" ]] && cmd+=(--overwrite)
  [[ "$DRY_RUN" -eq 1 ]] && cmd+=(--dry-run)
  prov_stage "attach:$out" "${cmd[@]}"
  prov_output "$out"
}

if [[ "$DO_CONVERT" -eq 1 ]]; then
  convert_one "$ADULT_RDS" "$OUT_DIR/tosoni_adultgc.h5ad" Tosoni_adultgc
  convert_one "$FETAL_RDS" "$OUT_DIR/tosoni_fetal.h5ad" Tosoni_fetal
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  prov_input custom "$PATIENT"
  "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key joins \
    --value '{"obs_patient_key":"sample","patient_key":"individual","require_full_patient_match":true}'
  attach_one "$OUT_DIR/tosoni_adultgc.h5ad" "$OUT_DIR/tosoni_adultgc_with_meta.h5ad"
  attach_one "$OUT_DIR/tosoni_fetal.h5ad" "$OUT_DIR/tosoni_fetal_with_meta.h5ad"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  run_check_dir "$OUT_DIR"
fi

prov_finish
echo "[tosoni] done → $OUT_DIR"
