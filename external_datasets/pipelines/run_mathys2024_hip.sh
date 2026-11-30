#!/usr/bin/env bash
# Mathys 2024 hippocampus: Synapse fetch → RDS→h5ad → donor meta (projid→individual)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_mathys2024_hip.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths mathys2024_hip snrna_seq
ensure_out_dir
prov_init

RDS="$(resolve_path \
  "$DOWNLOAD_DIR/Hippocampus.rds" \
  "$PROJECT_ROOT/Hippocampus.rds" || true)"
PATIENT="$(resolve_path \
  "$CUSTOM_DIR/1a_Metadata_donor_integraion_Mathys.csv" \
  "$PROJECT_ROOT/1a_Metadata_donor_integraion_Mathys.csv" || true)"
RAW_H5="$OUT_DIR/mathys_hip.h5ad"
META_H5="$OUT_DIR/mathys_hip_with_meta.h5ad"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  : "${SYNAPSE_AUTH_TOKEN:?Set SYNAPSE_AUTH_TOKEN for Mathys Synapse download}"
  prov_stage download bash -lc "cd '$DATA_REPO' && python3 tools/external_intake/fetch_mathys2024_hip.py && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

if [[ "$DO_CONVERT" -eq 1 ]]; then
  [[ -f "$RDS" ]] || { echo "ERROR: missing RDS: $RDS" >&2; exit 1; }
  prov_input download "$RDS"
  cmd=("$PYTHON" "$CONVERT_PY" --format rds --input "$RDS" --output "$RAW_H5" --sample Mathys)
  [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
  prov_stage convert "${cmd[@]}"
  prov_output "$RAW_H5"
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  [[ -f "$PATIENT" ]] || { echo "ERROR: missing patient meta: $PATIENT" >&2; exit 1; }
  prov_input custom "$PATIENT"
  cmd=(
    "$PYTHON" "$ADD_META_PY"
    --input "$RAW_H5"
    --patient-meta "$PATIENT"
    --obs-patient-key projid
    --patient-key individual
    --require-full-patient-match
    --output "$META_H5"
  )
  [[ "$OVERWRITE" -eq 1 || -e "$META_H5" ]] && cmd+=(--overwrite)
  [[ "$DRY_RUN" -eq 1 ]] && cmd+=(--dry-run)
  "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key joins \
    --value '{"obs_patient_key":"projid","patient_key":"individual","require_full_patient_match":true}'
  prov_stage attach-meta "${cmd[@]}"
  prov_output "$META_H5"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  target="$META_H5"
  [[ -f "$target" ]] || target="$RAW_H5"
  run_check_dir "$target"
fi

prov_finish
echo "[mathys] done → $OUT_DIR"
