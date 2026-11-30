#!/usr/bin/env bash
# Zhou 2022: fetch → optional sample convert (default Sample38) or full AHN build
# Full mode requires Zhou_meta (Zhou_cell_meta.csv + Zhou_sample_meta.csv).
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

ZHOU_MODE="${ZHOU_MODE:-sample}"   # sample | full
ZHOU_SAMPLE="${ZHOU_SAMPLE:-Sample38}"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_zhou2022_hip.sh"
  echo "Env: ZHOU_MODE=sample|full  ZHOU_SAMPLE=Sample38" >&2
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths zhou2022_hip snrna_seq
ensure_out_dir
prov_init

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "cd '$DATA_REPO' && ./tools/external_intake/fetch_processed.sh zhou2022_hip && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

if [[ "$DO_STAGE" -eq 1 ]]; then
  mkdir -p "$STAGING_DIR"
  # Optional duplicate-matrix audit (content md5 of gene×cell tables)
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[dry-run] optional md5_matrices audit under $PROJECT_ROOT"
  else
    echo "[zhou] stage: skip heavy md5 audit by default (set ZHOU_MD5_AUDIT=1 to run)"
    if [[ "${ZHOU_MD5_AUDIT:-0}" == "1" ]]; then
      (
        cd "$PROJECT_ROOT"
        ls GSM*.txt.gz GSE198323_*.txt.gz 2>/dev/null | grep -v barcode | \
          xargs -P 4 -I{} sh -c 'printf "%s\t%s\n" "$(gzip -dc "{}" | md5sum | awk "{print \$1}")" "{}"' | \
          sort | tee "$STAGING_DIR/md5_matrices.txt"
      ) || true
      prov_input staging "$STAGING_DIR/md5_matrices.txt"
    fi
  fi
fi

CAVEAT=""
if [[ "$DO_CONVERT" -eq 1 ]]; then
  if [[ "$ZHOU_MODE" == "full" ]]; then
    CELL_META="$(resolve_path \
      "$CUSTOM_DIR/Zhou_cell_meta.csv" \
      "$PROJECT_ROOT/Zhou_meta/Zhou_cell_meta.csv" || true)"
    if [[ ! -f "$CELL_META" ]]; then
      CAVEAT="Zhou_meta missing (need Zhou_cell_meta.csv from 261104_Zhou_meta_preprocessing); full build blocked"
      echo "ERROR: $CAVEAT" >&2
      "$PYTHON" "$PROV_PY" set --prov "$PROV_FILE" --key caveats --value "[\"$CAVEAT\"]"
      prov_finish "$CAVEAT"
      exit 1
    fi
    AHN_SCRIPT="$SC_ROOT/old/AHN_project/scripts/00_convert_zhou.py"
    [[ -f "$AHN_SCRIPT" ]] || AHN_SCRIPT="$SC_ROOT/AHN_project/scripts/00_convert_zhou.py"
    [[ -f "$AHN_SCRIPT" ]] || { echo "ERROR: AHN 00_convert_zhou.py not found under old/AHN_project" >&2; exit 1; }
    cmd=(
      "$PYTHON" "$CONVERT_PY" --format splitseq-zhou --ahn-zhou
      --ahn-zhou-script "$AHN_SCRIPT"
      --
      --no-download
      --meta-dir "$(dirname "$CELL_META")"
      --raw-dir "$(resolve_path "$DOWNLOAD_DIR" "$PROJECT_ROOT" || true)"
      --out-dir "$OUT_DIR"
    )
    prov_input custom "$CELL_META"
    prov_stage convert-ahn-full "${cmd[@]}"
  else
    # sample mode — prefer GSE*_${ZHOU_SAMPLE}.txt.gz
    sample_file=""
    for cand in \
      "$DOWNLOAD_DIR"/GSE*"_${ZHOU_SAMPLE}".txt.gz \
      "$PROJECT_ROOT"/GSE*"_${ZHOU_SAMPLE}".txt.gz \
      "$DOWNLOAD_DIR"/*"${ZHOU_SAMPLE}"*.txt.gz \
      "$PROJECT_ROOT"/*"${ZHOU_SAMPLE}"*.txt.gz
    do
      if [[ -f "$cand" && "$cand" != *barcode* ]]; then
        sample_file="$cand"
        break
      fi
    done
    [[ -n "$sample_file" ]] || { echo "ERROR: no matrix for $ZHOU_SAMPLE under $PROJECT_ROOT" >&2; exit 1; }
    out="$OUT_DIR/zhou_${ZHOU_SAMPLE}.h5ad"
    cmd=(
      "$PYTHON" "$CONVERT_PY" --format splitseq-zhou
      --input "$sample_file"
      --output "$out"
      --sample "$ZHOU_SAMPLE"
    )
    [[ "$OVERWRITE" -eq 1 ]] && cmd+=(--overwrite)
    prov_input download "$sample_file"
    prov_stage "convert:$ZHOU_SAMPLE" "${cmd[@]}"
    prov_output "$out"
    CAVEAT="sample mode only ($ZHOU_SAMPLE); full AHN build needs Zhou_meta"
  fi
fi

# attach-meta: no standalone donor join in sample mode
if [[ "$DO_ATTACH" -eq 1 && "$ZHOU_MODE" != "full" ]]; then
  echo "[zhou] attach-meta: skipped in sample mode (use ZHOU_MODE=full when meta available)"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  run_check_dir "$OUT_DIR"
fi

prov_finish "${CAVEAT:-}"
echo "[zhou] done → $OUT_DIR (mode=$ZHOU_MODE)"
