#!/usr/bin/env bash
# SEA-AD 2026: fetch publisher h5ads → link/copy into external/h5ad + provenance
# No matrix conversion. Donor meta attach TBD.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "$SCRIPT_DIR/common.sh"

parse_pipeline_args "$@" || {
  rc=$?
  print_pipeline_help "run_seaad2026_hip.sh"
  [[ "$rc" -eq 2 ]] && exit 0
  exit "$rc"
}

dataset_paths seaad2026_hip snrna_seq
ensure_out_dir
prov_init

SRC="$(resolve_path "$DOWNLOAD_DIR" "$PROJECT_ROOT" || true)"

if [[ "$DO_DOWNLOAD" -eq 1 ]]; then
  prov_stage download bash -lc "cd '$DATA_REPO' && ./tools/external_intake/fetch_processed.sh seaad2026_hip && ./tools/md5_manifest.sh '$DATA_REPO/external' '$DATA_REPO/checksums/external'"
fi

if [[ "$DO_CONVERT" -eq 1 || "$DO_STAGE" -eq 1 ]]; then
  # organize: symlink publisher h5ads into OUT_DIR
  shopt -s nullglob
  files=("$SRC"/*.h5ad)
  if [[ ${#files[@]} -eq 0 ]]; then
    echo "ERROR: no .h5ad under $SRC" >&2
    exit 1
  fi
  for f in "${files[@]}"; do
    base="$(basename "$f")"
    dest="$OUT_DIR/$base"
    if [[ "$DRY_RUN" -eq 1 ]]; then
      echo "[dry-run] ln -sfn $f $dest"
    else
      if [[ -e "$dest" && "$OVERWRITE" -ne 1 ]]; then
        echo "[seaad] exists: $dest"
      else
        ln -sfn "$f" "$dest"
      fi
    fi
    prov_input download "$f"
    prov_output "$dest"
  done
fi

if [[ "$DO_ATTACH" -eq 1 ]]; then
  echo "[seaad] attach-meta: not implemented yet (no custom donor table)"
fi

if [[ "$DO_CHECK" -eq 1 ]]; then
  # check first file only by default to avoid huge recursive cost; full with SEAAD_CHECK_ALL=1
  if [[ "${SEAAD_CHECK_ALL:-0}" == "1" ]]; then
    run_check_dir "$OUT_DIR"
  else
    first="$(ls "$OUT_DIR"/*.h5ad 2>/dev/null | head -1 || true)"
    if [[ -n "$first" ]]; then
      run_check_dir "$first"
    fi
  fi
fi

prov_finish "SEA-AD publisher h5ad organize only; donor meta TBD"
echo "[seaad] done → $OUT_DIR"
