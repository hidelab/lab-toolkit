# external_datasets reorg, per-dataset wrappers, and provenance — plan

> **Rename (2026-11):** `sc_to_h5ad/` → `external_datasets/`. Shared paths in `lib/paths.sh`; vault sidecars via `lib/write_sidecars.py` + `intake/`.

Status: wrappers + sidecar backfill landed; continue vault layout migration as needed.  
Sources: intake doc (`external_single_cell_dataset_intake_and_h5ad_conversion_documentation.md`), Unix history (~lines 650–1001), current toolkit + `data_repo/external/` trees.

---

## 0. Non-negotiable: preserve old test work

**Do not delete or overwrite existing test products.**

| Artifact | Action |
|----------|--------|
| `…/external/_h5ad_test/` (all `.h5ad`, subdirs, `checks.tsv`) | **Leave in place.** Treat as frozen archive. New pipelines write elsewhere. |
| Accidental overwrite risk | New outputs use `_with_metadata` / new roots only; never default `--overwrite` on archive paths. |
| Scripts moved to `old/` | `mv` / `git mv` only — never `rm`. |
| Optional safety | After inventory: `cp -a _h5ad_test _h5ad_test_archive_2026-11-20` (or `mv` + leave a README pointer). Prefer **copy** if disk allows. |

### Inventory of current `_h5ad_test` (keep)

- Root: `zhou_Sample38.h5ad`, `mathys_hip.h5ad` (+ `.sessionInfo.txt`), `mathys_hip_with_meta.h5ad`, `disouky.h5ad`, `disouky_with_metadata.h5ad`, `franjic2022_hip.h5ad`, `franjic2022_hip_with_meta.h5ad`, `tosoni_adultgc.h5ad` (+ sessionInfo), `tosoni_adultgc_with_meta.h5ad`, `tosoni_fetal.h5ad` (+ sessionInfo), `tosoni_fetal_with_meta.h5ad`, `checks.tsv`
- Subdirs: `dumitru2025_hip/`, `thompson2025_hip/` (per-library h5ads; some may already be `*_with_metadata`)

Add a short `…/_h5ad_test/README_ARCHIVE.md` when reorg starts: “frozen pilot outputs; canonical products live under `external/h5ad/`”.

---

## 1. Goals

1. One **wrapper per dataset**: download (optional) → stage → convert → attach meta → check → **provenance**.
2. Per-project data layout: `download/`, `custom/`, `staging/` (derived), plus deliverable `h5ad/` + provenance.
3. Reorganize toolkit (`lib/`, `pipelines/`, `intake/`, `old/`, `docs/`); update README.
4. Encode **final** join keys from history (not failed experiments).

---

## 2. Path conventions (decisions baked into this plan)

| Role | Path |
|------|------|
| Data repo root | `$DATA_REPO=/data/work/HideLab/data_repo` |
| Toolkit | `$EXT_DS=/data/work/HideLab/user_space/sgupta/lab-toolkit/external_datasets` (alias `$SC`) |
| **Frozen tests** | `$DATA_REPO/external/_h5ad_test/` (read-only by convention) |
| **New deliverables** | `$DATA_REPO/external/h5ad/<dataset_id>/` |
| Project raw roots | `$DATA_REPO/external/snrna_seq/<id>/` or `…/multiome_rna_atac/<id>/` |

Per project (after migration):

```text
<project_root>/
  download/     # as-fetched; checksum targets
  custom/       # HideLab-built / curated tables only
  staging/      # extract, features rebuild, metadata_master, etc.
  # h5ad deliverables live under external/h5ad/<id>/ (not mixed with raw)
```

**Rationale for `external/h5ad/`:** keeps raw intake trees clean; archive `_h5ad_test` untouched; easy to rsync deliverables.

**Envs (history note):** intake uses `RNAseq_align_qc`; conversion uses `sc_h5ad` (history also shows `sc_to_h5ad` — treat as alias; document the real env name in wrappers).

---

## 3. What goes in `download/` vs `custom/` vs `staging/`

### Rule of thumb

- **download/** — publisher / Synapse / S3 / GEO bytes used for md5 manifests.
- **custom/** — tables *you* created or curated for joins (`1a_Metadata_*`, `donor_metadata.csv`, Dumitru supplementary cleaned CSV, Disouky `seurat_metadata.csv` if lab-exported).
- **staging/** — anything rebuilt from download (Franjic `features`/`barcodes`, Thompson `raw_files/` + `metadata_master/`, Dumitru unzip).

### Suggested moves (manual; do once, document in provenance)

| Dataset | → `custom/` | → `staging/` | Stay / → `download/` |
|---------|-------------|--------------|----------------------|
| franjic | `donor_metadata.csv` | rebuilt `GSE186538_Human_features.tsv.gz`, `…_barcodes.tsv.gz` | counts mtx, genes.txt, cell_meta.txt.gz |
| mathys | `1a_Metadata_donor_integraion_Mathys.csv` | — | `Hippocampus.rds`, other Synapse files |
| tosoni | `1a_Metadata_donor_integraion_Tosoni.csv` | — | RDS / notebooks |
| disouky | `1a_Metadata_…_Disouky.csv`, `seurat_metadata.csv` | — | mtx/features/barcodes, GEO curl ATAC, seurat rds |
| dumitru | `metadata_from_supplementary.csv` | extracted mtx triplets / unzip tree | zip/tar archives |
| thompson | sce-derived donor/sample CSVs if considered lab export; else staging | `raw_files/`, `metadata_master/`, decompressed `sce_colData_full.csv` | `GSE264624_RAW.tar` |
| zhou | (future) `Zhou_cell_meta.csv`, `Zhou_sample_meta.csv` when obtained | optional unpacked unique matrices | tars + `*.txt.gz`; keep `md5_matrices.txt` in staging or download |
| seaad | (none yet) | — | publisher `.h5ad` |

Publisher cell meta (Franjic `GSE186538_Human_cell_meta.txt.gz`) stays in **download/** — not `custom/`.

---

## 4. Provenance (required)

Helper: `lib/provenance.py` (new).

Write to:  
`$DATA_REPO/external/h5ad/<dataset_id>/provenance/<run_id>.json`  
plus `provenance/latest.json` symlink or copy.

Minimum JSON fields:

- `dataset_id`, `run_id`, `started_at`, `finished_at`, `host`, `user`
- `git` (lab-toolkit commit, dirty flag)
- `conda_env`, python/R + `anndata`/`pandas`/`scanpy` versions
- `stages[]`: `{name, argv, cwd, exit_code, seconds}`
- `inputs[]`: path, role (`download|custom|staging`), md5 (or size+mtime for huge files)
- `outputs[]`: path, `n_obs`, `n_vars`, basename
- `joins`: keys + require-full flags + match notes
- `archive_note`: path to frozen `_h5ad_test` counterparts if any
- `caveats` (Zhou meta missing, SEA-AD already h5ad, …)

Also set `adata.uns["provenance"] = {run_id, json_path}` on written objects when practical.

Always run `check_h5ad.py` at end; append/write `provenance/checks.tsv`.

---

## 5. `sc_to_h5ad/` target layout

```text
sc_to_h5ad/
  README.md
  requirements.txt
  lib/
    convert_to_h5ad.py
    add_metadata.py
    check_h5ad.py
    convert_rds.R
    provenance.py                 # NEW
    build_thompson_master_metadata.py
    attach_dumitru_metadata.py
  pipelines/
    common.sh                     # DATA_REPO, EXT, OUT_H5AD, env checks, provenance hook
    datasets.tsv                  # id, modality_root, status, notes
    run_franjic2022_hip.sh
    run_mathys2024_hip.sh
    run_disouky2026_hip.sh
    run_tosoni2026_dg.sh
    run_dumitru2025_hip.sh
    run_thompson2025_hip.sh
    run_zhou2022_hip.sh
    run_seaad2026_hip.sh
  docs/
    reorg_and_pipeline_plan.md    # THIS FILE
    intake_runbook.md             # cleaned copy of your Downloads intake doc
  old/                            # preserve, do not delete
    Add_Metadata_to_h5ad_disouky.py
    attach_dumitru_metadata.sh    # thin wrappers optional here once pipelines/ owns UX
    attach_thompson_metadata.sh
    export_Thompson_metadata.R
    _thompson_meta_test/
    AHN_project/                  # or old/vendor/AHN_project
    hpc_metadata/
```

Keep calling `python lib/convert_to_h5ad.py` from pipelines (or `PYTHONPATH=$SC/lib`).

---

## 6. Wrapper CLI (shared)

```bash
bash pipelines/run_<id>.sh \
  [--download] [--stage] [--convert] [--attach-meta] [--check] [--all] \
  [--skip-download] [--dry-run] [--overwrite]
```

- Default OUT: `$DATA_REPO/external/h5ad/<id>/` (never `_h5ad_test`).
- `--download` runs under `RNAseq_align_qc` via `$DATA_REPO/tools/external_intake/…` (do not reimplement fetch).
- Convert/meta/check under `sc_h5ad`.
- Refuse to write into `_h5ad_test` unless `ALLOW_ARCHIVE_WRITE=1` (emergency only).

---

## 7. Per-dataset recipes (final keys from history + intake doc)

### franjic2022_hip — ready

1. Download: `fetch_processed.sh franjic2022_hip` + md5 (+ optional `parse_filenames.py`).
2. Stage: build 3-col `features` + `barcodes` from genes/cell_meta into `staging/`.
3. Convert: `10x_3p` with explicit `--matrix/--features/--barcodes`.
4. Attach: cell meta `cell_name` → then donor `projid` → `individual` (`donor_metadata.csv` in `custom/`).  
   *(History false starts: `samplename`→`Case`, genes.txt as features — do not encode those.)*
5. Check + provenance.

### mathys2024_hip — ready (needs Synapse token for download)

1. `fetch_mathys2024_hip.py` + md5.
2. `rds` → `mathys_hip.h5ad`.
3. `add_metadata.py`: `--obs-patient-key projid --patient-key individual --require-full-patient-match`.
4. Check + provenance.

### disouky2026_hip — ready

1. `fetch_processed.sh` + GEO curl fragments/peaks into `download/`.
2. `multiome --modality both` → `disouky.h5ad` (+ atac if produced).
3. `add_metadata.py`: barcode col `0`, `orig.ident`→`individual`, `--subset-to-cell-meta`, both require-full flags.
4. Check + provenance.

### tosoni2026_dg — ready

1. Fetch.
2. Two `rds` converts: adultgc + fetal (`--assay RNA`).
3. Patient meta: `sample`→`individual` for both.
4. Check + provenance.

### dumitru2025_hip — convert ready; meta via attach script

1. Fetch; stage: unzip/tar → triplets in `staging/` (or keep layout but record paths).
2. `--all-triplets` → `external/h5ad/dumitru2025_hip/`.
3. `attach_dumitru_metadata.py` → `*_with_metadata.h5ad` (stem strip → `ID`; no DG411→HP411 alias).
4. Check + provenance.

### thompson2025_hip — ready

1. Fetch; stage: extract `GSE264624_RAW.tar` → `staging/raw_files/`.
2. `--all-triplets` into new h5ad dir (not archive).
3. `build_thompson_master_metadata.py` → `staging/metadata_master/`.
4. Attach per-sample → `*_with_metadata.h5ad` (never overwrite raw conversion).
5. Check + provenance.

### zhou2022_hip — partial

1. Fetch; optional stage: duplicate-matrix md5 audit (`md5_matrices.txt` — already in history).
2. Modes:
   - `sample` — e.g. Sample38 (pilot; archive already has this).
   - `full` — `--ahn-zhou` / `00_convert_zhou.py` **blocked** until `Zhou_meta` (`261104_Zhou_meta_preprocessing` outputs) available from AHN/Isung.
3. Provenance must set `caveats: Zhou_meta missing` for full mode.

### seaad2026_hip — organize + provenance

1. Fetch (S3 via intake).
2. No matrix conversion (already h5ad). Copy/link selected files into `external/h5ad/seaad2026_hip/` + provenance. Meta attach TBD.

---

## 8. README updates (when implementing)

- Two envs + `DATA_REPO` / `SC` vars.
- Layout contract (`download` / `custom` / `staging` / `external/h5ad` / `_h5ad_test` archive).
- “Run a dataset” via `pipelines/run_*.sh`.
- Dataset status table (ready / partial / blocked).
- Pointers to `docs/intake_runbook.md`, `docs/reorg_and_pipeline_plan.md`, `old/`, AHN Zhou note.
- Core one-off tool docs shortened (convert / add_metadata / check).

---

## 9. Implementation order (you run; agent can scaffold)

1. **Archive safety:** inventory `_h5ad_test`; optional `cp -a` backup; add `README_ARCHIVE.md`. **No deletes.**
2. Create dirs: `lib/`, `pipelines/`, `docs/`, `old/` — **move** (not delete) obsolete scripts/tests into `old/`.
3. Add `lib/provenance.py` + `pipelines/common.sh` + `datasets.tsv`.
4. Pilot wrapper: **mathys** or **tosoni** (simplest attach) writing only to `external/h5ad/…`.
5. Franjic → Disouky → Dumitru → Thompson.
6. Zhou (sample mode) + SEA-AD.
7. Manual data `mv` into `download/` / `custom/` / `staging/` per project; update wrapper paths.
8. Rewrite README; drop cleaned intake doc into `docs/intake_runbook.md`.

---

## 10. Explicit non-goals / later

- Do not replace `data_repo` fetch tools.
- Do not require full Zhou AHN build before meta files exist.
- Do not auto-delete `_h5ad_test` after cutover.
- SEA-AD donor meta / merge across donors — separate task.
- Combining all libraries into one mega-h5ad — out of scope.

---

## 11. Open confirmations (defaults used above)

1. New h5ad root = `external/h5ad/<id>/` (archive stays `_h5ad_test`).
2. Wrappers = bash + `common.sh` (YAML later if needed).
3. Wrappers **call** existing `fetch_*` (download optional via flag).
4. `AHN_project` → `old/AHN_project` (or `old/vendor/`).

Change any of these before scaffolding if you disagree.
