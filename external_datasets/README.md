# external_datasets

External single-cell vault management and AnnData conversion for HideLab.

Formerly `sc_to_h5ad/`. Covers:

1. **Intake sidecars** — top-level `dataset_manifest.json`, `samplesheet.csv`,
   `checksums.sha256`, `PROVENANCE.md` on existing vaults (no re-fetch)
2. **Conversion pipelines** — download → stage → convert → attach meta → check →
   `external/h5ad/<dataset>/`

Fetch engines still live in `$DATA_REPO/tools/external_intake/`; this package owns
path conventions, sidecars, and h5ad workflows.

## Layout

```text
external_datasets/
  lib/           # paths.sh, write_sidecars, convert_to_h5ad, add_metadata, …
  intake/        # hash_dataset.sh, backfill_sidecars.sh
  pipelines/     # per-dataset wrappers (run_*.sh)
  schemas/       # sidecar JSON Schema
  docs/          # plans + intake runbook
  old/           # preserved one-offs (local / gitignored)
```

**Vault layout** (`$DATA_REPO/external/<assay>/<dataset_id>/`):

| Path | Contents |
|------|----------|
| `download/` or `files/` | Verbatim publisher / GEO / Synapse / S3 files (hash targets) |
| `custom/` | HideLab-curated tables |
| `staging/` | Derived intermediates |
| `dataset_manifest.json` | Dataset sidecar |
| `samplesheet.csv` | Canonical sample rows (may be header-only until metadata is filled) |
| `checksums.sha256` | Hashes of verbatim tree + samplesheet |
| `PROVENANCE.md` | Download / registry notes |

**Deliverables:** `$DATA_REPO/external/h5ad/<dataset>/` (+ `provenance/`).  
**Frozen pilots:** `$DATA_REPO/external/_h5ad_test/` — do not overwrite.

## Environments

| Stage | Conda env |
|-------|-----------|
| Download / checksums | `RNAseq_align_qc` (from `$DATA_REPO`) |
| Sidecar backfill / convert / meta / check | `sc_h5ad` (Python 3) |

```bash
export DATA_REPO=/data/work/HideLab/data_repo
export EXT_DS=/data/work/HideLab/user_space/sgupta/lab-toolkit/external_datasets
# legacy alias:
export SC="$EXT_DS"
conda activate sc_h5ad
cd "$EXT_DS"
```

## Sidecar backfill (Proposal A)

No re-fetch. Writes top-level sidecars for vaults that already have `download/` (or `files/`) content.

```bash
# One cohort first (Zhou)
python3 lib/write_sidecars.py --dataset-id zhou2022_hip
bash intake/hash_dataset.sh zhou2022_hip

# Or wrapper (write + hash)
bash intake/backfill_sidecars.sh --dataset-id zhou2022_hip

# All existing vaults in datasets_external.tsv
bash intake/backfill_sidecars.sh

# Preview only
bash intake/backfill_sidecars.sh --dry-run --skip-hash
```

`--force` overwrites existing sidecars / checksums. Cohorts without
`metadata/external/samples.tsv` rows get a **header-only** samplesheet and
`status: samplesheet_incomplete` in the manifest.

## Run a conversion pipeline

```bash
# default: stage + convert + attach-meta + check  (no download)
bash pipelines/run_mathys2024_hip.sh

# full including fetch
bash pipelines/run_franjic2022_hip.sh --all

# dry-run attach only
bash pipelines/run_tosoni2026_dg.sh --attach-meta --dry-run

# Zhou sample pilot (default Sample38); full AHN needs Zhou_meta
ZHOU_MODE=sample bash pipelines/run_zhou2022_hip.sh --convert --check
```

| Script | Status |
|--------|--------|
| `run_franjic2022_hip.sh` | ready |
| `run_mathys2024_hip.sh` | ready (Synapse token for `--download`) |
| `run_disouky2026_hip.sh` | ready |
| `run_tosoni2026_dg.sh` | ready |
| `run_dumitru2025_hip.sh` | ready |
| `run_thompson2025_hip.sh` | ready |
| `run_zhou2022_hip.sh` | partial (`ZHOU_MODE=full` blocked without Zhou_meta) |
| `run_seaad2026_hip.sh` | organize publisher h5ads + provenance |

See `pipelines/datasets.tsv` and `docs/reorg_and_pipeline_plan.md`.

Shared flags: `--download --stage --convert --attach-meta --check --all --skip-download --dry-run --overwrite`.  
Outputs never write into `_h5ad_test` unless `ALLOW_ARCHIVE_WRITE=1`.

## Core tools (one-offs / debugging)

```bash
python lib/convert_to_h5ad.py --help
python lib/add_metadata.py --help
python lib/check_h5ad.py path/or/dir --recursive --deep --summary-tsv checks.tsv
python lib/provenance.py init --dataset ID --out-dir DIR
python lib/write_sidecars.py --help
```

### Attach metadata (keys)

```bash
# Donor only (obs already has patient id)
python lib/add_metadata.py \
  --input mathys_hip.h5ad \
  --patient-meta custom/1a_Metadata_donor_integraion_Mathys.csv \
  --obs-patient-key projid --patient-key individual \
  --require-full-patient-match \
  --output mathys_hip_with_meta.h5ad

# Cell + patient (Disouky-style)
python lib/add_metadata.py \
  --input disouky.h5ad \
  --cell-meta custom/seurat_metadata.csv \
  --patient-meta custom/1a_Metadata_donor_integraion_Disouky.csv \
  --cell-barcode-col 0 --cell-patient-key orig.ident --patient-key individual \
  --subset-to-cell-meta --require-full-barcode-overlap --require-full-patient-match \
  --output disouky_with_metadata.h5ad
```

### Formats (`convert_to_h5ad.py`)

| `--format` | Input |
|------------|--------|
| `10x_3p` | MTX / H5; `--all-triplets` for many libraries |
| `multiome` | 10x multiome; `--modality rna\|atac\|both` |
| `rds` | Seurat / SCE via `lib/convert_rds.R` |
| `splitseq-zhou` | Zhou GEO `.txt.gz`; `--ahn-zhou` for full AHN build |

## Provenance

Each pipeline run writes `external/h5ad/<dataset>/provenance/<run_id>.json` and
`provenance/latest.json` (git commit, commands, inputs/outputs, join keys).

Vault-level `PROVENANCE.md` is separate (download / registry backfill).

## Docs

- `docs/reorg_and_pipeline_plan.md` — reorg + wrapper design
- `docs/intake_runbook.md` — historical download/convert command log
- `old/README.md` — archived scripts

## Install

```bash
pip install -r requirements.txt
# For --format rds: R + anndataR, SeuratObject, SingleCellExperiment, rhdf5
```
