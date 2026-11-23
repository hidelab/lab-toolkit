# sc_to_h5ad

Convert external snRNA-seq / multiome count matrices to AnnData (`.h5ad`), attach
cell and donor metadata, and record provenance.

## Layout

```text
sc_to_h5ad/
  lib/           # convert_to_h5ad, add_metadata, check_h5ad, provenance, …
  pipelines/     # per-dataset wrappers (download → stage → convert → attach → check)
  docs/          # plans + intake runbook
  old/           # preserved one-offs (not deleted)
```

**Data layout** (under each project in `data_repo/external/…/<dataset>/`):

| Dir | Contents |
|-----|----------|
| `download/` | As-fetched publisher / GEO / Synapse / S3 files (checksum targets) |
| `custom/` | HideLab-curated tables (`1a_Metadata_*`, `donor_metadata.csv`, …) |
| `staging/` | Derived intermediates (extracted tars, Franjic features, Thompson `metadata_master`) |

**Deliverables:** `$DATA_REPO/external/h5ad/<dataset>/` (+ `provenance/`).  
**Frozen pilots:** `$DATA_REPO/external/_h5ad_test/` — do not overwrite (see plan).

## Environments

| Stage | Conda env |
|-------|-----------|
| Download / checksums | `RNAseq_align_qc` (from `$DATA_REPO`) |
| Convert / meta / check | `sc_h5ad` |

```bash
export DATA_REPO=/data/work/HideLab/data_repo
export SC=/data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad
conda activate sc_h5ad
cd "$SC"
```

## Run a dataset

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

## Docs

- `docs/reorg_and_pipeline_plan.md` — reorg + wrapper design
- `docs/intake_runbook.md` — historical download/convert command log
- `old/README.md` — archived scripts

## Install

```bash
pip install -r requirements.txt
# For --format rds: R + anndataR, SeuratObject, SingleCellExperiment, rhdf5
```
