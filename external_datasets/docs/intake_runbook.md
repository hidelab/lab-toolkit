# External Single-Cell & Multiome Dataset Intake and `.h5ad` Processing Documentation

> **Note (2026-11 reorg / rename):** Package is now `external_datasets/` (formerly `sc_to_h5ad/`). Prefer `pipelines/run_<dataset>.sh`. New deliverables go to `external/h5ad/<dataset>/` (not `_h5ad_test`). Sidecar backfill: `intake/backfill_sidecars.sh`. See `reorg_and_pipeline_plan.md` and the package `README.md`. This runbook keeps the historical command log (paths may still say `sc_to_h5ad`).


This document records the complete Unix workflow used to download external single-nucleus RNA-seq (snRNA-seq) and Multiome datasets, verify checksums, convert raw/processed matrices into standardized `.h5ad` files, attach cell- and donor-level metadata, and validate the resulting AnnData objects.

---

## Table of Contents
1. [Environment Setup](#1-environment-setup)
   - [Data Intake Environment (`RNAseq_align_qc`)](#data-intake-environment-rnaseq_align_qc)
   - [H5AD Conversion & Metadata Environment (`sc_h5ad`)](#h5ad-conversion--metadata-environment-sc_h5ad)
2. [Part I: External Dataset Downloads & Checksum Verification](#2-part-i-external-dataset-downloads--checksum-verification)
   - [Download Summary Table](#download-summary-table)
   - [Dataset-Specific Intake Commands](#dataset-specific-intake-commands)
3. [Part II: `.h5ad` Conversion & Metadata Integration](#3-part-ii-h5ad-conversion--metadata-integration)
   - [Conversion & Metadata Summary Table](#conversion--metadata-summary-table)
   - [Dataset-Specific Conversion & Metadata Commands](#dataset-specific-conversion--metadata-commands)
4. [Part III: Quality Control & `.h5ad` Validation](#4-part-iii-quality-control--h5ad-validation)

---

## 1. Environment Setup

### Data Intake Environment (`RNAseq_align_qc`)
All dataset download and checksum operations were run from `/data/work/HideLab/data_repo`.

```bash
cd /data/work/HideLab/data_repo
conda activate RNAseq_align_qc
export DATA_REPO=/data/work/HideLab/data_repo

# Optional dependencies installed for Synapse and AWS S3 intake
python3 -m pip install synapseclient
conda install -n RNAseq_align_qc -c conda-forge awscli

# Validate external dataset metadata schema prior to intake
python3 tools/validate_metadata.py --datasets metadata/datasets_external.tsv
```

### H5AD Conversion & Metadata Environment (`sc_h5ad`)
All `.h5ad` generation, metadata merging, and inspection steps were executed from `/data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad`.

```bash
# Create Conda environment with Python and R interoperability packages
conda create -n sc_h5ad -c conda-forge python=3.11 numpy scipy pandas h5py anndata scanpy -y
conda activate sc_h5ad
conda install -c conda-forge -c bioconda \
  r-base r-seuratobject r-seurat \
  bioconductor-singlecellexperiment bioconductor-anndatar bioconductor-rhdf5 \
  r-biocmanager zlib libpng r-png r-reticulate -y

# Set working directory and common I/O variables
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad
EXT=/data/work/HideLab/data_repo/external
OUT=/data/work/HideLab/data_repo/external/_h5ad_test
mkdir -p "$OUT"
```

---

## 2. Part I: External Dataset Downloads & Checksum Verification

### Download Summary Table

| Dataset | Intake Method | Source / Tooling | Destination Directory |
| :--- | :--- | :--- | :--- |
| **franjic2022_hip** | `./tools/external_intake/fetch_processed.sh` | Standard external intake + `parse_filenames.py` | `$DATA_REPO/external/snrna_seq/franjic2022_hip` |
| **zhou2022_hip** | `./tools/external_intake/fetch_processed.sh` | Standard external intake | `$DATA_REPO/external/snrna_seq/zhou2022_hip` |
| **thompson2025_hip** | `./tools/external_intake/fetch_processed.sh` | Standard external intake | `$DATA_REPO/external/snrna_seq/thompson2025_hip` |
| **dumitru2025_hip** | `./tools/external_intake/fetch_processed.sh` | Standard external intake | `$DATA_REPO/external/snrna_seq/dumitru2025_hip` |
| **tosoni2026_dg** | `./tools/external_intake/fetch_processed.sh` | Standard external intake | `$DATA_REPO/external/snrna_seq/tosoni2026_dg` |
| **mathys2024_hip** | `python3 tools/external_intake/fetch_mathys2024_hip.py` | Synapse API (`synapseclient` + `SYNAPSE_AUTH_TOKEN`) | `$DATA_REPO/external/snrna_seq/mathys2024_hip` |
| **seaad2026_hip** | `./tools/external_intake/fetch_processed.sh` | AWS S3 (`awscli`) | `$DATA_REPO/external/snrna_seq/seaad2026_hip` |
| **disouky2026_hip** | `fetch_processed.sh` + `curl` | Standard intake + NCBI GEO FTP (`GSE268609`) | `$DATA_REPO/external/multiome_rna_atac/disouky2026_hip` |

### Dataset-Specific Intake Commands

#### 1. Franjic et al. (2022) — Hippocampus (`franjic2022_hip`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh franjic2022_hip
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
./tools/external_intake/verify_checksums.sh

python3 tools/parse_filenames.py \
  --repo-root "$DATA_REPO" \
  "$DATA_REPO/external/snrna_seq/franjic2022_hip" \
  --external \
  --external-manifest metadata/external_files_processed.tsv \
  --md5-manifest "$DATA_REPO/checksums/external/md5_manifest.tsv" \
  --aliases metadata/external/id_aliases.tsv \
  --out metadata/external/files_franjic.tsv
```

#### 2. Zhou et al. (2022) — Hippocampus (`zhou2022_hip`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh zhou2022_hip
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

#### 3. Thompson et al. (2025) — Hippocampus (`thompson2025_hip`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh thompson2025_hip
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

#### 4. Dumitru et al. (2025) — Hippocampus (`dumitru2025_hip`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh dumitru2025_hip
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

#### 5. Tosoni et al. (2026) — Dentate Gyrus (`tosoni2026_dg`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh tosoni2026_dg
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

#### 6. Mathys et al. (2024) — Hippocampus (`mathys2024_hip`)
*Requires a Synapse Personal Access Token (PAT) with both `view` and `download` scopes.*
```bash
cd /data/work/HideLab/data_repo
export SYNAPSE_AUTH_TOKEN="<SYNAPSE_PAT_WITH_VIEW_AND_DOWNLOAD_SCOPES>"
python3 tools/external_intake/fetch_mathys2024_hip.py ./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

#### 7. SEA-AD (2026) — Hippocampus (`seaad2026_hip`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh seaad2026_hip
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

#### 8. Disouky et al. (2026) — Hippocampus Multiome (`disouky2026_hip`)
```bash
cd /data/work/HideLab/data_repo
./tools/external_intake/fetch_processed.sh disouky2026_hip

# Download supplementary ATAC fragments and peaks directly from NCBI GEO (GSE268609)
cd /data/work/HideLab/data_repo/external/multiome_rna_atac/disouky2026_hip
curl -fL --retry 5 --retry-delay 10 -C - \
  -o GSE268609_Aggregated_atac_fragments.tsv.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268609/suppl/GSE268609_Aggregated_atac_fragments.tsv.gz"
curl -fL --retry 5 --retry-delay 10 \
  -o GSE268609_recall_peaks.bed.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268609/suppl/GSE268609_recall_peaks.bed.gz"

# Regenerate MD5 manifest
cd /data/work/HideLab/data_repo
./tools/md5_manifest.sh "$DATA_REPO/external" "$DATA_REPO/checksums/external"
```

---

## 3. Part II: `.h5ad` Conversion & Metadata Integration

### Conversion & Metadata Summary Table

| Dataset | Input Format | Conversion Command / Mode | Metadata Join Keys (`h5ad` $\rightarrow$ `patient`) | Output File(s) in `_h5ad_test/` |
| :--- | :--- | :--- | :--- | :--- |
| **zhou2022_hip** | Split-seq `.txt.gz` | `--format splitseq-zhou` | — *(test sample only)* | `zhou_Sample38.h5ad` |
| **mathys2024_hip** | Seurat `.rds` | `--format rds` | `projid` $\rightarrow$ `individual` | `mathys_hip.h5ad`, `mathys_hip_with_meta.h5ad` |
| **disouky2026_hip** | Multiome MTX + ATAC | `--format multiome --modality both` | Barcode (`col 0`), `orig.ident` $\rightarrow$ `individual` | `disouky.h5ad`, `disouky_with_metadata.h5ad` |
| **franjic2022_hip** | 10x MTX + custom TSVs | `--format 10x_3p` + `--attach-meta` | `cell_name`, `projid` $\rightarrow$ `individual` | `franjic2022_hip.h5ad`, `franjic2022_hip_with_meta.h5ad` |
| **tosoni2026_dg** | Seurat `.RDS` (Adult/Fetal) | `--format rds --assay RNA` | `sample` $\rightarrow$ `individual` | `tosoni_adultgc_with_meta.h5ad`, `tosoni_fetal_with_meta.h5ad` |
| **dumitru2025_hip** | 10x MTX triplets | `--format 10x_3p --all-triplets` | — *(conversion only)* | `dumitru_DG411_1.h5ad`, `dumitru2025_hip/` |
| **thompson2025_hip** | 10x MTX triplets + SCE CSVs | `--format 10x_3p --all-triplets` | Master metadata built (`metadata_master/`) | `thompson2025_hip/` |

### Dataset-Specific Conversion & Metadata Commands

#### 1. Zhou et al. (2022) — Hippocampus (`zhou2022_hip`)
```bash
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Convert test sample
python convert_to_h5ad.py --format splitseq-zhou \
  --input /data/work/HideLab/data_repo/external/snrna_seq/zhou2022_hip/GSE198323_Sample38.txt.gz \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/zhou_Sample38.h5ad \
  --sample Sample38

# Check for duplicate matrix files across GSM/GSE archives
cd /data/work/HideLab/data_repo/external/snrna_seq/zhou2022_hip
ls GSM*.txt.gz GSE198323_*.txt.gz | grep -v barcode | \
  xargs -P 8 -I{} sh -c 'printf "%s\t%s\n" "$(gzip -dc "{}" | md5sum | awk "{print \$1}")" "{}"' | \
  sort | awk -F'\t' '{h[NR]=$1;f[NR]=$2;c[$1]++} END{for(i=1;i<=NR;i++) printf "%s  %s%s\n",h[i],f[i],(c[h[i]]>1?"   <-- DUPLICATE":"")}' | \
  tee md5_matrices.txt
```

#### 2. Mathys et al. (2024) — Hippocampus (`mathys2024_hip`)
```bash
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Convert Seurat RDS to h5ad
python convert_to_h5ad.py --format rds \
  --input /data/work/HideLab/data_repo/external/snrna_seq/mathys2024_hip/Hippocampus.rds \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/mathys_hip.h5ad \
  --sample Mathys

# Attach donor metadata (projid -> individual)
python add_metadata.py \
  --input /data/work/HideLab/data_repo/external/_h5ad_test/mathys_hip.h5ad \
  --patient-meta /data/work/HideLab/data_repo/external/snrna_seq/mathys2024_hip/1a_Metadata_donor_integraion_Mathys.csv \
  --obs-patient-key projid \
  --patient-key individual \
  --require-full-patient-match \
  --overwrite \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/mathys_hip_with_meta.h5ad
```

#### 3. Disouky et al. (2026) — Hippocampus Multiome (`disouky2026_hip`)
```bash
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Convert Multiome (RNA + ATAC) to h5ad
python convert_to_h5ad.py --format multiome \
  --input /data/work/HideLab/data_repo/external/multiome_rna_atac/disouky2026_hip \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/disouky \
  --modality both

# Attach Seurat cell-level metadata and donor-level metadata
python add_metadata.py \
  --input /data/work/HideLab/data_repo/external/_h5ad_test/disouky.h5ad \
  --cell-meta /data/work/HideLab/data_repo/external/multiome_rna_atac/disouky2026_hip/seurat_metadata.csv \
  --patient-meta /data/work/HideLab/data_repo/external/multiome_rna_atac/disouky2026_hip/1a_Metadata_donor_integraion_Disouky.csv \
  --cell-barcode-col 0 \
  --cell-patient-key orig.ident \
  --patient-key individual \
  --require-full-barcode-overlap \
  --require-full-patient-match \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/disouky_with_metadata.h5ad \
  --subset-to-cell-meta
```

#### 4. Franjic et al. (2022) — Hippocampus (`franjic2022_hip`)
```bash
# 1. Generate 10x-compatible barcodes.tsv.gz and 3-column features.tsv.gz
cd /data/work/HideLab/data_repo/external/snrna_seq/franjic2022_hip
zcat GSE186538_Human_cell_meta.txt.gz | tail -n +2 | cut -f1 | gzip > GSE186538_Human_barcodes.tsv.gz
zcat GSE186538_Human_genes.txt.gz | awk 'BEGIN{OFS="\t"} {print $1,$1,"Gene Expression"}' | gzip > GSE186538_Human_features.tsv.gz

# 2. Convert MTX triplet to h5ad
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad
python convert_to_h5ad.py \
  --format 10x_3p \
  --input /data/work/HideLab/data_repo/external/snrna_seq/franjic2022_hip/ \
  --matrix GSE186538_Human_counts.mtx.gz \
  --features GSE186538_Human_features.tsv.gz \
  --barcodes GSE186538_Human_barcodes.tsv.gz \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/franjic2022_hip.h5ad

# 3. Attach cell-level metadata
python convert_to_h5ad.py --attach-meta \
  --input /data/work/HideLab/data_repo/external/_h5ad_test/franjic2022_hip.h5ad \
  --cell-meta /data/work/HideLab/data_repo/external/snrna_seq/franjic2022_hip/GSE186538_Human_cell_meta.txt.gz \
  --cell-meta-index cell_name \
  --require-full-overlap \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/franjic2022_hip_with_meta.h5ad

# 4. Merge donor-level metadata (projid -> individual)
python add_metadata.py \
  --input /data/work/HideLab/data_repo/external/_h5ad_test/franjic2022_hip_with_meta.h5ad \
  --cell-meta /data/work/HideLab/data_repo/external/snrna_seq/franjic2022_hip/GSE186538_Human_cell_meta.txt.gz \
  --patient-meta /data/work/HideLab/data_repo/external/snrna_seq/franjic2022_hip/donor_metadata.csv \
  --cell-barcode-col cell_name \
  --cell-patient-key projid \
  --patient-key individual \
  --cell-cols projid \
  --require-full-barcode-overlap \
  --require-full-patient-match \
  --overwrite \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/franjic2022_hip_with_meta.h5ad
```

#### 5. Tosoni et al. (2026) — Dentate Gyrus (`tosoni2026_dg`)
```bash
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Convert Adult GC and Fetal Seurat RDS files
python convert_to_h5ad.py --format rds \
  --input /data/work/HideLab/data_repo/external/snrna_seq/tosoni2026_dg/adultgc_filtered.RDS \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/tosoni_adultgc.h5ad \
  --sample Tosoni_adultgc \
  --assay RNA

python convert_to_h5ad.py --format rds \
  --input /data/work/HideLab/data_repo/external/snrna_seq/tosoni2026_dg/fetal_filtered.RDS \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/tosoni_fetal.h5ad \
  --sample Tosoni_fetal \
  --assay RNA

# Attach donor metadata (sample -> individual)
python add_metadata.py \
  --input /data/work/HideLab/data_repo/external/_h5ad_test/tosoni_adultgc.h5ad \
  --patient-meta /data/work/HideLab/data_repo/external/snrna_seq/tosoni2026_dg/1a_Metadata_donor_integraion_Tosoni.csv \
  --obs-patient-key sample \
  --patient-key individual \
  --require-full-patient-match \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/tosoni_adultgc_with_meta.h5ad

python add_metadata.py \
  --input /data/work/HideLab/data_repo/external/_h5ad_test/tosoni_fetal.h5ad \
  --patient-meta /data/work/HideLab/data_repo/external/snrna_seq/tosoni2026_dg/1a_Metadata_donor_integraion_Tosoni.csv \
  --obs-patient-key sample \
  --patient-key individual \
  --require-full-patient-match \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/tosoni_fetal_with_meta.h5ad
```

#### 6. Dumitru et al. (2025) — Hippocampus (`dumitru2025_hip`)
```bash
# Extract archives
cd /data/work/HideLab/data_repo/external/snrna_seq/dumitru2025_hip
unzip Adult_Human_Neurogenesis-main.zip
tar -xzvf gene_expression_data.tar.gz

cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Single sample test (DG411_1)
python convert_to_h5ad.py --format 10x_3p \
  --input /data/work/HideLab/data_repo/external/snrna_seq/dumitru2025_hip \
  --prefix DG411_1_ \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/dumitru_DG411_1.h5ad \
  --sample DG411_1

# Batch conversion of all triplets
python convert_to_h5ad.py --format 10x_3p \
  --input /data/work/HideLab/data_repo/external/snrna_seq/dumitru2025_hip \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/dumitru2025_hip \
  --all-triplets
```

#### 7. Thompson et al. (2025) — Hippocampus (`thompson2025_hip`)
```bash
# Extract raw archive and decompress SCE cell metadata
cd /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip
mkdir -p raw_files && tar -xvf GSE264624_RAW.tar -C raw_files/
gzip -d sce_colData_full.csv.gz

cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Convert all 10x triplets
python convert_to_h5ad.py --format 10x_3p \
  --input /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/raw_files/ \
  --output /data/work/HideLab/data_repo/external/_h5ad_test/thompson2025_hip/ \
  --all-triplets

# Build master metadata table
python build_thompson_master_metadata.py \
  --cell-meta /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/sce_colData_full.csv \
  --sample-meta /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/sample_metadata_from_sce.csv.gz \
  --donor-meta /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/donor_metadata_from_sce.csv.gz \
  --out-dir /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/metadata_master \
  --require-full-match
```

---

## 4. Part III: Quality Control & `.h5ad` Validation

### Batch Validation Script
```bash
cd /data/work/HideLab/user_space/sgupta/lab-toolkit/sc_to_h5ad

# Validate a single file
python check_h5ad.py /data/work/HideLab/data_repo/external/_h5ad_test/dumitru_DG411_1.h5ad --deep

# Recursively validate all generated .h5ad files and summarize key .obs columns
python check_h5ad.py /data/work/HideLab/data_repo/external/_h5ad_test --recursive --deep \
  --obs-cols sample,samplename,region,cluster \
  --summary-tsv /data/work/HideLab/data_repo/external/_h5ad_test/checks.tsv
```

### Quick Backed-Mode Inspection Snippet
```bash
python - <<'PY'
import anndata as ad
a = ad.read_h5ad("<path_to_file.h5ad>", backed="r")
print("obs:", list(a.obs.columns))
print(a.obs.head())
print(a.obs.dtypes)
PY
```