# Bulk RNA-Seq Pipeline

Config-driven end-to-end bulk RNA-Seq analysis in R, starting from gene expression counts and sample metadata.

## Quick start

1. Install dependencies (once):

```r
install.packages(c("yaml", "ggplot2", "pheatmap", "dplyr", "tibble", "ggrepel", "msigdbr"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "DESeq2", "edgeR", "limma", "sva", "fgsea", "org.Hs.eg.db",
  "biomaRt", "ComplexHeatmap"
))
```

2. Edit `config/config.yml` for your counts input and analysis settings.

3. Run from the pipeline directory:

```bash
cd bulk_rna_pipeline
Rscript scripts/run_pipeline.R
```

Or with a custom config:

```bash
Rscript scripts/run_pipeline.R --config config/my_analysis.yml
```

### Running on a laptop (network drive)

If the pipeline lives on a mounted network path (e.g. `/Users/Shared/Remote/data/work/HideLab/...`), prefer a **pre-built counts matrix** rather than loading dozens of per-sample `.counts` files:

```yaml
input:
  counts_dir: null
  counts_matrix: "output/data/counts_matrix_exon.csv"
```

Building the matrix from raw counts once (~4–5 min over the network) and reusing the CSV makes day-to-day runs much faster.

---

## Phenotype heatmap (standalone)

> Prefer the independent tool at
> `../tools/plot_phenotype_heatmap/` for general use (own config, input, output, and README).
> A copy of the plotting script also remains under `scripts/` in this pipeline for convenience.

Generate a two-panel clinical-metadata heatmap from the phenotype CSV (participants as columns; traits as rows), without running the full pipeline:

```bash
Rscript scripts/plot_phenotype_heatmap.R
Rscript scripts/plot_phenotype_heatmap.R \
  --input input/RADCOBUADRC_phenotype_processed.csv \
  --output output/phenotype_heatmap.png \
  --config config/config.yml \
  --legend-style continuous

# Generate both legend formats for comparison
Rscript scripts/plot_phenotype_heatmap.R --legend-style both

# Use plain white instead of hatched missing cells
Rscript scripts/plot_phenotype_heatmap.R --missing-style white
```

Both panels contain the same rows: **Sex, ApoE, Braak, Thal, HVLT, Res status,
Cogsup. status, CDR, and AD status**. Cohort-inapplicable or missing values are
shown with diagonal hatching by default, distinguishing them from real zero
values. Use `--missing-style white` for the original plain-white appearance.

AD status for BU is derived with the same rules as the pipeline (`CDR` / neuritic plaques / Braak). Requires `ggplot2` (uses `patchwork` or `cowplot` for layout when available).

---

## Inputs

### Counts (choose one option in `config/config.yml`)

| Option | Config key | Description |
|--------|------------|-------------|
| **A — Pre-built matrix** | `counts_matrix` | Single CSV, **genes × samples** (recommended on laptop) |
| **B — Per-sample files** | `counts_dir` | Recursively loads `*_exon.counts` or `*_genebody.counts` from the processed BulkRNASeq repo |
| **C — Multi-cohort CSVs** | `counts_matrices` | Named list of cohort CSV paths, column-bound on shared gene IDs |

**Option B details** (`01_load_data.R`):

- Set `counts_dir` to the BulkRNASeq processed folder (e.g. `.../data_repo/processed/BulkRNASeq`)
- Set `counts_type: exon` (default) or `genebody` (alias: `totalbody`)
- Sample IDs are parsed from filenames (`BVAX131`, `RAD1014`, `A2004.28`, etc.)
- Writes `output/data/counts_matrix_<type>.csv` at run time

**Option C example:**

```yaml
counts_matrices:
  RADCO: "input/totalRNA_RADCO_Brain.csv"
  BUADRC: "input/totalRNA_BUADRC_Brain.csv"
```

Do **not** put a single file path under `counts_matrices` — use `counts_matrix` instead.

### Metadata

| File | Description |
|------|-------------|
| `input/RADCOBUADRC_phenotype_processed.csv` | Combined sample metadata (bundled example) |
| GTF (optional) | Required only when `filtering.protein_coding_only: true` |

Configure metadata path and sample ID column under `input.sample_metadata` and `input.sample_id_column`.

---

## Outputs

```
output/
  data/
    counts_matrix_<exon|genebody>.csv   # merged counts (genes x samples)
    counts_after_biotype_filter.csv       # counts after optional protein-coding / biotype filter (genes × samples)
    counts_filtered.csv                   # counts after low-expression filterByExpr (used for QC, DE, GSEA)
    gene_filter_stats.csv                 # before/after gene counts and filterByExpr settings
    sample_metadata_derived.csv           # input metadata plus derived phenotype columns (AD status, etc.)
    comparison_summary.csv                # per-comparison DE run status, sample sizes, and model details
    gsea_summary.csv                      # per-comparison/collection GSEA status and pathway counts
    gene_mapping/                       # symbol → Ensembl mapping reports
      org.Hs.eg.db_mapping.csv
      biomaRt_mapping.csv
      gene_mapping_all_methods.csv
      gene_mapping_summary.csv
    qc/
      sample_qc_metrics.csv
      pca_coordinates.csv
      pca_covariate_r2.csv
      covariate_counts/
    de/
      <comparison>/
        DE_<comparison>.csv             # gene, gene_symbol_org.Hs.eg.db, gene_symbol_biomaRt, gene_type
        DE_<comparison>_model.txt
    gsea/
      <collection>/
        GSEA_<comparison>.csv
        GSEA_<comparison>_significant.csv
  figures/
    qc/                                 # library size, PCA, correlation, variance partition
    qc/covariate_counts/
    qc/batch_correction/                # PCA before/after limma & ComBat (QC only)
    de/<comparison>/
      volcano_plot.png                  # no labels
      volcano_plot_labeled.png          # all genes; significant genes labeled (gene symbols)
      volcano_plot_top10.png            # all genes; top 10 FDR-significant genes labeled (|FC| >= 1.5)
      ma_plot.png
      ma_plot_labeled.png               # all genes; significant genes labeled
      ma_plot_top10.png                 # all genes; top 10 by |FC| labeled
      gene_boxplots/                    # per-gene VST expression boxplots
        APOE_boxplot.png
        all_genes_boxplot.png
    gsea/<comparison>/<collection>/
  logs/
```

See `changes.md` for a detailed comparison with the original colleague analysis.

---

## Key config flags

### Filtering & QC

- `filtering.protein_coding_only` — set `true` to restrict to protein-coding genes (requires `filtering.gtf_file`)
- `filtering.per_group` / `filtering.group_variable` — `filterByExpr` keeps genes expressed in ≥`min_prop` of samples in **at least one** group (default: `cohort`)
- `quality_control.batch_correction.preserve_covariates` — biological variables to **retain** while removing batch effects in QC plots only (`cohort`, `AD_comparison`, etc.)

### Visualization

- `visualization.volcano.fdr_cutoff` — FDR threshold for volcano plot coloring and labels
- `visualization.volcano.top_genes` — top-gene labeling for volcano and MA plots: `enabled`, `n` (default 10), `fold_change_cutoff` (default 1.5); labels up to `n` genes with largest |log2FC| among genes already significant in the labeled plot (same padj threshold) that also pass the fold-change cutoff
- `visualization.gene_boxplots` — list of genes (symbols or Ensembl IDs) for per-comparison VST boxplots
- `visualization.gene_boxplots.mapping` — symbol ↔ Ensembl via `org.Hs.eg.db` and/or `biomaRt`; DE CSVs get separate `gene_symbol_org.Hs.eg.db` and `gene_symbol_biomaRt` columns (`unmapped_label`, default `not_mapped`); reports under `data/gene_mapping/`

### Phenotype & DE

- `phenotype_derivation.ad_status` — rules for AD vs non-AD labels (BU pathology criteria + all RADCO as non-AD)
- `comparisons[].covariates` — per-comparison DESeq2 covariates; collinear terms are auto-dropped (see `PIPELINE_SUMMARY.md`)

### GSEA

- `geneset_enrichment` — fgsea via **msigdbr** (default: Hallmark); supports multiple MSigDB collections or GMT fallback

#### GSEA gene set options (`geneset_enrichment.collections`)

| Preset | MSigDB collection | Description |
|--------|-------------------|-------------|
| `hallmark` | H | 50 hallmark pathways (recommended default) |
| `c2_cp` | C2 CP | Canonical pathways |
| `c2_all` | C2 | All curated gene sets |
| `c5_bp` / `c5_mf` / `c5_cc` | C5 GO | Biological process / MF / CC |
| `c6_oncogenic` | C6 | Oncogenic signatures |
| `c7_immunologic` | C7 | Immunologic signatures |
| `all` | all | Entire MSigDB (slow; many tests) |

Run multiple collections by listing them under `collections:`. Use `source: gmt` with a local `gmt_file` for offline/frozen analysis.

### Configured comparisons

| Priority | Name | Contrast | Samples | Notes |
|----------|------|----------|---------|-------|
| 1 | `AD_vs_nonAD_BU_only` | AD vs non-AD within BUADRC only | 7 vs 7 | Primary; covariates: Sex, RIN, age_death |
| 2 | `AD_vs_nonAD_cross_cohort` | AD (BU) vs non-AD (BU controls + all RADCO) | 7 vs 23 | Cross-cohort; covariates: cohort, Batch, Sex, RIN, age_death |
| 3 | `Resilient_vs_Resistant` | Resilient vs Resistant (RADCO endophenotype) | 8 vs 8 | RADCO only |
| 4 | `AD_vs_Resilient` | AD (BU) vs Resilient (RADCO endophenotype + BU CDR<2 fallback) | 7 vs 17 | |
| 5 | `Superager_vs_Average` | Superager vs Average (RADCO cognition) | 5 vs 11 | RADCO only |
| 6 | `AD_vs_nonAD_BU_only_NO_RIN` | AD vs non-AD within BUADRC only | 7 vs 7 | Same as #1 without RIN; covariates: Sex, age_death |

Sample counts reflect the current bundled dataset; enable/disable or edit contrasts in `comparisons` in `config/config.yml`.

See `PIPELINE_SUMMARY.md` for architecture overview and `changes.md` for a full diff vs the original project.
