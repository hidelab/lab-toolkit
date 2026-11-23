# Bulk RNA-Seq Pipeline — Review and Summary

## Review of the original project

Your colleague built a multi-step RADCO/BUADRC brain RNA-Seq workflow across four numbered folders. The logic is sound for a research project, but the code is hard to reuse as a general pipeline.

### What works well

1. **DESeq2 for differential expression** — Covariate-adjusted design formulas and explicit contrasts are appropriate for bulk RNA-Seq.
2. **edgeR `filterByExpr`** — Standard low-expression filtering (≥10 counts in ≥50% of samples).
3. **VST normalization for QC** — PCA on variance-stabilized counts is the right approach.
4. **Variance partitioning** — R² of covariates on PCs helps assess batch and biological drivers of variation.
5. **Volcano plots and fgsea GSEA** — Clear downstream interpretation.

### Issues and limitations (addressed in new pipeline)

| Area | Issue |
|------|--------|
| **Structure** | Steps split across folders with inconsistent paths |
| **Configuration** | Hard-coded `option` switches; editing source to change analysis |
| **Inputs** | STAR TSV preprocessing required; not counts-matrix driven |
| **Gene filtering** | Global `filterByExpr`; protein-coding hard-coded |
| **Comparisons** | One DE contrast run manually at a time |
| **GSEA** | Manual script; fixed C2 GMT; single comparison |
| **Reproducibility** | No config file, logging, or model documentation |

See **`changes.md`** for a full side-by-side comparison of analysis decisions.

---

## New pipeline: `bulk_rna_pipeline/`

A self-contained, config-driven R pipeline starting from **gene expression counts** (genes × samples) plus **sample metadata**.

### Pipeline steps

```
config/config.yml
        ↓
01_load_data.R              Load counts (matrix, multi-cohort CSV, or BulkRNASeq .counts files)
        ↓
07_derive_comparisons.R     Derive AD_comparison, AD_vs_Resilient_group columns
        ↓
02_annotate_genes.R         Optional protein-coding filter (GTF); gene symbol mapping helpers
        ↓
03_filter_genes.R           edgeR::filterByExpr (per-group by default)
        ↓
04_quality_control.R        Library size, PCA, variance partition, covariate counts
        ↓
08_batch_correction_qc.R    Batch-correction PCA (limma + ComBat; visualization only)
        ↓
05_differential_expression.R   DESeq2 per configured comparison
        ↓
06_plot_de.R                  Volcano (labeled + unlabeled), MA plots, gene boxplots
        ↓
09_gsea_enrichment.R          fgsea via msigdbr (default: Hallmark)
```

Gene symbol mapping reports (`org.Hs.eg.db` + `biomaRt`) are written after expression filtering when `visualization.gene_boxplots` is enabled.

### Directory layout

```
bulk_rna_pipeline/
├── input/                    # Bundled example metadata (+ legacy cohort CSVs)
├── config/config.yml
├── scripts/
│   ├── run_pipeline.R        # Main entry point
│   └── R/                    # Modular scripts (01–09)
├── output/                   # Created at run time
├── README.md                 # Quick start
├── PIPELINE_SUMMARY.md       # This file
└── changes.md                # Detailed diff vs original analysis
```

### Counts input modes (`01_load_data.R`)

| Mode | Config | Notes |
|------|--------|-------|
| Pre-built matrix | `counts_matrix` | Single CSV, genes × samples; fastest for laptop/network drive |
| BulkRNASeq repo | `counts_dir` + `counts_tool` + `counts_type` + `counts_unit` | Loads `*_{tool}_{exon\|genebody}.{fragment\|reads}.counts` recursively; writes merged matrix |
| Multi-cohort | `counts_matrices` | Named list; column-bind on shared Ensembl IDs |

Priority: `counts_dir` → `counts_matrix` → `counts_matrices`. When using `counts_dir`, `counts_tool` and `counts_unit` are required (no defaults).

### Configured comparisons (priority order)

| Priority | Name | Contrast | Samples |
|----------|------|----------|---------|
| 1 | `AD_vs_nonAD_BU_only` | AD vs non-AD within BUADRC | 7 vs 7 |
| 2 | `AD_vs_nonAD_cross_cohort` | AD (BU) vs non-AD (BU controls + all RADCO) | 7 vs 23 |
| 3 | `Resilient_vs_Resistant` | RADCO endophenotype | 8 vs 8 |
| 4 | `AD_vs_Resilient` | AD (BU) vs Resilient (RADCO + BU CDR&lt;2 fallback) | 7 vs 17 |

### Key config sections

| Section | Purpose |
|---------|---------|
| `input.counts_matrix` / `counts_dir` / `counts_matrices` | Counts input (see table above) |
| `input.counts_tool` | `featureCounts` or `htseq-count` (required for `counts_dir`) |
| `input.counts_type` | `exon` or `genebody` when using `counts_dir` |
| `input.counts_unit` | `fragment` or `reads` (required for `counts_dir`) |
| `filtering` | Expression filter; optional protein-coding; **per-group** `filterByExpr` |
| `phenotype_derivation` | AD/non-AD rules; AD vs Resilient CDR fallback |
| `quality_control` | PCA covariates; batch-correction QC with `preserve_covariates` |
| `comparisons` | DE contrasts, covariates, cohort filters |
| `visualization` | Volcano, MA plots, gene boxplots, selected-gene cross-comparison summary, symbol mapping |
| `geneset_enrichment` | msigdbr collections (default Hallmark) or GMT fallback |

### DESeq2 design: collinearity handling (`05_differential_expression.R`)

Covariates are filtered in two steps before fitting DESeq2:

1. **Non-varying covariates** — dropped if only one unique non-NA value in the comparison subset (`filter_varying_covariates`).
2. **Rank-deficient design** — the dummy-coded model matrix is checked with QR decomposition. If `rank < ncol`, the **last covariate in the config list** is removed and the check repeats until full rank. The testing variable is never dropped.

Removed covariates are logged in `DE_<comparison>_model.txt` and `comparison_summary.csv`.

### Batch correction QC (`08_batch_correction_qc.R`)

Visualization only — does **not** modify counts used for DE.

- Corrects VST data for `batch_variable` using limma and/or ComBat
- `preserve_covariates` — biological terms kept in the correction model (e.g. `cohort`, `AD_comparison`) so batch is removed without erasing real biology
- Outputs before/after PCA plots under `figures/qc/batch_correction/`

### Gene symbol mapping (`02_annotate_genes.R`)

Used for volcano labels, gene boxplots, DE tables, and mapping reports:

| Method | Source |
|--------|--------|
| GTF | `gene_name` from annotation file (if configured) |
| `org.Hs.eg.db` | `AnnotationDbi::mapIds` (SYMBOL ↔ ENSEMBL) |
| `biomaRt` | Ensembl BioMart query (configurable version, e.g. 114) |

**DE tables** (`data/de/<comparison>/DE_<comparison>.csv`) include:

| Column | Meaning |
|--------|---------|
| `gene` | Preferred symbol (GTF → org.Hs.eg.db → biomaRt → Ensembl ID) |
| `gene_symbol_org.Hs.eg.db` | Ensembl → symbol via `org.Hs.eg.db` (`not_mapped` if none) |
| `gene_symbol_biomaRt` | Ensembl → symbol via biomaRt (`not_mapped` if none) |
| `gene_type` | Gene biotype from GTF (`gene_biotype` / `gene_type`; `not_mapped` if GTF unset or ID missing) |

Set `filtering.gtf_file` in `config/config.yml` to populate `gene_type` (and optional protein-coding filtering).

Symbol → Ensembl reports for configured boxplot genes are written separately under `output/data/gene_mapping/`.

### Main outputs

| Output | Description |
|--------|-------------|
| `data/counts_matrix_{tool}_{type}.{unit}.csv` | Merged counts matrix from `counts_dir` (genes × samples) |
| `data/de/<comparison>/DE_<comparison>.csv` | DESeq2 results |
| `data/de/<comparison>/DE_<comparison>_model.txt` | Design formula, covariates used/removed |
| `data/comparison_summary.csv` | DE run status per comparison |
| `data/sample_metadata_derived.csv` | Metadata with derived group columns |
| `data/gene_mapping/` | Symbol → Ensembl mapping reports per method |
| `data/qc/` | Sample metrics, PCA coordinates, covariate R² |
| `data/gsea/<collection>/` | GSEA results |
| `figures/de/<comparison>/volcano_plot.png` | Volcano without labels |
| `figures/de/<comparison>/volcano_plot_labeled.png` | Volcano with gene symbol labels |
| `figures/de/<comparison>/volcano_plot_top10.png` | Volcano with all genes; top FDR-significant genes by \|log2FC\| labeled (\|FC\| ≥ 1.5; up to 10) |
| `figures/de/<comparison>/ma_plot.png` | MA plot without labels |
| `figures/de/<comparison>/ma_plot_labeled.png` | MA plot with significant gene labels |
| `figures/de/<comparison>/ma_plot_top10.png` | MA plot with all genes; top genes by \|log2FC\| labeled |
| `figures/de/<comparison>/gene_boxplots/` | VST boxplots for configured genes |
| `data/gene_summary/selected_genes_de_long.csv` | Selected genes × comparisons: log2FC, pvalue, padj |
| `data/gene_summary/selected_genes_de_wide.csv` | Wide form of the same stats |
| `figures/de/selected_genes/selected_genes_log2fc_heatmap.png` | log2FC heatmap; stars or padj in cells |
| `figures/qc/batch_correction/` | PCA before/after batch correction |
| `logs/config_used.yml` | Exact config YAML copied at run start |
| `logs/config_resolved.yml` | Config with resolved absolute paths |
| `logs/sessionInfo.txt` | R session / package versions |

### Run

```bash
cd bulk_rna_pipeline
Rscript scripts/run_pipeline.R
```

On a network-mounted drive, set `counts_matrix` to a pre-built CSV for faster startup.

### Required packages

Checked at startup by `run_pipeline_preflight()` (config-gated):

- CRAN: `yaml`, `ggplot2`, `pheatmap`, `dplyr`, `tibble`, `ggrepel`, `msigdbr`, `stringr` (GSEA)
- Bioconductor: `DESeq2`, `edgeR`, `fgsea`, `org.Hs.eg.db`, `limma` / `sva` (batch QC methods), `biomaRt` (if mapping enabled)
- Optional: `ComplexHeatmap` (variance-partition plot; falls back to `pheatmap`)

Preflight also verifies metadata/counts paths, GTF (when set), and required `counts_tool` / `counts_type` / `counts_unit` for `counts_dir`.
