# Analysis Changes: Original Project vs `bulk_rna_pipeline`

This document summarizes how the new pipeline differs from your colleague's original RADCO/BUADRC bulk RNA-Seq workflow (`01_preprocessing` through `04_geneset_enrichment`).

---

## 1. Project structure and execution

| Aspect | Original project | New pipeline |
|--------|------------------|--------------|
| Entry point | Multiple scripts run manually (`main_preprocessing.R`, `main_qc.R`, `main_diff.R`, `gsea_*.R`) | Single command: `Rscript scripts/run_pipeline.R` |
| Configuration | Hard-coded `option` integers and `gene_type` strings in each script | All parameters in `config/config.yml` |
| Paths | Inconsistent (`./preprocessing/` vs `./01_preprocessing/`) | Consistent relative paths from `bulk_rna_pipeline/` |
| Logging | None | Timestamped logs + `sessionInfo.txt` |
| Outputs | Scattered across numbered folders | Unified under `output/` |

---

## 2. Inputs

| Aspect | Original | New pipeline |
|--------|----------|--------------|
| Starting data | STAR gene TSV files + separate metadata merge scripts | **Counts matrices** (genes × samples) + combined metadata CSV |
| Cohorts | Separate RDS/CSV files per cohort, merged in preprocessing | Three input modes: `counts_matrix`, `counts_dir`, or `counts_matrices` |
| Raw pipeline integration | Manual STAR → counts conversion | **`counts_dir`**: loads `*_{tool}_{exon\|genebody}.{fragment\|reads}.counts` from processed BulkRNASeq repo |
| Example inputs | `RADCO_genes_STAR.tsv`, `BUADRC_genes_STAR.tsv` | `output/data/counts_matrix_featureCounts_genebody.fragment.csv` or legacy `input/totalRNA_*.csv` |
| Count type | Not applicable | `counts_tool` + `counts_type` + `counts_unit` required for `counts_dir` (no defaults) |
| Gene scope | Protein-coding only (hard-coded in `gene_cleaning.R`) | **All transcripts by default**; optional `protein_coding_only: true` via GTF |
| Self-contained | Data spread across parent project folders | Bundled `input/` metadata; counts from data repo or pre-built matrix |
| Laptop / network drive | Not considered | **`counts_matrix`** recommended — avoids reading dozens of `.counts` files over network |

### Counts input modes (new)

| Mode | Config | Use case |
|------|--------|----------|
| Pre-built matrix | `counts_matrix: "output/data/counts_matrix_featureCounts_genebody.fragment.csv"` | Day-to-day runs; laptop over network mount |
| BulkRNASeq repo | `counts_dir` + `counts_tool` + `counts_type` + `counts_unit` | Build matrix from `*_{tool}_{type}.{unit}.counts` |
| Multi-cohort CSV | Named `counts_matrices` map | Legacy RADCO + BUADRC separate files |

---

## 3. Gene filtering (`filterByExpr`)

| Aspect | Original | New pipeline |
|--------|----------|--------------|
| Method | `edgeR::filterByExpr` | Same |
| Thresholds | min.count = 10, min.prop = 0.5 | Configurable (same defaults) |
| Grouping | **Global** — all samples treated as one group | **Per biological group** (default: `cohort`) — gene kept if it passes in ≥50% of samples in **at least one** cohort |
| Effect | Stricter; genes must be expressed across both cohorts | More permissive for cohort-specific genes (~24,809 vs ~23,033 genes retained on current data) |

---

## 4. Quality control

| QC step | Original | New pipeline |
|---------|----------|--------------|
| Library size / detected genes | Not systematically exported | Bar plots + `data/qc/sample_qc_metrics.csv` |
| Sample correlation | Not included | VST correlation heatmap |
| PCA | Per covariate coloring | Same, plus derived phenotype columns (`AD_comparison`, etc.) |
| Variance partition | Univariate R² per covariate on PCs (ComplexHeatmap) | Same approach |
| Covariate sample counts | Not included | Bar plots per covariate, **split by cohort** (dodged + faceted) |
| Batch correction | Not included | **Visualization only**: limma `removeBatchEffect` + ComBat PCA before/after (`figures/qc/batch_correction/`) |
| `preserve_covariates` | Not applicable | Biological terms retained during batch correction (e.g. `cohort`, `AD_comparison`) so QC plots remove batch without erasing real biology |
| Normalized exports | VST + CPM written to preprocessing output | VST used internally for QC; merged counts matrix written to `data/counts_matrix_<type>.csv` |

**Important:** Batch correction plots are for exploration only. DE still uses raw counts with batch/covariates in the DESeq2 design.

---

## 5. Differential expression comparisons

The original project ran **one comparison at a time** by editing `option` in `main_diff.R`:

| Original `option` | Comparison | New pipeline equivalent |
|-------------------|------------|-------------------------|
| 1 | BUADRC AD vs control (CDR-based) | `AD_vs_nonAD_BU_only` + `AD_vs_nonAD_cross_cohort` |
| 2 | RADCO Superager vs Average | Not configured (can be added to `comparisons` in config) |
| 3 | RADCO Resilient vs Resistant | `Resilient_vs_Resistant` |
| 4 | Resistant vs Resistant_BU | Not configured (can be added) |
| — | Not run | **`AD_vs_Resilient`** (new) |

### Configured comparisons (current defaults)

| Priority | Name | Contrast | Samples | Notes |
|----------|------|----------|---------|-------|
| 1 | `AD_vs_nonAD_BU_only` | AD vs non-AD (BU only) | 7 vs 7 | Primary; avoids cross-cohort batch confounding |
| 2 | `AD_vs_nonAD_cross_cohort` | AD (BU) vs non-AD (BU controls + all RADCO) | 7 vs 23 | Adjusts for `cohort` (batch dropped as collinear) |
| 3 | `Resilient_vs_Resistant` | RADCO endophenotype | 8 vs 8 | RADCO only |
| 4 | `AD_vs_Resilient` | AD (BU) vs Resilient | 7 vs 17 | **New**; see phenotype rules below |

### Phenotype derivation (new)

**AD vs non-AD (`AD_comparison`):**
- **AD:** BU with CDR ≥ 2, neuritic plaques ≥ 2, Braak ≥ 3 (same as original option 1)
- **non-AD:** BU with CDR = 0 **plus all RADCO samples**
- Intermediate BU samples excluded (NA)

**AD vs Resilient (`AD_vs_Resilient_group`) — new logic:**
- **AD:** Same BU AD criteria as above
- **Resilient (RADCO):** `RADCO_Endophenotype == "Resilient"`
- **Resilient (BU fallback):** If no BU Resilient endophenotype exists, assign BU non-AD samples with **CDR < 2**
- Tracked in `AD_vs_Resilient_BU_rule` column (`cdr_lt_2` or `endophenotype`)

### DESeq2 design differences

| Aspect | Original | New pipeline |
|--------|----------|--------------|
| Covariates | Manually set per `option` in script | Per-comparison list in config |
| Collinear covariates | Could cause rank-deficient design errors | **Auto-dropped** via QR rank test on design matrix; last config covariate removed first |
| Non-varying covariates | Not handled | Dropped silently if only one level in comparison subset |
| Model transparency | Not logged | `data/de/<comparison>/DE_<comparison>_model.txt` + `comparison_summary.csv` |
| `independentFiltering` | Always `FALSE` | Configurable (default `FALSE`) |
| Volcano plots | Single plot; manual file selection | **`volcano_plot.png`** (no labels) + **`volcano_plot_labeled.png`** (gene symbols via GTF / `org.Hs.eg.db`) + **`volcano_plot_top10.png`** (all genes plotted; top FDR-significant genes by \|log2FC\| labeled, \|FC\| ≥ 1.5) |
| MA plots | Not included | **`ma_plot.png`** + **`ma_plot_labeled.png`** + **`ma_plot_top10.png`** per comparison |
| Gene boxplots | Not included | VST boxplots for configured genes per comparison (`figures/de/<comparison>/gene_boxplots/`) |
| Gene symbol mapping | Ad hoc | Separate reports: `org.Hs.eg.db`, `biomaRt`, GTF under `data/gene_mapping/` |

### Example final designs (current data)

| Comparison | Design used | Covariates retained |
|------------|-------------|---------------------|
| AD_vs_nonAD_BU_only | `~ Sex + RIN + AD_comparison` | Sex, RIN |
| AD_vs_nonAD_cross_cohort | `~ cohort + AD_comparison` | cohort only |
| Resilient_vs_Resistant | `~ Batch + Sex + RADCO_Endophenotype` | Batch, Sex |
| AD_vs_Resilient | `~ cohort + AD_vs_Resilient_group` | cohort only |

---

## 6. Gene set enrichment (GSEA)

| Aspect | Original (`gsea_resil_vs_resitance.R`) | New pipeline |
|--------|----------------------------------------|--------------|
| When run | Manually, one comparison | Automatically after each successful DE |
| Gene sets | Local GMT: **C2 canonical pathways** (`c2.cp.v2024.1.Hs.entrez.gmt`) | **`msigdbr` package** (default: **Hallmark**, 50 sets) |
| Organism | Human (implicit in GMT) | Configurable `organism: "Homo sapiens"` |
| Collection choice | Fixed C2 CP | Configurable presets: `hallmark`, `c2_cp`, `c5_bp`, `all`, etc. |
| GMT fallback | Only option | Optional `source: gmt` with local file |
| Ranking | `log2FoldChange` ranked Entrez list | Same |
| ID mapping | `org.Hs.eg.db` Ensembl → Entrez | Same |
| Parameters | minSize=10, maxSize=500, padj<0.1 | Configurable in `geneset_enrichment` |
| Outputs | Single manual PNG | CSV results + bar/dot plots per comparison per collection |
| Multiple collections | No | Yes — list under `collections:` in config |

### Why Hallmark instead of C2?

- C2 canonical pathways (~2,800+ sets) produce many significant hits and redundant pathway names
- Hallmark (50 sets) gives clearer, publication-friendly biological themes
- `msigdbr` avoids managing GMT files while still allowing C2 or other collections via config

---

## 7. Outputs (new vs original)

| Output type | Original location | New pipeline location |
|-------------|-------------------|----------------------|
| Merged counts matrix | Not saved | `output/data/counts_matrix_<exon\|genebody>.csv` |
| Filtered counts | `01_preprocessing/output/data/` | `output/data/counts_filtered.csv` |
| DE results | `03_differential_expression/output/data/` | `output/data/de/<comparison>/DE_<comparison>.csv` |
| DE model info | Not saved | `output/data/de/<comparison>/DE_<comparison>_model.txt` |
| Comparison summary | Not saved | `output/data/comparison_summary.csv` |
| Derived metadata | Not saved | `output/data/sample_metadata_derived.csv` |
| Gene mapping reports | Not saved | `output/data/gene_mapping/` (per-method CSVs + summary) |
| Covariate counts | Not saved | `output/data/qc/covariate_counts/covariate_sample_counts_by_cohort.csv` |
| QC metrics | Not saved | `output/data/qc/` (sample metrics, PCA, covariate R²) |
| GSEA results | `04_geneset_enrichment/output/figures/` | `output/data/gsea/<collection>/` + `output/figures/gsea/` |
| GSEA summary | Not saved | `output/data/gsea_summary.csv` |
| QC figures | `02_quality_control/output/figures/` | `output/figures/qc/` |
| Volcano (no labels) | Single manual plot | `output/figures/de/<comparison>/volcano_plot.png` |
| Volcano (labeled) | Not included | `output/figures/de/<comparison>/volcano_plot_labeled.png` |
| Volcano (top genes) | Not included | `output/figures/de/<comparison>/volcano_plot_top10.png` |
| MA (labeled) | Not included | `output/figures/de/<comparison>/ma_plot_labeled.png` |
| MA (top genes) | Not included | `output/figures/de/<comparison>/ma_plot_top10.png` |
| Gene boxplots | Not included | `output/figures/de/<comparison>/gene_boxplots/` |
| Batch correction QC | Not included | `output/figures/qc/batch_correction/` |

---

## 8. What was intentionally kept the same

- **DESeq2** for differential expression with covariate-adjusted designs
- **edgeR `filterByExpr`** for low-expression filtering (thresholds unchanged)
- **VST** for PCA and QC visualizations
- **AD pathology definition** (CDR ≥ 2, neuritic plaques ≥ 2, Braak ≥ 3)
- **Resilient vs Resistant** as a RADCO-only contrast
- **`independentFiltering = FALSE`** as default
- **fgsea** ranking by `log2FoldChange` with Entrez gene IDs

---

## 9. Analyses in the original project not yet in default config

These can be added by editing `comparisons` in `config/config.yml`:

- RADCO Superager vs Average (`option == 2` in original `main_diff.R`)
- Resistant vs Resistant_BU cross-cohort (`option == 4`)
- miRNA analysis (separate count matrices and covariates in original project)
- Protein-coding-only restriction (set `filtering.protein_coding_only: true` + GTF path)

---

## 10. Gene symbol mapping and visualization (new)

| Feature | Description |
|---------|-------------|
| **Volcano labels** | Two PNGs per comparison; labeled version uses HGNC symbols (`add_gene_symbol_column` in `02_annotate_genes.R`) |
| **Gene boxplots** | VST expression by contrast group for genes listed in `visualization.gene_boxplots.genes` |
| **Mapping methods** | `org.Hs.eg.db`, `biomaRt` (Ensembl v114 by default), and GTF if configured |
| **Mapping reports** | Each method written separately to `data/gene_mapping/`; summary compares across methods |
| **Boxplot source** | `visualization.gene_boxplots.mapping.plot_source` selects which mapper drives plots |

---

## 11. Quick reference: run the new pipeline

```bash
cd bulk_rna_pipeline
Rscript scripts/run_pipeline.R
```

Key config files:
- `config/config.yml` — all analysis parameters
- `changes.md` — this document
- `README.md` — quick start and output overview
- `PIPELINE_SUMMARY.md` — original project review and pipeline architecture

### Recommended laptop config snippet

```yaml
input:
  counts_dir: null
  counts_matrix: "output/data/counts_matrix_featureCounts_genebody.fragment.csv"
  sample_metadata: "input/RADCOBUADRC_phenotype_processed.csv"
  sample_id_column: "subjid"
```

For `counts_dir` mode (build matrix from per-sample files):

```yaml
input:
  counts_dir: ".../processed/BulkRNASeq"
  counts_tool: featureCounts   # or htseq-count — required
  counts_type: genebody        # exon | genebody
  counts_unit: fragment        # fragment | reads — required
```
