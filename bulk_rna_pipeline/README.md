# Bulk RNA-Seq Pipeline

Config-driven end-to-end bulk RNA-Seq analysis in R, starting from gene expression counts and sample metadata.

## Quick start

The pipeline runs a **preflight check** at startup (packages + input paths / `counts_dir` settings) and stops with a clear error if anything required is missing.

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

### Preset analysis configs (`config/config-*.yml`)

Besides the editable default `config/config.yml`, the repo includes **24 preset YAMLs** that
sweep count provenance × DESeq2 fit mode × independent filtering. Naming:

```text
config-<type>-<unit>-<tool>-<fit>-<IF>.yml
```

| Token | Values | Maps to |
|-------|--------|---------|
| `<type>` | `exon`, `totalbody` | `input.counts_type`: `exon` or `genebody` (`totalbody` in the filename is the gene-body / total-RNA feature set) |
| `<unit>` | `fragments`, `reads` | `input.counts_unit`: `fragment` or `reads` |
| `<tool>` | `featureCounts`, `htseq` | `input.counts_tool`: `featureCounts` or `htseq-count` |
| `<fit>` | `fitall`, `fitwithincomparison` | `differential_expression.drop_na_groups`: `false` (keep non-contrast samples in the fit as `other`) vs `true` (drop them before DE) |
| `<IF>` | `DESeqIF`, `NoDESeqIF` | `differential_expression.independent_filtering`: `true` vs `false` |

Each preset sets `project.output_dir` to a matching folder under `output/` so runs do not overwrite each other.

**Coverage (24 files):** exon×fragments for both tools; exon×reads and totalbody×reads for **featureCounts only**; totalbody×fragments for both tools — each with the 2×2 fit × IF grid. There are no `htseq`+`reads` presets.

Example:

```bash
Rscript scripts/run_pipeline.R \
  --config config/config-exon-fragments-featureCounts-fitall-DESeqIF.yml
```

List them with: `ls config/config-*.yml`.

### Running on a laptop (network drive)

If the pipeline lives on a mounted network path (e.g. `/Users/Shared/Remote/data/work/HideLab/...`), prefer a **pre-built counts matrix** rather than loading dozens of per-sample `.counts` files:

```yaml
input:
  counts_dir: null
  counts_matrix: "output/data/counts_matrix_featureCounts_genebody.fragment.csv"
```

Building the matrix from raw counts once (~4–5 min over the network) and reusing the CSV makes day-to-day runs much faster.

---

## Reproducing alignment and quantification (STAR + featureCounts)

This section documents how raw paired-end FASTQ files were aligned and quantified to produce the per-sample gene count matrices consumed by this analysis pipeline (`input.counts_dir` / Option B below).

### Prerequisites / tool dependencies

| Tool | Version / notes | Role |
|------|-----------------|------|
| **STAR** | v2.x with AVX2 (`STAR-avx2`) | Splice-aware alignment to GRCh38 |
| **Subread / featureCounts** | Subread package | Gene-level quantification from BAM |
| **Reference genome** | Ensembl **GRCh38 release 114** | STAR index + GTF annotation |
| **zlib / zcat** | System `zcat` | Stream gzip-compressed FASTQs into STAR |

**Reference paths used in this project:**

| Resource | Name |
|----------|------|
| Ref genome  | `Homo_sapiens.GRCh38.dna.primary_assembly.fa` |
| Gene annotation (GTF) | `Homo_sapiens.GRCh38.114.chr.gtf` |

Also ensure trimmed paired-end FASTQs are available (R1/R2) before alignment.

### 1. STAR alignment

Align trimmed paired-end reads to the Ensembl GRCh38.114 primary STAR index. Example for one sample:

```bash
${STAR} \
  --runThreadN 18 \
  --genomeDir "${GENOME_DIR}" \
  --readFilesIn \
    "${SAMPLE_ID}_R1.fastq.gz" \
    "${SAMPLE_ID}_R2.fastq.gz" \
  --outFileNamePrefix "${BAM_DIR}/${SAMPLE_ID}_" \
  --limitBAMsortRAM 10000000000 \
  --outSJfilterDistToOtherSJmin 10 10 5 10 \
  --winAnchorMultimapNmax 100 \
  --outFilterMultimapNmax 20 \
  --alignSJoverhangMin 8 \
  --alignSJDBoverhangMin 1 \
  --outFilterMismatchNmax 999 \
  --outFilterMismatchNoverReadLmax 0.1 \
  --alignIntronMin 20 \
  --alignIntronMax 1000000 \
  --alignMatesGapMax 1000000 \
  --outSAMtype BAM Unsorted \
  --outSJfilterCountUniqueMin 10 3 3 3 \
  --readFilesCommand zcat
```

**Key STAR flags:**

| Flag | Meaning |
|------|---------|
| `--runThreadN 18` | Parallel threads for alignment |
| `--genomeDir` | Pre-built GRCh38.114 STAR index |
| `--readFilesIn` | Paired R1 and R2 FASTQs |
| `--outSAMtype BAM Unsorted` | Write an unsorted BAM (sufficient for featureCounts) |
| `--readFilesCommand zcat` | Decompress `.fastq.gz` on the fly |
| `--outFilterMismatchNoverReadLmax 0.1` | Allow up to 10% mismatches relative to read length |
| `--alignIntronMax` / `--alignMatesGapMax` | Large intron/mate-gap limits appropriate for mammalian RNA-seq |

Output BAM: `${BAM_DIR}/${SAMPLE_ID}_Aligned.out.bam`.

### 2. featureCounts quantification

Quantify gene-level counts from the STAR BAM against the Ensembl 114 GTF:

```bash
featureCounts \
  -T 4 \
  -p \
  -B \
  -s 2 \
  -t exon \
  -g gene_id \
  -a "${GTF}" \
  -o "${COUNT_DIR}/${SAMPLE_ID}_Aligned.out_exon.counts" \
  "${BAM_DIR}/${SAMPLE_ID}_Aligned.out.bam"
```

**Key featureCounts flags (library design):**

| Flag | Meaning |
|------|---------|
| `-p` | **Paired-end mode** — count fragments (read pairs), not individual reads |
| `-B` | **Both ends mapped** — require both mates of a pair to be mapped for a fragment to be counted |
| `-s 2` | **Reverse strandedness** — Illumina stranded protocol where read 1 maps to the opposite strand of the RNA (typical for TruSeq stranded libraries) |
| `-t exon` | Use `exon` features from the GTF as the counting unit |
| `-g gene_id` | Aggregate exons to Ensembl `gene_id` |
| `-T 4` | Number of threads |

Use the same GTF (Ensembl GRCh38.114) for quantification and for optional protein-coding / `gene_type` annotation in this R pipeline (`filtering.gtf_file`).

After the counts are generated, run the R analysis pipeline from `bulk_rna_pipeline/` (`Rscript scripts/run_pipeline.R`).

All count files are expected to be in the same directory.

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
| **B — Per-sample files** | `counts_dir` | Recursively loads `*_{tool}_{exon\|genebody}.{fragment\|reads}.counts` |
| **C — Multi-cohort CSVs** | `counts_matrices` | Named list of cohort CSV paths, column-bound on shared gene IDs |

**Option B details** (`01_load_data.R`):

- Set `counts_dir` to the BulkRNASeq processed folder (e.g. `.../data_repo/processed/BulkRNASeq`)
- Required (no defaults): `counts_tool` (`featureCounts` \| `htseq-count`), `counts_type` (`exon` \| `genebody`; alias `totalbody`), `counts_unit` (`fragment` \| `reads`)
- Expected filename suffix: `_{tool}_{type}.{unit}.counts` (e.g. `_featureCounts_genebody.fragment.counts`)
- Sample IDs are parsed from filenames (`BVAX131`, `RAD1014`, `A2004.28`, etc.)
- Writes `output/data/counts_matrix_{tool}_{type}.{unit}.csv` at run time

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
    de/selected_genes/
      selected_genes_log2fc_heatmap.png # cross-comparison log2FC + padj labels
    gsea/<comparison>/<collection>/
  data/gene_summary/
    selected_genes_de_long.csv
    selected_genes_de_wide.csv
  logs/
    config_used.yml                     # exact config YAML copied at run start
    config_resolved.yml                 # same settings with paths resolved
    sessionInfo.txt
    pipeline_YYYYMMDD_HHMMSS.log
```

See `changes.md` for a detailed comparison with the original colleague analysis.

---

## Key config flags

### Differential expression

- `differential_expression.drop_na_groups` — `false` = **fitall** (non-contrast samples stay in the DESeq2 fit as `other_group_label`); `true` = **fitwithincomparison** (only numerator/denominator samples are fit)
- `differential_expression.independent_filtering` — DESeq2 independent filtering (`DESeqIF` / `NoDESeqIF` in preset filenames)
- `differential_expression.fdr_cutoff` — padj threshold used in summaries and default plot highlighting

### Filtering & QC

- `filtering.protein_coding_only` — set `true` to restrict to protein-coding genes (requires `filtering.gtf_file`)
- `filtering.per_group` / `filtering.group_variable` — `filterByExpr` keeps genes expressed in ≥`min_prop` of samples in **at least one** group (default: `cohort`)
- `quality_control.batch_correction.preserve_covariates` — biological variables to **retain** while removing batch effects in QC plots only (`cohort`, `AD_comparison`, etc.)

### Visualization

- `visualization.volcano.fdr_cutoff` — FDR threshold for volcano plot coloring and labels
- `visualization.volcano.top_genes` — top-gene labeling for volcano and MA plots: `enabled`, `n` (default 10), `fold_change_cutoff` (default 1.5); labels up to `n` genes with largest |log2FC| among genes already significant in the labeled plot (same padj threshold) that also pass the fold-change cutoff
- `visualization.gene_boxplots` — list of genes (symbols or Ensembl IDs) for per-comparison VST boxplots
- `visualization.gene_boxplots.mapping` — symbol ↔ Ensembl via `org.Hs.eg.db` and/or `biomaRt`; DE CSVs get separate `gene_symbol_org.Hs.eg.db` and `gene_symbol_biomaRt` columns (`unmapped_label`, default `not_mapped`); reports under `data/gene_mapping/`
- `visualization.selected_genes_summary` — after all comparisons, write long/wide DE tables and a log2FC heatmap for `gene_boxplots.genes` (`*`/`**`/`***` when padj &lt; 0.05/0.01/0.001; otherwise print padj)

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
