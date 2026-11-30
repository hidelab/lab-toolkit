# lab-toolkit

Standalone analysis and visualization tools used in the lab. Each subdirectory is self-contained (its own config, inputs, and scripts) so tools can be run or shared independently.

## Tools

| Tool | Description |
|------|-------------|
| [`external_datasets/`](external_datasets/) | External vault sidecars + snRNA/multiome → `.h5ad` pipelines (formerly `sc_to_h5ad/`). Intake backfill in `intake/`; convert runners in `pipelines/`; core tools in `lib/`. |
| [`plot_phenotype_heatmap/`](plot_phenotype_heatmap/) | Draws multi-panel clinical / phenotype annotation heatmaps (samples as columns, traits as rows), with optional hatching for missing values. Includes public heart-disease and breast-cancer example configs. |
| [`bulk_mrna_processing/`](bulk_mrna_processing/) | Nextflow DSL2 processing pipeline: FastQC → STAR → featureCounts and/or HTSeq → MultiQC (FASTQ or existing BAM). Produces per-sample counts for downstream analysis. |
| [`bulk_mirna_processing/`](bulk_mirna_processing/) | Nextflow DSL2 miRNA-seq pipeline: umi_tools extract → reorder/control filter → UMICollapse → MANATEE (+ optional miRDeep2) → count matrices → QC report. |
| [`bulk_rna_pipeline/`](bulk_rna_pipeline/) | Config-driven end-to-end bulk RNA-Seq analysis in R (counts → filtering → DESeq2 differential expression → volcano/MA plots → GSEA), with per-comparison contrasts and Ensembl/biomaRt gene annotation. |
| [`rdrive_scripts/`](rdrive_scripts/) | List and sync files on BIDMC Research Drive (SMB) without sudo or a network mount. Installable Python CLI (`rdrive list` / `rdrive sync`) with conda env and example backup configs. |

See each tool’s own `README.md` for setup, inputs, and usage.
