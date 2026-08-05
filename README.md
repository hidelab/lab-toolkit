# lab-toolkit

Standalone analysis and visualization tools used in the lab. Each subdirectory is self-contained (its own config, inputs, and scripts) so tools can be run or shared independently.

## Tools

| Tool | Description |
|------|-------------|
| [`plot_phenotype_heatmap/`](plot_phenotype_heatmap/) | Draws multi-panel clinical / phenotype annotation heatmaps (samples as columns, traits as rows), with optional hatching for missing values. Includes public heart-disease and breast-cancer example configs. |
| [`bulk_rna_pipeline/`](bulk_rna_pipeline/) | Config-driven end-to-end bulk RNA-Seq analysis in R (counts → filtering → DESeq2 differential expression → volcano/MA plots → GSEA), with per-comparison contrasts and Ensembl/biomaRt gene annotation. |
| [`rdrive_scripts/`](rdrive_scripts/) | List and sync files on BIDMC Research Drive (SMB) without sudo or a network mount. Installable Python CLI (`rdrive list` / `rdrive sync`) with conda env and example backup configs. |

See each tool’s own `README.md` for setup, inputs, and usage.
