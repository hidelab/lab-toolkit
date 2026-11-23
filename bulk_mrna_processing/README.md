# bulk_mrna_processing

Custom Nextflow DSL2 pipeline for bulk mRNA-seq **processing**: FastQC → STAR →
gene counting (featureCounts and/or HTSeq) → MultiQC.

This tool produces **per-sample** alignments and count files. Combining counts into
a genes × samples matrix and running DE is handled by
[`../bulk_rna_pipeline/`](../bulk_rna_pipeline/).

## Workflow

```text
samplesheet.csv  OR  --bam_dir + --bam_glob
    │
    ├─ FASTQ samples ──► FastQC ──► STAR ──┐
    │                                       ├─► featureCounts and/or HTSeq ──► COUNT/
    └─ BAM samples / BAM glob ──────────────┘
                │
                └─► MultiQC (FastQC / STAR / featureCounts summaries)
```

Trimming is **not** included. Provide already-trimmed FASTQs if needed.

## Requirements

Activate an environment that provides these on `PATH` (example lab env:
`RNAseq_align_qc`):

| Tool | Role |
|------|------|
| Nextflow (+ Java) | Runner |
| FastQC | Read QC |
| STAR | Alignment |
| samtools | Name-sort BAMs for HTSeq |
| featureCounts (Subread) | Quantification |
| htseq-count | Optional quantification |
| MultiQC | Aggregate QC |

Also need a pre-built STAR genome index and a GTF (e.g. Ensembl GRCh38.114).

## Layout

```text
bulk_mrna_processing/
├── README.md
├── main.nf
├── nextflow.config
├── conf/resources.config
├── modules/
│   ├── fastqc.nf
│   ├── star_align.nf
│   ├── samtools_sort_name.nf
│   ├── feature_counts.nf
│   ├── htseq_count.nf
│   └── multiqc.nf
└── assets/
    ├── samplesheet.example.csv
    └── samplesheet.bam.example.csv
```

## Inputs (choose one)

### A. Samplesheet (`--input`)

CSV columns: `sample,fastq_1,fastq_2,bam`

| Mode | Columns | Steps |
|------|---------|--------|
| Align from FASTQ | `fastq_1` + `fastq_2`; leave `bam` empty | FastQC → STAR → counts → MultiQC |
| Reuse BAM | set `bam`; FASTQs optional/empty | counts → MultiQC |

Mixed sheets are allowed. `--genome_dir` is required only if any sample needs STAR.

Examples: [`assets/samplesheet.example.csv`](assets/samplesheet.example.csv),
[`assets/samplesheet.bam.example.csv`](assets/samplesheet.bam.example.csv).

### B. BAM directory + glob (`--bam_dir` / `--bam_glob`)

Select many BAMs without listing them in a CSV:

```bash
--bam_dir /path/to/BAM \
--bam_glob '*_Aligned.out.bam'
```

- Default glob: `*_Aligned.out.bam`
- Sample ID / count stem = BAM basename with `.bam` removed  
  (`LIB..._Aligned.out.bam` → `LIB..._Aligned.out`)
- Skips FastQC and STAR
- **Do not** combine with `--input`

`--gtf` is always required for either input mode.

## Outputs

`--outdir` is the **parent** of the lab processed tree (folders like `BAM`,
`COUNT`, `FASTQC`, `MULTIQC`). Defaults if unset: `results/`.

| Subdir param | Default | Contents |
|--------------|---------|----------|
| `outdir_fastqc` | `FASTQC` | FastQC HTML/zip (FASTQ mode) |
| `outdir_bam` | `BAM` | Newly aligned STAR BAMs (+ STAR logs) |
| `outdir_count` | `COUNT` | Per-sample counts (naming below) |
| `outdir_multiqc` | `MULTIQC` | Timestamped MultiQC report (`multiqc_report_<stamp>.html`) |

Sibling folders such as `FASTQSCREEN`, `QUALIMAP`, `SORTMERNA` are not written.

### Count file naming

Names are built from the **BAM basename** (without `.bam`), the tool, and the
feature type (`-t` / `featurecounts_feature` / `htseq_featuretype`):

| Tool | Feature (`-t`) | Example output |
|------|----------------|----------------|
| featureCounts | `exon` | `LIB..._Aligned.out_featureCounts_exon.counts` |
| featureCounts | `gene` | `LIB..._Aligned.out_featureCounts_genebody.counts` |
| HTSeq | `exon` | `LIB..._Aligned.out_htseq-count_exon.counts` |
| HTSeq | `gene` | `LIB..._Aligned.out_htseq-count_genebody.counts` |

`gene` / `genebody` both map to the `genebody` label in the filename. featureCounts
also writes a matching `.counts.summary` sidecar.

### Publish modes (`--publish_mode`)

| Mode | Behavior |
|------|----------|
| `overwrite` (default) | Write into top-level `BAM`/`COUNT`/`FASTQC`/`MULTIQC`; replace same basenames |
| `fail` | Same folders; error if a target file already exists |
| `run_subdir` | Write under `outdir/pipeline_runs/<publish_run_name>/{BAM,COUNT,FASTQC,MULTIQC}` |

`--publish_run_name` defaults to a timestamp when using `run_subdir`.

Nextflow work directories stay under `work/` (or `-w`), not inside `--outdir`.

## Quantification

`--quantifier`:

| Value | Tools |
|-------|--------|
| `featurecounts` (default) | featureCounts only |
| `htseq` | HTSeq-count only (BAMs name-sorted with samtools first) |
| `both` | Both tools |

**featureCounts** (paired-end fragments): `-p --countReadPairs -B -s 2 -t exon -g gene_id`

**HTSeq**: `-f bam -r name -s reverse -t exon -i gene_id -m union`

Strand / feature params are configurable in `nextflow.config`
(`featurecounts_feature`, `htseq_featuretype`, etc.).

## Example runs

Align from FASTQ:

```bash
cd bulk_mrna_processing
conda activate RNAseq_align_qc   # or your equivalent

nextflow run main.nf -profile standard \
  --input assets/samplesheet.example.csv \
  --genome_dir /path/to/STAR_index \
  --gtf /path/to/Homo_sapiens.GRCh38.114.chr.gtf \
  --outdir /path/to/processed/BulkRNASeq \
  --star_bin STAR
```

Reuse existing BAMs via directory glob:

```bash
nextflow run main.nf -profile standard \
  --bam_dir /path/to/processed/BulkRNASeq/BAM \
  --bam_glob '*_Aligned.out.bam' \
  --gtf /path/to/Homo_sapiens.GRCh38.114.chr.gtf \
  --quantifier featurecounts \
  --outdir /path/to/processed/BulkRNASeq
```

Samplesheet BAM list; both counters; write under `pipeline_runs/`:

```bash
nextflow run main.nf -profile standard \
  --input assets/samplesheet.bam.example.csv \
  --gtf /path/to/Homo_sapiens.GRCh38.114.chr.gtf \
  --quantifier both \
  --publish_mode run_subdir \
  --publish_run_name my_recount \
  --outdir /path/to/processed/BulkRNASeq
```

## Hand-off to bulk_rna_pipeline

Point that pipeline’s `input.counts_dir` at the `COUNT/` directory from this run
(or a `pipeline_runs/<name>/COUNT` folder). Matrix merge and DE stay there.

The R `counts_dir` loader currently globs `*_exon.counts` / `*_genebody.counts`.
These outputs end with `_featureCounts_exon.counts` / `_htseq-count_exon.counts`
(and `..._genebody.counts`), which still match a `*_exon.counts` /
`*_genebody.counts` suffix pattern. Confirm sample-ID parsing in the R loader if
you rely on filename stems.

## Key parameters

| Param | Default | Meaning |
|-------|---------|---------|
| `input` | — | Samplesheet path (mutually exclusive with `bam_dir`) |
| `bam_dir` | — | Directory of existing BAMs |
| `bam_glob` | `*_Aligned.out.bam` | Glob under `bam_dir` |
| `outdir` | `results` | Parent output directory |
| `genome_dir` | — | STAR index (align mode) |
| `gtf` | — | Gene annotation |
| `star_bin` | `STAR` | STAR executable (`STAR-avx2` if needed) |
| `quantifier` | `featurecounts` | `featurecounts` \| `htseq` \| `both` |
| `publish_mode` | `overwrite` | `overwrite` \| `fail` \| `run_subdir` |
| `featurecounts_feature` | `exon` | featureCounts `-t` (`gene` → `genebody` in filename) |
| `featurecounts_strand` | `2` | featureCounts `-s` |
| `htseq_featuretype` | `exon` | HTSeq `-t` |
| `htseq_strandedness` | `reverse` | HTSeq `-s` |
