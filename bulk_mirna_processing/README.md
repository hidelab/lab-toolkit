# bulk_mirna_processing

Nextflow DSL2 miRNA-seq pipeline for **CentOS 7** (glibc 2.17) using **local conda
environments only** (no Docker / Singularity).

```text
MERGE → FastQC(raw)
      → [UMI: extract→reorder→umicollapse] | [skip_umi: cutadapt]
      → FastQC(post)
      → Bowtie genome BAM (± transcriptome BAM)
      → MANATEE (± miRDeep2) → matrices → miRNA QC + MultiQC
```

## Environments (verified)

| Env path | Used by |
|----------|---------|
| `/home/sumeet/miniconda3/envs/mirna_pipeline` | UMI/trim, Manatee, Bowtie+samtools, matrices, QC scripts |
| `/home/sumeet/miniconda3/envs/mirna_mirdeep2` | `quantifier.pl` |
| `/home/sumeet/miniconda3/envs/RNAseq_align_qc` | FastQC, MultiQC |

`conda.enabled = true` is set in `nextflow.config`. Override paths with
`--conda_env`, `--conda_env_mirdeep2`, `--conda_env_qc` if needed.

### Local binaries on `${projectDir}/bin` (auto on `$PATH`)

| Binary | Role |
|--------|------|
| `bin/manatee` → `Manatee/manatee` | Quantification (`-index`, `-genome`, `-annotation`, `-cores`) |
| `bin/umicollapse` | Java 11 Temurin wrapper (`$HOME/tools/java11/bin/java`) — **no conda** |
| `bin/Manatee/bowtie-1.0.1/bowtie` | Bowtie1 for BAM steps (Manatee-parity) |
| `bin/*.py` | reorder / matrices / QC / tx FASTA helper |

`bin/Manatee/` and `bin/UMICollapse/` are **gitignored** (nested clones + large indexes). Clone and wire them locally once:

```bash
cd bulk_mirna_processing/bin
git clone https://github.com/jehandzlik/Manatee.git
git clone https://github.com/Daniel-Liu-c0deb0t/UMICollapse.git
# build UMICollapse jar per its README; keep bin/manatee and bin/umicollapse wrappers
```

Keep Bowtie ncRNA indexes under `/data/resources` (or similar) and pass `--bowtie_index_prefix` / `--transcriptome_index` — do not commit `trans-index/`.

UMICollapse resources: `cpus = 4`, `memory = '28 GB'`.

## Inputs

**A. Samplesheet** (`--input`): `sample,fastq` — `;`/`|` multi-path or repeated sample rows.  
**B. Folder** (`--fastq_dir` + `--fastq_glob`): Illumina lane merge via `--merge_lanes` (default true).

## Quick start

```bash
cd bulk_mirna_processing

# UMI libraries
nextflow run main.nf \
  --fastq_dir /path/to/fastq \
  --outdir results \
  --bowtie_index_prefix /path/to/genome_ebwt_prefix \
  --genome_fasta /path/to/genome.fa \
  --gtf /path/to/ncRNA_human_v1.gtf

# No UMI
nextflow run main.nf \
  --fastq_dir /path/to/fastq \
  --skip_umi true \
  --bowtie_index_prefix /path/to/genome_ebwt_prefix \
  --genome_fasta /path/to/genome.fa \
  --gtf /path/to/annotation.gtf
```

### Bowtie BAM outputs (default on)

Manatee-matching **genome** flags:

`-v 1 --best --strata --all -m 50 -p N -S` → sorted/indexed `${sample}.genome.bam`

Optional **transcriptome** BAM (`--run_transcriptome_align true`, default): builds a
GTF-derived Bowtie1 index (or uses `--transcriptome_index`) and aligns with
`-v 1 --best --strata --all -p N -S`.

Disable with `--save_bowtie_bams false`.

### Manatee CLI (as wired)

```bash
manatee -i <fastq> -o <outdir>/ \
  -index <bowtie_index_prefix> \
  -genome <genome.fa> \
  -annotation <gtf> \
  -cores <n>
```

Published tables: `${sample}_Manatee_counts.tsv`, `_isomirs.tsv`, `_clusters.tsv`.

## Modes

| Flag | Behavior |
|------|----------|
| `--skip_umi false` (default) | umi_tools → reorder → `umicollapse` |
| `--skip_umi true` | cutadapt (`--trim_adapter`, default `AACTGTAGGCACCATCAAT`) |
| `--quantifier manatee\|mirdeep2\|both` | Quantification route(s) |

## Outputs

| Dir | Contents |
|-----|----------|
| `MERGED/` | Lane-concatenated FASTQs |
| `FASTQC/` | Raw + post FastQC |
| `UMI/` / `COLLAPSED/` | UMI mode |
| `TRIM/` | cutadapt (`skip_umi`) |
| `BOWTIE/` | `*.genome.bam` (+ `.bai`), optional `*.transcriptome.bam` |
| `MANATEE/` / `MIRDEEP2/` | Quantification |
| `MATRIX/` | Mature / spike-in count matrices |
| `QC/` | `qc_report.html`, `umi_logo.png` (matplotlib) |
| `MULTIQC/` | MultiQC report |

## Key parameters

| Param | Default | Notes |
|-------|---------|-------|
| `bowtie_index_prefix` | — | Bowtie1 ebwt basename path |
| `genome_fasta` | — | Required by Manatee + tx BAM build |
| `gtf` | — | Manatee `-annotation` (aliases: `manatee_gtf`, presets) |
| `save_bowtie_bams` | `true` | Genome (± transcriptome) BAM |
| `run_transcriptome_align` | `true` | Requires GTF (+ genome) |
| `transcriptome_index` | — | Optional prebuilt tx ebwt prefix |
| `conda_env` / `_mirdeep2` / `_qc` | absolute paths above | |

See `nextflow.config` for the full list.

## Notes

- No containers: Singularity/Docker are disabled in config.
- UMI QC logo uses **matplotlib.pyplot** (not logomaker).
- MANATEE still runs its own internal Bowtie; published BAMs are a parallel,
  Manatee-parameter-matched alignment for downstream use (IGV, etc.).
