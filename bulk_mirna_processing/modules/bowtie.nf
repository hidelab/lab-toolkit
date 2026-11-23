process BOWTIE_GENOME {
  tag "${sample}"
  conda "${params.conda_env}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_bowtie}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)
  val bowtie_index_prefix

  output:
  tuple val(sample), path("${sample}.genome.bam"), path("${sample}.genome.bam.bai"), emit: bam
  path "${sample}.genome.bowtie.log", emit: log
  path "${sample}.genome.unaligned.fa", emit: unaligned, optional: true
  path "${sample}.genome.over_m.fa", emit: over_m, optional: true

  script:
  // Prefer conda bowtie on PATH (mirna_pipeline). Bundled Manatee bowtie often
  // hits Permission denied on shared/noexec filesystems.
  def bowtie = params.bowtie_bin ?: 'bowtie'
  def v = params.bowtie_mismatches ?: 1
  def m = params.bowtie_m ?: 50
  """
  set -euo pipefail

  # Bowtie1: decompress gzip for broad compatibility
  READS=${fastq}
  if [[ "${fastq}" == *.gz ]]; then
    pigz -dc ${fastq} > ${sample}.for_bowtie.fastq
    READS=${sample}.for_bowtie.fastq
  fi

  ${bowtie} \\
    -v ${v} \\
    --best --strata --all \\
    -m ${m} \\
    -p ${task.cpus} \\
    -S ${bowtie_index_prefix} \\
    \$READS \\
    ${sample}.genome.sam \\
    --max ${sample}.genome.over_m.fa \\
    --un ${sample}.genome.unaligned.fa \\
    2> ${sample}.genome.bowtie.log || {
      echo "BOWTIE_GENOME failed; log:" >&2
      cat ${sample}.genome.bowtie.log >&2
      exit 1
    }

  samtools view -bS ${sample}.genome.sam \\
  | samtools sort -@ ${task.cpus} -o ${sample}.genome.bam -
  samtools index ${sample}.genome.bam
  rm -f ${sample}.genome.sam ${sample}.for_bowtie.fastq
  """
}

process BOWTIE_TRANSCRIPTOME {
  tag "${sample}"
  conda "${params.conda_env}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_bowtie}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)
  path genome_fasta
  path gtf
  val transcriptome_index_opt   // may be empty string

  output:
  tuple val(sample), path("${sample}.transcriptome.bam"), path("${sample}.transcriptome.bam.bai"), emit: bam
  path "${sample}.transcriptome.bowtie.log", emit: log

  script:
  def bowtie = params.bowtie_bin ?: 'bowtie'
  def build  = params.bowtie_build_bin ?: 'bowtie-build'
  def v = params.bowtie_tx_mismatches ?: 1
  def tx_opt = transcriptome_index_opt?.toString()?.trim()
  """
  set -euo pipefail

  TX_PREFIX="${tx_opt}"
  if [ -z "\$TX_PREFIX" ] || [ ! -f "\${TX_PREFIX}.1.ebwt" ]; then
    echo "Building transcriptome Bowtie1 index from GTF..." >&2
    python3 ${projectDir}/bin/build_tx_fasta_from_gtf.py --gtf ${gtf} --genome ${genome_fasta} -o tx_seqs.fa
    ${build} --quiet tx_seqs.fa tx_index
    TX_PREFIX=tx_index
  fi

  READS=${fastq}
  if [[ "${fastq}" == *.gz ]]; then
    pigz -dc ${fastq} > ${sample}.for_bowtie.fastq
    READS=${sample}.for_bowtie.fastq
  fi

  ${bowtie} \\
    -v ${v} \\
    --best --strata --all \\
    -p ${task.cpus} \\
    -S "\$TX_PREFIX" \\
    \$READS \\
    ${sample}.transcriptome.sam \\
    2> ${sample}.transcriptome.bowtie.log || {
      echo "BOWTIE_TRANSCRIPTOME failed; log:" >&2
      cat ${sample}.transcriptome.bowtie.log >&2
      exit 1
    }

  samtools view -bS ${sample}.transcriptome.sam \\
  | samtools sort -@ ${task.cpus} -o ${sample}.transcriptome.bam -
  samtools index ${sample}.transcriptome.bam
  rm -f ${sample}.transcriptome.sam ${sample}.for_bowtie.fastq
  """
}
