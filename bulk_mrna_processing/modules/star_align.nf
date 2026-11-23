process STAR_ALIGN {
  tag "${meta.id}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_bam}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' },
             pattern: '*Aligned.out.bam'

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_bam}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' },
             pattern: '*Log.*'

  input:
  tuple val(meta), path(reads)
  path genome_dir

  output:
  tuple val(meta), path("*Aligned.out.bam"), emit: bam
  path "*Log.final.out",                     emit: log_final
  path "*Log.out",                           emit: log_out, optional: true
  path "*SJ.out.tab",                        emit: junctions, optional: true

  script:
  def prefix = "${meta.id}_"
  def r1 = reads[0]
  def r2 = reads[1]
  def star = params.star_bin ?: 'STAR'
  """
  ${star} \\
    --runThreadN ${task.cpus} \\
    --genomeDir ${genome_dir} \\
    --readFilesIn ${r1} ${r2} \\
    --outFileNamePrefix ${prefix} \\
    --limitBAMsortRAM 10000000000 \\
    --outSJfilterDistToOtherSJmin 10 10 5 10 \\
    --winAnchorMultimapNmax 100 \\
    --outFilterMultimapNmax 20 \\
    --alignSJoverhangMin 8 \\
    --alignSJDBoverhangMin 1 \\
    --outFilterMismatchNmax 999 \\
    --outFilterMismatchNoverReadLmax 0.1 \\
    --alignIntronMin 20 \\
    --alignIntronMax 1000000 \\
    --alignMatesGapMax 1000000 \\
    --outSAMtype BAM Unsorted \\
    --outSJfilterCountUniqueMin 10 3 3 3 \\
    --readFilesCommand zcat
  """
}
