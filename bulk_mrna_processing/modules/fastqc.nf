process FASTQC {
  tag "${meta.id}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_fastqc}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(meta), path(reads)

  output:
  path "*.{html,zip}", emit: reports

  script:
  def input_files = reads instanceof List ? reads.join(' ') : reads
  """
  fastqc --threads ${task.cpus} ${input_files}
  """
}
