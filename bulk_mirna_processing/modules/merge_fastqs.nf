process MERGE_FASTQS {
  tag "${sample}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name}"
                 : "${params.outdir}"
               "${root}/${params.outdir_merged}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' },
             enabled: { params.publish_merged == null ? true : params.publish_merged.toString().toBoolean() }

  input:
  tuple val(sample), path(reads)

  output:
  tuple val(sample), path("${sample}.fastq.gz"), emit: fastq

  script:
  // Gzip members concatenate safely; single-file input is a trivial cat/copy.
  """
  cat ${reads} > ${sample}.fastq.gz
  """
}
