process UMI_COLLAPSE {
  tag "${sample}"
  // Host Java 11 via bin/umicollapse — no conda
  conda null

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_collapsed}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)

  output:
  tuple val(sample), path("${sample}.collapsed.fastq.gz"), emit: fastq
  path "${sample}_umicollapse.log",                        emit: log

  script:
  """
  # bash: shared FS may deny executing bin/umicollapse directly (noexec / +x)
  bash ${projectDir}/bin/umicollapse fastq \\
    -i ${fastq} \\
    -o ${sample}.collapsed.fastq.gz \\
    -u ${params.umicollapse_u} \\
    -k ${params.umicollapse_k} \\
    --algo ${params.umicollapse_algo} \\
    -p ${params.umicollapse_p} \\
    > ${sample}_umicollapse.log 2>&1
  """
}
