process CUTADAPT {
  tag "${sample}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_trim}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)

  output:
  tuple val(sample), path("${sample}_trimmed.fastq.gz"), emit: fastq
  path "${sample}_cutadapt.json",                        emit: json
  path "${sample}_cutadapt.log",                         emit: log

  script:
  def adapter = params.trim_adapter ?: 'AACTGTAGGCACCATCAAT'
  def minlen  = params.trim_min_length ?: 15
  def extra   = params.cutadapt_args ?: ''
  """
  cutadapt \\
    -a ${adapter} \\
    -m ${minlen} \\
    -j ${task.cpus} \\
    --json=${sample}_cutadapt.json \\
    ${extra} \\
    -o ${sample}_trimmed.fastq.gz \\
    ${fastq} \\
    > ${sample}_cutadapt.log 2>&1
  """
}
