process FASTQC {
  tag "${sample}"
  conda "${params.conda_env_qc}"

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
  tuple val(sample), path(fastq)
  val(stage)   // e.g. raw | post — used only for output naming clarity

  output:
  path "*.{html,zip}", emit: reports

  script:
  def staged = "${sample}_${stage}.fastq.gz"
  """
  # Stage-prefixed name for MultiQC (raw vs post). Skip ln when input is
  # already that name (e.g. cutadapt *_trimmed.fastq.gz + stage=trimmed),
  # otherwise ln -sf creates a broken self-referential symlink.
  if [ "${fastq}" = "${staged}" ]; then
    FQ=${fastq}
  else
    ln -sf ${fastq} ${staged}
    FQ=${staged}
  fi
  fastqc --threads ${task.cpus} \$FQ
  """
}
