process UMI_EXTRACT {
  tag "${sample}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_umi}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)

  output:
  tuple val(sample), path("${sample}_umi_extracted.fastq.gz"), emit: fastq
  path "${sample}_umi_extract.log",                            emit: log
  path "${sample}_umi_filtered_out.fastq.gz",                  emit: filtered, optional: true

  script:
  def pattern = params.umi_bc_pattern
  def method  = params.umi_extract_method ?: 'regex'
  def enc     = params.umi_quality_encoding ?: 'phred33'

  // Mask takes precedence over threshold when both are set
  def maskRaw = params.umi_quality_filter_mask
  def thrRaw  = params.umi_quality_filter_threshold
  def useMask = maskRaw != null && maskRaw.toString().trim() && maskRaw.toString().toLowerCase() != 'null'
  def useThr  = !useMask && thrRaw != null && thrRaw.toString().trim() && thrRaw.toString().toLowerCase() != 'null'

  def qualArgs = ''
  if (useMask) {
    qualArgs = "--quality-filter-mask=${maskRaw} --quality-encoding=${enc}"
  } else if (useThr) {
    qualArgs = "--quality-filter-threshold=${thrRaw} --quality-encoding=${enc}"
  }

  def saveFilt = params.umi_save_filtered_out == null ? true : params.umi_save_filtered_out.toString().toBoolean()
  def filtArgs = saveFilt ? "--filtered-out=${sample}_umi_filtered_out.fastq.gz" : ''

  """
  umi_tools extract \\
    --stdin=${fastq} \\
    --bc-pattern='${pattern}' \\
    --extract-method=${method} \\
    --stdout=${sample}_umi_extracted.fastq.gz \\
    --log=${sample}_umi_extract.log \\
    ${qualArgs} \\
    ${filtArgs}
  """
}
