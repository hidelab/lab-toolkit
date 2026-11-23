process GENERATE_QC_REPORT {
  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_qc}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  path matrix
  path reorder_stats, stageAs: 'stats/*'
  path umi_fastq, stageAs: 'fastq_in/*'

  output:
  path "qc_report.html",        emit: html
  path "positive_controls.tsv", emit: controls
  path "umi_logo.png",          emit: logo, optional: true

  script:
  def controls = (params.positive_controls instanceof List) \
      ? params.positive_controls.join(',') \
      : params.positive_controls
  """
  # Drop placeholders from skip_umi / empty branches
  find stats fastq_in -type f \\( -name '.placeholder*' -o -name 'NO_*' \\) -delete 2>/dev/null || true

  UMI_ARG=""
  FIRST_FQ=\$(ls fastq_in/* 2>/dev/null | head -1 || true)
  if [ -n "\$FIRST_FQ" ] && [ -s "\$FIRST_FQ" ]; then
    UMI_ARG="--umi-fastq \$FIRST_FQ"
  fi

  STATS_ARG=""
  if ls stats/*_reorder_stats.tsv >/dev/null 2>&1; then
    STATS_ARG="--reorder-stats-glob 'stats/*_reorder_stats.tsv'"
  fi

  python3 ${projectDir}/bin/generate_qc_report.py \\
    --matrix ${matrix} \\
    --outdir . \\
    \$STATS_ARG \\
    \$UMI_ARG \\
    --umi-length ${params.umi_length} \\
    --positive-controls '${controls}' \\
    --title 'miRNA QC Report'
  """
}
