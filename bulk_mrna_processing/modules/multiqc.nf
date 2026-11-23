process MULTIQC {
  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_multiqc}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  path('*')

  output:
  path "multiqc_report_*.html", emit: report
  path "multiqc_report_*_data", emit: data, optional: true

  script:
  def title = params.multiqc_title ?: 'bulk_mrna_processing'
  def stamp = params.publish_run_name ?: new java.text.SimpleDateFormat('yyyyMMdd_HHmmss').format(new Date())
  def report_stem = "multiqc_report_${stamp}"
  """
  multiqc . --force --title "${title}"
  # Normalize MultiQC outputs to a timestamped basename.
  if [ -f multiqc_report.html ]; then
    mv multiqc_report.html ${report_stem}.html
  elif ls -1 *_multiqc_report.html >/dev/null 2>&1; then
    mv "\$(ls -1 *_multiqc_report.html | head -n 1)" ${report_stem}.html
  fi
  if [ -d multiqc_data ]; then
    mv multiqc_data ${report_stem}_data
  elif ls -1d *_multiqc_report_data >/dev/null 2>&1; then
    mv "\$(ls -1d *_multiqc_report_data | head -n 1)" ${report_stem}_data
  fi
  """
}
