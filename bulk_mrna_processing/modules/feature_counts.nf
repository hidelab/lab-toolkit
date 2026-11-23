process FEATURE_COUNTS {
  tag "${meta.id}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_count}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(meta), path(bam)
  path gtf

  output:
  path "${prefix}.counts",         emit: counts
  path "${prefix}.counts.summary", emit: summary

  script:
  def strand  = params.featurecounts_strand
  def feature = params.featurecounts_feature
  def attr    = params.featurecounts_attr
  def featKey = feature.toString().toLowerCase()
  def label   = (featKey in ['gene', 'genebody', 'gene_body']) ? 'genebody' : feature.toString()
  def stem    = meta.bam_stem ?: bam.baseName
  prefix      = "${stem}_featureCounts_${label}"
  """
  featureCounts \\
    -T ${task.cpus} \\
    -p \\
    --countReadPairs \\
    -B \\
    -s ${strand} \\
    -t ${feature} \\
    -g ${attr} \\
    -a ${gtf} \\
    -o ${prefix}.counts \\
    ${bam}
  """
}
