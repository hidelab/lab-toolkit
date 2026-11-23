process HTSEQ_COUNT {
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
  path "${prefix}.counts", emit: counts

  script:
  def stranded = params.htseq_strandedness
  def mode     = params.htseq_mode
  def idattr   = params.htseq_idattr
  def feature  = params.htseq_featuretype
  def order    = params.htseq_order
  def featKey  = feature.toString().toLowerCase()
  def label    = (featKey in ['gene', 'genebody', 'gene_body']) ? 'genebody' : feature.toString()
  def stem     = meta.bam_stem ?: bam.baseName
  prefix       = "${stem}_htseq-count_${label}"
  """
  htseq-count \\
    -f bam \\
    -r ${order} \\
    -s ${stranded} \\
    -t ${feature} \\
    -i ${idattr} \\
    -m ${mode} \\
    ${bam} \\
    ${gtf} \\
    > ${prefix}.counts
  """
}
