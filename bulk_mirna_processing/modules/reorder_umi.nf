process REORDER_UMI {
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
  tuple val(sample), path("${sample}_reordered.fastq.gz"), emit: fastq
  path "${sample}_reorder_stats.tsv",                      emit: stats

  script:
  """
  # Invoke via python3 (avoids shebang/+x/noexec issues on shared FS)
  python3 ${projectDir}/bin/reorder_umi_to_sequence.py \\
    -i ${fastq} \\
    -o ${sample}_reordered.fastq.gz \\
    --umi-length ${params.umi_length} \\
    --umi-qual '${params.umi_dummy_qual}' \\
    --control-seq '${params.control_seq}' \\
    --control-max-mismatch ${params.control_max_mismatch} \\
    --stats ${sample}_reorder_stats.tsv
  """
}
