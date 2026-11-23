process MANATEE_QUANT {
  tag "${sample}"
  conda "${params.conda_env}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_manatee}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)
  val bowtie_index_prefix
  path genome_fasta
  path gtf

  output:
  tuple val(sample), path("${sample}_manatee_out/**"), emit: results, optional: true
  path "${sample}_Manatee_counts.tsv",                 emit: counts, optional: true
  path "${sample}_Manatee_isomirs.tsv",                emit: isomirs, optional: true
  path "${sample}_Manatee_clusters.tsv",               emit: clusters, optional: true
  path "${sample}_manatee.log",                        emit: log

  script:
  def idx = bowtie_index_prefix
  """
  # Manatee refuses to run if -o already exists — do not mkdir first.
  # perl: shared FS may deny executing bin/manatee shebang directly.
  # Bundled bowtie may be non-executable (noexec); manatee falls back to PATH bowtie.
  rm -rf ${sample}_manatee_out

  perl ${projectDir}/bin/manatee \\
    -i ${fastq} \\
    -o ${sample}_manatee_out/ \\
    -index ${idx} \\
    -genome ${genome_fasta} \\
    -annotation ${gtf} \\
    -cores ${task.cpus} \\
    > ${sample}_manatee.log 2>&1

  # Promote canonical Manatee tables to sample-prefixed names for BUILD_MATRICES
  for kind in counts isomirs clusters; do
    CAND=\$(ls ${sample}_manatee_out/*_Manatee_\${kind}.tsv 2>/dev/null | head -1 || true)
    if [ -n "\$CAND" ]; then
      cp "\$CAND" ${sample}_Manatee_\${kind}.tsv
    fi
  done
  # Fallback: any counts-like table
  if [ ! -f ${sample}_Manatee_counts.tsv ]; then
    CAND=\$(ls ${sample}_manatee_out/*counts*.tsv 2>/dev/null | head -1 || true)
    if [ -n "\$CAND" ]; then
      cp "\$CAND" ${sample}_Manatee_counts.tsv
    fi
  fi
  """
}
