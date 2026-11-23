process BUILD_MATRICES {
  // Publish under COUNT|MATRIX/<timestamp>/ so re-runs do not clobber prior matrices.
  // Work-dir basenames stay unversioned for GENERATE_QC_REPORT.
  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               def stamp = (params.matrix_timestamp ?: params.publish_run_name ?: 'run').toString()
               "${root}/${params.outdir_matrix}/${stamp}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  path manatee_counts,  stageAs: 'manatee_in/*'
  path manatee_isomirs, stageAs: 'isomir_in/*'
  path mirdeep2_counts, stageAs: 'mirdeep2_in/*'
  path gtf
  // Staged so edits to build_matrices.py invalidate -resume cache
  path matrix_script

  output:
  path "manatee_mature_counts.tsv",           emit: manatee_mature,         optional: true
  path "manatee_unique_mature_counts.tsv",    emit: manatee_unique_mature,  optional: true
  path "manatee_hairpin_counts.tsv",          emit: manatee_hairpin,        optional: true
  path "manatee_spike_in_counts.tsv",         emit: manatee_spike,          optional: true
  path "manatee_other_counts.tsv",            emit: manatee_other,          optional: true
  path "manatee_isomir_counts.tsv",             emit: manatee_isomir,            optional: true
  path "manatee_isomir_normalized_counts.tsv",  emit: manatee_isomir_normalized, optional: true
  path "manatee_seed_counts.tsv",               emit: manatee_seed,              optional: true
  path "manatee_seed_collapsed_counts.tsv",     emit: manatee_seed_collapsed,    optional: true
  path "manatee_mirna_fraction_summary.tsv",    emit: manatee_fraction,          optional: true
  path "mirdeep2_mature_counts.tsv",            emit: mirdeep2_mature,           optional: true
  path "mirdeep2_spike_in_counts.tsv",          emit: mirdeep2_spike,            optional: true
  path "matrix_build.log",                      emit: log

  script:
  def spikes = (params.spike_in_patterns instanceof List) \
      ? params.spike_in_patterns.join(',') \
      : params.spike_in_patterns
  // Prefer dedicated mature.fa; fall back to miRDeep2 mature reference
  def matureFa = params.mature_fasta ?: params.mirdeep2_mature
  def matureArg = (matureFa && matureFa.toString() != 'null' && matureFa.toString() != '') \
      ? "--mature-fasta '${matureFa}'" \
      : ''
  """
  mkdir -p manatee_dir isomir_dir mirdeep2_dir

  if ls manatee_in/* >/dev/null 2>&1; then
    for f in manatee_in/*; do
      base=\$(basename "\$f")
      case "\$base" in
        .placeholder*|NO_MANATEE|NO_FILE*) ;;
        *) [ -s "\$f" ] && cp "\$f" manatee_dir/ || true ;;
      esac
    done
  fi
  if ls isomir_in/* >/dev/null 2>&1; then
    for f in isomir_in/*; do
      base=\$(basename "\$f")
      case "\$base" in
        .placeholder*|NO_MANATEE|NO_FILE*|NO_ISOMIR*) ;;
        *) [ -s "\$f" ] && cp "\$f" isomir_dir/ || true ;;
      esac
    done
  fi
  if ls mirdeep2_in/* >/dev/null 2>&1; then
    for f in mirdeep2_in/*; do
      base=\$(basename "\$f")
      case "\$base" in
        .placeholder*|NO_MIRDEEP2|NO_FILE*) ;;
        *) [ -s "\$f" ] && cp "\$f" mirdeep2_dir/ || true ;;
      esac
    done
  fi

  MANATEE_ARG=""
  ISOMIR_ARG=""
  MIRDEEP_ARG=""
  if ls manatee_dir/* >/dev/null 2>&1; then
    MANATEE_ARG="--manatee-dir manatee_dir"
  fi
  if ls isomir_dir/* >/dev/null 2>&1; then
    ISOMIR_ARG="--manatee-isomir-dir isomir_dir"
  fi
  if ls mirdeep2_dir/* >/dev/null 2>&1; then
    MIRDEEP_ARG="--mirdeep2-dir mirdeep2_dir"
  fi

  # matrix builder v4: raw isomiRs + normalized (RC audit) + seed from normalized
  python3 ${matrix_script} \\
    \$MANATEE_ARG \\
    \$ISOMIR_ARG \\
    \$MIRDEEP_ARG \\
    --gtf ${gtf} \\
    --outdir . \\
    --precursor-prefix '${params.precursor_prefix}' \\
    --spike-patterns '${spikes}' \\
    ${matureArg} \\
    > matrix_build.log 2>&1
  """
}
