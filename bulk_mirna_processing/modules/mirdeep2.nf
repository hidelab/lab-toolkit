process MIRDEEP2_PREPARE {
  tag "${sample}"
  conda "${params.conda_env}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_mirdeep2}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(fastq)

  output:
  tuple val(sample), path("${sample}_collapsed.fa"), emit: fasta

  script:
  """
  python3 - <<'PY'
import gzip, sys
path = "${fastq}"
open_f = gzip.open if path.endswith(".gz") else open
n = 0
with open_f(path, "rt") as fh, open("${sample}_collapsed.fa", "w") as out:
    while True:
        h = fh.readline()
        if not h:
            break
        seq = fh.readline().strip()
        fh.readline(); fh.readline()
        count = 1
        for tok in h.strip().lstrip("@").replace("/", " ").split():
            if tok.startswith("x") and tok[1:].isdigit():
                count = int(tok[1:])
            elif "_x" in tok:
                try:
                    count = int(tok.rsplit("_x", 1)[1])
                except ValueError:
                    pass
        n += 1
        out.write(f">{seq}_{n}_x{count}\\n{seq}\\n")
print(f"wrote {n} sequences", file=sys.stderr)
PY
  """
}

process MIRDEEP2_QUANT {
  tag "${sample}"
  conda "${params.conda_env_mirdeep2}"

  publishDir path: {
               def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
               def root = (mode == 'run_subdir')
                 ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name ?: 'run'}"
                 : "${params.outdir}"
               "${root}/${params.outdir_mirdeep2}"
             },
             mode: 'copy',
             overwrite: { (params.publish_mode ?: 'overwrite').toString().toLowerCase() != 'fail' }

  input:
  tuple val(sample), path(collapsed_fa)
  path hairpin
  path mature

  output:
  tuple val(sample), path("${sample}_mirdeep2*"), emit: results
  path "${sample}_mirdeep2_counts.csv",           emit: counts, optional: true
  path "${sample}_mirdeep2.log",                  emit: log

  script:
  def species = params.mirdeep2_species ?: 'hsa'
  """
  mkdir -p ${sample}_mirdeep2_work
  cd ${sample}_mirdeep2_work

  quantifier.pl \\
    -p ${hairpin} \\
    -m ${mature} \\
    -r ../${collapsed_fa} \\
    -t ${species} \\
    -y ${sample} \\
    > ../${sample}_mirdeep2.log 2>&1

  cd ..

  EXPR=\$(ls ${sample}_mirdeep2_work/miRNAs_expressed_all_samples*.csv 2>/dev/null | head -1 || true)
  if [ -n "\$EXPR" ]; then
    cp "\$EXPR" ${sample}_mirdeep2_counts.csv
  else
    CAND=\$(ls ${sample}_mirdeep2_work/*.csv 2>/dev/null | head -1 || true)
    if [ -n "\$CAND" ]; then
      cp "\$CAND" ${sample}_mirdeep2_counts.csv
    fi
  fi

  touch ${sample}_mirdeep2.done
  cp -r ${sample}_mirdeep2_work ${sample}_mirdeep2_outdir
  """
}
