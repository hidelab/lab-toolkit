#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { MERGE_FASTQS                 } from './modules/merge_fastqs.nf'
include { FASTQC as FASTQC_RAW         } from './modules/fastqc.nf'
include { FASTQC as FASTQC_POST        } from './modules/fastqc.nf'
include { CUTADAPT                     } from './modules/cutadapt.nf'
include { UMI_EXTRACT                  } from './modules/umi_extract.nf'
include { REORDER_UMI                  } from './modules/reorder_umi.nf'
include { UMI_COLLAPSE                 } from './modules/umi_collapse.nf'
include { BOWTIE_GENOME; BOWTIE_TRANSCRIPTOME } from './modules/bowtie.nf'
include { MANATEE_QUANT                } from './modules/manatee.nf'
include { MIRDEEP2_PREPARE; MIRDEEP2_QUANT } from './modules/mirdeep2.nf'
include { BUILD_MATRICES               } from './modules/build_matrices.nf'
include { GENERATE_QC_REPORT           } from './modules/qc_report.nf'
include { MULTIQC                      } from './modules/multiqc.nf'

def isBlank(v) {
  return v == null || v.toString().trim().isEmpty()
}

def fastqSampleId(pathObj) {
  def name = pathObj instanceof CharSequence ? pathObj.toString() : pathObj.getName()
  name = name.tokenize('/').last()
  return name.replaceAll(/(?i)\.(fastq|fq)(\.gz)?$/, '')
}

def stripIlluminaSuffix(stem) {
  def pattern = params.illumina_suffix_regex ?: '_S\\d+_L\\d+_R[12]_\\d+$'
  // Plain String regex — Nextflow 26 script parser v2 rejects ~/${pattern}/
  return stem.replaceAll(pattern, '')
}

def parseSamplesheet(sheetPath) {
  def rows = []
  def header = null
  new File(sheetPath.toString()).splitEachLine(',') { cols ->
    if (header == null) {
      header = cols.collect { it.trim().toLowerCase() }
      return
    }
    def row = [:]
    header.eachWithIndex { name, idx ->
      row[name] = (idx < cols.size()) ? cols[idx].trim() : ''
    }
    rows << row
  }
  if (!header || !('sample' in header) || !('fastq' in header)) {
    error "Samplesheet must include 'sample' and 'fastq' columns: ${sheetPath}"
  }
  return rows
}

def expandSamplesheetPairs(rows) {
  def pairs = []
  rows.each { row ->
    if (isBlank(row.sample) || isBlank(row.fastq)) {
      error "Each samplesheet row needs sample and fastq"
    }
    def paths = row.fastq.split(/[;|]/).collect { it.trim() }.findAll { !it.isEmpty() }
    if (paths.isEmpty()) {
      error "Sample ${row.sample}: no FASTQ paths after splitting fastq cell"
    }
    paths.each { p ->
      def fq = file(p)
      if (!fq.exists()) {
        error "FASTQ not found for ${row.sample}: ${p}"
      }
      pairs << [row.sample, fq]
    }
  }
  return pairs
}

/** Resolve GTF: --gtf | --manatee_gtf | presets */
def resolveGtf() {
  if (!isBlank(params.gtf)) {
    return file(params.gtf)
  }
  if (!isBlank(params.manatee_gtf)) {
    return file(params.manatee_gtf)
  }
  def preset = (params.manatee_gtf_preset ?: 'v1').toString().toLowerCase()
  if (preset == 'spike_in') {
    if (isBlank(params.manatee_gtf_spike_in)) {
      error "manatee_gtf_preset=spike_in but --manatee_gtf_spike_in is not set"
    }
    return file(params.manatee_gtf_spike_in)
  }
  if (isBlank(params.manatee_gtf_v1)) {
    error "Provide --gtf / --manatee_gtf or --manatee_gtf_v1 / --manatee_gtf_spike_in"
  }
  return file(params.manatee_gtf_v1)
}

def resolveBowtieIndexPrefix() {
  def p = !isBlank(params.bowtie_index_prefix) ? params.bowtie_index_prefix : params.bowtie_index
  if (isBlank(p)) {
    error "Provide --bowtie_index_prefix /path/to/index_basename (Bowtie1 ebwt)"
  }
  return p.toString()
}

workflow {
  def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
  if (!(mode in ['overwrite', 'fail', 'run_subdir'])) {
    error "Unknown publish_mode '${params.publish_mode}'. Use overwrite, fail, or run_subdir."
  }
  def publishRoot = (mode == 'run_subdir')
    ? "${params.outdir}/${params.outdir_runs}/${params.publish_run_name}"
    : "${params.outdir}"

  def hasInput    = !isBlank(params.input)
  def hasFastqDir = !isBlank(params.fastq_dir)
  def skipUmi     = params.skip_umi == null ? false : params.skip_umi.toString().toBoolean()
  def mergeLanes  = params.merge_lanes == null ? true : params.merge_lanes.toString().toBoolean()
  def saveBams    = params.save_bowtie_bams == null ? true : params.save_bowtie_bams.toString().toBoolean()
  def runTxAlign  = params.run_transcriptome_align == null ? true : params.run_transcriptome_align.toString().toBoolean()

  if (hasInput && hasFastqDir) {
    error "Provide either --input samplesheet.csv OR --fastq_dir (not both)."
  }
  if (!hasInput && !hasFastqDir) {
    error "Provide --input samplesheet.csv OR --fastq_dir /path/to/fastq"
  }
  if (isBlank(params.genome_fasta)) {
    error "Provide --genome_fasta /path/to/genome.fa"
  }

  def bowtiePrefix = resolveBowtieIndexPrefix()
  def gtfFile = resolveGtf()

  def quant = (params.quantifier ?: 'manatee').toString().toLowerCase()
  if (!(quant in ['manatee', 'mirdeep2', 'both'])) {
    error "Unknown quantifier '${params.quantifier}'. Use manatee, mirdeep2, or both."
  }
  def runManatee  = quant in ['manatee', 'both']
  def runMirdeep2 = quant in ['mirdeep2', 'both'] || params.run_mirdeep2

  if (runMirdeep2) {
    if (isBlank(params.mirdeep2_hairpin) || isBlank(params.mirdeep2_mature)) {
      error "miRDeep2 requested: set --mirdeep2_hairpin and --mirdeep2_mature"
    }
  }

  def txIndexOpt = isBlank(params.transcriptome_index) ? '' : params.transcriptome_index.toString()

  log.info """
  ============================================================
  bulk_mirna_processing (CentOS7 / local conda)
  ------------------------------------------------------------
  input mode     : ${hasFastqDir ? "fastq_dir+glob" : "samplesheet"}
  samplesheet    : ${params.input ?: '(none)'}
  fastq_dir      : ${params.fastq_dir ?: '(none)'}
  skip_umi       : ${skipUmi}
  quantifier     : ${quant} (manatee=${runManatee}, mirdeep2=${runMirdeep2})
  bowtie_prefix  : ${bowtiePrefix}
  genome_fasta   : ${params.genome_fasta}
  gtf            : ${gtfFile}
  save_bowtie_bams : ${saveBams} (transcriptome=${runTxAlign})
  conda_env      : ${params.conda_env}
  conda_mirdeep2 : ${params.conda_env_mirdeep2}
  conda_qc       : ${params.conda_env_qc}
  outdir         : ${params.outdir}  publish=${mode} root=${publishRoot}
  ============================================================
  """.stripIndent()

  ch_fastq_parts = Channel.empty()

  if (hasFastqDir) {
    def fqDir = file(params.fastq_dir)
    if (!fqDir.exists() || !fqDir.isDirectory()) {
      error "fastq_dir is not a directory: ${params.fastq_dir}"
    }
    def glob = params.fastq_glob ?: '*.fastq.gz'
    def pattern = "${params.fastq_dir}/${glob}"
    ch_fastq_parts = Channel.fromPath(pattern)
      .ifEmpty { error "No FASTQ files matched: ${pattern}" }
      .map { f ->
        def stem = fastqSampleId(f)
        def sid  = mergeLanes ? stripIlluminaSuffix(stem) : stem
        if (isBlank(sid)) {
          error "Empty sample id after Illumina strip for: ${f.name}"
        }
        tuple(sid, f)
      }
  } else {
    def sheetFile = file(params.input)
    if (!sheetFile.exists()) {
      error "Samplesheet not found: ${params.input}"
    }
    def rows = parseSamplesheet(sheetFile)
    if (rows.isEmpty()) {
      error "Samplesheet has no data rows: ${params.input}"
    }
    ch_fastq_parts = Channel.fromList(expandSamplesheetPairs(rows))
  }

  MERGE_FASTQS(ch_fastq_parts.groupTuple())
  ch_merged = MERGE_FASTQS.out.fastq

  FASTQC_RAW(ch_merged, 'raw')

  ch_for_quant     = Channel.empty()
  ch_reorder_stats = Channel.empty()
  ch_reorder_fastq = Channel.empty()
  ch_cutadapt_json = Channel.empty()
  ch_fastqc_post   = Channel.empty()

  if (skipUmi) {
    CUTADAPT(ch_merged)
    ch_for_quant     = CUTADAPT.out.fastq
    ch_cutadapt_json = CUTADAPT.out.json
    FASTQC_POST(ch_for_quant, 'trimmed')
    ch_fastqc_post = FASTQC_POST.out.reports
  } else {
    UMI_EXTRACT(ch_merged)
    REORDER_UMI(UMI_EXTRACT.out.fastq)
    UMI_COLLAPSE(REORDER_UMI.out.fastq)
    ch_for_quant     = UMI_COLLAPSE.out.fastq
    ch_reorder_stats = REORDER_UMI.out.stats
    ch_reorder_fastq = REORDER_UMI.out.fastq.map { it[1] }
    FASTQC_POST(ch_for_quant, 'collapsed')
    ch_fastqc_post = FASTQC_POST.out.reports
  }

  // --- Bowtie BAMs (genome ± transcriptome), Manatee-matching flags ---
  if (saveBams) {
    BOWTIE_GENOME(ch_for_quant, bowtiePrefix)
    if (runTxAlign) {
      BOWTIE_TRANSCRIPTOME(
        ch_for_quant,
        file(params.genome_fasta),
        gtfFile,
        txIndexOpt
      )
    }
  }

  def placeholderManatee = file("${projectDir}/assets/.placeholder_manatee")
  def placeholderMirdeep = file("${projectDir}/assets/.placeholder_mirdeep2")
  def placeholderQc      = file("${projectDir}/assets/.placeholder_qc")

  ch_manatee_counts = Channel.empty()
  ch_manatee_isomirs = Channel.empty()
  if (runManatee) {
    MANATEE_QUANT(
      ch_for_quant,
      bowtiePrefix,
      file(params.genome_fasta),
      gtfFile
    )
    ch_manatee_counts  = MANATEE_QUANT.out.counts
    ch_manatee_isomirs = MANATEE_QUANT.out.isomirs
  }

  ch_mirdeep_counts = Channel.empty()
  if (runMirdeep2) {
    MIRDEEP2_PREPARE(ch_for_quant)
    MIRDEEP2_QUANT(
      MIRDEEP2_PREPARE.out.fasta,
      file(params.mirdeep2_hairpin),
      file(params.mirdeep2_mature)
    )
    ch_mirdeep_counts = MIRDEEP2_QUANT.out.counts
  }

  BUILD_MATRICES(
    ch_manatee_counts.ifEmpty(placeholderManatee).collect(),
    ch_manatee_isomirs.ifEmpty(placeholderManatee).collect(),
    ch_mirdeep_counts.ifEmpty(placeholderMirdeep).collect(),
    gtfFile,
    file("${projectDir}/bin/build_matrices.py")
  )

  ch_qc_matrix = BUILD_MATRICES.out.manatee_mature
    .mix(BUILD_MATRICES.out.mirdeep2_mature)
    .first()

  GENERATE_QC_REPORT(
    ch_qc_matrix,
    ch_reorder_stats.ifEmpty(placeholderQc).collect(),
    ch_reorder_fastq.ifEmpty(placeholderQc).collect()
  )

  MULTIQC(
    FASTQC_RAW.out.reports
      .mix(ch_fastqc_post)
      .mix(ch_cutadapt_json)
      .collect()
  )
}
