#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { FASTQC              } from './modules/fastqc.nf'
include { STAR_ALIGN          } from './modules/star_align.nf'
include { SAMTOOLS_SORT_NAME  } from './modules/samtools_sort_name.nf'
include { FEATURE_COUNTS      } from './modules/feature_counts.nf'
include { HTSEQ_COUNT         } from './modules/htseq_count.nf'
include { MULTIQC             } from './modules/multiqc.nf'

def resolvePublishSettings() {
  def mode = (params.publish_mode ?: 'overwrite').toString().toLowerCase()
  if (!(mode in ['overwrite', 'fail', 'run_subdir'])) {
    error "Unknown publish_mode '${params.publish_mode}'. Use overwrite, fail, or run_subdir."
  }

  def runName = params.publish_run_name
  if (!runName) {
    runName = new java.text.SimpleDateFormat('yyyyMMdd_HHmmss').format(new Date())
  }

  def root
  if (mode == 'run_subdir') {
    root = "${params.outdir}/${params.outdir_runs}/${runName}"
  } else {
    root = "${params.outdir}"
  }

  def overwrite = (mode != 'fail')
  return [root: root, overwrite: overwrite, mode: mode, runName: runName]
}

def isBlank(v) {
  return v == null || v.toString().trim().isEmpty()
}

/** Strip a trailing .bam / .BAM from a path or filename. */
def bamSampleId(pathObj) {
  def name = pathObj instanceof CharSequence ? pathObj.toString() : pathObj.getName()
  return name.replaceAll(/(?i)\.bam$/, '')
}

/*
 * Samplesheet columns: sample,fastq_1,fastq_2,bam
 * - bam set  → reuse BAM (skip STAR / FastQC for that sample)
 * - bam empty → require fastq_1 + fastq_2 and align
 */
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

  if (!header || !('sample' in header)) {
    error "Samplesheet must include a 'sample' column: ${sheetPath}"
  }

  return rows
}

workflow {
  def __publish = resolvePublishSettings()

  def hasInput  = !isBlank(params.input)
  def hasBamDir = !isBlank(params.bam_dir)

  if (hasInput && hasBamDir) {
    error "Provide either --input samplesheet.csv OR --bam_dir (not both)."
  }
  if (!hasInput && !hasBamDir) {
    error "Provide --input samplesheet.csv OR --bam_dir /path/to/BAM"
  }
  if (isBlank(params.gtf)) {
    error "Provide --gtf /path/to/annotation.gtf"
  }

  def quant = (params.quantifier ?: 'featurecounts').toString().toLowerCase()
  if (!(quant in ['featurecounts', 'htseq', 'both'])) {
    error "Unknown quantifier '${params.quantifier}'. Use featurecounts, htseq, or both."
  }
  def runFeatureCounts = quant in ['featurecounts', 'both']
  def runHtseq         = quant in ['htseq', 'both']

  log.info """
  ============================================================
  bulk_mrna_processing
  ------------------------------------------------------------
  input mode  : ${hasBamDir ? "bam_dir+glob" : "samplesheet"}
  samplesheet : ${params.input ?: '(none)'}
  bam_dir     : ${params.bam_dir ?: '(none)'}
  bam_glob    : ${params.bam_glob}
  outdir      : ${params.outdir}
  publish     : mode=${__publish.mode} root=${__publish.root} overwrite=${__publish.overwrite}
  quantifier  : ${quant}
  genome_dir  : ${params.genome_dir ?: '(not set — required only when aligning)'}
  gtf         : ${params.gtf}
  ============================================================
  """.stripIndent()

  ch_fastq        = Channel.empty()
  ch_bam_existing = Channel.empty()
  def needStar    = false

  if (hasBamDir) {
    def bamDir = file(params.bam_dir)
    if (!bamDir.exists() || !bamDir.isDirectory()) {
      error "bam_dir is not a directory: ${params.bam_dir}"
    }
    def glob = params.bam_glob ?: '*_Aligned.out.bam'
    def pattern = "${params.bam_dir}/${glob}"

    ch_bam_existing = Channel.fromPath(pattern)
      .ifEmpty { error "No BAM files matched: ${pattern}" }
      .map { f ->
        def stem = bamSampleId(f)
        [ [id: stem, bam_stem: stem], f ]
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

    def fastqRows = []
    def bamRows   = []

    rows.each { row ->
      def id = row.sample
      if (isBlank(id)) {
        error "Samplesheet row missing sample id"
      }
      if (!isBlank(row.bam)) {
        def bamPath = file(row.bam)
        if (!bamPath.exists()) {
          error "BAM not found for ${id}: ${row.bam}"
        }
        bamRows << [id: id, bam: bamPath, bam_stem: bamSampleId(bamPath)]
      } else {
        if (isBlank(row.fastq_1) || isBlank(row.fastq_2)) {
          error "Sample ${id}: provide fastq_1 and fastq_2, or a bam path"
        }
        def r1 = file(row.fastq_1)
        def r2 = file(row.fastq_2)
        if (!r1.exists()) error "FASTQ R1 not found for ${id}: ${row.fastq_1}"
        if (!r2.exists()) error "FASTQ R2 not found for ${id}: ${row.fastq_2}"
        // STAR writes ${id}_Aligned.out.bam
        fastqRows << [id: id, r1: r1, r2: r2, bam_stem: "${id}_Aligned.out"]
      }
    }

    needStar = !fastqRows.isEmpty()
    if (needStar && isBlank(params.genome_dir)) {
      error "Provide --genome_dir when samples need STAR alignment"
    }

    if (!fastqRows.isEmpty()) {
      ch_fastq = Channel.fromList(
        fastqRows.collect { [ [id: it.id, bam_stem: it.bam_stem], [it.r1, it.r2] ] }
      )
    }
    if (!bamRows.isEmpty()) {
      ch_bam_existing = Channel.fromList(
        bamRows.collect { [ [id: it.id, bam_stem: it.bam_stem], it.bam ] }
      )
    }
  }

  // ---- FastQC + STAR (FASTQ samples only) ----
  ch_fastqc_reports = Channel.empty()
  ch_star_logs      = Channel.empty()
  ch_star_bams      = Channel.empty()

  if (needStar) {
    FASTQC(ch_fastq)
    ch_fastqc_reports = FASTQC.out.reports

    ch_genome = Channel.value(file(params.genome_dir))
    STAR_ALIGN(ch_fastq, ch_genome)
    ch_star_bams = STAR_ALIGN.out.bam
    ch_star_logs = STAR_ALIGN.out.log_final
  }

  ch_bams = ch_star_bams.mix(ch_bam_existing)

  ch_gtf = Channel.value(file(params.gtf))

  // ---- Quantification ----
  ch_fc_summary   = Channel.empty()
  ch_htseq_counts = Channel.empty()

  if (runFeatureCounts) {
    FEATURE_COUNTS(ch_bams, ch_gtf)
    ch_fc_summary = FEATURE_COUNTS.out.summary
  }

  if (runHtseq) {
    SAMTOOLS_SORT_NAME(ch_bams)
    HTSEQ_COUNT(SAMTOOLS_SORT_NAME.out.bam, ch_gtf)
    ch_htseq_counts = HTSEQ_COUNT.out.counts
  }

  // ---- MultiQC ----
  ch_multiqc_inputs = ch_fastqc_reports
    .mix(ch_star_logs)
    .mix(ch_fc_summary)
    .mix(ch_htseq_counts)
    .collect()

  MULTIQC(ch_multiqc_inputs)
}
