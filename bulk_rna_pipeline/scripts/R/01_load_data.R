#' Normalize counts_type config value to a filename feature suffix.
normalize_counts_type <- function(counts_type) {
  counts_type <- tolower(counts_type %||% "exon")
  if (counts_type %in% c("totalbody", "gene_body", "genebody")) {
    return("genebody")
  }
  if (counts_type == "exon") {
    return("exon")
  }
  stop(
    "Unsupported counts_type: ", counts_type,
    ". Use 'exon' or 'genebody' (alias: totalbody)."
  )
}

#' Normalize counts_tool config value (required for counts_dir; no default).
normalize_counts_tool <- function(counts_tool) {
  if (is.null(counts_tool) || !nzchar(as.character(counts_tool))) {
    stop(
      "input.counts_tool is required when using counts_dir. ",
      "Use 'featureCounts' or 'htseq-count'."
    )
  }
  tool <- tolower(as.character(counts_tool))
  if (tool %in% c("featurecounts", "feature_counts", "feature-counts")) {
    return("featureCounts")
  }
  if (tool %in% c("htseq-count", "htseq_count", "htseqcount", "htseq")) {
    return("htseq-count")
  }
  stop(
    "Unsupported counts_tool: ", counts_tool,
    ". Use 'featureCounts' or 'htseq-count'."
  )
}

#' Normalize counts_unit config value (required for counts_dir; no default).
normalize_counts_unit <- function(counts_unit) {
  if (is.null(counts_unit) || !nzchar(as.character(counts_unit))) {
    stop(
      "input.counts_unit is required when using counts_dir. ",
      "Use 'fragment' or 'reads'."
    )
  }
  unit <- tolower(as.character(counts_unit))
  if (unit %in% c("fragment", "fragments", "pair", "pairs", "readpair", "readpairs")) {
    return("fragment")
  }
  if (unit %in% c("read", "reads")) {
    return("reads")
  }
  stop(
    "Unsupported counts_unit: ", counts_unit,
    ". Use 'fragment' or 'reads'."
  )
}

#' Build the filename suffix used for counts_dir discovery and matrix naming.
counts_dir_suffix <- function(tool, type, unit) {
  paste0("_", tool, "_", type, ".", unit, ".counts")
}

#' Parse sample ID from a per-sample counts filename.
#'
#' Supported naming patterns include:
#' - LIB065746_TRA00303395_BVAX294_S18_trimmed_Aligned.out_featureCounts_exon.fragment.counts
#' - BVAX131_Aligned.sortedByCoord.out_htseq-count_genebody.reads.counts
#' - TRA00307722_RAD1001_S1.Aligned.out_featureCounts_exon.fragment.counts
#' - LIB065746_TRA00303397_A2004-28_S20_trimmed_Aligned.out_featureCounts_exon.fragment.counts
sample_id_from_counts_filename <- function(path) {
  stem <- sub("\\.counts$", "", basename(path))
  stem <- sub("\\.(fragment|reads)$", "", stem, ignore.case = TRUE)
  stem <- sub(
    "_(featureCounts|htseq-count|htseq_count)_(exon|genebody|totalbody)$",
    "",
    stem,
    ignore.case = TRUE
  )
  stem <- sub("(_trimmed)?_Aligned(\\.sortedByCoord)?\\.out$", "", stem, ignore.case = TRUE)
  stem <- sub("\\.Aligned\\.out$", "", stem, ignore.case = TRUE)

  rad_gol <- regmatches(stem, regexpr("(RAD|GOL)[0-9]+", stem, perl = TRUE))
  if (length(rad_gol) > 0) {
    return(rad_gol[[1]])
  }

  bu_match <- regmatches(stem, regexpr("A[0-9]+-[0-9]+", stem, perl = TRUE))
  if (length(bu_match) > 0) {
    return(sub("-", ".", bu_match[[1]], fixed = TRUE))
  }

  bva_match <- regmatches(stem, regexpr("BVAX[0-9]+", stem, perl = TRUE))
  if (length(bva_match) > 0) {
    return(bva_match[[1]])
  }

  stop("Cannot parse sample ID from counts file: ", basename(path))
}

#' When old and new counts filenames map to the same sample, keep one file.
dedupe_count_files_by_sample <- function(count_files, sample_ids) {
  if (!any(duplicated(sample_ids))) {
    return(count_files)
  }

  keep <- !duplicated(sample_ids)
  dup_ids <- unique(sample_ids[duplicated(sample_ids)])
  for (sample_id in dup_ids) {
    idx <- which(sample_ids == sample_id)
    candidates <- count_files[idx]
    prefer_lib <- grepl("^LIB", basename(candidates))
    if (any(prefer_lib)) {
      candidates <- candidates[prefer_lib]
    }
    mtimes <- file.info(candidates)$mtime
    keep_file <- candidates[which.max(mtimes)]
    keep[idx] <- count_files[idx] == keep_file
  }

  dropped <- count_files[!keep]
  if (length(dropped) > 0) {
    warning(
      "Duplicate counts files for the same sample; keeping newest/preferred: ",
      paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", "),
      "\n  Dropped: ", paste(basename(dropped), collapse = ", ")
    )
  }
  count_files[keep]
}

#' Read one featureCounts .counts file (Geneid rows, single sample count column).
read_featurecounts_file <- function(path) {
  if (!file.exists(path)) {
    stop("Counts file not found: ", path)
  }

  # featureCounts writes one comment line, then a tab-delimited header + data.
  tbl <- utils::read.delim(path, skip = 1, row.names = 1, check.names = FALSE)
  counts <- tbl[[ncol(tbl)]]
  names(counts) <- rownames(tbl)
  storage.mode(counts) <- "integer"
  counts
}

#' Read one htseq-count .counts file (gene_id, count; no header).
read_htseq_counts_file <- function(path) {
  if (!file.exists(path)) {
    stop("Counts file not found: ", path)
  }

  tbl <- utils::read.delim(
    path,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE,
    col.names = c("gene_id", "count"),
    quote = "",
    comment.char = ""
  )
  if (ncol(tbl) < 2) {
    stop("HTSeq counts file must have at least two columns: ", path)
  }

  # Drop HTSeq special summary rows (__no_feature, __ambiguous, etc.).
  keep <- !startsWith(as.character(tbl$gene_id), "__")
  tbl <- tbl[keep, , drop = FALSE]
  if (nrow(tbl) == 0) {
    stop("No gene rows found in HTSeq counts file: ", path)
  }

  counts <- as.integer(tbl$count)
  names(counts) <- as.character(tbl$gene_id)
  counts
}

#' Read a per-sample counts file using the configured quantification tool.
read_counts_file <- function(path, counts_tool) {
  if (identical(counts_tool, "featureCounts")) {
    return(read_featurecounts_file(path))
  }
  if (identical(counts_tool, "htseq-count")) {
    return(read_htseq_counts_file(path))
  }
  stop("Unsupported counts_tool for reading: ", counts_tool)
}

#' Discover and load per-sample count files into a genes x samples matrix.
load_counts_from_dir <- function(cfg) {
  counts_dir <- cfg$input$counts_dir
  if (!dir.exists(counts_dir)) {
    stop("Counts directory not found: ", counts_dir)
  }

  counts_tool <- normalize_counts_tool(cfg$input$counts_tool)
  counts_type <- normalize_counts_type(cfg$input$counts_type)
  counts_unit <- normalize_counts_unit(cfg$input$counts_unit)
  suffix <- counts_dir_suffix(counts_tool, counts_type, counts_unit)
  # Escape dots so the suffix is matched literally (e.g. .fragment.counts).
  pattern <- paste0(gsub(".", "\\.", suffix, fixed = TRUE), "$")

  count_files <- list.files(
    counts_dir,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  count_files <- count_files[!grepl("\\.summary$", count_files, ignore.case = TRUE)]

  if (length(count_files) == 0) {
    stop(
      "No *", suffix, " files found under: ", counts_dir
    )
  }

  sample_ids <- vapply(count_files, sample_id_from_counts_filename, character(1))
  if (any(duplicated(sample_ids))) {
    count_files <- dedupe_count_files_by_sample(count_files, sample_ids)
    sample_ids <- vapply(count_files, sample_id_from_counts_filename, character(1))
  }
  if (any(duplicated(sample_ids))) {
    dup <- unique(sample_ids[duplicated(sample_ids)])
    stop(
      "Duplicate sample IDs from counts filenames: ",
      paste(dup, collapse = ", ")
    )
  }

  message(
    "Loading ", length(count_files), " ", counts_tool, " / ", counts_type, " / ",
    counts_unit, " counts files from ", counts_dir
  )
  sample_counts <- vector("list", length(count_files))
  names(sample_counts) <- sample_ids
  for (i in seq_along(count_files)) {
    if (i == 1 || i %% 5 == 0 || i == length(count_files)) {
      message("  [", i, "/", length(count_files), "] ", basename(count_files[[i]]))
    }
    sample_counts[[i]] <- read_counts_file(count_files[[i]], counts_tool)
  }

  common_genes <- names(sample_counts[[1]])
  if (length(sample_counts) > 1) {
    for (i in seq_along(sample_counts)[-1]) {
      common_genes <- intersect(common_genes, names(sample_counts[[i]]))
    }
  }
  if (length(common_genes) == 0) {
    stop("No overlapping gene IDs across counts files in ", counts_dir)
  }

  dropped_genes <- unique(unlist(lapply(sample_counts, function(vec) {
    setdiff(names(vec), common_genes)
  })))
  if (length(dropped_genes) > 0) {
    warning(
      "Using ", length(common_genes), " genes common to all samples; ",
      length(dropped_genes), " genes were not shared across all count files."
    )
  }

  counts <- do.call(cbind, lapply(sample_counts, function(vec) vec[common_genes]))
  colnames(counts) <- names(sample_counts)
  rownames(counts) <- common_genes
  counts <- as.matrix(counts)
  storage.mode(counts) <- "integer"

  list(
    counts = counts,
    cohorts = NULL,
    n_genes = nrow(counts),
    n_samples_by_cohort = NULL,
    counts_tool = counts_tool,
    counts_type = counts_type,
    counts_unit = counts_unit,
    n_count_files = length(count_files)
  )
}

#' Read a counts matrix CSV (genes as rows, samples as columns).
read_counts_matrix <- function(path) {
  if (!file.exists(path)) {
    stop("Counts matrix not found: ", path)
  }

  counts <- utils::read.csv(path, row.names = 1, check.names = FALSE)

  if (!all(sapply(counts, is.numeric))) {
    stop("Counts matrix contains non-numeric values.")
  }

  counts <- as.matrix(counts)
  storage.mode(counts) <- "integer"
  counts
}

#' Load one or more cohort count matrices and combine by column binding.
load_counts_data <- function(cfg) {
  if (!is.null(cfg$input$counts_dir)) {
    load_counts_from_dir(cfg)
  } else if (!is.null(cfg$input$counts_matrix)) {
    counts <- read_counts_matrix(cfg$input$counts_matrix)
    list(
      counts = counts,
      cohorts = NULL,
      n_genes = nrow(counts),
      n_samples_by_cohort = NULL,
      counts_tool = NULL,
      counts_type = NULL,
      counts_unit = NULL,
      n_count_files = NULL
    )
  } else if (!is.null(cfg$input$counts_matrices)) {
    
    cohort_paths <- cfg$input$counts_matrices
    cohort_names <- names(cohort_paths)
    if (is.null(cohort_names) || any(cohort_names == "")) {
      stop(
        "counts_matrices must be a named list/map with cohort labels as keys. ",
        "For a single counts file, use input.counts_matrix instead."
      )
    }

    cohort_counts <- lapply(cohort_paths, read_counts_matrix)

    duplicate_samples <- unlist(lapply(cohort_counts, colnames))
    if (any(duplicated(duplicate_samples))) {
      stop(
        "Duplicate sample IDs across cohort count matrices: ",
        paste(unique(duplicate_samples[duplicated(duplicate_samples)]), collapse = ", ")
      )
    }

    common_genes <- Reduce(intersect, lapply(cohort_counts, rownames))
    if (length(common_genes) == 0) {
      stop("No overlapping gene IDs across cohort count matrices.")
    }

    dropped_genes <- unique(unlist(lapply(cohort_counts, function(mat) {
      setdiff(rownames(mat), common_genes)
    })))

    if (length(dropped_genes) > 0) {
      warning(
        "Using ", length(common_genes), " genes common to all cohorts; ",
        length(dropped_genes), " genes were not shared across all matrices."
      )
    }

    cohort_counts <- lapply(cohort_counts, function(mat) mat[common_genes, , drop = FALSE])
    counts <- do.call(cbind, cohort_counts)

    list(
      counts = counts,
      cohorts = cohort_names,
      n_genes = length(common_genes),
      n_samples_by_cohort = vapply(cohort_counts, ncol, integer(1)),
      counts_tool = NULL,
      counts_type = NULL,
      counts_unit = NULL,
      n_count_files = NULL
    )

  } else {
    stop("Config must define input.counts_dir, input.counts_matrix (single file), or input.counts_matrices (named multi-cohort list).")
  }
}

#' Load counts matrix(es) and sample metadata, align samples.
load_input_data <- function(cfg) {
  meta_path <- cfg$input$sample_metadata

  if (!file.exists(meta_path)) {
    stop("Sample metadata not found: ", meta_path)
  }

  counts_info <- load_counts_data(cfg)
  counts <- counts_info$counts

  metadata <- utils::read.csv(meta_path, row.names = 1, check.names = FALSE)
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)

  sample_id_col <- cfg$input$sample_id_column
  if (!is.null(sample_id_col) && sample_id_col != "row.names" && sample_id_col %in% colnames(metadata)) {
    rownames(metadata) <- metadata[[sample_id_col]]
  }

  common_samples <- intersect(colnames(counts), rownames(metadata))
  if (length(common_samples) == 0) {
    stop(
      "No overlapping sample IDs between counts matrix columns and metadata rows. ",
      "Check sample_id_column and ID formatting."
    )
  }

  if (length(common_samples) < ncol(counts) || length(common_samples) < nrow(metadata)) {
    dropped_counts <- setdiff(colnames(counts), common_samples)
    dropped_meta <- setdiff(rownames(metadata), common_samples)
    if (length(dropped_counts) > 0) {
      warning("Dropping counts columns not in metadata: ", paste(dropped_counts, collapse = ", "))
    }
    if (length(dropped_meta) > 0) {
      warning("Dropping metadata rows not in counts: ", paste(dropped_meta, collapse = ", "))
    }
  }

  counts <- counts[, common_samples, drop = FALSE]
  metadata <- metadata[common_samples, , drop = FALSE]

  list(
    counts = counts,
    metadata = metadata,
    cohorts = counts_info$cohorts,
    n_samples_by_cohort = counts_info$n_samples_by_cohort,
    counts_tool = counts_info$counts_tool,
    counts_type = counts_info$counts_type,
    counts_unit = counts_info$counts_unit,
    n_count_files = counts_info$n_count_files
  )
}
