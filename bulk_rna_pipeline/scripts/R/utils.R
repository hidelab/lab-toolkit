#' Pipeline utility helpers
suppressPackageStartupMessages({
  library(yaml)
})

#' Resolve a path relative to the pipeline root directory.
resolve_path <- function(path, base_dir) {
  if (is.null(path) || is.na(path) || path == "") {
    return(NULL)
  }
  if (grepl("^/", path) || grepl("^[A-Za-z]:", path)) {
    return(normalizePath(path, mustWork = FALSE))
  }
  normalizePath(file.path(base_dir, path), mustWork = FALSE)
}

#' Load YAML config and resolve relative paths.
load_config <- function(config_path, pipeline_root) {
  if (!file.exists(config_path)) {
    stop("Config file not found: ", config_path)
  }

  cfg <- yaml::read_yaml(config_path)

  if (!is.null(cfg$input$counts_matrix)) {
    cfg$input$counts_matrix <- resolve_path(cfg$input$counts_matrix, pipeline_root)
  }
  if (!is.null(cfg$input$counts_dir)) {
    cfg$input$counts_dir <- resolve_path(cfg$input$counts_dir, pipeline_root)
  }
  if (!is.null(cfg$input$counts_matrices)) {
    cm <- cfg$input$counts_matrices
    if (is.character(cm) && length(cm) == 1 && (is.null(names(cm)) || names(cm) == "")) {
      cfg$input$counts_matrix <- resolve_path(cm[[1]], pipeline_root)
      cfg$input$counts_matrices <- NULL
    } else {
      cfg$input$counts_matrices <- lapply(
        cm,
        resolve_path,
        base_dir = pipeline_root
      )
    }
  }
  cfg$input$sample_metadata <- resolve_path(cfg$input$sample_metadata, pipeline_root)

  if (!is.null(cfg$filtering$gtf_file)) {
    cfg$filtering$gtf_file <- resolve_path(cfg$filtering$gtf_file, pipeline_root)
  }
  if (!is.null(cfg$project$output_dir)) {
    cfg$project$output_dir <- resolve_path(cfg$project$output_dir, pipeline_root)
  }
  if (!is.null(cfg$geneset_enrichment$gmt_file)) {
    cfg$geneset_enrichment$gmt_file <- resolve_path(cfg$geneset_enrichment$gmt_file, pipeline_root)
  }

  cfg
}

#' Create output subdirectories.
ensure_output_dirs <- function(output_dir) {
  dirs <- c(
    output_dir,
    file.path(output_dir, "data"),
    file.path(output_dir, "data", "qc"),
    file.path(output_dir, "data", "qc", "covariate_counts"),
    file.path(output_dir, "data", "de"),
    file.path(output_dir, "figures", "qc"),
    file.path(output_dir, "figures", "de"),
    file.path(output_dir, "figures", "gsea"),
    file.path(output_dir, "data", "gsea"),
    file.path(output_dir, "data", "gene_mapping"),
    file.path(output_dir, "logs")
  )
  invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

#' Simple timestamped logger.
log_msg <- function(..., log_file = NULL) {
  msg <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "-", paste(..., collapse = " "))
  message(msg)
  if (!is.null(log_file)) {
    cat(msg, "\n", file = log_file, append = TRUE)
  }
}

#' Keep only metadata columns with more than one unique non-NA value.
filter_varying_covariates <- function(metadata, covariates) {
  covariates <- intersect(covariates, colnames(metadata))
  keep <- vapply(covariates, function(col) {
    length(unique(stats::na.omit(metadata[[col]]))) > 1
  }, logical(1))
  covariates[keep]
}
