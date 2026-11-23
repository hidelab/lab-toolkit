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
    file.path(output_dir, "data", "gene_summary"),
    file.path(output_dir, "figures", "qc"),
    file.path(output_dir, "figures", "de"),
    file.path(output_dir, "figures", "de", "selected_genes"),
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

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Collect R packages required for the configured pipeline run.
collect_required_packages <- function(cfg) {
  pkgs <- c(
    "yaml", "DESeq2", "edgeR", "ggplot2", "pheatmap", "dplyr", "tibble", "ggrepel",
    "org.Hs.eg.db"
  )

  box_cfg <- cfg$visualization$gene_boxplots %||% list()
  summary_cfg <- cfg$visualization$selected_genes_summary %||% list()
  mapping_needed <- (
    (isTRUE(box_cfg$enabled) && !is.null(box_cfg$genes) && length(box_cfg$genes) > 0) ||
      isTRUE(summary_cfg$enabled)
  )
  if (mapping_needed) {
    mapping_cfg <- box_cfg$mapping %||% list()
    mapping_methods <- mapping_cfg$report_methods %||% c("org.Hs.eg.db", "biomaRt")
    plot_source <- mapping_cfg$plot_source %||% "org.Hs.eg.db"
    if ("org.Hs.eg.db" %in% mapping_methods || identical(plot_source, "org.Hs.eg.db")) {
      pkgs <- c(pkgs, "org.Hs.eg.db")
    }
    if ("biomaRt" %in% mapping_methods || identical(plot_source, "biomaRt")) {
      pkgs <- c(pkgs, "biomaRt")
    }
  }

  if (isTRUE(cfg$geneset_enrichment$enabled)) {
    pkgs <- c(pkgs, "fgsea", "msigdbr", "stringr", "org.Hs.eg.db")
  }

  bc_cfg <- cfg$quality_control$batch_correction %||% list()
  if (isTRUE(bc_cfg$enabled)) {
    methods <- tolower(as.character(bc_cfg$methods %||% character()))
    if ("limma" %in% methods) {
      pkgs <- c(pkgs, "limma")
    }
    if (any(c("combat", "sva") %in% methods)) {
      pkgs <- c(pkgs, "sva")
    }
  }

  unique(pkgs)
}

#' Soft-required packages (pipeline can continue with a fallback or warning).
collect_optional_packages <- function(cfg) {
  # Variance-partition QC prefers ComplexHeatmap; pheatmap is used if absent.
  "ComplexHeatmap"
}

#' Validate input paths and counts_dir settings.
validate_pipeline_inputs <- function(cfg) {
  problems <- character()

  if (is.null(cfg$project$output_dir) || !nzchar(as.character(cfg$project$output_dir))) {
    problems <- c(problems, "project.output_dir is missing.")
  }

  meta_path <- cfg$input$sample_metadata
  if (is.null(meta_path) || !file.exists(meta_path)) {
    problems <- c(problems, paste0("sample_metadata not found: ", meta_path %||% "<unset>"))
  }

  has_dir <- !is.null(cfg$input$counts_dir)
  has_matrix <- !is.null(cfg$input$counts_matrix)
  has_matrices <- !is.null(cfg$input$counts_matrices)

  if (!has_dir && !has_matrix && !has_matrices) {
    problems <- c(
      problems,
      "Config must define input.counts_dir, input.counts_matrix, or input.counts_matrices."
    )
  }

  if (has_dir) {
    if (!dir.exists(cfg$input$counts_dir)) {
      problems <- c(problems, paste0("counts_dir not found: ", cfg$input$counts_dir))
    }
    for (checker in list(
      function() normalize_counts_tool(cfg$input$counts_tool),
      function() normalize_counts_type(cfg$input$counts_type),
      function() normalize_counts_unit(cfg$input$counts_unit)
    )) {
      err <- tryCatch(
        {
          checker()
          NULL
        },
        error = function(e) conditionMessage(e)
      )
      if (!is.null(err)) {
        problems <- c(problems, err)
      }
    }
  }

  if (has_matrix && !file.exists(cfg$input$counts_matrix)) {
    problems <- c(problems, paste0("counts_matrix not found: ", cfg$input$counts_matrix))
  }

  if (has_matrices) {
    cm <- cfg$input$counts_matrices
    if (is.null(names(cm)) || any(names(cm) == "")) {
      problems <- c(problems, "counts_matrices must be a named list/map.")
    } else {
      for (nm in names(cm)) {
        if (!file.exists(cm[[nm]])) {
          problems <- c(problems, paste0("counts_matrices$", nm, " not found: ", cm[[nm]]))
        }
      }
    }
  }

  gtf <- cfg$filtering$gtf_file
  if (isTRUE(cfg$filtering$protein_coding_only)) {
    if (is.null(gtf) || !file.exists(gtf)) {
      problems <- c(
        problems,
        paste0("protein_coding_only is true but gtf_file missing/not found: ", gtf %||% "<unset>")
      )
    }
  } else if (!is.null(gtf) && !file.exists(gtf)) {
    problems <- c(problems, paste0("filtering.gtf_file not found: ", gtf))
  }

  if (isTRUE(cfg$geneset_enrichment$enabled)) {
    src <- cfg$geneset_enrichment$source %||% "msigdbr"
    if (identical(src, "gmt")) {
      gmt <- cfg$geneset_enrichment$gmt_file
      if (is.null(gmt) || !file.exists(gmt)) {
        problems <- c(problems, paste0("geneset_enrichment.source is gmt but gmt_file missing: ", gmt %||% "<unset>"))
      }
    }
  }

  if (is.null(cfg$comparisons) || length(cfg$comparisons) == 0) {
    problems <- c(problems, "No comparisons configured.")
  }

  problems
}

#' Fail early if required packages or inputs are missing.
run_pipeline_preflight <- function(cfg, log_file = NULL) {
  log_msg("Running pipeline preflight checks...", log_file = log_file)

  required_pkgs <- collect_required_packages(cfg)
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]

  optional_pkgs <- collect_optional_packages(cfg)
  missing_optional <- optional_pkgs[!vapply(optional_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_optional) > 0) {
    log_msg(
      "Optional packages missing (pipeline will use fallbacks where available):",
      paste(missing_optional, collapse = ", "),
      log_file = log_file
    )
  }

  input_problems <- validate_pipeline_inputs(cfg)

  if (length(missing_pkgs) > 0 || length(input_problems) > 0) {
    msg_parts <- character()
    if (length(missing_pkgs) > 0) {
      msg_parts <- c(
        msg_parts,
        paste0(
          "Missing required R packages: ", paste(missing_pkgs, collapse = ", "),
          "\nInstall (conda example):\n",
          "  conda install -c conda-forge -c bioconda r-yaml r-ggplot2 r-pheatmap r-dplyr r-tibble ",
          "r-ggrepel r-msigdbr r-stringr bioconductor-deseq2 bioconductor-edger bioconductor-limma ",
          "bioconductor-sva bioconductor-fgsea bioconductor-org.hs.eg.db bioconductor-biomart ",
          "bioconductor-complexheatmap\n",
          "Or in R:\n",
          "  install.packages(c('yaml','ggplot2','pheatmap','dplyr','tibble','ggrepel','msigdbr','stringr'))\n",
          "  if (!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager')\n",
          "  BiocManager::install(c('DESeq2','edgeR','limma','sva','fgsea','org.Hs.eg.db','biomaRt','ComplexHeatmap'))"
        )
      )
    }
    if (length(input_problems) > 0) {
      msg_parts <- c(
        msg_parts,
        paste0("Input / config problems:\n  - ", paste(input_problems, collapse = "\n  - "))
      )
    }
    stop(paste(msg_parts, collapse = "\n\n"))
  }

  log_msg(
    "Preflight OK — packages:", paste(required_pkgs, collapse = ", "),
    log_file = log_file
  )
  invisible(TRUE)
}
