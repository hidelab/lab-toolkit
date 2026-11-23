#!/usr/bin/env Rscript

# Bulk RNA-Seq end-to-end pipeline
# Usage:
#   Rscript scripts/run_pipeline.R
#   Rscript scripts/run_pipeline.R --config config/my_config.yml

parse_args <- function(args) {
  config_path <- "config/config.yml"
  if (length(args) >= 2 && args[1] == "--config") {
    config_path <- args[2]
  }
  config_path
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  config_arg <- parse_args(args)

  args0 <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args0, value = TRUE)
  if (length(file_arg) > 0) {
    script_dir <- dirname(sub("^--file=", "", file_arg))
    pipeline_root <- normalizePath(file.path(script_dir, ".."), mustWork = FALSE)
  } else {
    pipeline_root <- normalizePath(getwd(), mustWork = FALSE)
  }

  config_path <- if (grepl("^/", config_arg) || grepl("^[A-Za-z]:", config_arg)) {
    config_arg
  } else {
    file.path(pipeline_root, config_arg)
  }

  r_dir <- file.path(pipeline_root, "scripts", "R")
  source(file.path(r_dir, "utils.R"))
  source(file.path(r_dir, "01_load_data.R"))
  source(file.path(r_dir, "02_annotate_genes.R"))
  source(file.path(r_dir, "03_filter_genes.R"))
  source(file.path(r_dir, "04_quality_control.R"))
  source(file.path(r_dir, "05_differential_expression.R"))
  source(file.path(r_dir, "06_plot_de.R"))
  source(file.path(r_dir, "07_derive_comparisons.R"))
  source(file.path(r_dir, "08_batch_correction_qc.R"))
  source(file.path(r_dir, "09_gsea_enrichment.R"))

  cfg <- load_config(config_path, pipeline_root)
  output_dir <- cfg$project$output_dir
  ensure_output_dirs(output_dir)

  # Snapshot settings for this run (exact source YAML + resolved paths used in-memory).
  config_used_file <- file.path(output_dir, "logs", "config_used.yml")
  file.copy(config_path, config_used_file, overwrite = TRUE)
  config_resolved_file <- file.path(output_dir, "logs", "config_resolved.yml")
  yaml::write_yaml(cfg, config_resolved_file)

  log_file <- file.path(output_dir, "logs", paste0("pipeline_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))

  log_msg("Starting bulk RNA-Seq pipeline", log_file = log_file)
  log_msg("Project:", cfg$project$name, log_file = log_file)
  log_msg("Config:", config_path, log_file = log_file)
  log_msg("Saved config snapshot:", config_used_file, log_file = log_file)
  log_msg("Saved resolved config:", config_resolved_file, log_file = log_file)

  run_pipeline_preflight(cfg, log_file = log_file)

  gsea_summary <- data.frame(
    comparison = character(),
    collection = character(),
    status = character(),
    ranked_genes = integer(),
    pathways_tested = integer(),
    significant_pathways = integer(),
    stringsAsFactors = FALSE
  )

  gsea_pathway_sets <- NULL
  if (isTRUE(cfg$geneset_enrichment$enabled)) {
    log_msg("Loading MSigDB gene sets...", log_file = log_file)
    gsea_pathway_sets <- tryCatch(
      load_all_pathway_sets(cfg$geneset_enrichment),
      error = function(e) {
        log_msg("Failed to load gene sets:", conditionMessage(e), log_file = log_file)
        NULL
      }
    )
  }

  log_msg("Loading input data...", log_file = log_file)
  input <- load_input_data(cfg)
  counts <- input$counts
  metadata <- input$metadata

  if (!is.null(cfg$input$counts_dir)) {
    counts_matrix_stem <- paste0(
      "counts_matrix_",
      input$counts_tool %||% normalize_counts_tool(cfg$input$counts_tool),
      "_",
      input$counts_type %||% normalize_counts_type(cfg$input$counts_type),
      ".",
      input$counts_unit %||% normalize_counts_unit(cfg$input$counts_unit)
    )
  } else {
    counts_type <- cfg$input$counts_type %||% "exon"
    counts_matrix_stem <- paste0("counts_matrix_", normalize_counts_type(counts_type))
  }
  counts_matrix_file <- file.path(output_dir, "data", paste0(counts_matrix_stem, ".csv"))
  utils::write.csv(counts, counts_matrix_file)
  log_msg(
    "Wrote counts matrix (genes x samples):", counts_matrix_file,
    log_file = log_file
  )

  if (!is.null(cfg$input$counts_dir)) {
    log_msg(
      "Counts source:", cfg$input$counts_dir,
      "| tool:", input$counts_tool %||% normalize_counts_tool(cfg$input$counts_tool),
      "| type:", input$counts_type %||% normalize_counts_type(cfg$input$counts_type),
      "| unit:", input$counts_unit %||% normalize_counts_unit(cfg$input$counts_unit),
      if (!is.null(input$n_count_files)) {
        paste("| files:", input$n_count_files)
      } else {
        NULL
      },
      log_file = log_file
    )
  }

  if (!is.null(input$cohorts)) {
    log_msg(
      "Merged cohorts:", paste(input$cohorts, collapse = ", "),
      "| samples per cohort:", paste(names(input$n_samples_by_cohort), input$n_samples_by_cohort, sep = "=", collapse = ", "),
      log_file = log_file
    )
  }

  log_msg(
    "Loaded", nrow(counts), "genes x", ncol(counts), "samples",
    log_file = log_file
  )

  metadata <- derive_comparison_phenotypes(metadata, cfg)
  utils::write.csv(metadata, file.path(output_dir, "data", "sample_metadata_derived.csv"))

  log_msg("Applying gene annotation filters...", log_file = log_file)
  ann <- apply_gene_annotation(counts, cfg)
  counts <- ann$counts
  annotations <- ann$annotations

  if (isTRUE(cfg$filtering$protein_coding_only)) {
    log_msg("Protein-coding filter applied;", nrow(counts), "genes retained", log_file = log_file)
  }

  utils::write.csv(counts, file.path(output_dir, "data", "counts_after_biotype_filter.csv"))

  log_msg("Filtering low-expression genes...", log_file = log_file)
  filt <- filter_low_expression(counts, metadata, cfg)
  counts_filtered <- filt$counts
  utils::write.csv(filt$filter_stats, file.path(output_dir, "data", "gene_filter_stats.csv"), row.names = FALSE)
  utils::write.csv(counts_filtered, file.path(output_dir, "data", "counts_filtered.csv"))

  log_msg(
    "Retained", nrow(counts_filtered), "of", filt$filter_stats$value[1], "genes after expression filter",
    "(", filt$filter_info$mode,
    if (filt$filter_info$mode == "per_group") {
      paste0("; group=", filt$filter_info$group_variable, ": ", filt$filter_info$groups, ")")
    } else {
      ")"
    },
    log_file = log_file
  )

  box_cfg <- cfg$visualization$gene_boxplots %||% list()
  if (isTRUE(box_cfg$enabled) && !is.null(box_cfg$genes) && length(box_cfg$genes) > 0) {
    mapping_cfg <- box_cfg$mapping %||% list()
    report_methods <- mapping_cfg$report_methods %||% c("org.Hs.eg.db", "biomaRt")
    if (!is.null(annotations) && nrow(annotations) > 0 && !"gtf" %in% report_methods) {
      report_methods <- c("gtf", report_methods)
    }
    log_msg(
      "Building gene symbol mapping report for:",
      paste(box_cfg$genes, collapse = ", "),
      "| methods:", paste(report_methods, collapse = ", "),
      log_file = log_file
    )
    mapping_report <- tryCatch(
      build_gene_mapping_report(
        box_cfg$genes,
        rownames(counts_filtered),
        annotations,
        mapping_cfg = mapping_cfg,
        methods = report_methods
      ),
      error = function(e) {
        log_msg("Gene mapping report failed:", conditionMessage(e), log_file = log_file)
        NULL
      }
    )
    if (!is.null(mapping_report)) {
      mapping_dir <- write_gene_mapping_reports(mapping_report, output_dir)
      log_msg("Gene mapping reports written to:", mapping_dir, log_file = log_file)
    }
  }

  log_msg("Running quality control...", log_file = log_file)
  run_quality_control(counts_filtered, metadata, cfg, output_dir)

  comparisons <- sort_comparisons(cfg$comparisons)
  if (is.null(comparisons) || length(comparisons) == 0) {
    stop("No comparisons configured. Add a comparisons section to config.yml.")
  }

  comparison_summary <- data.frame(
    comparison = character(),
    status = character(),
    numerator_n = integer(),
    denominator_n = integer(),
    significant_genes = integer(),
    design_formula = character(),
    covariates_requested = character(),
    covariates_used = character(),
    covariates_removed = character(),
    stringsAsFactors = FALSE
  )

  empty_model_cols <- list(
    design_formula = NA_character_,
    covariates_requested = NA_character_,
    covariates_used = NA_character_,
    covariates_removed = NA_character_
  )

  de_results_by_comparison <- list()

  for (comparison in comparisons) {
    comp_name <- comparison$name
    log_msg("Evaluating comparison:", comp_name, log_file = log_file)

    runnable <- comparison_is_runnable(metadata, comparison)
    if (!runnable$run) {
      log_msg("Skipping", comp_name, "-", runnable$reason, log_file = log_file)
      comparison_summary <- rbind(
        comparison_summary,
        cbind(
          data.frame(
            comparison = comp_name,
            status = runnable$reason,
            numerator_n = NA_integer_,
            denominator_n = NA_integer_,
            significant_genes = NA_integer_,
            stringsAsFactors = FALSE
          ),
          as.data.frame(empty_model_cols, stringsAsFactors = FALSE)
        )
      )
      next
    }

    counts_n <- runnable$counts
    log_msg(
      "Running DE:", comp_name,
      "|", comparison$contrast$numerator, "=", counts_n["numerator"],
      ",", comparison$contrast$denominator, "=", counts_n["denominator"],
      log_file = log_file
    )

    de <- tryCatch(
      run_differential_expression(counts_filtered, metadata, cfg, annotations, comparison),
      error = function(e) {
        log_msg("DE failed for", comp_name, "-", conditionMessage(e), log_file = log_file)
        NULL
      }
    )

    if (is.null(de)) {
      comparison_summary <- rbind(
        comparison_summary,
        cbind(
          data.frame(
            comparison = comp_name,
            status = "failed",
            numerator_n = counts_n["numerator"],
            denominator_n = counts_n["denominator"],
            significant_genes = NA_integer_,
            stringsAsFactors = FALSE
          ),
          as.data.frame(empty_model_cols, stringsAsFactors = FALSE)
        )
      )
      next
    }

    de_data_dir <- file.path(output_dir, "data", "de", comp_name)
    dir.create(de_data_dir, recursive = TRUE, showWarnings = FALSE)

    de_file <- file.path(de_data_dir, paste0("DE_", comp_name, ".csv"))
    utils::write.csv(de$results, de_file)

    model_file <- file.path(de_data_dir, paste0("DE_", comp_name, "_model.txt"))
    writeLines(
      c(
        paste("Comparison:", comp_name),
        paste("Design:", de$design_formula),
        paste("Contrast:", paste(de$contrast, collapse = " ")),
        paste("Covariates requested:", paste(de$covariates_requested, collapse = ", ")),
        paste("Covariates used:", paste(de$covariates_used, collapse = ", ")),
        paste("Covariates removed:", paste(de$covariates_removed, collapse = ", ")),
        paste("Samples:", length(de$samples_used))
      ),
      model_file
    )

    fdr_cutoff <- cfg$differential_expression$fdr_cutoff %||% 0.1
    sig_n <- sum(de$results$padj < fdr_cutoff, na.rm = TRUE)
    log_msg(
      "DE complete:", comp_name, "-", sig_n, "genes at FDR <", fdr_cutoff,
      "| design:", de$design_formula,
      "| covariates used:", paste(de$covariates_used, collapse = ", "),
      log_file = log_file
    )

    plot_de_results(de$results, cfg, output_dir, cfg$project$name, comparison, annotations)

    tryCatch(
      plot_gene_boxplots(de, cfg, output_dir, comparison, annotations),
      error = function(e) {
        log_msg("Gene boxplots failed for", comp_name, "-", conditionMessage(e), log_file = log_file)
      }
    )

    de_results_by_comparison[[comp_name]] <- de$results

    if (isTRUE(cfg$geneset_enrichment$enabled) && !is.null(gsea_pathway_sets)) {
      for (collection_name in names(gsea_pathway_sets)) {
        log_msg("Running GSEA for", comp_name, "-", collection_name, log_file = log_file)
        gsea_res <- tryCatch(
          run_gsea_enrichment(
            de$results,
            comparison,
            cfg,
            output_dir,
            pathways = gsea_pathway_sets[[collection_name]],
            collection_name = collection_name
          ),
          error = function(e) {
            log_msg(
              "GSEA failed for", comp_name, "(", collection_name, ") -",
              conditionMessage(e),
              log_file = log_file
            )
            NULL
          }
        )

        if (is.null(gsea_res)) {
          gsea_summary <- rbind(
            gsea_summary,
            data.frame(
              comparison = comp_name,
              collection = collection_name,
              status = "failed",
              ranked_genes = NA_integer_,
              pathways_tested = NA_integer_,
              significant_pathways = NA_integer_,
              stringsAsFactors = FALSE
            )
          )
        } else {
          log_msg(
            "GSEA complete:", comp_name, "/", collection_name, "-",
            gsea_res$n_significant, "pathways at padj <",
            cfg$geneset_enrichment$padj_cutoff %||% 0.1,
            log_file = log_file
          )
          gsea_summary <- rbind(
            gsea_summary,
            data.frame(
              comparison = comp_name,
              collection = collection_name,
              status = "completed",
              ranked_genes = gsea_res$ranked_genes,
              pathways_tested = gsea_res$n_pathways_tested,
              significant_pathways = gsea_res$n_significant,
              stringsAsFactors = FALSE
            )
          )
        }
      }
    }

    comparison_summary <- rbind(
      comparison_summary,
      data.frame(
        comparison = comp_name,
        status = "completed",
        numerator_n = counts_n["numerator"],
        denominator_n = counts_n["denominator"],
        significant_genes = sig_n,
        design_formula = de$design_formula,
        covariates_requested = paste(de$covariates_requested, collapse = ", "),
        covariates_used = paste(de$covariates_used, collapse = ", "),
        covariates_removed = paste(de$covariates_removed, collapse = ", "),
        stringsAsFactors = FALSE
      )
    )
  }

  utils::write.csv(comparison_summary, file.path(output_dir, "data", "comparison_summary.csv"), row.names = FALSE)

  if (nrow(gsea_summary) > 0) {
    utils::write.csv(gsea_summary, file.path(output_dir, "data", "gsea_summary.csv"), row.names = FALSE)
  }

  if (isTRUE((cfg$visualization$selected_genes_summary %||% list())$enabled)) {
    log_msg(
      "Summarizing selected genes across", length(de_results_by_comparison), "comparisons...",
      log_file = log_file
    )
    tryCatch(
      {
        summary_out <- summarize_selected_genes_across_comparisons(
          de_results_by_comparison,
          cfg,
          annotations,
          output_dir
        )
        if (!is.null(summary_out)) {
          log_msg(
            "Selected-gene summary written:",
            summary_out$long_file, "|", summary_out$heatmap_file,
            log_file = log_file
          )
        }
      },
      error = function(e) {
        log_msg(
          "Selected-gene summary failed:", conditionMessage(e),
          log_file = log_file
        )
      }
    )
  }

  session_file <- file.path(output_dir, "logs", "sessionInfo.txt")
  writeLines(capture.output(sessionInfo()), session_file)

  log_msg("Pipeline finished. Outputs written to:", output_dir, log_file = log_file)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

if (sys.nframe() == 0) {
  main()
}
