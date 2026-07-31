#' Sample- and gene-level QC summaries and plots.
run_quality_control <- function(counts, metadata, cfg, output_dir) {
  suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(pheatmap)
  })

  has_complex_heatmap <- requireNamespace("ComplexHeatmap", quietly = TRUE)

  qc_dir <- file.path(output_dir, "figures", "qc")
  qc_data_dir <- file.path(output_dir, "data", "qc")
  dir.create(qc_data_dir, recursive = TRUE, showWarnings = FALSE)

  # --- Library size and detected genes ---
  lib_size <- colSums(counts)
  detected <- colSums(counts > 0)

  sample_qc <- data.frame(
    sample_id = names(lib_size),
    library_size = as.numeric(lib_size),
    detected_genes = as.numeric(detected),
    metadata,
    stringsAsFactors = FALSE,
    row.names = names(lib_size)
  )
  utils::write.csv(sample_qc, file.path(qc_data_dir, "sample_qc_metrics.csv"))

  p_lib <- ggplot(sample_qc, aes(x = reorder(sample_id, library_size), y = library_size)) +
    geom_col(fill = "steelblue") +
    coord_flip() +
    labs(title = "Library size per sample", x = "Sample", y = "Total counts") +
    theme_bw()

  ggsave(file.path(qc_dir, "library_size.png"), p_lib, width = 8, height = max(4, nrow(sample_qc) * 0.25), dpi = 300)

  p_det <- ggplot(sample_qc, aes(x = reorder(sample_id, detected_genes), y = detected_genes)) +
    geom_col(fill = "darkorange") +
    coord_flip() +
    labs(title = "Detected genes per sample", x = "Sample", y = "Genes with count > 0") +
    theme_bw()

  ggsave(file.path(qc_dir, "detected_genes.png"), p_det, width = 8, height = max(4, nrow(sample_qc) * 0.25), dpi = 300)

  plot_covariate_sample_counts(metadata, cfg$quality_control$covariates, qc_dir, output_dir)

  # --- Sample correlation heatmap (VST) ---
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ 1
  )
  vst_mat <- assay(vst(dds, blind = TRUE))
  cor_mat <- cor(vst_mat)

  png(file.path(qc_dir, "sample_correlation_heatmap.png"), width = 900, height = 800, res = 120)
  pheatmap::pheatmap(
    cor_mat,
    main = "Sample correlation (VST expression)",
    border_color = NA
  )
  dev.off()

  # --- PCA ---
  pca_res <- compute_pca(counts, metadata)
  pca_plot_df <- cbind(metadata, pca_res$pca_coordinates)
  utils::write.csv(
    pca_plot_df,
    file.path(qc_data_dir, "pca_coordinates.csv")
  )

  covariates <- filter_varying_covariates(metadata, cfg$quality_control$covariates)

  for (covar in covariates) {
    pca_plot_df[[covar]] <- as.factor(pca_plot_df[[covar]])
    p <- ggplot(pca_plot_df, aes(x = PC1, y = PC2, color = .data[[covar]])) +
      geom_point(size = 3) +
      geom_text(aes(label = rownames(pca_plot_df)), vjust = 1.2, size = 2.5, show.legend = FALSE) +
      labs(
        title = paste("PCA colored by", covar),
        x = paste0("PC1 (", pca_res$var_explained[1], "%)"),
        y = paste0("PC2 (", pca_res$var_explained[2], "%)")
      ) +
      theme_bw()

    ggsave(
      file.path(qc_dir, paste0("pca_", covar, ".png")),
      plot = p,
      width = 10,
      height = 6,
      dpi = 300
    )
  }

  # --- Variance partition of PCs by covariates ---
  num_pcs <- min(cfg$quality_control$num_pcs, ncol(pca_res$pca_obj$x))
  r2_mat <- compute_pc_covariate_r2(pca_res$pca_obj, metadata, covariates, num_pcs)
  utils::write.csv(r2_mat, file.path(qc_data_dir, "pca_covariate_r2.csv"))

  if (has_complex_heatmap) {
    plot_variance_partition_heatmap(r2_mat, pca_res$var_explained, num_pcs, qc_dir)
  } else {
    png(file.path(qc_dir, "pca_covariate_r2_heatmap.png"), width = 1000, height = 700, res = 120)
    pheatmap::pheatmap(
      r2_mat,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      display_numbers = TRUE,
      number_format = "%.2f",
      main = "Covariate R² on principal components"
    )
    dev.off()
  }

  # --- Batch correction QC (visualization only; DE uses raw counts) ---
  if (exists("run_batch_correction_qc", mode = "function")) {
    run_batch_correction_qc(vst_mat, metadata, cfg, output_dir)
  }

  invisible(list(sample_qc = sample_qc, pca = pca_res, vst_mat = vst_mat))
}

#' Bar plots of sample counts per category for each QC covariate, split by cohort.
plot_covariate_sample_counts <- function(metadata, covariates, qc_dir, output_dir, cohort_var = "cohort") {
  covariates <- intersect(covariates, colnames(metadata))
  if (length(covariates) == 0) {
    return(invisible(NULL))
  }

  has_cohort <- cohort_var %in% colnames(metadata)

  count_dir <- file.path(qc_dir, "covariate_counts")
  dir.create(count_dir, recursive = TRUE, showWarnings = FALSE)
  covariate_data_dir <- file.path(output_dir, "data", "qc", "covariate_counts")
  dir.create(covariate_data_dir, recursive = TRUE, showWarnings = FALSE)

  summary_tables <- list()
  summary_by_cohort <- list()

  for (covar in covariates) {
    tab <- count_covariate_categories(metadata[[covar]], covar)
    summary_tables[[covar]] <- tab

    if (covar == cohort_var || !has_cohort) {
      n_cats <- nrow(tab)
      p <- ggplot2::ggplot(tab, ggplot2::aes(x = stats::reorder(.data$category, -.data$n_samples), y = .data$n_samples)) +
        ggplot2::geom_col(fill = "steelblue") +
        ggplot2::geom_text(ggplot2::aes(label = .data$n_samples), vjust = -0.3, size = 3.5) +
        ggplot2::labs(
          title = paste("Samples per category:", covar),
          x = covar,
          y = "Number of samples"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

      ggplot2::ggsave(
        file.path(count_dir, paste0("covariate_counts_", covar, ".png")),
        plot = p,
        width = max(6, min(14, n_cats * 0.55)),
        height = 5,
        dpi = 300
      )
      next
    }

    tab_by_cohort <- count_covariate_categories_by_cohort(metadata, covar, cohort_var)
    summary_by_cohort[[covar]] <- tab_by_cohort

    n_cats <- length(unique(tab_by_cohort$category))
    n_cohorts <- length(unique(tab_by_cohort$cohort))

    p <- ggplot2::ggplot(
      tab_by_cohort,
      ggplot2::aes(x = stats::reorder(.data$category, -.data$n_samples), y = .data$n_samples, fill = .data$cohort)
    ) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75) +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$n_samples),
        position = ggplot2::position_dodge(width = 0.8),
        vjust = -0.3,
        size = 3
      ) +
      ggplot2::scale_fill_brewer(palette = "Set2") +
      ggplot2::labs(
        title = paste("Samples per category:", covar, "by cohort"),
        x = covar,
        y = "Number of samples",
        fill = cohort_var
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    ggplot2::ggsave(
      file.path(count_dir, paste0("covariate_counts_", covar, ".png")),
      plot = p,
      width = max(8, min(16, n_cats * 0.65)),
      height = 5.5,
      dpi = 300
    )

    p_facet <- ggplot2::ggplot(tab_by_cohort, ggplot2::aes(x = stats::reorder(.data$category, -.data$n_samples), y = .data$n_samples)) +
      ggplot2::geom_col(fill = "steelblue") +
      ggplot2::geom_text(ggplot2::aes(label = .data$n_samples), vjust = -0.3, size = 3) +
      ggplot2::facet_wrap(stats::as.formula(paste("~", cohort_var)), scales = "free_x") +
      ggplot2::labs(
        title = paste("Samples per category:", covar, "by cohort"),
        x = covar,
        y = "Number of samples"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    ggplot2::ggsave(
      file.path(count_dir, paste0("covariate_counts_", covar, "_faceted.png")),
      plot = p_facet,
      width = max(8, min(16, n_cohorts * 4)),
      height = 5,
      dpi = 300
    )
  }

  summary_df <- do.call(rbind, summary_tables)
  rownames(summary_df) <- NULL
  utils::write.csv(summary_df, file.path(covariate_data_dir, "covariate_sample_counts.csv"), row.names = FALSE)

  if (length(summary_by_cohort) > 0) {
    summary_cohort_df <- do.call(rbind, summary_by_cohort)
    rownames(summary_cohort_df) <- NULL
    utils::write.csv(
      summary_cohort_df,
      file.path(covariate_data_dir, "covariate_sample_counts_by_cohort.csv"),
      row.names = FALSE
    )
  }

  invisible(list(overall = summary_df, by_cohort = summary_by_cohort))
}

#' Tabulate sample counts per category within each cohort.
count_covariate_categories_by_cohort <- function(metadata, covariate_name, cohort_var = "cohort") {
  labels <- format_covariate_labels(metadata[[covariate_name]])
  tab <- as.data.frame(table(
    cohort = metadata[[cohort_var]],
    category = labels
  ), stringsAsFactors = FALSE)
  colnames(tab)[3] <- "n_samples"
  tab <- tab[tab$n_samples > 0, , drop = FALSE]
  tab$covariate <- covariate_name
  tab <- tab[order(tab$cohort, -tab$n_samples, tab$category), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

#' Tabulate sample counts per category, labeling missing values explicitly.
count_covariate_categories <- function(values, covariate_name) {
  labels <- format_covariate_labels(values)

  tab <- as.data.frame(table(labels), stringsAsFactors = FALSE)
  colnames(tab) <- c("category", "n_samples")
  tab$covariate <- covariate_name
  tab <- tab[order(-tab$n_samples, tab$category), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

format_covariate_labels <- function(values) {
  if (is.numeric(values)) {
    labels <- ifelse(is.na(values), "(Missing)", as.character(values))
  } else {
    labels <- as.character(values)
    labels[is.na(labels) | labels == ""] <- "(Missing)"
  }
  labels
}

compute_pca <- function(counts, metadata) {
  suppressPackageStartupMessages(library(DESeq2))

  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ 1
  )
  vst_mat <- assay(vst(dds, blind = TRUE))
  pca_obj <- prcomp(t(vst_mat), scale. = FALSE)
  var_explained <- round(100 * summary(pca_obj)$importance["Proportion of Variance", ], 1)

  pca_coords <- as.data.frame(pca_obj$x[, 1:min(10, ncol(pca_obj$x)), drop = FALSE])
  colnames(pca_coords) <- paste0("PC", seq_len(ncol(pca_coords)))

  list(
    pca_obj = pca_obj,
    pca_coordinates = pca_coords,
    var_explained = var_explained
  )
}

compute_pc_covariate_r2 <- function(pca_obj, metadata, covariates, num_pcs) {
  r2_mat <- matrix(NA_real_, nrow = length(covariates), ncol = num_pcs)
  rownames(r2_mat) <- covariates
  colnames(r2_mat) <- paste0("PC", seq_len(num_pcs))

  for (j in seq_len(num_pcs)) {
    pc <- pca_obj$x[, j]
    for (i in seq_along(covariates)) {
      covar <- covariates[i]
      fit <- stats::lm(pc ~ metadata[[covar]])
      r2_mat[i, j] <- summary(fit)$r.squared
    }
  }

  r2_mat
}

plot_variance_partition_heatmap <- function(r2_mat, var_explained, num_pcs, qc_dir) {
  suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(grid)
  })

  ha_top <- HeatmapAnnotation(
    PC_variance = anno_barplot(var_explained[seq_len(num_pcs)])
  )

  png(
    file.path(qc_dir, "variance_partition_pca.png"),
    width = 1200,
    height = 800,
    res = 120
  )

  ht <- Heatmap(
    r2_mat,
    name = "R²",
    top_annotation = ha_top,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.text(sprintf("%.2f", r2_mat[i, j]), x, y, gp = gpar(fontsize = 9))
    }
  )
  draw(ht)
  dev.off()
}
