#' Batch-corrected PCA for QC visualization (does not modify DE counts).
run_batch_correction_qc <- function(vst_mat, metadata, cfg, output_dir) {
  bc_cfg <- cfg$quality_control$batch_correction
  if (is.null(bc_cfg) || !isTRUE(bc_cfg$enabled)) {
    return(invisible(NULL))
  }

  suppressPackageStartupMessages({
    library(ggplot2)
  })

  batch_var <- bc_cfg$batch_variable
  if (!batch_var %in% colnames(metadata)) {
    warning("Batch correction skipped: batch variable not found: ", batch_var)
    return(invisible(NULL))
  }

  common_samples <- intersect(colnames(vst_mat), rownames(metadata))
  vst_mat <- vst_mat[, common_samples, drop = FALSE]
  metadata <- metadata[common_samples, , drop = FALSE]

  preserve <- filter_varying_covariates(metadata, bc_cfg$preserve_covariates %||% character())
  if (length(preserve) > 0) {
    complete_idx <- stats::complete.cases(metadata[, preserve, drop = FALSE])
    if (!all(complete_idx)) {
      dropped <- rownames(metadata)[!complete_idx]
      warning(
        "Dropping samples with NA preserve covariates for batch correction: ",
        paste(dropped, collapse = ", ")
      )
      metadata <- metadata[complete_idx, , drop = FALSE]
      vst_mat <- vst_mat[, rownames(metadata), drop = FALSE]
    }
  }

  batch <- droplevels(factor(metadata[[batch_var]]))
  if (nlevels(batch) < 2) {
    warning("Batch correction skipped: batch variable has fewer than 2 levels.")
    return(invisible(NULL))
  }

  preserve <- filter_varying_covariates(metadata, bc_cfg$preserve_covariates %||% character())
  mod <- build_preserve_model_matrix(metadata, preserve)

  qc_dir <- file.path(output_dir, "figures", "qc", "batch_correction")
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

  pca_before <- prcomp(t(vst_mat), scale. = FALSE)
  plot_batch_pca(
    pca_before,
    metadata,
    title = "PCA before batch correction (VST)",
    file = file.path(qc_dir, "pca_before_correction.png"),
    color_vars = bc_cfg$color_by
  )

  methods <- bc_cfg$methods %||% c("limma")
  corrected_mats <- list()

  if ("limma" %in% methods) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      warning("limma not installed; skipping limma batch correction QC.")
    } else {
      corrected_mats$limma <- tryCatch(
        limma::removeBatchEffect(vst_mat, batch = batch, design = mod),
        error = function(e) {
          warning("limma removeBatchEffect failed: ", conditionMessage(e))
          NULL
        }
      )
    }
  }

  if ("combat" %in% methods) {
    if (!requireNamespace("sva", quietly = TRUE)) {
      warning("sva not installed; skipping ComBat batch correction QC. Install with BiocManager::install('sva').")
    } else {
      combat_mod <- mod
      corrected_mats$combat <- tryCatch(
        sva::ComBat(dat = as.matrix(vst_mat), batch = batch, mod = combat_mod),
        error = function(e) {
          warning(
            "ComBat with preserve covariates failed (likely batch-covariate confounding); ",
            "retrying with intercept-only model. Original error: ",
            conditionMessage(e)
          )
          intercept_mod <- matrix(1, nrow = ncol(vst_mat), ncol = 1)
          colnames(intercept_mod) <- "(Intercept)"
          sva::ComBat(dat = as.matrix(vst_mat), batch = batch, mod = intercept_mod)
        }
      )
    }
  }

  for (method_name in names(corrected_mats)) {
    pca_after <- prcomp(t(corrected_mats[[method_name]]), scale. = FALSE)
    plot_batch_pca(
      pca_after,
      metadata,
      title = paste0("PCA after ", method_name, " batch correction (VST)"),
      file = file.path(qc_dir, paste0("pca_after_", method_name, ".png")),
      color_vars = bc_cfg$color_by
    )

    plot_batch_pca_comparison(
      pca_before,
      pca_after,
      metadata,
      batch_var = batch_var,
      method_name = method_name,
      file = file.path(qc_dir, paste0("pca_before_after_", method_name, "_by_batch.png"))
    )
  }

  invisible(corrected_mats)
}

build_preserve_model_matrix <- function(metadata, preserve_covariates) {
  if (length(preserve_covariates) == 0) {
    return(matrix(1, nrow = nrow(metadata), ncol = 1, dimnames = list(rownames(metadata), "(Intercept)")))
  }

  model_df <- metadata
  for (cov in preserve_covariates) {
    if (!is.numeric(model_df[[cov]])) {
      model_df[[cov]] <- factor(model_df[[cov]])
    }
  }

  stats::model.matrix(
    stats::as.formula(paste("~", paste(preserve_covariates, collapse = " + "))),
    data = model_df
  )
}

plot_batch_pca <- function(pca_obj, metadata, title, file, color_vars) {
  var_explained <- round(100 * summary(pca_obj)$importance["Proportion of Variance", ], 1)
  pca_df <- data.frame(
    sample_id = rownames(metadata),
    PC1 = pca_obj$x[, 1],
    PC2 = pca_obj$x[, 2],
    metadata,
    stringsAsFactors = FALSE
  )

  color_vars <- intersect(color_vars, colnames(metadata))

  for (covar in color_vars) {
    pca_df[[covar]] <- as.factor(pca_df[[covar]])
    p <- ggplot2::ggplot(pca_df, ggplot2::aes(x = .data$PC1, y = .data$PC2, color = .data[[covar]])) +
      ggplot2::geom_point(size = 3) +
      ggplot2::geom_text(ggplot2::aes(label = .data$sample_id), vjust = 1.2, size = 2.5, show.legend = FALSE) +
      ggplot2::labs(
        title = paste(title, "-", covar),
        x = paste0("PC1 (", var_explained[1], "%)"),
        y = paste0("PC2 (", var_explained[2], "%)")
      ) +
      ggplot2::theme_bw()

    base_name <- sub("\\.png$", "", basename(file))
    ggplot2::ggsave(
      file.path(dirname(file), paste0(base_name, "_", covar, ".png")),
      plot = p,
      width = 10,
      height = 6,
      dpi = 300
    )
  }
}

plot_batch_pca_comparison <- function(pca_before, pca_after, metadata, batch_var, method_name, file) {
  var_before <- round(100 * summary(pca_before)$importance["Proportion of Variance", ], 1)
  var_after <- round(100 * summary(pca_after)$importance["Proportion of Variance", ], 1)

  plot_df <- rbind(
    data.frame(
      sample_id = rownames(metadata),
      PC1 = pca_before$x[, 1],
      PC2 = pca_before$x[, 2],
      stage = "Before",
      batch = metadata[[batch_var]],
      stringsAsFactors = FALSE
    ),
    data.frame(
      sample_id = rownames(metadata),
      PC1 = pca_after$x[, 1],
      PC2 = pca_after$x[, 2],
      stage = paste0("After (", method_name, ")"),
      batch = metadata[[batch_var]],
      stringsAsFactors = FALSE
    )
  )

  plot_df$batch <- as.factor(plot_df$batch)
  plot_df$stage <- factor(plot_df$stage, levels = unique(plot_df$stage))

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$PC1, y = .data$PC2, color = .data$batch)) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::facet_wrap(~ stage, scales = "free") +
    ggplot2::labs(
      title = paste("Batch effect on PCA:", method_name, "correction"),
      color = batch_var
    ) +
    ggplot2::theme_bw()

  ggplot2::ggsave(file, plot = p, width = 12, height = 5.5, dpi = 300)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
