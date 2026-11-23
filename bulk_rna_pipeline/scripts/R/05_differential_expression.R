#' DESeq2 differential expression analysis.
run_differential_expression <- function(counts, metadata, cfg, annotations = NULL, comparison = NULL) {
  suppressPackageStartupMessages({
    library(DESeq2)
    library(dplyr)
  })

  de_cfg <- if (!is.null(comparison)) {
    build_comparison_config(cfg, comparison)
  } else {
    cfg$differential_expression
  }

  test_var <- de_cfg$testing_variable
  num <- de_cfg$contrast$numerator
  den <- de_cfg$contrast$denominator
  covariates <- de_cfg$covariates

  if (!is.null(comparison$cohort_filter)) {
    keep <- metadata$cohort == comparison$cohort_filter
    metadata <- metadata[keep, , drop = FALSE]
    counts <- counts[, rownames(metadata), drop = FALSE]
  }

  required_cols <- unique(c(test_var, covariates))
  missing_cols <- setdiff(required_cols, colnames(metadata))
  if (length(missing_cols) > 0) {
    stop("Metadata is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  # Character first so NA / out-of-contrast levels can be dropped or recoded cleanly.
  group_vals <- as.character(metadata[[test_var]])
  in_contrast <- !is.na(group_vals) & group_vals %in% c(num, den)

  if (isTRUE(de_cfg$drop_na_groups)) {
    if (any(!in_contrast)) {
      dropped <- rownames(metadata)[!in_contrast]
      warning("Excluding samples outside contrast or with NA groups: ", paste(dropped, collapse = ", "))
      metadata <- metadata[in_contrast, , drop = FALSE]
      counts <- counts[, rownames(metadata), drop = FALSE]
      group_vals <- group_vals[in_contrast]
    }
    metadata[[test_var]] <- factor(group_vals, levels = c(den, num))
  } else {
    # Keep unlabeled / other-level samples in the fit as an explicit factor level
    # so they inform size factors and dispersions; contrast still uses num vs den.
    other_label <- de_cfg$other_group_label %||% "other"
    if (other_label %in% c(num, den)) {
      stop(
        "differential_expression.other_group_label ('", other_label,
        "') must differ from the contrast numerator and denominator."
      )
    }
    if (any(!in_contrast)) {
      recoded <- rownames(metadata)[!in_contrast]
      warning(
        "Recoding samples outside contrast or with NA groups to '", other_label,
        "' for design fit (excluded from contrast): ",
        paste(recoded, collapse = ", ")
      )
      group_vals[!in_contrast] <- other_label
    }
    level_order <- c(den, num)
    if (other_label %in% group_vals) {
      level_order <- c(level_order, other_label)
    }
    metadata[[test_var]] <- factor(group_vals, levels = level_order)
  }

  metadata <- droplevels_on_factors(metadata)

  if (nlevels(metadata[[test_var]]) < 2) {
    stop("testing_variable must have at least two levels after filtering.")
  }

  for (cov in covariates) {
    metadata[[cov]] <- prepare_design_covariate(metadata[[cov]])
  }
  metadata <- droplevels_on_factors(metadata)

  covariates <- filter_varying_covariates(metadata, covariates)
  covariates_requested <- covariates
  design_info <- build_full_rank_design(metadata, covariates, test_var)
  design_formula <- design_info$formula
  covariates_used <- design_info$covariates

  if (length(design_info$removed_covariates) > 0) {
    warning(
      "Removed collinear or single-level covariates from DE design: ",
      paste(design_info$removed_covariates, collapse = ", ")
    )
  }

  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = design_formula
  )

  dds <- DESeq(dds)
  res <- results(
    dds,
    contrast = c(test_var, num, den),
    independentFiltering = isTRUE(de_cfg$independent_filtering)
  )

  de_df <- as.data.frame(res)
  de_df <- de_df[order(de_df$pvalue, na.last = TRUE), , drop = FALSE]
  mapping_cfg <- cfg$visualization$gene_boxplots$mapping %||% list()
  de_df <- annotate_de_results(de_df, annotations, mapping_cfg = mapping_cfg)

  list(
    results = de_df,
    dds = dds,
    design = design_formula,
    design_formula = deparse1(design_formula),
    contrast = c(test_var, num, den),
    covariates_requested = covariates_requested,
    covariates_used = covariates_used,
    covariates_removed = design_info$removed_covariates,
    samples_used = rownames(metadata),
    comparison_name = comparison$name %||% cfg$project$name
  )
}

#' Coerce a metadata column for use in a DESeq2 design formula.
#' Numeric covariates (e.g. RIN, age) stay numeric; categoricals become factors.
prepare_design_covariate <- function(x) {
  if (is.numeric(x)) {
    return(x)
  }
  if (is.factor(x)) {
    return(x)
  }

  if (is.character(x) || is.logical(x)) {
    num_x <- suppressWarnings(as.numeric(x))
    non_na <- !is.na(x)
    if (any(non_na) && all(is.na(x) | !is.na(num_x))) {
      return(num_x)
    }
    return(as.factor(x))
  }

  as.factor(x)
}

#' Drop unused factor levels after sample subsetting.
droplevels_on_factors <- function(metadata) {
  for (col in colnames(metadata)) {
    if (is.factor(metadata[[col]])) {
      metadata[[col]] <- droplevels(metadata[[col]])
    }
  }
  metadata
}

#' Build a full-rank design formula by dropping collinear covariates.
build_full_rank_design <- function(metadata, covariates, test_var) {
  removed <- character(0)
  terms <- c(covariates, test_var)

  repeat {
    design_formula <- stats::as.formula(paste("~", paste(terms, collapse = " + ")))
    model_mat <- stats::model.matrix(design_formula, data = metadata)

    if (qr(model_mat)$rank == ncol(model_mat)) {
      return(list(
        formula = design_formula,
        covariates = setdiff(terms, test_var),
        removed_covariates = removed
      ))
    }

    if (length(covariates) == 0) {
      stop(
        "DESeq2 design matrix is not full rank even without covariates. ",
        "Check that the comparison groups are not perfectly confounded with batch or other variables."
      )
    }

    removed_cov <- covariates[length(covariates)]
    removed <- c(removed, removed_cov)
    covariates <- covariates[-length(covariates)]
    terms <- c(covariates, test_var)
  }
}

`%||%` <- function(x, y) if (is.null(x)) y else x
