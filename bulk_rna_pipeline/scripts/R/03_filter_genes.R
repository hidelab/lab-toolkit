#' Low-expression filtering with edgeR::filterByExpr.
filter_low_expression <- function(counts, metadata, cfg) {
  suppressPackageStartupMessages(library(edgeR))

  min_count <- cfg$filtering$min_count %||% 10
  min_prop <- cfg$filtering$min_prop %||% 0.5
  per_group <- isTRUE(cfg$filtering$per_group %||% TRUE)
  group_var <- cfg$filtering$group_variable %||% "cohort"

  dge <- DGEList(counts = counts)
  filter_info <- list(
    mode = "global",
    group_variable = NA_character_,
    groups = NA_character_
  )

  if (per_group && !is.null(group_var) && group_var %in% colnames(metadata)) {
    group_labels <- metadata[[group_var]]
    valid_samples <- !is.na(group_labels) & as.character(group_labels) != ""

    if (any(!valid_samples)) {
      warning(
        "Excluding ", sum(!valid_samples), " sample(s) with missing ",
        group_var, " from per-group filterByExpr sizing: ",
        paste(rownames(metadata)[!valid_samples], collapse = ", ")
      )
    }

    group_factor <- droplevels(factor(group_labels[valid_samples]))

    if (nlevels(group_factor) >= 2) {
      dge_for_filter <- dge[, valid_samples, keep.lib.sizes = FALSE]
      keep <- filterByExpr(
        dge_for_filter,
        group = group_factor,
        min.count = min_count,
        min.prop = min_prop
      )
      filter_info$mode <- "per_group"
      filter_info$group_variable <- group_var
      filter_info$groups <- paste(
        paste0(names(table(group_factor)), "=", table(group_factor)),
        collapse = ", "
      )
    } else {
      warning(
        "Per-group filtering requested but ", group_var, " has fewer than 2 levels; ",
        "falling back to global filterByExpr."
      )
      keep <- filterByExpr(dge, min.count = min_count, min.prop = min_prop)
    }
  } else {
    if (per_group) {
      warning(
        "Per-group filtering requested but group variable '", group_var,
        "' was not found in metadata; using global filterByExpr."
      )
    }
    keep <- filterByExpr(dge, min.count = min_count, min.prop = min_prop)
  }

  filtered <- counts[keep, , drop = FALSE]

  stats <- data.frame(
    metric = c(
      "genes_before",
      "genes_after",
      "genes_removed",
      "samples",
      "filtering_mode",
      "group_variable",
      "groups",
      "min_count",
      "min_prop"
    ),
    value = c(
      nrow(counts),
      nrow(filtered),
      nrow(counts) - nrow(filtered),
      ncol(counts),
      filter_info$mode,
      filter_info$group_variable,
      filter_info$groups,
      min_count,
      min_prop
    ),
    stringsAsFactors = FALSE
  )

  list(counts = filtered, filter_stats = stats, filter_info = filter_info)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
