#' Derive analysis-ready phenotype columns for configured comparisons.
derive_comparison_phenotypes <- function(metadata, cfg) {
  meta <- as.data.frame(metadata, stringsAsFactors = FALSE)
  ad_cfg <- cfg$phenotype_derivation$ad_status
  ar_cfg <- cfg$phenotype_derivation$ad_vs_resilient %||% list()

  meta$AD_comparison <- NA_character_

  # RADCO samples are non-AD controls in the cross-cohort AD comparison.
  meta$AD_comparison[meta$cohort == "RADCO"] <- ad_cfg$non_ad_label

  bu <- meta$cohort == "BUADRC"
  cdr <- as.numeric(as.character(meta$CDR))
  neuritic_plaques <- as.numeric(as.character(meta$Neuritic_plaques))
  braak <- as.numeric(as.character(meta$Braak))

  ad_idx <- bu &
    !is.na(cdr) & cdr >= ad_cfg$cdr_min &
    !is.na(neuritic_plaques) & neuritic_plaques >= ad_cfg$neuritic_plaques_min &
    !is.na(braak) & braak >= ad_cfg$braak_min
  meta$AD_comparison[ad_idx] <- ad_cfg$ad_label

  control_idx <- bu & !is.na(cdr) & cdr == ad_cfg$control_cdr
  meta$AD_comparison[control_idx] <- ad_cfg$non_ad_label

  meta <- derive_ad_vs_resilient_groups(meta, ad_idx, ad_cfg, ar_cfg, cdr, bu)

  meta
}

#' Assign AD vs Resilient comparison groups.
derive_ad_vs_resilient_groups <- function(meta, ad_idx, ad_cfg, ar_cfg, cdr, bu) {
  resilient_label <- ar_cfg$resilient_label %||% "Resilient"
  bu_cdr_max <- ar_cfg$bu_resilient_cdr_max %||% 2
  use_cdr_fallback <- isTRUE(ar_cfg$use_cdr_fallback_when_no_bu_resilient %||% TRUE)

  meta$AD_vs_Resilient_group <- NA_character_
  meta$AD_vs_Resilient_BU_rule <- NA_character_

  meta$AD_vs_Resilient_group[ad_idx] <- ad_cfg$ad_label

  radco_resilient_idx <- meta$RADCO_Endophenotype == resilient_label
  meta$AD_vs_Resilient_group[radco_resilient_idx] <- resilient_label

  bu_resilient_endo_n <- sum(bu & meta$RADCO_Endophenotype == resilient_label, na.rm = TRUE)

  if (bu_resilient_endo_n > 0) {
    bu_resilient_endo_idx <- bu & meta$RADCO_Endophenotype == resilient_label & !ad_idx
    meta$AD_vs_Resilient_group[bu_resilient_endo_idx] <- resilient_label
    meta$AD_vs_Resilient_BU_rule[bu_resilient_endo_idx] <- "endophenotype"
  } else if (use_cdr_fallback) {
    bu_resilient_cdr_idx <- bu & !is.na(cdr) & cdr < bu_cdr_max & !ad_idx
    meta$AD_vs_Resilient_group[bu_resilient_cdr_idx] <- resilient_label
    meta$AD_vs_Resilient_BU_rule[bu_resilient_cdr_idx] <- paste0("cdr_lt_", bu_cdr_max)
  }

  meta$AD_vs_Resilient_group[ad_idx] <- ad_cfg$ad_label
  meta
}

#' Return sample counts per contrast level for a comparison.
comparison_group_counts <- function(metadata, comparison) {
  test_var <- comparison$testing_variable
  num <- comparison$contrast$numerator
  den <- comparison$contrast$denominator

  meta <- metadata
  if (!is.null(comparison$cohort_filter)) {
    meta <- meta[meta$cohort == comparison$cohort_filter, , drop = FALSE]
  }

  groups <- meta[[test_var]]
  c(
    numerator = sum(groups == num, na.rm = TRUE),
    denominator = sum(groups == den, na.rm = TRUE),
    total_in_comparison = sum(groups %in% c(num, den), na.rm = TRUE)
  )
}

#' Decide whether a configured comparison should be run.
comparison_is_runnable <- function(metadata, comparison) {
  if (isFALSE(comparison$enabled)) {
    return(list(run = FALSE, reason = "Comparison disabled in config."))
  }

  counts <- comparison_group_counts(metadata, comparison)
  if (counts["numerator"] < 1 || counts["denominator"] < 1) {
    return(list(
      run = FALSE,
      reason = paste0(
        "Insufficient samples for contrast (",
        comparison$contrast$numerator, "=", counts["numerator"], ", ",
        comparison$contrast$denominator, "=", counts["denominator"], ")."
      )
    ))
  }

  list(run = TRUE, reason = NULL, counts = counts)
}

#' Sort configured comparisons by priority.
sort_comparisons <- function(comparisons) {
  if (is.null(comparisons)) {
    return(NULL)
  }
  ord <- order(vapply(comparisons, function(x) x$priority %||% 999, numeric(1)))
  comparisons[ord]
}

#' Merge global DE defaults with comparison-specific settings.
build_comparison_config <- function(cfg, comparison) {
  defaults <- cfg$differential_expression
  defaults$testing_variable <- NULL
  defaults$contrast <- NULL
  defaults$covariates <- NULL
  defaults$name <- NULL
  defaults$priority <- NULL
  defaults$enabled <- NULL
  defaults$cohort_filter <- NULL
  defaults$description <- NULL

  modifyList(defaults, comparison)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
