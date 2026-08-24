#!/usr/bin/env Rscript

# Phenotype / clinical-metadata heatmap (standalone tool)
#
# Usage (from this tool directory):
#   Rscript scripts/plot_phenotype_heatmap.R
#   Rscript scripts/plot_phenotype_heatmap.R --config config/config.yml
#   Rscript scripts/plot_phenotype_heatmap.R --legend-style both --missing-style hatch

`%||%` <- function(x, y) if (is.null(x)) y else x

DEFAULT_UNKNOWN_COLOR <- "#9E9E9E"

parse_cli <- function(args) {
  opts <- list(
    config = "config/config-RADCO-BU.yml",
    input = NULL,
    output = NULL,
    legend_style = NULL,
    missing_style = NULL,
    width = NULL,
    height = NULL,
    dpi = NULL
  )
  i <- 1
  while (i <= length(args)) {
    key <- args[i]
    if (key %in% c(
      "--config", "--input", "--output", "--legend-style", "--missing-style",
      "--width", "--height", "--dpi"
    )) {
      if (i == length(args)) stop("Missing value for ", key)
      val <- args[i + 1]
      field <- gsub("-", "_", sub("^--", "", key))
      if (field %in% c("width", "height", "dpi")) {
        opts[[field]] <- as.numeric(val)
      } else {
        opts[[field]] <- val
      }
      i <- i + 2
    } else if (key %in% c("-h", "--help")) {
      cat(
        "Usage: Rscript scripts/plot_phenotype_heatmap.R [options]\n",
        "\nOptions:\n",
        "  --config PATH       Tool config YAML (default: config/config.yml)\n",
        "  --input PATH        Override phenotype CSV path\n",
        "  --output PATH       Override output PNG path\n",
        "  --legend-style      discrete, continuous, or both\n",
        "  --missing-style     hatch or white\n",
        "  --width N           Figure width in inches\n",
        "  --height N          Figure height in inches\n",
        "  --dpi N             Resolution\n",
        sep = ""
      )
      quit(save = "no", status = 0)
    } else {
      stop("Unknown argument: ", key, ". Use --help for usage.")
    }
  }
  opts
}

resolve_tool_root <- function() {
  args0 <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args0, value = TRUE)
  if (length(file_arg) > 0) {
    script_dir <- dirname(sub("^--file=", "", file_arg))
    return(normalizePath(file.path(script_dir, ".."), mustWork = FALSE))
  }
  normalizePath(getwd(), mustWork = FALSE)
}

resolve_path <- function(path, base_dir) {
  if (is.null(path) || is.na(path) || path == "") return(NULL)
  if (grepl("^/", path) || grepl("^[A-Za-z]:", path)) {
    return(normalizePath(path, mustWork = FALSE))
  }
  normalizePath(file.path(base_dir, path), mustWork = FALSE)
}

load_tool_config <- function(config_path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package yaml is required. Install with: install.packages('yaml')")
  }
  if (!file.exists(config_path)) stop("Config not found: ", config_path)
  yaml::read_yaml(config_path)
}

as_named_character <- function(x) {
  if (is.null(x)) return(character())
  if (is.list(x)) {
    return(stats::setNames(as.character(unlist(x, use.names = FALSE)), names(x)))
  }
  as.character(x)
}

trait_row_map <- function(traits) {
  stats::setNames(
    vapply(traits, function(t) t$column, character(1)),
    vapply(traits, function(t) t$label, character(1))
  )
}

select_panel_traits <- function(traits, trait_labels) {
  if (is.null(trait_labels) || length(trait_labels) == 0) return(traits)
  labels <- as.character(unlist(trait_labels, use.names = FALSE))
  available <- vapply(traits, function(t) t$label, character(1))
  unknown <- setdiff(labels, available)
  if (length(unknown) > 0) {
    stop("Unknown panel trait label(s): ", paste(unknown, collapse = ", "))
  }
  traits[match(labels, available)]
}

build_color_lists <- function(cfg, traits) {
  cat_colors <- cfg$colors$categorical %||% list()
  cont_colors <- cfg$colors$continuous %||% list()
  unknown <- cfg$colors$unknown %||% DEFAULT_UNKNOWN_COLOR

  color_lists <- list()
  numeric_specs <- list()
  level_orders <- list()

  for (tr in traits) {
    label <- tr$label
    if (identical(tr$type, "spacer")) {
      # A blank row used only to align rows across panels; no color needed.
      next
    }
    if (identical(tr$type, "continuous")) {
      lim <- tr$limits %||% c(0, 1)
      cols <- cont_colors[[label]] %||% c("#F7F7F7", "#252525")
      cols <- as.character(unlist(cols, use.names = FALSE))
      numeric_specs[[label]] <- list(limits = as.numeric(lim), colors = cols)
      # discrete legend fallback: sample ramp at integer steps
      steps <- seq(lim[[1]], lim[[2]], by = 1)
      ramp_cols <- numeric_colors(steps, numeric_specs[[label]])
      color_lists[[label]] <- stats::setNames(ramp_cols, as.character(steps))
    } else {
      cmap <- as_named_character(cat_colors[[label]])
      if (length(cmap) == 0) {
        warning("No colors configured for categorical trait: ", label)
      }
      color_lists[[label]] <- cmap
      if (!is.null(tr$levels)) {
        level_orders[[label]] <- as.character(unlist(tr$levels, use.names = FALSE))
      }
    }
  }
  attr(color_lists, "unknown") <- unknown
  list(color_lists = color_lists, numeric_specs = numeric_specs, level_orders = level_orders)
}

# Order legend entries by a trait's configured `levels`, falling back to
# alphabetical order. Values present in the data but missing from the
# configured order are appended (sorted) rather than dropped.
order_levels <- function(present, configured_levels) {
  if (is.null(configured_levels) || length(configured_levels) == 0) return(sort(present))
  ordered <- configured_levels[configured_levels %in% present]
  extra <- sort(setdiff(present, configured_levels))
  c(ordered, extra)
}

derive_ad_status <- function(meta, ad_cfg) {
  if (is.null(ad_cfg) || isFALSE(ad_cfg$enabled)) return(meta)

  out_col <- ad_cfg$output_column %||% "AD_status"
  cohort_col <- ad_cfg$cohort_column %||% "cohort"
  apply_to <- ad_cfg$apply_to_cohort %||% "BUADRC"
  cdr_col <- ad_cfg$cdr_column %||% "CDR"
  np_col <- ad_cfg$neuritic_plaques_column %||% "Neuritic_plaques"
  braak_col <- ad_cfg$braak_column %||% "Braak"

  meta[[out_col]] <- NA_character_
  keep <- meta[[cohort_col]] == apply_to
  cdr <- as.numeric(as.character(meta[[cdr_col]]))
  neuritic_plaques <- as.numeric(as.character(meta[[np_col]]))
  braak <- as.numeric(as.character(meta[[braak_col]]))

  ad_idx <- keep &
    !is.na(cdr) & cdr >= (ad_cfg$cdr_min %||% 2) &
    !is.na(neuritic_plaques) & neuritic_plaques >= (ad_cfg$neuritic_plaques_min %||% 2) &
    !is.na(braak) & braak >= (ad_cfg$braak_min %||% 3)
  meta[[out_col]][ad_idx] <- ad_cfg$ad_label %||% "AD"

  control_idx <- keep & !is.na(cdr) & cdr == (ad_cfg$control_cdr %||% 0)
  meta[[out_col]][control_idx] <- ad_cfg$non_ad_label %||% "non_AD"

  default_label <- ad_cfg$default_label
  if (!is.null(default_label)) {
    remaining <- keep & is.na(meta[[out_col]])
    meta[[out_col]][remaining] <- default_label
  }
  meta
}

apply_data_transformations <- function(meta, transform_cfg) {
  if (is.null(transform_cfg)) return(meta)

  for (rule in transform_cfg$recode %||% list()) {
    col <- rule$column
    if (is.null(col) || !col %in% names(meta)) {
      stop("Recode transformation refers to missing column: ", col %||% "<unspecified>")
    }
    mapping <- as_named_character(rule$values)
    values <- as.character(meta[[col]])
    matched <- !is.na(values) & values %in% names(mapping)
    values[matched] <- unname(mapping[values[matched]])
    meta[[col]] <- values
  }

  for (rule in transform_cfg$exclude_rows %||% list()) {
    col <- rule$column
    if (is.null(col) || !col %in% names(meta)) {
      stop("Row exclusion refers to missing column: ", col %||% "<unspecified>")
    }
    excluded_values <- as.character(unlist(rule$values, use.names = FALSE))
    remove <- !is.na(meta[[col]]) & as.character(meta[[col]]) %in% excluded_values

    where <- rule$where
    if (!is.null(where)) {
      where_col <- where$column
      if (is.null(where_col) || !where_col %in% names(meta)) {
        stop("Row exclusion 'where' refers to missing column: ", where_col %||% "<unspecified>")
      }
      where_values <- as.character(unlist(where$values, use.names = FALSE))
      remove <- remove &
        !is.na(meta[[where_col]]) &
        as.character(meta[[where_col]]) %in% where_values
    }
    meta <- meta[!remove, , drop = FALSE]
  }
  rownames(meta) <- NULL
  meta
}

numeric_colors <- function(values, spec) {
  x <- suppressWarnings(as.numeric(values))
  scaled <- (x - spec$limits[1]) / diff(spec$limits)
  scaled <- pmax(0, pmin(1, scaled))
  ramp <- grDevices::colorRamp(spec$colors)
  rgb <- ramp(scaled)
  out <- rep(NA_character_, length(x))
  ok <- !is.na(scaled)
  if (any(ok)) {
    out[ok] <- grDevices::rgb(rgb[ok, 1], rgb[ok, 2], rgb[ok, 3], maxColorValue = 255)
  }
  out
}

build_long_panel <- function(meta, row_map, sample_id_col, cohort_label) {
  rows <- list()
  for (display_name in names(row_map)) {
    col_name <- row_map[[display_name]]
    if (!col_name %in% names(meta)) {
      vals <- rep(NA_character_, nrow(meta))
    } else {
      vals <- as.character(meta[[col_name]])
      vals[is.na(vals) | vals == ""] <- NA_character_
    }
    rows[[length(rows) + 1]] <- data.frame(
      cohort = cohort_label,
      trait = display_name,
      participant = meta[[sample_id_col]],
      value = vals,
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, rows)
  df$trait <- factor(df$trait, levels = rev(names(row_map)))
  df$participant <- factor(df$participant, levels = meta[[sample_id_col]])
  df
}

assign_fill_colors <- function(df, color_lists, numeric_specs, unknown = DEFAULT_UNKNOWN_COLOR) {
  df$fill <- NA_character_
  for (tr in unique(as.character(df$trait))) {
    idx <- which(as.character(df$trait) == tr)
    vals <- df$value[idx]
    fills <- rep(NA_character_, length(vals))
    if (tr %in% names(numeric_specs)) {
      non_missing <- !is.na(vals)
      fills[non_missing] <- numeric_colors(vals[non_missing], numeric_specs[[tr]])
      df$fill[idx] <- fills
      next
    }
    cmap <- color_lists[[tr]]
    known <- !is.na(vals) & vals %in% names(cmap)
    fills[known] <- unname(cmap[vals[known]])
    unknown_idx <- !is.na(vals) & !vals %in% names(cmap)
    fills[unknown_idx] <- unknown
    df$fill[idx] <- fills
  }
  df
}

plot_panel <- function(
  df,
  title,
  missing_style = "hatch",
  hatch_color = DEFAULT_UNKNOWN_COLOR,
  show_sample_ids = TRUE,
  spacer_traits = character()
) {
  participant_levels <- levels(df$participant)
  trait_levels <- levels(df$trait)
  df$x_index <- as.numeric(df$participant)
  df$y_index <- as.numeric(df$trait)
  x_breaks <- if (isTRUE(show_sample_ids)) seq_along(participant_levels) else NULL
  x_labels <- if (isTRUE(show_sample_ids)) participant_levels else NULL

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x_index, y = .data$y_index)) +
    ggplot2::geom_tile(
      ggplot2::aes(fill = .data$fill),
      color = "white",
      linewidth = 0.4,
      na.rm = FALSE
    ) +
    ggplot2::scale_fill_identity(na.value = "white") +
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      labels = x_labels,
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq_along(trait_levels),
      labels = trait_levels,
      expand = c(0, 0)
    ) +
    ggplot2::labs(
      title = title,
      x = NULL,
      y = NULL,
      caption = if (missing_style == "hatch") "/// = missing or not applicable" else NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14),
      axis.text.x = if (isTRUE(show_sample_ids)) {
        ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7)
      } else {
        ggplot2::element_blank()
      },
      axis.ticks.x = if (isTRUE(show_sample_ids)) {
        ggplot2::element_line()
      } else {
        ggplot2::element_blank()
      },
      axis.text.y = ggplot2::element_text(size = 10),
      plot.caption = ggplot2::element_text(
        color = "grey35",
        face = "italic",
        hjust = 0,
        size = 8
      ),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )

  if (missing_style == "hatch") {
    # Spacer rows are intentional blank alignment gaps, not missing data --
    # never hatch them even though their value is NA.
    missing_df <- df[is.na(df$value) & !as.character(df$trait) %in% spacer_traits, , drop = FALSE]
    if (nrow(missing_df) > 0) {
      hatch_a <- transform(
        missing_df,
        x_start = x_index - 0.42,
        x_end = x_index + 0.18,
        y_start = y_index - 0.38,
        y_end = y_index + 0.38
      )
      hatch_b <- transform(
        missing_df,
        x_start = x_index - 0.12,
        x_end = x_index + 0.42,
        y_start = y_index - 0.38,
        y_end = y_index + 0.30
      )
      hatch_df <- rbind(hatch_a, hatch_b)
      p <- p + ggplot2::geom_segment(
        data = hatch_df,
        ggplot2::aes(
          x = .data$x_start,
          xend = .data$x_end,
          y = .data$y_start,
          yend = .data$y_end
        ),
        color = hatch_color,
        linewidth = 0.35,
        lineend = "butt"
      )
    }
  }
  p
}

# A narrow bracket + rotated label per row group, meant to sit immediately
# left of a panel (via patchwork) so its rows line up with the panel's own
# trait rows. `trait_levels` must be the same `levels(df$trait)` used to
# build that panel, so row positions match exactly. Assumes the panel was
# drawn with show_sample_ids = FALSE (no reserved space for an x-axis-label
# row is added here).
build_row_group_sidebar <- function(trait_levels, row_groups, missing_style = "hatch") {
  n <- length(trait_levels)
  segs <- list()
  labels <- list()
  for (g in row_groups) {
    member_labels <- as.character(unlist(g$trait_labels, use.names = FALSE))
    idx <- match(member_labels, trait_levels)
    idx <- idx[!is.na(idx)]
    if (length(idx) == 0) next
    y_lo <- min(idx) - 0.4
    y_hi <- max(idx) + 0.4
    segs[[length(segs) + 1]] <- data.frame(x = c(1, 1, 1), xend = c(1, 1.3, 1.3), y = c(y_lo, y_lo, y_hi), yend = c(y_hi, y_lo, y_hi))
    labels[[length(labels) + 1]] <- data.frame(x = 0.85, y = (y_lo + y_hi) / 2, label = g$label)
  }
  seg_df <- if (length(segs) > 0) do.call(rbind, segs) else NULL
  label_df <- if (length(labels) > 0) do.call(rbind, labels) else NULL

  # Labels are horizontal (not rotated): a rotated label's height scales
  # with word length, so short (1-row) groups with long names like
  # "Amyloid" would overflow into a neighboring group's bracket.
  # Horizontal text only needs one line's worth of vertical room regardless
  # of word length, so adjacent single-row groups never collide.
  p <- ggplot2::ggplot() +
    ggplot2::coord_cartesian(xlim = c(-1.8, 1.6), ylim = c(0.5, n + 0.5), clip = "off") +
    ggplot2::labs(
      title = " ",
      caption = if (missing_style == "hatch") " " else NULL
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 14, hjust = 0.5),
      plot.caption = ggplot2::element_text(size = 8),
      plot.margin = ggplot2::margin(8, 2, 8, 8)
    )
  if (!is.null(seg_df)) {
    p <- p + ggplot2::geom_segment(
      data = seg_df,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      linewidth = 0.5,
      color = "grey30"
    )
  }
  if (!is.null(label_df)) {
    p <- p + ggplot2::geom_text(
      data = label_df,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      angle = 0,
      hjust = 1,
      vjust = 0.5,
      size = 3.2,
      fontface = "bold"
    )
  }
  p
}

build_discrete_legend <- function(plot_dfs, color_lists, unknown = DEFAULT_UNKNOWN_COLOR, level_orders = list()) {
  entries <- list()
  for (df in plot_dfs) {
    for (tr in unique(as.character(df$trait))) {
      present <- unique(df$value[!is.na(df$value) & as.character(df$trait) == tr])
      present <- order_levels(present, level_orders[[tr]])
      cmap <- color_lists[[tr]]
      if (is.null(cmap)) next
      for (nm in present) {
        col <- if (nm %in% names(cmap)) unname(cmap[nm]) else unknown
        entries[[length(entries) + 1]] <- data.frame(
          trait = tr,
          label = nm,
          color = col,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  leg <- do.call(rbind, entries)
  if (is.null(leg) || nrow(leg) == 0) return(NULL)
  leg <- unique(leg)

  trait_order <- unique(unlist(lapply(plot_dfs, function(d) levels(d$trait))))
  trait_order <- rev(trait_order)
  leg$trait <- factor(leg$trait, levels = trait_order)
  # Sort by trait only (order() is stable) so each trait's rows keep the
  # per-trait order built above instead of being re-alphabetized by label.
  leg <- leg[order(leg$trait), , drop = FALSE]
  leg$y <- rev(seq_len(nrow(leg)))

  ggplot2::ggplot(leg, ggplot2::aes(x = 1, y = .data$y)) +
    ggplot2::geom_tile(
      ggplot2::aes(fill = .data$color),
      width = 0.6,
      height = 0.85,
      color = "grey70"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = 1.55, label = paste0(.data$trait, ": ", .data$label)),
      hjust = 0,
      size = 2.6
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_cartesian(xlim = c(0.5, 8), ylim = c(0.5, nrow(leg) + 0.5)) +
    ggplot2::labs(title = "Legend") +
    ggplot2::theme_void(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 10, hjust = 0),
      plot.margin = ggplot2::margin(4, 4, 4, 4)
    )
}

build_continuous_legend <- function(
  plot_dfs,
  color_lists,
  numeric_specs,
  unknown = DEFAULT_UNKNOWN_COLOR,
  level_orders = list()
) {
  categorical <- list()
  gradients <- list()
  traits <- unique(unlist(lapply(plot_dfs, function(df) rev(levels(df$trait)))))

  for (tr in traits) {
    if (tr %in% names(numeric_specs)) {
      spec <- numeric_specs[[tr]]
      values <- seq(spec$limits[1], spec$limits[2], length.out = 100)
      gradients[[length(gradients) + 1]] <- data.frame(
        trait = tr,
        x = seq_len(100),
        fill = numeric_colors(values, spec),
        label = NA_character_,
        stringsAsFactors = FALSE
      )
    } else {
      present <- unique(unlist(lapply(plot_dfs, function(df) {
        df$value[as.character(df$trait) == tr & !is.na(df$value)]
      })))
      present <- order_levels(present, level_orders[[tr]])
      cmap <- color_lists[[tr]]
      if (length(present) == 0 || is.null(cmap)) next
      n <- length(present)
      categorical[[length(categorical) + 1]] <- data.frame(
        trait = tr,
        x = (seq_len(n) - 0.5) * 100 / n,
        fill = ifelse(present %in% names(cmap), unname(cmap[present]), unknown),
        label = present,
        stringsAsFactors = FALSE
      )
    }
  }

  grad <- if (length(gradients) > 0) do.call(rbind, gradients) else NULL
  cats <- if (length(categorical) > 0) do.call(rbind, categorical) else NULL
  all_traits <- unique(c(
    if (!is.null(cats)) cats$trait else character(),
    if (!is.null(grad)) grad$trait else character()
  ))
  if (!is.null(grad)) grad$trait <- factor(grad$trait, levels = traits)
  if (!is.null(cats)) cats$trait <- factor(cats$trait, levels = traits)

  # Swatches sit near the top of each facet, directly under its strip title;
  # value labels sit just below the swatch. This keeps each trait's title
  # close to its own legend instead of drifting toward the row below it.
  tile_y <- 1.45
  tile_height <- 0.55
  label_y <- 1.0
  cat_label_y <- 0.93

  p <- ggplot2::ggplot() +
    ggplot2::scale_fill_identity() +
    ggplot2::facet_wrap(~trait, nrow = 2, scales = "free_x") +
    ggplot2::coord_cartesian(xlim = c(0, 101), ylim = c(0.15, 1.85), clip = "off") +
    ggplot2::theme_void(base_size = 8) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold", size = 8),
      panel.spacing.x = grid::unit(8, "pt"),
      panel.spacing.y = grid::unit(16, "pt"),
      plot.margin = ggplot2::margin(2, 8, 8, 8)
    )

  if (!is.null(grad)) {
    p <- p +
      ggplot2::geom_tile(
        data = grad,
        ggplot2::aes(x = .data$x, y = tile_y, fill = .data$fill),
        width = 1.05,
        height = tile_height
      )
    ends <- do.call(rbind, lapply(names(numeric_specs), function(tr) {
      if (!tr %in% all_traits) return(NULL)
      lim <- numeric_specs[[tr]]$limits
      data.frame(
        trait = tr,
        x = c(1, 100),
        label = as.character(lim),
        hjust = c(0, 1)
      )
    }))
    if (!is.null(ends)) {
      ends$trait <- factor(ends$trait, levels = traits)
      p <- p + ggplot2::geom_text(
        data = ends,
        ggplot2::aes(
          x = .data$x,
          y = label_y,
          label = .data$label,
          hjust = .data$hjust
        ),
        size = 2.4
      )
    }
  }

  if (!is.null(cats)) {
    counts <- table(cats$trait)
    widths <- stats::setNames(100 / as.numeric(counts), names(counts))
    cats$tile_width <- as.numeric(widths[as.character(cats$trait)])
    p <- p +
      ggplot2::geom_tile(
        data = cats,
        ggplot2::aes(x = .data$x, y = tile_y, fill = .data$fill, width = .data$tile_width),
        height = tile_height,
        color = "white",
        linewidth = 0.3
      ) +
      ggplot2::geom_text(
        data = cats,
        ggplot2::aes(x = .data$x, y = cat_label_y, label = .data$label),
        size = 2.2,
        angle = 30,
        hjust = 1
      )
  }
  p
}

build_panel_data <- function(
  meta, panels_cfg, traits, sample_id_col, group_col, color_lists, numeric_specs, unknown,
  exclude_trait_labels = NULL, panel_trait_overrides = NULL
) {
  panel_data <- list()
  for (panel in panels_cfg) {
    has_filter <- !is.null(panel$filter_value)
    title <- panel$title %||% if (has_filter) panel$filter_value else "All samples"
    filt <- panel$filter_value
    if (has_filter) {
      if (is.null(group_col) || !nzchar(group_col) || !group_col %in% names(meta)) {
        stop("A valid input.group_column is required for panels with filter_value.")
      }
      sub <- meta[meta[[group_col]] == filt, , drop = FALSE]
    } else {
      sub <- meta
    }
    if (nrow(sub) == 0) {
      warning("No samples for panel '", title, "' (filter ", group_col, " == ", filt, "). Skipping.")
      next
    }
    sub <- sort_panel_meta(sub, panel$sort_by)
    # An output can fully replace a panel's trait row selection/order (by
    # panel title) instead of just subtracting rows -- used to regroup and
    # align rows across panels for a specific figure version.
    trait_labels_for_panel <- panel_trait_overrides[[title]] %||% panel$trait_labels
    panel_traits <- select_panel_traits(traits, trait_labels_for_panel)
    if (!is.null(exclude_trait_labels) && length(exclude_trait_labels) > 0) {
      panel_traits <- Filter(function(t) !t$label %in% exclude_trait_labels, panel_traits)
    }
    panel_row_map <- trait_row_map(panel_traits)
    df <- assign_fill_colors(
      build_long_panel(sub, panel_row_map, sample_id_col, title),
      color_lists,
      numeric_specs,
      unknown = unknown
    )
    panel_data[[length(panel_data) + 1]] <- list(df = df, title = title)
  }
  if (length(panel_data) == 0) stop("No panels could be plotted.")
  panel_data
}

arrange_and_save <- function(
  panels,
  legend,
  output_path,
  width,
  height,
  dpi,
  legend_position = "right"
) {
  has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
  has_cowplot <- requireNamespace("cowplot", quietly = TRUE)
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

  if (has_patchwork) {
    panel_row <- patchwork::wrap_plots(panels, nrow = 1)
    if (!is.null(legend)) {
      if (legend_position == "bottom") {
        combined <- patchwork::wrap_plots(panel_row, legend, ncol = 1, heights = c(3.5, 1.5))
      } else {
        combined <- patchwork::wrap_plots(panel_row, legend, nrow = 1, widths = c(4, 1.6))
      }
    } else {
      combined <- panel_row
    }
    ggplot2::ggsave(output_path, combined, width = width, height = height, dpi = dpi)
    return(invisible(output_path))
  }

  if (has_cowplot) {
    row <- cowplot::plot_grid(plotlist = panels, nrow = 1, rel_widths = rep(1, length(panels)))
    if (!is.null(legend)) {
      if (legend_position == "bottom") {
        final <- cowplot::plot_grid(row, legend, ncol = 1, rel_heights = c(3.5, 1.5))
      } else {
        final <- cowplot::plot_grid(row, legend, nrow = 1, rel_widths = c(4, 1.2))
      }
    } else {
      final <- row
    }
    ggplot2::ggsave(output_path, final, width = width, height = height, dpi = dpi)
    return(invisible(output_path))
  }

  n <- length(panels)
  grDevices::png(output_path, width = width, height = height, units = "in", res = dpi)
  if (n == 1) {
    print(panels[[1]])
  } else {
    graphics::layout(matrix(seq_len(n), nrow = 1))
    for (p in panels) print(p)
  }
  grDevices::dev.off()
  invisible(output_path)
}

missingness_count <- function(meta, cols) {
  cols <- cols[cols %in% names(meta)]
  if (length(cols) == 0) return(NULL)
  is_missing <- vapply(meta[cols], function(col) {
    vals <- as.character(col)
    is.na(vals) | vals == ""
  }, logical(nrow(meta)))
  if (is.null(dim(is_missing))) is_missing <- matrix(is_missing, ncol = 1)
  rowSums(is_missing)
}

# `sort_by` entries are either a plain column name, or a one-element list
# `missing_rank: [col, ...]` that sorts by how many of those columns are
# missing for that row (fewest missing first) — used to push samples with
# widespread missing data to the end of their group without breaking the
# earlier grouping keys.
sort_panel_meta <- function(meta, sort_by) {
  if (is.null(sort_by) || length(sort_by) == 0) return(meta)
  key_cols <- list()
  for (i in seq_along(sort_by)) {
    entry <- sort_by[[i]]
    if (is.list(entry)) {
      rank_cols <- as.character(unlist(entry$missing_rank, use.names = FALSE))
      key <- missingness_count(meta, rank_cols)
      if (!is.null(key)) key_cols[[paste0(".missing_rank_", i)]] <- key
    } else {
      col <- as.character(entry)
      if (col %in% names(meta)) key_cols[[col]] <- meta[[col]]
    }
  }
  if (length(key_cols) == 0) return(meta)
  ord <- do.call(order, key_cols)
  meta[ord, , drop = FALSE]
}

resolve_output_specs <- function(cfg, opts, root) {
  if (!is.null(cfg$outputs) && length(cfg$outputs) > 0) {
    specs <- lapply(cfg$outputs, function(o) {
      show <- o$show_sample_ids
      if (is.null(show)) show <- TRUE
      list(
        file = resolve_path(o$file, root),
        show_sample_ids = show,
        width = o$width %||% 14,
        height = o$height %||% 6.5,
        dpi = o$dpi %||% 300,
        exclude_rows = o$exclude_rows,
        exclude_traits = o$exclude_traits,
        panel_trait_labels = o$panel_trait_labels,
        panel_row_groups = o$panel_row_groups
      )
    })
  } else {
    show <- cfg$plot$show_sample_ids
    if (is.null(show)) show <- TRUE
    specs <- list(list(
      file = resolve_path(cfg$output$file, root),
      show_sample_ids = show,
      width = cfg$output$width %||% 14,
      height = cfg$output$height %||% 6.5,
      dpi = cfg$output$dpi %||% 300,
      exclude_rows = cfg$output$exclude_rows,
      exclude_traits = cfg$output$exclude_traits,
      panel_trait_labels = cfg$output$panel_trait_labels,
      panel_row_groups = cfg$output$panel_row_groups
    ))
  }
  if (!is.null(opts$output)) {
    specs <- list(specs[[1]])
    specs[[1]]$file <- resolve_path(opts$output, root)
  }
  if (!is.null(opts$width)) for (i in seq_along(specs)) specs[[i]]$width <- opts$width
  if (!is.null(opts$height)) for (i in seq_along(specs)) specs[[i]]$height <- opts$height
  if (!is.null(opts$dpi)) for (i in seq_along(specs)) specs[[i]]$dpi <- opts$dpi
  specs
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  root <- resolve_tool_root()
  config_path <- resolve_path(opts$config %||% "config/config.yml", root)
  cfg <- load_tool_config(config_path)

  input_path <- resolve_path(opts$input %||% cfg$input$phenotype_csv, root)
  output_specs <- resolve_output_specs(cfg, opts, root)
  legend_style <- opts$legend_style %||% cfg$plot$legend_style %||% "continuous"
  missing_style <- opts$missing_style %||% cfg$plot$missing_style %||% "hatch"

  if (!legend_style %in% c("discrete", "continuous", "both")) {
    stop("legend_style must be one of: discrete, continuous, both")
  }
  if (!missing_style %in% c("hatch", "white")) {
    stop("missing_style must be one of: hatch, white")
  }
  if (!file.exists(input_path)) stop("Input phenotype file not found: ", input_path)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package ggplot2 is required. Install with: install.packages('ggplot2')")
  }
  suppressPackageStartupMessages(library(ggplot2))

  sample_id_col <- cfg$input$sample_id_column
  group_col <- cfg$input$group_column
  traits <- cfg$traits
  if (is.null(traits) || length(traits) == 0) stop("No traits defined in config.")

  meta <- utils::read.csv(input_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (is.null(sample_id_col) || !nzchar(sample_id_col)) {
    sample_id_col <- ".sample_id"
    meta[[sample_id_col]] <- sprintf("sample_%03d", seq_len(nrow(meta)))
  } else if (!sample_id_col %in% names(meta)) {
    stop("Expected sample ID column '", sample_id_col, "' in ", input_path)
  }

  meta <- derive_ad_status(meta, cfg$derived_columns$ad_status)
  meta <- apply_data_transformations(meta, cfg$transformations)
  if (nrow(meta) == 0) stop("No samples remain after data transformations.")
  color_bundle <- build_color_lists(cfg, traits)
  color_lists <- color_bundle$color_lists
  numeric_specs <- color_bundle$numeric_specs
  level_orders <- color_bundle$level_orders
  unknown <- attr(color_lists, "unknown") %||% DEFAULT_UNKNOWN_COLOR
  hatch_color <- cfg$colors$hatch %||% DEFAULT_UNKNOWN_COLOR

  panels_cfg <- cfg$panels
  if (is.null(panels_cfg) || length(panels_cfg) == 0) {
    stop("No panels defined in config.")
  }
  spacer_traits <- vapply(traits, function(t) {
    if (identical(t$type, "spacer")) t$label else NA_character_
  }, character(1))
  spacer_traits <- spacer_traits[!is.na(spacer_traits)]

  build_panels_for <- function(meta_subset, exclude_trait_labels = NULL, panel_trait_overrides = NULL) {
    build_panel_data(
      meta_subset, panels_cfg, traits, sample_id_col, group_col,
      color_lists, numeric_specs, unknown,
      exclude_trait_labels = exclude_trait_labels,
      panel_trait_overrides = panel_trait_overrides
    )
  }
  default_panel_data <- build_panels_for(meta)

  for (spec in output_specs) {
    # An output can define its own `exclude_rows` (same schema as the global
    # transformations.exclude_rows) to drop samples, `exclude_traits` to
    # drop trait rows from every panel, and/or `panel_trait_labels` (keyed
    # by panel title) to fully replace a panel's row selection/order -- e.g.
    # a main-figure version that omits an "Other" group and regroups rows
    # to align across panels -- without affecting the other outputs from
    # the same config.
    needs_rebuild <- !is.null(spec$exclude_rows) || !is.null(spec$exclude_traits) ||
      !is.null(spec$panel_trait_labels)
    panel_data <- if (needs_rebuild) {
      meta_for_output <- if (!is.null(spec$exclude_rows)) {
        apply_data_transformations(meta, list(exclude_rows = spec$exclude_rows))
      } else {
        meta
      }
      build_panels_for(meta_for_output, spec$exclude_traits, spec$panel_trait_labels)
    } else {
      default_panel_data
    }
    plot_dfs <- lapply(panel_data, `[[`, "df")

    panels <- lapply(panel_data, function(pd) {
      plot_panel(pd$df, pd$title, missing_style, hatch_color, spec$show_sample_ids, spacer_traits)
    })

    # An output can define `panel_row_groups` (keyed by panel title) to draw
    # a bracket + label sidebar to the left of that panel, grouping its rows
    # by domain (e.g. Cognition/Tau/Amyloid). Requires patchwork to compose.
    if (!is.null(spec$panel_row_groups) && requireNamespace("patchwork", quietly = TRUE)) {
      panels <- Map(function(pd, panel_plot) {
        row_groups <- spec$panel_row_groups[[pd$title]]
        if (is.null(row_groups)) return(panel_plot)
        sidebar <- build_row_group_sidebar(levels(pd$df$trait), row_groups, missing_style)
        patchwork::wrap_plots(sidebar, panel_plot, nrow = 1, widths = c(0.9, 4))
      }, panel_data, panels)
    }

    styles <- if (legend_style == "both") c("discrete", "continuous") else legend_style
    for (style in styles) {
      style_output <- spec$file
      if (legend_style == "both") {
        ext <- tools::file_ext(spec$file)
        stem <- if (nzchar(ext)) {
          substr(spec$file, 1, nchar(spec$file) - nchar(ext) - 1)
        } else {
          spec$file
        }
        style_output <- paste0(stem, "_", style, if (nzchar(ext)) paste0(".", ext) else "")
      }

      if (style == "continuous") {
        legend <- build_continuous_legend(plot_dfs, color_lists, numeric_specs, unknown, level_orders)
        legend_position <- "bottom"
      } else {
        legend <- build_discrete_legend(plot_dfs, color_lists, unknown, level_orders)
        legend_position <- "right"
      }
      arrange_and_save(panels, legend, style_output, spec$width, spec$height, spec$dpi, legend_position)
      message("Wrote phenotype heatmap: ", style_output)
    }
  }
  invisible(output_specs[[1]]$file)
}

main()
