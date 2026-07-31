#' Volcano and MA plots for DE results.
plot_de_results <- function(de_results, cfg, output_dir, project_name, comparison = NULL, annotations = NULL) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
  })

  has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
  comparison_name <- comparison$name %||% "analysis"
  de_dir <- file.path(output_dir, "figures", "de", comparison_name)
  dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)

  de_defaults <- cfg$differential_expression
  fdr_cutoff <- cfg$visualization$volcano$fdr_cutoff %||% de_defaults$fdr_cutoff %||% 0.1

  contrast_cfg <- if (!is.null(comparison)) comparison$contrast else de_defaults$contrast

  res_df <- de_results %>%
    tibble::rownames_to_column("feature_id") %>%
    filter(
      !is.na(.data$log2FoldChange),
      !is.na(.data$pvalue),
      !is.na(.data$padj)
    )

  if (!"gene" %in% colnames(res_df)) {
    res_df$gene <- res_df$feature_id
  }

  res_df$gene_symbol <- add_gene_symbol_column(res_df, annotations = annotations)

  res_df <- res_df %>%
    filter(!is.na(.data$gene_symbol), .data$gene_symbol != "") %>%
    mutate(
      gene_symbol = make.unique(.data$gene_symbol),
      negLogP = -log10(.data$pvalue),
      direction = dplyr::case_when(
        .data$padj < fdr_cutoff & .data$log2FoldChange > 0 ~ "Up",
        .data$padj < fdr_cutoff & .data$log2FoldChange < 0 ~ "Down",
        TRUE ~ "NS"
      )
    )

  n_sig <- sum(res_df$padj < fdr_cutoff, na.rm = TRUE)
  label_threshold <- if (n_sig < 40) fdr_cutoff else fdr_cutoff / 2
  label_df <- res_df %>% filter(.data$padj < label_threshold)

  x_lim <- c(
    -ceiling(max(abs(res_df$log2FoldChange), na.rm = TRUE)) - 0.5,
    ceiling(max(abs(res_df$log2FoldChange), na.rm = TRUE)) + 0.5
  )

  contrast_label <- paste(
    contrast_cfg$numerator,
    "vs",
    contrast_cfg$denominator
  )
  plot_title <- if (!is.null(comparison$description)) {
    comparison$description
  } else {
    paste(project_name, "-", contrast_label)
  }

  p_volcano <- ggplot(res_df, aes(x = .data$log2FoldChange, y = .data$negLogP, color = .data$direction)) +
    geom_point(size = 1.2, alpha = 0.8) +
    scale_color_manual(values = c("Up" = "red3", "Down" = "blue3", "NS" = "grey75")) +
    coord_cartesian(xlim = x_lim) +
    labs(
      title = plot_title,
      x = expression(log[2] ~ "fold change"),
      y = expression(-log[10] ~ "p-value")
    ) +
    theme_classic() +
    theme(legend.title = element_blank())

  ggsave(file.path(de_dir, "volcano_plot.png"), p_volcano, width = 8, height = 6, dpi = 300)

  if (has_ggrepel && nrow(label_df) > 0) {
    p_volcano_labeled <- p_volcano +
      ggrepel::geom_text_repel(
        data = label_df,
        aes(label = .data$gene_symbol),
        size = 3,
        max.overlaps = Inf,
        segment.color = "grey50"
      )
    ggsave(
      file.path(de_dir, "volcano_plot_labeled.png"),
      p_volcano_labeled,
      width = 8,
      height = 6,
      dpi = 300
    )
  } else if (nrow(label_df) > 0) {
    warning(
      "Package ggrepel not installed; labeled volcano plot skipped for ", comparison_name,
      ". Install with install.packages('ggrepel')."
    )
  }

  top_cfg <- cfg$visualization$volcano$top_genes %||% list()
  top_genes_df <- NULL
  top_subtitle <- NULL
  if (isTRUE(top_cfg$enabled)) {
    top_n <- top_cfg$n %||% 10
    fc_cutoff <- top_cfg$fold_change_cutoff %||% 1.5
    log2_fc_cutoff <- log2(fc_cutoff)

    top_genes_df <- label_df %>%
      filter(abs(.data$log2FoldChange) >= log2_fc_cutoff) %>%
      arrange(desc(abs(.data$log2FoldChange))) %>%
      dplyr::slice_head(n = top_n)

    if (nrow(top_genes_df) > 0) {
      top_subtitle <- paste0(
        "Top ", nrow(top_genes_df), " by |log2FC| among FDR-significant genes",
        " (padj < ", label_threshold, ", |FC| >= ", fc_cutoff, ")"
      )
      p_volcano_top <- p_volcano +
        labs(subtitle = top_subtitle)

      if (has_ggrepel) {
        p_volcano_top <- p_volcano_top +
          ggrepel::geom_text_repel(
            data = top_genes_df,
            aes(label = .data$gene_symbol),
            size = 3.5,
            max.overlaps = Inf,
            segment.color = "grey50"
          )
      } else {
        p_volcano_top <- p_volcano_top +
          geom_text(
            data = top_genes_df,
            aes(label = .data$gene_symbol),
            size = 3,
            vjust = -0.8
          )
      }

      ggsave(
        file.path(de_dir, "volcano_plot_top10.png"),
        p_volcano_top,
        width = 8,
        height = 6,
        dpi = 300
      )
    } else {
      warning(
        "No genes met top-gene criteria (padj < ", label_threshold,
        ", |FC| >= ", fc_cutoff, ") for ", comparison_name
      )
    }
  }

  if (isTRUE(cfg$visualization$ma_plot)) {
    p_ma <- ggplot(res_df, aes(x = log10(.data$baseMean + 1), y = .data$log2FoldChange, color = .data$direction)) +
      geom_point(size = 1, alpha = 0.7) +
      scale_color_manual(values = c("Up" = "red3", "Down" = "blue3", "NS" = "grey75")) +
      labs(
        title = paste(plot_title, "- MA plot"),
        x = expression(log[10] ~ "mean expression"),
        y = expression(log[2] ~ "fold change")
      ) +
      theme_classic() +
      theme(legend.title = element_blank())

    ggsave(file.path(de_dir, "ma_plot.png"), p_ma, width = 8, height = 6, dpi = 300)

    if (has_ggrepel && nrow(label_df) > 0) {
      p_ma_labeled <- p_ma +
        ggrepel::geom_text_repel(
          data = label_df,
          aes(label = .data$gene_symbol),
          size = 3,
          max.overlaps = Inf,
          segment.color = "grey50"
        )
      ggsave(
        file.path(de_dir, "ma_plot_labeled.png"),
        p_ma_labeled,
        width = 8,
        height = 6,
        dpi = 300
      )
    } else if (nrow(label_df) > 0) {
      warning(
        "Package ggrepel not installed; labeled MA plot skipped for ", comparison_name,
        ". Install with install.packages('ggrepel')."
      )
    }

    if (!is.null(top_genes_df) && nrow(top_genes_df) > 0) {
      p_ma_top <- p_ma +
        labs(subtitle = top_subtitle)

      if (has_ggrepel) {
        p_ma_top <- p_ma_top +
          ggrepel::geom_text_repel(
            data = top_genes_df,
            aes(label = .data$gene_symbol),
            size = 3.5,
            max.overlaps = Inf,
            segment.color = "grey50"
          )
      } else {
        p_ma_top <- p_ma_top +
          geom_text(
            data = top_genes_df,
            aes(label = .data$gene_symbol),
            size = 3,
            vjust = -0.8
          )
      }

      ggsave(
        file.path(de_dir, "ma_plot_top10.png"),
        p_ma_top,
        width = 8,
        height = 6,
        dpi = 300
      )
    }
  }

  invisible(res_df)
}

#' Boxplots of configured genes per comparison (VST expression by contrast group).
plot_gene_boxplots <- function(de, cfg, output_dir, comparison, annotations = NULL) {
  box_cfg <- cfg$visualization$gene_boxplots %||% list()
  if (!isTRUE(box_cfg$enabled)) {
    return(invisible(NULL))
  }

  gene_queries <- box_cfg$genes
  if (is.null(gene_queries) || length(gene_queries) == 0) {
    return(invisible(NULL))
  }

  suppressPackageStartupMessages({
    library(ggplot2)
    library(DESeq2)
    library(dplyr)
  })

  comparison_name <- comparison$name %||% "analysis"
  de_dir <- file.path(output_dir, "figures", "de", comparison_name, "gene_boxplots")
  dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)

  dds <- de$dds
  counts_rownames <- rownames(dds)
  mapping_cfg <- box_cfg$mapping %||% list()
  plot_source <- mapping_cfg$plot_source %||% "org.Hs.eg.db"
  feature_map <- resolve_gene_features(
    gene_queries,
    counts_rownames,
    annotations,
    method = plot_source,
    mapping_cfg = mapping_cfg
  )
  if (length(feature_map) == 0) {
    warning("No configured genes could be mapped for comparison: ", comparison_name)
    return(invisible(NULL))
  }

  vst_mat <- assay(vst(dds, blind = TRUE))
  meta <- as.data.frame(SummarizedExperiment::colData(dds), stringsAsFactors = FALSE)
  test_var <- de$contrast[[1]]
  num <- de$contrast[[2]]
  den <- de$contrast[[3]]
  group_levels <- c(den, num)

  plot_rows <- list()
  for (query in names(feature_map)) {
    feature_id <- feature_map[[query]]
    label <- if (!is.null(annotations) && feature_id %in% rownames(annotations)) {
      gene_name <- annotations[feature_id, "gene_name", drop = TRUE]
      if (!is.na(gene_name) && gene_name != "") gene_name else query
    } else {
      query
    }

    expr <- as.numeric(vst_mat[feature_id, , drop = TRUE])
    names(expr) <- colnames(vst_mat)
    plot_df <- data.frame(
      sample_id = names(expr),
      expression = expr,
      group = meta[[test_var]][match(names(expr), rownames(meta))],
      gene = label,
      feature_id = feature_id,
      stringsAsFactors = FALSE
    )
    plot_df$group <- factor(plot_df$group, levels = group_levels)

    contrast_label <- paste(num, "vs", den)
    p <- ggplot(plot_df, aes(x = .data$group, y = .data$expression, fill = .data$group)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.75) +
      geom_jitter(width = 0.12, size = 1.8, alpha = 0.8) +
      scale_fill_brewer(palette = "Set2") +
      labs(
        title = paste0(label, " (", feature_id, ")"),
        subtitle = contrast_label,
        x = NULL,
        y = "VST expression"
      ) +
      theme_classic() +
      theme(legend.position = "none")

    safe_name <- gsub("[^A-Za-z0-9._-]+", "_", label)
    ggsave(
      file.path(de_dir, paste0(safe_name, "_boxplot.png")),
      p,
      width = 5,
      height = 5,
      dpi = 300
    )
    plot_rows[[length(plot_rows) + 1]] <- plot_df
  }

  combined_df <- dplyr::bind_rows(plot_rows)
  combined_df$gene <- factor(combined_df$gene, levels = unique(combined_df$gene))

  p_all <- ggplot(combined_df, aes(x = .data$group, y = .data$expression, fill = .data$group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75) +
    geom_jitter(width = 0.12, size = 1.2, alpha = 0.7) +
    facet_wrap(~ .data$gene, scales = "free_y") +
    scale_fill_brewer(palette = "Set2") +
    labs(
      title = paste(comparison$description %||% comparison_name, "- gene expression"),
      subtitle = paste(num, "vs", den),
      x = NULL,
      y = "VST expression"
    ) +
    theme_classic() +
    theme(legend.position = "none")

  ggsave(
    file.path(de_dir, "all_genes_boxplot.png"),
    p_all,
    width = max(5, length(feature_map) * 3),
    height = 5,
    dpi = 300
  )

  invisible(combined_df)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
