#' MSigDB collection presets for msigdbr.
MSIGDB_COLLECTION_PRESETS <- list(
  hallmark = list(collection = "H"),
  c2_cp = list(collection = "C2", subcollection = "CP"),
  c2_all = list(collection = "C2"),
  c5_bp = list(collection = "C5", subcollection = "GO:BP"),
  c5_mf = list(collection = "C5", subcollection = "GO:MF"),
  c5_cc = list(collection = "C5", subcollection = "GO:CC"),
  c6_oncogenic = list(collection = "C6"),
  c7_immunologic = list(collection = "C7"),
  all = list(collection = NULL, subcollection = NULL)
)

#' Load all configured pathway sets once for reuse across comparisons.
load_all_pathway_sets <- function(gsea_cfg) {
  source <- gsea_cfg$source %||% "msigdbr"
  collections <- gsea_cfg$collections %||% c("hallmark")

  pathway_sets <- list()
  for (collection_name in collections) {
    pathway_sets[[collection_name]] <- load_pathway_set(gsea_cfg, collection_name, source)
  }

  pathway_sets
}

#' Load one pathway set from msigdbr or a GMT file.
load_pathway_set <- function(gsea_cfg, collection_name, source = gsea_cfg$source %||% "msigdbr") {
  if (source == "gmt") {
    gmt_file <- gsea_cfg$gmt_file
    if (is.null(gmt_file) || !file.exists(gmt_file)) {
      stop("GMT source selected but gmt_file not found: ", gmt_file)
    }
    return(fgsea::gmtPathways(gmt_file))
  }

  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package msigdbr is required. Install with install.packages('msigdbr').")
  }

  organism <- gsea_cfg$organism %||% "Homo sapiens"
  preset <- resolve_msigdb_preset(gsea_cfg, collection_name)

  if (is.null(preset$collection)) {
    message("Loading all MSigDB gene sets for ", organism, " (this may take a while)...")
    m_df <- msigdbr::msigdbr(species = organism)
  } else if (is.null(preset$subcollection)) {
    m_df <- msigdbr::msigdbr(species = organism, collection = preset$collection)
  } else {
    m_df <- msigdbr::msigdbr(
      species = organism,
      collection = preset$collection,
      subcollection = preset$subcollection
    )
  }

  if (nrow(m_df) == 0) {
    stop("No gene sets returned for collection '", collection_name, "'.")
  }

  pathways <- split(m_df$ncbi_gene, m_df$gs_name)
  pathways <- lapply(pathways, function(genes) {
    unique(as.character(stats::na.omit(genes)))
  })

  message(
    "Loaded ", length(pathways), " gene sets for '", collection_name,
    "' (", organism, ")"
  )

  pathways
}

resolve_msigdb_preset <- function(gsea_cfg, collection_name) {
  if (!is.null(gsea_cfg$msigdb_collection)) {
    return(list(
      collection = gsea_cfg$msigdb_collection,
      subcollection = gsea_cfg$msigdb_subcollection %||% NULL
    ))
  }

  if (!collection_name %in% names(MSIGDB_COLLECTION_PRESETS)) {
    stop(
      "Unknown collection '", collection_name, "'. ",
      "Choose from: ", paste(names(MSIGDB_COLLECTION_PRESETS), collapse = ", ")
    )
  }

  MSIGDB_COLLECTION_PRESETS[[collection_name]]
}

#' Run fgsea-based gene set enrichment for a DE comparison.
run_gsea_enrichment <- function(
  de_results,
  comparison,
  cfg,
  output_dir,
  pathways,
  collection_name = "default"
) {
  gsea_cfg <- cfg$geneset_enrichment
  if (is.null(gsea_cfg) || !isTRUE(gsea_cfg$enabled)) {
    return(invisible(NULL))
  }

  suppressPackageStartupMessages({
    library(fgsea)
    library(ggplot2)
    library(dplyr)
  })

  comp_name <- comparison$name
  gsea_dir <- file.path(output_dir, "figures", "gsea", comp_name, collection_name)
  data_dir <- file.path(output_dir, "data", "gsea", collection_name)
  dir.create(gsea_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

  ranked_genes <- build_ranked_gene_list(de_results, gsea_cfg)
  if (length(ranked_genes) < 100) {
    warning(
      "GSEA skipped for ", comp_name, " (", collection_name,
      "): fewer than 100 ranked genes after ID mapping."
    )
    return(invisible(NULL))
  }

  fgsea_res <- fgsea::fgsea(
    pathways = pathways,
    stats = ranked_genes,
    minSize = gsea_cfg$min_size %||% 10,
    maxSize = gsea_cfg$max_size %||% 500
  )

  fgsea_res <- as.data.frame(fgsea_res)
  if ("leadingEdge" %in% colnames(fgsea_res)) {
    fgsea_res$leadingEdge <- vapply(
      fgsea_res$leadingEdge,
      function(x) paste(x, collapse = ";"),
      character(1)
    )
  }
  if (nrow(fgsea_res) > 0) {
    fgsea_res <- fgsea_res[order(fgsea_res$padj, -abs(fgsea_res$NES)), , drop = FALSE]
  }

  num_group <- comparison$contrast$numerator
  den_group <- comparison$contrast$denominator
  fgsea_res$enriched_in <- ifelse(fgsea_res$NES > 0, num_group, den_group)
  fgsea_res$collection <- collection_name

  file_stub <- paste0("GSEA_", comp_name)
  utils::write.csv(
    fgsea_res,
    file.path(data_dir, paste0(file_stub, ".csv")),
    row.names = FALSE
  )

  padj_cutoff <- gsea_cfg$padj_cutoff %||% 0.1
  sig_pathways <- fgsea_res[!is.na(fgsea_res$padj) & fgsea_res$padj < padj_cutoff, , drop = FALSE]

  utils::write.csv(
    sig_pathways,
    file.path(data_dir, paste0(file_stub, "_significant.csv")),
    row.names = FALSE
  )

  if (nrow(sig_pathways) > 0) {
    plot_gsea_results(sig_pathways, comparison, gsea_cfg, gsea_dir, collection_name)
  }

  list(
    comparison = comp_name,
    collection = collection_name,
    n_pathways_tested = nrow(fgsea_res),
    n_significant = nrow(sig_pathways),
    ranked_genes = length(ranked_genes)
  )
}

#' Build a ranked Entrez/NCBI gene list from DESeq2 results.
build_ranked_gene_list <- function(de_results, gsea_cfg) {
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Package org.Hs.eg.db is required for GSEA. Install with BiocManager::install('org.Hs.eg.db').")
  }

  stat_col <- gsea_cfg$ranking_stat %||% "log2FoldChange"
  if (!stat_col %in% colnames(de_results)) {
    stop("Ranking statistic not found in DE results: ", stat_col)
  }

  de_df <- de_results[!is.na(de_results[[stat_col]]), , drop = FALSE]
  gene_ids <- rownames(de_df)

  entrez_ids <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = gene_ids,
    column = "ENTREZID",
    keytype = "ENSEMBL",
    multiVals = "first"
  )

  gene_list <- de_df[[stat_col]]
  names(gene_list) <- as.character(unname(entrez_ids))
  gene_list <- gene_list[!is.na(names(gene_list)) & names(gene_list) != ""]
  gene_list <- gene_list[!duplicated(names(gene_list))]
  sort(gene_list, decreasing = TRUE)
}

#' Plot top enriched pathways (bar and bubble).
plot_gsea_results <- function(pathways, comparison, gsea_cfg, gsea_dir, collection_name = "") {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(stringr)
  })

  top_n <- gsea_cfg$top_n_pathways %||% 20
  num_group <- comparison$contrast$numerator
  den_group <- comparison$contrast$denominator
  plot_title <- comparison$description %||% paste(num_group, "vs", den_group)
  if (nzchar(collection_name)) {
    plot_title <- paste0(plot_title, " [", collection_name, "]")
  }

  top_num <- pathways %>%
    dplyr::filter(.data$enriched_in == num_group) %>%
    dplyr::arrange(dplyr::desc(.data$NES)) %>%
    dplyr::slice_head(n = top_n)

  top_den <- pathways %>%
    dplyr::filter(.data$enriched_in == den_group) %>%
    dplyr::arrange(.data$NES) %>%
    dplyr::slice_head(n = top_n)

  top_pathways <- dplyr::bind_rows(top_num, top_den)
  if (nrow(top_pathways) == 0) {
    return(invisible(NULL))
  }

  top_pathways$pathway_label <- clean_pathway_label(top_pathways$pathway)
  top_pathways$pathway_label <- stringr::str_wrap(top_pathways$pathway_label, width = 40)
  top_pathways$enriched_in <- factor(top_pathways$enriched_in, levels = c(num_group, den_group))

  p_bar <- ggplot2::ggplot(
    top_pathways,
    ggplot2::aes(
      x = stats::reorder(.data$pathway_label, .data$NES),
      y = .data$NES,
      fill = .data$NES
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(~ enriched_in, scales = "free") +
    ggplot2::scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick") +
    ggplot2::labs(
      title = paste("GSEA:", plot_title),
      x = NULL,
      y = "Normalized Enrichment Score (NES)"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

  ggplot2::ggsave(
    file.path(gsea_dir, "gsea_barplot.png"),
    plot = p_bar,
    width = 12,
    height = max(6, nrow(top_pathways) * 0.25),
    dpi = 300
  )

  top_pathways$neg_log10_padj <- -log10(pmax(top_pathways$padj, .Machine$double.xmin))

  p_dot <- ggplot2::ggplot(
    top_pathways,
    ggplot2::aes(
      x = stats::reorder(.data$pathway_label, .data$NES),
      y = .data$NES,
      size = .data$neg_log10_padj,
      color = .data$NES
    )
  ) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(~ enriched_in, scales = "free") +
    ggplot2::scale_color_gradient2(low = "steelblue", mid = "white", high = "firebrick") +
    ggplot2::labs(
      title = paste("GSEA:", plot_title),
      x = NULL,
      y = "Normalized Enrichment Score (NES)",
      size = expression(-log[10] ~ "adj p-value")
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_text(size = 10)
    )

  ggplot2::ggsave(
    file.path(gsea_dir, "gsea_dotplot.png"),
    plot = p_dot,
    width = 12,
    height = max(7, nrow(top_pathways) * 0.3),
    dpi = 300
  )

  invisible(top_pathways)
}

clean_pathway_label <- function(pathway_names) {
  label <- gsub("^HALLMARK_", "", pathway_names)
  label <- gsub("^[^_]+_", "", label)
  label <- gsub("_", " ", label)
  label <- tools::toTitleCase(tolower(label))
  label <- gsub("\\bDna\\b", "DNA", label)
  label <- gsub("\\bRna\\b", "RNA", label)
  label
}

`%||%` <- function(x, y) if (is.null(x)) y else x
