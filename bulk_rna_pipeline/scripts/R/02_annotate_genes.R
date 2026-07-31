#' Parse gene annotations from an Ensembl GTF file.
parse_gtf_annotations <- function(gtf_file) {
  if (!file.exists(gtf_file)) {
    stop("GTF file not found: ", gtf_file)
  }

  # Stream large GTFs and retain only gene records. The Ensembl GTF used here
  # is ~1.7 GB, so reading the entire file into a data.frame is unnecessarily
  # memory intensive.
  con <- if (grepl("\\.gz$", gtf_file, ignore.case = TRUE)) {
    gzfile(gtf_file, open = "rt")
  } else {
    file(gtf_file, open = "rt")
  }
  on.exit(close(con), add = TRUE)

  attribute_chunks <- list()
  repeat {
    lines <- readLines(con, n = 100000, warn = FALSE)
    if (length(lines) == 0) break
    lines <- lines[!startsWith(lines, "#") & grepl("\tgene\t", lines, fixed = TRUE)]
    if (length(lines) == 0) next

    fields <- strsplit(lines, "\t", fixed = TRUE)
    valid <- lengths(fields) >= 9
    if (any(valid)) {
      attribute_chunks[[length(attribute_chunks) + 1]] <- vapply(
        fields[valid],
        `[[`,
        character(1),
        9
      )
    }
  }

  if (length(attribute_chunks) == 0) {
    stop("No gene features found in GTF: ", gtf_file)
  }
  gene_attributes <- unlist(attribute_chunks, use.names = FALSE)

  extract_attr <- function(attr, key) {
    pattern <- paste0(key, ' "([^"]*)"')
    out <- sub(paste0(".*", pattern, ".*"), "\\1", attr)
    # If the key is absent, sub() returns the original string unchanged.
    missing <- !grepl(pattern, attr)
    out[missing] <- NA_character_
    out
  }

  gene_biotype <- extract_attr(gene_attributes, "gene_biotype")
  # GENCODE GTFs use gene_type instead of gene_biotype.
  gene_type_attr <- extract_attr(gene_attributes, "gene_type")
  gene_biotype[is.na(gene_biotype) | gene_biotype == ""] <- gene_type_attr[
    is.na(gene_biotype) | gene_biotype == ""
  ]

  annotations <- data.frame(
    gene_id = extract_attr(gene_attributes, "gene_id"),
    gene_name = extract_attr(gene_attributes, "gene_name"),
    biotype = gene_biotype,
    stringsAsFactors = FALSE
  )

  annotations$gene_id <- strip_ensembl_version(annotations$gene_id)
  annotations <- annotations[
    !is.na(annotations$gene_id) & annotations$gene_id != "",
    ,
    drop = FALSE
  ]
  annotations <- annotations[!duplicated(annotations$gene_id), , drop = FALSE]
  rownames(annotations) <- annotations$gene_id
  annotations
}

#' Filter counts to protein-coding genes and attach annotation table.
apply_gene_annotation <- function(counts, cfg) {
  annotations <- NULL

  if (isTRUE(cfg$filtering$protein_coding_only)) {
    if (is.null(cfg$filtering$gtf_file)) {
      stop("protein_coding_only is TRUE but filtering.gtf_file is not set in config.")
    }
    annotations <- parse_gtf_annotations(cfg$filtering$gtf_file)
    coding_ids <- rownames(annotations)[annotations$biotype == "protein_coding"]
    coding_ids <- intersect(coding_ids, rownames(counts))
    counts <- counts[coding_ids, , drop = FALSE]
  } else if (!is.null(cfg$filtering$gtf_file) && file.exists(cfg$filtering$gtf_file)) {
    annotations <- parse_gtf_annotations(cfg$filtering$gtf_file)
  }

  list(counts = counts, annotations = annotations)
}

#' Map Ensembl IDs to gene symbols when possible.
#' Adds method-specific columns plus a preferred `gene` column for plotting.
annotate_de_results <- function(de_results, annotations = NULL, mapping_cfg = NULL) {
  feature_ids <- rownames(de_results)
  map_df <- data.frame(
    feature_id = feature_ids,
    stringsAsFactors = FALSE
  )
  if ("gene" %in% colnames(de_results)) {
    map_df$gene <- de_results$gene
  }

  mapping_cfg <- mapping_cfg %||% list()
  unmapped_label <- mapping_cfg$unmapped_label %||% "not_mapped"

  de_results[["gene_symbol_org.Hs.eg.db"]] <- map_ensembl_to_symbol_orgdb(
    feature_ids,
    unmapped_label = unmapped_label
  )
  de_results[["gene_symbol_biomaRt"]] <- map_ensembl_to_symbol_biomart(
    feature_ids,
    biomart_cfg = mapping_cfg$biomaRt %||% list(),
    unmapped_label = unmapped_label
  )
  de_results[["gene_type"]] <- map_ensembl_to_gene_type_gtf(
    feature_ids,
    annotations = annotations,
    unmapped_label = unmapped_label
  )

  # Preferred single column: GTF / existing gene → org.Hs.eg.db → biomaRt → Ensembl ID
  de_results$gene <- add_gene_symbol_column(
    map_df,
    feature_col = "feature_id",
    gene_col = if ("gene" %in% colnames(map_df)) "gene" else "feature_id",
    annotations = annotations
  )
  # Prefer orgdb / biomaRt symbols when preferred column is still an Ensembl ID
  still_ensembl <- grepl("^ENSG", de_results$gene)
  org_ok <- de_results[["gene_symbol_org.Hs.eg.db"]] != unmapped_label
  bio_ok <- de_results[["gene_symbol_biomaRt"]] != unmapped_label
  de_results$gene[still_ensembl & org_ok] <- de_results[["gene_symbol_org.Hs.eg.db"]][still_ensembl & org_ok]
  still_ensembl <- grepl("^ENSG", de_results$gene)
  de_results$gene[still_ensembl & bio_ok] <- de_results[["gene_symbol_biomaRt"]][still_ensembl & bio_ok]

  de_results
}

#' Strip Ensembl version suffix (ENSG00000123456.12 → ENSG00000123456).
strip_ensembl_version <- function(ids) {
  sub("\\.[0-9]+$", "", as.character(ids))
}

#' Ensembl → gene biotype / gene type from a parsed GTF annotation table.
map_ensembl_to_gene_type_gtf <- function(
  ensembl_ids,
  annotations = NULL,
  unmapped_label = "not_mapped"
) {
  n <- length(ensembl_ids)
  out <- rep(unmapped_label, n)
  if (n == 0) return(out)

  if (is.null(annotations) || nrow(annotations) == 0 || !"biotype" %in% colnames(annotations)) {
    return(out)
  }

  keys <- strip_ensembl_version(ensembl_ids)
  ann_ids <- strip_ensembl_version(rownames(annotations))
  biotypes <- as.character(annotations$biotype)
  names(biotypes) <- ann_ids

  for (i in seq_len(n)) {
    bt <- unname(biotypes[keys[i]])
    if (length(bt) == 1 && !is.na(bt) && nzchar(bt)) {
      out[i] <- bt
    }
  }
  out
}

#' Ensembl → HGNC symbol via org.Hs.eg.db (vectorized).
map_ensembl_to_symbol_orgdb <- function(ensembl_ids, unmapped_label = "not_mapped") {
  n <- length(ensembl_ids)
  out <- rep(unmapped_label, n)
  if (n == 0) return(out)

  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    warning("org.Hs.eg.db not installed; gene_symbol_org.Hs.eg.db set to '", unmapped_label, "'.")
    return(out)
  }

  keys <- strip_ensembl_version(ensembl_ids)
  unique_keys <- unique(keys[grepl("^ENSG", keys)])
  if (length(unique_keys) == 0) return(out)

  mapped <- tryCatch(
    AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = unique_keys,
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    ),
    error = function(e) {
      warning("org.Hs.eg.db Ensembl→symbol mapping failed: ", conditionMessage(e))
      character()
    }
  )
  if (length(mapped) == 0) return(out)

  mapped_names <- names(mapped)
  mapped <- as.character(mapped)
  names(mapped) <- mapped_names
  for (i in seq_len(n)) {
    sym <- unname(mapped[keys[i]])
    if (length(sym) == 1 && !is.na(sym) && nzchar(sym)) {
      out[i] <- sym
    }
  }
  out
}

#' Ensembl → HGNC symbol via biomaRt (batched).
map_ensembl_to_symbol_biomart <- function(
  ensembl_ids,
  biomart_cfg = NULL,
  unmapped_label = "not_mapped"
) {
  n <- length(ensembl_ids)
  out <- rep(unmapped_label, n)
  if (n == 0) return(out)

  if (!requireNamespace("biomaRt", quietly = TRUE)) {
    warning("biomaRt not installed; gene_symbol_biomaRt set to '", unmapped_label, "'.")
    return(out)
  }

  biomart_cfg <- biomart_cfg %||% list()
  symbol_attr <- biomart_cfg$symbol_attribute %||% "hgnc_symbol"
  ensembl_attr <- biomart_cfg$ensembl_attribute %||% "ensembl_gene_id"
  dataset <- biomart_cfg$dataset %||% "hsapiens_gene_ensembl"

  keys <- strip_ensembl_version(ensembl_ids)
  unique_keys <- unique(keys[grepl("^ENSG", keys)])
  if (length(unique_keys) == 0) return(out)

  mart <- tryCatch(
    {
      if (!is.null(biomart_cfg$ensembl_version)) {
        biomaRt::useEnsembl(
          biomart = "genes",
          dataset = dataset,
          version = as.integer(biomart_cfg$ensembl_version)
        )
      } else if (!is.null(biomart_cfg$host)) {
        biomaRt::useMart(
          biomart = biomart_cfg$biomart %||% "ensembl",
          host = biomart_cfg$host,
          dataset = dataset
        )
      } else {
        biomaRt::useEnsembl(biomart = "genes", dataset = dataset)
      }
    },
    error = function(e) {
      warning("biomaRt connection failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(mart)) return(out)

  bm <- tryCatch(
    biomaRt::getBM(
      attributes = c(ensembl_attr, symbol_attr),
      filters = ensembl_attr,
      values = unique_keys,
      mart = mart
    ),
    error = function(e) {
      warning("biomaRt getBM Ensembl→symbol failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(bm) || nrow(bm) == 0) return(out)

  colnames(bm)[colnames(bm) == ensembl_attr] <- "ensembl_gene_id"
  colnames(bm)[colnames(bm) == symbol_attr] <- "hgnc_symbol"
  bm$hgnc_symbol <- as.character(bm$hgnc_symbol)
  bm <- bm[!is.na(bm$hgnc_symbol) & nzchar(bm$hgnc_symbol), , drop = FALSE]
  if (nrow(bm) == 0) return(out)

  # First non-empty symbol per Ensembl ID
  bm <- bm[!duplicated(bm$ensembl_gene_id), , drop = FALSE]
  mapped <- stats::setNames(bm$hgnc_symbol, bm$ensembl_gene_id)

  for (i in seq_len(n)) {
    sym <- unname(mapped[keys[i]])
    if (length(sym) == 1 && !is.na(sym) && nzchar(sym)) {
      out[i] <- sym
    }
  }
  out
}

#' Add a gene_symbol column for plotting (HGNC symbols when available).
add_gene_symbol_column <- function(
  df,
  feature_col = "feature_id",
  gene_col = "gene",
  annotations = NULL
) {
  if (!feature_col %in% colnames(df)) {
    stop("Column not found for feature IDs: ", feature_col)
  }

  gene_symbol <- if (gene_col %in% colnames(df)) df[[gene_col]] else df[[feature_col]]
  gene_symbol <- as.character(gene_symbol)
  needs_symbol <- is.na(gene_symbol) | gene_symbol == "" | grepl("^ENSG", gene_symbol)

  if (!is.null(annotations) && nrow(annotations) > 0) {
    gtf_symbols <- annotations[df[[feature_col]], "gene_name", drop = TRUE]
    gtf_symbols <- unname(as.character(gtf_symbols))
    replace_idx <- needs_symbol & !is.na(gtf_symbols) & gtf_symbols != ""
    gene_symbol[replace_idx] <- gtf_symbols[replace_idx]
    needs_symbol <- is.na(gene_symbol) | gene_symbol == "" | grepl("^ENSG", gene_symbol)
  }

  if (any(needs_symbol) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    ensembl_keys <- unique(df[[feature_col]][needs_symbol])
    ensembl_keys <- ensembl_keys[grepl("^ENSG", ensembl_keys)]
    if (length(ensembl_keys) > 0) {
      mapped <- tryCatch(
        AnnotationDbi::mapIds(
          org.Hs.eg.db::org.Hs.eg.db,
          keys = strip_ensembl_version(ensembl_keys),
          column = "SYMBOL",
          keytype = "ENSEMBL",
          multiVals = "first"
        ),
        error = function(e) character()
      )
      if (length(mapped) > 0) {
        mapped_names <- names(mapped)
        mapped <- as.character(mapped)
        names(mapped) <- mapped_names
        if (is.null(names(mapped)) || anyNA(names(mapped))) {
          names(mapped) <- strip_ensembl_version(ensembl_keys)
        }
        for (i in which(needs_symbol)) {
          sym <- unname(mapped[strip_ensembl_version(df[[feature_col]][i])])
          if (length(sym) == 1 && !is.na(sym) && nzchar(sym)) {
            gene_symbol[i] <- sym
          }
        }
      }
    }
  }

  fallback <- as.character(df[[feature_col]])
  missing <- is.na(gene_symbol) | gene_symbol == ""
  gene_symbol[missing] <- fallback[missing]
  gene_symbol
}

#' Map user-provided gene symbols or Ensembl IDs to rownames in a counts matrix.
resolve_gene_features <- function(
  gene_queries,
  counts_rownames,
  annotations = NULL,
  method = "org.Hs.eg.db",
  mapping_cfg = NULL
) {
  report <- build_gene_mapping_report(
    gene_queries,
    counts_rownames,
    annotations,
    mapping_cfg = mapping_cfg,
    methods = method
  )
  report <- report[report$status == "mapped", , drop = FALSE]
  if (nrow(report) == 0) {
    return(character())
  }
  stats::setNames(report$ensembl_id, report$query)
}

#' Run one or more symbol-to-Ensembl mapping methods and return a long-format table.
build_gene_mapping_report <- function(
  gene_queries,
  counts_rownames,
  annotations = NULL,
  mapping_cfg = NULL,
  methods = NULL
) {
  if (length(gene_queries) == 0) {
    return(data.frame(
      query = character(),
      method = character(),
      ensembl_id = character(),
      in_counts = logical(),
      status = character(),
      note = character(),
      stringsAsFactors = FALSE
    ))
  }

  mapping_cfg <- mapping_cfg %||% list()
  methods <- methods %||% mapping_cfg$report_methods %||% c("org.Hs.eg.db", "biomaRt")
  methods <- unique(as.character(methods))

  report_parts <- lapply(methods, function(method) {
    switch(
      method,
      gtf = map_genes_via_gtf(gene_queries, counts_rownames, annotations),
      "org.Hs.eg.db" = map_genes_via_org_hs_eg_db(gene_queries, counts_rownames),
      biomaRt = map_genes_via_biomart(gene_queries, counts_rownames, mapping_cfg$biomaRt %||% list()),
      stop("Unsupported gene mapping method: ", method)
    )
  })

  report <- do.call(rbind, report_parts)
  rownames(report) <- NULL
  report
}

#' Write per-method mapping reports plus a cross-method summary table.
write_gene_mapping_reports <- function(report, output_dir) {
  report_dir <- file.path(output_dir, "data", "gene_mapping")
  dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

  utils::write.csv(report, file.path(report_dir, "gene_mapping_all_methods.csv"), row.names = FALSE)

  for (method in unique(report$method)) {
    method_report <- report[report$method == method, , drop = FALSE]
    safe_method <- gsub("[^A-Za-z0-9._-]+", "_", method)
    utils::write.csv(
      method_report,
      file.path(report_dir, paste0(safe_method, "_mapping.csv")),
      row.names = FALSE
    )
  }

  mapped <- report[report$status == "mapped", c("query", "method", "ensembl_id"), drop = FALSE]
  if (nrow(mapped) == 0) {
    utils::write.csv(
      data.frame(query = unique(report$query), methods_agree = NA),
      file.path(report_dir, "gene_mapping_summary.csv"),
      row.names = FALSE
    )
    return(report_dir)
  }

  method_cols <- split(mapped$ensembl_id, interaction(mapped$query, mapped$method, drop = TRUE))
  queries <- unique(report$query)
  summary <- data.frame(query = queries, stringsAsFactors = FALSE)
  for (method in unique(report$method)) {
    summary[[method]] <- vapply(queries, function(query) {
      ids <- mapped$ensembl_id[mapped$query == query & mapped$method == method]
      if (length(ids) == 0) NA_character_ else paste(unique(ids), collapse = ";")
    }, character(1))
  }
  summary$methods_agree <- vapply(queries, function(query) {
    ids <- unique(mapped$ensembl_id[mapped$query == query])
    length(ids) <= 1
  }, logical(1))

  utils::write.csv(summary, file.path(report_dir, "gene_mapping_summary.csv"), row.names = FALSE)
  report_dir
}

map_genes_via_gtf <- function(gene_queries, counts_rownames, annotations) {
  rows <- lapply(gene_queries, function(query) {
    feature_id <- NA_character_
    note <- ""

    if (query %in% counts_rownames) {
      feature_id <- query
      note <- "query is already an Ensembl ID"
    } else if (!is.null(annotations) && nrow(annotations) > 0) {
      symbol_match <- annotations$gene_id[toupper(annotations$gene_name) == toupper(query)]
      symbol_match <- intersect(symbol_match, counts_rownames)
      if (length(symbol_match) > 0) {
        feature_id <- symbol_match[[1]]
        if (length(symbol_match) > 1) {
          note <- paste("multiple GTF matches; using", feature_id)
        }
      }
    }

    data.frame(
      query = query,
      method = "gtf",
      ensembl_id = feature_id %||% NA_character_,
      in_counts = !is.na(feature_id) && feature_id %in% counts_rownames,
      status = if (!is.na(feature_id) && feature_id %in% counts_rownames) "mapped" else "not_found",
      note = note,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

map_genes_via_org_hs_eg_db <- function(gene_queries, counts_rownames) {
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Package org.Hs.eg.db is required for org.Hs.eg.db gene mapping.")
  }

  rows <- lapply(gene_queries, function(query) {
    feature_id <- NA_character_
    note <- ""

    if (query %in% counts_rownames) {
      feature_id <- query
      note <- "query is already an Ensembl ID"
    } else {
      ensembl_id <- AnnotationDbi::mapIds(
        org.Hs.eg.db::org.Hs.eg.db,
        keys = query,
        column = "ENSEMBL",
        keytype = "SYMBOL",
        multiVals = "first"
      )
      ensembl_id <- as.character(unname(ensembl_id))
      if (!is.na(ensembl_id) && nzchar(ensembl_id)) {
        if (ensembl_id %in% counts_rownames) {
          feature_id <- ensembl_id
        } else {
          note <- "mapped by org.Hs.eg.db but not present in counts matrix"
        }
      }
    }

    data.frame(
      query = query,
      method = "org.Hs.eg.db",
      ensembl_id = feature_id %||% NA_character_,
      in_counts = !is.na(feature_id) && feature_id %in% counts_rownames,
      status = if (!is.na(feature_id) && feature_id %in% counts_rownames) "mapped" else "not_found",
      note = note,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

map_genes_via_biomart <- function(gene_queries, counts_rownames, biomart_cfg) {
  fail_rows <- function(note) {
    data.frame(
      query = gene_queries,
      method = "biomaRt",
      ensembl_id = NA_character_,
      in_counts = FALSE,
      status = "failed",
      note = note,
      stringsAsFactors = FALSE
    )
  }

  if (!requireNamespace("biomaRt", quietly = TRUE)) {
    return(fail_rows("biomaRt package not installed"))
  }

  biomart_cfg <- biomart_cfg %||% list()
  symbol_attr <- biomart_cfg$symbol_attribute %||% "hgnc_symbol"
  ensembl_attr <- biomart_cfg$ensembl_attribute %||% "ensembl_gene_id"
  dataset <- biomart_cfg$dataset %||% "hsapiens_gene_ensembl"

  mart <- tryCatch(
    {
      if (!is.null(biomart_cfg$ensembl_version)) {
        biomaRt::useEnsembl(
          biomart = "genes",
          dataset = dataset,
          version = as.integer(biomart_cfg$ensembl_version)
        )
      } else if (!is.null(biomart_cfg$host)) {
        biomaRt::useMart(
          biomart = biomart_cfg$biomart %||% "ensembl",
          host = biomart_cfg$host,
          dataset = dataset
        )
      } else {
        biomaRt::useEnsembl(biomart = "genes", dataset = dataset)
      }
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (is.null(mart)) {
    return(fail_rows("failed to connect to Ensembl biomaRt"))
  }

  symbol_queries <- gene_queries[!gene_queries %in% counts_rownames]
  biomart_map <- character()
  biomart_note <- character()

  if (length(symbol_queries) > 0) {
    bm <- tryCatch(
      biomaRt::getBM(
        attributes = c(ensembl_attr, symbol_attr),
        filters = symbol_attr,
        values = symbol_queries,
        mart = mart
      ),
      error = function(e) NULL
    )
    if (is.null(bm)) {
      return(fail_rows("biomaRt getBM query failed"))
    }
    if (nrow(bm) > 0) {
      colnames(bm)[colnames(bm) == ensembl_attr] <- "ensembl_gene_id"
      colnames(bm)[colnames(bm) == symbol_attr] <- "hgnc_symbol"
      for (query in symbol_queries) {
        matches <- unique(bm$ensembl_gene_id[toupper(bm$hgnc_symbol) == toupper(query)])
        matches <- matches[!is.na(matches) & nzchar(matches)]
        if (length(matches) > 0) {
          in_counts <- matches[matches %in% counts_rownames]
          if (length(in_counts) > 0) {
            biomart_map[[query]] <- in_counts[[1]]
            if (length(matches) > 1) {
              biomart_note[[query]] <- paste(
                "multiple biomaRt matches;", length(in_counts), "in counts; using", in_counts[[1]]
              )
            }
          } else {
            biomart_note[[query]] <- "mapped by biomaRt but not present in counts matrix"
          }
        }
      }
    }
  }

  rows <- lapply(gene_queries, function(query) {
    feature_id <- NA_character_
    note <- biomart_note[[query]] %||% ""

    if (query %in% counts_rownames) {
      feature_id <- query
      note <- "query is already an Ensembl ID"
    } else if (!is.null(biomart_map[[query]])) {
      feature_id <- biomart_map[[query]]
    }

    data.frame(
      query = query,
      method = "biomaRt",
      ensembl_id = feature_id %||% NA_character_,
      in_counts = !is.na(feature_id) && feature_id %in% counts_rownames,
      status = if (!is.na(feature_id) && feature_id %in% counts_rownames) "mapped" else "not_found",
      note = note,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
