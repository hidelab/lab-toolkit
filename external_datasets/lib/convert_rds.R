#!/usr/bin/env Rscript
# Convert a Seurat or SingleCellExperiment RDS object to a raw-count .h5ad.
# Adapted from AHN_project/scripts/00_convert_rds.R for lab-toolkit/external_datasets.
#
# Usage:
#   Rscript convert_rds.R input.rds DatasetID output.h5ad [assay=RNA] [--overwrite]
#
# Requires: anndataR, SeuratObject, SingleCellExperiment

args <- commandArgs(trailingOnly = TRUE)
overwrite <- "--overwrite" %in% args
args <- args[args != "--overwrite"]

if (!(length(args) %in% c(3L, 4L))) {
  stop(
    "Usage: Rscript convert_rds.R input.rds DatasetID output.h5ad [assay=RNA] [--overwrite]"
  )
}
input <- args[[1]]
dataset_id <- args[[2]]
output <- args[[3]]
assay <- if (length(args) == 4L) args[[4]] else "RNA"

if (!file.exists(input)) stop("RDS input does not exist: ", input)
if (file.exists(output) && !overwrite) {
  stop("Output already exists (pass --overwrite to replace): ", output)
}
if (file.exists(output) && overwrite) {
  unlink(output)
}

suppressPackageStartupMessages({
  library(anndataR)
  library(SeuratObject)
  library(SingleCellExperiment)
})

obj <- readRDS(input)
message("RDS class: ", paste(class(obj), collapse = ", "))

if (inherits(obj, "Seurat")) {
  message("Available assays: ", paste(SeuratObject::Assays(obj), collapse = ", "))
  if (!assay %in% SeuratObject::Assays(obj)) stop("Assay not found: ", assay)
  layer_names <- SeuratObject::Layers(obj[[assay]], search = NA)
  message("Layers in ", assay, ": ", paste(layer_names, collapse = ", "))
  counts_layers <- grep("^counts($|\\.)", layer_names, value = TRUE)
  if (!identical(counts_layers, "counts")) {
    stop(
      "Need exactly one layer named counts. Split counts.* layers must be handled explicitly."
    )
  }
  mat <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  if (ncol(mat) != ncol(obj)) stop("RNA counts do not cover all object cells")
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("Missing gene/cell identifiers")
  }
  if (anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat))) {
    stop("Duplicate gene/cell identifiers")
  }
  if ("source_dataset" %in% colnames(obj[[]])) {
    # allow re-run: overwrite the column
    obj$source_dataset <- NULL
  }
  if (!"barcode_original" %in% colnames(obj[[]])) {
    obj$barcode_original <- colnames(obj)
  }
  obj$source_dataset <- rep(dataset_id, ncol(obj))
  selected_assay <- assay
} else if (inherits(obj, "SingleCellExperiment")) {
  message(
    "Available assays: ",
    paste(SummarizedExperiment::assayNames(obj), collapse = ", ")
  )
  if (!"counts" %in% SummarizedExperiment::assayNames(obj)) {
    stop("SingleCellExperiment has no counts assay")
  }
  mat <- SummarizedExperiment::assay(obj, "counts")
  if (is.null(rownames(obj)) || is.null(colnames(obj))) {
    stop("Missing gene/cell identifiers")
  }
  if (anyDuplicated(rownames(obj)) || anyDuplicated(colnames(obj))) {
    stop("Duplicate gene/cell identifiers")
  }
  cd <- SummarizedExperiment::colData(obj)
  if ("source_dataset" %in% colnames(cd)) {
    SummarizedExperiment::colData(obj)$source_dataset <- NULL
  }
  if (!"barcode_original" %in% colnames(SummarizedExperiment::colData(obj))) {
    SummarizedExperiment::colData(obj)$barcode_original <- colnames(obj)
  }
  SummarizedExperiment::colData(obj)$source_dataset <- rep(dataset_id, ncol(obj))
  selected_assay <- NULL
} else {
  stop(
    "Unsupported RDS object: ", paste(class(obj), collapse = "/"),
    ". Inspect structure first; automatic guessing is unsafe."
  )
}

message("Input count shape (genes x cells): ", nrow(mat), " x ", ncol(mat))
vals <- if (methods::is(mat, "dsparseMatrix")) mat@x else as.numeric(as.matrix(mat))
if (!all(is.finite(vals)) || any(vals < 0) || any(abs(vals - round(vals)) > 1e-6)) {
  stop(
    "counts are not finite, nonnegative integer values (normalised data in the counts slot?)"
  )
}

dir.create(dirname(normalizePath(output, mustWork = FALSE)),
           recursive = TRUE, showWarnings = FALSE)

# Counts go ONLY into X, not into another counts layer.
common <- list(
  object = obj,
  path = output,
  x_mapping = "counts",
  layers_mapping = FALSE,
  obs_mapping = TRUE,
  var_mapping = TRUE,
  obsm_mapping = FALSE,
  varm_mapping = FALSE,
  obsp_mapping = FALSE,
  varp_mapping = FALSE,
  uns_mapping = FALSE,
  compression = "gzip",
  mode = "w"
)
if (!is.null(selected_assay)) common$assay_name <- selected_assay
do.call(anndataR::write_h5ad, common)
writeLines(capture.output(sessionInfo()), paste0(output, ".sessionInfo.txt"))
message("Wrote: ", output)
