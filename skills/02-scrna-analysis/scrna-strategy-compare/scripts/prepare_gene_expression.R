#!/usr/bin/env Rscript
# Pack a fixed RNA matrix and its real 2-D embeddings for the offline viewer.
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

check_ids <- function(ids, what) {
  if (is.null(ids) || !length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop(what, " must contain unique, nonempty IDs")
  ids
}

strings <- function(value, what) {
  if (!length(value) || !all(vapply(value, function(x) is.character(x) && length(x) == 1L, logical(1))))
    stop(what, " must contain strings")
  check_ids(unlist(value, use.names = FALSE), what)
}

read_matrix <- function(path, assay, layer) {
  object <- readRDS(path)
  if (inherits(object, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) stop("Reading a Seurat object requires SeuratObject")
    a <- object[[assay]]
    if (!layer %in% SeuratObject::Layers(a, search = NA))
      stop("Missing exact layer ", assay, "/", layer, ". Supply the verified joined RNA layer or matrix.")
    object <- SeuratObject::LayerData(a, layer = layer)
  }
  if (!inherits(object, "sparseMatrix") && !is.matrix(object))
    stop("Expected a named feature-by-cell matrix or Seurat object")
  if (is.matrix(object)) object <- Matrix(object, sparse = TRUE)
  as(as(object, "generalMatrix"), "CsparseMatrix")
}

prepare <- function(config, output) {
  cfg <- read_json(config, simplifyVector = FALSE)
  input <- function(path) {
    if (!is.character(path) || length(path) != 1L || !nzchar(path)) stop("Missing input path in configuration")
    if (!grepl("^(/|~|[A-Za-z]:)", path)) path <- file.path(dirname(config), path)
    normalizePath(path, mustWork = TRUE)
  }
  layer <- cfg$layer
  if (length(layer) != 1L || !layer %in% c("data", "counts")) stop("Declare layer as data or counts")
  assay <- if (is.null(cfg$assay)) "RNA" else cfg$assay
  scale <- if (is.null(cfg$scale_factor)) 10000 else cfg$scale_factor
  if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) stop("Invalid scale_factor")
  qs <- if (is.null(cfg$quantiles)) c(.01, .99) else unlist(cfg$quantiles, use.names = FALSE)
  if (!is.numeric(qs) || length(qs) != 2L || !all(is.finite(qs)) || qs[1] < 0 || qs[2] > 1 || qs[1] >= qs[2])
    stop("Expected two increasing quantiles in [0,1]")
  unit <- cfg$unit
  if (is.null(unit)) unit <- if (layer == "counts") paste(assay, "log1p /", scale) else paste(assay, "log-normalized expression")
  if (!is.character(unit) || length(unit) != 1L || !nzchar(trimws(unit))) stop("Expected expression unit")

  mat <- read_matrix(input(cfg$matrix), assay, layer)
  features <- check_ids(rownames(mat), "matrix features")
  cells <- check_ids(colnames(mat), "matrix cells")
  if (!is.null(cfg$cells)) {
    ids <- fread(input(cfg$cells), select = "cell_id", colClasses = "character", na.strings = NULL)$cell_id
    ids <- check_ids(ids, "selected cells")
    order <- match(ids, cells)
    if (anyNA(order)) stop("Selected cell missing from matrix")
    if (!identical(ids, cells)) mat <- mat[, order, drop = FALSE]
    cells <- ids
  }
  if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dMatrix")
  if (length(mat@x) && (!all(is.finite(range(mat@x))) || min(mat@x) < 0))
    stop("Expected finite, nonnegative RNA counts or expression")
  lib <- if (layer == "counts") Matrix::colSums(mat) else NULL
  if (length(lib) && any(!is.finite(lib) | lib <= 0)) stop("Invalid full-library size for normalization")

  symbols <- features
  if (!is.null(cfg$features)) {
    map <- fread(input(cfg$features), select = c("feature_id", "gene"), colClasses = "character", na.strings = NULL)
    check_ids(map$feature_id, "feature mapping")
    rows <- match(features, map$feature_id)
    if (anyNA(rows) || length(rows) != nrow(map)) stop("Feature map and matrix must cover the same IDs")
    symbols <- map$gene[rows]
  }
  keep <- which(!is.na(symbols) & nzchar(trimws(symbols)))
  genes <- unique(symbols[keep])
  if (!length(genes)) stop("No eligible genes")
  if (length(genes) != length(keep)) {
    if (layer != "counts") stop("Duplicate gene names in data layer: aggregate counts before normalization")
    group <- sparseMatrix(i = match(symbols[keep], genes), j = keep, x = 1, dims = c(length(genes), nrow(mat)))
    mat <- group %*% mat
  } else if (length(keep) < nrow(mat)) {
    mat <- mat[keep,,drop = FALSE]
  }
  # Each compressed column now contains the nonzero cell indices of one gene.
  by_gene <- as(t(drop0(mat)), "CsparseMatrix")
  rm(mat)
  gc(FALSE)

  if (!dir.exists(output) && !dir.create(output, recursive = TRUE)) stop("Cannot create output directory")
  tmp <- tempfile("gene-", tmpdir = output)
  on.exit(unlink(tmp), add = TRUE)
  save_binary <- function(write_payload) {
    con <- file(tmp, "wb")
    tryCatch(write_payload(con), finally = close(con))
    hash <- digest::digest(tmp, file = TRUE, algo = "sha256")
    filename <- paste0(hash, ".bin")
    if (!file.rename(tmp, file.path(output, filename)))
      stop("Cannot publish ", filename)
    filename
  }

  chunks <- list()
  first <- 1L
  ptr <- by_gene@p
  while (first <= length(genes)) {
    # About 2 MiB per request; a single very abundant gene stays together.
    last <- min(length(genes), first + 255L, max(first, findInterval(as.double(ptr[first]) + 262144, ptr) - 1L))
    offsets <- ptr[first:(last + 1L)] - ptr[first]
    take <- ptr[first] + seq_len(tail(offsets, 1))
    indices <- by_gene@i[take]
    values <- by_gene@x[take]
    if (layer == "counts") values <- log1p(values / lib[indices + 1L] * scale)
    if (length(values) && (min(values) < 2^-149 || max(values) > (2 - 2^-23) * 2^127))
      stop("Expression outside the positive float32 display range")
    asset <- save_binary(function(con) {
      writeBin(indices, con, size = 4L, endian = "little")
      writeBin(values, con, size = 4L, endian = "little")
    })
    chunks[[length(chunks) + 1L]] <- list(file = asset, offsets = as.list(offsets))
    first <- last + 1L
  }

  coords <- list()
  saved <- new.env(parent = emptyenv())
  if (!length(cfg$embeddings)) stop("Declare the record IDs and actual coordinates for each embedding")
  for (entry in cfg$embeddings) {
    path <- input(entry$path)
    xy <- strings(entry$xy, "coordinate columns")
    name <- strings(entry$name, "embedding name")
    records <- strings(entry$records, "embedding records")
    if (length(xy) != 2L || "cell_id" %in% xy || length(name) != 1L) stop("Invalid embedding or xy columns")
    key <- as.character(toJSON(c(path, xy)))
    if (!exists(key, envir = saved, inherits = FALSE)) {
      table <- fread(path, select = c("cell_id", xy), colClasses = list(character = "cell_id"), na.strings = NULL)
      check_ids(table$cell_id, paste(path, "cell IDs"))
      rows <- match(cells, table$cell_id)
      if (length(rows) != nrow(table) || anyNA(rows)) stop(path, ": coordinate and expression cell sets differ")
      x <- table[[xy[1]]][rows]
      y <- table[[xy[2]]][rows]
      if (!is.numeric(x) || !is.numeric(y) || !all(is.finite(c(range(x), range(y)))) ||
          (diff(range(x)) == 0 && diff(range(y)) == 0)) stop(path, ": invalid 2-D coordinates")
      saved[[key]] <- save_binary(function(con) writeBin(as.double(c(x, y)), con, size = 8L, endian = "little"))
    }
    for (id in records) {
      if (!is.null(coords[[id]][[name]])) stop("Duplicate coordinate mapping for ", id, "/", name)
      coords[[id]][[name]] <- saved[[key]]
    }
  }

  index <- list(format = 1L, assay = assay, layer = layer, unit = unit, n_cells = length(cells),
                cell_order_sha256 = digest::digest(charToRaw(paste(cells, collapse = "\n")), serialize = FALSE, algo = "sha256"),
                genes = as.list(genes), chunks = chunks, coordinates = coords, quantiles = qs)
  if (layer == "counts") index$scale_factor <- scale
  if (length(cfg$limits)) {
    if (is.null(names(cfg$limits)) || !all(names(cfg$limits) %in% genes)) stop("Unknown gene in limits")
    for (pair in cfg$limits) {
      pair <- unlist(pair, use.names = FALSE)
      if (!is.numeric(pair) || length(pair) != 2L || !all(is.finite(pair)) || pair[2] < pair[1]) stop("Invalid gene limits")
    }
    index$limits <- cfg$limits
  }
  write_json(index, tmp, auto_unbox = TRUE, digits = NA)
  if (!file.rename(tmp, file.path(output, "index.json"))) stop("Cannot publish expression index")
  message(length(genes), " genes, ", length(cells), " cells, ", length(chunks), " expression blocks, ",
          length(ls(saved)), " coordinate inputs")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript prepare_gene_expression.R spec.json output_directory")
  prepare(normalizePath(args[1], mustWork = TRUE), args[2])
}
