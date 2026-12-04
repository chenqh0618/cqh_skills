# Run with Rscript test_prepare_gene_expression.R, or pass the script folder to an R launcher.
args <- commandArgs()
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
if (!length(file_arg) && "-f" %in% args) file_arg <- args[match("-f", args) + 1L]
source(file.path(dirname(normalizePath(file_arg)), "prepare_gene_expression.R"))

test_export <- function() {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  output <- file.path(root, "packed")
  matrix_path <- file.path(root, "matrix.rds")
  spec_path <- file.path(root, "spec.json")
  ids <- c("003", "002", "001", "004")
  mat <- Matrix(rbind(a = c(0,1,2,3), b = c(1,0,1,0), c = c(0,0,0,0),
                      d = c(4,2,5,2), e = c(0,3,2,0)), sparse = TRUE)
  colnames(mat) <- ids
  saveRDS(mat, matrix_path)
  map <- data.frame(feature_id = rownames(mat), gene = c("A","A","Zero","","B"))
  fwrite(map[5:1,], file.path(root,"features.tsv"), sep="\t")
  selected <- ids[c(4,1,3)]
  fwrite(data.frame(cell_id=selected), file.path(root,"cells.tsv"), sep="\t")
  coord <- data.frame(cell_id=rev(selected), x=c(-3,2,1), y=c(0,2,4))
  coords_path <- file.path(root,"coords.tsv")
  fwrite(coord, coords_path, sep="\t")
  spec <- list(matrix="matrix.rds", features="features.tsv", cells="cells.tsv", layer="counts", scale_factor=100,
               embeddings=list(list(records=c("first","second"), name="UMAP", path="coords.tsv", xy=c("x","y"))))
  run <- function(cfg) {
    write_json(cfg, spec_path, auto_unbox=TRUE)
    prepare(spec_path, output)
    read_json(file.path(output,"index.json"))
  }
  must_fail <- function(expr, pattern) {
    error <- tryCatch({force(expr); ""}, error = conditionMessage)
    stopifnot(grepl(pattern, error, fixed = TRUE))
  }
  d <- run(spec)
  stopifnot(identical(unlist(d$genes), c("A","Zero","B")), d$n_cells==3L)
  f <- d$coordinates$first$UMAP
  stopifnot(identical(f,d$coordinates$second$UMAP))
  xy <- readBin(file.path(output,f), "double", n=6, size=8, endian="little")
  loc <- match(selected, coord$cell_id)
  stopifnot(identical(xy, as.double(c(coord$x[loc], coord$y[loc]))))
  block <- d$chunks[[1]]
  p <- unlist(block$offsets)
  con <- file(file.path(output,block$file), "rb")
  nnz <- tail(p,1)
  ci <- readBin(con,"integer",nnz,size=4,endian="little") + 1L
  v <- readBin(con,"double",nnz,size=4,endian="little")
  close(con)
  got <- matrix(0, 3, length(selected))
  for (i in seq_len(nrow(got))) {
    entries <- p[i] + seq_len(p[i+1L]-p[i])
    got[i,ci[entries]] <- v[entries]
  }
  total <- Matrix::colSums(mat[,selected])
  expected <- rbind(log1p(100*(mat["a",selected]+mat["b",selected])/total), 0, log1p(100*mat["e",selected]/total))
  stopifnot(max(abs(got-expected)) < 3e-7)
  normalized <- spec
  normalized$layer <- "data"
  must_fail(run(normalized), "Duplicate gene names")
  mat_data <- Matrix(unname(expected), sparse = TRUE)
  dimnames(mat_data) <- list(c("A","Zero","B"),selected)
  saveRDS(mat_data, matrix_path)
  normalized$features <- NULL
  nd <- run(normalized)
  stopifnot(identical(nd$chunks,d$chunks))
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    object <- SeuratObject::CreateSeuratObject(counts = mat_data)
    object <- SeuratObject::SetAssayData(object, assay = "RNA", layer = "data", new.data = mat_data)
    saveRDS(object, matrix_path)
    stopifnot(identical(run(normalized)$chunks,nd$chunks))
    saveRDS(mat_data, matrix_path)
  }
  # A failed rerun cannot replace the last usable index.
  published <- readLines(file.path(output,"index.json"))
  fwrite(transform(coord, cell_id=c("other",cell_id[-1])), coords_path, sep="\t")
  must_fail(run(normalized), "coordinate and expression cell sets differ")
  fwrite(transform(coord, cell_id=c(cell_id[1],cell_id[1],cell_id[3])), coords_path, sep="\t")
  must_fail(run(normalized), "unique, nonempty IDs")
  stopifnot(identical(readLines(file.path(output,"index.json")),published))
  message("Sparse export, normalized data, feature aggregation, cell alignment and failed updates passed")
}
test_export()
