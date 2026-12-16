# Angelidis matrix market file omits names. Its companion RData is gzip-compressed twice.
suppressPackageStartupMessages(library(Matrix))
root <- normalizePath(commandArgs(TRUE)[1], mustWork=TRUE)
dest <- file.path(root, "provenance")
if (file.exists(file.path(root, "manifest.json")) ||
    (dir.exists(dest) && file.exists(file.path(dirname(normalizePath(dest)), "manifest.json"))))
  stop("Read-only reference. Use a separate work directory.")
dir.create(file.path(root,"provenance"),showWarnings=FALSE)
inner <- tempfile(fileext=".RData")
tryCatch({
  con <- gzfile(file.path(root,"raw/GSE124872/GSE124872_raw_counts_single_cell.RData.gz"),"rb")
  writeBin(readBin(con,"raw",n=5e7),inner)
  close(con)
  input <- new.env()
  stopifnot(identical(load(inner,envir=input),"raw_counts"))
  x <- input$raw_counts
  y <- readMM(gzfile(file.path(root,"raw/GSE124872/GSE124872_raw_counts_single_cell.mtx.gz")))
  stopifnot(all(dim(x)==dim(y)),nnzero(x-y)==0)
  writeLines(rownames(x),file.path(root,"provenance/GSE124872.genes"))
  writeLines(colnames(x),file.path(root,"provenance/GSE124872.cells"))
},finally=unlink(inner))
