# Rscript reseed_graph.R graph.rds resolution iterations output.tsv.gz seed [...]
# Matches Seurat FindClusters algorithm 4 / leidenbase on its saved SNN.
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5L)
graph <- readRDS(args[1])
ids <- rownames(graph)
stopifnot(!is.null(ids), !anyDuplicated(ids), identical(ids, colnames(graph)))
res <- as.numeric(args[2]); iterations <- as.integer(args[3]); seeds <- as.integer(args[-(1:4)])
stopifnot(is.finite(res), res > 0, iterations > 0, all(is.finite(seeds)), !anyDuplicated(seeds))
out <- data.frame(cell_id = ids, check.names = FALSE)
for (seed in seeds) {
  set.seed(seed)
  cl <- FindClusters(graph, resolution = res, algorithm = 4, n.iter = iterations,
                     leiden_method = "leidenbase", random.seed = seed, verbose = FALSE)
  stopifnot(identical(rownames(cl), ids), !anyNA(cl[,1]))
  out[[as.character(seed)]] <- as.character(cl[,1])
}
con <- gzfile(args[4], "wt")
tryCatch(write.table(out, con, sep = "\t", row.names = FALSE, quote = TRUE), finally = close(con))
