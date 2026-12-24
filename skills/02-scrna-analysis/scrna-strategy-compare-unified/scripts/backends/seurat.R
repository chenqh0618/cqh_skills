# One native backend. All cell joins go through the explicit frozen IDs.
args <- commandArgs(trailingOnly = TRUE)
mode <- args[[1]]
if (mode == "versions") {
  pkgs <- c("Matrix", "Seurat", "SeuratObject", "leidenbase", "jsonlite",
            "sctransform", "glmGamPoi", "harmony", "RANN", "RcppAnnoy", "irlba")
  v <- setNames(lapply(pkgs, function(p)
    tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_)), pkgs)
  v$R <- R.version.string
  cat(jsonlite::toJSON(v, auto_unbox = TRUE, na = "null"), "\n")
  quit(save = "no")
}
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})
request <- normalizePath(args[[2]], mustWork = TRUE)
root <- dirname(request)
cfg <- jsonlite::read_json(request, simplifyVector = FALSE)
save_json <- function(x, path) {
  jsonlite::write_json(x, path, auto_unbox = TRUE, digits = NA, null = "null")
}
table_out <- function(x, path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con))
  write.table(x, con, quote = TRUE, row.names = FALSE, sep = "\t", qmethod = "double", na = "")
}
sparse_out <- function(x, stem) {
  x <- as(x, "dgCMatrix")
  writeBin(x@x, paste0(stem, ".x"), endian = "little")
  writeBin(x@i, paste0(stem, ".i"), endian = "little")
  writeBin(x@p, paste0(stem, ".p"), endian = "little")
}
export_rna <- function() {
  obj <- readRDS(cfg$path)
  stopifnot(inherits(obj, "Seurat"), cfg$assay %in% Assays(obj))
  a <- obj[[cfg$assay]]
  layers <- grep("^counts($|\\.)", Layers(a), value = TRUE)
  if (!length(layers)) stop("No counts layer")
  if (length(layers) > 1L) {
    members <- unlist(lapply(layers, function(l) colnames(LayerData(a, layer = l))))
    if (anyDuplicated(members)) stop("overlapping cells in count layers")
    if (!all(vapply(layers, function(l) setequal(rownames(a), rownames(LayerData(a, layer = l))),
                    logical(1)))) stop("different feature sets in count layers")
    a <- JoinLayers(a, layers = "counts", new = "counts")
    layers <- "counts"
  }
  x <- LayerData(a, layer = layers[[1]])
  stopifnot(setequal(colnames(x), colnames(obj)), setequal(rownames(a), rownames(x)),
            !anyDuplicated(colnames(x)), !anyDuplicated(rownames(x)))
  x <- x[, colnames(obj), drop = FALSE]
  obs <- obj[[]][colnames(x), unlist(cfg$obs), drop = FALSE]
  var <- a[[]][rownames(x), unlist(cfg$var), drop = FALSE]
  table_out(data.frame(cell_id = colnames(x), obs, check.names = FALSE), file.path(root, "obs.tsv"))
  table_out(data.frame(feature_id = rownames(x), var, check.names = FALSE), file.path(root, "var.tsv"))
  sparse_out(x, file.path(root, "rna"))
}
partition <- function(graph, resolution, iterations, seed) {
  set.seed(seed)
  ans <- FindClusters(graph, resolution = resolution, algorithm = 4L, n.iter = iterations,
      leiden_method = "leidenbase", leiden_objective_function = "modularity",
      random.seed = seed, verbose = FALSE)
  stopifnot(identical(rownames(ans), rownames(graph)), !anyNA(ans[,1]))
  as.character(ans[,1])
}
if (mode == "export") {
  export_rna()
  quit(save = "no")
}
if (mode == "replay") {
  last <- NULL
  for (spec in cfg) {
    if (!identical(last, spec$graph)) {
      graph <- readRDS(spec$graph)
      last <- spec$graph
      stopifnot(identical(colnames(graph), rownames(graph)), !anyDuplicated(rownames(graph)))
    }
    tab <- data.frame(cell_id = rownames(graph), check.names = FALSE)
    for (seed in unlist(spec$seeds)) {
      tab[[as.character(seed)]] <- partition(graph, spec$resolution, spec$iterations, seed)
    }
    table_out(tab, spec$destination)
  }
  quit(save = "no")
}
if (mode != "fit") stop("Unknown Seurat command")

read_vec <- function(suffix, what, n) {
  x <- readBin(file.path(root, paste0("rna.", suffix)), what, n = n, endian = "little")
  stopifnot(length(x) == n)
  x
}
meta <- read.delim(file.path(root,"cells.tsv"), colClasses = "character",
                   check.names = FALSE, na.strings = NULL, quote = "\"", comment.char = "")
ids <- meta$cell_id
features <- paste0("g", seq_len(cfg$ngenes))
eligible <- features[read_vec("eligible", integer(), length(features)) == 1L]
counts <- new("dgCMatrix", Dim = as.integer(c(length(features),length(ids))),
              p = read_vec("p", integer(), length(ids)+1L),
              i = read_vec("i", integer(), cfg$nnz), x = read_vec("x", numeric(), cfg$nnz),
              Dimnames = list(features, ids))
stopifnot(validObject(counts), !anyDuplicated(ids), length(ids) == cfg$ncells)
set.seed(cfg$seed)
groups <- function(key) {
  if (is.null(key)) return(list(all = ids))
  stopifnot(key %in% names(meta))
  split(ids, factor(meta[[key]], levels = unique(meta[[key]])))
}
rnabase <- function(index) {
  CreateSeuratObject(counts = counts[,index,drop=FALSE], min.cells = 0, min.features = 0)
}
lognorm <- function(obj) {
  NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = cfg$target,
                verbose = FALSE)
}
# Fit each normalization once. VST/variance ranking is local to its normalization
# units. Use stable proxy gene IDs internally to avoid Seurat rewriting symbols.
normalise <- function(norm) {
  per_group <- groups(cfg$norm_key)
  n <- min(length(features), max(unlist(cfg$grid$hvg)) + length(features) - length(eligible))
  if (norm == "SCT" && length(eligible) < max(unlist(cfg$grid$hvg))) n <- length(features)
  models <- lapply(per_group, function(index) {
    z <- rnabase(index)
    if (norm == "SCT") {
      z <- SCTransform(z, variable.features.n = n, ncells = cfg$seurat$sct_ncells,
                  seed.use = cfg$seed, return.only.var.genes = TRUE, verbose = FALSE)
    } else {
      z <- FindVariableFeatures(lognorm(z), selection.method = "vst", nfeatures = n, verbose = FALSE)
    }
    z
  })
  sets <- lapply(models, function(z) intersect(VariableFeatures(z), eligible))
  list(models = models, sets = sets)
}
pca_input <- function(prepared, norm, n) {
  ranks <- do.call(cbind, lapply(prepared$sets, function(x) match(eligible,x)))
  top <- rowSums(ranks <= n, na.rm = TRUE)
  medians <- apply(ranks, 1, median, na.rm = TRUE)
  order <- order(-top, medians, seq_along(top), na.last = NA)
  if (length(order) < n) stop("insufficient eligible HVGs after exclusion")
  hv <- eligible[order[seq_len(n)]]
  if (cfg$grid$pca_fit >= min(n, length(ids))) stop("PCA dimensions exceed input rank")
  if (norm=="SCT") {
    items <- PrepSCTIntegration(prepared$models, anchor.features = hv, verbose = FALSE)
    mat <- do.call(cbind, lapply(items, function(o) {
      z <- LayerData(o, assay = "SCT", layer = "scale.data")
      z[hv,,drop=FALSE]
    }))
    mat <- mat[hv,ids,drop=FALSE]
  } else {
    items <- NULL
    data <- NormalizeData(counts, normalization.method = "LogNormalize", scale.factor = cfg$target,
                          verbose = FALSE)
    mat <- ScaleData(data[hv,,drop=FALSE], features = hv, verbose = FALSE)
  }
  stopifnot(identical(rownames(mat),hv), identical(colnames(mat),ids), all(is.finite(mat)))
  dr <- RunPCA(mat, assay = if (norm == "SCT") "SCT" else "RNA",
               npcs = cfg$grid$pca_fit, seed.use = cfg$seed, verbose = FALSE)
  stopifnot(identical(rownames(Loadings(dr)),hv),identical(rownames(Embeddings(dr)),ids),
            ncol(Embeddings(dr)) == cfg$grid$pca_fit)
  stem <- file.path(cfg$out,paste0("seurat_",norm,"_h",n))
  table_out(data.frame(gene_index = match(hv,features),top_groups=top[match(hv,eligible)],
                      median_rank=medians[match(hv,eligible)]),paste0(stem,"_features.tsv"))
  saveRDS(dr, paste0(stem,"_pca.rds"))
  list(dr=dr, objects=items, hv=hv)
}
integrate <- function(z, job) {
  method <- job$strategy$method
  norm <- job$strategy$normalization
  p <- job$strategy$params
  x <- Embeddings(z$dr)
  if (method=="none") return(x)
  d <- cfg$grid$integration_dims
  stopifnot(d <= ncol(x))
  by <- groups(job$strategy$batch_key)
  if (length(by)<2) stop("need two observed integration batches")
  set.seed(cfg$seed)
  if (method=="harmony") {
    md <- data.frame(batch = meta[[job$strategy$batch_key]], row.names = ids)
    if (is.null(p$nclust)) p$nclust <- min(100L,max(2L,round(length(ids)/30)))
    p <- lapply(p,unlist)
    y <- do.call(harmony::RunHarmony, c(list(data_mat=x[,seq_len(d),drop=FALSE],
                   meta_data=md, vars_use="batch", verbose=FALSE), p))
    if (!is.matrix(y) || !identical(rownames(y),ids)) stop("Harmony did not preserve cell IDs")
    return(y)
  }
  if (method!="rpca") stop("unknown integration")
  if (min(lengths(by))<=d) stop("RPCA requires more cells in each batch than integration dimensions")
  if (norm=="SCT") {
    if (!identical(groups(cfg$norm_key),by))
      stop("SCT RPCA requires normalization units equal to integration batches")
    objects <- z$objects
  } else objects <- lapply(by, function(index) lognorm(rnabase(index)))
  objects <- lapply(objects,function(obj) {
    VariableFeatures(obj) <- z$hv
    if (norm=="LogNormalize") obj <- ScaleData(obj,features=z$hv,verbose=FALSE)
    obj <- RunPCA(obj,features=z$hv,npcs=d,seed.use=cfg$seed,verbose=FALSE)
    if (!setequal(rownames(Loadings(obj[["pca"]])),z$hv))
      stop("RPCA batch PCA discarded a selected feature")
    obj
  })
  anchors <- FindIntegrationAnchors(object.list=objects,anchor.features=z$hv,scale=FALSE,
               reduction="rpca", normalization.method=norm,dims=seq_len(d),k.filter=NA,
               k.anchor=p$k.anchor,k.score=p$k.score,verbose=FALSE)
  result <- IntegrateEmbeddings(anchorset=anchors,reductions=z$dr,
            new.reduction.name="integrated.dr",dims.to.integrate=seq_len(d),
            k.weight=p$k.weight,verbose=FALSE)
  y <- Embeddings(result[["integrated.dr"]])
  stopifnot(setequal(rownames(y),ids),ncol(y)==d)
  y[ids,,drop=FALSE]
}
graph_job <- function(x, rec) {
  k <- rec$params$k
  if (k>=nrow(x)) stop("k must be below the number of cells")
  set.seed(cfg$seed)
  graph <- FindNeighbors(x,k.param=k,nn.method=cfg$seurat$nn_method,
               prune.SNN=cfg$seurat$prune_snn,compute.SNN=TRUE,verbose=FALSE)$snn
  stopifnot(inherits(graph,"Graph"), identical(rownames(graph),ids),identical(colnames(graph),ids))
  dest <- file.path(cfg$out,rec$id)
  saveRDS(graph,paste0(dest,"_graph.rds"))
  sparse_out(t(as(graph,"dgCMatrix")),file.path(root,rec$id))
  labels <- data.frame(cell_id=ids,check.names=FALSE)
  failed <- list()
  for (j in seq_along(cfg$grid$resolutions)) {
    col <- paste0("leiden_",j-1L)
    tryCatch({
      labels[[col]] <- partition(graph,cfg$grid$resolutions[[j]],cfg$iterations,cfg$seed)
    }, error=function(e) failed[[col]] <<- conditionMessage(e))
  }
  if (ncol(labels)==1L) stop(paste("no successful resolution",paste(failed,collapse=", ")))
  table_out(labels, paste0(dest,"_clusters.tsv.gz"))
  list(ok=TRUE,errors=failed)
}
attempt <- function(fun) tryCatch(fun(),error=function(e) {
  message(conditionMessage(e))
  list(failed=conditionMessage(e))
})
check <- function(x) {
  if (!is.null(x$failed)) stop(x$failed)
  x
}
# Group the demand by normalization, HVG count and integration so that only one
# large upstream object has to remain resident at a time.
jobs <- cfg$jobs
output <- list()
for (norm in unique(vapply(jobs,function(j) j$strategy$normalization,""))) {
  subset <- Filter(function(j) j$strategy$normalization==norm, jobs)
  prepared <- attempt(function() normalise(norm))
  for (n in unique(vapply(subset,function(j) j$params$hvg,0))) {
    jobs_n <- Filter(function(j) j$params$hvg==n, subset)
    z <- attempt(function() pca_input(check(prepared),norm,n))
    for (name in unique(vapply(jobs_n,function(j) j$strategy$name,""))) {
      jobs_s <- Filter(function(j) j$strategy$name==name,jobs_n)
      result <- attempt(function() integrate(check(z),jobs_s[[1]]))
      for (job in jobs_s) {
        output[[job$id]] <- attempt(function() {
          if (is.list(result)) check(result)
          d <- job$params$dims
          if (d>ncol(result)) stop("dims_use exceeds available dimensions")
          x <- result[,seq_len(d),drop=FALSE]
          stopifnot(all(is.finite(x)),identical(rownames(x),ids))
          writeBin(as.numeric(t(x)),file.path(root,paste0(job$id,".dbl")),endian="little")
          graphs <- lapply(job$records,function(rec) attempt(function() graph_job(x,rec)))
          list(ok=TRUE,graphs=graphs,unchanged=identical(x,Embeddings(z$dr)[,seq_len(d),drop=FALSE]))
        })
      }
      rm(result)
    }
    rm(z)
  }
  rm(prepared)
  gc()
}
writeLines(ids,file.path(root,"cell_ids.txt"),useBytes=TRUE)
save_json(output,file.path(root,"results.json"))
