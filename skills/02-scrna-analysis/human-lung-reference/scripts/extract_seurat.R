## ---- 1. Public author object, separate work directory ----------------------
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,file.exists(args[1]))
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[2])
read_public <- function(path) {
    z <- gzfile(path,"rb")
    sig <- readBin(z,"raw",n=4)
    close(z)
    if (identical(sig[1:2],as.raw(c(31,139)))) {
        stream <- pipe(paste("gzip -dc",shQuote(path),"| gzip -dc"),"rb")
        on.exit(close(stream))
        return(readRDS(stream))
    }
    readRDS(path)
}
obj <- read_public(args[1])
stopifnot(inherits(obj,"Seurat"),"RNA" %in% Assays(obj))
print(Assays(obj)); print(colnames(obj@meta.data)); print(Layers(obj[["RNA"]]))
## ---- 2. Export only unintegrated counts -----------------------------------
layers <- grep("^counts($|\\.)",Layers(obj[["RNA"]]),value=TRUE)
stopifnot(length(layers)>0L)
if (length(layers)>1) obj[["RNA"]] <- JoinLayers(obj[["RNA"]],layers="counts",new="counts")
x <- LayerData(obj[["RNA"]],layer="counts")
md <- obj@meta.data[colnames(x),,drop=FALSE]
stopifnot(identical(rownames(md),colnames(x)),!anyDuplicated(colnames(x)),!anyDuplicated(rownames(x)))
md$author_ident <- as.character(Idents(obj)[rownames(md)])
print(dim(x))
for (k in names(md)) if (length(unique(md[[k]]))<110) cat(k,paste(head(unique(md[[k]]),100),collapse="|"),"\n")
data.table::fwrite(data.frame(id=rownames(md),md,check.names=FALSE),file.path(out,"obs.tsv"),sep="\t",quote=FALSE)
writeLines(rownames(x),file.path(out,"genes.txt"))
stopifnot(inherits(x,"dgCMatrix"),min(x@x)>=0)
for (k in c("i","p","x")) writeBin(slot(x,k),file.path(out,k),size=4L,endian="little")
