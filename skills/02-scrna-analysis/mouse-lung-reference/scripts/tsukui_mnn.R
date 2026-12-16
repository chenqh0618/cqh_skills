# Based on Tsukui et al. 2024 (GSE210341), AlveolarLineage/Rcodes/2_integrate_by_MNN.R.
# Start with released demultiplexed counts. Original v3 DoubletFinder calls not in metadata.
# These are re-derived clusters, never author calls.
suppressPackageStartupMessages({library(Seurat);library(data.table);library(Matrix);library(batchelor)})
setDTthreads(1)
set.seed(31415)
root <- normalizePath(commandArgs(TRUE)[1], mustWork=TRUE)
dest <- file.path(root, "reconstructed")
if (file.exists(file.path(root, "manifest.json")) ||
    (dir.exists(dest) && file.exists(file.path(dirname(normalizePath(dest)), "manifest.json"))))
  stop("Read-only reference. Use a separate work directory.")
input <- file.path(root,"raw/GSE210341")
out <- file.path(root,"reconstructed")
loadtab <- function(glob)fread(file.path(input,paste0('GSM6428697_',glob)),header=FALSE)
genes <- loadtab('genes.tsv.gz')[[2]]
ids <- loadtab('barcodes.tsv.gz')[[1]]
md <- read.csv(file.path(input,'GSM6428697_metadata.csv.gz'),row.names=1)
x <- as(readMM(gzfile(file.path(input,'GSM6428697_matrix.mtx.gz'))),'CsparseMatrix')
dimnames(x)<-list(genes,ids)
stopifnot(!anyDuplicated(genes),setequal(ids,rownames(md)))
md <- md[ids,,drop=FALSE]
mt <- Matrix::colSums(x[grep('^mt-',genes),])/Matrix::colSums(x)
ok <- md$nFeature_RNA>200 & md$nFeature_RNA<7500 & mt<.15
print(table(ok))
z <- CreateSeuratObject(x[,ok],meta.data=md[ok,,drop=FALSE],min.cells=3)
rm(x);gc()
z <- NormalizeData(z,verbose=FALSE)
z <- FindVariableFeatures(z,nfeatures=2000,verbose=FALSE)
picked <- VariableFeatures(z)
M <- LayerData(z,assay='RNA',layer='data')[picked,]
u <- factor(z$sample,levels=unique(z$sample))
message("MNN")
model <- fastMNN(M,batch=u,d=50,k=20,auto.merge=FALSE)
v <- reducedDim(model,"corrected")
rownames(v)<-colnames(model)
stopifnot(setequal(rownames(v),colnames(z)))
v<-v[colnames(z),]
fit <- function(d,res) {
 graph <- FindNeighbors(v[,seq_len(d)],verbose=FALSE,k.param=20)$snn
 lab <- FindClusters(graph,resolution=res,random.seed=31415,verbose=FALSE)[[1]]
 setNames(as.character(lab),rownames(graph))
}
first <- fit(35,.8)
second <- fit(38,.3)
stopifnot(setequal(names(second),colnames(z)))
print(table(first,second))
fwrite(data.table(cell_id=paste0('GSE210341|',ids), first=first[ids], local_cluster=ifelse(ok,paste0('M',second[ids]),'excluded_qc')),
 file.path(out,'GSE210341.mnn.tsv.gz'),sep='\t')
writeLines(picked,file.path(out,'GSE210341.features.txt'))
