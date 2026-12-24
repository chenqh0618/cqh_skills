options(warn=2)
args <- commandArgs(TRUE)
source(file.path(args[1],"scripts","read_reference.R"))
p <- if(length(args)>1) args[2] else NULL
ref <- read_human_lung_reference(path=p,version="1.0",study="GSE173896",stage="adult",
                                 smoking="former",quit_min_months=24,celltype="AT2",matrices=TRUE)
stopifnot(nrow(ref$registry)>0,ncol(ref$centroids)>0,all(ref$support$smoking=="former"),
          all(as.numeric(ref$support$quit_months)>=24),"SFTPC"%in%rownames(ref$centroids),
          nchar(ref$manifest_sha256)==64)
none <- read_human_lung_reference(p,study="GSE173896",condition="COPD",smoking="never")
stopifnot(nrow(none$registry)==0)
print(ref$registry[,c("name","stage","id")])
yr <- read_human_lung_reference(p,study="GSE302339",quit_year="2009",unit_type="donor")
stopifnot(nrow(yr$support)>0,all(yr$support$quit_year=="2009"),
          all(yr$support$quit_months=="unknown"),all(yr$support$quit_basis=="calendar_year_only"))
blank <- read_human_lung_reference(p,study="GSE302339",quit_min_months=0)
stopifnot(nrow(blank$registry)==0)
if(length(args)>2) {
   audit <- data.frame(id=colnames(ref$centroids),
                       SFTPC=as.numeric(ref$centroids["SFTPC",]),
                       AGER=as.numeric(ref$centroids["AGER",]))
   write.table(audit,file=args[3],sep="\t",quote=FALSE,row.names=FALSE)
}
