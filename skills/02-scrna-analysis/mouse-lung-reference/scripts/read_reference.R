# Read a portable pack or an exact version. TSV.GZ uses genes by profile.
read_mouse_lung_reference <- function(path=Sys.getenv("MOUSE_LUNG_REFERENCE_DIR"), version="1.0",
                                      study=NULL, celltype=NULL, matrices=FALSE, model=NULL, grade=NULL) {
  if (!nzchar(path)) path <- file.path(path.expand(Sys.getenv("MOUSE_LUNG_REFERENCE_SKILL","~/.agents/skills/mouse-lung-reference")),"references")
  version <- sub("^v","",as.character(version))
  stopifnot(grepl("^[[:alnum:]_.-]+$",version),!grepl("..",version,fixed=TRUE))
  if (basename(path)=="manifest.json") path <- dirname(path)
  if (!file.exists(file.path(path,"manifest.json"))) path <- file.path(path,paste0("v",version))
  manifest <- jsonlite::read_json(file.path(path,"manifest.json"))
  stopifnot(identical(version,manifest$version),manifest$species=="Mus musculus",manifest$schema==1)
  read_tsv <- function(name) {
    file <- file.path(path,name)
    stopifnot(digest::digest(file=file,algo="sha256")==manifest$files[[name]]$sha256)
    read.delim(file,check.names=FALSE,quote="",stringsAsFactors=FALSE,comment.char="")
  }
  registry <- read_tsv("registry.tsv.gz")
  if (!is.null(model)) registry <- registry[registry$model%in%model,,drop=FALSE]
  if (!is.null(grade)) registry <- registry[registry$grade%in%grade,,drop=FALSE]
  if (!is.null(study)) registry <- registry[registry$study%in%study,,drop=FALSE]
  if (!is.null(celltype)) registry <- registry[vapply(strsplit(registry$parents,"|",fixed=TRUE),function(x)any(x%in%celltype),logical(1)),,drop=FALSE]
  ids <- registry$id
  if (anyDuplicated(ids)) stop("Duplicate reference ID")
  support <- read_tsv("support.tsv.gz")
  if (matrices) {
    matrix <- read_tsv("centroids.tsv.gz")
    keep <- intersect(ids,colnames(matrix))
    z <- as.matrix(matrix[,keep,drop=FALSE])
    rownames(z)<-matrix$gene
  } else z <- NULL
  list(version=version,registry=registry,support=support[support$id%in%ids,,drop=FALSE],centroids=z)
}
