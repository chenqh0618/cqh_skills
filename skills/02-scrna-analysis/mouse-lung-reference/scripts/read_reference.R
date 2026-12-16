# Use the same host file as configure_reference.py, also when R runs without Python.
.mlr_root <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  if (length(files)) dirname(dirname(normalizePath(files[[length(files)]]))) else
    path.expand("~/.agents/skills/mouse-lung-reference")
})

resolve_mouse_lung_reference <- function(path = NULL, version = NULL) {
  if (!is.null(version)) {
    version <- sub("^v", "", as.character(version))
    stopifnot(length(version) == 1, grepl("^[a-zA-Z0-9_.-]+$", version),
              !grepl("..", version, fixed = TRUE), version != ".")
  }
  binding <- NULL
  if (is.null(path) || !nzchar(path)) path <- Sys.getenv("MOUSE_LUNG_REFERENCE_DIR")
  if (!nzchar(path)) {
    host <- unname(Sys.info()[["nodename"]])
    stopifnot(grepl("^[a-zA-Z0-9_.-]+$", host), !host %in% c(".", ".."))
    home <- Sys.getenv("XDG_CONFIG_HOME")
    if (!nzchar(home)) home <- "~/.config"
    home <- path.expand(home)
    if (!grepl("^/|^[A-Za-z]:[/\\\\]", home)) stop("XDG_CONFIG_HOME must be absolute")
    cfg <- file.path(home, "mouse-lung-reference", "hosts", paste0(host, ".json"))
    if (file.exists(cfg) || isTRUE(nzchar(Sys.readlink(cfg), keepNA = TRUE))) {
      binding <- jsonlite::read_json(cfg)
      if (!identical(binding$host, host) || !isTRUE(binding$schema == 1) ||
          !is.character(binding$path) || length(binding$path) != 1 ||
          !grepl("^/|^[A-Za-z]:[/\\\\]", binding$path)) stop("Invalid reference configuration: ", cfg)
      path <- binding$path
    } else {
      path <- file.path(Sys.getenv("MOUSE_LUNG_REFERENCE_SKILL", .mlr_root), "references")
    }
  }
  if (is.null(binding)) {
    if (basename(path) == "manifest.json") path <- dirname(path)
    if (!file.exists(file.path(path, "manifest.json"))) {
      path <- file.path(path, paste0("v", if (is.null(version)) "1.0" else version))
    }
  }
  path <- normalizePath(path, mustWork = TRUE)
  manifest_file <- file.path(path, "manifest.json")
  manifest <- jsonlite::read_json(manifest_file)
  sha <- digest::digest(file = manifest_file, algo = "sha256")
  stopifnot(identical(manifest$species, "Mus musculus"), isTRUE(manifest$schema == 1),
            is.character(manifest$version), length(manifest$version) == 1, nzchar(manifest$version),
            is.null(version) || identical(version, manifest$version))
  if (!is.null(binding)) {
    dirs <- c("raw", "processed", "provenance", "sample_profiles", "reconstructed", "calibration")
    checksum <- function(name) digest::digest(file = file.path(path, name), algo = "sha256")
    if (!identical(path, binding$path) || !identical(manifest$version, binding$version) ||
        !identical(sha, binding$manifest_sha256) || !all(dir.exists(file.path(path, dirs))) ||
        !identical(checksum("SHA256SUMS"), binding$checksums_sha256) ||
        !identical(checksum("matrices.tsv"), binding$matrices_sha256)) {
      stop("Configured full reference changed. Check the mount or run configure_reference.py set/unset.")
    }
    files <- read.delim(file.path(path, "matrices.tsv"), quote = "", comment.char = "")$path
    if (!length(files) || !all(file.exists(file.path(path, files)))) stop("Missing reference matrices")
  }
  list(path = path, manifest = manifest, manifest_sha256 = sha)
}

# TSV.GZ uses genes by profile.
read_mouse_lung_reference <- function(path=NULL, version=NULL, study=NULL, celltype=NULL,
                                      matrices=FALSE, model=NULL, grade=NULL) {
  ref <- resolve_mouse_lung_reference(path, version)
  path <- ref$path
  manifest <- ref$manifest
  read_tsv <- function(name) {
    file <- file.path(path,name)
    stopifnot(identical(digest::digest(file=file,algo="sha256"), manifest$files[[name]]$sha256))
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
  list(version=manifest$version,registry=registry,support=support[support$id%in%ids,,drop=FALSE],
       centroids=z,path=path,manifest_sha256=ref$manifest_sha256)
}
