# Use the same host file as configure_reference.py, also when R runs without Python.
.hlr_root <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  if (length(files)) dirname(dirname(normalizePath(files[[length(files)]]))) else
    path.expand("~/.agents/skills/human-lung-reference")
})

resolve_human_lung_reference <- function(path = NULL, version = NULL) {
  if (!is.null(version)) {
    version <- sub("^v", "", as.character(version))
    stopifnot(length(version) == 1, grepl("^[a-zA-Z0-9_.-]+$", version),
              !grepl("..", version, fixed = TRUE), version != ".")
  }
  binding <- NULL
  if (is.null(path) || !nzchar(path)) path <- Sys.getenv("HUMAN_LUNG_REFERENCE_DIR")
  if (!nzchar(path)) {
    host <- unname(Sys.info()[["nodename"]])
    stopifnot(grepl("^[a-zA-Z0-9_.-]+$", host), !host %in% c(".", ".."))
    home <- Sys.getenv("XDG_CONFIG_HOME")
    if (!nzchar(home)) home <- "~/.config"
    home <- path.expand(home)
    if (!grepl("^/|^[A-Za-z]:[/\\\\]", home)) stop("XDG_CONFIG_HOME must be absolute")
    cfg <- file.path(home, "human-lung-reference", "hosts", paste0(host, ".json"))
    if (file.exists(cfg) || isTRUE(nzchar(Sys.readlink(cfg), keepNA = TRUE))) {
      binding <- jsonlite::read_json(cfg)
      if (!identical(binding$host, host) || !isTRUE(binding$schema == 1) ||
          !is.character(binding$path) || length(binding$path) != 1 ||
          !grepl("^/|^[A-Za-z]:[/\\\\]", binding$path)) stop("Invalid reference configuration: ", cfg)
      path <- binding$path
    } else {
      path <- file.path(Sys.getenv("HUMAN_LUNG_REFERENCE_SKILL", .hlr_root), "references")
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
  stopifnot(identical(manifest$species, "Homo sapiens"), isTRUE(manifest$schema == 1),
            is.character(manifest$version), length(manifest$version) == 1, nzchar(manifest$version),
            is.null(version) || identical(version, manifest$version))
  if (!is.null(binding)) {
    dirs <- c("raw", "processed", "provenance", "sample_profiles", "calibration")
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


# Keep characters including "NA", original source labels and integer-like donor IDs intact.
read_human_lung_reference <- function(path=NULL, version=NULL, study=NULL, celltype=NULL, matrices=FALSE,
                                      model=NULL, grade=NULL, stage=NULL, condition=NULL, smoking=NULL,
                                      site=NULL, assay=NULL, tumor=NULL, severity=NULL, donor_id=NULL,
                                      quit_year=NULL, quit_basis=NULL, unit_type=NULL,
                                      quit_min_months=NULL, quit_max_months=NULL, gene=NULL, cellclass=NULL, kind=NULL) {
  ref <- resolve_human_lung_reference(path, version)
  manifest <- ref$manifest
  if (identical(manifest$distribution, "public-aggregate") && !is.null(donor_id)) {
    stop("A local donor-level reference is required for donor_id")
  }
  read_tsv <- function(name, cols=NA) {
    file <- file.path(ref$path,name)
    stopifnot(identical(digest::digest(file=file,algo="sha256"), manifest$files[[name]]$sha256))
    read.delim(file,check.names=FALSE,quote="",stringsAsFactors=FALSE,comment.char="",colClasses=cols,
               na.strings="",fileEncoding="UTF-8")
  }
  registry <- read_tsv("registry.tsv.gz","character")
  support <- read_tsv("support.tsv.gz","character")
  hit <- function(x, vals) tolower(x) %in% tolower(vals)
  multi <- function(x, vals) vapply(strsplit(x,"|",fixed=TRUE),function(v)any(hit(v,vals)),logical(1))
  for (k in c("stage","model","grade","cellclass","kind")) {
    vals <- get(k,inherits=FALSE)
    if (length(vals)) registry <- registry[hit(registry[[k]],vals),,drop=FALSE]
  }
  if (length(study)) registry <- registry[hit(registry$study,study) | hit(registry$dataset,study) |
                                            multi(registry$accessions,study),,drop=FALSE]
  if (length(celltype)) registry <- registry[multi(registry$parents,celltype) | multi(registry$aliases,celltype) |
                                              hit(registry$cellclass,celltype),,drop=FALSE]
  if (length(gene)) registry <- registry[multi(registry$positive,gene)|multi(registry$negative,gene),,drop=FALSE]
  filtered <- FALSE
  for (k in c("condition","smoking","tumor","assay","severity","donor_id","quit_year","quit_basis","unit_type")) {
    vals <- get(k,inherits=FALSE)
    if (length(vals)) {
      filtered <- TRUE
      support <- support[hit(support[[k]],vals),,drop=FALSE]
    }
  }
  if (length(site)) {
    filtered <- TRUE
    support <- support[Reduce("|", lapply(tolower(site),function(s)grepl(s,tolower(support$site),fixed=TRUE))),,drop=FALSE]
  }
  if (length(quit_min_months)||length(quit_max_months)) {
    filtered <- TRUE
    lim <- c(quit_min_months,quit_max_months)
    stopifnot(is.numeric(lim),all(is.finite(lim)),all(lim>=0),length(quit_min_months)<=1,length(quit_max_months)<=1)
    if (length(lim)==2) stopifnot(lim[1]<=lim[2])
    months <- suppressWarnings(as.numeric(support$quit_months))
    keep <- is.finite(months)
    if (length(quit_min_months)) keep <- keep & months>=quit_min_months
    if (length(quit_max_months)) keep <- keep & months<=quit_max_months
    support <- support[keep,,drop=FALSE]
  }
  if (filtered) registry <- registry[registry$id%in%support$id,,drop=FALSE]
  ids <- registry$id
  if (anyDuplicated(ids)) stop("Duplicate reference ID")
  for (k in c("cells","blocks","donors")) registry[[k]] <- as.integer(registry[[k]])
  for (k in c("cells","blocks")) support[[k]] <- as.integer(support[[k]])
  z <- NULL
  if (matrices) {
    tbl <- read_tsv("centroids.tsv.gz")
    keep <- intersect(ids,colnames(tbl))
    z <- as.matrix(tbl[,keep,drop=FALSE])
    rownames(z) <- tbl$gene
  }
  list(version=manifest$version,registry=registry,support=support[support$id%in%ids,,drop=FALSE],
       centroids=z,path=ref$path,manifest_sha256=ref$manifest_sha256)
}
