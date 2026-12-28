# Rscript check_trees.R /path/to/output (development check only)
suppressPackageStartupMessages(library(ape))
base <- commandArgs(trailingOnly=TRUE)[1]
read_tab <- function(name) {
  path <- file.path(base, "tables", name)
  read.delim(if (endsWith(path, ".gz")) gzfile(path) else path, quote="\"",
             check.names=FALSE, comment.char="", stringsAsFactors=FALSE)
}
g <- read_tab("support.tsv")
g <- g[g$state=="built",,drop=FALSE]
members <- read_tab("members.tsv.gz")
load_tree <- function(path) read.tree(file.path(base, path))
# Use independent post-order traversal, with REF on the complement of each split.
splits <- function(tr) {
  tr <- reorder(tr,"postorder")
  nt <- Ntip(tr)
  sets <- vector("list",nt+tr$Nnode)
  sets[seq_len(nt)] <- as.list(tr$tip.label)
  for (i in seq_len(nrow(tr$edge))) {
    p <- tr$edge[i,1]
    child <- tr$edge[i,2]
    sets[[p]] <- c(sets[[p]],sets[[child]])
  }
  inner <- which(tr$edge[,2]>nt)
  inner <- inner[vapply(sets[tr$edge[inner,2]],function(x) length(x)>1 && length(x)<nt-1L,TRUE)]
  clade <- function(x) paste(sort(if("REF" %in% x) setdiff(tr$tip.label,x) else x),collapse=",")
  x <- vapply(sets[tr$edge[inner,2]],clade,"")
  sort(unname(x))
}
errors <- c(0)
for (i in seq_len(nrow(g))) {
  z <- g[i,]
  raw <- load_tree(z$tree_file)
  rooted <- load_tree(z$rooted)
  ultra <- load_tree(z$ultrametric)
  ml <- z$method=="polytomy"
  fit <- if(ml) raw else load_tree(z$fitted)
  topo <- if(ml) rooted else load_tree(z$rooted_topology)
  m <- members[members$id==z$id,,drop=FALSE]
  expect <- sort(c("REF",unique(m$haplotype)))
  n <- length(expect)
  stopifnot(n==z$tips_incl_REF, nrow(m)==z$cells, !is.rooted(raw), !is.rooted(fit))
  for (tree in list(raw,fit,rooted,ultra,topo)) {
    stopifnot(identical(sort(tree$tip.label),expect), identical(splits(tree),splits(raw)),
              length(splits(tree))==z$nodes)
    if(!is.null(tree$edge.length)) stopifnot(all(is.finite(tree$edge.length)&tree$edge.length>=0))
  }
  for(tree in list(rooted,ultra,topo)) {
    stopifnot(is.rooted(tree),match("REF",tree$tip.label) %in% tree$edge[tree$edge[,1]==n+1,2])
    degree <- table(tree$edge[,1])
    stopifnot(min(degree)>=2, max(degree)==z$max_children, sum(degree>2)==z$multifurcations,
              sum(degree-2)==z$unresolved)
  }
  stopifnot(is.null(raw$edge.length)==!ml,is.null(topo$edge.length)==!ml)
  ref <- fit$edge.length[fit$edge[,2]==match("REF",fit$tip.label)]
  errors <- c(errors,max(abs(cophenetic(fit)[expect,expect]-cophenetic(rooted)[expect,expect])),
              max(abs(node.depth.edgelength(ultra)[seq_len(n)]-1)),
              max(abs(rooted$edge.length[rooted$edge[,1]==n+1]-ref/2)))
}
stopifnot(max(errors)<1e-10)
cat(nrow(g),"trees, maximum error",max(errors),"\n")
