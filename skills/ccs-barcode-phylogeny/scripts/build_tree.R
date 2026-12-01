# Inputs: method, binary FASTA, output directory, bootstrap replicates, seed.
args <- commandArgs(trailingOnly = TRUE)
method <- args[1]
out <- args[3]
nboot <- as.integer(args[4])
set.seed(as.integer(args[5]))
suppressPackageStartupMessages(library(ape))
cat(R.version.string, "\nape", as.character(packageVersion("ape")), "\n")
lines <- readLines(args[2])
taxa <- substring(lines[seq(1, length(lines), 2)], 2)
seqs <- lines[seq(2, length(lines), 2)]
stopifnot(taxa[1] == "REF", !anyDuplicated(taxa), length(unique(nchar(seqs))) == 1)

if (method == "ml") {
  tree <- read.tree(file.path(out, "tree_ml.treefile"))
  # IQ-TREE's -o displays the outgroup on an unrooted, typically trifurcating Newick.
  if (!is.rooted(tree)) tree <- root(tree, "REF", resolve.root = TRUE, edgelabel = TRUE)
} else {
  suppressPackageStartupMessages(library(phangorn))
  cat("phangorn", as.character(packageVersion("phangorn")), "\n")
  m <- do.call(rbind, strsplit(seqs, "", fixed = TRUE))
  rownames(m) <- taxa
  contrast <- matrix(c(1, 0, 0, 1, 1, 1), nrow = 3, byrow = TRUE,
                     dimnames = list(c("0", "1", "?"), c("0", "1")))
  pd <- phyDat(m, type = "USER", contrast = contrast)
  nj_tree <- function(x) NJ(dist.hamming(x))
  tree <- nj_tree(pd)
  boot_fun <- nj_tree
  if (method == "mp") {
    tree <- pratchet(pd, start = tree, trace = 0, all = FALSE, maxit = 1000, k = 10)
    tree <- acctran(tree, pd)
    boot_fun <- function(x) pratchet(x, start = nj_tree(x), trace = 0,
                                    all = FALSE, maxit = 100, k = 5)
    cat("Parsimony score", parsimony(tree, pd), "\n")
  }
  tree <- root(tree, "REF", resolve.root = TRUE)
  if (nboot > 0) {
    bs <- bootstrap.phyDat(pd, FUN = boot_fun, bs = nboot)
    tree <- plotBS(tree, bs, type = "none")
  }
}

path <- file.path(out, paste0("tree_", method))
write.tree(tree, paste0(path, ".nwk"))
tree <- read.tree(paste0(path, ".nwk"))
stopifnot(!anyDuplicated(tree$tip.label), length(tree$tip.label) == length(taxa),
          setequal(tree$tip.label, taxa), is.rooted(tree))
root_id <- setdiff(tree$edge[, 1], tree$edge[, 2])
stopifnot(match("REF", tree$tip.label) %in% tree$edge[tree$edge[, 1] == root_id, 2])

# Compact overview for large trees. The Newick retains every label and support value.
n <- Ntip(tree)
overview <- n > 200
pdf(paste0(path, ".pdf"), width = 10,
    height = if (overview) 10 else max(5, n * 0.19 + 1.5), useDingbats = FALSE)
par(mar = c(1, 1, 3, if (overview) 1 else 2))
title <- sprintf("%s | %d cells + REF", toupper(method), n - 1)
show_lengths <- !is.null(tree$edge.length) && any(is.finite(tree$edge.length)) &&
                any(tree$edge.length > 0, na.rm = TRUE)
offset <- if (show_lengths) 0.007 * max(node.depth.edgelength(tree)) else 0.08
plot(tree, type = if (overview) "fan" else "phylogram", use.edge.length = show_lengths,
     show.tip.label = !overview, cex = 0.88, font = 1, label.offset = offset,
     main = title, underscore = TRUE,
     no.margin = FALSE)
if (overview) {
  tiplabels("REF", tip = match("REF", tree$tip.label), frame = "none", cex = 0.8, col = "#8C2D04")
} else if (!is.null(tree$node.label)) {
  bs <- suppressWarnings(as.numeric(tree$node.label))
  show <- which(is.finite(bs) & bs >= 50)
  if (length(show)) nodelabels(tree$node.label[show], n + show, frame = "none",
                              adj = c(1.05, -0.2), cex = 0.68, col = "#24536B")
}
invisible(dev.off())
cat("Validated", n, "tips including REF\n")
