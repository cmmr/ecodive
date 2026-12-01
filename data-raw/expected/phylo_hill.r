# Writes tests/full/expected/phylo_hill.rds: reference values of the
# phylogenetic Hill numbers, Allen's phylogenetic entropy, balance-weighted
# PD and Rao's quadratic entropy, for test-phylo_hill.r, so that the tests
# need no reference package.
#
# Run from the package root, with ecodive and the references installed:
#
#     Rscript data-raw/expected/phylo_hill.r inputs   # trees and counts
#     python data-raw/expected/phylo_hill.py          # scikit-bio's values
#     Rscript data-raw/expected/phylo_hill.r          # folds everything in
#
# References:
# * scikit-bio 0.7.4 (BSD-3): phydiv(rooted=False, weight=w) for w in
#   False, 0.25, 0.5, True (bwpd()), phydiv(rooted=True, weight=False) and
#   faith_pd(). Values are hexadecimal floats, read back exactly.
# * entropart 1.6-16 (GPL; output only): ChaoPD(Ps, q, tree, Normalize =
#   FALSE) for q in 0, 0.5, 1, 2, 3 (and Normalize = TRUE), and AllenH(Ps,
#   q = 1, tree, Normalize = FALSE).
# * iNEXT.3D 1.0.12 (GPL; output only): ObsAsy3D(diversity = "PD", method =
#   "Observed", PDtype = "PD") and PDtype = "meanPD", q = 0, 1, 2.
# * hilldiv 1.5.1 (GPL; output only, archived from CRAN): hill_div(count,
#   qvalue, tree), on the ultrametric tree only (as its docs require).
# * picante 1.8.4 raoD() and ade4 1.7-24 divc() (GPL; output only), with
#   cophenetic distances, for the conventions of Rao's Q.
#
# The datasets: ex_counts on ex_tree (rooted, not ultrametric); a random
# count table (8 samples, 12 of a tree's 14 tips) on a random ultrametric
# tree (ape::rcoal()), on a random non-ultrametric tree with a polytomy and
# a zero-length branch, and on that tree unrooted (a basal trichotomy).

dir <- file.path('data-raw', 'expected', 'phylo_hill')
dir.create(dir, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(TRUE)

fmt <- function (x) sprintf('%.17g', x)

# A phylo as Newick, lengths with 17 significant digits (read back exactly).
to_newick <- function (tree) {
  ntip <- length(tree$tip.label)
  kids <- split(seq_len(nrow(tree$edge)), factor(tree$edge[, 1], levels = seq_len(ntip + tree$Nnode)))
  lab  <- function (v) if (v <= ntip) tree$tip.label[v] else ''
  rec  <- function (v) {
    e <- kids[[v]]
    if (!length(e)) return (lab(v))
    paste0('(', paste0(vapply(e, function (i)
      paste0(rec(tree$edge[i, 2]), ':', fmt(tree$edge.length[i])), ''), collapse = ','),
      ')', lab(v))
  }
  paste0(rec(setdiff(tree$edge[, 1], tree$edge[, 2])), ';')
}


make_inputs <- function () {

  library(ecodive)
  set.seed(91)
  tips <- paste0('t', 1:14)

  # Ultrametric (full precision: rounding would break it).
  ultra <- ape::rcoal(14, tip.label = tips)

  # Not ultrametric; one internal branch collapsed into a polytomy, and one
  # tip branch of length 0.
  nonu <- ape::rtree(14, tip.label = tips)
  nonu$edge.length <- signif(nonu$edge.length, 6)
  inner <- which(nonu$edge[, 2] > 14 & nonu$edge[, 1] != 15)
  nonu$edge.length[inner[2]] <- 0
  nonu <- ape::di2multi(nonu, tol = 1e-12)
  nonu$edge.length[which(nonu$edge[, 2] <= 14)[3]] <- 0

  unrooted <- ape::unroot(nonu)

  # 8 samples x 12 taxa (t13 and t14 are in the trees only).
  x <- matrix(rnbinom(8 * 12, mu = 30, size = 0.6), 8, 12,
    dimnames = list(paste0('S', 1:8), tips[1:12]))
  x[7, ] <- 0; x[7, 5] <- 17L                # one taxon
  x[8, ] <- c(5, 5, 5, 5, 0, 0, 0, 0, 0, 0, 0, 0)  # ties
  x[x[, 1] == 0 & rowSums(x) == 0, 1] <- 1L

  ex <- ex_counts

  trees <- c(
    ex_tree  = to_newick(ex_tree),
    ultra    = to_newick(ultra),
    nonultra = to_newick(nonu),
    unrooted = to_newick(unrooted) )
  writeLines(paste(names(trees), trees, sep = '\t'), file.path(dir, 'trees.tsv'))
  write.csv(x,  file.path(dir, 'counts.csv'))
  write.csv(ex, file.path(dir, 'ex_counts.csv'))
  cat('Wrote inputs to', dir, '\n')
}

if (identical(args, 'inputs')) {
  make_inputs()
  quit(save = 'no')
}


# ---- Fold in the references -----------------------------------------------

suppressMessages({
  library(ecodive)
  library(ape)
  library(entropart)
  library(iNEXT.3D)
  library(hilldiv)
  library(picante)
  library(ade4)
})

stopifnot(
  packageVersion('entropart') == '1.6.16',
  packageVersion('iNEXT.3D')  == '1.0.12',
  packageVersion('hilldiv')   == '1.5.1',
  packageVersion('picante')   == '1.8.4',
  packageVersion('ade4')      == '1.7.24' )

tr     <- read.delim(file.path(dir, 'trees.tsv'), header = FALSE, col.names = c('name', 'newick'))
trees  <- setNames(tr$newick, tr$name)
counts <- as.matrix(read.csv(file.path(dir, 'counts.csv'), row.names = 1))
ex     <- as.matrix(read.csv(file.path(dir, 'ex_counts.csv'), row.names = 1, check.names = FALSE))
storage.mode(counts) <- storage.mode(ex) <- 'double'

table_for <- function (name) if (name == 'ex_tree') ex else counts
phy       <- lapply(trees, function (nw) ape::read.tree(text = nw))

cat('ultra is ultrametric:', is.ultrametric(phy$ultra), '\n')
cat('nonultra is ultrametric:', is.ultrametric(phy$nonultra), '\n')


# scikit-bio's values (hex floats).
sk <- read.delim(file.path(dir, 'skbio.tsv'), colClasses = 'character')
sk$value <- as.numeric(sk$value)


# entropart: Ps over every tip of the tree (zeros for absent ones), so that
# the tree is not pruned to the sample.
qs <- c(0, 0.5, 1, 2, 3)
entropart_vals <- do.call(rbind, lapply(c('ex_tree', 'ultra', 'nonultra'), function (name) {
  x <- table_for(name)
  t <- phy[[name]]
  do.call(rbind, lapply(rownames(x), function (s) {
    p  <- setNames(rep(0, length(t$tip.label)), t$tip.label)
    p[colnames(x)] <- x[s, ] / sum(x[s, ])
    Ps <- as.ProbaVector(p)
    pres <- p[p > 0]
    rbind(
      data.frame(tree = name, sample = s, metric = 'ChaoPD', q = qs, value = vapply(qs, function (q)
        as.numeric(ChaoPD(Ps, q, t, Normalize = FALSE, Prune = FALSE, CheckArguments = FALSE)), 0)),
      data.frame(tree = name, sample = s, metric = 'ChaoPD_norm', q = qs, value = vapply(qs, function (q)
        as.numeric(ChaoPD(Ps, q, t, Normalize = TRUE, Prune = FALSE, CheckArguments = FALSE)), 0)),
      data.frame(tree = name, sample = s, metric = 'ChaoPD_present', q = qs, value = vapply(qs, function (q)
        as.numeric(ChaoPD(as.ProbaVector(pres), q, t, Normalize = FALSE, CheckArguments = FALSE)), 0)),
      data.frame(tree = name, sample = s, metric = 'AllenH', q = 1,
        value = as.numeric(AllenH(Ps, 1, t, Normalize = FALSE, Prune = FALSE, CheckArguments = FALSE))),
      data.frame(tree = name, sample = s, metric = 'AllenH_present', q = 1,
        value = as.numeric(AllenH(as.ProbaVector(pres), 1, t, Normalize = FALSE, CheckArguments = FALSE))) )
  }))
}))


# iNEXT.3D: species x assemblages; nboot = 0.
inext_vals <- do.call(rbind, lapply(c('ex_tree', 'ultra', 'nonultra'), function (name) {
  x <- table_for(name)
  x <- x[rowSums(x > 0) >= 2, , drop = FALSE]   # iNEXT.3D needs 2+ species
  t <- phy[[name]]
  d <- t(x)
  do.call(rbind, lapply(c('PD', 'meanPD'), function (type) {
    r <- ObsAsy3D(d, diversity = 'PD', q = c(0, 1, 2), datatype = 'abundance',
      method = 'Observed', nboot = 0, PDtree = t, PDtype = type)
    data.frame(tree = name, sample = r$Assemblage, metric = paste0('iNEXT_', type),
      q = r$Order.q, value = r$qPD, reftime = r$Reftime)
  }))
}))


# hilldiv, ultrametric tree only; it needs the table's taxa to be the
# tree's, so the tips absent from the table get rows of zeros.
padded <- matrix(0, length(phy$ultra$tip.label), nrow(counts),
  dimnames = list(phy$ultra$tip.label, rownames(counts)))
padded[colnames(counts), ] <- t(counts)
hilldiv_vals <- do.call(rbind, lapply(c(0, 1, 2), function (q) {
  v <- hill_div(padded, qvalue = q, tree = phy$ultra)
  data.frame(tree = 'ultra', sample = names(v), metric = 'hilldiv', q = q, value = unname(v))
}))


# Rao's Q conventions: picante raoD() on the ultrametric tree; ade4 divc()
# with cophenetic distances, and with their square roots.
coph <- cophenetic(phy$ultra)[colnames(counts), colnames(counts)]
rao  <- raoD(counts, phy$ultra)
dv1  <- divc(as.data.frame(t(counts)), as.dist(coph))
dv2  <- divc(as.data.frame(t(counts)), as.dist(sqrt(coph)))
rao_vals <- rbind(
  data.frame(tree = 'ultra', sample = rownames(counts), metric = 'raoD_Dkk', q = 2, value = unname(rao$Dkk)),
  data.frame(tree = 'ultra', sample = rownames(counts), metric = 'divc',      q = 2, value = dv1[rownames(counts), 1]),
  data.frame(tree = 'ultra', sample = rownames(counts), metric = 'divc_sqrt', q = 2, value = dv2[rownames(counts), 1]) )


ref <- rbind(entropart_vals, inext_vals[, names(entropart_vals)], hilldiv_vals, rao_vals)
rownames(ref) <- NULL

reftime <- unique(inext_vals[, c('tree', 'reftime')])

saveRDS(
  version = 2,
  file    = file.path('tests', 'full', 'expected', 'phylo_hill.rds'),
  object  = list(
    trees   = trees,
    counts  = counts,
    skbio   = sk,
    ref     = ref,
    reftime = reftime ))


# ---- Compare with ecodive (printed; the tests check the same) -------------

rel <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300), na.rm = TRUE)

et <- lapply(trees, read_tree)
for (name in names(et)) {
  x <- table_for(name)
  for (w in c('0', '0.25', '0.5', '1')) {
    s <- sk[sk$tree == name & sk$metric == paste0('bwpd_', w), ]
    v <- suppressWarnings(bwpd(x, et[[name]], theta = as.numeric(w)))[s$sample]
    cat(sprintf('%-9s bwpd theta=%-4s  max rel diff %.3g\n', name, w, rel(v, s$value)))
  }
}
for (name in c('ex_tree', 'ultra', 'nonultra')) {
  x <- table_for(name)
  for (q in qs) {
    r <- ref[ref$tree == name & ref$metric == 'ChaoPD' & ref$q == q, ]
    cat(sprintf('%-9s ChaoPD q=%-3s       max rel diff %.3g\n', name, q, rel(hill_phylo(x, et[[name]], q = q)[r$sample], r$value)))
  }
  r <- ref[ref$tree == name & ref$metric == 'AllenH', ]
  cat(sprintf('%-9s AllenH             max rel diff %.3g\n', name, rel(shannon_phylo(x, et[[name]])[r$sample], r$value)))
}
print(reftime)
print(ref[ref$metric %in% c('iNEXT_PD', 'hilldiv', 'raoD_Dkk', 'divc', 'divc_sqrt') & ref$tree == 'ultra', ])
