# Writes tests/full/expected/coda_dendrogram.rds: inputs and the outputs of
# compositions::CoDaDendrogram(), so that test-coda_dendrogram.r needs no
# reference package.
#
# Run from the package root, with the references installed:
#
#     R_LIBS=<lib> Rscript data-raw/expected/coda_dendrogram.r
#
# References (outputs only; ecodive's code was written without reading
# theirs):
#   * compositions 2.0.9 (GPL >= 2): CoDaDendrogram(acomp(x), signary =,
#     type = 'lines', range = c(-4, 4)) for a partition given as a sign
#     matrix, and mergetree = for an hclust() merge. Its drawing is recorded
#     (recordPlot()) and every segment it draws is kept: each balance's
#     axis (horizontal), its variance bar (vertical, from the axis at the
#     mean up to the parent's axis) and the leaves' lines. Its balances are
#     ilr(acomp(x), V = gsi.buildilrBase(signary)).
#   * ape 5.8-1 (GPL >= 2): rtree() for a random tree.
#
# Fields of the .rds: a named list of cases, each list(x (samples x
# features, positive), sbp ((D - 1) x D, the partition given to
# compositions, rows as in its signary's columns), merge (the hclust()
# merge given as mergetree, or NULL), tree (a phylo, or NULL), balances
# (compositions' ilr coordinates, samples x (D - 1), columns as sbp's
# rows), mean, var (theirs, per balance), segments (a matrix with columns
# x0, y0, x1, y1: every segment CoDaDendrogram() drew, in its orientation:
# features at x = 1..D, heights up)).

suppressPackageStartupMessages({
  library(compositions)
  library(ape)
})
stopifnot(packageVersion('compositions') == '2.0.9',
          packageVersion('ape') == '5.8.1')


# compositions' drawing, as segments.
segments_of <- function (x, ...) {
  grDevices::pdf(NULL)
  grDevices::dev.control('enable')
  CoDaDendrogram(acomp(x), type = 'lines', range = c(-4, 4), ...)
  rp <- grDevices::recordPlot()
  grDevices::dev.off()
  seg <- Filter(function (e) grepl('C_segments', deparse(e[[2L]][[1L]])[1L]), rp[[1L]])
  do.call(rbind, lapply(seg, function (e) {
    a <- e[[2L]]
    cbind(x0 = a[[2L]], y0 = a[[3L]], x1 = a[[4L]], y1 = a[[5L]]) }))
}

one_case <- function (x, sbp = NULL, merge = NULL, tree = NULL) {
  if (!is.null(merge)) {
    seg <- segments_of(x, mergetree = merge)
    sbp <- t(gsi.merge2signary(merge))
  }
  else {
    seg <- segments_of(x, signary = t(sbp))
  }
  colnames(sbp) <- colnames(x)
  b <- unclass(ilr(acomp(x), V = gsi.buildilrBase(t(sbp))))
  attributes(b) <- list(dim = dim(b))
  list(
    x = x, sbp = sbp, merge = merge, tree = tree, balances = b,
    mean = colMeans(b), var = apply(b, 2L, stats::var), segments = seg )
}

# The SBP of a binary phylo: one row per internal node (in node order), the
# first child's tips +1, the second's -1.
tree_sbp <- function (phy) {
  D    <- length(phy$tip.label)
  tips <- vector('list', D + phy$Nnode)
  for (i in seq_len(D)) tips[[i]] <- i
  for (v in rev(unique(phy$edge[, 1L])))
    tips[[v]] <- unlist(tips[phy$edge[phy$edge[, 1L] == v, 2L]])
  t(vapply(D + seq_len(phy$Nnode), function (v) {
    k <- phy$edge[phy$edge[, 1L] == v, 2L]
    r <- numeric(D)
    r[tips[[k[[1L]]]]] <-  1
    r[tips[[k[[2L]]]]] <- -1
    r }, numeric(D)))
}


cases <- list()


# --- The plan's 5-part example ----------------------------------------------

set.seed(1)
x <- matrix(
  exp(rnorm(30 * 5, sd = c(1, 0.5, 2, 1, 0.3))), 30, 5, byrow = TRUE,
  dimnames = list(sprintf('S%02d', 1:30), c('a', 'b', 'c', 'd', 'e')) )
cases$five <- one_case(x, rbind(
  c(1,  1, -1, -1, -1),
  c(1, -1,  0,  0,  0),
  c(0,  0,  1, -1, -1),
  c(0,  0,  0,  1, -1) ))


# --- Pawlowsky-Glahn & Egozcue (2011): Table 1 and Table 2 -----------------

food <- utils::read.delim(text = '
RM	WM	E	M	F	C	S	N	FV	group	country
10.1	1.4	0.5	8.9	0.2	42.3	0.6	5.5	1.7	E	Albania
8.9	14.0	4.3	19.9	2.1	28.0	3.6	1.3	4.3	W	Austria
13.5	9.3	4.1	17.5	4.5	26.6	5.7	2.1	4.0	W	Belgium
7.8	6.0	1.6	8.3	1.2	56.7	1.1	3.7	4.2	E	Bulgaria
9.7	11.4	2.8	12.5	2.0	34.3	5.0	1.1	4.0	E	Check Rep.
10.6	10.8	3.7	25.0	9.9	21.9	4.8	0.7	2.4	W	Denmark
9.5	4.9	2.7	33.7	5.8	26.3	5.1	1.0	1.4	W	Finland
18.0	9.9	3.3	19.5	5.7	28.1	4.8	2.4	6.5	W	France
9.3	4.6	2.1	16.6	3.0	43.6	6.4	3.4	2.9	E	FSU
8.4	11.6	3.7	11.1	5.4	24.6	6.5	0.8	3.6	E	Germany (E)
11.4	12.5	4.1	18.8	3.4	18.6	5.2	1.5	3.8	W	Germany (W)
10.2	3.0	2.8	17.6	5.9	41.7	2.2	7.8	6.5	W	Greece
5.3	12.4	2.9	9.7	0.3	40.1	4.0	5.4	4.2	E	Hungary
13.9	10.0	4.7	25.8	2.2	24.0	6.2	1.6	2.9	W	Ireland
9.0	5.1	2.9	13.7	3.4	36.8	2.1	4.3	6.7	W	Italy
9.4	4.7	2.7	23.3	9.7	23.0	4.6	1.6	2.7	W	Norway
6.9	10.2	2.7	19.3	3.0	36.1	5.9	2.0	6.6	E	Poland
6.2	3.7	1.1	4.9	14.2	27.0	5.9	4.7	7.9	W	Portugal
6.2	6.3	1.5	11.1	1.0	49.6	3.1	5.3	2.8	E	Rumania
7.1	3.4	3.1	8.6	7.0	29.2	5.7	5.9	7.2	W	Spain
9.9	7.8	3.5	24.7	7.5	19.5	3.7	1.4	2.0	W	Sweden
13.1	10.1	3.1	23.8	2.3	25.6	2.8	2.4	4.9	W	Switzerland
9.5	13.6	3.6	23.4	2.5	22.4	4.2	1.8	3.7	W	The Netherlands
17.4	5.7	4.7	20.6	4.3	24.3	4.7	3.4	3.3	W	United Kingdom
4.4	5.0	1.2	9.5	0.6	55.9	3.0	5.7	3.2	E	Yugoslavia
', check.names = FALSE, stringsAsFactors = FALSE)
x <- as.matrix(food[, 1:9])
rownames(x) <- food$country
food_sbp <- rbind(
  c(1,  1,  1,  1,  1, -1, -1, -1, -1),
  c(1,  1, -1, -1,  1,  0,  0,  0,  0),
  c(1,  1,  0,  0, -1,  0,  0,  0,  0),
  c(1, -1,  0,  0,  0,  0,  0,  0,  0),
  c(0,  0,  1, -1,  0,  0,  0,  0,  0),
  c(0,  0,  0,  0,  0,  1,  1, -1, -1),
  c(0,  0,  0,  0,  0,  1, -1,  0,  0),
  c(0,  0,  0,  0,  0,  0,  0,  1, -1) )
cases$food <- one_case(x, food_sbp)
cases$food$group <- food$group

# Each group alone (the paper's Figure 1 overlays West, bold, and East).
for (g in c('W', 'E'))
  cases[[paste0('food_', g)]] <- one_case(x[food$group == g, ], food_sbp)


# --- An SBP whose rows and columns are not in preorder ----------------------

set.seed(2)
x <- matrix(exp(rnorm(20 * 7, sd = 1.5)), 20, 7, dimnames = list(NULL, LETTERS[1:7]))
cases$scrambled <- one_case(x, rbind(
  c( 0,  0,  1,  0, -1,  0,  0),
  c( 1, -1, -1,  1, -1, -1,  1),
  c(-1,  0,  0,  1,  0,  0,  1),
  c( 0,  1,  1,  0,  1, -1,  0),
  c( 0,  1, -1,  0, -1,  0,  0),
  c( 0,  0,  0,  1,  0,  0, -1) ))


# --- Ward clustering, given as a merge tree --------------------------------

set.seed(3)
x <- matrix(exp(rnorm(25 * 8, sd = 1)), 25, 8, dimnames = list(NULL, paste0('F', 1:8)))
x[, 2] <- x[, 1] * exp(rnorm(25, sd = 0.2))
x[, 5] <- x[, 4] * exp(rnorm(25, sd = 0.3))
lx  <- log(x)
tau <- outer(1:8, 1:8, Vectorize(function (i, j) stats::var(lx[, i] - lx[, j])))
hc  <- stats::hclust(stats::as.dist(sqrt(tau)), 'ward.D2')
cases$ward <- one_case(x, merge = hc$merge)


# --- A random tree ----------------------------------------------------------

set.seed(4)
phy <- rtree(12, tip.label = paste0('t', 1:12))
phy$node.label <- paste0('N', 1:11)
x <- matrix(exp(rnorm(15 * 12)), 15, 12, dimnames = list(NULL, paste0('t', 12:1)))
sbp <- tree_sbp(phy)
colnames(sbp) <- phy$tip.label
cases$tree <- one_case(x, sbp[, colnames(x)], tree = phy)


saveRDS(cases, 'tests/full/expected/coda_dendrogram.rds', version = 2)
