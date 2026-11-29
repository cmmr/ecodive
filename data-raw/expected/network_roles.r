# Writes tests/full/expected/network_roles.rds: reference outputs for the
# Zi-Pi roles and natural connectivity of assoc_network(), and for
# assoc_network_vulnerability(), assoc_network_robustness() and
# assoc_cohesion() (plans/network_roles.md).
#
# References, all run for their outputs only (no source of any was read):
#
#   * NetCoMi 1.2.0 (GPL-3; set up as for data-raw/expected/assoc_network.r):
#     netAnalyze()'s natural connectivity.
#   * igraph (GPL-2): global_efficiency().
#   * ggClusterNet 2.00 (no licence; github.com/taowenmicro/ggClusterNet,
#     from the jsDelivr mirror): info.centrality.vertex() (vulnerability),
#     nc() (natural connectivity) and rand.remov.once() (robustness), in
#     R/network_stable.R and R/natural.con.microp.R.
#   * Yuan et al.'s network_robustness_simulation.R (no licence; github.com/
#     Mengting-Maggie-Yuan/warming-network-complexity-stability, tag 1.0):
#     rand.remov.once().
#   * Herren & McMahon's CohesionScript_v1.1 (GPL-2; github.com/cherren8/
#     Cohesion).
#   * bctpy 0.6.1 (GPL-3) and NetworkX 3.7 (BSD-3), through
#     data-raw/expected/network_roles.py.
#
# The ggClusterNet and Yuan et al. files define functions among other
# top-level code; only the function definitions are evaluated (load_fns()
# below picks them out of the parsed file without printing them), and the
# functions are called as their Rd pages and names describe. The cohesion
# script is run whole, with its four parameter assignments (top-level
# expressions 4 to 7: pers.cutoff, iter, tax.shuffle, use.custom.cors)
# replaced by ours, read.csv() returning our tables in the order the script
# asks for them, and its hist() and print() silenced. The script's
# variables are then read from its environment.
#
# Run from the package root, with the three downloads in REF_DIR
# (ggc/R/*.R, yuan/network_robustness_simulation.R,
# cohesion/CohesionScript_v1.1), NetCoMi, igraph and ecodive installed:
#
#     Rscript data-raw/expected/network_roles.r REF_DIR
#     python data-raw/expected/network_roles.py
#     Rscript data-raw/expected/network_roles.r REF_DIR
#
# The first run writes the graphs for the Python script to
# data-raw/expected/network_roles/; the second folds its outputs in.

suppressMessages({
  library(NetCoMi)
  library(igraph)
  library(ecodive)
})

args    <- commandArgs(TRUE)
ref_dir <- if (length(args)) args[[1]] else stop('Give the directory of the downloads.')
out_dir <- file.path('data-raw', 'expected', 'network_roles')
dir.create(out_dir, showWarnings = FALSE)

load_fns <- function (f, env) {
  for (e in parse(f, keep.source = FALSE))
    if (is.call(e) && as.character(e[[1]]) %in% c('<-', '=') && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name('function')))
      eval(e, env)
  invisible(env)
}
GGC  <- new.env()
for (f in list.files(file.path(ref_dir, 'ggc', 'R'), full.names = TRUE)) load_fns(f, GGC)
YUAN <- new.env()
load_fns(file.path(ref_dir, 'yuan', 'network_robustness_simulation.R'), YUAN)

run_cohesion <- function (tab, pers, iter, tax_shuffle, custom = NULL, seed = 1) {
  ex    <- parse(file.path(ref_dir, 'cohesion', 'CohesionScript_v1.1'), keep.source = FALSE)
  env   <- new.env(parent = globalenv())
  queue <- list(tab, custom)
  env$read.csv <- function (...) { r <- queue[[1]]; queue[[1]] <<- NULL; r }
  env$hist     <- function (...) invisible(NULL)
  env$print    <- function (...) invisible(NULL)
  set.seed(seed)
  for (k in seq_along(ex)) {
    if (k == 4) { env$pers.cutoff     <- pers;            next }
    if (k == 5) { env$iter            <- iter;            next }
    if (k == 6) { env$tax.shuffle     <- tax_shuffle;     next }
    if (k == 7) { env$use.custom.cors <- !is.null(custom); next }
    suppressWarnings(eval(ex[[k]], env))
  }
  env
}

hex_write <- function (m, file) {
  write.table(
    matrix(sprintf('%a', m), nrow(m)), file, sep = ',', quote = FALSE,
    row.names = FALSE, col.names = FALSE )
}

mk <- function (n, D) {
  b <- matrix(rnorm(n * D), n, D)
  for (i in seq_len(D %/% 2)) {
    a <- sample(D, 2)
    b[, a[2]] <- b[, a[2]] + b[, a[1]] * runif(1, -1.5, 1.5)
  }
  m <- cor(b)
  dimnames(m) <- list(paste0('T', 1:D), paste0('T', 1:D))
  m
}


#--------------------------------------------------------------------------
# 1. Networks: natural connectivity (NetCoMi), Zi-Pi (bctpy, in Python),
#    efficiency and vulnerability (igraph, ggClusterNet, NetworkX).
#--------------------------------------------------------------------------
set.seed(20261129)
settings <- list(
  list(D = 10, thresh = 0.3,  sign = 'signed',   wdeg = FALSE),
  list(D = 15, thresh = 0.25, sign = 'unsigned', wdeg = TRUE),
  list(D = 20, thresh = 0.2,  sign = 'signed',   wdeg = FALSE),
  list(D = 25, thresh = 0.3,  sign = 'positive', wdeg = FALSE),
  list(D = 30, thresh = 0.2,  sign = 'signed',   wdeg = TRUE),
  list(D = 30, thresh = 0.15, sign = 'unsigned', wdeg = FALSE) )
diss <- c(signed = 'signed', unsigned = 'unsigned', positive = 'signedPos')

networks <- lapply(seq_along(settings), function (i) {
  s <- settings[[i]]
  A <- mk(sample(30:60, 1), s$D)
  args <- list(threshold = s$thresh, sign = s$sign, weighted_degree = s$wdeg)
  net  <- do.call(assoc_network, c(list(A), args))

  nc <- sapply(c(TRUE, FALSE), function (norm) {
    nn <- suppressMessages(netConstruct(
      data = A, dataType = 'correlation', sparsMethod = 'threshold',
      thresh = s$thresh, dissFunc = diss[[s$sign]], verbose = 0 ))
    pr <- suppressMessages(netAnalyze(
      nn, graphlet = FALSE, gcmHeat = FALSE, verbose = 0, connectivity = FALSE,
      weightDeg = s$wdeg, normNatConnect = norm ))
    pr$globalProps$natConnect1
  })

  # The graph of the linked features (in the network's order).
  feats <- net$nodes$feature
  lk    <- feats[feats %in% c(net$edges$from, net$edges$to)]
  g     <- graph_from_data_frame(net$edges[, c('from', 'to')], directed = FALSE, vertices = lk)
  gd    <- g
  E(gd)$weight <- net$edges$distance
  vul_hops <- suppressWarnings(GGC$info.centrality.vertex(g))
  e0  <- global_efficiency(gd)
  vul_dist <- sapply(seq_along(lk), function (v) (e0 - global_efficiency(delete_vertices(gd, v))) / e0)

  # For bctpy: the weighted adjacency (s) of every feature, and the
  # modules (each cluster-0 feature its own).
  W <- matrix(0, length(feats), length(feats))
  ij <- cbind(match(net$edges$from, feats), match(net$edges$to, feats))
  W[ij] <- W[ij[, 2:1]] <- net$edges$similarity
  cl  <- net$nodes$cluster
  mod <- ifelse(cl > 0, cl, max(cl) + seq_along(cl))
  hex_write(W, file.path(out_dir, sprintf('adj_%d.csv', i)))
  writeLines(as.character(mod), file.path(out_dir, sprintf('mod_%d.csv', i)))

  list(
    A = A, args = args, cluster = cl,
    natconn = c(normalised = nc[[1]], raw = nc[[2]]),
    efficiency = c(hops = global_efficiency(g), distance = e0),
    vulnerability_hops = vul_hops, vulnerability_distance = vul_dist,
    linked = lk )
})


#--------------------------------------------------------------------------
# 2. Robustness: rand.remov.once() of Yuan et al. and of ggClusterNet, on
#    given removals (their random draws, reproduced with the same seed:
#    sample(1:N, round(N * f)) after set.seed(seed), which matched every
#    one of 1,600 calls when checked), and ggClusterNet's nc() of what
#    remains.
#--------------------------------------------------------------------------
set.seed(20261130)
robustness <- lapply(1:3, function (i) {
  n <- 30; D <- c(12, 18, 24)[[i]]
  basis <- matrix(rnorm(n * D), n, D)
  for (k in seq_len(D %/% 2)) {
    a <- sample(D, 2)
    basis[, a[2]] <- basis[, a[2]] + basis[, a[1]] * runif(1, -1.5, 1.5)
  }
  counts <- matrix(rpois(n * D, exp(basis + 3)), n, D, dimnames = list(NULL, paste0('T', 1:D)))
  A   <- cor(log1p(counts))
  net <- assoc_network(A, threshold = c(0.3, 0.25, 0.3)[[i]])

  feats <- net$nodes$feature
  lk    <- feats[feats %in% c(net$edges$from, net$edges$to)]
  N     <- length(lk)
  M     <- matrix(0, N, N)
  ij    <- cbind(match(net$edges$from, lk), match(net$edges$to, lk))
  M[ij] <- M[ij[, 2:1]] <- net$edges$association
  rel   <- counts / rowSums(counts)
  sp_ra <- colMeans(rel)[lk]

  runs <- list()
  for (seed in 1:12) for (f in c(0.2, 0.5, 0.8)) for (w in c(TRUE, FALSE)) {
    set.seed(seed); yuan <- YUAN$rand.remov.once(M, f, sp_ra, w)
    set.seed(seed); ggc  <- GGC$rand.remov.once(M, f, sp_ra, w)
    set.seed(seed); rm   <- sample(1:N, round(N * f))
    keep <- setdiff(seq_len(N), rm)
    nc   <- GGC$nc((M[keep, keep, drop = FALSE] != 0) * 1)
    runs[[length(runs) + 1L]] <- list(
      seed = seed, fraction = f, weighted = w, removed = rm,
      yuan = yuan, ggc = ggc, nc = nc )
  }
  list(counts = counts, A = A, threshold = c(0.3, 0.25, 0.3)[[i]], linked = lk, runs = runs)
})


#--------------------------------------------------------------------------
# 3. Cohesion: CohesionScript v1.1 on two tables. The custom-matrix route
#    is deterministic; the null route's medians are R's random draws, and
#    are compared in distribution.
#--------------------------------------------------------------------------
set.seed(20261201)
cohesion <- lapply(1:2, function (i) {
  n <- c(30, 40)[[i]]; D <- c(12, 20)[[i]]
  basis <- matrix(rnorm(n * D), n, D)
  for (k in seq_len(D %/% 2)) {
    a <- sample(D, 2)
    basis[, a[2]] <- basis[, a[2]] + basis[, a[1]] * runif(1, -1.5, 1.5)
  }
  counts <- matrix(rpois(n * D, exp(basis + 2)), n, D, dimnames = list(NULL, paste0('T', 1:D)))
  counts[sample(n * D, n * D %/% 6)] <- 0
  counts[, D] <- 0
  counts[1:3, D] <- 5                    # In 3 samples: dropped by persistence 0.1.
  pers <- c(0.1, 0.2)[[i]]

  # A custom matrix: rounded correlations of the relative abundances.
  rel <- counts / rowSums(counts)
  R   <- round(cor(rel), 4)
  diag(R) <- 1

  custom <- run_cohesion(as.data.frame(counts), pers, 5, TRUE, as.data.frame(R))
  nulls  <- lapply(c(TRUE, FALSE), function (ts) {
    e <- run_cohesion(as.data.frame(counts), pers, 200, ts, seed = 10 + i)
    list(
      expected = unname(e$med.tax.cors),
      positive = unname(e$output[['Positive Connectedness']]),
      negative = unname(e$output[['Negative Connectedness']]) )
  })
  names(nulls) <- c('taxa_shuffle', 'row_shuffle')

  list(
    counts = counts, persistence = pers, R = R,
    kept = colnames(custom$d),
    custom = list(
      positive = unname(custom$output[['Positive Connectedness']]),
      negative = unname(custom$output[['Negative Connectedness']]),
      cohesion_positive = as.vector(custom$output[['Positive Cohesion']]),
      cohesion_negative = as.vector(custom$output[['Negative Cohesion']]) ),
    null = nulls )
})


#--------------------------------------------------------------------------
# 4. bctpy and NetworkX (from network_roles.py), if it has run.
#--------------------------------------------------------------------------
read_hex <- function (file) {
  m <- as.matrix(read.csv(file, header = FALSE, colClasses = 'character'))
  matrix(as.numeric(m), nrow(m))
}
for (i in seq_along(networks)) {
  f <- file.path(out_dir, sprintf('bct_%d.csv', i))
  if (!file.exists(f)) next
  b <- read_hex(f)   # columns: Z, P (binary), Z, P (weighted)
  networks[[i]]$bct <- list(
    z_binary = b[, 1], p_binary = b[, 2], z_weighted = b[, 3], p_weighted = b[, 4] )
  networks[[i]]$networkx_efficiency <- read_hex(file.path(out_dir, sprintf('nx_%d.csv', i)))[1, 1]
}

if (is.null(networks[[1]]$bct)) {
  message('Now run: python data-raw/expected/network_roles.py; then this script again.')
} else {
  saveRDS(
    list(networks = networks, robustness = robustness, cohesion = cohesion),
    file.path('tests', 'full', 'expected', 'network_roles.rds'), version = 2 )
}
