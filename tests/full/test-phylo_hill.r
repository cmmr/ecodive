# hill_phylo(), shannon_phylo(), bwpd(), and Rao's Q as aliases of
# weighted_mpd().
# Fixtures: data-raw/expected/phylo_hill.r (scikit-bio 0.7.4's phydiv() and
# faith_pd(); entropart 1.6-16, iNEXT.3D 1.0.12, hilldiv 1.5.1, picante
# 1.8.4 and ade4 1.7-24, run as black boxes).

fx    <- readRDS(file.path('expected', 'phylo_hill.rds'))
trees <- lapply(fx$trees, read_tree)
ref   <- fx$ref
sk    <- fx$skbio
cts   <- fx$counts
ex    <- ecodive::ex_counts

table_for <- function (name) if (name == 'ex_tree') ex else cts

# Edges x tips: which tips are below each edge.
below <- function (tr) {
  ntip <- length(tr$tip.label)
  M    <- matrix(0, nrow(tr$edge), ntip, dimnames = list(NULL, tr$tip.label))
  for (j in seq_len(ntip)) {
    v <- j
    repeat {
      e <- which(tr$edge[, 2] == v)
      if (!length(e)) break
      M[e, j] <- 1
      v <- tr$edge[e, 1]
    }
  }
  M
}

# Each tip's distance from the root.
tip_depths <- function (tr) {
  M <- below(tr)
  setNames(drop(crossprod(M, tr$edge.length)), tr$tip.label)
}

# Patristic distances among the tips.
patristic <- function (tr) {
  M <- below(tr)
  L <- tr$edge.length
  n <- ncol(M)
  D <- matrix(0, n, n, dimnames = list(colnames(M), colnames(M)))
  for (i in seq_len(n)) for (j in seq_len(n))
    D[i, j] <- sum(L * xor(M[, i], M[, j]))
  D
}

# The metrics in plain R, from each edge's share of a sample.
naive <- function (x, tr, metric, q = 2, theta = 0.5) {
  M <- below(tr)[, colnames(x), drop = FALSE]
  L <- tr$edge.length
  apply(x, 1, function (v) {
    if (sum(v) == 0) return (NA_real_)
    a <- drop(M %*% v) / sum(v)
    n <- drop(M %*% (v > 0))
    S <- sum(v > 0)
    a[n == S] <- 1
    k <- a > 0
    Tb <- sum(L[k] * a[k])
    switch(metric,
      hill = if (q == 0) sum(L[k]) else if (q == 1) Tb * exp(-sum(L[k] * a[k] * log(a[k])) / Tb)
             else if (is.infinite(q)) Tb / max(a[k & L > 0])
             else Tb * (sum(L[k] * a[k]^q) / Tb)^(1 / (1 - q)),
      shannon = -sum(L[k] * a[k] * log(a[k])),
      bwpd = {
        u <- k & n < S
        sum(L[u] * (2 * pmin(a[u], 1 - a[u]))^theta)
      })
  })
}

# A random tree of n tips t1 .. tn (rooted: two children at the root).
rand_newick <- function (n) {
  nodes <- paste0('t', seq_len(n))
  while (length(nodes) > 2L) {
    ij    <- sample.int(length(nodes), 2L)
    nodes <- c(nodes[-ij], sprintf('(%s:%.6f,%s:%.6f)',
      nodes[ij[1]], rexp(1), nodes[ij[2]], rexp(1)))
  }
  sprintf('(%s:%.6f,%s:%.6f);', nodes[1], rexp(1), nodes[2], rexp(1))
}


# ---- scikit-bio: bwpd() and faith() ---------------------------------------

for (name in names(trees)) {
  x <- table_for(name)
  for (w in c('0', '0.25', '0.5', '1')) {
    s <- sk[sk$tree == name & sk$metric == paste0('bwpd_', w), ]
    v <- suppressWarnings(bwpd(x, trees[[name]], theta = as.numeric(w)))
    expect_equal(unname(v[s$sample]), s$value, tolerance = 1e-14, info = paste(name, w))
  }
  if (name != 'unrooted') {
    for (m in c('faith_pd', 'rooted_pd')) {
      s <- sk[sk$tree == name & sk$metric == m, ]
      expect_equal(unname(faith(x, trees[[name]])[s$sample]), s$value, tolerance = 1e-14, info = paste(name, m))
    }
  }
}


# ---- entropart: hill_phylo() and shannon_phylo() --------------------------

for (name in c('ex_tree', 'ultra', 'nonultra')) {
  x  <- table_for(name)
  tr <- trees[[name]]
  h  <- tip_depths(tr)[colnames(x)]
  Tb <- drop((x / rowSums(x)) %*% h)
  for (q in c(0, 0.5, 1, 2, 3)) {
    for (m in c('ChaoPD', 'ChaoPD_present')) {
      r <- ref[ref$tree == name & ref$metric == m & ref$q == q, ]
      expect_equal(unname(hill_phylo(x, tr, q = q)[r$sample]), r$value, tolerance = 1e-12, info = paste(name, m, q))
    }
    # Normalize = TRUE is the effective number of lineages, qPD / Tbar.
    r <- ref[ref$tree == name & ref$metric == 'ChaoPD_norm' & ref$q == q, ]
    expect_equal(unname((hill_phylo(x, tr, q = q) / Tb)[r$sample]), r$value, tolerance = 1e-12, info = paste(name, 'norm', q))
  }
  for (m in c('AllenH', 'AllenH_present')) {
    r <- ref[ref$tree == name & ref$metric == m, ]
    expect_equal(unname(shannon_phylo(x, tr)[r$sample]), r$value, tolerance = 1e-12, info = paste(name, m))
  }
}


# ---- iNEXT.3D and hilldiv -------------------------------------------------

# On ex_tree and the ultrametric tree, iNEXT.3D's PD is qPD; its meanPD is
# qPD divided by its reference time (the root's age).
for (name in c('ex_tree', 'ultra')) {
  x  <- table_for(name)
  rt <- fx$reftime$reftime[fx$reftime$tree == name]
  for (q in 0:2) {
    r <- ref[ref$tree == name & ref$metric == 'iNEXT_PD' & ref$q == q, ]
    expect_equal(unname(hill_phylo(x, trees[[name]], q = q)[r$sample]), r$value, tolerance = 1e-12, info = paste(name, q))
    r <- ref[ref$tree == name & ref$metric == 'iNEXT_meanPD' & ref$q == q, ]
    expect_equal(unname(hill_phylo(x, trees[[name]], q = q)[r$sample] / rt), r$value, tolerance = 1e-12, info = paste(name, q))
  }
}

# On the non-ultrametric tree, iNEXT.3D lengthens a sample's root path so
# that its deepest feature reaches the reference time. Samples holding the
# tree's deepest tip agree; for the others, q = 0 exceeds Faith's PD by the
# difference.
local({
  tr <- trees$nonultra
  h  <- tip_depths(tr)
  rt <- fx$reftime$reftime[fx$reftime$tree == 'nonultra']
  r  <- ref[ref$tree == 'nonultra' & ref$metric == 'iNEXT_PD', ]
  deep <- vapply(r$sample, function (s) max(h[colnames(cts)[cts[s, ] > 0]]), 0)
  same <- abs(deep - max(h)) < 1e-12
  expect_true(any(same) && any(!same))
  v <- mapply(function (s, q) hill_phylo(cts, tr, q = q)[[s]], r$sample, r$q)
  expect_equal(unname(v[same]), r$value[same], tolerance = 1e-12)
  z <- !same & r$q == 0
  expect_equal(unname(v[z] + rt - deep[z]), r$value[z], tolerance = 1e-6)  # rt is printed to 7 digits
})

# hilldiv (ultrametric trees only) gives the effective number of lineages,
# qPD / T, T the root's age; its q = 1 is an approximation (to about 3e-6).
local({
  T0 <- max(tip_depths(trees$ultra))
  for (q in c(0, 2)) {
    r <- ref[ref$metric == 'hilldiv' & ref$q == q, ]
    expect_equal(unname(hill_phylo(cts, trees$ultra, q = q)[r$sample] / T0), r$value, tolerance = 1e-12)
  }
  r <- ref[ref$metric == 'hilldiv' & ref$q == 1, ]
  expect_equal(unname(hill_phylo(cts, trees$ultra, q = 1)[r$sample] / T0), r$value, tolerance = 1e-5)
})


# ---- Rao's quadratic entropy ----------------------------------------------

local({
  Q <- weighted_mpd(cts, trees$ultra)
  D <- patristic(trees$ultra)[colnames(cts), colnames(cts)]
  # picante's raoD() Dkk, and ade4's divc() on square-rooted distances: Q/2.
  # A sample with one taxon is NA for weighted_mpd() (picante's mpd()
  # convention) and 0 for raoD() and divc().
  one <- rowSums(cts > 0) == 1
  expect_true(any(one) && all(is.na(Q[one])))
  for (m in c('raoD_Dkk', 'divc_sqrt')) {
    r <- ref[ref$metric == m, ]
    expect_equal(unname(Q[r$sample] / 2)[!one], r$value[!one], tolerance = 1e-12, info = m)
    expect_identical(r$value[one], 0)
  }
  # divc() (and FD's RaoQ) on distances d: sum(p_i p_j d_ij^2) / 2.
  r <- ref[ref$metric == 'divc', ]
  expect_equal(unname(weighted_mpd(cts, taxa_dm = D^2)[r$sample] / 2)[!one], r$value[!one], tolerance = 1e-12)

  # The aliases.
  expect_identical(alpha_div(cts, 'raoq', tree = trees$ultra), Q)
  expect_identical(alpha_div(cts, "Rao's quadratic entropy", taxa_dm = D), weighted_mpd(cts, taxa_dm = D))
  expect_identical(alpha_div(cts, 'quadratic entropy', tree = trees$ultra), Q)
  expect_identical(match_metric('RaoQ')$id, 'weighted_mpd')
})


# ---- Identities -----------------------------------------------------------

for (name in c('ex_tree', 'ultra', 'nonultra')) {
  x  <- table_for(name)
  tr <- trees[[name]]
  h  <- tip_depths(tr)[colnames(x)]
  Tb <- drop((x / rowSums(x)) %*% h)

  # q = 0 is Faith's PD, exactly.
  expect_identical(hill_phylo(x, tr, q = 0), faith(x, tr), info = name)

  # q = 1 from Allen's entropy; q = 2 from Rao's Q.
  expect_equal(hill_phylo(x, tr, q = 1), Tb * exp(shannon_phylo(x, tr) / Tb), tolerance = 1e-13, info = name)
  Q <- weighted_mpd(x, tr)
  Q[rowSums(x > 0) == 1] <- 0   # NA from weighted_mpd(); Rao's Q is 0
  expect_equal(hill_phylo(x, tr, q = 2), Tb^2 / (Tb - Q / 2), tolerance = 1e-13, info = name)

  # Plain R.
  for (q in c(0, 0.5, 1, 2, 3, Inf))
    expect_equal(hill_phylo(x, tr, q = q), naive(x, tr, 'hill', q = q), tolerance = 1e-13, info = paste(name, q))
  expect_equal(shannon_phylo(x, tr), naive(x, tr, 'shannon'), tolerance = 1e-13, info = name)
  for (th in c(0, 0.3, 0.5, 1))
    expect_equal(bwpd(x, tr, theta = th), naive(x, tr, 'bwpd', theta = th), tolerance = 1e-13, info = paste(name, th))

  # Decreasing in q.
  P <- sapply(c(0, 0.5, 1, 2, 3, Inf), function (q) hill_phylo(x, tr, q = q))
  expect_true(all(P[, -1] <= P[, -ncol(P)] * (1 + 1e-14)), info = name)
}

# A star tree with branches of length L: L * hill(), L * shannon().
local({
  star <- read_tree('(OTU1:0.7,OTU2:0.7,OTU3:0.7,OTU4:0.7,OTU5:0.7);')
  x    <- nz_counts
  for (q in c(0, 0.5, 1, 2, 3, Inf))
    expect_equal(suppressWarnings(hill_phylo(x, star, q = q)), 0.7 * hill(x, q = q), tolerance = 1e-14, info = q)
  expect_equal(suppressWarnings(shannon_phylo(x, star)), 0.7 * shannon(x), tolerance = 1e-14)
})

# bwpd(theta = 0) is the unrooted PD: Faith's PD less the root path.
local({
  tr <- trees$nonultra
  M  <- below(tr)[, colnames(cts)]
  rp <- apply(cts, 1, function (v) { n <- drop(M %*% (v > 0)); sum(tr$edge.length[n == sum(v > 0)]) })
  expect_equal(bwpd(cts, tr, theta = 0), faith(cts, tr) - rp, tolerance = 1e-13)
})

# bwpd() doesn't depend on the root; hill_phylo() and shannon_phylo() do.
local({
  a <- bwpd(cts, trees$nonultra)
  expect_equal(suppressWarnings(bwpd(cts, trees$unrooted)), a, tolerance = 1e-13)
  expect_equal(bwpd(cts, root_midpoint(trees$nonultra)), a, tolerance = 1e-13)
  expect_equal(bwpd(cts, root_midpoint(trees$unrooted)), a, tolerance = 1e-13)
  rr <- root_midpoint(trees$unrooted)
  expect_false(isTRUE(all.equal(hill_phylo(cts, rr), hill_phylo(cts, trees$nonultra))))
  expect_false(isTRUE(all.equal(shannon_phylo(cts, rr), shannon_phylo(cts, trees$nonultra))))
})

# Root warnings: as faith(), not bwpd().
expect_warning(hill_phylo(cts, trees$unrooted), 'root')
expect_warning(shannon_phylo(cts, trees$unrooted), 'root')
expect_silent(bwpd(cts, trees$unrooted))


# ---- Inputs ---------------------------------------------------------------

local({
  tr <- trees$nonultra
  p  <- cts / rowSums(cts)
  for (f in list(hill_phylo, shannon_phylo, bwpd)) {
    v <- f(cts, tr)
    expect_equal(f(p, tr), v, tolerance = 1e-14)                     # proportions
    expect_identical(f(t(cts), tr, margin = 2L), v)                  # margin
    expect_identical(f(Matrix::Matrix(cts, sparse = TRUE), tr), v)   # sparse
    expect_identical(f(slam::as.simple_triplet_matrix(cts), tr), v)
  }
  # Counts are matched to the tips by name, in any order.
  expect_identical(hill_phylo(cts[, 12:1], tr, q = 1), hill_phylo(cts, tr, q = 1))
  # A tree embedded in the counts.
  y <- cts; attr(y, 'tree') <- tr
  expect_identical(bwpd(y), bwpd(cts, tr))
})

# A larger tree: identical for any cpus; plain R agrees.
local({
  set.seed(91)
  tr <- read_tree(rand_newick(300))
  x  <- matrix(rnbinom(30 * 300, mu = 2, size = 0.2), 30, 300,
    dimnames = list(paste0('S', 1:30), paste0('t', 1:300)))
  x[1, ] <- 0
  for (f in list(
      function (cpus) hill_phylo(x, tr, q = 0.5, cpus = cpus),
      function (cpus) hill_phylo(x, tr, q = Inf, cpus = cpus),
      function (cpus) shannon_phylo(x, tr, cpus = cpus),
      function (cpus) bwpd(x, tr, theta = 0.25, cpus = cpus) )) {
    v <- f(1L)
    expect_identical(f(2L), v)
    expect_identical(f(4L), v)
  }
  expect_true(is.na(hill_phylo(x, tr)[[1]]))
  expect_equal(hill_phylo(x, tr, q = 0.5), naive(x, tr, 'hill', q = 0.5), tolerance = 1e-12)
  expect_equal(shannon_phylo(x, tr), naive(x, tr, 'shannon'), tolerance = 1e-12)
  expect_equal(bwpd(x, tr, theta = 0.25), naive(x, tr, 'bwpd', theta = 0.25), tolerance = 1e-12)
  expect_identical(hill_phylo(x, tr, q = 0, cpus = 3L), faith(x, tr))
})


# ---- Through the wrappers -------------------------------------------------

local({
  tr <- trees$nonultra
  expect_identical(alpha_div(cts, 'hill_phylo', tree = tr, q = 1), hill_phylo(cts, tr, q = 1))
  expect_identical(alpha_div(cts, 'qPD', tree = tr), hill_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'Phylogenetic Hill', tree = tr, q = 0), faith(cts, tr))
  expect_identical(match_metric('c', div = 'alpha')$id, 'chao1')
  expect_identical(alpha_div(cts, 'shannon_phylo', tree = tr), shannon_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'AllenH', tree = tr), shannon_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'Phylogenetic Entropy', tree = tr), shannon_phylo(cts, tr))
  expect_identical(alpha_div(cts, 'bwpd', tree = tr, theta = 0.25), bwpd(cts, tr, theta = 0.25))
  expect_identical(alpha_div(cts, 'bwpd', tree = tr), bwpd(cts, tr, theta = 0.5))
  expect_identical(alpha_div(cts, 'Balance-Weighted', tree = tr), bwpd(cts, tr))

  # Exact names still win; the prefixes 'shan' and 'hil' are ambiguous.
  expect_identical(match_metric('shannon')$id, 'shannon')
  expect_identical(match_metric('hill')$id, 'hill')
  expect_error(match_metric('shan', div = 'alpha'), 'multiple')
  expect_error(match_metric('hil', div = 'alpha'), 'multiple')

  m <- match_metric('bwpd')
  expect_true(m$phylo && m$weighted && !m$int_only && m$div == 'alpha')
  expect_identical(m$name, 'Balance-Weighted Phylogenetic Diversity (BWPD)')

  r1 <- alpha_div_rarefied(cts, 'bwpd', depth = 15, times = 3, tree = tr, theta = 0)
  r2 <- alpha_div_rarefied(cts, 'bwpd', depth = 15, times = 3, tree = tr, theta = 1)
  expect_true(is.numeric(r1) && all(r1 >= 0, na.rm = TRUE) && !identical(r1, r2))
  expect_error(alpha_div_rarefied(cts, 'bwpd', depth = 15, tree = tr, theta = 2), 'theta')

  rc <- rarefaction_curve(cts, c('hill_phylo', 'bwpd'), depths = c(5, 15), times = 2, tree = tr, q = 1, theta = 0.25)
  expect_true(inherits(rc, 'ecodive_rarefaction_curve') && setequal(unique(rc$metric), c('hill_phylo', 'bwpd')))
  expect_error(rarefaction_curve(cts, 'bwpd', tree = tr, theta = -1), 'theta')
})


# ---- Edge cases -----------------------------------------------------------

local({
  tr <- trees$nonultra
  h  <- tip_depths(tr)
  x  <- cts[1:3, ]
  x[1, ] <- 0                      # empty
  x[2, ] <- 0; x[2, 't6'] <- 3     # one taxon
  for (f in list(hill_phylo, shannon_phylo, bwpd)) expect_true(is.na(f(x, tr)[[1]]))
  for (q in c(0, 0.5, 1, 2, Inf))
    expect_equal(hill_phylo(x, tr, q = q)[[2]], h[['t6']], tolerance = 1e-14, info = q)
  expect_identical(shannon_phylo(x, tr)[[2]], 0)
  expect_identical(bwpd(x, tr)[[2]], 0)
  expect_identical(bwpd(x, tr, theta = 0)[[2]], 0)

  # Every present tip at the root: NA for q > 0; Faith's 0 at q = 0.
  flat <- read_tree('(((OTU1:0,OTU2:0):0,(OTU3:0,(OTU4:0,OTU5:0):0):0):0,OTU6:1);')
  expect_true(all(is.na(hill_phylo(nz_counts, flat))))
  expect_true(all(is.na(hill_phylo(nz_counts, flat, q = Inf))))
  expect_identical(hill_phylo(nz_counts, flat, q = 0), faith(nz_counts, flat))
  expect_identical(unname(shannon_phylo(nz_counts, flat)), rep(0, 4))

  # A zero-length tip branch (t9 in nonultra): its tip is at its parent.
  expect_true(any(tr$edge.length == 0))

  # Missing branch lengths give NA, as in faith().
  na_tree <- tree
  na_tree$edge.length[1] <- NA
  expect_identical(is.na(hill_phylo(nz_counts, na_tree, q = 1)), is.na(faith(nz_counts, na_tree)))
  expect_true(all(is.na(shannon_phylo(nz_counts, na_tree))))
})

# Invalid arguments.
for (q in list(-1, c(1, 2), NA, 'a'))
  expect_error(hill_phylo(cts, trees$nonultra, q = q), '`q` must be a single number', info = paste(q))
for (th in list(-0.1, 1.5, NA, c(0, 1), 'a'))
  expect_error(bwpd(cts, trees$nonultra, theta = th), '`theta` must be a single number between 0 and 1', info = paste(th))
expect_error(alpha_div(cts, 'bwpd', tree = trees$nonultra, theta = 2), 'theta')
expect_error(hill_phylo(cts), 'tree')
