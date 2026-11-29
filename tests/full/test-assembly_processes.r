# beta_mpd(), beta_mntd(), weighted_beta_mpd(), weighted_beta_mntd(),
# beta_nti(), raup_crick_bray(), raup_crick_null(), assembly_processes().
# Fixtures: data-raw/expected/assembly_processes.r (picante 1.8.4, iCAMP
# 1.9.1, vegan 2.6-4).

fx <- readRDS(file.path('expected', 'assembly_processes.rds'))

max_cpus <- 4L

rel <- function (x, y) {
  x <- as.vector(unclass(x)); y <- as.vector(unclass(y))
  if (!identical(is.na(x), is.na(y))) return (Inf)
  ok <- !is.na(x)
  if (!any(ok)) return (0)
  max(abs(x[ok] - y[ok]) / pmax(abs(y[ok]), 1))
}
low <- function (m) { m <- as.matrix(m); unname(m[lower.tri(m)]) }

counts <- fx$counts
tree   <- fx$tree
taxa   <- colnames(counts)
n      <- nrow(counts)


# Patristic distances in plain R, summing branch lengths along each path.
patristic <- function (tr) {
  ntip <- length(tr$tip.label)
  par  <- integer(ntip + tr$Nnode); len <- numeric(ntip + tr$Nnode)
  par[tr$edge[, 2]] <- tr$edge[, 1]; len[tr$edge[, 2]] <- tr$edge.length
  up <- lapply(seq_len(ntip), function (t) {
    nodes <- t; lens <- numeric(0)
    while (par[nodes[length(nodes)]] > 0) {
      v <- nodes[length(nodes)]
      nodes <- c(nodes, par[v]); lens <- c(lens, len[v])
    }
    list(nodes = nodes, lens = lens)
  })
  d <- matrix(0, ntip, ntip, dimnames = list(tr$tip.label, tr$tip.label))
  for (i in seq_len(ntip)) for (j in seq_len(ntip)) if (i < j) {
    a <- match(up[[i]]$nodes, up[[j]]$nodes)
    f <- which(!is.na(a))[1]
    d[i, j] <- d[j, i] <- sum(up[[i]]$lens[seq_len(f - 1)]) + sum(up[[j]]$lens[seq_len(a[f] - 1)])
  }
  d
}

# Beta MPD / MNTD in plain R, from a distance matrix.
r_beta <- function (x, d, stat, w) {
  x <- as.matrix(x)
  one <- function (a, b) {
    ia <- which(a > 0); ib <- which(b > 0)
    if (!length(ia) || !length(ib)) return (NA_real_)
    pa <- if (w) a[ia] / sum(a[ia]) else rep(1, length(ia))
    pb <- if (w) b[ib] / sum(b[ib]) else rep(1, length(ib))
    dd <- d[ia, ib, drop = FALSE]
    if (stat == 'mpd') return (sum(outer(pa, pb) * dd) / (sum(pa) * sum(pb)))
    na <- apply(dd, 1, min); nb <- apply(dd, 2, min)
    if (w) 0.5 * (sum(pa * na) + sum(pb * nb)) else (sum(na) + sum(nb)) / (length(ia) + length(ib))
  }
  ij <- which(lower.tri(matrix(0, nrow(x), nrow(x))), arr.ind = TRUE)
  mapply(function (j, i) one(x[i, ], x[j, ]), ij[, 1], ij[, 2])
}

dis <- patristic(tree)[taxa, taxa]


#------------------------------------------------------------------------------
# Observed beta MPD / MNTD: picante and plain R.
#------------------------------------------------------------------------------
fns <- list(wmntd = weighted_beta_mntd, mntd = beta_mntd, wmpd = weighted_beta_mpd, mpd = beta_mpd)
for (k in names(fns)) {
  f <- fns[[k]]
  v <- f(counts, tree)
  expect_true(rel(v, fx$obs[[k]]) < 1e-12, info = k)
  expect_true(rel(f(counts, taxa_dm = dis), fx$obs[[k]]) < 1e-12, info = k)
  expect_true(rel(f(counts, taxa_dm = stats::as.dist(dis)), fx$obs[[k]]) < 1e-12, info = k)
  st <- if (grepl('mpd', k)) 'mpd' else 'mntd'
  expect_true(rel(v, r_beta(counts, dis, st, startsWith(k, 'w'))) < 1e-12, info = k)
  expect_true(inherits(v, 'ecodive_dist') && inherits(v, 'dist'))
  expect_identical(attr(v, 'Labels'), rownames(counts))
  expect_identical(attr(v, 'method'), switch(k, wmntd = 'weighted_beta_mntd', mntd = 'beta_mntd', wmpd = 'weighted_beta_mpd', mpd = 'beta_mpd'))
  for (cp in 2:max_cpus) expect_identical(f(counts, tree, cpus = cp), v)
  # Sparse input.
  expect_identical(f(Matrix::Matrix(counts, sparse = TRUE), tree), v)
  expect_identical(f(slam::as.simple_triplet_matrix(counts), tree), v)
  expect_identical(f(t(counts), tree, margin = 2L), v)
}
expect_identical(display_title(beta_mntd(counts, tree)), 'Beta Mean Nearest Taxon Distance (betaMNTD)')

# A taxa_dm with extra labels, in another order; the tree with extra tips.
big <- patristic(tree)
perm <- sample(nrow(big))
expect_true(rel(weighted_beta_mntd(counts[, 1:60], taxa_dm = big[perm, perm]), r_beta(counts[, 1:60], dis[1:60, 1:60], 'mntd', TRUE)) < 1e-12)
expect_true(rel(weighted_beta_mpd(counts[, 1:60], tree), r_beta(counts[, 1:60], dis[1:60, 1:60], 'mpd', TRUE)) < 1e-12)

# Through beta_div(), with aliases.
expect_true(all(c('beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd') %in% list_metrics('beta', 'id')))
expect_identical(beta_div(counts, 'beta_mntd', tree = tree), beta_mntd(counts, tree))
expect_identical(beta_div(counts, 'wbmpd', tree = tree), weighted_beta_mpd(counts, tree))
expect_identical(beta_div(counts, 'bmntd', taxa_dm = dis), beta_mntd(counts, taxa_dm = dis))
expect_identical(beta_div(counts, 'Beta Mean Pairwise Distance', tree = tree), beta_mpd(counts, tree))
expect_identical(match_metric('wbmntd')$id, 'weighted_beta_mntd')
expect_identical(match_metric('mpd', div = 'alpha')$id, 'mpd')
expect_true(all(list_metrics('beta', 'phylo', nm = 'id')[c('beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd')]))
expect_identical(unname(list_metrics('beta', 'weighted', nm = 'id')[c('beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd')]), c(FALSE, FALSE, TRUE, TRUE))

# Properties: a sample and its copy are at beta MNTD 0; unweighted beta
# MPD is the mean of the cross block; scaling a sample changes nothing.
x2 <- counts[1:4, ]; x2[2, ] <- x2[1, ]
expect_equal(as.vector(beta_mntd(x2, tree))[1], 0)
expect_equal(as.vector(weighted_beta_mntd(x2, tree))[1], 0)
i1 <- counts[1, ] > 0; i2 <- counts[2, ] > 0
expect_true(abs(as.vector(beta_mpd(counts[1:2, ], tree)) - mean(dis[i1, i2])) < 1e-12)
x3 <- counts; x3[3, ] <- x3[3, ] * 7.5
expect_true(rel(weighted_beta_mntd(x3, tree), fx$obs$wmntd) < 1e-13)
expect_true(rel(weighted_beta_mpd(x3, tree), fx$obs$wmpd) < 1e-13)

# pairs, clust, empty samples.
pv <- weighted_beta_mntd(counts, tree, pairs = c(3, 10, 50))
expect_identical(which(!is.na(pv)), c(3L, 10L, 50L))
expect_identical(as.vector(pv)[c(3, 10, 50)], fx$obs$wmntd[c(3, 10, 50)])
pf <- beta_mpd(counts, tree, pairs = function (i, j) i == 1)
expect_identical(sum(!is.na(pf)), n - 1L)
cl <- beta_mntd(counts, tree, clust = 'average')
expect_true(is.numeric(attr(cl, 'order')) && identical(get_display(cl, 'clust'), 'average'))
x0 <- counts[1:3, ]; x0[2, ] <- 0
for (f in fns) expect_identical(is.na(as.vector(f(x0, tree))), c(TRUE, FALSE, TRUE))

# One taxon; two samples.
one <- matrix(c(2, 0, 3), 3, 1, dimnames = list(c('a', 'b', 'c'), taxa[[1]]))
expect_identical(as.vector(weighted_beta_mntd(one, tree)), c(NA, 0, NA))
expect_identical(as.vector(beta_mpd(one, tree)), c(NA, 0, NA))
expect_true(rel(beta_mntd(counts[1:2, ], tree), fx$obs$mntd[1]) < 1e-12)

# Errors.
expect_error(beta_mntd(counts), 'tree')
expect_error(beta_mntd(counts, tree, taxa_dm = dis), 'not both')
nt <- counts; colnames(nt)[1] <- 'zz'
expect_error(beta_mntd(nt, tree), 'not in `tree`')
expect_error(beta_mntd(nt, taxa_dm = dis), 'not in `taxa_dm`')
expect_error(beta_mntd(counts[1, , drop = FALSE], tree), 'two samples')
expect_error(beta_mntd(unname(counts), tree), 'taxa names')
neg <- counts; neg[1, 1] <- -1
expect_error(beta_mntd(neg, tree), 'negative')


#------------------------------------------------------------------------------
# beta_nti(): given picante's shuffles, exactly picante's null values.
#------------------------------------------------------------------------------
for (w in c(TRUE, FALSE)) {
  nv   <- fx$null[[if (w) 'wmntd' else 'mntd']]
  mu   <- colMeans(nv)
  sdv  <- apply(nv, 2, stats::sd)
  ob   <- fx$obs[[if (w) 'wmntd' else 'mntd']]
  for (route in c('tree', 'dm')) {
    b <- if (route == 'tree')
      ecodive:::beta_nti_core(counts, tree, NULL, w, 1L, 1L, NULL, 0L, 2L, null_perms = fx$perms)
    else
      ecodive:::beta_nti_core(counts, NULL, dis, w, 1L, 1L, NULL, 0L, 2L, null_perms = fx$perms)
    expect_true(rel(attr(b, 'null_mean'), mu) < 1e-12, info = paste(w, route))
    expect_true(rel(attr(b, 'null_sd'), sdv) < 1e-12, info = paste(w, route))
    expect_true(rel(attr(b, 'beta_mntd'), ob) < 1e-12, info = paste(w, route))
    expect_true(rel(b, (ob - mu) / sdv) < 1e-10, info = paste(w, route))
    expect_identical(attr(b, 'n_draws'), 25L)
  }
}

bn <- beta_nti(counts, tree, n_draws = 49, cpus = 1)
expect_identical(attr(bn, 'method'), 'beta_nti')
expect_identical(display_title(bn), 'Beta Nearest Taxon Index (betaNTI)')
expect_identical(attr(bn, 'weighted'), TRUE)
expect_identical(attr(bn, 'n_draws'), 49L)
expect_identical(attr(bn, 'beta_mntd'), as.vector(weighted_beta_mntd(counts, tree)))
for (cp in 2:max_cpus) expect_identical(beta_nti(counts, tree, n_draws = 49, cpus = cp), bn)
expect_identical(beta_nti(counts, tree, n_draws = 49, seed = 0L), bn)
expect_false(identical(beta_nti(counts, tree, n_draws = 49, seed = 1L), bn))
expect_identical(beta_nti(Matrix::Matrix(counts, sparse = TRUE), tree, n_draws = 49), bn)
# A pair's value doesn't depend on the other pairs computed.
bp <- beta_nti(counts, tree, n_draws = 49, pairs = c(2, 40, 77))
expect_identical(as.vector(bp)[c(2, 40, 77)], as.vector(bn)[c(2, 40, 77)])
expect_identical(sum(!is.na(bp)), 3L)
# taxa_dm gives the same shuffles.
expect_true(rel(beta_nti(counts, taxa_dm = dis, n_draws = 49), bn) < 1e-10)
# One draw: no sd.
b1 <- beta_nti(counts[1:3, ], tree, n_draws = 1)
expect_true(all(is.na(b1)) && all(is.na(attr(b1, 'null_sd'))))
# Every null value equal to the observed one: 0.
same <- counts[1:3, ]; same[] <- 1
expect_identical(as.vector(beta_nti(same, tree, n_draws = 9)), c(0, 0, 0))
expect_error(beta_nti(counts, tree, n_draws = 0), '`n_draws`')
expect_error(beta_nti(counts, tree, weighted = NA), '`weighted`')

# dist_reorder() keeps the parallel attributes with the triangle.
cl <- ecodive:::dist_clust(bn, 'average')
o  <- attr(cl, 'order')
m  <- as.matrix(bn)[o, o]
expect_identical(as.vector(cl), low(m))
mb <- matrix(0, n, n); mb[lower.tri(mb)] <- attr(bn, 'beta_mntd'); mb <- mb + t(mb)
expect_identical(attr(cl, 'beta_mntd'), low(mb[o, o]))


#------------------------------------------------------------------------------
# raup_crick_bray(): given null communities, exactly the formula.
#------------------------------------------------------------------------------
bray_r <- function (a, b) sum(abs(a - b)) / sum(a + b)

# Null communities in plain R: taxa by occupancy, the rest by mean
# relative abundance.
null_comm <- function (x, k) {
  occ <- colSums(x > 0); ma <- colMeans(x / rowSums(x))
  S <- sum(x[k, ] > 0); N <- sum(x[k, ])
  sp <- if (S == 1) which(occ > 0)[sample.int(sum(occ > 0), 1, prob = occ[occ > 0])]
        else sample(ncol(x), S, prob = occ)
  v <- numeric(ncol(x)); v[sp] <- 1
  if (N > S) {
    extra <- if (S == 1) rep(sp, N - S) else sample(sp, N - S, replace = TRUE, prob = ma[sp])
    v <- v + tabulate(extra, ncol(x))
  }
  v
}

xs <- counts[1:6, ]
ps <- c(1, 4, 7, 15)
ij <- which(lower.tri(matrix(0, 6, 6)), arr.ind = TRUE)[ps, , drop = FALSE]  # (j, i)
set.seed(11)
tabs <- lapply(1:20, function (r) t(sapply(1:6, function (k) null_comm(xs, k))))
want <- vapply(seq_along(ps), function (p) {
  i  <- ij[p, 2]; j <- ij[p, 1]
  o  <- bray_r(xs[i, ], xs[j, ])
  nv <- vapply(tabs, function (t) bray_r(t[i, ], t[j, ]), numeric(1))
  2 * (sum(nv < o) + sum(nv == o) / 2) / length(nv) - 1 }, numeric(1))
got <- ecodive:::raup_crick_core(xs, 0L, 1L, 1L, ps, 0L, 2L, null_tables = tabs)
expect_identical(as.vector(got)[ps], want)
expect_true(rel(attr(got, 'bray')[ps], low(as.matrix(stats::dist(xs, 'manhattan')) / outer(rowSums(xs), rowSums(xs), '+'))[ps]) < 1e-15)

rc <- raup_crick_bray(counts, n_draws = 99, cpus = 1)
expect_identical(attr(rc, 'method'), 'raup_crick_bray')
expect_identical(display_title(rc), 'Raup-Crick (Bray-Curtis)')
expect_identical(attr(rc, 'n_draws'), 99L)
expect_true(all(rc >= -1 & rc <= 1))
expect_true(rel(attr(rc, 'bray'), as.vector(bray(counts))) < 1e-14)
for (cp in 2:max_cpus) expect_identical(raup_crick_bray(counts, n_draws = 99, cpus = cp), rc)
expect_identical(raup_crick_bray(Matrix::Matrix(counts, sparse = TRUE), n_draws = 99), rc)
expect_identical(raup_crick_bray(t(counts), n_draws = 99, margin = 2L), rc)
expect_false(identical(raup_crick_bray(counts, n_draws = 99, seed = 5L), rc))
rp <- raup_crick_bray(counts, n_draws = 99, pairs = c(5, 6, 90))
expect_identical(as.vector(rp)[c(5, 6, 90)], as.vector(rc)[c(5, 6, 90)])

# Identical samples: near -1; disjoint samples: near +1.
xd <- matrix(0L, 4, 40, dimnames = list(letters[1:4], paste0('t', 1:40)))
xd[1, 1:10] <- 5L; xd[2, ] <- xd[1, ]; xd[3, 21:30] <- 5L; xd[4, c(1:5, 21:25)] <- 5L
rd <- as.matrix(raup_crick_bray(xd, n_draws = 199))
expect_true(rd['a', 'b'] < -0.9)
expect_true(rd['a', 'c'] > 0.9)

# Three taxa: the exact null distribution, enumerated.
x3 <- rbind(a = c(3, 1, 0), b = c(0, 2, 2), c = c(1, 0, 0), d = c(0, 1, 4))
colnames(x3) <- c('p', 'q', 'r')
exact_dist <- function (x, k) {
  occ <- colSums(x > 0); ma <- colMeans(x / rowSums(x))
  S <- sum(x[k, ] > 0); N <- sum(x[k, ])
  seqs <- if (S == 1) as.list(1:3) else if (S == 2) {
    s <- expand.grid(1:3, 1:3); s <- s[s[, 1] != s[, 2], ]; split(as.matrix(s), seq_len(nrow(s)))
  } else list(1:3)
  out <- list()
  for (s in seqs) {
    p <- 1; left <- occ
    for (t in s) { p <- p * left[t] / sum(left); left[t] <- 0 }
    if (p == 0) next
    rest <- N - S
    comps <- if (S == 1) list(rest) else if (S == 2) lapply(0:rest, function (a) c(a, rest - a))
             else { g <- expand.grid(0:rest, 0:rest); g <- g[rowSums(g) <= rest, ]; lapply(seq_len(nrow(g)), function (i) c(g[i, 1], g[i, 2], rest - g[i, 1] - g[i, 2])) }
    pr <- ma[s] / sum(ma[s])
    for (cm in comps) {
      v <- numeric(3); v[s] <- 1 + cm
      out[[length(out) + 1]] <- list(v = v, p = p * stats::dmultinom(cm, prob = pr))
    }
  }
  out
}
ea <- exact_dist(x3, 1); eb <- exact_dist(x3, 4)
o  <- bray_r(x3[1, ], x3[4, ])
lt <- 0; eq <- 0
for (u in ea) for (v in eb) {
  b <- bray_r(u$v, v$v); pp <- u$p * v$p
  if (abs(b - o) < 1e-12) eq <- eq + pp else if (b < o) lt <- lt + pp
}
expect_equal(sum(sapply(ea, `[[`, 'p')), 1, tolerance = 1e-12)
expect_equal(sum(sapply(eb, `[[`, 'p')), 1, tolerance = 1e-12)
rc_exact <- 2 * (lt + eq / 2) - 1
nd <- 40000L
r3 <- as.matrix(raup_crick_bray(x3, n_draws = nd))['a', 'd']
se <- 2 * sqrt(((lt + eq / 4) - (lt + eq / 2)^2) / nd)  # sd of 2 * (1[<] + 1[=] / 2)
expect_true(abs(r3 - rc_exact) < 4 * se + 1e-9)

expect_error(raup_crick_bray(counts + 0.5), 'whole numbers')
x0 <- counts[1:3, ]; x0[2, ] <- 0L
expect_identical(is.na(as.vector(raup_crick_bray(x0, n_draws = 9))), c(TRUE, FALSE, TRUE))
expect_error(raup_crick_bray(counts, n_draws = 0), '`n_draws`')


#------------------------------------------------------------------------------
# raup_crick_null(): vegan's raupcrick(), given its null tables.
#------------------------------------------------------------------------------
vr <- fx$vegan_rc
vn <- ecodive:::raup_crick_core(vr$counts, 1L, 1L, 1L, NULL, 0L, 2L, null_tables = vr$tables)
expect_true(rel(vn, vr$result) < 1e-15)
expect_identical(attr(vn, 'method'), 'raup_crick_null')
rn <- raup_crick_null(counts, n_draws = 99, cpus = 1)
for (cp in 2:max_cpus) expect_identical(raup_crick_null(counts, n_draws = 99, cpus = cp), rn)
expect_identical(raup_crick_null(counts > 0, n_draws = 99), rn)
expect_true(all(rn >= 1 / 100 & rn <= 1))
expect_identical(attr(rn, 'shared'), as.integer(low(tcrossprod(counts > 0))))
expect_identical(is.na(as.vector(raup_crick_null(x0, n_draws = 9))), c(TRUE, FALSE, TRUE))
rq <- raup_crick_null(counts, n_draws = 99, pairs = c(1, 2, 3))
expect_identical(as.vector(rq)[1:3], as.vector(rn)[1:3])


#------------------------------------------------------------------------------
# Against iCAMP and vegan, statistically.
#------------------------------------------------------------------------------

# beta NTI's null mean and sd: within 4 Monte Carlo standard errors.
ib <- fx$icamp_bnti
b9 <- beta_nti(counts, tree, n_draws = 9999)
m9 <- attr(b9, 'null_mean'); s9 <- attr(b9, 'null_sd')
se <- sqrt(s9^2 / 9999 + ib$sd^2 / ib$n_draws)
expect_true(all(abs(m9 - ib$mean) < 4.5 * se))
# sd: its standard error is about sd / sqrt(2 n).
se_sd <- sqrt(s9^2 / (2 * 9999) + ib$sd^2 / (2 * ib$n_draws))
expect_true(all(abs(s9 - ib$sd) < 4.5 * se_sd))

# RC_bray: within 4 standard errors of iCAMP's.
ir <- fx$icamp_rc
expect_true(rel(attr(rc, 'bray'), ir$bray) < 1e-14)
r9 <- as.vector(raup_crick_bray(counts, n_draws = 9999))
bv <- function (a, m) { a <- pmin(pmax(a, 0.5 / m), 1 - 0.5 / m); a * (1 - a) / m }
se <- 2 * sqrt(bv((r9 + 1) / 2, 9999) + bv((ir$rc + 1) / 2, ir$n_draws))
expect_true(all(abs(r9 - ir$rc) < 4.5 * se))

# Chase's Raup-Crick: within 4 standard errors of vegan's.
v9 <- as.vector(raup_crick_null(vr$counts, n_draws = 9999))
se <- sqrt(bv(v9, 9999) + bv(vr$big, vr$big_draws))
expect_true(all(abs(v9 - vr$big) < 4.5 * se + 1 / vr$big_draws))


#------------------------------------------------------------------------------
# assembly_processes().
#------------------------------------------------------------------------------
q  <- fx$qpen
ap <- assembly_processes(beta_nti = q$beta_nti, rc_bray = q$rc, nti_threshold = 1.96)
expect_identical(as.character(ap$process), q$process)
expect_true(inherits(ap, 'ecodive_assembly') && inherits(ap, 'data.frame'))
expect_identical(levels(ap$process), c(
  'homogeneous selection', 'heterogeneous selection', 'homogenizing dispersal',
  'dispersal limitation', 'undominated' ))
expect_identical(names(ap), c('sample_1', 'sample_2', 'beta_nti', 'rc_bray', 'process'))
expect_identical(attr(ap, 'nti_threshold'), 1.96)
expect_identical(attr(ap, 'n_draws'), NA_integer_)
expect_identical(display_title(ap), 'Community Assembly Processes')
pr <- attr(ap, 'proportions')
expect_equal(sum(pr[1, 3:7]), 1)
expect_identical(pr$n_pairs, 10L)
# Defaults: threshold 2.
ap2 <- assembly_processes(beta_nti = q$beta_nti, rc_bray = q$rc)
expect_identical(as.character(ap2$process[ap2$beta_nti %in% c(1.97, -1.97)]), c('homogenizing dispersal', 'dispersal limitation'))

res <- assembly_processes(counts, tree, n_draws = 49)
bn2 <- beta_nti(counts, tree, n_draws = 49)
rc2 <- raup_crick_bray(counts, n_draws = 49)
expect_identical(res$beta_nti, as.vector(bn2))
expect_identical(res$rc_bray, as.vector(rc2))
expect_identical(res, assembly_processes(counts, tree, n_draws = 49, beta_nti = bn2))
expect_identical(nrow(res), as.integer(n * (n - 1) / 2))
expect_identical(attr(res, 'n_draws'), 49L)
again <- assembly_processes(beta_nti = bn2, rc_bray = rc2)
expect_identical(again$process, res$process)
for (cp in 2:max_cpus) expect_identical(assembly_processes(counts, tree, n_draws = 49, cpus = cp), res)

# Groups: within-group pairs only, proportions per group.
gr <- assembly_processes(counts, tree, groups = fx$groups, n_draws = 49)
expect_identical(nrow(gr), 2L * 28L)
expect_identical(names(gr), c('sample_1', 'sample_2', 'group', 'beta_nti', 'rc_bray', 'process'))
expect_true(all(gr$group == fx$groups[match(gr$sample_1, rownames(counts))]))
expect_true(all(gr$group == fx$groups[match(gr$sample_2, rownames(counts))]))
pg <- attr(gr, 'proportions')
expect_identical(pg$group, c('all', 'A', 'B'))
expect_identical(pg$n_pairs, c(56L, 28L, 28L))
expect_true(all(abs(rowSums(pg[, 3:7]) - 1) < 1e-12))
meta <- data.frame(row.names = rownames(counts), trt = fx$groups)
expect_identical(assembly_processes(counts, tree, groups = 'trt', data = meta, n_draws = 49)$process, gr$process)
# Factor groups: proportions in the order of their levels.
gf <- assembly_processes(counts, tree, groups = factor(fx$groups, levels = c('B', 'A')), n_draws = 49)
expect_identical(attr(gf, 'proportions')$group, c('all', 'B', 'A'))
expect_identical(gf$process, gr$process)
# Within-group pairs: the same values as computed over all pairs.
k <- match(paste(gr$sample_1, gr$sample_2), paste(res$sample_1, res$sample_2))
expect_identical(gr$beta_nti, res$beta_nti[k])

# Errors.
expect_error(assembly_processes(), '`counts` is required')
expect_error(assembly_processes(counts, tree, nti_threshold = -1), '`nti_threshold`')
expect_error(assembly_processes(counts, tree, groups = seq_len(n)), 'No group')
expect_error(assembly_processes(beta_nti = q$beta_nti, rc_bray = q$rc[1:4, 1:4]), 'same samples')
expect_error(assembly_processes(beta_nti = 'x', rc_bray = q$rc), '`beta_nti` must be')

expect_error(assembly_processes(counts[1, , drop = FALSE], tree), 'at least two samples')
bnr <- bn2; attr(bnr, 'Labels') <- rev(attr(bnr, 'Labels'))
rcr <- rc2; attr(rcr, 'Labels') <- rev(attr(rcr, 'Labels'))
expect_error(assembly_processes(counts, tree, beta_nti = bnr, rc_bray = rc2), '`beta_nti` is not over the same samples')
expect_error(assembly_processes(counts, tree, beta_nti = bn2, rc_bray = rcr), '`rc_bray` is not over the same samples')

# Inputs from other classes: the same pairs and values as from the matrix.
same_proc <- function (a, b) identical(a[c('beta_nti', 'rc_bray', 'process')], b[c('beta_nti', 'rc_bray', 'process')])
expect_true(same_proc(assembly_processes(t(counts), tree, margin = 2, n_draws = 49), res))
expect_true(same_proc(assembly_processes(slam::as.simple_triplet_matrix(counts), tree, n_draws = 49), res))
expect_true(same_proc(assembly_processes(Matrix::Matrix(counts, sparse = TRUE), tree, n_draws = 49), res))
un <- assembly_processes(unname(counts), beta_nti = unname(as.matrix(bn2)), rc_bray = unname(as.matrix(rc2)))
expect_identical(un$sample_1, as.character(match(res$sample_1, rownames(counts))))
expect_identical(un$process, res$process)

# No pair with a process (beta_nti within the threshold, rc_bray NA): NA
# proportions.
bn0 <- as.matrix(bn2); bn0[] <- 0
rc0 <- as.matrix(rc2); rc0[] <- NA
p0  <- assembly_processes(beta_nti = bn0, rc_bray = rc0)
expect_true(all(is.na(p0$process)))
expect_true(all(is.na(unlist(attr(p0, 'proportions')[, 3:7]))))

# Inputs of beta_mpd() and raup_crick_bray().
lg <- counts[1:4, ] > 0
expect_identical(beta_mpd(lg, tree), beta_mpd(lg * 1, tree))
chr <- matrix(letters[1:6], 2, dimnames = list(c('a', 'b'), taxa[1:3]))
expect_error(beta_mpd(chr, tree), '`counts` must be numeric')
expect_error(raup_crick_bray(chr), '`counts` must be numeric')
expect_identical(as.vector(raup_crick_bray(unname(counts), n_draws = 49)), as.vector(rc2))
expect_identical(as.vector(raup_crick_bray(slam::as.simple_triplet_matrix(counts), n_draws = 49)), as.vector(rc2))
expect_error(beta_mpd(counts, tree = 'x'), 'not a valid phylo')
tr0 <- tree; tr0$edge.length <- NULL
expect_error(beta_mpd(counts, tr0), 'branch lengths')
tr0 <- tree; tr0$edge.length[1] <- -1
expect_error(beta_mpd(counts, tr0), 'negative branch lengths')
expect_error(beta_mpd(matrix(1:2, 2, 1, dimnames = list(NULL, 'zzz')), tree), 'tree')

# print() and plot().
out <- utils::capture.output(print(res))
expect_true(any(grepl('Community Assembly Processes', out)))
grDevices::pdf(NULL)
expect_identical(plot(res), res)
expect_identical(plot(gr), gr)
expect_identical(plot(res, type = 'scatter'), res)
expect_identical(plot(bn), bn)
expect_identical(plot(rc), rc)
expect_identical(plot(rn), rn)
np <- res; attr(np, 'proportions') <- NULL
expect_error(plot(np), 'no proportions')
expect_error(plot(res[0, ], type = 'scatter'), 'no pairs')
grDevices::dev.off()
