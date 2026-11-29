# niche_breadth(), niche_breadth_test(), niche_breadth_community(): Levins'
# niche breadth and relatives, the generalist / specialist null model, and
# the community mean.
#
# References (data-raw/expected/niche_breadth.r, folded into
# expected/niche_breadth.rds):
#   * spaa's niche.width(), microeco's cal_niche_breadth(), MicroNiche's
#     levins.Bn(), hurlberts.Bn() and feinsingers.PS(), and EcoNiche's
#     niche_width_calc(), levins_calc_binned() and levins_calc_group();
#   * EcolUtils' spec.gen(), with its null tables (rebuilt from vegan's
#     permatswap()) given to ecodive through the internal hook;
#   * vegan's quasiswap_count: per-feature null means and sds of Levins' B
#     over 5,000 tables, and the frequencies of every final table of three
#     tiny tables over 10^5 tables.

E <- readRDS(file.path('expected', 'niche_breadth.rds'))

rel  <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300), na.rm = TRUE)
A    <- function (x, nm) attr(x, nm, exact = TRUE)
core <- ecodive:::niche_test_core
ntab <- ecodive:::niche_null_tables
qw   <- function (expr) suppressWarnings(expr)
ALL  <- c('levins', 'levins_std', 'shannon', 'hurlbert', 'feinsinger', 'occurrence')

# Plain-R indices: x (samples x features), states from `groups` (means) or
# samples, per-sample normalization, resources q (NULL: equal).
ref_nb <- function (x, norm = 'percent', groups = NULL, q = NULL) {
  x  <- x[rowSums(x) > 0, , drop = FALSE]
  y  <- switch(
    norm,
    none      = x,
    percent   = x / rowSums(x),
    hellinger = sqrt(x / rowSums(x)),
    chord     = x / sqrt(rowSums(x ^ 2)),
    binary    = (x > 0) * 1 )
  if (!is.null(groups)) {
    g <- factor(groups[seq_len(nrow(x))])
    y <- apply(y, 2, function (v) tapply(v, g, mean))
  }
  K <- nrow(y)
  if (is.null(q)) q <- rep(1 / K, K) else q <- q / sum(q)
  T <- colSums(y)
  p <- sweep(y, 2, T, '/')
  B <- 1 / colSums(p ^ 2)
  data.frame(
    total = T, occurrence = colSums(y > 0),
    levins = B, levins_std = (B - 1) / (K - 1),
    shannon = -colSums(ifelse(p > 0, p * log(p), 0)),
    hurlbert = 1 / colSums(p ^ 2 / q),
    feinsinger = colSums(pmin(p, q)) )
}


#--------------------------------------------------
# References.
#--------------------------------------------------

# spaa: values as given.
r <- niche_breadth(E$t1, index = c('levins', 'shannon'), norm = 'none')
expect_true(rel(r$levins,  E$spaa$levins)  < 1e-12)
expect_true(rel(r$shannon, E$spaa$shannon) < 1e-12)
expect_identical(r$feature, colnames(E$t1))

# microeco: B and B_A.
r <- niche_breadth(E$t1, index = c('levins', 'levins_std'), norm = 'none')
expect_true(rel(r$levins,     E$microeco$levins)     < 1e-12)
expect_true(rel(r$levins_std, E$microeco$levins_std) < 1e-12)

# MicroNiche: sums within environments of equal size (= means), B / K,
# Hurlbert's B' and Feinsinger's PS with the environments' shares of env.
m <- E$micronn
res <- tapply(m$env, m$groups, sum)
r <- niche_breadth(
  m$counts, index = c('levins', 'hurlbert', 'feinsinger'), groups = m$groups,
  resources = res, norm = 'none' )
expect_identical(A(r, 'n_states'), 4L)
expect_true(rel(r$levins / 4,  m$levins_bn)  < 1e-12)
expect_true(rel(r$hurlbert,    m$hurlbert)   < 1e-12)
expect_true(rel(r$feinsinger,  m$feinsinger) < 1e-12)
expect_true(rel(A(r, 'resources'), res / sum(res)) < 1e-15)
expect_identical(names(A(r, 'resources')), c('R1', 'R2', 'R3', 'R4'))
# Resources by position, and in another order by name.
r2 <- niche_breadth(
  m$counts, index = 'hurlbert', groups = m$groups, resources = unname(res), norm = 'none' )
expect_identical(r2$hurlbert, r$hurlbert)
r2 <- niche_breadth(
  m$counts, index = 'hurlbert', groups = m$groups, resources = rev(res), norm = 'none' )
expect_identical(r2$hurlbert, r$hurlbert)

# EcoNiche: samples as states, values as given.
w <- E$econiche$width
r <- niche_breadth(E$econiche$counts, index = c('levins', 'levins_std', 'shannon'), norm = 'none')
i <- match(w$OTU, r$feature)
expect_false(anyNA(i))
expect_true(rel(r$levins[i],     w$levins_B)    < 1e-12)
expect_true(rel(r$levins_std[i], w$levins_Bstd) < 1e-12)
expect_true(rel(r$shannon[i],    w$shannon_H)   < 1e-12)
expect_identical(r$occurrence[i], as.integer(w$n_samples))
# Bins of an axis: relative abundances, then the bins' means.
b <- E$econiche$binned
r <- niche_breadth(
  E$econiche$counts, index = c('levins', 'levins_std'), groups = E$econiche$bins )
i <- match(b$OTU, r$feature)
expect_true(rel(r$levins[i],     b$levins_B)    < 1e-12)
expect_true(rel(r$levins_std[i], b$levins_Bstd) < 1e-12)
expect_identical(A(r, 'n_states'), 5L)
# The abundance-weighted community mean of B_A (EcoNiche's widths).
bw <- stats::setNames(w$levins_Bstd, w$OTU)
cm <- niche_breadth_community(E$econiche$counts, breadth = bw)
expect_true(rel(cm[names(E$econiche$community)], E$econiche$community) < 1e-12)
expect_identical(names(cm), rownames(E$econiche$counts))
# ... or from ecodive's own niche_breadth() (norm = 'none' as EcoNiche).
nbn <- niche_breadth(E$econiche$counts, norm = 'none')
expect_true(rel(niche_breadth_community(E$econiche$counts, nbn), E$econiche$community) < 1e-12)


#--------------------------------------------------
# EcolUtils' spec.gen(), given its null tables.
#--------------------------------------------------
for (case in E$spec) {
  tabs <- lapply(seq_len(dim(case$tables)[3]), function (k) case$tables[, , k])
  r <- core(case$x, index = case$method, norm = 'none', null_tables = tabs)
  expect_true(rel(r$obs, case$observed) < 1e-12, info = case$method)
  expect_true(rel(r$null_mean, case$mean) < 1e-12, info = case$method)
  expect_true(rel(r$lower, case$lower) < 1e-12, info = case$method)
  expect_true(rel(r$upper, case$upper) < 1e-12, info = case$method)
  cls <- c(SPECIALIST = 'specialist', GENERALIST = 'generalist', 'NON SIGNIFICANT' = 'neutral')[case$sign]
  expect_identical(as.character(r$class), unname(cls), info = case$method)
  expect_identical(A(r, 'n_draws'), length(tabs))
  # sds, z and p from the same null values.
  B <- sapply(tabs, function (m) {
    s <- switch(
      case$method,
      levins     = { p <- sweep(m, 2, colSums(m), '/'); 1 / colSums(p ^ 2) },
      shannon    = { p <- sweep(m, 2, colSums(m), '/'); -colSums(ifelse(p > 0, p * log(p), 0)) },
      occurrence = colSums(m > 0) )
  })
  expect_true(rel(r$null_sd, apply(B, 1, stats::sd)) < 1e-10, info = case$method)
  o  <- case$observed
  ge <- rowSums(B >= o - 1e-12 * pmax(abs(o), abs(B)))
  le <- rowSums(B <= o + 1e-12 * pmax(abs(o), abs(B)))
  expect_equal(r$p_value, pmin(1, 2 * (pmin(ge, le) + 1) / (length(tabs) + 1)), info = case$method)
  sdv <- apply(B, 1, stats::sd)
  z   <- ifelse(sdv > 1e-12 * rowMeans(B), (o - rowMeans(B)) / sdv, NA)
  expect_true(rel(r$z, z) < 1e-10, info = case$method)
  expect_identical(is.na(r$z), is.na(z), info = case$method)
}
# The occurrence case has observed values on the interval's ends: neutral.
s <- E$spec$occurrence
expect_true(any(s$observed == s$lower | s$observed == s$upper))

# The kept null values are the ones summarized.
case <- E$spec$levins
tabs <- lapply(seq_len(dim(case$tables)[3]), function (k) case$tables[, , k])
r <- core(case$x, index = 'levins', norm = 'none', null_tables = tabs, keep = TRUE)
nul <- A(r, 'null')
expect_identical(dim(nul), c(50L, ncol(case$x)))
expect_identical(colnames(nul), colnames(case$x))
expect_equal(colMeans(nul), r$null_mean, tolerance = 1e-14, check.attributes = FALSE)
expect_error(
  core(case$x, null_tables = list(case$x[-1, ])),
  'Each null table must be a numeric 12 x 15 matrix' )


#--------------------------------------------------
# vegan's quasiswap_count, statistically.
#--------------------------------------------------
for (nm in names(E$vegan_b)) {
  v <- E$vegan_b[[nm]]
  r <- niche_breadth_test(v$x, index = 'levins', norm = 'none', n_draws = 4000L, seed = 1L)
  se <- sqrt(v$sd ^ 2 / v$nsim + r$null_sd ^ 2 / 4000)
  z  <- (r$null_mean - v$mean) / se
  expect_true(max(abs(z)) < 4.5, info = nm)
  expect_true(all(abs(r$null_sd / v$sd - 1) < 0.1), info = nm)
}

# Every final table of tiny tables, as often as vegan's (two-sample
# chi-square, and each table's share within 4.5 SE).
for (nm in names(E$vegan_freq)) {
  v  <- E$vegan_freq[[nm]]
  N  <- 20000L
  et <- ntab(v$x, 'quasiswap_count', N, 5L)
  expect_true(all(vapply(et, function (m)
    all(rowSums(m) == rowSums(v$x)) && all(colSums(m) == colSums(v$x)) &&
      sum(m > 0) == sum(v$x > 0), logical(1))), info = nm)
  h  <- table(vapply(et, paste, character(1), collapse = ','))
  ks <- union(names(h), names(v$freq))
  a  <- as.numeric(h[ks]);      a[is.na(a)] <- 0
  b  <- as.numeric(v$freq[ks]); b[is.na(b)] <- 0
  pa <- a / N; pb <- b / v$nsim
  se <- sqrt(pmax(pa, pb, 1 / N) * (1 - pmin(pa, pb)) * (1 / N + 1 / v$nsim))
  expect_true(max(abs(pa - pb) / se) < 4.5, info = nm)
  # Two-sample chi-square for unequal sizes.
  k1 <- sqrt(v$nsim / N); k2 <- sqrt(N / v$nsim)
  ok <- a + b > 0
  chi <- sum((k1 * a[ok] - k2 * b[ok]) ^ 2 / (a[ok] + b[ok]))
  expect_true(stats::pchisq(chi, sum(ok) - 1, lower.tail = FALSE) > 1e-4, info = nm)
}


# Tables where the fill must rise: binary (r2dtable can give 2 x a
# permutation matrix, from which vegan's moves only keep the fill), and
# with no zeros (vegan's moves can't fill a last empty cell); vegan never
# finishes on these; ecodive turns to moves of one read when stuck.
bx <- matrix(c(1L, 0L, 1L, 1L, 1L, 0L, 0L, 1L, 1L), 3, 3)
set.seed(9)
dx <- matrix(stats::rpois(20 * 12, 5) + 1L, 20, 12)
for (m in list(bx, dx)) {
  tb <- ntab(m, 'quasiswap_count', 200L, 1L)
  expect_true(all(vapply(tb, function (u) sum(u > 0) == sum(m > 0) &&
    all(rowSums(u) == rowSums(m)) && all(colSums(u) == colSums(m)), logical(1))))
}
expect_true(all(vapply(ntab(bx, 'quasiswap_count', 50L, 1L), max, 1L) == 1L))


#--------------------------------------------------
# Null tables: margins, fill.
#--------------------------------------------------
set.seed(11)
mb <- matrix(0L, 30, 80)
for (i in 1:30) mb[i, ] <- stats::rmultinom(1, 2000, stats::rgamma(80, 0.1) * (stats::runif(80) < 0.3))
mb <- mb[, colSums(mb) > 0]
for (model in c('quasiswap_count', 'r2dtable')) {
  tb <- ntab(mb, model, 5L, 3L)
  expect_true(all(vapply(tb, function (m)
    is.integer(m) && all(rowSums(m) == rowSums(mb)) && all(colSums(m) == colSums(mb)), logical(1))), info = model)
  fills <- vapply(tb, function (m) sum(m > 0), double(1))
  if (model == 'quasiswap_count') expect_true(all(fills == sum(mb > 0)))
  else                            expect_true(all(fills > sum(mb > 0)))
}
expect_identical(ntab(mb, 'quasiswap', 2L, 3L), ntab(mb, 'quasiswap_count', 2L, 3L))
expect_identical(ntab(mb, 'r2dtable', 2L, 3L)[[2]], ntab(mb, 'r2dtable', 2L, 3L)[[2]])
expect_false(identical(ntab(mb, 'r2dtable', 1L, 3L), ntab(mb, 'r2dtable', 1L, 4L)))

# r2dtable: cell means r_i c_j / N (each cell is hypergeometric), over a
# table with large features (conditional hypergeometric draws) and small
# ones (one read at a time).
x0 <- matrix(c(30L, 0L, 5L, 1L, 0L, 2L, 40L, 3L, 0L, 1L, 8L, 9L, 50L, 0L, 0L, 1L), 4, 4)
N  <- sum(x0)
tb <- ntab(x0, 'r2dtable', 20000L, 2L)
mu <- outer(rowSums(x0), colSums(x0)) / N
v  <- outer(rowSums(x0) * (N - rowSums(x0)), colSums(x0) * (N - colSums(x0))) / (N ^ 2 * (N - 1))
cm <- Reduce(`+`, tb) / length(tb)
expect_true(max(abs(cm - mu) / sqrt(v / length(tb))) < 4.5)
cv <- Reduce(`+`, lapply(tb, function (m) (m - mu) ^ 2)) / length(tb)
expect_true(max(abs(cv / v - 1)) < 0.06)

# The hypergeometric sampler: mean and variance over 10^6 draws, and the
# distribution against dhyper(), for both of its algorithms (and the
# complement of a large sample).
hg <- function (n, good, bad, smp, seed = 1L)
  .Call(ecodive:::C_rng_hypergeom, as.integer(n), good, bad, smp, seed)
for (a in list(c(60, 40, 50), c(5, 95, 8), c(95, 5, 97), c(3000, 7000, 2500), c(1, 0, 1), c(0, 5, 3))) {
  d <- hg(1e6, a[1], a[2], a[3])
  Nt <- a[1] + a[2]; mu <- a[3] * a[1] / Nt
  vr <- a[3] * a[1] / Nt * (a[2] / Nt) * (Nt - a[3]) / max(Nt - 1, 1)
  expect_true(abs(mean(d) - mu) <= 4.5 * sqrt(vr / 1e6) + 1e-12, info = paste(a, collapse = ' '))
  if (vr > 0) expect_true(abs(stats::var(d) / vr - 1) < 0.01, info = paste(a, collapse = ' '))
  if (vr > 0 && Nt < 200) {
    k  <- 0:a[3]
    pr <- stats::dhyper(k, a[1], a[2], a[3])
    o  <- tabulate(d + 1, length(k))
    ok <- pr * 1e6 > 5
    chi <- sum((o[ok] - 1e6 * pr[ok]) ^ 2 / (1e6 * pr[ok]))
    expect_true(stats::pchisq(chi, sum(ok) - 1, lower.tail = FALSE) > 1e-4, info = paste(a, collapse = ' '))
  }
}
expect_identical(hg(5, 10, 10, 0), rep(0, 5))


#--------------------------------------------------
# Indices against plain R: every norm, groups, resources.
#--------------------------------------------------
set.seed(2)
x <- matrix(stats::rnbinom(9 * 7, mu = 6, size = 0.5), 9, 7,
            dimnames = list(paste0('S', 1:9), paste0('F', 1:7)))
x[, 3] <- 0L               # an absent feature
x[1, ] <- c(0, 0, 0, 0, 0, 0, 4)
for (norm in c('percent', 'none', 'hellinger', 'chord', 'binary')) {
  r <- niche_breadth(x, index = ALL, norm = norm)
  e <- ref_nb(x, norm)
  for (ix in setdiff(names(e), 'occurrence'))
    expect_true(rel(r[[ix]], e[[ix]]) < 1e-12, info = paste(norm, ix))
  expect_identical(r$occurrence, as.integer(e$occurrence), info = norm)
  expect_true(all(is.na(unlist(r[3, ALL[-6]]))) && r$total[3] == 0 && r$occurrence[3] == 0L, info = norm)
  expect_identical(A(r, 'norm'), norm)
}
g <- rep(c('a', 'b', 'c'), 3)
q <- c(a = 1, b = 2, c = 5)
r <- niche_breadth(x, index = ALL, groups = g, resources = q)
e <- ref_nb(x, 'percent', g, q)
for (ix in setdiff(names(e), 'occurrence'))
  expect_true(rel(r[[ix]], e[[ix]]) < 1e-12, info = ix)
expect_identical(names(r), c('feature', 'total', 'occurrence', ALL[-6]))
expect_identical(class(r), c('ecodive_niche_breadth', 'data.frame'))
expect_identical(A(r, 'method'), 'niche_breadth')
expect_identical(A(r, 'n_states'), 3L)
# Groups from `data`, and grouped breadth equals breadth on the group-mean
# table (with norm = 'none').
meta <- data.frame(row.names = rownames(x), site = g)
expect_identical(niche_breadth(x, groups = 'site', data = meta), niche_breadth(x, groups = g))
gm <- apply(x / rowSums(x), 2, function (v) tapply(v, g, mean))
expect_true(rel(niche_breadth(x, ALL, groups = g)$levins, niche_breadth(gm, ALL, norm = 'none')$levins) < 1e-12)
# NA groups are left out.
g2 <- g; g2[2] <- NA
expect_true(rel(niche_breadth(x, groups = g2)$levins_std,
                niche_breadth(x[-2, ], groups = g2[-2])$levins_std) < 1e-15)
# One state per sample, as a single feature in one state, or even.
y <- cbind(one = c(5, 0, 0, 0), even = c(3, 3, 3, 3), half = c(2, 2, 0, 0))
r <- niche_breadth(y, index = ALL, norm = 'none')
expect_equal(r$levins, c(1, 4, 2))
expect_equal(r$levins_std, c(0, 1, 1 / 3))
expect_equal(r$shannon, c(0, log(4), log(2)))
expect_equal(r$feinsinger, 1 - 0.5 * colSums(abs(sweep(y, 2, colSums(y), '/') - 1 / 4)), check.attributes = FALSE)
expect_equal(r$hurlbert, r$levins / 4)
expect_identical(r$occurrence, c(1L, 4L, 2L))
# K = 1 (B_A undefined), K = 2.
r <- niche_breadth(y, index = ALL, groups = rep('a', 4))
expect_true(all(is.na(r$levins_std)) && all(r$levins == 1) && all(r$feinsinger == 1))
r <- niche_breadth(y, index = 'levins', groups = c(1, 1, 2, 2), norm = 'none')
expect_equal(r$levins, c(1, 2, 1))


#--------------------------------------------------
# Input types, threads, determinism.
#--------------------------------------------------
xs <- E$econiche$counts
r1 <- niche_breadth(xs, index = ALL, cpus = 1L)
for (cp in c(2L, 4L)) expect_identical(niche_breadth(xs, index = ALL, cpus = cp), r1)
expect_identical(niche_breadth(t(xs), index = ALL, margin = 2L), r1)
if (requireNamespace('Matrix', quietly = TRUE)) {
  expect_identical(niche_breadth(Matrix::Matrix(xs, sparse = TRUE), index = ALL), r1)
}
if (requireNamespace('slam', quietly = TRUE)) {
  expect_identical(niche_breadth(slam::as.simple_triplet_matrix(xs), index = ALL), r1)
}
expect_identical(niche_breadth(xs > 0, index = 'levins', norm = 'none')$levins,
                 niche_breadth(xs, index = 'levins', norm = 'binary')$levins)

t1 <- niche_breadth_test(xs, n_draws = 40L, cpus = 1L, seed = 7L)
for (cp in c(2L, 4L)) expect_identical(niche_breadth_test(xs, n_draws = 40L, cpus = cp, seed = 7L), t1)
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(niche_breadth_test(Matrix::Matrix(xs, sparse = TRUE), n_draws = 40L, seed = 7L), t1)
# Feature blocks (each regenerating the same null tables).
for (lim in c(8 * 40 * 3, 1)) {
  tb <- core(xs, n_draws = 40L, cpus = 2L, seed = 7L, mem_limit = lim)
  attr(tb, 'null') <- NULL
  expect_identical(tb, t1)
}
expect_false(identical(niche_breadth_test(xs, n_draws = 40L, seed = 8L)$null_mean, t1$null_mean))
# r2dtable, grouped, another index and norm.
t2 <- niche_breadth_test(xs, 'shannon', groups = E$econiche$bins, norm = 'hellinger',
                         null_model = 'r2dtable', n_draws = 30L, cpus = 1L)
expect_identical(niche_breadth_test(xs, 'shannon', groups = E$econiche$bins, norm = 'hellinger',
                                    null_model = 'r2dtable', n_draws = 30L, cpus = 4L), t2)
expect_identical(A(t2, 'null_model'), 'r2dtable')
expect_identical(A(t2, 'n_states'), 5L)
expect_identical(t2$obs, niche_breadth(xs, 'shannon', groups = E$econiche$bins, norm = 'hellinger')$shannon)
t3 <- niche_breadth_test(xs, 'feinsinger', groups = E$econiche$bins, norm = 'chord',
                         resources = 5:1, n_draws = 20L)
expect_identical(names(A(t3, 'resources')), levels(factor(E$econiche$bins)))
expect_identical(t3$obs, niche_breadth(xs, 'feinsinger', groups = E$econiche$bins, norm = 'chord', resources = 5:1)$feinsinger)

# The result.
expect_identical(class(t1), c('ecodive_niche_breadth_test', 'data.frame'))
expect_identical(names(t1), c('feature', 'total', 'occurrence', 'obs', 'null_mean', 'null_sd',
                              'lower', 'upper', 'z', 'p_value', 'class'))
expect_identical(levels(t1$class), c('specialist', 'neutral', 'generalist'))
expect_identical(A(t1, 'index'), 'levins_std')
expect_identical(A(t1, 'null_model'), 'quasiswap_count')
expect_identical(A(t1, 'n_draws'), 40L)
expect_identical(A(t1, 'conf_level'), 0.95)
expect_identical(t1$obs, r1$levins_std)
expect_true(all(t1$p_value > 0 & t1$p_value <= 1))
expect_true(all(t1$lower <= t1$upper))


#--------------------------------------------------
# Classification on a crafted table: a feature in every sample equally is
# a generalist, one in a single sample a specialist (values as given, as
# EcolUtils).
#--------------------------------------------------
set.seed(5)
cr <- matrix(stats::rpois(20 * 12, 4), 20, 12)
cr[, 1]  <- 30L          # everywhere, evenly
cr[, 2]  <- 0L; cr[3, 2] <- 600L   # in one sample
dimnames(cr) <- list(paste0('S', 1:20), paste0('F', 1:12))
r <- niche_breadth_test(cr, n_draws = 199L, seed = 3L, norm = 'none')
expect_identical(as.character(r$class[1:2]), c('generalist', 'specialist'))
expect_true(r$z[1] > 0 && r$z[2] < 0)
expect_true(r$p_value[1] <= 0.01 && r$p_value[2] <= 0.01)


#--------------------------------------------------
# Community breadth.
#--------------------------------------------------
b  <- niche_breadth(x, index = 'levins')
cw <- niche_breadth_community(x, b, index = 'levins')
cu <- niche_breadth_community(x, b, weighted = FALSE, index = 'levins')
bv <- b$levins
ok <- !is.na(bv)
xw <- x[, ok]
expect_equal(unname(cw), unname(as.vector(xw %*% bv[ok]) / rowSums(xw)))
expect_equal(unname(cu), unname(as.vector((xw > 0) %*% bv[ok]) / rowSums(xw > 0)))
expect_identical(names(cw), rownames(x))
expect_identical(niche_breadth_community(x), niche_breadth_community(x, niche_breadth(x)))
expect_identical(niche_breadth_community(x, bv, index = 'levins'), cw)
expect_identical(niche_breadth_community(x, stats::setNames(rev(bv), rev(b$feature))), cw)
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(niche_breadth_community(Matrix::Matrix(x, sparse = TRUE), b, index = 'levins'), cw)
# A sample with no feature that has a breadth: NA.
z0 <- x; z0[2, ] <- 0
expect_true(is.na(qw(niche_breadth_community(z0, niche_breadth(x)))[2]))
expect_error(niche_breadth_community(x, b, index = 'shannon'), "has no column 'shannon'")
expect_error(niche_breadth_community(x, list(1)), '`breadth` must be')
expect_error(niche_breadth_community(x, 1:3), 'one value per feature')
expect_error(niche_breadth_community(x, weighted = NA), '`weighted`')


#--------------------------------------------------
# Edge cases and errors.
#--------------------------------------------------
z0 <- x; z0[4, ] <- 0L
expect_warning(r <- niche_breadth(z0), "Left out 1 sample with no counts: 'S4'")
expect_identical(A(r, 'n_states'), 8L)
expect_identical(r$levins_std, niche_breadth(x[-4, ])$levins_std)
expect_warning(niche_breadth_test(z0, n_draws = 3L), 'Left out 1 sample')
expect_error(niche_breadth(x * 0), 'Every sample in `counts` is empty')
expect_error(niche_breadth(x, groups = rep(NA, 9)), 'every value of `groups` is NA')
expect_error(niche_breadth(x, index = 'nope'), '`index` must be one or more of "levins"')
expect_error(niche_breadth_test(x, index = c('levins', 'shannon')), '`index` must be one of')
expect_error(niche_breadth_test(x, null_model = 'swap'), '`null_model` must be one of "quasiswap_count", "r2dtable", not \'swap\'')
expect_identical(niche_breadth(x, index = 'Levins.Std'), niche_breadth(x))
expect_error(niche_breadth(x, norm = 'clr'), '`norm` must be one of')
expect_error(niche_breadth(x, norm = NA), '`norm` must be one of')
expect_error(niche_breadth(-x), 'negative')
expect_error(niche_breadth(x + NA), 'NA, NaN')
expect_error(niche_breadth(matrix('a', 2, 2)), 'numeric')
expect_error(niche_breadth_test(x / 2, n_draws = 3L), 'whole numbers')
expect_error(niche_breadth_test(x, n_draws = 0), '`n_draws`')
expect_error(niche_breadth_test(x, conf_level = 1), '`conf_level`')
expect_error(niche_breadth_test(x, seed = 1.5), '`seed`')
expect_error(niche_breadth(x, index = 'hurlbert', resources = 1:3), 'one value per state \\(9\\)')
expect_error(niche_breadth(x, index = 'hurlbert', resources = -(1:9)), 'positive numbers')
expect_error(niche_breadth(x, index = 'hurlbert', groups = g, resources = c(a = 1, b = 2)),
             "no value for state 'c'")
expect_error(niche_breadth(x, groups = 'site'), 'names a column, but `data` is not given')
expect_error(niche_breadth(x, groups = 'site', data = 1:3), '`data` must be a data.frame')
expect_error(niche_breadth(x, index = 1), '`index` must be one or more of')
expect_error(niche_breadth_test(x, index = character(0)), '`index` must be one of')
z2 <- unname(x); z2[c(2, 5), ] <- 0L
expect_warning(niche_breadth(z2), "Left out 2 samples with no counts: '2', '5'")
expect_error(niche_breadth(x, index = 'hurlbert', groups = g, resources = c(a = 1)),
             "no value for states 'b', 'c'")
# Groups as a factor (unused levels dropped), and `data` without row names.
gf <- factor(g, levels = c('z', 'a', 'b', 'c'))
expect_identical(niche_breadth(x, groups = gf), niche_breadth(x, groups = g))
expect_identical(niche_breadth(x, groups = 'site', data = data.frame(site = g)),
                 niche_breadth(x, groups = g))
# Proportions are fine without the test.
expect_true(rel(niche_breadth(x / rowSums(x), norm = 'none')$levins, niche_breadth(x)$levins) < 1e-12)


#--------------------------------------------------
# print() and plot().
#--------------------------------------------------
out <- utils::capture.output(v <- withVisible(print(r1)))
expect_false(v$visible)
expect_true(any(grepl('Niche breadth across 60 states', out, fixed = TRUE)))
out <- utils::capture.output(print(t1))
expect_true(any(grepl('Niche breadth null model test', out, fixed = TRUE)))
expect_true(any(grepl("Standardized Levins' B (B_A); quasiswap_count null model, 40 draws, 95% interval", out, fixed = TRUE)))
tab <- table(t1$class)
expect_true(any(grepl(sprintf('%d generalists?, %d neutral, %d specialists?',
                              tab[['generalist']], tab[['neutral']], tab[['specialist']]), out)))
out <- utils::capture.output(print(r1[1:3, ]))
expect_true(any(grepl('Niche breadth', out, fixed = TRUE)))
out <- utils::capture.output(print(t1[1:3, ]))
expect_true(any(grepl('Niche breadth null model test', out, fixed = TRUE)))

# Header lines without the attributes, and with one of a class.
y <- r1; attr(y, 'n_states') <- NULL
expect_identical(ecodive:::niche_breadth_label(y), 'Niche breadth')
y <- t1; attr(y, 'index') <- NULL
expect_identical(ecodive:::niche_breadth_test_label(y), 'Niche breadth null model test')
y <- t1; y$class[] <- 'neutral'; y$class[1:2] <- c('generalist', 'specialist')
expect_identical(ecodive:::niche_breadth_test_label(y)[3],
                 sprintf('1 generalist, %d neutral, 1 specialist', nrow(y) - 2L))

drawn <- function (x, ...) {
  v <- withVisible(plot(x, ...))
  identical(v$value, x) && !v$visible
}
grDevices::pdf(NULL)
expect_true(drawn(r1))
expect_true(drawn(r1, 'shannon', main = 'x'))
expect_true(drawn(niche_breadth(xs, 'occurrence')))
expect_true(drawn(niche_breadth(xs, norm = 'hellinger')))
expect_true(drawn(t1))
expect_true(drawn(t1, 'breadth', legend = NULL, pch = 1))
expect_true(drawn(t2, legend = 'topleft'))
expect_error(plot(r1, 'nope'), '`index` must be one of the columns')
expect_error(plot(t1, 'nope'), '`type`')
y <- r1; attr(y, 'n_states') <- NULL
expect_error(plot(y), 'lost its attributes')
y <- t1; attr(y, 'index') <- NULL
expect_error(plot(y), 'lost its attributes')
y <- r1; y$total <- 0
expect_error(plot(y), 'no features to plot')
y <- t1; y$obs <- NA
expect_error(plot(y), 'no features to plot')
grDevices::dev.off()

# The titles.
titles <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  plot(x, ...)
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
    a <- unlist(op[[2]], recursive = TRUE)
    a[vapply(a, is.character, logical(1))]
  }))
  gsub('\n', ' ', unique(unlist(txt)))
}
expect_true('Niche Breadth' %in% titles(r1))
expect_true("Standardized Levins' B (B_A)" %in% titles(r1, 'levins_std'))
expect_true("Levins' B" %in% titles(r1))
expect_true('Mean relative abundance' %in% titles(r1))
expect_true('Mean abundance' %in% titles(nbn))
expect_true('Generalists and Specialists' %in% titles(t1))
expect_true("Standardized Levins' B (B_A); quasiswap_count null model, 40 draws" %in% titles(t1))
expect_true('Mean abundance (hellinger)' %in% titles(t2))

# R's random numbers are untouched.
set.seed(1); s0 <- .Random.seed
invisible(niche_breadth_test(x, n_draws = 5L))
expect_identical(.Random.seed, s0)
