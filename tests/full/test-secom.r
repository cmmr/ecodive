#test_that("secom", {

  # secom_pearson(), secom_spearman(), secom_distance(): against ANCOMBC
  # 2.4.0's secom_linear() and secom_dist() (data-raw/expected/secom.r; the
  # CV on ANCOMBC's own splits), against base R (cor(), cor.test(), the
  # permutation test, the CV losses), identities, edge cases, threading,
  # table types, and the network functions.

  ref <- readRDS(file.path('expected', 'secom.rds'))

  plain  <- function (d) as.vector(unclass(d))
  maxabs <- function (a, b) max(abs(a - b), na.rm = TRUE)
  quiet  <- function (expr) suppressWarnings(expr)

  # feature_assoc() with each method's own arguments of these.
  fa <- function (counts, id, n_splits = 3L, permutations = 19L, ...) {
    if (id == 'secom_distance') quiet(feature_assoc(counts, id, permutations = permutations, ...))
    else                        quiet(feature_assoc(counts, id, n_splits = n_splits, ...))
  }

  # Packed pairs (i < j), in a dist's order.
  pairs_of <- function (D) {
    cbind(
      i = unlist(lapply(seq_len(D - 1L), function (i) rep(i, D - i))),
      j = unlist(lapply(seq_len(D - 1L), function (i) (i + 1L):D)) )
  }


  # -----------------------------------------------------------------------
  # ANCOMBC 2.4.0: the biases, the bias-corrected abundances, the
  # correlations, their p-values and co-occurrence counts, the threshold
  # grid, the CV errors on the same splits, the chosen threshold, and the
  # thresholded and p-value-filtered pairs.
  # -----------------------------------------------------------------------

  cases <- grep('_', names(ref), value = TRUE)
  expect_identical(length(cases), 8L)

  for (nm in cases) {
    cc   <- ref[[nm]]
    tab  <- ref$tables[[cc$table]]
    id   <- if (!is.null(cc$dcorr)) 'secom_distance'
            else if (cc$method == 'spearman') 'secom_spearman' else 'secom_pearson'
    dist <- id == 'secom_distance'

    got <- quiet(secom_details(
      tab$counts, id, pseudocount = cc$pseudocount, bias_counts = tab$bias_counts,
      winsorize = if (dist) c(0.05, 0.95) else cc$winsorize,
      max_bias_corr = if (dist) 0.5 else cc$max_bias_corr,
      splits = cc$splits, permutations = if (dist) cc$permutations else 0L,
      cpus = 2L ))
    r <- got$result

    expect_identical(names(got$bias), names(cc$s_diff_hat), info = nm)
    expect_true(maxabs(got$bias, cc$s_diff_hat) < 1e-12, info = nm)
    if (!is.null(cc$y_hat)) {
      expect_identical(is.na(got$y), is.na(cc$y_hat), info = nm)
      expect_true(maxabs(got$y, cc$y_hat) < 1e-12, info = nm)
      expect_identical(dimnames(got$y), dimnames(cc$y_hat), info = nm)
    }
    expect_identical(attr(r, 'Labels'), colnames(tab$counts), info = nm)
    expect_identical(attr(r, 'n_pairs'), cc$mat_cooccur, info = nm)

    if (dist) {
      expect_true(maxabs(plain(r), cc$dcorr) < 1e-12, info = nm)
      expect_identical(is.na(plain(r)), is.na(cc$dcorr), info = nm)

      # p-values: on the grid of 1 / (R + 1), as energy's; in distribution
      # like ANCOMBC's (different permutations).
      R  <- cc$permutations
      pe <- attr(r, 'p_value')
      pa <- cc$dcorr_hits / (R + 1)
      expect_true(all(cc$dcorr_hits >= 1L & cc$dcorr_hits <= R + 1L), info = nm)
      expect_true(all(abs(pe * (R + 1) - round(pe * (R + 1))) < 1e-9), info = nm)
      se <- sqrt(2 * pmax(pa * (1 - pa), 1 / R) / R)
      expect_true(mean(abs(pe - pa) > 4 * se) < 0.01, info = nm)
      expect_true(cor(pe, pa) > 0.97, info = nm)
      next
    }

    expect_identical(is.na(plain(r)), is.na(cc$corr), info = nm)
    expect_true(maxabs(plain(r), cc$corr) < 1e-12, info = nm)

    # Hmisc's p-values are 1 - pt(): equal to 2.2e-16 absolute.
    expect_true(maxabs(attr(r, 'p_value'), cc$corr_p) < 1e-13, info = nm)

    expect_true(maxabs(attr(r, 'thresholds'), cc$thresh_grid) < 1e-15, info = nm)
    expect_true(maxabs(attr(r, 'cv_error'), cc$cv_error) < 1e-12 * max(cc$cv_error), info = nm)
    # The same threshold of the grid (whose values can differ in the last
    # bit, with the largest correlation).
    expect_identical(which.min(attr(r, 'cv_error')), match(cc$thresh_opt, cc$thresh_grid), info = nm)
    expect_true(abs(attr(r, 'threshold') - cc$thresh_opt) < 1e-15, info = nm)
    expect_identical(got$splits, cc$splits, info = nm)

    # Pearson1 (corr_th) and Pearson2 (corr_fl) through assoc_pairs().
    v  <- plain(r)
    th <- which(!is.na(v) & abs(v) > attr(r, 'threshold') & v != 0)
    expect_identical(th, cc$corr_th, info = nm)
    expect_identical(nrow(assoc_pairs(r)), length(cc$corr_th), info = nm)
    fl <- assoc_pairs(r, threshold = 0, alpha = 0.005, p_adjust = 'none')
    expect_identical(nrow(fl), length(cc$corr_fl), info = nm)
    expect_identical(sort(abs(fl$association)), sort(abs(v[cc$corr_fl])), info = nm)
  }

  # The cases cover zeros, the false-positive filter, winsorising at other
  # quantiles, a pseudocount, and biases from a finer table.
  expect_true(any(ref$zeros_pearson$mat_cooccur < 27L))
  expect_true(sum(ref$zeros_filter$corr == 0 & ref$zeros_filter$corr_p == 1) > 0)
  expect_identical(ncol(ref$tables$agg$bias_counts), 100L)
  # ... and distance correlations with 60 or more samples in common (the
  # O(n log n) algorithm), and fewer (the direct one).
  expect_true(all(ref$large_distance$mat_cooccur >= 60L))
  expect_true(all(ref$zeros_distance$mat_cooccur < 60L) && all(ref$agg_distance$mat_cooccur < 60L))


  # -----------------------------------------------------------------------
  # Base R: cor(), cor.test(), the CV losses, the permutation test.
  # -----------------------------------------------------------------------

  set.seed(5)
  n <- 30; D <- 12
  logc <- rnorm(n)
  base <- matrix(rnorm(n * D), n, D)
  base[, 2] <- base[, 1] + rnorm(n, sd = 0.5)
  x <- matrix(rpois(n * D, exp(base + 2.5 + logc)), n, D,
              dimnames = list(paste0('s', 1:n), paste0('f', 1:D)))
  x[3, 4] <- 0; x[7, 4] <- 0; x[3, 5] <- 0
  expect_true(any(x == 0))

  for (id in c('secom_pearson', 'secom_spearman')) {
    det <- quiet(secom_details(x, id, n_splits = 4L, seed = 3L, cpus = 1L))
    w   <- det$w
    pr  <- pairs_of(D)
    meth <- if (id == 'secom_pearson') 'pearson' else 'spearman'
    cm  <- quiet(cor(w, method = meth, use = 'pairwise.complete.obs'))
    expect_true(maxabs(det$r_raw, cm[pr]) < 1e-14, info = id)

    # p-values: cor.test()'s (Pearson; for Spearman, the t approximation).
    ref_p <- vapply(seq_len(nrow(pr)), function (k) {
      ok <- !is.na(w[, pr[k, 1]]) & !is.na(w[, pr[k, 2]])
      if (meth == 'pearson') return (cor.test(w[ok, pr[k, 1]], w[ok, pr[k, 2]])$p.value)
      rr <- cor(rank(w[ok, pr[k, 1]]), rank(w[ok, pr[k, 2]])); m <- sum(ok)
      2 * pt(-abs(rr * sqrt((m - 2) / (1 - rr^2))), m - 2)
    }, numeric(1))
    p <- attr(det$result, 'p_value')
    expect_true(max(abs(p - ref_p) / ref_p) < 1e-10, info = id)

    # The CV losses on the splits used: the Frobenius norm of
    # thresholded training correlations minus test ones (NA: 0).
    grid <- attr(det$result, 'thresholds')
    for (s in seq_len(ncol(det$splits))) {
      tr <- det$splits[, s]
      c1 <- quiet(cor(w[tr, ],  method = meth, use = 'pairwise.complete.obs'))
      c2 <- quiet(cor(w[-tr, ], method = meth, use = 'pairwise.complete.obs'))
      loss <- vapply(grid, function (th) {
        m <- c1; m[!is.na(m) & abs(m) <= th] <- 0
        d <- m - c2; d[is.na(d)] <- 0
        norm(d, 'F') }, numeric(1))
      expect_true(maxabs(det$loss[s, ], loss) < 1e-12, info = paste(id, s))
    }
    expect_equal(attr(det$result, 'cv_error'), colMeans(det$loss), tolerance = 1e-15)
    expect_identical(attr(det$result, 'threshold'), grid[which.min(colMeans(det$loss))])
    expect_identical(dim(det$splits), c(as.integer(n - floor(n / log(n))), 4L))
    expect_true(all(apply(det$splits, 2, anyDuplicated) == 0))
  }

  # Ties (small counts) and missing values: Spearman ranks each pair's
  # samples in common, with midranks, as cor() does; and the CV losses.
  set.seed(9)
  tx <- matrix(rpois(400, 3), 40, 10)
  tx[sample(400, 60)] <- 0
  dt <- quiet(secom_details(tx, 'secom_spearman', n_splits = 3L, cpus = 2L))
  cm <- quiet(cor(dt$w, method = 'spearman', use = 'pairwise.complete.obs'))
  expect_true(maxabs(dt$r_raw, cm[lower.tri(cm)]) < 1e-14)
  expect_identical(is.na(dt$r_raw), is.na(cm[lower.tri(cm)]))
  for (s in 1:3) {
    tr <- dt$splits[, s]
    c1 <- quiet(cor(dt$w[tr, ],  method = 'spearman', use = 'pairwise.complete.obs'))
    c2 <- quiet(cor(dt$w[-tr, ], method = 'spearman', use = 'pairwise.complete.obs'))
    loss <- vapply(attr(dt$result, 'thresholds'), function (th) {
      m <- c1; m[!is.na(m) & abs(m) <= th] <- 0
      d <- m - c2; d[is.na(d)] <- 0
      norm(d, 'F') }, numeric(1))
    expect_true(maxabs(dt$loss[s, ], loss) < 1e-12, info = s)
  }

  # Distance correlation and its permutation test, in base R, with the
  # permutations secom_distance() uses (secom_perms()).
  dcor_ref <- function (a, b) {
    A <- as.matrix(dist(a)); B <- as.matrix(dist(b))
    dc <- function (M) M - outer(rowMeans(M), colMeans(M), '+') + mean(M)
    A <- dc(A); B <- dc(B)
    v <- mean(A * A) * mean(B * B)
    if (v <= 0) return (list(r = 0, A = A, B = B, den = 0))
    list(r = sqrt(max(mean(A * B) / sqrt(v), 0)), A = A, B = B, den = sqrt(v))
  }
  det <- quiet(secom_details(x, 'secom_distance', permutations = 49L, seed = 7L, cpus = 2L))
  w   <- det$w
  pr  <- pairs_of(D)
  for (k in c(1L, 3L, 22L, 40L)) {          # 3 and 4 have missing values
    ok <- !is.na(w[, pr[k, 1]]) & !is.na(w[, pr[k, 2]])
    a  <- w[ok, pr[k, 1]]; b <- w[ok, pr[k, 2]]
    dr <- dcor_ref(a, b)
    expect_true(abs(det$r_raw[k] - dr$r) < 1e-12, info = k)
    P  <- secom_perms(sum(ok), 49L, 7L, k)
    rb <- apply(P, 2, function (q) sqrt(max(mean(dr$A * dr$B[q, q]) / dr$den, 0)))
    expect_identical(attr(det$result, 'p_value')[k], (sum(rb >= dr$r - sqrt(.Machine$double.eps)) + 1) / 50, info = k)
    expect_true(all(apply(P, 2, function (q) setequal(q, seq_len(sum(ok))))))
  }
  expect_identical(attr(det$result, 'n_pairs')[3], sum(x[, 1] > 0 & x[, 4] > 0))

  # The same with 60 or more samples in common (the O(n log n) algorithm,
  # Huo & Szekely 2016), with ties (rounded values), and pairs on both
  # sides of 60.
  set.seed(6)
  big <- matrix(rpois(90 * 6, exp(rnorm(90 * 6, 4))), 90, 6)
  big[, 2] <- round(sqrt(big[, 1]) * 10 + rpois(90, 3))
  big[1:40, 6] <- 0
  dbig <- quiet(secom_details(big, 'secom_distance', permutations = 39L, seed = 2L, cpus = 2L))
  np   <- attr(dbig$result, 'n_pairs')
  expect_true(any(np >= 60L) && any(np < 60L))
  prb  <- pairs_of(6)
  for (k in seq_along(np)) {
    ok <- !is.na(dbig$w[, prb[k, 1]]) & !is.na(dbig$w[, prb[k, 2]])
    dr <- dcor_ref(dbig$w[ok, prb[k, 1]], dbig$w[ok, prb[k, 2]])
    expect_true(abs(dbig$r_raw[k] - dr$r) < 1e-12, info = k)
    P  <- secom_perms(sum(ok), 39L, 2L, k)
    rb <- apply(P, 2, function (q) sqrt(max(mean(dr$A * dr$B[q, q]) / dr$den, 0)))
    expect_identical(attr(dbig$result, 'p_value')[k], (sum(rb >= dr$r - sqrt(.Machine$double.eps)) + 1) / 40, info = k)
  }
  # Constant features (winsorised to their medians) on 60 or more samples:
  # 0 and p 1.
  dcon <- quiet(secom_distance(big, winsorize = c(0.5, 0.5), permutations = 9L, cpus = 1L))
  expect_true(all(as.vector(dcon) == 0) && all(attr(dcon, 'p_value') == 1))
  expect_true(attr(det$result, 'n_pairs')[3] < n)


  # -----------------------------------------------------------------------
  # Identities.
  # -----------------------------------------------------------------------

  # Exactly proportional features: r = rho = dCor = 1 (no winsorising).
  y <- x
  y[, 2] <- 2 * y[, 1]
  for (id in c('secom_pearson', 'secom_spearman', 'secom_distance')) {
    z <- fa(y, id, winsorize = c(0, 1), permutations = 9L, cpus = 1L)
    expect_equal(as.matrix(z)[1, 2], 1, tolerance = 1e-12, info = id)
  }
  # Distance correlation catches a nonlinear dependence that Pearson misses.
  set.seed(2)
  u <- runif(40, -2, 2)
  nl <- cbind(a = round(exp(u + 4)), b = round(exp(u^2 + 3)), matrix(rpois(40 * 3, 50), 40, 3))
  zp <- quiet(secom_pearson(nl, winsorize = c(0, 1), cpus = 1L))
  zd <- quiet(secom_distance(nl, winsorize = c(0, 1), permutations = 199L, cpus = 1L))
  expect_true(abs(as.matrix(zp)[1, 2]) < 0.3)
  expect_true(as.matrix(zd)[1, 2] > 0.4 && attr(zd, 'p_value')[1] <= 0.01)
  expect_true(all(zd >= 0 & zd <= 1))

  # The false-positive filter: two features that track the sample biases.
  xt <- x
  xt[, 7] <- round(exp(3 + 2.5 * logc + rnorm(n, sd = 0.01)))
  xt[, 8] <- round(exp(3 + 2.5 * logc + rnorm(n, sd = 0.01)))
  dt <- quiet(secom_details(xt, 'secom_pearson', n_splits = 2L, cpus = 1L))
  expect_true(all(dt$corr_s[c('f7', 'f8')] > 0.5))
  k78 <- which(pr[, 1] == 7 & pr[, 2] == 8)
  expect_true(abs(dt$r_raw[k78]) > 0.5)
  expect_identical(plain(dt$result)[k78], 0)
  expect_identical(attr(dt$result, 'p_value')[k78], 1)
  flagged <- names(which(dt$corr_s > 0.5))
  keep <- !(colnames(xt)[pr[, 1]] %in% flagged & colnames(xt)[pr[, 2]] %in% flagged)
  expect_identical(plain(dt$result)[keep], dt$r_raw[keep])
  off <- quiet(secom_details(xt, 'secom_pearson', n_splits = 2L, max_bias_corr = Inf, cpus = 1L))
  expect_identical(plain(off$result), off$r_raw)


  # -----------------------------------------------------------------------
  # Threads, table types, margin, seeds.
  # -----------------------------------------------------------------------

  xz <- ref$tables$zeros$counts[, 1:30]
  for (id in c('secom_pearson', 'secom_spearman', 'secom_distance')) {
    f  <- function (...) fa(xz, id, ...)
    r1 <- f(cpus = 1L)
    expect_identical(f(cpus = 2L), r1, info = id)
    expect_identical(f(cpus = 4L), r1, info = id)
    expect_identical(fa(t(xz), id, margin = 2L, cpus = 2L), r1, info = id)
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(fa(Matrix::Matrix(xz, sparse = TRUE), id, cpus = 3L), r1, info = id)
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(fa(slam::as.simple_triplet_matrix(xz), id, cpus = 2L), r1, info = id)
    expect_identical(f(cpus = 1L, seed = 0L), r1, info = id)
    expect_false(identical(f(cpus = 1L, seed = 5L), r1), info = id)
  }


  # -----------------------------------------------------------------------
  # bias_counts.
  # -----------------------------------------------------------------------

  agg  <- ref$tables$agg
  r1   <- quiet(secom_pearson(agg$counts, bias_counts = agg$bias_counts, n_splits = 2L, cpus = 1L))
  rev_ <- rev(seq_len(nrow(agg$bias_counts)))
  expect_identical(quiet(secom_pearson(agg$counts, bias_counts = agg$bias_counts[rev_, ], n_splits = 2L, cpus = 1L)), r1)
  expect_identical(quiet(secom_pearson(agg$counts, bias_counts = unname(agg$bias_counts), n_splits = 2L, cpus = 1L)), r1)
  expect_identical(quiet(secom_pearson(t(agg$counts), bias_counts = t(agg$bias_counts), margin = 2L, n_splits = 2L, cpus = 1L)), r1)
  # The default: the biases from `counts` itself, with a warning for < 50 features.
  expect_warning(secom_pearson(agg$counts, n_splits = 2L, cpus = 1L), 'estimated from 20 features')
  expect_error(secom_pearson(agg$counts, bias_counts = agg$bias_counts[-1, ]), 'same samples')
  bc <- agg$bias_counts; rownames(bc)[1] <- 'other'
  expect_error(secom_pearson(agg$counts, bias_counts = bc), 'same samples')
  expect_error(secom_pearson(agg$counts, bias_counts = -agg$bias_counts), 'negative')


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  # A pair with no samples in common, and an all-zero feature: 0 and p 1.
  e <- x
  e[1:15, 9] <- 0; e[16:30, 10] <- 0
  e[, 11] <- 0
  expect_warning(
    de <- secom_details(e, 'secom_pearson', n_splits = 2L, cpus = 1L),
    'fewer than 10 samples in common' )
  k <- which(pr[, 1] == 9 & pr[, 2] == 10)
  expect_identical(attr(de$result, 'n_pairs')[k], 0L)
  expect_identical(plain(de$result)[k], 0)
  expect_identical(attr(de$result, 'p_value')[k], 1)
  k11 <- which(pr[, 1] == 11 | pr[, 2] == 11)
  expect_true(all(plain(de$result)[k11] == 0) && all(attr(de$result, 'p_value')[k11] == 1))
  expect_true(all(is.na(de$y[, 11])) && is.na(de$corr_s[11]))
  dd <- quiet(secom_distance(e, permutations = 9L, cpus = 1L))
  expect_identical(plain(dd)[k], 0)
  expect_identical(attr(dd, 'p_value')[k], 1)

  # Constant features (winsorised to their medians): NA correlations with
  # p-value 1 (distance correlation 0), and all thresholds 0.
  expect_warning(
    r2 <- secom_pearson(x, winsorize = c(0.5, 0.5), n_thresholds = 5L, n_splits = 2L, cpus = 1L),
    'are NA' )
  expect_true(all(is.na(plain(r2))) && all(attr(r2, 'p_value') == 1))
  expect_identical(attr(r2, 'thresholds'), rep(0, 5))
  expect_identical(attr(r2, 'threshold'), 0)
  d2 <- quiet(secom_distance(x, winsorize = c(0.5, 0.5), permutations = 9L, cpus = 1L))
  expect_true(all(plain(d2) == 0) && all(attr(d2, 'p_value') == 1))

  # Two samples in common: r = +-1, p = 0 (as Hmisc's rcorr()).
  e3 <- x; e3[3:30, 9] <- 0; e3[, 10] <- c(5, 9, rep(0, 28))
  r3 <- quiet(secom_pearson(e3, n_splits = 2L, max_bias_corr = Inf, cpus = 1L))
  k  <- which(pr[, 1] == 9 & pr[, 2] == 10)
  expect_identical(attr(r3, 'n_pairs')[k], 2L)
  expect_identical(abs(plain(r3)[k]), 1)
  expect_identical(attr(r3, 'p_value')[k], 0)

  # A sample with no counts in the bias features: missing bias and values.
  e4 <- x; e4[5, ] <- 0
  expect_warning(
    r4 <- secom_details(e4, 'secom_pearson', n_splits = 2L, cpus = 1L),
    'missing' )
  expect_true(is.na(r4$bias[5]) && all(is.na(r4$y[5, ])))
  expect_identical(max(attr(r4$result, 'n_pairs')), 29L)

  # No usable bias features; too few samples or features.
  expect_error(secom_pearson(diag(3) * 5), 'No feature can be used')
  expect_error(secom_pearson(x[1:2, ]), 'at least 3 samples')
  expect_error(secom_pearson(x[, 1, drop = FALSE]), 'at least 2 features')

  # Three samples: one training sample per split, so no CV correlations:
  # every loss is 0 and the first threshold (0) is chosen.
  r5 <- quiet(secom_details(x[1:3, 1:4], n_thresholds = 5L, n_splits = 2L, cpus = 1L))
  expect_identical(nrow(r5$splits), 1L)
  expect_true(all(r5$loss == 0))
  expect_identical(attr(r5$result, 'threshold'), 0)

  # Unnamed features and samples.
  u <- quiet(secom_pearson(unname(x), n_splits = 2L, cpus = 1L))
  expect_null(attr(u, 'Labels'))
  expect_null(names(attr(u, 'bias')))
  expect_identical(plain(u), plain(quiet(secom_pearson(x, n_splits = 2L, cpus = 1L))))


  # -----------------------------------------------------------------------
  # Arguments.
  # -----------------------------------------------------------------------

  expect_error(secom_pearson(x, winsorize = 0.05), 'winsorize')
  expect_error(secom_pearson(x, winsorize = c(0.9, 0.1)), 'winsorize')
  expect_error(secom_pearson(x, winsorize = c(-0.1, 0.9)), 'winsorize')
  expect_error(secom_pearson(x, max_bias_corr = NA), 'max_bias_corr')
  expect_error(secom_pearson(x, max_bias_corr = c(1, 2)), 'max_bias_corr')
  expect_error(secom_pearson(x, n_thresholds = 0), 'n_thresholds')
  expect_error(secom_pearson(x, n_splits = 1.5), 'n_splits')
  expect_error(secom_distance(x, permutations = -1), 'permutations')
  expect_error(secom_pearson(x, pseudocount = -1), 'pseudocount')
  expect_error(secom_pearson(x, pseudocount = NA), 'pseudocount')
  expect_error(secom_pearson(x, seed = 1.5), 'seed')
  expect_error(secom_pearson(x, clust = 'nope'), 'clust')
  expect_error(secom_pearson(-x), 'negative')
  xna <- x; xna[1, 1] <- NA
  expect_error(secom_pearson(xna), 'NA')
  expect_error(secom_pearson(x == 0 & FALSE), 'No feature can be used')
  expect_error(secom_pearson(matrix('a', 3, 3)), 'numeric')
  expect_error(secom_details(x, splits = matrix(1L, 2, 2)))


  # -----------------------------------------------------------------------
  # The result, clustering, plots and the network functions.
  # -----------------------------------------------------------------------

  r <- quiet(secom_pearson(xz, n_splits = 3L, cpus = 2L))
  expect_identical(attr(r, 'method'), 'secom_pearson')
  expect_identical(attr(r, 'display')$title, 'SECOM (Pearson)')
  expect_identical(attr(quiet(secom_spearman(xz, n_splits = 2L)), 'display')$title, 'SECOM (Spearman)')
  d <- quiet(secom_distance(xz, permutations = 19L, cpus = 2L))
  expect_identical(attr(d, 'display')$title, 'SECOM (distance correlation)')
  expect_null(attr(quiet(secom_distance(xz, permutations = 0L)), 'p_value'))
  expect_identical(attr(r, 'n_samples'), nrow(xz))
  expect_identical(names(attr(r, 'bias')), rownames(xz))
  expect_true(is_similarity(r) && is_similarity(d))
  expect_identical(dist_plot_name(r)$unit, 'features')
  expect_true(any(grepl('SECOM \\(Pearson\\)', utils::capture.output(print(r)))))

  # The threshold is strict (|r| > threshold), as ANCOMBC's.
  thr <- attr(r, 'threshold')
  ap  <- assoc_pairs(r)
  expect_true(isTRUE(attr(ap, 'strict')) && attr(ap, 'threshold') == thr)
  expect_identical(nrow(ap), sum(abs(plain(r)) > thr, na.rm = TRUE))
  an <- assoc_network(r, cpus = 2L)
  expect_identical(nrow(an$edges), nrow(ap))
  rr  <- r
  th3 <- sort(abs(plain(r)), decreasing = TRUE)[3]
  attr(rr, 'threshold') <- th3
  expect_identical(nrow(assoc_pairs(rr)), 2L)
  expect_identical(nrow(assoc_network(rr)$edges), 2L)
  expect_identical(nrow(assoc_pairs(rr, threshold = th3)), 3L)
  expect_identical(nrow(assoc_pairs(d)), sum(plain(d) >= 0.3))

  # Clustering keeps p_value and n_pairs with the triangle.
  rc <- quiet(secom_pearson(xz, n_splits = 3L, clust = 'average', cpus = 2L))
  m  <- as.matrix(r); mc <- as.matrix(rc)
  expect_equal(mc, m[rownames(mc), colnames(mc)])
  pm <- function (z, a) { M <- as.matrix(z); M[] <- 0; M[lower.tri(M)] <- attr(z, a); M + t(M) }
  expect_equal(pm(rc, 'p_value'), pm(r, 'p_value')[rownames(mc), colnames(mc)])
  expect_equal(pm(rc, 'n_pairs'), pm(r, 'n_pairs')[rownames(mc), colnames(mc)])
  expect_identical(attr(rc, 'bias'), attr(r, 'bias'))

  # Differential associations with each pair's own sample count.
  r_a <- quiet(secom_pearson(xz[1:13, ], n_splits = 2L, cpus = 1L))
  r_b <- quiet(secom_pearson(xz[14:27, ], n_splits = 2L, cpus = 1L))
  df  <- assoc_network_diff(r_a, r_b)
  npa <- attr(r_a, 'n_pairs'); npb <- attr(r_b, 'n_pairs')
  ok  <- npa > 3 & npb > 3 & abs(plain(r_a)) < 1 & abs(plain(r_b)) < 1
  expect_equal(df$z[ok], ((atanh(plain(r_a)) - atanh(plain(r_b))) / sqrt(1 / (npa - 3) + 1 / (npb - 3)))[ok], tolerance = 1e-14)
  expect_error(assoc_network_diff(quiet(secom_spearman(xz, n_splits = 2L)), quiet(secom_spearman(xz, n_splits = 2L))), 'Pearson-type')
  sm <- r_a; attr(sm, 'n_pairs')[1] <- 3L
  expect_true(is.na(assoc_network_diff(sm, r_b)$z[1]))

  # assoc_network_compare() re-runs SECOM through feature_assoc().
  grp <- rep(c('a', 'b'), c(13, 14))
  cmp <- quiet(assoc_network_compare(
    assoc_network(r_a), assoc_network(r_b), permutations = 3L, counts = xz,
    groups = grp, assoc_args = list(n_splits = 2L), cpus = 2L ))
  expect_true(inherits(cmp, 'ecodive_network_compare'))
  expect_identical(attr(cmp, 'method'), 'secom_pearson')

  # The registry.
  expect_identical(match_feature_assoc('secomlinear')$id, 'secom_pearson')
  expect_identical(match_feature_assoc('SECOM (Pearson1)')$id, 'secom_pearson')
  expect_identical(match_feature_assoc('secom_spear')$id, 'secom_spearman')
  expect_identical(match_feature_assoc('secom_dist')$id, 'secom_distance')
  expect_error(match_feature_assoc('secom'), 'multiple')
  info <- list_feature_assocs('list')
  expect_true(info$secom_pearson$fisher_z && info$secom_pearson$strict && info$secom_spearman$strict)
  expect_false(info$secom_distance$fisher_z || info$secom_distance$strict || info$secom_spearman$fisher_z)
  expect_identical(c(info$secom_distance$lower, info$secom_distance$upper), c(0, 1))
  expect_identical(fa(xz, 'secom_pearson', n_splits = 2L, seed = 4L, cpus = 1L),
                   quiet(secom_pearson(xz, n_splits = 2L, seed = 4L, cpus = 1L)))

  # Plots.
  grDevices::pdf(NULL)
  expect_identical(plot(r), r)
  expect_identical(plot(d), d)
  expect_identical(plot(an), an)
  grDevices::dev.off()

#})
