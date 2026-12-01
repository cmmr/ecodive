#test_that("edger", {

  # edger(): edgeR 5.0.0 and limma 4.0.0 (data-raw/expected/edger.r) on the
  # cases described there; the exact unit-deviance moments against a sum in
  # R; fitFDistUnequalDF1() and weightedLowess() on designed vectors.

  ref <- readRDS(file.path('expected', 'edger.rds'))
  ed  <- ecodive:::edger_details

  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return (Inf)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(is.infinite(a), is.infinite(b))) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  medrel <- function (a, b) stats::median(abs(a - b) / pmax(abs(a), abs(b), 1e-8))
  rows   <- function (r, cov) r[r$covariate == cov & !attr(r, 'filtered')[r$feature], , drop = FALSE]

  # The parts that don't depend on the unit-deviance moments, at ~1e-10;
  # those that do, at the agreement of statmod's approximations.
  check_fit <- function (e, r, lab, tol_s2, aqd_tol) {
    f <- e$fit
    expect_identical(f$keep, r$keep, info = lab)
    expect_true(maxrel(f$lib_size,     r$lib_size * r$norm_factors) < 1e-12, info = lab)
    expect_true(maxrel(f$norm_factors, r$norm_factors) < 1e-12, info = lab)
    expect_true(maxrel(f$dispersion,   r$dispersion)   < 1e-8,  info = lab)
    expect_true(maxrel(f$ave_log_cpm,  r$ave_log_cpm)  < 1e-10, info = lab)
    expect_true(maxrel(f$average_ql,   r$average_ql)   < aqd_tol, info = lab)
    expect_true(maxrel(f$s2 * f$df, r$deviance_adj) < tol_s2, info = lab)
    expect_true(maxrel(f$df,        r$df_adj)       < tol_s2, info = lab)

    # limma's fitFDistUnequalDF1() on edgeR's own quasi-dispersions.
    tr <- length(r$s2_prior) > 1L
    eb <- ecodive:::ebayes_squeeze(r$deviance_adj / r$df_adj, r$df_adj, if (tr) r$ave_log_cpm, method = 'unequal')
    expect_true(maxrel(eb$df_prior,  r$df_prior) < 1e-8, info = lab)
    expect_true(maxrel(eb$var_prior, r$s2_prior) < 1e-8, info = lab)
    expect_true(maxrel(eb$var_post,  r$s2_post)  < 1e-8, info = lab)
  }


  # -----------------------------------------------------------------------
  # Case a: one-way, 12 samples.
  # -----------------------------------------------------------------------
  ea <- ed(ref$a_counts, groups = ref$a_groups, cpus = 1L)
  check_fit(ea, ref$a, 'a', 2e-3, 1e-12)
  # edgeR stops its one-group Newton steps at 1e-10.
  expect_true(maxrel(ea$fit$fitted, ref$a$fitted) < 1e-8)
  ra <- ea$result
  expect_identical(class(ra), c('ecodive_edger', 'data.frame'))
  expect_identical(names(ra), c('feature', 'covariate', 'log2_fc', 'log_cpm', 'f', 'df_total', 'p_value', 'p_adjusted', 'reject'))
  t1 <- ref$a$coef$gb
  x1 <- rows(ra, 'groupb')
  expect_true(maxrel(x1$log2_fc, t1$logFC, 1e-3) < 1e-7)
  expect_true(maxrel(x1$log_cpm, t1$logCPM) < 1e-10)
  expect_true(maxrel(x1$df_total, t1$df_total) < 1e-8)
  # The likelihood ratios equal edgeR's (aqd = 1 here): F s2_post.
  sp <- attr(ra, 's2_post')[!attr(ra, 'filtered')]
  expect_true(maxrel(x1$f * sp, t1$F * ref$a$s2_post) < 1e-8)
  expect_true(maxrel(x1$f, t1$F) < 2e-3)
  expect_true(medrel(x1$p_value, t1$p) < 1e-4)
  expect_identical(x1$reject, stats::p.adjust(t1$p, 'BH') <= 0.05)
  expect_identical(attr(ra, 'method'), 'edger')
  expect_identical(attr(ra, 'log_base'), 2)
  expect_identical(attr(ra, 'p_adjust'), 'BH')
  expect_true(attr(ra, 'abundance_trend'))
  expect_null(attr(ra, 'f_test'))
  expect_identical(sum(!attr(ra, 'filtered')), sum(ref$a$keep))
  expect_true(all(is.nan(ra$p_value[attr(ra, 'filtered')[ra$feature]])))
  expect_false(any(ra$reject[attr(ra, 'filtered')[ra$feature]]))

  # The leverages are the hat values of the weights mu / (1 + phi / a mu).
  f  <- ea$fit
  pw <- f$dispersion / f$average_ql
  X  <- attr(ra, 'design')
  h  <- t(apply(f$fitted, 1L, function (m) { w <- m / (1 + pw * m); Xw <- X * sqrt(w); diag(Xw %*% solve(crossprod(Xw), t(Xw))) }))
  expect_true(maxrel(f$leverage, h) < 1e-12)


  # -----------------------------------------------------------------------
  # Case b: ~ g + x, sparse, a contrast, the term's F-test, no trend.
  # -----------------------------------------------------------------------
  eb <- ed(ref$b_counts, formula = ~ g + x, data = ref$b_meta, cpus = 2L)
  check_fit(eb, ref$b, 'b', 2e-2, 5e-3)
  rb <- eb$result
  for (cf in c('gb', 'gc', 'x')) {
    t1 <- ref$b$coef[[cf]]
    x1 <- rows(rb, cf)
    # edgeR's Levenberg fits stop at a tolerance of 1e-6 and fail on a few
    # sparse features (one has a negative likelihood ratio): medians.
    expect_true(medrel(x1$log2_fc, t1$logFC) < 1e-3, info = cf)
    expect_true(maxrel(x1$log_cpm, t1$logCPM) < 1e-10, info = cf)
    expect_true(medrel(x1$p_value, t1$p) < 2e-3, info = cf)
  }
  ft <- attr(rb, 'f_test')
  expect_identical(attr(ft, 'covariates'), c('gb', 'gc'))
  expect_true(all(ft$df1 == 2))
  k  <- !attr(rb, 'filtered')
  expect_true(medrel(ft$p_value[k], ref$b$coef$g$p) < 2e-3)

  rc <- edger(ref$b_counts, ~ g + x, ref$b_meta, contrast = c('b', 'c'), cpus = 2L)
  expect_identical(unique(rc$covariate), 'g: b vs c')
  x1 <- rc[k[rc$feature], ]
  expect_true(medrel(x1$log2_fc, ref$b$contrast$bc$logFC) < 1e-3)
  expect_true(medrel(x1$p_value, ref$b$contrast$bc$p) < 2e-3)
  expect_null(attr(rc, 'f_test'))

  en <- ed(ref$b_counts, formula = ~ g + x, data = ref$b_meta, abundance_trend = FALSE, cpus = 2L)
  check_fit(en, ref$b_notrend, 'b notrend', 2e-2, 5e-3)
  expect_identical(length(attr(en$result, 's2_prior')), 1L)
  expect_true(medrel(rows(en$result, 'gb')$p_value, ref$b_notrend$coef$gb$p) < 2e-3)


  # -----------------------------------------------------------------------
  # Case c: small counts, unfiltered.
  # -----------------------------------------------------------------------
  ec <- ed(ref$c_counts, groups = ref$c_groups, filter = FALSE, cpus = 1L)
  check_fit(ec, ref$c, 'c', 5e-3, 1e-3)
  x1 <- rows(ec$result, 'groupb')
  expect_true(maxrel(x1$log2_fc, ref$c$coef$gb$logFC, 1e-3) < 1e-3)   # fitted at phi / a
  expect_true(maxrel(x1$p_value, ref$c$coef$gb$p) < 1e-2)


  # -----------------------------------------------------------------------
  # The exact moments of the NB unit deviance, and their table.
  # -----------------------------------------------------------------------
  ud <- function (y, mu, phi) 2 * (ifelse(y > 0, y * log(y / mu), 0) - (y + 1 / phi) * log1p(phi * (y - mu) / (1 + phi * mu)))
  # The support: doubled until the density is negligible (R 3.6's
  # qnbinom() far in the upper tail is not reliable).
  brute <- function (m, phi) {
    hi <- ceiling(m + 10 * sqrt(m + phi * m^2)) + 100
    while (stats::dnbinom(hi, mu = m, size = 1 / phi) > 1e-22) hi <- 2 * hi
    y <- 0:hi
    p <- stats::dnbinom(y, mu = m, size = 1 / phi); d <- ud(y, m, phi)
    E <- sum(p * d) / sum(p); c(E, sum(p * (d - E)^2) / sum(p)) }
  mom <- function (m, phi, table = FALSE) .Call(ecodive:::C_edger_moments, as.double(m), phi, table)
  # R's own dnbinom() is accurate to about 1e-12 here only since R 4.2.
  tol_br <- if (getRversion() >= '4.2.0') 1e-10 else 1e-6
  for (phi in c(1e-4, 0.05, 0.5, 2)) {
    ms <- 10^seq(-4, 5, length.out = 12)
    ex <- mom(ms, phi)
    br <- t(vapply(ms, brute, numeric(2), phi = phi))
    expect_true(maxrel(ex, br) < tol_br, info = paste(phi, maxrel(ex, br)))
    expect_true(maxrel(mom(ms, phi, TRUE), ex) < 1e-11, info = phi)
  }
  expect_identical(mom(0, 1)[1, ], c(0, 0))
  expect_true(maxrel(mom(c(3e-6, 2e14), 0.3, TRUE), mom(c(3e-6, 2e14), 0.3)) < 1e-12)   # off the table
  pm <- mom(7.5, 1e-15)                                                                    # Poisson
  y  <- 0:200; p <- stats::dpois(y, 7.5); d <- 2 * (ifelse(y > 0, y * log(y / 7.5), 0) - (y - 7.5))
  expect_true(maxrel(pm[1, 1], sum(p * d)) < 1e-10)


  # -----------------------------------------------------------------------
  # fitFDistUnequalDF1() and weightedLowess().
  # -----------------------------------------------------------------------
  for (nm in names(ref$ufd)) {
    d <- ref$ufd[[nm]]
    r <- ecodive:::ebayes_squeeze(d$x, d$df1, d$cov, method = 'unequal')
    expect_true(maxrel(r$df_prior,  d$df2)   < 1e-8, info = nm)
    expect_true(maxrel(r$var_prior, d$scale) < 1e-8, info = nm)
  }
  # Missing values at another value's covariate take its trend.
  d  <- ref$ufd$cov_na
  cv <- d$cov; cv[1:5] <- cv[11:15]
  r  <- ecodive:::ebayes_squeeze(d$x, d$df1, cv, method = 'unequal')
  expect_true(maxrel(r$var_prior[1:5], r$var_prior[11:15]) < 1e-14)
  r <- ecodive:::ebayes_squeeze(2.5, 3, method = 'unequal')
  expect_true(is.nan(r$df_prior) && is.nan(r$var_prior))
  for (w in ref$wlowess) {
    fv <- .Call(ecodive:::C_ebayes_wlowess, w$x, w$y, w$w, w$span, 200L)
    expect_true(max(abs(fv - w$fit)) < 1e-12)
  }


  # -----------------------------------------------------------------------
  # A preset dispersion (internal), threads, input types, the wrapper.
  # -----------------------------------------------------------------------
  e2 <- ed(ref$a_counts, groups = ref$a_groups, dispersion = 0.2, cpus = 1L)
  expect_identical(e2$fit$dispersion, 0.2)
  expect_identical(e2$fit$n_top, 0L)
  expect_identical(ed(ref$a_counts, groups = ref$a_groups, dispersion = 9, cpus = 1L)$fit$dispersion, 4)

  x  <- ref$b_counts
  m  <- ref$b_meta
  r1 <- edger(x, ~ g + x, m, cpus = 1L)
  expect_identical(edger(x, ~ g + x, m, cpus = 2L), r1)
  expect_identical(edger(x, ~ g + x, m, cpus = 4L), r1)
  expect_identical(edger(t(x), ~ g + x, m, margin = 2L, cpus = 3L), r1)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(edger(Matrix::Matrix(x, sparse = TRUE), ~ g + x, m, cpus = 2L), r1)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(edger(slam::as.simple_triplet_matrix(x), ~ g + x, m, cpus = 2L), r1)
  storage.mode(x) <- 'double'
  expect_identical(edger(x, ~ g + x, m, cpus = 1L), r1)

  expect_identical(da_test(x, 'edger', formula = ~ g + x, data = m, cpus = 1L), r1)
  expect_identical(da_test(x, 'edgeR-QL', formula = ~ g + x, data = m, cpus = 1L), r1)
  expect_identical(match_da_test('edgeR')$id, 'edger')
  expect_identical(match_da_test('edgeR quasi-likelihood')$id, 'edger')

  # Non-integer counts are accepted; other norms.
  expect_silent(edger(ref$a_counts + 0.25, groups = ref$a_groups, cpus = 1L))
  for (nm in c('none', 'rle_poscounts', 'css')) {
    r <- edger(ref$a_counts, groups = ref$a_groups, norm = nm, cpus = 1L)
    expect_identical(attr(r, 'norm'), nm, info = nm)
    expect_true(all(is.finite(attr(r, 'lib_size'))), info = nm)
  }
  r <- edger(ref$a_counts, groups = ref$a_groups, p_adjust = 'holm', alpha = 0.1, cpus = 1L)
  expect_identical(attr(r, 'alpha'), 0.1)

  # A one-way design whose rows need pivoting; an all-zero feature under a
  # general design; Poisson-like fractional counts (a tiny dispersion).
  g  <- ref$a_groups
  x  <- ref$a_counts
  m2 <- data.frame(u = 2 * (g == 'b'), v = as.numeric(g == 'a'))
  r1 <- edger(x, ~ 0 + u + v, m2, cpus = 1L)
  r2 <- edger(x, ~ 0 + g, data.frame(g = g), cpus = 1L)
  expect_true(maxrel(rows(r1, 'u')$f, rows(r2, 'gb')$f) < 1e-10)
  set.seed(9)
  mx <- data.frame(g = g, z = rnorm(12))
  xz <- cbind(x[, 1:60], zero = 0)
  rz <- edger(xz, ~ g + z, mx, filter = FALSE, cpus = 1L)
  expect_identical(rows(rz, 'z')$f[61], 0)
  xp <- matrix(stats::rpois(12 * 80, rep(exp(seq(2, 5, length.out = 80)), each = 12)) + 0.5, 12, 80)
  ep <- ed(xp, groups = g, cpus = 1L)
  expect_true(ep$fit$dispersion < 1e-3)
  xm <- x; xm[1, 1] <- -1
  expect_error(edger(xm, groups = g, norm = 'none'), 'negative values')

  # An all-zero feature, unfiltered: no residual information, F = 0.
  xz <- cbind(ref$a_counts[, 1:60], zero = 0)
  rz <- edger(xz, groups = ref$a_groups, filter = FALSE, cpus = 1L)
  expect_identical(rz$f[61], 0)
  expect_identical(rz$p_value[61], 1)
  expect_true(is.nan(attr(rz, 's2')[['zero']]))


  # -----------------------------------------------------------------------
  # Edge cases and errors.
  # -----------------------------------------------------------------------
  x <- ref$a_counts
  g <- ref$a_groups
  expect_error(edger(x, groups = g, norm = 'clr'), "`norm` must be one of 'tmm'")
  expect_error(edger(x, groups = g, filter = NA), '`filter` must be TRUE or FALSE')
  expect_error(edger(x, groups = g, abundance_trend = 'yes'), '`abundance_trend` must be TRUE or FALSE')
  expect_error(edger(-x, groups = g), 'negative')
  xn <- x; xn[1, 1] <- NA
  expect_error(edger(xn, groups = g), 'NA')
  expect_error(edger(x[1:2, ], groups = c('a', 'b'), cpus = 1L), 'more samples than design columns')
  expect_error(edger(x, ~ 1, data.frame(g = g)), 'besides the intercept')
  expect_error(edger(x, groups = g, contrast = c('a', 'z')), '`contrast`')
  expect_error(edger(x * 0 + (x > 1000), groups = g), 'No feature passed the filter')
  xs <- matrix(0, 12, 40); xs[cbind(1:12, 1:12)] <- 1
  expect_error(edger(xs, groups = g, filter = FALSE, cpus = 1L), 'Too few counts to estimate the dispersion')

  # No intercept: every column tested.
  r <- edger(x, ~ 0 + g, data.frame(g = g), cpus = 1L)
  expect_identical(unique(r$covariate), c('ga', 'gb'))


  # -----------------------------------------------------------------------
  # Printing and plots.
  # -----------------------------------------------------------------------
  expect_true(any(grepl('edgeR', utils::capture.output(print(ra)))))
  grDevices::pdf(NULL)
  expect_silent(plot(ra))
  expect_silent(plot(ra, type = 'ma'))
  expect_silent(plot(ra, type = 'rank'))
  expect_silent(plot(ra, type = 'ql_disp'))
  expect_silent(plot(en$result, type = 'ql_disp'))
  expect_silent(plot(rb, covariate = 'x'))
  expect_error(plot(ra, type = 'forest'))
  expect_error(plot(ra, type = 'ql_disp', numerator = 'f1'))
  grDevices::dev.off()
  expect_identical(ecodive:::da_plot_title(ra, 'volcano'), 'Volcano plot of edgeR')

#})
