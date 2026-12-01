#test_that("metagenomeseq", {

  # metagenomeseq() and metagenomeseq_zig(): metagenomeSeq 1.56.0 with
  # limma 4.0.0 (fitFDistUnequalDF1() for unequal df) and glmnet 5.2 (data-raw/expected/
  # metagenomeseq.r) on the cases described there.

  ref <- readRDS(file.path('expected', 'metagenomeseq.rds'))
  md  <- ecodive:::metagenomeseq_details

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return (Inf)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(is.infinite(a), is.infinite(b))) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  # fitFeatureModel(): every component of fitZeroLogNormal().
  check_ffm <- function (r, R, tol = 1e-10, lab = '') {
    f <- r$fit; o <- r$result
    ex <- which(f$exclude); zx <- which(f$zero_exclude)
    # Zero fits whose presence isn't separated by group (positive in every
    # sample of a group, or in none): glm.fit()'s IRLS diverges on those, and
    # its coefficients depend on rounding (to about 1e-5).
    sep <- f$n_pos[, 1] %in% c(0L, attr(o, 'n')[['reference']]) |
           f$n_pos[, 2] %in% c(0L, attr(o, 'n')[['treatment']])
    ok <- setdiff(which(!sep), c(ex, zx))
    expect_true(maxrel(f$norm_factors, R$norm_factors) < 1e-14, info = lab)   # long double sums
    expect_identical(ex, as.integer(R$exclude), info = lab)
    expect_identical(zx, as.integer(R$zero_exclude), info = lab)
    # The positive fits (the variances of excluded features are the
    # density mode: see smode below); the zero fits of the features that
    # aren't separated (excluded or all but 3 positive).
    expect_true(maxrel(f$fitln[, 1:2], R$fitln[, 1:2]) < tol, info = lab)
    expect_true(maxrel(f$fitln[-c(ex, 0L), 3:4], R$fitln[-c(ex, 0L), 3:4]) < tol, info = lab)
    expect_true(maxrel(f$fitzero[ok, ], R$fitzero[ok, ]) < tol, info = lab)
    expect_true(maxrel(f$tau_pos, R$tau_pos %||% NaN) < tol, info = lab)
    fb <- f$fallback
    expect_true(maxrel(o$adj_factor[!fb], R$adj_factor[!fb]) < tol, info = lab)
    expect_true(all(is.nan(o$adj_factor[fb])), info = lab)
    expect_true(maxrel(o$log_fc, R$log_fc) < tol, info = lab)
    expect_true(maxrel(o$se, R$se) < tol, info = lab)
    expect_true(maxrel(o$p_value, R$p_value) < tol, info = lab)
    expect_true(maxrel(o$p_adjusted, R$p_adjusted) < tol, info = lab)
    expect_identical(o$reject, !is.na(R$p_adjusted) & R$p_adjusted <= 0.05, info = lab)
  }

  # fitZig() and MRcoefs().
  check_zig <- function (r, R, tol = 1e-10, lab = '') {
    f <- r$fit; o <- r$result; eb <- r$eb
    K <- ncol(R$t)
    byk <- function (v) matrix(v, ncol = K, byrow = TRUE)
    expect_true(maxrel(f$coef, R$coef) < tol, info = lab)
    expect_true(maxrel(f$stdev_unscaled, R$sdu) < tol, info = lab)
    expect_true(maxrel(f$sigma, R$sigma) < tol, info = lab)
    expect_true(maxrel(f$df, R$df) < tol, info = lab)
    expect_true(maxrel(f$amean, R$amean) < tol, info = lab)
    expect_identical(as.logical(f$active), R$active, info = lab)
    expect_true(maxrel(f$zero_coef, R$zero_coef) < tol, info = lab)
    expect_true(maxrel(eb$df_prior, R$df_prior) < tol, info = lab)
    expect_true(maxrel(eb$var_prior, R$s2_prior) < tol, info = lab)
    expect_true(maxrel(byk(o$t), R$t) < tol, info = lab)
    expect_true(maxrel(byk(o$p_value), R$p_value) < tol, info = lab)
    expect_true(maxrel(byk(o$p_adjusted), R$p_adjusted) < tol, info = lab)
    expect_true(maxrel(f$n_effective, R$n_effective) < tol, info = lab)
    expect_identical(o$reject, as.vector(t(!is.na(R$p_adjusted) & R$p_adjusted <= 0.05)), info = lab)
    if (!is.null(R[['z']])) expect_true(maxrel(f$z, R[['z']]) < 1e-12, info = lab)
    if (!is.null(R$norm_factors) && !is.null(attr(o, 'norm_factors')))
      expect_true(maxrel(attr(o, 'norm_factors'), R$norm_factors) < 1e-14, info = lab)   # long double sums
  }

  `%||%` <- function (a, b) if (is.null(a)) b else a


  # -----------------------------------------------------------------------
  # fitFeatureModel().
  # -----------------------------------------------------------------------
  A <- ref$a
  ra <- md(A$x, groups = A$meta$smoking, cpus = 1L)
  check_ffm(ra, A$ffm, lab = 'a')
  B <- ref$b
  rb <- suppressWarnings(md(B$x, groups = B$groups, cpus = 1L))
  check_ffm(rb, B$ffm, lab = 'b')
  check_ffm(suppressWarnings(md(B$x, groups = B$groups, shrink_positive = FALSE, cpus = 1L)), ref$c$nospos, lab = 'c nospos')
  check_ffm(suppressWarnings(md(ref$d$x, groups = ref$d$groups, cpus = 1L)), ref$d$ffm, lab = 'd')
  check_ffm(suppressWarnings(md(ref$d$x, groups = ref$d$groups, shrink_positive = FALSE, cpus = 1L)), ref$d$nospos, lab = 'd nospos')
  check_ffm(md(ref$d1$x, groups = ref$d$groups, cpus = 1L), ref$d1$ffm, lab = 'd1')
  check_ffm(md(ref$f$x, groups = ref$f$groups, contrast = c('z', 'x'), cpus = 1L), ref$f$ffm, lab = 'f contrast')
  check_ffm(suppressWarnings(md(B$x, groups = B$groups, norm = 'percent', cpus = 1L)), ref$g$ffm, lab = 'g percent')
  # Equal df (every feature positive everywhere): limma 4's squeezeVar()
  # then uses the original fitFDist().
  check_ffm(md(ref$h$x, groups = ref$h$groups, cpus = 1L), ref$h$ffm, lab = 'h equal df')

  # shrink_zero: glmnet stops early on nearly separated features; ecodive
  # solves the penalized logistic regressions to convergence (a zero
  # gradient), and agrees with glmnet(thresh = 1e-14).
  rc <- suppressWarnings(md(B$x, groups = B$groups, shrink_zero = TRUE, cpus = 1L))
  T  <- ref$c$szero_tight
  f  <- rc$fit
  ok <- !f$exclude & !f$zero_exclude
  expect_identical(is.na(f$fitzero[, 1]), is.na(T$fitzero[, 1]))
  expect_true(max(abs(rc$result$log_fc - T$log_fc)) < 1e-6)
  expect_true(max(abs(rc$result$se - T$se)) < 1e-6)
  expect_true(maxrel(rc$result$p_value, T$p_value) < 1e-4)
  expect_true(maxrel(f$tau_zero, T$tau_zero) < 1e-6)    # separated fits enter it
  x   <- as.double(B$groups == 'trt'); scl <- attr(rc$result, 'norm_factors')
  scl <- log(scl / stats::median(scl))
  k   <- 1.5 / (length(x) * f$tau_zero) * mean((x - mean(x))^2)
  grad <- sapply(which(ok), function (j) {
    be <- f$fitzero[j, 1:3]; y <- B$x[, j] > 0
    p  <- stats::plogis(be[1] + be[2] * x + be[3] * scl)
    max(abs(c(mean(y - p), mean((y - p) * x) - k * be[2], mean((y - p) * scl)))) })
  expect_true(max(grad) < 1e-12)
  # and at glmnet's default threshold, within its convergence.
  expect_true(max(abs(rc$result$log_fc - ref$c$szero$log_fc)) < 0.1)

  # The flags and the result's columns.
  o <- rb$result
  expect_identical(names(o), c(
    'feature', 'log_fc', 'se', 'z', 'adj_factor', 'p_value', 'p_adjusted',
    'reject', 'n_positive', 'flag' ))
  expect_identical(o$feature, colnames(B$x))
  expect_identical(o$n_positive, as.integer(colSums(B$x > 0)))
  expect_identical(which(o$flag %in% 'fallback'), which(rb$fit$fallback))
  expect_identical(which(o$flag %in% 'zero_exclude'), setdiff(which(rb$fit$zero_exclude), which(rb$fit$fallback)))
  expect_equal(o$z, o$log_fc / o$se)
  expect_identical(attr(o, 'method'), 'metagenomeseq')
  expect_identical(attr(o, 'contrast'), c(treatment = 'trt', reference = 'ctrl'))
  expect_identical(attr(o, 'n'), c(treatment = 20L, reference = 20L))
  expect_identical(attr(o, 'log_base'), exp(1))
  expect_identical(names(attr(o, 'size_factors')), rownames(B$x))
  expect_identical(names(attr(o, 'tau')), c('positive', 'zero'))
  expect_true(is.nan(attr(o, 'tau')[['zero']]))
  expect_identical(class(o), c('ecodive_metagenomeseq', 'data.frame'))
  expect_true(maxrel(attr(o, 'mean'), unname(apply(B$x, 2, function (v) {
    m <- v / (attr(o, 'norm_factors') / stats::median(attr(o, 'norm_factors')))
    if (any(m > 0)) mean(log(m[m > 0])) else NaN }))) < 1e-12)

  # The density modes: the exact kernel estimate's highest point of R's
  # grid (R bins the data, so near-ties may differ: they only fill in the
  # excluded features' variances, which enter no result).
  ex <- which(rb$fit$exclude)
  expect_identical(attr(ra$result, 'smode')[['zero']] > 0, TRUE)
  rd <- suppressWarnings(md(ref$d$x, groups = ref$d$groups, cpus = 1L))
  expect_true(maxrel(rd$fit$smode_pos,  unique(ref$d$ffm$fitln[ref$d$ffm$exclude, 3])) < 1e-12)
  expect_true(maxrel(rd$fit$smode_zero, unique(ref$d$ffm$fitzero[ref$d$ffm$exclude, 4])) < 1e-12)
  mode_of <- function (x) .Call(ecodive:::C_mgs_density_mode, as.double(x))
  set.seed(3)
  for (x in list(stats::rexp(200), stats::rnorm(50), c(1, 1, 1, 1), c(0, 0, 0), c(2, 2, 2, 5), c(Inf, NaN, stats::rexp(30)))) {
    d  <- stats::density(x[is.finite(x)])
    mo <- mode_of(x)
    expect_true(abs(mo[2] - d$bw) <= 1e-14 * d$bw)
    expect_true(any(abs(d$x - mo[1]) <= 1e-12 * max(1, abs(mo[1]))))   # on R's grid
  }
  expect_true(all(is.nan(mode_of(c(1, NaN, Inf)))))
  d  <- stats::density(xx <- stats::rexp(200))
  h  <- function (g) sum(stats::dnorm(g, xx, d$bw))
  mo <- mode_of(xx)[1]
  expect_true(all(h(mo) >= vapply(d$x, h, 0) * (1 - 1e-12)))
  expect_true(abs(mo - d$x[which.max(d$y)]) <= 2 * diff(d$x[1:2]))

  # Injected positive variances (the tests' handle on squeezeVar()).
  vp <- rb$fit$fitln[, 3]
  ri <- suppressWarnings(md(B$x, groups = B$groups, cpus = 1L, squeeze = vp))
  expect_identical(ri$result, rb$result)
  vr <- B$ffm$fitln[, 3]
  ri <- suppressWarnings(md(B$x, groups = B$groups, cpus = 1L, squeeze = vr))
  expect_true(maxrel(ri$result$log_fc, B$ffm$log_fc) < 1e-10)


  # -----------------------------------------------------------------------
  # fitZig().
  # -----------------------------------------------------------------------
  check_zig(md(A$x, groups = A$meta$smoking, zig = TRUE, cpus = 1L), A$zig1, lab = 'a1')
  check_zig(md(A$x, formula = ~ smoking + site, data = A$meta, zig = TRUE, cpus = 1L), A$zig2, lab = 'a2')
  zb <- suppressWarnings(md(B$x, groups = B$groups, zig = TRUE, cpus = 1L))
  check_zig(zb, B$zig, lab = 'b')
  meta <- data.frame(gb = B$groups, age = B$age)
  check_zig(suppressWarnings(md(B$x, formula = ~ gb + age, data = meta, zig = TRUE, cpus = 1L)), ref$e$cov, lab = 'e cov')
  check_zig(suppressWarnings(md(B$x, groups = B$groups, css_offset = FALSE, zig = TRUE, cpus = 1L)), ref$e$nocss, lab = 'e nocss')
  check_zig(suppressWarnings(md(B$x, groups = B$groups, df_method = 'default', zig = TRUE, cpus = 1L)), ref$e$dfdef, lab = 'e default df')
  for (k in 1:3) {
    zk <- md(B$x[, 1:60], groups = B$groups, max_iters = k, zig = TRUE, cpus = 1L)
    expect_identical(zk$fit$n_iters, k)
    check_zig(zk, ref$e[[paste0('it', k)]], lab = paste('iteration', k))
  }

  # All-zero features: sigma 0, so NaN residuals, z and fits, as fitZig().
  z0 <- zb$result[zb$result$feature %in% c('f290', 'f291'), ]
  expect_true(all(is.nan(z0$log2_fc)) && all(is.nan(z0$p_value)) && !any(z0$reject))
  expect_identical(unname(attr(zb$result, 'converged')[c('f290', 'f291')]), c(FALSE, FALSE))

  oz <- zb$result
  expect_identical(names(oz), c(
    'feature', 'covariate', 'log2_fc', 'se', 't', 'df_total', 'p_value',
    'p_adjusted', 'reject', 'n_effective' ))
  expect_identical(unique(oz$covariate), 'grouptrt')
  expect_equal(oz$t, oz$log2_fc / oz$se)
  expect_identical(attr(oz, 'method'), 'metagenomeseq_zig')
  expect_identical(attr(oz, 'n_iters'), 10L)
  expect_identical(colnames(attr(oz, 'design')), c('(Intercept)', 'grouptrt', 'scalingFactor'))
  expect_identical(names(attr(oz, 'zero_coef')), c('(Intercept)', 'log(lib_size)'))
  expect_identical(unname(attr(oz, 'lib_size')), as.double(rowSums(B$x)))
  expect_identical(attr(oz, 'log_base'), 2)
  expect_identical(class(oz), c('ecodive_metagenomeseq_zig', 'data.frame'))
  expect_null(attr(suppressWarnings(metagenomeseq_zig(B$x, groups = B$groups, css_offset = FALSE, cpus = 1L)), 'norm_factors'))

  # A feature with no zeros is an ordinary least squares fit (z = 0).
  set.seed(2)
  xz <- matrix(stats::rpois(16 * 30, 20), 16, 30)
  xz[sample(length(xz), 150)] <- 0L
  xz[, 1] <- stats::rpois(16, 50) + 1L
  xz[1, ] <- xz[1, ] + 1L                          # a sample with no zeros
  gz <- rep(c('a', 'b'), each = 8)
  rz <- md(xz, groups = gz, zig = TRUE, cpus = 1L)
  sf <- attr(rz$result, 'norm_factors')
  fl <- stats::lm.fit(cbind(1, gz == 'b', log2(sf / 1000 + 1)), log2(xz[, 1] + 1))
  expect_true(maxrel(rz$fit$coef[1, ], fl$coefficients) < 1e-10)
  expect_identical(rz$fit$z[, 1], rep(0, 16))
  expect_identical(rz$fit$z[1, ], rep(0, 30))


  # -----------------------------------------------------------------------
  # Threads, input types, da_test().
  # -----------------------------------------------------------------------
  set.seed(9)
  xt <- matrix(stats::rnbinom(30 * 160, mu = rep(exp(stats::runif(160, 0, 4)), each = 30), size = 0.5), 30, 160)
  colnames(xt) <- paste0('t', 1:160)
  rownames(xt) <- paste0('s', 1:30)
  gt <- rep(c('u', 'v', 'w'), each = 10)
  for (zig in c(FALSE, TRUE)) {
    run <- function (x, cpus, margin = 1L) suppressWarnings(
      if (zig) metagenomeseq_zig(x, groups = gt, margin = margin, cpus = cpus) else
               metagenomeseq(x, gt, contrast = c('w', 'u'), margin = margin, cpus = cpus) )
    r1 <- run(xt, 1L)
    expect_identical(run(xt, 2L), r1)
    expect_identical(run(xt, 4L), r1)
    expect_identical(run(t(xt), 2L, margin = 2L), r1)
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(run(Matrix::Matrix(xt, sparse = TRUE), 2L), r1)
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(run(slam::as.simple_triplet_matrix(xt), 2L), r1)
  }
  r1 <- metagenomeseq(xt, gt, contrast = c('w', 'u'), cpus = 1L)
  expect_identical(attr(r1, 'contrast'), c(treatment = 'w', reference = 'u'))
  expect_identical(attr(r1, 'n'), c(treatment = 10L, reference = 10L))
  expect_identical(length(attr(r1, 'size_factors')), 20L)
  # Reversing the contrast negates the fold changes.
  r2 <- metagenomeseq(xt, gt, contrast = c('u', 'w'), cpus = 1L)
  expect_true(maxrel(r2$log_fc, -r1$log_fc) < 1e-8)

  meta <- data.frame(grp = gt, row.names = rownames(xt))
  two  <- gt != 'v'
  expect_identical(da_test(xt[two, ], 'metagenomeseq', 'grp', meta[two, , drop = FALSE], cpus = 1L),
                   metagenomeseq(xt[two, ], 'grp', meta[two, , drop = FALSE], cpus = 1L))
  expect_identical(da_test(xt, 'metagenomeseq_zig', 'grp', meta, cpus = 1L),
                   metagenomeseq_zig(xt, groups = 'grp', data = meta, cpus = 1L))
  for (nm in c('metagenomeSeq', 'fitFeatureModel', 'zero-inflated log-normal'))
    expect_identical(match_da_test(nm)$id, 'metagenomeseq', info = nm)
  for (nm in c('fitZIG', 'ZIG', 'metagenomeSeq ZIG', 'zero-inflated Gaussian'))
    expect_identical(match_da_test(nm)$id, 'metagenomeseq_zig', info = nm)
  expect_error(match_da_test('metagenome'), 'matches multiple')
  for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS', 'ALPHA_TESTS', 'FEATURE_ASSOCS'))
    expect_identical(intersect(
      c('metagenomeseq', 'metagenomeseqzig', 'fitfeaturemodel', 'zeroinflatedlognormal', 'fitzig', 'zig', 'zeroinflatedgaussian'),
      names(ecodive:::exact_names(reg)) ), character(0), info = reg)

  # Other norms: only the factors' ratios matter.
  rt <- metagenomeseq(xt[two, ], gt[two], norm = 'tmm', cpus = 1L)
  expect_identical(attr(rt, 'norm'), 'tmm')
  expect_true(all(is.finite(rt$log_fc)))


  # -----------------------------------------------------------------------
  # Edge cases and errors.
  # -----------------------------------------------------------------------
  # Every feature excluded: the fallback for all.
  xe <- matrix(0L, 8, 5)
  xe[cbind(c(1, 5, 2, 6, 3, 7, 4, 8, 1, 6), c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5))] <- c(3L, 4L, 1L, 9L, 2L, 2L, 5L, 1L, 7L, 7L)
  xe[, 5] <- xe[, 5] + 1L
  ge <- rep(c('a', 'b'), each = 4)
  re <- suppressWarnings(metagenomeseq(xe, ge, cpus = 1L))
  expect_true(all(re$flag == 'fallback'))
  expect_true(all(is.finite(re$log_fc)))
  expect_true(is.nan(attr(re, 'tau')[['positive']]))

  # A feature whose information is singular: se, z and p NaN, flagged.
  set.seed(4)
  n  <- 24
  gs <- rep(c('a', 'b'), each = 12)
  xs <- matrix(stats::rpois(n * 40, 30), n, 40)
  xs[sample(length(xs), 300)] <- 0L
  dep <- c(1:12, 1:12)
  xs <- xs * c(dep, dep)[seq_len(n)]
  xs[, 1] <- ifelse(dep > 6, 50L, 0L)              # presence separated by depth
  rs <- suppressWarnings(metagenomeseq(xs, gs, cpus = 1L))
  sing <- rs$flag %in% 'singular'
  expect_true(any(sing))
  expect_true(all(is.nan(rs$se[sing])) && all(is.nan(rs$p_value[sing])) && !any(rs$reject[sing]))

  # A factor's levels set the reference (its first level).
  fr <- metagenomeseq(xt[two, ], factor(gt[two], c('w', 'u')), cpus = 1L)
  expect_identical(attr(fr, 'contrast'), c(treatment = 'u', reference = 'w'))
  expect_true(maxrel(fr$log_fc, -r1$log_fc) < 1e-8)

  # Mostly all-zero features: the fallback's moderation warns.
  xw <- cbind(xt[two, ], matrix(0L, 20, 300))
  expect_warning(metagenomeseq(xw, gt[two], cpus = 1L), 'More than half of the residual variances')

  expect_error(metagenomeseq(xt), '`groups`')
  expect_error(metagenomeseq(xt, gt), 'two groups, and `groups` has 3')
  expect_error(metagenomeseq(xt, gt, contrast = 'u'), '`contrast` must be two groups')
  expect_error(metagenomeseq(xt, gt, contrast = c('u', 'q')), 'group "q" is not one')
  expect_error(metagenomeseq(xt, gt, contrast = c('u', 'u')), 'must be different')
  expect_error(metagenomeseq(xt, gt, contrast = factor(c('u', NA))), '`contrast` must be two groups')
  expect_error(metagenomeseq(xt[1:3, ], c('a', 'a', 'b')), 'at least 4 samples')
  expect_error(metagenomeseq(xt, gt, norm = 'clr'), '`norm` must be one of')
  expect_error(metagenomeseq(xt, gt, norm = NA), '`norm` must be one of')
  expect_error(metagenomeseq(xt, gt, shrink_positive = NA), '`shrink_positive` must be TRUE or FALSE')
  expect_error(metagenomeseq(xt, gt, shrink_zero = 'yes'), '`shrink_zero` must be TRUE or FALSE')
  expect_error(metagenomeseq(-xt, gt, contrast = c('u', 'v')), 'negative values')
  xn <- xt; xn[1, 1] <- NA
  expect_error(metagenomeseq(xn, gt, contrast = c('u', 'v')), 'NA')
  expect_error(metagenomeseq(xt, gt, contrast = c('u', 'v'), p_adjust = 'nope'))
  expect_error(metagenomeseq(xt, gt, contrast = c('u', 'v'), alpha = 2), '`alpha`')

  expect_error(metagenomeseq_zig(xt, groups = gt, df_method = 'x'), "`df_method` must be 'modified' or 'default'")
  expect_error(metagenomeseq_zig(xt, groups = gt, max_iters = 0), '`max_iters` must be a whole number')
  expect_error(metagenomeseq_zig(xt, groups = gt, max_iters = 1.5), '`max_iters` must be a whole number')
  expect_error(metagenomeseq_zig(xt, groups = gt, tol = -1), '`tol` must be a single number')
  expect_error(metagenomeseq_zig(xt, groups = gt, css_offset = NA), '`css_offset` must be TRUE or FALSE')
  expect_error(metagenomeseq_zig(xt[1:4, ], groups = c('a', 'a', 'b', 'c')), 'more samples than design columns')
  expect_error(metagenomeseq_zig(xt, formula = ~ 1, data = meta, cpus = 1L), 'at least one term besides the intercept')
  xe0 <- xt; xe0[3, ] <- 0
  expect_error(metagenomeseq_zig(xe0, groups = gt, css_offset = FALSE, cpus = 1L), "Sample 's3' has no counts")
  rownames(xe0) <- NULL
  expect_error(metagenomeseq_zig(xe0, groups = gt, css_offset = FALSE, cpus = 1L), 'Sample 3 has no counts')
  expect_error(metagenomeseq_zig(-xt, groups = gt), 'negative values')


  # -----------------------------------------------------------------------
  # Printing and plots.
  # -----------------------------------------------------------------------
  expect_true(any(grepl('metagenomeSeq (zero-inflated log-normal)', utils::capture.output(print(rb$result)), fixed = TRUE)))
  expect_true(any(grepl('metagenomeSeq (zero-inflated Gaussian)', utils::capture.output(print(zb$result)), fixed = TRUE)))

  grDevices::pdf(NULL)
  drawn <- function (x, ...) { v <- withVisible(plot(x, ...)); identical(v$value, x) && !v$visible }
  for (type in c('volcano', 'ma', 'forest', 'rank')) {
    expect_true(drawn(rb$result, type = type), info = type)
    expect_true(drawn(zb$result, type = type), info = type)
  }
  expect_true(drawn(zb$result, covariate = 'grouptrt', conf_level = 0.9, type = 'forest'))
  expect_identical(ecodive:::da_plot_title(rb$result), 'Volcano plot of metagenomeSeq (zero-inflated log-normal)')
  expect_identical(ecodive:::da_plot_title(zb$result, 'ma'), 'MA plot of metagenomeSeq (zero-inflated Gaussian)')
  expect_error(plot(rb$result, conf_level = 1), '`conf_level` must be')
  expect_error(plot(zb$result, covariate = 'nope'), '`covariate` must be one of')
  grDevices::dev.off()

#})
