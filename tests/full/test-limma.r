#test_that("limma", {

  # limma_voom() and limma(): limma 4.0.0 and edgeR 5.0.0
  # (data-raw/expected/limma.r) on the cases described there, and the
  # empirical Bayes code of src/ebayes.c on designed vectors.

  ref <- readRDS(file.path('expected', 'limma.rds'))
  ld  <- ecodive:::limma_details

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return (Inf)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(is.infinite(a), is.infinite(b))) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  rows <- function (r, cov) r[r$covariate == cov, , drop = FALSE]

  # Compares a result's covariate rows (kept features) with topTable()'s.
  check_top <- function (r, top, keep, effect = 'log2_fc', tol = 1e-10) {
    for (cf in names(top)) {
      x <- rows(r, cf)[keep, ]
      t <- top[[cf]]
      expect_true(maxrel(x[[effect]], t$logFC) < tol, info = cf)
      expect_true(maxrel(x$ci_lower,  t$CI.L)  < tol, info = cf)
      expect_true(maxrel(x$t,         t$t)     < tol, info = cf)
      expect_true(maxrel(x$p_value,   t$p)     < tol, info = cf)
      expect_true(maxrel(x$p_adjusted, t$adj)  < tol, info = cf)
    }
  }


  # -----------------------------------------------------------------------
  # Case a: voom with the defaults (filterByExpr, TMM, adaptive span).
  # -----------------------------------------------------------------------
  A   <- ref$a
  fa  <- ld(ref$a_counts, groups = 'g', data = ref$a_meta, cpus = 1L)
  ra  <- fa$result
  kp  <- A$keep

  expect_identical(unname(attr(ra, 'filtered')), !kp)
  expect_true(maxrel(attr(ra, 'lib_size'),     A$lib)  < 1e-12)
  expect_true(maxrel(attr(ra, 'norm_factors'), A$nf)   < 1e-12)
  expect_true(abs(attr(ra, 'span') - A$span) < 1e-15)
  expect_true(maxrel(as.matrix(attr(ra, 'voom_xy')[, c('x', 'y')]), A$xy) < 1e-12)
  expect_true(maxrel(as.matrix(attr(ra, 'voom_line')), A$line) < 1e-12)
  expect_true(maxrel(fa$fit$weights, A$weights) < 1e-10)
  expect_true(maxrel(fa$fit$stdev_unscaled[, 2], A$stdev_unscaled[, 2]) < 1e-10)
  expect_true(maxrel(fa$fit$sigma, A$sigma) < 1e-10)
  expect_identical(fa$fit$df, as.double(A$df_residual))
  expect_true(maxrel(attr(ra, 'df_prior'), A$df_prior) < 1e-10)
  expect_true(maxrel(attr(ra, 's2_prior'), A$s2_prior) < 1e-10)
  expect_true(maxrel(attr(ra, 's2_post')[kp], A$s2_post) < 1e-10)
  expect_true(maxrel(rows(ra, 'gb')$df_total[kp], A$df_total) < 1e-10)
  expect_true(maxrel(rows(ra, 'gb')$ave_expr[kp], A$amean) < 1e-12)
  check_top(ra, A$top, kp)

  # Filtered features: NaN, never rejected.
  expect_true(all(is.nan(rows(ra, 'gb')$p_value[!kp])))
  expect_false(any(rows(ra, 'gb')$reject[!kp]))

  # One row per feature and non-intercept column; attributes.
  expect_identical(nrow(ra), ncol(ref$a_counts))
  expect_identical(class(ra), c('ecodive_limma_voom', 'data.frame'))
  expect_identical(names(ra), c(
    'feature', 'covariate', 'log2_fc', 'ci_lower', 'ci_upper', 't',
    'df_total', 'ave_expr', 'p_value', 'p_adjusted', 'reject' ))
  expect_identical(attr(ra, 'method'), 'limma_voom')
  expect_identical(attr(ra, 'log_base'), 2)
  expect_identical(attr(ra, 'p_adjust'), 'BH')
  expect_identical(attr(ra, 'norm'), 'tmm')
  expect_identical(names(attr(ra, 'filtered')), colnames(ref$a_counts))


  # -----------------------------------------------------------------------
  # Case b: ~ g + x, sparse; the F-test, a contrast, span = 0.5, no filter.
  # -----------------------------------------------------------------------
  B  <- ref$b
  rb <- limma_voom(ref$b_counts, ~ g + x, ref$b_meta, cpus = 1L)
  kb <- B$keep
  expect_identical(unname(attr(rb, 'filtered')), !kb)
  expect_true(maxrel(attr(rb, 'lib_size'), B$lib) < 1e-12)
  expect_true(maxrel(as.matrix(attr(rb, 'voom_line')), B$line) < 1e-12)
  expect_true(maxrel(attr(rb, 'df_prior'), B$df_prior) < 1e-10)
  expect_true(maxrel(attr(rb, 's2_prior'), B$s2_prior) < 1e-10)
  check_top(rb, B$top, kb)

  ft <- attr(rb, 'f_test')
  expect_identical(attr(ft, 'covariates'), c('gb', 'gc'))
  expect_true(all(ft$df1[kb] == 2))
  expect_true(maxrel(ft$f[kb],          ref$b_f$F)   < 1e-10)
  expect_true(maxrel(ft$p_value[kb],    ref$b_f$p)   < 1e-10)
  expect_true(maxrel(ft$p_adjusted[kb], ref$b_f$adj) < 1e-10)
  expect_true(all(is.nan(ft$f[!kb])))

  # `groups` picks the F-test's term; one column gives F = t^2.
  rx <- limma_voom(ref$b_counts, ~ g + x, ref$b_meta, groups = 'x', cpus = 1L)
  fx <- attr(rx, 'f_test')
  expect_identical(attr(fx, 'covariates'), 'x')
  expect_true(maxrel(fx$f[kb], rows(rx, 'x')$t[kb]^2) < 1e-12)
  expect_true(maxrel(fx$p_value[kb], stats::pf(rows(rx, 'x')$t[kb]^2, 1, fx$df2[kb], lower.tail = FALSE)) < 1e-12)
  expect_identical(unique(fx$df2[kb]), Inf)   # df_prior is infinite here

  rc <- limma_voom(ref$b_counts, ~ g + x, ref$b_meta, contrast = c('b', 'c'), cpus = 1L)
  C  <- ref$b_contrast
  expect_identical(unique(rc$covariate), 'g: b vs c')
  expect_identical(nrow(rc), ncol(ref$b_counts))
  expect_null(attr(rc, 'f_test'))
  expect_true(maxrel(rc$log2_fc[kb],    C$logFC) < 1e-10)
  expect_true(maxrel(rc$ci_lower[kb],   C$CI.L)  < 1e-10)
  expect_true(maxrel(rc$t[kb],          C$t)     < 1e-10)
  expect_true(maxrel(rc$p_value[kb],    C$p)     < 1e-10)
  expect_true(maxrel(rc$p_adjusted[kb], C$adj)   < 1e-10)

  r5 <- limma_voom(ref$b_counts, ~ g + x, ref$b_meta, span = 0.5, cpus = 1L)
  expect_identical(attr(r5, 'span'), 0.5)
  expect_true(maxrel(attr(r5, 'df_prior'), ref$b_span05$df_prior) < 1e-10)
  check_top(r5, ref$b_span05$top, kb)

  r0 <- limma_voom(ref$b_counts, ~ g + x, ref$b_meta, norm = 'none', filter = FALSE, cpus = 1L)
  N0 <- ref$b_nofilter
  expect_false(any(attr(r0, 'filtered')))
  expect_true(maxrel(attr(r0, 'lib_size'), N0$lib) < 1e-12)
  expect_identical(nrow(attr(r0, 'voom_xy')), N0$n_xy)   # all-zero features left out
  expect_true(maxrel(attr(r0, 'df_prior'), N0$df_prior) < 1e-10)
  check_top(r0, N0$top, rep(TRUE, ncol(ref$b_counts)))


  # -----------------------------------------------------------------------
  # Case c: limma() on log relative abundances, limma-trend, rclr.
  # -----------------------------------------------------------------------
  all_b <- rep(TRUE, ncol(ref$b_counts))
  rl <- limma(ref$b_counts, ~ g + x, ref$b_meta, pseudocount = 0.5, cpus = 1L)
  expect_identical(class(rl), c('ecodive_limma', 'data.frame'))
  expect_identical(names(rl)[[3]], 'estimate')
  expect_identical(attr(rl, 'log_base'), exp(1))
  expect_false(attr(rl, 'trend'))
  expect_true(maxrel(attr(rl, 'df_prior'), ref$c_log$df_prior) < 1e-10)
  expect_true(maxrel(attr(rl, 's2_prior'), ref$c_log$s2_prior) < 1e-10)
  expect_true(maxrel(attr(rl, 's2_post'),  ref$c_log$s2_post)  < 1e-10)
  expect_true(maxrel(rows(rl, 'x')$ave_expr, ref$c_log$amean) < 1e-12)
  check_top(rl, ref$c_log$top, all_b, 'estimate')
  fl <- attr(rl, 'f_test')
  expect_true(maxrel(fl$f,          ref$c_f$F)   < 1e-10)
  expect_true(maxrel(fl$p_value,    ref$c_f$p)   < 1e-10)
  expect_true(maxrel(fl$p_adjusted, ref$c_f$adj) < 1e-10)

  rt <- limma(ref$b_counts, ~ g + x, ref$b_meta, pseudocount = 0.5, trend = TRUE, cpus = 1L)
  expect_true(attr(rt, 'trend'))
  expect_true(maxrel(attr(rt, 'df_prior'), ref$c_trend$df_prior) < 1e-10)
  expect_true(maxrel(attr(rt, 's2_prior'), ref$c_trend$s2_prior) < 1e-10)
  expect_identical(names(attr(rt, 's2_prior')), colnames(ref$b_counts))
  check_top(rt, ref$c_trend$top, all_b, 'estimate')

  kr <- ref$c_rclr_keep
  rr <- ld(ref$b_counts[, kr], formula = ~ g + x, data = ref$b_meta, norm = 'rclr', voom = FALSE, cpus = 1L)
  expect_identical(rr$fit$df, as.double(ref$c_rclr$df_residual))
  expect_true(length(unique(rr$fit$df)) > 1)
  expect_true(maxrel(rr$fit$sigma, ref$c_rclr$sigma) < 1e-10)
  expect_true(maxrel(rr$fit$stdev_unscaled[, 2], ref$c_rclr$stdev_unscaled[, 2]) < 1e-10)
  expect_true(maxrel(attr(rr$result, 'df_prior'), ref$c_rclr$df_prior) < 1e-10)
  check_top(rr$result, ref$c_rclr$top, rep(TRUE, sum(kr)), 'estimate')
  rr <- ld(ref$b_counts[, kr], formula = ~ g + x, data = ref$b_meta, norm = 'rclr', trend = TRUE, voom = FALSE, cpus = 1L)
  expect_true(maxrel(attr(rr$result, 'df_prior'), ref$c_rclr_trend$df_prior) < 1e-8)   # optimize()'s path
  expect_true(maxrel(attr(rr$result, 's2_prior'), ref$c_rclr_trend$s2_prior) < 1e-10)
  check_top(rr$result, ref$c_rclr_trend$top, rep(TRUE, sum(kr)), 'estimate', tol = 1e-8)


  # -----------------------------------------------------------------------
  # Case d: fitFDist(), squeezeVar(), trigammaInverse(), logmdigamma().
  # -----------------------------------------------------------------------
  ffd <- function (x, df1, cov) .Call(ecodive:::C_ebayes_fit_fdist, as.double(x), as.double(df1), cov)
  for (nm in names(ref$fdist)) {
    d   <- ref$fdist[[nm]]
    df1 <- rep_len(d$df1, length(d$x))
    r   <- ffd(d$x, df1, if (!is.null(d$cov)) as.double(d$cov))
    expect_true(maxrel(r$df2,   d$df2)   < 1e-10, info = nm)
    expect_true(maxrel(r$scale, d$scale) < 1e-10, info = nm)
  }
  expect_identical(ffd(c(0, 1, 2), c(3, 3, 3), NULL)$flags, 1L)
  expect_identical(ffd(c(0, 0, 2), c(3, 3, 3), NULL)$flags, 2L)
  expect_identical(ffd(c(1, 2, 3), c(3, 3, 3), NULL)$flags, 0L)
  r <- ffd(c(NA, -1, Inf), c(3, 3, 3), NULL)
  expect_true(is.nan(r$scale) && is.nan(r$df2))
  r <- ffd(c(1, 2), c(3, 3), c(1, NA))   # one usable value, with a covariate
  expect_identical(r$scale, c(1, 1))
  expect_identical(r$df2, 0)

  sq <- ref$squeeze
  r  <- ecodive:::ebayes_squeeze(sq$var, sq$df)
  expect_true(maxrel(r$var_post,  sq$var_post)  < 1e-10)
  expect_true(maxrel(r$var_prior, sq$var_prior) < 1e-10)
  expect_true(maxrel(r$df_prior,  sq$df_prior)  < 1e-10)
  sq <- ref$squeeze_trend
  r  <- ecodive:::ebayes_squeeze(sq$var, sq$df, sq$cov)
  expect_true(maxrel(r$var_post,  sq$var_post)  < 1e-10)
  expect_true(maxrel(r$var_prior, sq$var_prior) < 1e-10)
  expect_warning(ecodive:::ebayes_squeeze(c(0, 1, 2, 3), 3), 'exactly zero')
  expect_warning(ecodive:::ebayes_squeeze(c(0, 0, 0, 3), 3), 'More than half')
  r <- ecodive:::ebayes_squeeze(rep(2, 5), 4)              # d0 infinite
  expect_identical(r$df_prior, Inf)
  expect_identical(r$var_post, rep(2, 5))
  r <- ecodive:::ebayes_squeeze(c(NA, NA), 4)              # nothing to fit
  expect_true(all(is.nan(r$var_post)))

  sp <- function (x, what) .Call(ecodive:::C_ebayes_special, as.double(x), what)
  tg <- ref$trigamma_inverse
  expect_true(maxrel(sp(tg$x, 0L), tg$y) < 1e-12)
  expect_true(maxrel(trigamma(sp(tg$x, 0L)), tg$x) < 1e-6)
  expect_true(all(is.na(sp(c(NA, 0, -1), 0L))))
  lg <- ref$logmdigamma
  # statmod's logmdigamma() is off by 6e-13 at x = 5 (log(5) - digamma(5)
  # is 0.10332024400229955; statmod gives ...0169718, ecodive ...0229955).
  expect_true(maxrel(sp(lg$x, 1L), lg$y) < 1e-11)
  expect_true(abs(sp(5, 1L) - (log(5) - digamma(5))) < 1e-14)
  expect_identical(sp(Inf, 1L), 0)
  expect_true(is.nan(sp(0, 1L)))


  # -----------------------------------------------------------------------
  # Case e: filterByExpr(); case f: edgeR's RLE factors.
  # -----------------------------------------------------------------------
  for (k in seq_along(ref$filter)) {
    f <- ref$filter[[k]]
    r <- tryCatch(
      limma_voom(f$counts, f$formula, f$meta, cpus = 1L),
      error = function (e) conditionMessage(e) )
    if (is.character(r)) expect_true(!any(f$keep) || grepl('degrees of freedom|no counts', r), info = k)
    else expect_identical(unname(!attr(r, 'filtered')), f$keep, info = k)
  }

  g6 <- rep(c('a', 'b'), 5)
  rr <- limma_voom(ref$rle_counts, groups = g6, norm = 'rle', filter = FALSE, cpus = 1L)
  expect_true(maxrel(attr(rr, 'norm_factors'), ref$rle_nf) < 1e-12)
  for (nm in c('rle_poscounts', 'css', 'gmpr')) {
    r  <- limma_voom(ref$rle_counts, groups = g6, norm = nm, filter = FALSE, cpus = 1L)
    sf <- size_factors(ref$rle_counts, nm)
    nf <- sf / rowSums(ref$rle_counts)
    expect_true(maxrel(attr(r, 'norm_factors'), nf / exp(mean(log(nf)))) < 1e-12, info = nm)
  }


  # -----------------------------------------------------------------------
  # Threads, input types, margin, the wrapper.
  # -----------------------------------------------------------------------
  set.seed(5)
  big  <- matrix(rnbinom(40 * 3000, mu = exp(rnorm(3000, 2, 1.5)), size = 1), 40, 3000, byrow = TRUE)
  meta <- data.frame(g = rep(c('a', 'b'), 20), x = rnorm(40))
  r1 <- limma_voom(big, ~ g + x, meta, cpus = 1L)
  expect_identical(limma_voom(big, ~ g + x, meta, cpus = 2L), r1)
  expect_identical(limma_voom(big, ~ g + x, meta, cpus = 4L), r1)
  q1 <- limma(big, ~ g + x, meta, trend = TRUE, pseudocount = 1, cpus = 1L)
  expect_identical(limma(big, ~ g + x, meta, trend = TRUE, pseudocount = 1, cpus = 2L), q1)
  expect_identical(limma(big, ~ g + x, meta, trend = TRUE, pseudocount = 1, cpus = 4L), q1)

  x  <- ref$a_counts
  ra <- limma_voom(x, groups = 'g', data = ref$a_meta, cpus = 1L)
  expect_identical(limma_voom(t(x), groups = 'g', data = ref$a_meta, margin = 2L, cpus = 1L), ra)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(limma_voom(Matrix::Matrix(x, sparse = TRUE), groups = 'g', data = ref$a_meta, cpus = 1L), ra)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(limma_voom(slam::as.simple_triplet_matrix(x), groups = 'g', data = ref$a_meta, cpus = 1L), ra)
  storage.mode(x) <- 'double'
  expect_identical(limma_voom(x, groups = 'g', data = ref$a_meta, cpus = 1L), ra)

  la <- limma(x, groups = 'g', data = ref$a_meta, pseudocount = 1, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(limma(Matrix::Matrix(x, sparse = TRUE), groups = 'g', data = ref$a_meta, pseudocount = 1, cpus = 1L), la)

  expect_identical(da_test(x, 'limma_voom', 'g', ref$a_meta, cpus = 1L), ra)
  expect_identical(da_test(x, 'voom', 'g', ref$a_meta, cpus = 1L), ra)
  expect_identical(da_test(x, 'limma', 'g', ref$a_meta, pseudocount = 1, cpus = 1L), la)
  expect_identical(match_da_test('limma-voom')$id, 'limma_voom')
  expect_identical(match_da_test('moderated t-test')$id, 'limma')
  expect_identical(match_da_test('limma-trend')$id, 'limma')

  # Non-integer counts are accepted (voom needs library sizes, not whole
  # numbers).
  expect_silent(limma_voom(x + 0.25, groups = 'g', data = ref$a_meta, cpus = 1L))


  # -----------------------------------------------------------------------
  # Edge cases and errors.
  # -----------------------------------------------------------------------
  m <- ref$a_meta
  expect_error(limma_voom(x, groups = 'g', data = m, norm = 'clr'), "`norm` must be one of 'tmm'")
  expect_error(limma_voom(x, groups = 'g', data = m, filter = NA), '`filter` must be TRUE or FALSE')
  expect_error(limma_voom(x, groups = 'g', data = m, span = 0), '`span` must be NULL')
  expect_error(limma_voom(x, groups = 'g', data = m, span = 1:2), '`span` must be NULL')
  expect_error(limma(x, groups = 'g', data = m, trend = 'yes'), '`trend` must be TRUE or FALSE')
  expect_error(limma_voom(-x, groups = 'g', data = m), 'negative')
  xn <- x; xn[1, 1] <- -1
  expect_error(limma_voom(xn, groups = 'g', data = m, norm = 'none'), 'negative values')
  xn[1, 1] <- NA
  expect_error(limma_voom(xn, groups = 'g', data = m), 'NA')
  expect_error(limma_voom(x[1:2, ], ~ 1, cpus = 1L), 'besides the intercept|required')
  expect_error(limma_voom(x[1:2, ], groups = c('a', 'b'), cpus = 1L), 'more samples than design columns')
  expect_error(limma_voom(x, groups = 'g', data = m, contrast = c('a', 'z')), '`contrast`')
  expect_error(limma_voom(x * 0 + (x > 1000), groups = 'g', data = m), 'No feature passed the filter')
  xz <- x; xz[1, ] <- 0
  expect_error(limma_voom(xz, groups = 'g', data = m, cpus = 1L), 'Sample 1 has no counts')
  expect_error(limma_voom(xz, groups = 'g', data = m, norm = 'none', cpus = 1L), 'Sample 1 has no counts')
  expect_error(limma(x, ~ 1, m, cpus = 1L, pseudocount = 1), 'besides the intercept')

  # A constant feature (zero variance) under limma(): warned, not rejected.
  xc <- cbind(x[, 1:30], const = 0)
  expect_warning(
    rcn <- limma(xc, groups = 'g', data = m, norm = 'none', cpus = 1L),
    'exactly zero' )
  expect_false(rows(rcn, 'gb')$reject[31])

  # No intercept: every column tested.
  r <- limma_voom(x, ~ 0 + g, m, cpus = 1L)
  expect_identical(unique(r$covariate), c('ga', 'gb'))


  # -----------------------------------------------------------------------
  # Printing and plots.
  # -----------------------------------------------------------------------
  expect_true(any(grepl('limma-voom', utils::capture.output(print(ra)))))
  expect_true(any(grepl('limma', utils::capture.output(print(la)))))

  grDevices::pdf(NULL)
  ttl <- NULL
  trace_title <- function (...) { a <- list(...); if (!is.null(a$main)) ttl <<- a$main }
  expect_silent(plot(ra))
  expect_silent(plot(ra, type = 'ma'))
  expect_silent(plot(ra, type = 'forest', n_features = 5))
  expect_silent(plot(ra, type = 'rank'))
  expect_silent(plot(ra, type = 'voom'))
  expect_silent(plot(rb, covariate = 'x', type = 'volcano'))
  expect_silent(plot(la))
  expect_silent(plot(la, type = 'ma'))
  expect_error(plot(la, type = 'voom'))
  expect_error(plot(ra, type = 'voom', numerator = 'f1'))
  grDevices::dev.off()
  expect_identical(ecodive:::da_plot_title(ra), 'Volcano plot of limma-voom')
  expect_identical(ecodive:::da_plot_title(la, 'ma'), 'MA plot of limma')

#})
