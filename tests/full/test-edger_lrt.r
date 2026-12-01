#test_that("edger_lrt, edger_exact, edger(robust = TRUE)", {

  # edger_lrt(), edger_exact() and edger(robust = TRUE): edgeR 5.0.0 and
  # limma 4.0.0 (data-raw/expected/edger_lrt.r) on the cases described
  # there; locfitByCol() and fitFDistUnequalDF1(robust = TRUE) on designed
  # inputs.

  ref <- readRDS(file.path('expected', 'edger_lrt.rds'))
  ed  <- ecodive:::edger_disp_details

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

  # The dispersions (tol: tagwise; the others 100 times tighter, at least
  # 1e-10).
  check_disp <- function (e, r, lab, tol) {
    f <- e$fit
    expect_identical(f$keep, r$keep, info = lab)
    if (!is.null(r$lib_size)) {
      expect_true(maxrel(f$lib_size, r$lib_size * r$norm_factors) < 1e-12, info = lab)
      expect_true(maxrel(f$norm_factors, r$norm_factors) < 1e-12, info = lab)
    }
    t2 <- max(tol / 100, 1e-10)
    expect_true(maxrel(f$common,      r$common)      < t2,  info = lab)
    expect_true(maxrel(f$trended,     r$trended)     < t2 * 10, info = lab)
    expect_true(maxrel(f$tagwise,     r$tagwise)     < tol, info = lab)
    expect_true(maxrel(f$ave_log_cpm, r$ave_log_cpm) < 1e-9, info = lab)
    expect_true(maxrel(f$prior_df,    r$prior_df)    < tol, info = lab)
    expect_true(maxrel(f$prior_n,     r$prior_n)     < tol, info = lab)
    expect_true(maxrel(f$span,        r$span)        < 1e-12, info = lab)
  }


  # -----------------------------------------------------------------------
  # Case a: one-way, 12 samples.
  # -----------------------------------------------------------------------
  ea <- ed(ref$a_counts, groups = ref$a_groups, cpus = 1L, test = 'lrt')
  check_disp(ea, ref$a_lrt, 'a lrt', 1e-7)
  ra <- ea$result
  expect_identical(class(ra), c('ecodive_edger_lrt', 'data.frame'))
  expect_identical(names(ra), c('feature', 'covariate', 'log2_fc', 'log_cpm', 'lr', 'p_value', 'p_adjusted', 'reject'))
  t1 <- ref$a_lrt$coef$gb
  x1 <- rows(ra, 'groupb')
  expect_true(maxrel(x1$log2_fc, t1$logFC, 1e-3) < 1e-7)
  expect_true(maxrel(x1$log_cpm, t1$logCPM) < 1e-9)
  expect_true(maxrel(x1$lr, t1$LR, 1e-4) < 1e-6)
  expect_true(maxrel(x1$p_value, t1$p, 1e-12) < 1e-6)
  expect_identical(x1$reject, stats::p.adjust(t1$p, 'BH') <= 0.05)
  expect_identical(attr(ra, 'method'), 'edger_lrt')
  expect_null(attr(ra, 'lr_test'))
  expect_true(all(is.nan(ra$p_value[attr(ra, 'filtered')[ra$feature]])))
  expect_identical(names(attr(ra, 'tagwise')), colnames(ref$a_counts))

  xa <- ed(ref$a_counts, groups = ref$a_groups, cpus = 1L, test = 'exact')
  check_disp(xa, ref$a_exact, 'a exact', 1e-9)
  rx <- xa$result
  expect_identical(class(rx), c('ecodive_edger_exact', 'data.frame'))
  expect_identical(names(rx), c('feature', 'covariate', 'log2_fc', 'log_cpm', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(unique(rx$covariate), 'group: b vs a')
  t1 <- ref$a_exact$tests$ab
  x1 <- rows(rx, 'group: b vs a')
  expect_true(maxrel(x1$log2_fc, t1$logFC, 1e-3) < 1e-9)
  expect_true(maxrel(x1$log_cpm, t1$logCPM) < 1e-9)
  expect_true(maxrel(x1$p_value, t1$p, 1e-12) < 1e-8)
  expect_identical(x1$reject, stats::p.adjust(t1$p, 'BH') <= 0.05)
  expect_identical(attr(rx, 'contrast'), c(treatment = 'b', reference = 'a'))
  # Some features have both group totals above 900 (the beta approximation).
  big <- vapply(seq_len(ncol(ref$a_counts)), function (j) all(tapply(ref$a_counts[, j], ref$a_groups, sum) > 1500), logical(1))
  expect_true(sum(big) > 10)

  # The contrast reversed.
  rv <- edger_exact(ref$a_counts, groups = ref$a_groups, contrast = c('a', 'b'), cpus = 1L)
  expect_identical(rv$log2_fc, -rx$log2_fc)
  expect_true(maxrel(rv$p_value, rx$p_value, 1e-15) < 1e-9, info = maxrel(rv$p_value, rx$p_value, 1e-15))   # (Intel's fast math)
  expect_identical(unique(rv$covariate), 'group: a vs b')


  # -----------------------------------------------------------------------
  # Case b: ~ g + x, sparse (edgeR's GLM iterations stop at 1e-6, ecodive's
  # converge, so this case agrees to about 1e-4).
  # -----------------------------------------------------------------------
  m  <- ref$b_meta
  eb <- ed(ref$b_counts, formula = ~ g + x, data = m, cpus = 1L, test = 'lrt')
  check_disp(eb, ref$b_lrt, 'b lrt', 2e-3)
  rb <- eb$result
  for (cv in c('gb', 'gc', 'x')) {
    t1 <- ref$b_lrt$coef[[cv]]
    x1 <- rows(rb, paste0(if (cv == 'x') '' else 'g', sub('^g', '', cv)))
    expect_true(medrel(x1$lr, t1$LR) < 1e-4, info = cv)
    expect_true(medrel(x1$p_value, t1$p) < 1e-4, info = cv)
    expect_true(medrel(x1$log2_fc, t1$logFC) < 1e-3, info = cv)
    expect_true(max(abs(x1$log2_fc - t1$logFC)) < 1e-2, info = cv)
  }
  lt <- attr(rb, 'lr_test')
  ok <- !attr(rb, 'filtered')
  expect_identical(attr(lt, 'covariates'), c('gb', 'gc'))
  expect_true(medrel(lt$lr[ok], ref$b_lrt$coef$g$LR) < 1e-4)
  expect_true(all(lt$df == 2))
  rc <- edger_lrt(ref$b_counts, ~ g + x, m, contrast = c('b', 'c'), cpus = 1L)
  x1 <- rows(rc, 'g: b vs c')
  expect_true(medrel(x1$lr, ref$b_lrt$contrast$bc$LR) < 1e-4)
  expect_true(max(abs(x1$log2_fc - ref$b_lrt$contrast$bc$logFC)) < 1e-2)

  # Classic dispersions by g, and two pairs of groups.
  xb <- ed(ref$b_counts, groups = m$g, contrast = c('b', 'a'), cpus = 1L, test = 'exact')
  check_disp(xb, ref$b_exact, 'b exact', 1e-8)
  x1 <- xb$result[!attr(xb$result, 'filtered'), ]
  expect_true(maxrel(x1$p_value, ref$b_exact$tests$ba$p, 1e-12) < 1e-8)
  expect_true(maxrel(x1$log2_fc, ref$b_exact$tests$ba$logFC, 1e-3) < 1e-8)
  x2 <- edger_exact(ref$b_counts, groups = 'g', data = m, contrast = c('c', 'b'), cpus = 1L)
  x2 <- x2[!attr(x2, 'filtered'), ]
  expect_true(maxrel(x2$p_value, ref$b_exact$tests$cb$p, 1e-12) < 1e-8)
  expect_true(maxrel(x2$log2_fc, ref$b_exact$tests$cb$logFC, 1e-3) < 1e-8)
  expect_identical(unique(x2$covariate), 'g: c vs b')


  # -----------------------------------------------------------------------
  # Case c: small counts, a tiny library, no filtering (features with
  # fewer than 5 counts get the trend at the least abundant one used).
  # -----------------------------------------------------------------------
  ec <- ed(ref$c_counts, groups = ref$c_groups, filter = FALSE, cpus = 1L, test = 'lrt')
  check_disp(ec, ref$c_lrt, 'c lrt', 1e-7)
  x1 <- rows(ec$result, 'groupb')
  expect_true(maxrel(x1$lr, ref$c_lrt$coef$gb$LR, 1e-4) < 1e-6)
  expect_true(sum(colSums(ref$c_counts) < 5) > 5)
  xc <- ed(ref$c_counts, groups = ref$c_groups, filter = FALSE, cpus = 1L, test = 'exact')
  check_disp(xc, ref$c_exact, 'c exact', 1e-9)
  expect_true(maxrel(xc$result$p_value, ref$c_exact$tests$ab$p, 1e-12) < 1e-8)


  # Poisson counts: dispersions below 1e-4 (edgeR's series deviance).
  ep <- ed(ref$p_counts, groups = ref$a_groups, cpus = 1L, test = 'lrt')
  expect_true(sum(ep$fit$tagwise < 1e-4) > 50)
  x1 <- rows(ep$result, 'groupb')
  expect_true(maxrel(x1$lr, ref$p_lrt$coef$gb$LR, 1e-4) < 1e-6)
  expect_true(maxrel(ep$fit$tagwise, ref$p_lrt$tagwise) < 1e-6)


  # -----------------------------------------------------------------------
  # edger(robust = TRUE): limma's robust fit on edgeR's own adjusted
  # deviances, and the whole pipeline (whose quasi-dispersions differ from
  # edgeR's by the unit deviances' moments, see test-edger.r).
  # -----------------------------------------------------------------------
  for (nm in c('q_a', 'q_a_flat', 'q_b')) {
    r  <- ref[[nm]]
    tr <- length(r$s2_prior) > 1L
    sq <- ecodive:::ebayes_squeeze(r$deviance_adj / r$df_adj, r$df_adj, if (tr) r$ave_log_cpm, method = 'robust')
    expect_true(maxrel(sq$df_prior,  r$df_prior) < 1e-8, info = nm)
    expect_true(maxrel(sq$var_prior, r$s2_prior) < 1e-8, info = nm)
    expect_true(maxrel(sq$var_post,  r$s2_post)  < 1e-8, info = nm)
  }
  expect_true(diff(range(ref$q_a$df_prior)) > 10)      # outliers were found

  qa <- edger(ref$q_counts, groups = ref$a_groups, robust = TRUE, cpus = 1L)
  ok <- !attr(qa, 'filtered')
  expect_identical(unname(ok), ref$q_a$keep)
  expect_true(medrel(attr(qa, 'df_prior')[ok], ref$q_a$df_prior) < 1e-2)
  expect_true(medrel(rows(qa, 'groupb')$f, ref$q_a$F) < 1e-2)
  expect_true(medrel(rows(qa, 'groupb')$df_total, ref$q_a$df_total) < 1e-2)
  expect_true(attr(qa, 'robust'))
  expect_true(is.finite(attr(qa, 'df_outlier')))
  expect_identical(length(attr(qa, 'df_prior')), ncol(ref$q_counts))
  qf <- edger(ref$q_counts, groups = ref$a_groups, robust = TRUE, abundance_trend = FALSE, cpus = 1L)
  expect_true(medrel(attr(qf, 'df_prior')[ok], ref$q_a_flat$df_prior) < 1e-2)
  expect_identical(length(attr(qf, 's2_prior')), 1L)
  # No outliers: the plain fit, every feature with its df.
  q0 <- edger(ref$a_counts, groups = ref$a_groups, robust = TRUE, cpus = 1L)
  p0 <- edger(ref$a_counts, groups = ref$a_groups, cpus = 1L)
  expect_true(is.nan(attr(q0, 'df_outlier')))
  expect_true(maxrel(unique(attr(q0, 'df_prior')[!attr(q0, 'filtered')]), attr(p0, 'df_prior')) < 1e-12)
  expect_true(maxrel(q0$p_value, p0$p_value) < 1e-12)
  expect_error(edger(ref$a_counts, groups = ref$a_groups, robust = NA), '`robust` must be TRUE or FALSE')

  # fitFDistUnequalDF1(robust = TRUE) on designed vectors.
  fu <- function (z) .Call(ecodive:::C_ebayes_fit_ud1, as.double(z$x), as.double(z$df1), if (!is.null(z$cov)) as.double(z$cov), NULL, TRUE)
  for (s in seq_along(ref$ufd_robust)) {
    z <- ref$ufd_robust[[s]]
    f <- fu(z)
    expect_true(maxrel(f$scale, z$scale) < 1e-8, info = s)
    expect_true(maxrel(f$df2,   z$df2)   < 1e-8, info = s)
    if (is.na(z$df2_outlier)) {
      expect_true(is.nan(f$df2_outlier), info = s)
      expect_true(all(f$df2_shrunk == f$df2), info = s)
    }
    else {
      expect_true(maxrel(f$df2_outlier, z$df2_outlier) < 1e-8, info = s)
      expect_true(maxrel(f$df2_shrunk,  z$df2_shrunk)  < 1e-8, info = s)
    }
  }
  # And with prior weights (the robust refit's).
  z  <- ref$ufd_robust[[1]]
  f1 <- .Call(ecodive:::C_ebayes_fit_ud1, as.double(z$x), as.double(z$df1), NULL, rep(1, length(z$x)), FALSE)
  f0 <- .Call(ecodive:::C_ebayes_fit_ud1, as.double(z$x), as.double(z$df1), NULL, NULL, FALSE)
  expect_identical(f1$df2, f0$df2)
  expect_true(all(f1$df2_shrunk == f1$df2))


  # -----------------------------------------------------------------------
  # locfitByCol().
  # -----------------------------------------------------------------------
  for (s in seq_along(ref$locfit)) {
    z <- ref$locfit[[s]]
    f <- .Call(ecodive:::C_edger_locfit, as.double(z$x), z$Y, z$span)
    expect_true(maxrel(f, z$fit, 1e-6) < 1e-12, info = s)
  }


  # -----------------------------------------------------------------------
  # Threads, input types, da_test().
  # -----------------------------------------------------------------------
  x <- ref$b_counts
  r1 <- edger_lrt(x, ~ g + x, m, cpus = 1L)
  expect_identical(edger_lrt(x, ~ g + x, m, cpus = 2L), r1)
  expect_identical(edger_lrt(x, ~ g + x, m, cpus = 4L), r1)
  expect_identical(edger_lrt(t(x), ~ g + x, m, margin = 2L, cpus = 3L), r1)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(edger_lrt(Matrix::Matrix(x, sparse = TRUE), ~ g + x, m, cpus = 2L), r1)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(edger_lrt(slam::as.simple_triplet_matrix(x), ~ g + x, m, cpus = 2L), r1)
  x1 <- edger_exact(x, 'g', m, contrast = c('b', 'a'), cpus = 1L)
  expect_identical(edger_exact(x, 'g', m, contrast = c('b', 'a'), cpus = 4L), x1)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(edger_exact(Matrix::Matrix(x, sparse = TRUE), 'g', m, contrast = c('b', 'a'), cpus = 2L), x1)
  q1 <- edger(x, ~ g + x, m, robust = TRUE, cpus = 1L)
  expect_identical(edger(x, ~ g + x, m, robust = TRUE, cpus = 3L), q1)

  expect_identical(da_test(x, 'edger_lrt', formula = ~ g + x, data = m, cpus = 1L), r1)
  expect_identical(da_test(x, 'glmLRT', formula = ~ g + x, data = m, cpus = 1L), r1)
  expect_identical(da_test(x, 'exactTest', groups = 'g', data = m, contrast = c('b', 'a'), cpus = 1L), x1)
  expect_identical(match_da_test('edgeR exact test')$id, 'edger_exact')
  expect_identical(match_da_test('edgeR likelihood-ratio test')$id, 'edger_lrt')

  # Other norms; non-integer counts.
  for (nm in c('none', 'rle_poscounts')) {
    r <- edger_exact(ref$a_counts, groups = ref$a_groups, norm = nm, cpus = 1L)
    expect_identical(attr(r, 'norm'), nm, info = nm)
  }
  expect_silent(edger_lrt(ref$a_counts + 0.25, groups = ref$a_groups, cpus = 1L))

  # A general design with an all-zero group for some features (the
  # observations fitted at zero are left out of the likelihoods).
  set.seed(3)
  mz <- data.frame(g = rep(c('a', 'b', 'c'), each = 6), z = rnorm(18))
  xz <- matrix(stats::rnbinom(18 * 60, mu = 20, size = 2), 18, 60)
  xz[mz$g == 'c', 1:5] <- 0
  rz <- edger_lrt(xz, ~ g + z, mz, filter = FALSE, cpus = 2L)
  expect_true(all(is.finite(attr(rz, 'tagwise'))))
  expect_identical(edger_lrt(xz, ~ g + z, mz, filter = FALSE, cpus = 1L), rz)


  # -----------------------------------------------------------------------
  # Errors.
  # -----------------------------------------------------------------------
  x <- ref$a_counts
  g <- ref$a_groups
  expect_error(edger_lrt(x, groups = g, norm = 'clr'), "`norm` must be one of 'tmm'")
  expect_error(edger_exact(x, groups = g, filter = NA), '`filter` must be TRUE or FALSE')
  expect_error(edger_exact(-x, groups = g), 'negative')
  xm <- x; xm[1, 1] <- -1
  expect_error(edger_lrt(xm, groups = g, norm = 'none'), 'negative values')
  expect_error(edger_lrt(x, ~ 1, data.frame(g = g)), 'besides the intercept')
  g3 <- rep(c('a', 'b', 'c'), 4)
  expect_error(edger_exact(x, groups = g3), 'compares two groups')
  expect_error(edger_exact(x, groups = g3, contrast = c('a', 'z')), 'is not one of the groups')
  expect_error(edger_exact(x, groups = g3, contrast = c('a', 'a')), 'must be different')
  expect_error(edger_exact(x, groups = g3, contrast = 1:3), 'must be two groups')
  expect_error(edger_exact(x, groups = factor(g3), contrast = factor(c('a', 'b', 'c'))), 'must be two groups')
  expect_error(edger_exact(x[1:2, ], groups = c('a', 'b')), 'needs replicates')
  xs <- matrix(0, 12, 40); xs[cbind(1:12, 1:12)] <- 1
  expect_error(edger_lrt(xs, groups = g, filter = FALSE, cpus = 1L), 'Too few counts to estimate the dispersions')
  expect_error(edger_exact(x), '`groups` is required')


  # -----------------------------------------------------------------------
  # Printing and plots.
  # -----------------------------------------------------------------------
  expect_true(any(grepl('edgeR likelihood-ratio test', utils::capture.output(print(ra)))))
  expect_true(any(grepl('edgeR exact test', utils::capture.output(print(rx)))))
  grDevices::pdf(NULL)
  expect_silent(plot(ra))
  expect_silent(plot(ra, type = 'ma'))
  expect_silent(plot(ra, type = 'rank'))
  expect_silent(plot(ra, type = 'bcv'))
  expect_silent(plot(rx, type = 'bcv'))
  expect_silent(plot(rx, type = 'volcano'))
  expect_silent(plot(rb, covariate = 'x'))
  expect_silent(plot(qa, type = 'ql_disp'))
  expect_error(plot(ra, type = 'ql_disp'))
  expect_error(plot(ra, type = 'bcv', numerator = 'f1'))
  grDevices::dev.off()
  expect_identical(ecodive:::edger_df_label(c(3, 5, 9)), 'median 5')

#})
