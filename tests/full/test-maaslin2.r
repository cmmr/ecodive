#test_that("maaslin2", {

  # maaslin2(): Maaslin2 1.28.0's Maaslin2() (data-raw/expected/maaslin2.r);
  # the filters, normalizations and transforms against R's own lm(); threading,
  # input types, the wrappers, edge cases and argument checks.

  ref <- readRDS(file.path('expected', 'maaslin2.rds'))

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  run <- function (nm, cpus = 1L) {
    tb <- ref$tables[[ref$case_table[[nm]]]]
    do.call(maaslin2, c(list(tb$x, data = tb$meta, cpus = cpus), ref$cases[[nm]]))
  }


  # -----------------------------------------------------------------------
  # Maaslin2 1.28.0
  # -----------------------------------------------------------------------

  for (nm in names(ref$cases)) {

    cs    <- ref$cases[[nm]]
    mixed <- grepl('|', cs$formula, fixed = TRUE)
    e     <- run(nm)
    rr    <- ref$results[[nm]]$results
    tb    <- ref$tables[[ref$case_table[[nm]]]]

    # The features kept: those MaAsLin 2 kept; the others flagged.
    fl   <- e$flag[!duplicated(e$feature)]
    kept <- unique(e$feature)[is.na(fl) | !startsWith(fl, 'Filtered')]
    expect_identical(kept, ref$results[[nm]]$kept, info = nm)
    expect_true(all(is.nan(e$coef[e$feature %in% setdiff(colnames(tb$x), kept)])), info = nm)

    # Every row of MaAsLin 2's results, matched by feature and design column.
    i <- match(paste(rr$feature, rr$name), paste(e$feature, e$covariate))
    expect_false(anyNA(i), info = nm)
    expect_identical(sum(e$feature %in% kept), nrow(rr), info = nm)
    ei <- e[i, ]

    # lm() to rounding; lmerTest's REML to lme4's optimizer tolerance.
    tl <- if (mixed) c(coef = 1e-6, se = 1e-6, p = 1e-5) else c(coef = 1e-10, se = 1e-10, p = 1e-10)
    expect_true(maxrel(ei$coef, rr$coef, 1e-6) < tl[['coef']], info = nm)
    expect_true(maxrel(ei$se, rr$stderr) < tl[['se']], info = nm)
    expect_true(maxrel(ei$p_value, rr$pval, 1e-12) < tl[['p']], info = nm)
    expect_true(maxrel(ei$p_adjusted, rr$qval, 1e-12) < tl[['p']], info = nm)
    expect_identical(ei$n, as.integer(rr$N), info = nm)
    expect_identical(ei$n_nonzero, as.integer(rr$N.not.zero), info = nm)
    expect_identical(ei$reject, rr$qval <= (if (is.null(cs$alpha)) 0.05 else cs$alpha), info = nm)
  }

  # The largest differences, for the record (and a check of the mixed fit).
  e  <- run('mixed')
  rr <- ref$results$mixed$results
  ei <- e[match(paste(rr$feature, rr$name), paste(e$feature, e$covariate)), ]
  expect_true(maxrel(ei$coef, rr$coef, 1e-6) < 1e-5)
  expect_true(all(ei$dof > 0 & ei$dof < 48))


  # -----------------------------------------------------------------------
  # Against lm() of the normalized, transformed values, by hand.
  # -----------------------------------------------------------------------

  tb <- ref$tables$three
  x  <- tb$x
  pm <- tb$meta
  pm$trt <- factor(pm$trt, c('ctl', 'lo', 'hi'))
  fm <- ~ trt + age
  by_hand <- function (y, standardize = TRUE) {
    d <- pm
    if (standardize) d$age <- as.vector(scale(d$age))
    co <- summary(stats::lm(y ~ trt + age, d))$coefficients
    co[-1L, , drop = FALSE]
  }

  # A feature whose non-zero proportions are all equal: LOG's zeros become
  # half that value.
  x2 <- x
  x2[, 7] <- 0L
  x2[c(2, 9, 20, 33), 7] <- c(1L, 1L, 2L, 3L)
  r <- maaslin2(x2, fm, pm, min_prevalence = 0, p_adjust = 'BH')
  p <- x2 / rowSums(x2)
  y <- p[, 7]; y[y == 0] <- min(y[y > 0]) / 2
  h <- by_hand(log2(y))
  expect_equal(r$coef[r$feature == 'f07'], unname(h[, 1]), tolerance = 1e-10)
  expect_equal(r$se[r$feature == 'f07'], unname(h[, 2]), tolerance = 1e-10)
  expect_equal(r$p_value[r$feature == 'f07'], unname(h[, 4]), tolerance = 1e-10)

  # CLR: log(x + 1) minus the sample's mean over the kept features.
  r  <- maaslin2(x2, fm, pm, norm = 'clr', transform = 'none', min_prevalence = 0.2)
  kp <- unique(r$feature[is.na(r$flag)])
  lx <- log(x2[, kp] + 1)
  y  <- lx[, 'f03'] - rowMeans(lx)
  expect_equal(r$coef[r$feature == 'f03'], unname(by_hand(y)[, 1]), tolerance = 1e-10)
  expect_identical(attr(r, 'log_base'), exp(1))

  # LOGIT and AST of proportions; no transform.
  p  <- x / rowSums(x)
  for (tr in c('logit', 'ast', 'none')) {
    r <- maaslin2(x, fm, pm, transform = tr, min_prevalence = 0, standardize = FALSE)
    y <- switch(tr,
      logit = { v <- log(p[, 2] / (1 - p[, 2])); v[!is.finite(v)] <- 0; v },
      ast   = asin(sqrt(p[, 2])),
      none  = p[, 2] )
    expect_equal(r$coef[r$feature == 'f02'], unname(by_hand(y, FALSE)[, 1]), tolerance = 1e-10, info = tr)
    expect_identical(attr(r, 'log_base'), if (tr == 'logit') exp(1) else NA_real_, info = tr)
  }
  # AST keeps the sign of negative values (norm = 'none').
  pn <- p - 0.02
  r  <- maaslin2(pn, fm, pm, norm = 'none', transform = 'ast', min_prevalence = 0, min_abundance = -1)
  y  <- sign(pn[, 4]) * asin(sqrt(abs(pn[, 4])))
  expect_equal(r$coef[r$feature == 'f04'], unname(by_hand(y)[, 1]), tolerance = 1e-10)
  expect_identical(r$n_nonzero[r$feature == 'f04'][1], sum(pn[, 4] > 0))


  # -----------------------------------------------------------------------
  # The filters.
  # -----------------------------------------------------------------------

  tb <- ref$tables$two
  x  <- tb$x
  r  <- maaslin2(x, groups = tb$meta$grp, p_adjust = 'BH')
  fl <- r$flag
  expect_identical(fl[r$feature == 'f25'], 'Filtered: min_prevalence')
  expect_identical(fl[r$feature == 'f26'], 'Filtered: min_prevalence')
  expect_identical(fl[r$feature == 'f30'], 'Filtered: min_variance')
  expect_true(is.na(fl[r$feature == 'f27']))
  expect_identical(attr(r, 'filters'), c(min_abundance = 0, min_prevalence = 0.1, min_variance = 0))
  expect_true(is.nan(attr(r, 'mean')[['f25']]) && is.nan(attr(r, 'resid_sd')[['f30']]))
  expect_identical(attr(r, 'prevalence')[['f25']], 1 / 30)

  # The kept features' results don't depend on the filtered ones.
  kp <- unique(r$feature[is.na(r$flag)])
  r0 <- maaslin2(x[, kp], groups = tb$meta$grp, p_adjust = 'BH', min_prevalence = 0)
  a <- r[r$feature %in% kp, ]
  expect_identical(a$coef, r0$coef)
  expect_identical(a$p_adjusted, r0$p_adjusted)
  expect_identical(a$flag, r0$flag)

  # min_abundance: a value must be above it; min_prevalence a proportion
  # (strictly more samples than n * min_prevalence).
  r <- maaslin2(x, groups = tb$meta$grp, min_abundance = 5, min_prevalence = 0.5, min_variance = -1)
  pr <- colSums(x > 5) > 15
  expect_identical(is.na(r$flag), unname(pr))
  r <- maaslin2(x, groups = tb$meta$grp, min_prevalence = 4 / 30)
  expect_identical(is.na(r$flag[r$feature == 'f27']), FALSE)   # 4 samples: not more than 4
  expect_error(
    maaslin2(x, groups = tb$meta$grp, min_prevalence = 1),
    'No feature passes the filters (min_abundance = 0, min_prevalence = 1, min_variance = 0)', fixed = TRUE )

  # A negative min_abundance counts the zeros; a negative min_variance keeps
  # constant features, which are then flagged.
  xc <- cbind(x, f31 = 0L)
  r  <- maaslin2(xc, groups = tb$meta$grp, norm = 'none', transform = 'none', min_abundance = -1, min_variance = -1)
  expect_identical(r$flag[r$feature == 'f30'], 'All values are the same')
  expect_identical(r$flag[r$feature == 'f31'], 'All values are the same')
  expect_identical(unname(attr(r, 'mean')[c('f30', 'f31')]), c(5, 0))
  # log2 of a feature without a positive value: no zero replacement.
  r  <- maaslin2(xc, groups = tb$meta$grp, min_abundance = -1, min_variance = -1)
  expect_identical(r$flag[r$feature == 'f31'], 'All values are the same')
  expect_true(is.nan(r$coef[r$feature == 'f31']) && is.nan(attr(r, 'mean')[['f31']]))
  expect_true(is.na(r$flag[r$feature == 'f30']))


  # -----------------------------------------------------------------------
  # Threads, input types and the wrappers.
  # -----------------------------------------------------------------------

  tb <- ref$tables$mixed
  fm <- ~ grp + age
  r1 <- maaslin2(tb$x, fm, tb$meta, cpus = 1L)
  for (cp in c(2L, 4L))
    expect_identical(maaslin2(tb$x, fm, tb$meta, cpus = cp), r1, info = cp)
  rm1 <- maaslin2(tb$x, ~ grp + age + (1 | id), tb$meta, cpus = 1L)
  for (cp in c(2L, 4L))
    expect_identical(maaslin2(tb$x, ~ grp + age + (1 | id), tb$meta, cpus = cp), rm1, info = cp)
  expect_identical(maaslin2(t(tb$x), fm, tb$meta, margin = 2L, cpus = 2L), r1)
  xd <- tb$x; storage.mode(xd) <- 'double'
  expect_identical(maaslin2(xd, fm, tb$meta, cpus = 1L), r1)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(maaslin2(Matrix::Matrix(tb$x, sparse = TRUE), fm, tb$meta, cpus = 3L), r1)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(maaslin2(slam::as.simple_triplet_matrix(tb$x), fm, tb$meta, cpus = 1L), r1)
  rc1 <- maaslin2(tb$x, fm, tb$meta, norm = 'clr', transform = 'none', cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(maaslin2(Matrix::Matrix(tb$x, sparse = TRUE), fm, tb$meta, norm = 'clr',
                              transform = 'none', cpus = 4L), rc1)
  # Proportions: the same as the counts (percent normalization).
  expect_equal(maaslin2(tb$x / rowSums(tb$x), fm, tb$meta, cpus = 1L)$coef, r1$coef, tolerance = 1e-12)

  expect_identical(da_test(tb$x, 'maaslin2', 'grp', tb$meta, fm, cpus = 1L),
                   maaslin2(tb$x, fm, tb$meta, groups = 'grp', cpus = 1L))
  expect_identical(da_test(tb$x, 'MaAsLin 2', 'grp', tb$meta, cpus = 1L),
                   maaslin2(tb$x, groups = 'grp', data = tb$meta, cpus = 1L))
  expect_identical(match_da_test('MaAsLin2')$id, 'maaslin2')
  expect_identical(match_da_test('MaAsLin 2')$id, 'maaslin2')
  expect_identical(match_da_test('maaslin2')$id, 'maaslin2')
  expect_identical(match_da_test('MaAsLin 3')$id, 'maaslin3')
  expect_error(match_da_test('MaAsLin'), 'matches multiple options: maaslin2, maaslin3')
  expect_error(match_da_test('maas'), 'matches multiple options: maaslin2, maaslin3')
  expect_error(match_da_test('MaAsLin 1'), 'MaAsLin 2 \\(`maaslin2`\\) and MaAsLin 3')
  expect_error(match_da_test('MaAsLin4'), 'MaAsLin 2 \\(`maaslin2`\\) and MaAsLin 3')
  li <- list_da_tests()
  expect_identical(li$effect[li$id == 'maaslin2'], 'coef')
  expect_identical(li$zero_free_ok[li$id == 'maaslin2'], TRUE)
  for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS', 'ALPHA_TESTS'))
    expect_identical(unname(grep('^maaslin', names(ecodive:::exact_names(reg)), value = TRUE)), character(0), info = reg)

  # da_sensitivity(): zero replacements only.
  s <- da_sensitivity(tb$x, 'maaslin2', 'grp', tb$meta, zeros = 'mult', cpus = 1L)
  expect_identical(attr(s, 'log_base'), 2)
  expect_identical(sort(unique(s$parameter)), c('base', 'zeros'))
  expect_error(da_sensitivity(tb$x, 'maaslin2', 'grp', tb$meta, pseudocounts = TRUE), 'no `pseudocount`')
  s <- da_sensitivity(tb$x, 'maaslin2', 'grp', tb$meta, zeros = 'mult', norm = 'clr', transform = 'none')
  expect_identical(attr(s, 'log_base'), exp(1))


  # -----------------------------------------------------------------------
  # The result.
  # -----------------------------------------------------------------------

  tb <- ref$tables$three
  x  <- tb$x
  pm <- tb$meta
  r  <- maaslin2(x, ~ trt + age, pm, groups = 'trt', cpus = 1L)
  expect_identical(class(r), c('ecodive_maaslin2', 'data.frame'))
  expect_identical(names(r), c(
    'feature', 'covariate', 'coef', 'se', 'dof', 'n', 'n_nonzero', 'p_value',
    'p_adjusted', 'reject', 'flag' ))
  # A character variable's levels sorted: 'ctl', 'hi', 'lo'.
  expect_identical(unique(r$covariate), c('trthi', 'trtlo', 'age'))
  expect_identical(r$feature, rep(colnames(x), each = 3L))
  expect_identical(attr(r, 'method'), 'maaslin2')
  expect_identical(attr(r, 'norm'), 'percent')
  expect_identical(attr(r, 'transform'), 'log')
  expect_identical(attr(r, 'analysis_method'), 'lm')
  expect_identical(attr(r, 'log_base'), 2)
  expect_identical(attr(r, 'alpha'), 0.05)
  expect_identical(attr(r, 'p_adjust'), 'holm')
  expect_identical(attr(r, 'groups'), 'trt')
  expect_null(attr(r, 'random'))
  expect_identical(names(attr(r, 'mean')), colnames(x))
  expect_equal(unname(attr(r, 'prevalence')), unname(colMeans(x > 0)))
  expect_true(all(r$reject == (!is.na(r$p_adjusted) & r$p_adjusted <= 0.05)))
  expect_equal(r$p_value, 2 * stats::pt(-abs(r$coef / r$se), r$dof))
  expect_null(attr(r, 'display'))
  expect_true(any(grepl('MaAsLin 2', utils::capture.output(print(r)))))
  expect_identical(attr(rm1, 'random'), 'id')
  expect_identical(deparse(attr(rm1, 'formula')), '~grp + age + (1 | id)')
  expect_true(all(attr(rm1, 'random_sd') >= 0, na.rm = TRUE))
  expect_identical(attr(maaslin2(x, ~ trt, pm, transform = 'none'), 'log_base'), NA_real_)

  # No intercept: every column reported.
  r <- maaslin2(x, ~ 0 + trt, pm)
  expect_identical(unique(r$covariate), c('trtctl', 'trthi', 'trtlo'))

  # An aliased column: flagged.
  pa <- pm; pa$age2 <- 2 * pa$age
  r  <- suppressWarnings(maaslin2(x, ~ trt + age + age2, pa, standardize = FALSE))
  expect_warning(maaslin2(x, ~ trt + age + age2, pa), 'rank deficient')
  expect_true(all(r$flag[r$covariate == 'age2'] %in% c(
    'Aliased: a combination of other design columns', 'Filtered: min_prevalence')))
  expect_true(all(is.nan(r$coef[r$covariate == 'age2'])))

  # A feature constant after its transform (TSS + NONE of a feature that is
  # the same share of every sample).
  xs <- x
  xs[, 1] <- rowSums(x[, -1])
  r  <- maaslin2(xs, ~ trt, pm, transform = 'none')
  expect_identical(unique(r$flag[r$feature == 'f01']), 'All values are the same')
  expect_true(all(is.nan(r$coef[r$feature == 'f01'])))

  # Plots.
  expect_identical(ecodive:::da_plot_title(r), 'Volcano plot of MaAsLin 2')
  grDevices::pdf(NULL)
  r <- maaslin2(x, ~ trt + age, pm, groups = 'trt')
  expect_identical(withVisible(plot(r))$visible, FALSE)
  expect_silent(plot(r))
  expect_silent(plot(r, 'age', labels = 0, main = 'x'))
  for (ty in c('ma', 'forest', 'rank')) expect_silent(plot(r, type = ty))
  expect_silent(plot(rm1, type = 'forest', n_features = 5, conf_level = 0.9))
  for (a in list(list(norm = 'clr', transform = 'none'), list(transform = 'logit'),
                 list(transform = 'ast'), list(transform = 'none')))
    expect_silent(plot(do.call(maaslin2, c(list(x, ~ trt, pm), a)), type = 'forest'))
  expect_identical(ecodive:::da_plot_title(r, 'forest'), 'Forest plot of MaAsLin 2')
  expect_error(plot(r, 'nope'), '`covariate`')
  expect_error(plot(r, type = 'effect'))
  expect_error(plot(r, type = 'forest', conf_level = 1), 'conf_level')
  grDevices::dev.off()


  # -----------------------------------------------------------------------
  # Edge cases and argument checks.
  # -----------------------------------------------------------------------

  # One kept feature.
  r <- maaslin2(x[, c(1, 6)], ~ trt, pm, min_prevalence = 0.5, transform = 'none')
  expect_identical(sum(is.na(r$flag)), 2L)

  # n <= design columns; NA in data; a random intercept's checks.
  i4 <- c(1, 13, 25, 2)
  expect_error(maaslin2(x[i4, ], ~ trt + age, pm[i4, ], min_prevalence = 0), 'more samples than design columns')
  pn <- pm; pn$age[3] <- NA
  expect_error(maaslin2(x, ~ trt + age, pn), "Missing values \\(NA\\) in `data` column: 'age'")
  tb <- ref$tables$mixed
  px <- tb$meta
  expect_error(maaslin2(tb$x, ~ grp + (1 | zz), px), "Not found in `data`: 'zz'")
  pn <- px; pn$id[2] <- NA
  expect_error(maaslin2(tb$x, ~ grp + (1 | id), pn), "Missing values \\(NA\\) in `data` column 'id'")
  pn <- px; pn$id <- 'a'
  expect_error(maaslin2(tb$x, ~ grp + (1 | id), pn), 'at least two values')
  pn <- px; pn$id <- seq_len(nrow(px))
  expect_error(maaslin2(tb$x, ~ grp + (1 | id), pn), 'fewer values than there are samples')
  pn <- px; pn$age2 <- 2 * pn$age
  expect_error(suppressWarnings(maaslin2(tb$x, ~ grp + age + age2 + (1 | id), pn)), 'full rank')
  expect_error(maaslin2(tb$x, ~ grp + (1 | id) + (1 | grp), px), 'one random intercept')
  expect_error(maaslin2(tb$x, ~ 1, px), 'at least one term besides the intercept')

  xx <- tb$x
  expect_error(maaslin2(xx, groups = px$grp, norm = 'tss'), "`norm` must be 'percent', 'clr', 'css', 'tmm', or 'none'.")


  # CSS and TMM (item 76's size factors, over the kept features).
  tb <- ref$tables$css_p
  np <- ref$norms$css_p
  xk <- tb$x[, np$kept]
  sk <- css_size_factors_stat(xk, cpus = 1)
  expect_identical(attr(sk, 'quantile'), np$css_p_slow)  # above the 0.5 floor
  expect_true(np$css_p_slow > 0.5)
  expect_true(maxrel(attr(sk, 'norm_factors'), np$css_factors) < 1e-12)
  expect_true(maxrel(xk / sk, np$css) < 1e-12)
  expect_true(maxrel(normalize(xk, 'css'), np$css) < 1e-12)  # cumNormStatFast(): same p here
  tf <- attr(size_factors(ref$tables$css$x, 'tmm'), 'norm_factors')
  expect_true(maxrel(tf, ref$norms$tmm_factors) < 1e-12)
  for (nm in c('css_p', 'tmm_p')) {
    r1 <- run(nm, cpus = 1L)
    expect_identical(run(nm, cpus = 4L), r1, info = nm)
    expect_identical(attr(r1, 'norm'), ref$cases[[nm]]$norm, info = nm)
  }
  tb <- ref$tables$css_p
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(
      maaslin2(Matrix::Matrix(tb$x, sparse = TRUE), ~ grp + age, tb$meta, norm = 'tmm'),
      maaslin2(tb$x, ~ grp + age, tb$meta, norm = 'tmm') )

  # A sample with no counts in the kept features; CSS's tiny values.
  xe <- tb$x
  xe[3, ] <- 0
  for (nm in c('css', 'tmm')) {
    expect_error(maaslin2(xe, ~ grp, tb$meta, norm = nm),
                 "Sample 's03' has no counts in the features kept by the filters", info = nm)
    expect_error(maaslin2(unname(xe), groups = tb$meta$grp, norm = nm),
                 'Sample 3 has no counts', info = nm)
  }
  xt <- tb$x * 1e-20
  expect_error(maaslin2(xt, ~ grp, tb$meta, norm = 'css'), "Sample 's01''s values are too small for CSS")
  expect_true(is.data.frame(maaslin2(xt, ~ grp, tb$meta, norm = 'tmm')))
  xx <- ref$tables$mixed$x
  expect_error(maaslin2(xx, groups = px$grp, transform = 'sqrt'), "`transform` must be 'log', 'logit', 'ast', or 'none'.")
  expect_error(maaslin2(xx, groups = px$grp, transform = NA), '`transform` must be')
  expect_error(maaslin2(xx, groups = px$grp, analysis_method = 'NEGBIN'), "linear model \\('lm'\\) only")
  expect_error(maaslin2(xx, groups = px$grp, analysis_method = 'glm'), "`analysis_method` must be 'lm'.")
  expect_identical(attr(maaslin2(xx, groups = px$grp, analysis_method = 'LM'), 'analysis_method'), 'lm')
  expect_error(maaslin2(xx, groups = px$grp, norm = 'clr', transform = 'ast'), "can only be used with `norm = 'percent'`")
  expect_error(maaslin2(xx, groups = px$grp, norm = 'clr'), "use `transform = 'none'`")
  expect_error(maaslin2(xx, groups = px$grp, norm = 'none', transform = 'logit'), 'needs proportions')
  expect_error(maaslin2(xx, groups = px$grp, norm = 'none', transform = 'ast'), 'AST transform is only valid')
  xn <- xx - 1
  expect_error(maaslin2(xn, groups = px$grp), "must not contain negative values.")
  expect_error(maaslin2(xn, groups = px$grp, norm = 'none'), "except with norm = 'none'")
  expect_silent(maaslin2(xn, groups = px$grp, norm = 'none', transform = 'none', min_abundance = -2))
  for (a in c('min_abundance', 'min_variance')) {
    expect_error(do.call(maaslin2, stats::setNames(list(xx, px$grp, NA), c('counts', 'groups', a))), 'single finite number')
    expect_error(do.call(maaslin2, stats::setNames(list(xx, px$grp, 1:2), c('counts', 'groups', a))), 'single finite number')
  }
  expect_error(maaslin2(xx, groups = px$grp, min_prevalence = 1.5), '`min_prevalence` must be')
  expect_error(maaslin2(xx, groups = px$grp, min_prevalence = NA), '`min_prevalence` must be')
  expect_error(maaslin2(xx, groups = px$grp, standardize = NA), '`standardize` must be TRUE or FALSE')
  expect_error(maaslin2(xx, groups = px$grp, alpha = 2), '`alpha`')
  expect_error(maaslin2(xx, groups = px$grp, p_adjust = 'nope'))
  expect_error(maaslin2(xx), '`formula` or `groups` is required')

#})
