#test_that("alpha_test", {

  # alpha_test(), list_alpha_tests(), match_alpha_test(); alpha_wilcoxon(),
  # alpha_ttest(), alpha_kruskal(), alpha_lm() and alpha_cor() against base
  # R's tests, metric by metric; Dunn's tests against dunn.test, FSA and
  # scikit-posthocs, the pairwise Kruskal-Wallis tests and correlations
  # against q2-diversity's calls (SciPy, statsmodels), and the mixed models
  # against lmerTest and emmeans (fixtures from data-raw/expected/
  # alpha_test.r and .py); input types, threading, edge cases and argument
  # checks.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)

  ref <- readRDS(file.path('expected', 'alpha_test.rds'))

  set.seed(48)
  n <- 40L
  g <- rep(c('a', 'b', 'c'), c(14, 13, 13))
  x <- cbind(
    shannon  = rnorm(n, 3) + 0.6 * (g == 'b'),
    observed = rpois(n, 30) + 6L * (g == 'c'),
    pielou   = runif(n) )
  rownames(x) <- sprintf('S%02d', seq_len(n))
  meta <- data.frame(
    row.names = rownames(x),
    g   = g,
    age = round(runif(n, 20, 70)),
    sex = rep(c('f', 'm'), 20),
    stringsAsFactors = FALSE )



  #--------------------------------------------------------
  # The registry, matching, and the wrapper.
  #--------------------------------------------------------

  df <- list_alpha_tests()
  expect_identical(names(df), c('name', 'id', 'design', 'groups'))
  expect_identical(df$id, c('alpha_wilcoxon', 'alpha_kruskal', 'alpha_ttest', 'alpha_lm', 'alpha_cor'))
  expect_identical(list_alpha_tests('id', groups = 'numeric'), c('alpha_lm', 'alpha_cor'))
  expect_identical(names(list_alpha_tests('func')), df$id)
  expect_identical(list_alpha_tests('name', 'id')[['alpha_kruskal']], 'Kruskal-Wallis Test')
  expect_identical(rownames(list_alpha_tests(nm = 'id')), df$id)
  expect_identical(match_alpha_test('alpha_lm')$params[1:4], c('x', 'formula', 'data', 'groups'))
  expect_error(list_alpha_tests(groups = 'zzz'), 'Invalid')

  for (a in c('Mann-Whitney', 'wilcox', 'Wilcoxon', 'rank sum')) expect_identical(match_alpha_test(a)$id, 'alpha_wilcoxon', info = a)
  for (a in c('Kruskal-Wallis', 'KW', 'Dunn', 'kruskal')) expect_identical(match_alpha_test(a)$id, 'alpha_kruskal', info = a)
  for (a in c('t-test', 'Welch', 'student t test')) expect_identical(match_alpha_test(a)$id, 'alpha_ttest', info = a)
  for (a in c('lm', 'ANOVA', 'lmer', 'mixed model', 'emmeans', 'OLS', 'Linear Model')) expect_identical(match_alpha_test(a)$id, 'alpha_lm', info = a)
  for (a in c('Spearman', 'Pearson', 'correlation', 'cor')) expect_identical(match_alpha_test(a)$id, 'alpha_cor', info = a)
  expect_error(match_alpha_test('zzz'), 'does not match')
  expect_error(match_alpha_test('---'), 'alphabetic')
  expect_error(match_alpha_test(1), 'character')
  expect_error(match_alpha_test(NA_character_), 'NA')
  expect_error(match_alpha_test(c('a', 'b')), 'length 1')

  # Shared names with DA_TESTS (the user's decision); no others with any
  # registry. Each wrapper finds its own, and sends the others' on.
  shared <- intersect(names(exact_names('ALPHA_TESTS')), names(exact_names('DA_TESTS')))
  expect_identical(sort(shared), sort(c(
    'wilcoxonranksumtest', 'wilcoxon', 'wilcox', 'wilcoxontest', 'mannwhitney', 'mannwhitneyu',
    'ranksum', 'welchttest', 'ttest', 'welch', 'studentttest', 'linearmodel', 'lm', 'linearregression', 'ols' )))
  for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS'))
    expect_identical(intersect(names(exact_names('ALPHA_TESTS')), names(exact_names(reg))), character(0), info = reg)
  expect_identical(match_da_test('wilcoxon')$id, 'da_wilcoxon')
  expect_identical(match_da_test('lm')$id, 'da_lm')
  expect_error(match_da_test('kruskal'), 'alpha_test')
  expect_error(match_da_test('spearman'), 'alpha_test')
  expect_error(match_dist_test('kruskal'), 'alpha_test')
  expect_error(match_dist_test('wilcoxon'), 'da_test.*alpha_test')
  expect_error(match_dist_test('t-test'), 'use da_test')
  expect_error(match_alpha_test('permanova'), 'dist_test')
  expect_error(match_alpha_test('ancombc'), 'da_test')
  expect_error(match_alpha_test('pcoa'), 'dist_ord')
  expect_error(match_alpha_test('pca'), 'count_ord')
  expect_error(match_alpha_test('shannon'), 'alpha_div')
  expect_identical(ecodive:::alpha_method_name('alpha_cor'), 'Correlation Test')
  expect_identical(ecodive:::alpha_method_name('zzz'), 'zzz')

  # alpha_test() gives the test's own result, attributes and labels
  # included.
  calls <- list(
    alpha_wilcoxon = quote(alpha_wilcoxon(x, 'g', meta, pairwise = TRUE, cpus = 1)),
    alpha_kruskal  = quote(alpha_kruskal(x, 'g', meta, pairwise = TRUE, cpus = 1)),
    alpha_ttest    = quote(alpha_ttest(x, 'g', meta, contrast = c('b', 'a'), cpus = 1)),
    alpha_lm       = quote(alpha_lm(x, ~ g + age, meta, groups = 'g', pairwise = TRUE, cpus = 1)),
    alpha_cor      = quote(alpha_cor(x, 'age', meta, method = 'pearson', cpus = 1)) )
  wrapped <- list(
    alpha_wilcoxon = quote(alpha_test(x, 'alpha_wilcoxon', 'g', meta, pairwise = TRUE, cpus = 1)),
    alpha_kruskal  = quote(alpha_test(x, 'alpha_kruskal', 'g', meta, pairwise = TRUE, cpus = 1)),
    alpha_ttest    = quote(alpha_test(x, 'alpha_ttest', data = meta, formula = ~ g, contrast = c('b', 'a'), cpus = 1)),
    alpha_lm       = quote(alpha_test(x, 'alpha_lm', 'g', meta, ~ g + age, pairwise = TRUE, cpus = 1)),
    alpha_cor      = quote(alpha_test(x, 'pearson', 'age', meta, method = 'pearson', cpus = 1)) )
  for (id in names(calls))
    expect_identical(eval(wrapped[[id]]), eval(calls[[id]]), info = id)
  sh <- x[, 'shannon']
  expect_identical(alpha_test(sh, 'kruskal', 'g', meta, cpus = 1), alpha_kruskal(sh, 'g', meta, cpus = 1))
  expect_identical(alpha_test(sh, 'kruskal', 'g', meta, cpus = 1)$metric, 'sh')
  expect_identical(alpha_kruskal(x[, 1], 'g', meta, cpus = 1)$metric, 'x')
  expect_identical(alpha_test(sh, 'lm', data = meta, formula = '~ g', cpus = 1), alpha_lm(sh, '~ g', meta, cpus = 1))
  expect_identical(alpha_lm(x, 'g + age', meta, cpus = 1)$p_value, alpha_lm(x, ~ g + age, meta, cpus = 1)$p_value)
  expect_identical(alpha_test(x, 'kruskal', 'g', as.matrix(meta), cpus = 1), alpha_kruskal(x, 'g', meta, cpus = 1))
  expect_error(alpha_test(x, 'kruskal', 'g', meta, ~ g), 'not both')
  expect_error(alpha_test(x, 'kruskal', data = meta, formula = ~ g + age), 'alpha_lm')
  expect_error(alpha_test(x, 'kruskal', 'age', meta), 'numeric values.*alpha_lm, alpha_cor')
  expect_error(alpha_test(x, 'spearman', 'g', meta), 'categorical.*alpha_wilcoxon')
  expect_error(alpha_test(x, 'kruskal'), 'groups. is required')



  #--------------------------------------------------------
  # Input: matrix = column by column; data frames; vectors;
  # non-finite values; NA groups; names; hill_standardize().
  #--------------------------------------------------------

  fga <- ~ g * age
  for (f in list(
      function (v) alpha_wilcoxon(v, 'g', meta, pairwise = TRUE, cpus = 1),
      function (v) alpha_kruskal(v, 'g', meta, pairwise = TRUE, cpus = 1),
      function (v) alpha_ttest(v, 'g', meta, contrast = c('a', NA), cpus = 1),
      function (v) alpha_lm(v, fga, meta, by = 'onedf', cpus = 1),
      function (v) alpha_cor(v, 'age', meta, cpus = 1) )) {
    whole <- f(x)
    parts <- lapply(colnames(x), function (k) {
      r <- f(x[, k, drop = FALSE])
      class(r) <- 'data.frame'
      attributes(r) <- attributes(r)[c('names', 'row.names', 'class')]
      r })
    w <- whole
    class(w) <- 'data.frame'
    attributes(w) <- attributes(w)[c('names', 'row.names', 'class')]
    by_metric <- do.call(rbind, parts)
    rownames(by_metric) <- NULL
    expect_identical(w, by_metric)
    expect_identical(f(as.data.frame(x)), whole)
  }

  # A vector is one metric, named after its variable.
  r <- alpha_kruskal(sh, meta$g, cpus = 1)
  expect_identical(r$metric, 'sh')
  expect_identical(alpha_kruskal(unname(x), meta$g, cpus = 1)$metric, c('1', '2', '3'))

  # Samples matched by name, in any order.
  i <- rev(seq_len(n))
  expect_identical(alpha_kruskal(x, 'g', meta[i, ], cpus = 1), alpha_kruskal(x, 'g', meta, cpus = 1))
  gn <- setNames(meta$g, rownames(meta))[i]
  expect_identical(alpha_kruskal(x, gn, cpus = 1)$h, alpha_kruskal(x, 'g', meta, cpus = 1)$h)
  expect_error(alpha_kruskal(x, 'g', meta[1:30, ]), '10 samples')
  expect_error(alpha_kruskal(x, 'zzz', meta), 'not one')

  # Missing values: left out of their metric, one warning per metric.
  xm <- x
  xm[3, 'shannon'] <- NA
  xm[5, 'observed'] <- Inf
  xm[6, 'observed'] <- NaN
  w <- character(0)
  r <- withCallingHandlers(alpha_kruskal(xm, 'g', meta, cpus = 1),
    warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
  expect_identical(length(w), 2L)
  expect_true(grepl('"shannon": 1 sample', w[[1]]) && grepl('"observed": 2 samples', w[[2]]))
  expect_identical(r$n, c(39L, 38L, 40L))
  k <- kruskal.test(x[-3, 'shannon'], g[-3])
  expect_true(maxrel(r$h[[1]], k$statistic) < 1e-12)

  # NA groups: left out of every metric.
  mg <- meta
  mg$g[c(2, 9)] <- NA
  expect_warning(r <- alpha_kruskal(x, 'g', mg, cpus = 1), "2 samples with a missing value \\(NA\\) in `data` column 'g' were left out")
  expect_identical(r$n, rep(38L, 3))
  expect_identical(r, quiet(alpha_kruskal(x[-c(2, 9), ], 'g', meta[-c(2, 9), ], cpus = 1)))
  expect_warning(alpha_cor(x, replace(meta$age, 1, NA), cpus = 1), '1 sample with a missing value \\(NA\\) in `groups` was')
  ma <- meta
  ma$age[4] <- NA
  expect_warning(r <- alpha_lm(x, ~ g + age, ma, cpus = 1), "`data` column 'age' was left out")
  expect_identical(r, alpha_lm(x[-4, ], ~ g + age, meta[-4, ], cpus = 1))
  ma$sex[5] <- NA
  expect_warning(alpha_lm(x, ~ g + age + sex, ma, cpus = 1), "`data` columns 'age', 'sex' were left out", fixed = TRUE)

  # Coverage-standardized and rarefied values.
  set.seed(3)
  counts <- matrix(rpois(12 * 25, 4), 12, 25, dimnames = list(sprintf('S%02d', 1:12), NULL))
  counts[7:12, 1:6] <- 0L
  hs <- hill_standardize(counts, cpus = 1)
  gg <- rep(c('u', 'v'), each = 6)
  r  <- alpha_wilcoxon(hs, gg, cpus = 1)
  expect_identical(r$metric, c('q0', 'q1', 'q2'))
  expect_identical(r, alpha_wilcoxon(unclass(hs)[, 1:3], gg, cpus = 1))
  ar <- alpha_div_rarefied(counts, 'shannon', depth = 50, times = 5, seed = 1, cpus = 1)
  expect_true(is.finite(alpha_ttest(ar, gg, cpus = 1)$t))

  expect_error(alpha_kruskal('a', 'g', meta), 'numeric vector')
  expect_error(alpha_kruskal(list(1, 2), 'g', meta), 'numeric vector')
  expect_error(alpha_kruskal(data.frame(a = letters[1:3]), 1:3), 'numeric vector')
  expect_error(alpha_kruskal(1, 1), 'two samples')
  expect_error(alpha_kruskal(matrix(0, 3, 0), 1:3), 'one metric')
  dn <- x
  rownames(dn)[2] <- rownames(dn)[1]
  expect_error(alpha_kruskal(dn, 'g', meta), 'duplicate sample names')



  #--------------------------------------------------------
  # alpha_wilcoxon() = wilcox.test(conf.int = TRUE).
  #--------------------------------------------------------

  # wilcox.test(a, b, conf.int = TRUE) as R 4.6.2 gives it, stored with the
  # samples (data-raw/expected/alpha_wilcox.r). R 4.6.0 changed it (exact
  # p-values given ties, (-Inf, Inf) when no interval reaches the level),
  # and R-devel snapshots from 2026 differ by revision; alpha_wilcoxon()
  # gives R 4.6.2's results on every R. The samples come from the fixture
  # (xw is x as the stored results saw it): R's rnorm() and runif() can
  # differ in the last bit between platforms.
  wref <- readRDS(file.path('expected', 'alpha_wilcox.rds'))
  wt <- function (a, b, conf.level = 0.95, exact = NULL) {
    a <- unname(a); b <- unname(b)
    for (e in wref$tests)
      if (identical(e$a, a) && identical(e$b, b) && identical(e$conf.level, conf.level) &&
          identical(e$exact, exact))
        return (e$result)
    stop('No stored wilcox.test() for these samples: rerun data-raw/expected/alpha_wilcox.r.')
  }
  xw <- wref$x
  expect_identical(rownames(xw), rownames(x))
  expect_true(max(abs(xw - x)) < 1e-12)
  diffs <- function (a, b) as.vector(outer(a, b, '-'))

  # ecodive's own null distribution of W without ties (no [pq]wilcox()):
  # the 4-subsets of 7 ranks by their sum, one pass for several pairs.
  wd <- ecodive:::wilcox_dist(c(4, 3, 0), c(3, 4, 5))
  W  <- colSums(utils::combn(7, 4)) - 10
  expect_equal(wd[[1]], as.vector(table(factor(W, 0:12))) / choose(7, 4), tolerance = 1e-15)
  expect_identical(wd[[2]], wd[[1]])
  expect_identical(wd[[3]], 1)
  expect_error(ecodive:::wilcox_dist(600L, 600L), 'sample sizes')

  # Exact, without ties: 5 vs 6, and every pair of groups (13-14 each).
  v  <- wref$v
  gv <- rep(c('p', 'q'), c(5, 6))
  for (cl in c(0.8, 0.95, 0.99)) {
    r <- alpha_wilcoxon(v, gv, conf_level = cl, cpus = 1)
    w <- wt(v[1:5], v[6:11], conf.level = cl)
    expect_identical(c(r$w, r$location_shift, r$ci_lower, r$ci_upper), unname(c(w$statistic, w$estimate, w$conf.int)), info = cl)
    expect_true(maxrel(r$p_value, w$p.value) < 1e-12)
  }
  expect_identical(r$auc, r$w / 30)
  expect_identical(r$median_diff, median(v[1:5]) - median(v[6:11]))
  expect_identical(c(r$n1, r$n2), c(5L, 6L))
  expect_identical(attr(r, 'contrast'), c(group1 = 'p', group2 = 'q'))
  # qwilcox() of 0: no interval reaches the level (R 4.6.0's (-Inf, Inf)).
  r <- alpha_wilcoxon(v[c(1:2, 6:8)], gv[c(1:2, 6:8)], conf_level = 0.99, cpus = 1)
  expect_identical(c(r$ci_lower, r$ci_upper), c(-Inf, Inf))
  expect_identical(r$location_shift, median(diffs(v[1:2], v[6:8])))
  expect_identical(c(r$ci_lower, r$ci_upper), wt(v[1:2], v[6:8], conf.level = 0.99)$conf.int[1:2])
  # P(W <= 0) = 1 / 20 = 0.05 itself: R 4.6.2 takes the next rank, the
  # shortest interval that reaches 0.9.
  a <- c(1.1, 2.3, 3.7); b <- c(0.4, 2.9, 5.2)
  r <- alpha_wilcoxon(c(a, b), rep(1:2, each = 3), conf_level = 0.9, cpus = 1)
  w <- wt(a, b, conf.level = 0.9)
  expect_identical(c(r$location_shift, r$ci_lower, r$ci_upper), unname(c(w$estimate, w$conf.int)))
  expect_true(all(is.finite(c(r$ci_lower, r$ci_upper))))

  r <- alpha_wilcoxon(xw, 'g', meta, pairwise = TRUE, cpus = 1)
  expect_identical(r$group1, rep(c('a', 'a', 'b'), 3))
  expect_identical(r$group2, rep(c('b', 'c', 'c'), 3))
  expect_identical(r$metric, rep(colnames(xw), each = 3))
  for (i in which(r$metric != 'observed')) {
    a <- xw[g == r$group1[i], r$metric[i]]
    b <- xw[g == r$group2[i], r$metric[i]]
    w <- wt(a, b)
    expect_identical(c(r$w[i], r$location_shift[i], r$ci_lower[i], r$ci_upper[i]), unname(c(w$statistic, w$estimate, w$conf.int)), info = i)
    expect_true(maxrel(r$p_value[i], w$p.value) < 1e-12, info = i)
  }
  for (k in colnames(xw)) {
    i <- which(r$metric == k)
    expect_identical(r$p_adjusted[i], p.adjust(r$p_value[i], 'holm'))
  }
  expect_identical(attr(r, 'p_adjust'), 'holm')
  r2 <- alpha_wilcoxon(xw, 'g', meta, pairwise = TRUE, p_adjust = 'BH', cpus = 1)
  expect_identical(r2$p_adjusted[1:3], p.adjust(r2$p_value[1:3], 'BH'))

  # Ties (observed richness): exact given the ties, as wilcox.test() from
  # R 4.6.0 on, and by enumerating the subsets.
  enum_p <- function (a, b) {
    rk <- rank(c(a, b))
    cb <- utils::combn(length(rk), length(a))
    W  <- colSums(matrix(rk[cb], nrow(cb))) - length(a) * (length(a) + 1) / 2
    w  <- sum(rank(c(a, b))[seq_along(a)]) - length(a) * (length(a) + 1) / 2
    min(1, 2 * min(mean(W <= w + 1e-9), mean(W >= w - 1e-9)))
  }
  a <- c(3, 5, 5, 7, 8, 8); b <- c(5, 6, 8, 9, 9, 10, 11)
  r <- alpha_wilcoxon(c(a, b), rep(1:2, c(6, 7)), cpus = 1)
  expect_true(maxrel(r$p_value, enum_p(a, b)) < 1e-12)
  expect_true(maxrel(r$p_value, wt(a, b)$p.value) < 1e-12)
  expect_identical(r$location_shift, median(diffs(a, b)))
  ro <- r[r$metric == 'observed', ]
  rr <- alpha_wilcoxon(xw, 'g', meta, pairwise = TRUE, cpus = 1)
  i  <- which(rr$metric == 'observed')
  for (j in i) expect_true(maxrel(rr$p_value[j], wt(xw[g == rr$group1[j], 2], xw[g == rr$group2[j], 2])$p.value) < 1e-12)

  # The normal approximation (60 vs 60; 55 vs 58 with ties; and the
  # interval with ties): wilcox.test() finds the estimate and interval with
  # uniroot(), to about 1e-4; these are the exact order statistics it
  # approximates.
  big <- wref$big
  gb  <- rep(c('p', 'q'), each = 60)
  for (cl in c(0.9, 0.95)) {
    r <- alpha_wilcoxon(big, gb, conf_level = cl, cpus = 1)
    w <- wt(big[1:60], big[61:120], conf.level = cl)
    d <- sort(diffs(big[1:60], big[61:120]))
    expect_identical(r$w, unname(w$statistic))
    expect_true(maxrel(r$p_value, w$p.value) < 1e-12)
    expect_identical(r$location_shift, median(d))
    expect_true(all(c(r$ci_lower, r$ci_upper) %in% d))
    expect_true(max(abs(c(r$location_shift, r$ci_lower, r$ci_upper) - c(w$estimate, w$conf.int))) < 1e-3, info = cl)
  }
  tb <- wref$tb
  gt <- rep(c('p', 'q'), c(55, 58))
  r  <- alpha_wilcoxon(tb, gt, cpus = 1)
  w  <- wt(tb[1:55], tb[56:113])
  expect_true(maxrel(r$p_value, w$p.value) < 1e-12)
  expect_true(max(abs(c(r$location_shift, r$ci_lower, r$ci_upper) - c(w$estimate, w$conf.int))) < 1e-3)
  # Ties, both sides under 50: the p-value exact given the ties, the
  # interval the normal approximation's (R >= 4.6 inverts the exact test
  # given the ties: (-5, 0) here, against (-5, 1)).
  a <- c(3, 5, 5, 7, 8, 8, 4); b <- c(5, 6, 8, 9, 9, 10, 11, 4)
  r <- alpha_wilcoxon(c(a, b), rep(1:2, c(7, 8)), cpus = 1)
  expect_true(maxrel(r$p_value, wt(a, b)$p.value) < 1e-12)
  w <- wt(a, b, exact = FALSE)
  expect_true(max(abs(c(r$location_shift, r$ci_lower, r$ci_upper) - c(w$estimate, w$conf.int))) < 1e-3)

  # A pooled reference; edge cases.
  r <- alpha_wilcoxon(xw, 'g', meta, contrast = c('b', NA), cpus = 1)
  expect_identical(r$group2, rep(NA_character_, 3))
  w <- wt(xw[g == 'b', 1], xw[g != 'b', 1])
  expect_identical(c(r$w[1], r$ci_lower[1]), unname(c(w$statistic, w$conf.int[1])))
  r <- alpha_wilcoxon(c(1, 1, 1, 1), c(1, 1, 2, 2), cpus = 1)
  expect_identical(c(r$p_value, r$location_shift, r$ci_lower, r$ci_upper), c(1, 0, -Inf, Inf))
  r <- alpha_wilcoxon(rep(3, 12), rep(1:2, 6), cpus = 1)
  expect_identical(c(r$p_value, r$location_shift, r$ci_lower, r$ci_upper), c(1, 0, 0, 0))
  r <- alpha_wilcoxon(c(1, 2, NA, NA), c(1, 1, 2, 2), cpus = 1)
  expect_true(is.nan(r$w) && is.nan(r$p_value) && is.nan(r$location_shift) && r$n2 == 0L)



  #--------------------------------------------------------
  # alpha_ttest() = t.test().
  #--------------------------------------------------------

  for (ve in c(FALSE, TRUE)) {
    r <- alpha_ttest(x, 'g', meta, pairwise = TRUE, var_equal = ve, conf_level = 0.9, cpus = 1)
    for (i in seq_len(nrow(r))) {
      a <- x[g == r$group1[i], r$metric[i]]
      b <- x[g == r$group2[i], r$metric[i]]
      w <- t.test(a, b, var.equal = ve, conf.level = 0.9)
      got  <- c(r$mean1[i], r$mean2[i], r$t[i], r$dof[i], r$ci_lower[i], r$ci_upper[i], r$p_value[i])
      want <- unname(c(w$estimate, w$statistic, w$parameter, w$conf.int, w$p.value))
      expect_true(maxrel(got, want) < 1e-12, info = paste(ve, i))
      sp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2))
      expect_true(maxrel(r$cohen_d[i], (mean(a) - mean(b)) / sp) < 1e-12)
    }
    expect_identical(attr(r, 'var_equal'), ve)
  }
  expect_identical(attr(r, 'conf_level'), 0.9)

  # A group of one sample: Welch is NaN, with a warning; Student isn't.
  g1 <- c('a', rep('b', 5))
  expect_warning(r <- alpha_ttest(1:6 + 0, g1, cpus = 1), 'single sample')
  expect_true(is.nan(r$t) && is.nan(r$p_value) && is.nan(r$ci_lower))
  r <- alpha_ttest(c(1, 3, 2, 5, 4, 6), g1, var_equal = TRUE, cpus = 1)
  w <- t.test(1, c(3, 2, 5, 4, 6), var.equal = TRUE)
  expect_true(maxrel(r$p_value, w$p.value) < 1e-12)
  r <- alpha_ttest(rep(2, 6), rep(1:2, 3), cpus = 1)
  expect_true(is.nan(r$t) && is.nan(r$p_value))



  #--------------------------------------------------------
  # alpha_kruskal() = kruskal.test(); Dunn; q2's pairs.
  #--------------------------------------------------------

  r <- alpha_kruskal(x, 'g', meta, cpus = 1)
  for (j in 1:3) {
    k <- kruskal.test(x[, j], g)
    expect_true(maxrel(c(r$h[j], r$dof[j], r$p_value[j]), unname(c(k$statistic, k$parameter, k$p.value))) < 1e-12, info = j)
  }
  expect_identical(r$epsilon_squared, r$h * (r$n + 1) / (r$n^2 - 1))
  expect_identical(r$n_groups, rep(3L, 3))
  expect_null(attr(r, 'pairwise'))
  expect_error(alpha_kruskal(x, 'g', meta, posthoc = 'kruskal'), 'only used with')
  expect_error(alpha_kruskal(x, 'g', meta, p_adjust = 'BH'), 'only used with')
  expect_error(alpha_kruskal(x, 'g', meta, pairwise = TRUE, posthoc = 'zzz'), 'posthoc')

  gx <- ref$groups$x
  gm <- ref$groups$meta
  r  <- quiet(alpha_kruskal(gx, 'group', gm, pairwise = TRUE, cpus = 1))
  for (j in 1:3) {
    ok <- !is.na(gx[, j])
    k  <- kruskal.test(gx[ok, j], gm$group[ok])
    expect_true(maxrel(r$h[j], k$statistic) < 1e-12)
  }
  pw <- attr(r, 'pairwise')
  expect_identical(names(pw), c(
    'metric', 'group1', 'group2', 'n1', 'n2', 'mean_rank1', 'mean_rank2', 'z', 'p_value', 'p_adjusted' ))
  expect_true(maxrel(pw$z, ref$dunn$z_fsa) < 1e-12)
  expect_true(maxrel(pw$z, ref$dunn$z_dunntest) < 1e-12)
  expect_true(maxrel(pw$p_value, ref$dunn$p_fsa) < 1e-12)
  expect_true(maxrel(pw$p_value, ref$dunn$p_dunntest) < 1e-12)
  expect_true(maxrel(pw$p_value, ref$py_dunn$p) < 1e-12)
  expect_identical(attr(r, 'posthoc'), 'dunn')

  kw <- ref$py_kw
  expect_true(maxrel(r$h, kw$h[kw$group1 == '']) < 1e-12)
  expect_true(maxrel(r$p_value, kw$p[kw$group1 == '']) < 1e-12)
  r  <- quiet(alpha_kruskal(gx, 'group', gm, pairwise = TRUE, posthoc = 'kruskal', p_adjust = 'BH', cpus = 1))
  pw <- attr(r, 'pairwise')
  kp <- kw[kw$group1 != '', ]
  expect_identical(c(pw$group1, pw$group2), c(kp$group1, kp$group2))
  expect_true(maxrel(pw$h, kp$h) < 1e-12)
  expect_true(maxrel(pw$p_value, kp$p) < 1e-12)
  expect_true(maxrel(pw$p_adjusted, kp$p_bh) < 1e-12)
  for (i in seq_len(nrow(pw))) {
    ok <- !is.na(gx[, pw$metric[i]]) & gm$group %in% c(pw$group1[i], pw$group2[i])
    k  <- kruskal.test(gx[ok, pw$metric[i]], gm$group[ok])
    expect_true(maxrel(pw$h[i], k$statistic) < 1e-12)
  }

  # A group without values for a metric is left out of it.
  xg <- x
  xg[g == 'c', 'pielou'] <- NA
  r  <- quiet(alpha_kruskal(xg, 'g', meta, pairwise = TRUE, cpus = 1))
  expect_identical(r$n_groups, c(3L, 3L, 2L))
  k  <- kruskal.test(x[g != 'c', 3], g[g != 'c'])
  expect_true(maxrel(c(r$h[3], r$p_value[3]), unname(c(k$statistic, k$p.value))) < 1e-12)
  pw <- attr(r, 'pairwise')
  expect_true(all(is.nan(pw$z[pw$metric == 'pielou' & pw$group2 == 'c'])))
  r <- alpha_kruskal(rep(1, 6), rep(1:3, 2), cpus = 1)
  expect_true(is.nan(r$h) && is.nan(r$p_value))



  #--------------------------------------------------------
  # alpha_lm() = lm(), anova(), drop1(), summary(), confint().
  #--------------------------------------------------------

  for (fm in list(~ g, ~ g + age, ~ g * age, ~ age + sex + g)) {
    for (j in 1:3) {
      y   <- x[, j]
      fit <- lm(update(fm, y ~ .), meta)
      k   <- colnames(x)[j]
      info <- paste(deparse(fm), k)

      r <- alpha_lm(x, fm, meta, cpus = 1)
      a <- anova(fit)
      rr <- r[r$metric == k, ]
      expect_identical(rr$term, rownames(a), info = info)
      expect_true(maxrel(rr$df, a$Df) < 1e-12, info = info)
      expect_true(maxrel(rr$sum_sq, a[['Sum Sq']]) < 1e-10, info = info)
      expect_true(maxrel(rr$f, a[['F value']]) < 1e-10, info = info)
      expect_true(maxrel(rr$p_value, a[['Pr(>F)']]) < 1e-10, info = info)

      r  <- alpha_lm(x, fm, meta, by = 'margin', cpus = 1)
      d  <- drop1(fit, test = 'F')[-1, ]
      rr <- r[r$metric == k, ]
      expect_identical(rr$term, rownames(d), info = info)
      expect_true(maxrel(c(rr$df, rr$sum_sq, rr$f, rr$p_value), c(d$Df, d[['Sum of Sq']], d[['F value']], d[['Pr(>F)']])) < 1e-10, info = info)

      s  <- summary(fit)
      r  <- alpha_lm(x, fm, meta, by = 'overall', cpus = 1)
      rr <- r[r$metric == k, ]
      expect_true(maxrel(c(rr$f, rr$df, rr$den_df), unname(s$fstatistic)) < 1e-10, info = info)
      expect_true(maxrel(rr$p_value, pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)) < 1e-10)
      expect_true(maxrel(attr(r, 'r_squared')[[k]], s$r.squared) < 1e-12)
      expect_true(maxrel(attr(r, 'adj_r_squared')[[k]], s$adj.r.squared) < 1e-12)

      r  <- alpha_lm(x, fm, meta, by = 'onedf', conf_level = 0.9, cpus = 1)
      rr <- r[r$metric == k, ]
      co <- s$coefficients
      ci <- confint(fit, level = 0.9)
      expect_identical(rr$covariate, rownames(co), info = info)
      expect_true(maxrel(as.matrix(rr[, c('estimate', 'se', 't', 'p_value')]), co) < 1e-10, info = info)
      expect_true(maxrel(cbind(rr$ci_lower, rr$ci_upper), ci) < 1e-10, info = info)
      expect_identical(rr$dof, rep(as.double(fit$df.residual), nrow(rr)))
    }
  }
  r  <- alpha_lm(x, groups = 'g', data = meta, cpus = 1)
  r2 <- alpha_lm(x, ~ g, meta, cpus = 1)
  expect_identical(deparse(attr(r, 'formula')), '~g')
  expect_identical(attr(r, 'groups'), 'g')
  expect_null(attr(r2, 'groups'))
  expect_identical(as.data.frame(unclass(r)), as.data.frame(unclass(r2)))
  expect_identical(attr(r, 'by'), 'terms')
  expect_identical(alpha_lm(x, groups = meta$g, cpus = 1)$f, r$f)

  # Pairs: contrasts of the one model (emmeans' pairs()).
  r  <- alpha_lm(x, ~ g + age, meta, groups = 'g', pairwise = TRUE, conf_level = 0.9, cpus = 1)
  pw <- attr(r, 'pairwise')
  expect_identical(names(pw), c(
    'metric', 'group1', 'group2', 'estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper', 'p_value', 'p_adjusted' ))
  for (j in 1:3) {
    y   <- x[, j]
    fit <- lm(y ~ g + age, meta)
    b   <- coef(fit); V <- vcov(fit)
    L   <- rbind(c(0, -1, 0, 0), c(0, 0, -1, 0), c(0, 1, -1, 0))
    est <- drop(L %*% b)
    se  <- sqrt(diag(L %*% V %*% t(L)))
    p   <- pw[pw$metric == colnames(x)[j], ]
    expect_true(maxrel(c(p$estimate, p$se), c(est, se)) < 1e-10)
    expect_true(maxrel(p$p_value, 2 * pt(-abs(est / se), fit$df.residual)) < 1e-10)
    expect_true(maxrel(p$ci_lower, est + se * qt(0.05, fit$df.residual)) < 1e-10)
    expect_identical(p$p_adjusted, p.adjust(p$p_value, 'holm'))
  }
  expect_error(alpha_lm(x, ~ g * age, meta, groups = 'g', pairwise = TRUE), 'interaction')
  # Without an intercept (a column per group): the same contrasts.
  expect_equal(attr(alpha_lm(x, ~ 0 + g + age, meta, groups = 'g', pairwise = TRUE, conf_level = 0.9, cpus = 1), 'pairwise'), pw)
  expect_error(alpha_lm(x, ~ g + age, meta, groups = 'age', pairwise = TRUE), 'numeric')
  expect_error(alpha_lm(x, ~ g + age, meta, pairwise = TRUE), 'needs `groups`')
  expect_error(alpha_lm(x, ~ g, meta, by = 'zzz'), "`by` must be")
  expect_error(alpha_lm(x, ~ g, meta, p_adjust = 'BH'), 'only used with')
  expect_error(alpha_lm(x, data = meta), 'is required')
  expect_error(alpha_lm(x, ~ g, meta, groups = meta$g), 'term of interest')
  expect_error(alpha_lm(x, ~ zzz, meta), 'Not found')

  # A rank-deficient design: aliased coefficients are NaN, as lm()'s NA.
  md <- meta
  md$age2 <- md$age * 2
  expect_warning(r <- alpha_lm(x, ~ g + age + age2, md, by = 'onedf', cpus = 1), 'rank deficient')
  expect_true(all(is.nan(r$estimate[r$covariate == 'age2'])))
  fit <- lm(x[, 1] ~ g + age + age2, md)
  expect_true(maxrel(r$estimate[1:4], coef(fit)[1:4]) < 1e-10)
  r <- quiet(alpha_lm(x, ~ g + age + age2, md, cpus = 1))
  a <- anova(fit)
  expect_true(maxrel(r$f[r$metric == 'shannon' & r$term %in% rownames(a)], a[['F value']][rownames(a) %in% r$term]) < 1e-10)



  #--------------------------------------------------------
  # Mixed models: lmerTest and emmeans (fixtures). lme4
  # stops short of the optimum, so about 1e-6.
  #--------------------------------------------------------

  rx <- ref$rm$x
  rm <- ref$rm$meta
  for (f in c('add', 'int')) {
    fm <- if (f == 'add') ~ trt + time + (1 | subject) else ~ trt * time + (1 | subject)
    w  <- character(0)
    r1 <- withCallingHandlers(alpha_lm(rx, fm, rm, by = 'onedf', cpus = 1),
      warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
    expect_identical(w, 'Metric "m3": 1 sample with a missing or non-finite value (NA, NaN, or Inf) was left out of its test.')
    r2 <- quiet(alpha_lm(rx, fm, rm, cpus = 1))
    expect_identical(attr(r2, 'by'), 'margin')
    expect_identical(attr(r1, 'random'), 'subject')
    expect_identical(attr(r1, 'formula'), if (f == 'add') ~trt + time + (1 | subject) else ~trt * time + (1 | subject))
    for (k in colnames(rx)) {
      e  <- ref$lmm[[paste(f, k, sep = '_')]]
      a  <- r1[r1$metric == k, ]
      info <- paste(f, k)
      th <- attr(r1, 'random_sd')[[k]] / attr(r1, 'resid_sd')[[k]]
      expect_true(abs(th - e$theta) < 1e-5, info = info)
      expect_true(maxrel(attr(r1, 'resid_sd')[[k]], e$sigma) < 1e-6, info = info)
      expect_identical(a$covariate, e$coef$covariate)
      for (col in c('estimate', 'se', 'dof', 't'))
        expect_true(maxrel(a[[col]], e$coef[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(a$p_value, e$coef$p_value) < 1e-5, info = info)
      b <- r2[r2$metric == k, ]
      d <- e$drop1
      expect_identical(b$term, d$term)
      for (col in c('df', 'den_df', 'f', 'sum_sq', 'mean_sq'))
        expect_true(maxrel(b[[col]], d[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(b$p_value, d$p_value) < 1e-5, info = info)
      if (f == 'add') {
        r3 <- quiet(alpha_lm(rx, fm, rm, groups = 'trt', pairwise = TRUE, conf_level = 0.9, cpus = 1))
        p  <- attr(r3, 'pairwise')
        p  <- p[p$metric == k, ]
        expect_identical(paste(p$group1, '-', p$group2), e$pairs$contrast)
        for (col in c('estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper'))
          expect_true(maxrel(p[[col]], e$pairs[[col]], floor = 1) < 1e-6, info = paste(info, col))
        expect_true(maxrel(p$p_value, e$pairs$p_value) < 1e-5, info = info)
      }
    }
  }
  # m2's fit is singular: the linear model's results.
  expect_identical(ref$lmm$add_m2$theta, 0)
  r  <- quiet(alpha_lm(rx[, 'm2', drop = FALSE], ~ trt + time + (1 | subject), rm, by = 'onedf', cpus = 1))
  fit <- lm(m2 ~ trt + time, cbind(rm, m2 = rx[, 'm2']))
  expect_identical(attr(r, 'random_sd')[[1]], 0)
  expect_true(maxrel(cbind(r$estimate, r$se, r$p_value), summary(fit)$coefficients[, c(1, 2, 4)]) < 1e-10)
  expect_true(maxrel(r$dof, rep(fit$df.residual, 4)) < 1e-8)

  # Fai & Cornelius' rule where contrasts have 2 or fewer df: lmerTest's 2,
  # or the common df when they're equal.
  for (k in names(ref$fc)) {
    e <- ref$fc[[k]]
    d <- e$data
    r <- quiet(alpha_lm(d$y, ~ g + (1 | subj), d, cpus = 1))
    expect_true(maxrel(c(r$f, r$den_df), c(e$f, e$den_df)) < 1e-5, info = k)
    expect_true(maxrel(r$p_value, e$p_value) < 1e-5, info = k)
  }
  expect_identical(quiet(alpha_lm(ref$fc$unequal$data$y, ~ g + (1 | subj), ref$fc$unequal$data, cpus = 1))$den_df, 2)

  expect_error(alpha_lm(rx, ~ trt + (1 | subject), rm, by = 'terms'), "isn't available for mixed")
  expect_error(alpha_lm(rx, ~ trt + (1 | subject), rm, by = 'overall'), "isn't available for mixed")
  expect_error(alpha_lm(rx, ~ trt + (1 | zzz), rm), 'Not found')
  expect_error(alpha_lm(rx, ~ trt + (1 | id), cbind(rm, id = seq_len(nrow(rm)))), 'fewer values')
  expect_error(alpha_lm(rx, ~ trt + (time | subject), rm), 'one random intercept')
  cf <- data.frame(s = rep(c('p', 'q', 'r'), each = 4), g = rep(c('a', 'b', 'c'), each = 4))
  expect_error(alpha_lm(rnorm(12), ~ g + (1 | s), cf), 'confounded')
  r <- quiet(alpha_lm(rx, ~ trt + time + (1 | subject), rm, groups = 'trt', pairwise = TRUE, cpus = 1))
  expect_identical(nrow(attr(r, 'pairwise')), 9L)



  #--------------------------------------------------------
  # alpha_cor() = cor.test(exact = FALSE); SciPy's.
  #--------------------------------------------------------

  for (mt in c('spearman', 'pearson')) {
    r <- alpha_cor(x, 'age', meta, method = mt, conf_level = 0.9, cpus = 1)
    for (j in 1:3) {
      k <- suppressWarnings(cor.test(x[, j], meta$age, method = mt, exact = FALSE, conf.level = 0.9))
      expect_true(maxrel(c(r$estimate[j], r$statistic[j], r$p_value[j]), unname(c(k$estimate, k$statistic, k$p.value))) < 1e-12, info = paste(mt, j))
      if (mt == 'pearson') expect_true(maxrel(c(r$ci_lower[j], r$ci_upper[j], r$dof[j]), unname(c(k$conf.int, k$parameter))) < 1e-12)
    }
    expect_identical(attr(r, 'correlation'), mt)
    r  <- quiet(alpha_cor(ref$groups$x, 'age', ref$groups$meta, method = mt, cpus = 1))
    pc <- ref$py_cor[ref$py_cor$method == mt, ]
    expect_true(maxrel(r$estimate, pc$r) < 1e-12)
    expect_true(maxrel(r$p_value, pc$p) < 1e-12)
  }
  r <- alpha_cor(c(1, 2, 3, 4), c(4, 3, 2, 1), cpus = 1)
  expect_identical(c(r$estimate, r$p_value), c(-1, 0))
  r <- alpha_cor(c(1, 2, 3), c(1, 1, 1), cpus = 1)
  expect_true(is.nan(r$estimate) && is.nan(r$p_value))
  r <- alpha_cor(c(1, 2, NA, 4), 1:4, method = 'pearson', cpus = 1)
  expect_true(r$n == 3L && is.nan(r$ci_lower))
  expect_error(alpha_cor(x, 'g', meta), 'must be numeric')
  expect_error(alpha_cor(x, 'age', meta, method = 'kendall'), 'spearman')
  expect_error(alpha_cor(x, c(1:39, Inf)), 'infinite')



  #--------------------------------------------------------
  # Argument checks shared by the group tests.
  #--------------------------------------------------------

  expect_error(alpha_wilcoxon(x, 'g', meta), '3 groups.*alpha_kruskal')
  expect_error(alpha_wilcoxon(x, 'g', meta, contrast = c('a', 'b'), pairwise = TRUE), 'not both')
  expect_error(alpha_wilcoxon(x, 'g', meta, contrast = c('a', 'zzz')), 'not one of the groups')
  expect_error(alpha_wilcoxon(x, 'g', meta, p_adjust = 'BH'), 'only used with')
  expect_error(alpha_wilcoxon(x, 'g', meta, pairwise = TRUE, p_adjust = 'zzz'), 'p_adjust')
  expect_error(alpha_wilcoxon(x, 'g', meta, pairwise = NA), 'TRUE or FALSE')
  expect_error(alpha_ttest(x, 'g', meta, pairwise = TRUE, var_equal = 'no'), 'TRUE or FALSE')
  expect_error(alpha_wilcoxon(x, 'g', meta, pairwise = TRUE, conf_level = 1), 'conf_level')
  expect_error(alpha_wilcoxon(x, rep('a', 40)), 'two different values')
  expect_error(alpha_wilcoxon(x), 'groups. is required')
  expect_error(alpha_wilcoxon(x, matrix(1, 40, 2)), 'one value per sample')
  expect_error(alpha_kruskal(x, 'g', meta, cpus = 0), 'cpus')



  #--------------------------------------------------------
  # Results are identical for any number of threads.
  #--------------------------------------------------------

  set.seed(7)
  nb <- 300L
  xb <- matrix(rnorm(nb * 140), nb, 140, dimnames = list(NULL, paste0('m', 1:140)))
  xb[, 1:20] <- round(xb[, 1:20] * 3)
  xb[sample(length(xb), 200)] <- NA
  mb <- data.frame(
    g = rep(c('a', 'b', 'c'), 100),
    s = rep(sprintf('p%02d', 1:60), each = 5),
    t = rnorm(nb),
    stringsAsFactors = FALSE )
  f1 <- ~ g * t
  f2 <- ~ g + t + (1 | s)
  runs <- function (cpus) quiet(list(
    alpha_wilcoxon(xb, 'g', mb, pairwise = TRUE, cpus = cpus),
    alpha_ttest(xb, 'g', mb, pairwise = TRUE, cpus = cpus),
    alpha_kruskal(xb, 'g', mb, pairwise = TRUE, cpus = cpus),
    alpha_kruskal(xb, 'g', mb, pairwise = TRUE, posthoc = 'kruskal', cpus = cpus),
    alpha_lm(xb, f1, mb, by = 'onedf', cpus = cpus),
    alpha_lm(xb, f2, mb, groups = 'g', pairwise = TRUE, cpus = cpus),
    alpha_cor(xb, 't', mb, cpus = cpus) ))
  one <- runs(1L)
  expect_identical(runs(2L), one)
  expect_identical(runs(4L), one)



  #--------------------------------------------------------
  # Printing and plots.
  #--------------------------------------------------------

  r <- alpha_kruskal(x, 'g', meta, pairwise = TRUE, cpus = 1)
  out <- capture.output(print(r))
  expect_true(any(grepl('Kruskal-Wallis Test', out)))
  expect_true(any(grepl("Dunn's tests \\(p-values adjusted by Holm's method\\)", out)))
  expect_true(any(grepl('Linear Mixed Model: coefficients', capture.output(print(r1)))))
  expect_true(any(grepl('Linear Model: sequential F-tests', capture.output(print(alpha_lm(x, ~ g, meta, cpus = 1))))))
  expect_true(any(grepl("Spearman's rank correlation", capture.output(print(alpha_cor(x, 'age', meta, cpus = 1))))))
  expect_identical(ecodive:::alpha_print_label(alpha_ttest(x, 'g', meta, contrast = c('a', 'b'), var_equal = TRUE, cpus = 1)), "Student's t-test")
  expect_identical(withVisible(print(r))$visible, FALSE)

  drawn <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
  grDevices::pdf(NULL)
  expect_true(drawn(r))
  expect_true(drawn(r, metric = 'observed', type = 'forest'))
  expect_true(drawn(r, metric = 3))
  expect_true(drawn(alpha_wilcoxon(x, 'g', meta, contrast = c('a', 'c'), cpus = 1)))
  expect_true(drawn(alpha_wilcoxon(x, 'g', meta, contrast = c('a', NA), cpus = 1), type = 'forest'))
  expect_true(drawn(alpha_ttest(x, 'g', meta, pairwise = TRUE, cpus = 1), main = 'Mine'))
  expect_true(drawn(alpha_lm(x, ~ g + age, meta, groups = 'g', pairwise = TRUE, cpus = 1)))
  expect_true(drawn(alpha_lm(x, ~ age, meta, cpus = 1)))
  expect_true(drawn(alpha_cor(x, 'age', meta, cpus = 1)))
  expect_error(plot(r, metric = 'zzz'), '`metric` must be')
  expect_error(plot(r, type = 'scatter'), '`type` must be')
  expect_error(plot(alpha_kruskal(x, 'g', meta, cpus = 1), type = 'forest'), '`type` must be')
  r0 <- r
  attr(r0, 'values') <- NULL
  expect_error(plot(r0), 'no `values` attribute')
  grDevices::dev.off()
  expect_identical(ecodive:::alpha_print_label_short(r), 'Kruskal-Wallis Test')
  expect_identical(ecodive:::alpha_metric_name('shannon'), 'Shannon Diversity Index')
  expect_identical(ecodive:::alpha_metric_name('q1'), 'q1')



  #--------------------------------------------------------
  # More inputs and errors.
  #--------------------------------------------------------

  expect_identical(names(list_alpha_tests('list')), df$id)
  expect_identical(list_alpha_tests('list')[['alpha_lm']], match_alpha_test('alpha_lm'))
  expect_error(match_alpha_test('alpha'), 'matches multiple options')

  # `groups` is required by every wrapper but alpha_lm().
  expect_error(alpha_wilcoxon(x), '`groups` is required')
  expect_error(alpha_ttest(x), '`groups` is required')
  expect_error(alpha_cor(x), '`groups` is required')
  expect_error(alpha_kruskal(x), '`groups` is required')
  expect_error(alpha_kruskal(matrix('a', 3, 1), 1:3), 'numeric vector')

  # Sample names with NA are ignored; `data` as a vector, a matrix, or not
  # a table; a factor's NA level is a group.
  xu <- x; rownames(xu) <- NULL
  k0 <- alpha_kruskal(xu, meta$g, cpus = 1)
  xn <- x; rownames(xn)[1] <- NA
  expect_identical(alpha_kruskal(xn, meta$g, cpus = 1), k0)
  expect_identical(alpha_kruskal(as.data.frame(xu), meta$g, cpus = 1), k0)
  expect_identical(alpha_kruskal(x, 'group', stats::setNames(meta$g, rownames(x)), cpus = 1)$p_value,
                   k0$p_value)
  expect_identical(alpha_kruskal(x, 'g', as.matrix(meta), cpus = 1)$p_value, k0$p_value)
  expect_error(alpha_kruskal(x, 'g', list(g = meta$g)), '`data` must be a data.frame, matrix, vector, or factor')
  expect_identical(alpha_kruskal(x, factor(meta$g), cpus = 1)$p_value, k0$p_value)
  gna <- addNA(factor(replace(meta$g, meta$g == 'c', NA)))
  expect_identical(alpha_kruskal(x, gna, cpus = 1)$p_value, k0$p_value)
  expect_identical(levels(attr(alpha_kruskal(x, gna, cpus = 1), 'values')$group),
                   c('a', 'b', 'NA'))

  # alpha_lm()'s `groups` as values, with or without `data`; its errors.
  l0 <- alpha_lm(x, ~ g, meta, cpus = 1)
  expect_identical(alpha_lm(x, groups = meta$g, cpus = 1)$p_value, l0$p_value)
  expect_identical(alpha_lm(x, data = meta['age'], groups = meta$g, cpus = 1)$p_value, l0$p_value)
  expect_error(alpha_lm(x, groups = list(meta$g)), '`groups` must be the name of a column of `data`')
  expect_error(alpha_lm(x, data = data.frame(group = 1:40), groups = meta$g), 'already has a column named "group"')
  expect_error(alpha_lm(x, ~ g), '`data` is required')
  expect_error(alpha_lm(x, ~ 1, meta, by = 'margin'), '`formula` has no terms to test')
  # by = 'margin' for a model without an intercept: the term is all.
  r0 <- alpha_lm(x, ~ 0 + age, meta, by = 'margin', cpus = 1)
  expect_true(all(r0$df == 1))
  expect_equal(r0$sum_sq, unname(colSums(x^2) - colSums(stats::lm.fit(cbind(meta$age), x)$residuals^2)),
               tolerance = 1e-10)

  # Mixed models: a random intercept of one value, a design not of full
  # rank, and a metric that can't be fitted.
  rm1 <- cbind(rm, one = 'x', t2 = 2 * rm$time)
  expect_error(alpha_lm(rx, ~ trt + (1 | one), rm1), 'must have at least two values')
  expect_error(suppressWarnings(alpha_lm(rx, ~ trt + time + t2 + (1 | subject), rm1)), 'design of full rank')
  bad <- cbind(rx, few = NA, few2 = NA)
  bad[1:3, 'few'] <- 1:3
  bad[1:3, 'few2'] <- 3:1
  w <- character(0)
  r <- withCallingHandlers(alpha_lm(bad, ~ trt + time + (1 | subject), rm, cpus = 1),
    warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
  expect_true(any(grepl("could not be fitted to metrics 'few', 'few2'", w, fixed = TRUE)))
  expect_true(all(is.nan(r$p_value[r$metric %in% c('few', 'few2')])))
  # Fai & Cornelius' df when a contrast's Satterthwaite df can't be found.
  expect_identical(ecodive:::lmm_ftest(diag(2), c(1, 1), diag(2), matrix(0, 2, 2), c(0, 0, 0), 1),
                   c(1, NaN))

  # print() without the method; Pearson's correlation.
  r0 <- k0; attr(r0, 'method') <- NULL
  expect_null(ecodive:::alpha_print_label(r0))
  expect_true(any(grepl("Pearson's correlation",
                        capture.output(print(alpha_cor(x, 'age', meta, method = 'pearson', cpus = 1))))))

  # The other pairwise headers; the other `by` labels.
  out <- capture.output(print(alpha_kruskal(x, 'g', meta, pairwise = TRUE, posthoc = 'kruskal', p_adjust = 'none', cpus = 1)))
  expect_true(any(grepl('Kruskal-Wallis tests of each pair (p-values not adjusted)', out, fixed = TRUE)))
  out <- capture.output(print(alpha_lm(x, ~ g + age, meta, groups = 'g', pairwise = TRUE, cpus = 1)))
  expect_true(any(grepl("Pairwise contrasts (p-values adjusted by Holm's method)", out, fixed = TRUE)))
  expect_identical(ecodive:::alpha_print_label(alpha_lm(x, ~ g, meta, by = 'margin', cpus = 1)),
                   'Linear Model: F-tests of each term (marginal)')
  r0 <- l0; attr(r0, 'by') <- 'zzz'
  expect_identical(ecodive:::alpha_print_label(r0), 'Linear Model: zzz')

#})
