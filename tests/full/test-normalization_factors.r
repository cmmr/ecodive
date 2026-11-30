#test_that("normalization factors", {

  # size_factors() and the norms 'css', 'tmm', 'rle', 'rle_poscounts' and
  # 'gmpr'. Fixtures: data-raw/expected/normalization_factors.r
  # (metagenomeSeq 1.43.0, edgeR 4.0.16, DESeq2 1.42.1, GUniFrac 1.9, and
  # PyDESeq2 0.7.0). The fixture tables have features in rows, as the
  # references; ecodive gets them transposed (samples in rows).

  fx <- readRDS(file.path('expected', 'normalization_factors.rds'))

  # Equal within `tol`, relative (absolute for zeros).
  same <- function (a, b, tol = 1e-12) {
    a <- as.vector(a); b <- as.vector(b)
    length(a) == length(b) && !anyNA(a) && !anyNA(b) &&
      isTRUE(all(abs(a - b) <= tol * abs(b) + (b == 0) * tol))
  }
  gm1 <- function (v) v / exp(mean(log(v)))



  # The references, every fixture table. ====

  for (tab in names(fx$tables)) {
    x   <- fx$tables[[tab]]
    tx  <- t(x)
    ref <- fx$ref[[tab]]
    inf <- function (what) paste(tab, what)

    # CSS (cumNormStatFast()): the percentile exactly. metagenomeSeq's
    # factors for values below about 1e-15 are negative: an error here.
    if (!is.null(ref[["css_p"]]) && any(ref[["css_nf"]] <= 0))
      expect_error(size_factors(tx, 'css'), 'too small for CSS', info = inf('css'))
    else if (!is.null(ref[["css_p"]])) {
      s <- size_factors(tx, 'css', cpus = 1)
      expect_identical(attr(s, 'quantile'), unname(ref[["css_p"]]), info = inf('css p'))
      expect_true(same(attr(s, 'norm_factors'), ref[["css_nf"]]), info = inf('css nf'))
      expect_true(same(s, ref[["css_nf"]] / 1000), info = inf('css sf'))
      expect_true(same(normalize(tx, 'css', cpus = 1), t(ref[["css_table"]])), info = inf('css table'))
    }

    # CSS with cumNormStat()'s percentile (maaslin2()'s hook).
    if (!is.null(ref[["css_stat_p"]]) && all(ref[["css_stat_nf"]] > 0)) {
      s <- css_size_factors_stat(tx, cpus = 1)
      expect_identical(attr(s, 'quantile'), unname(ref[["css_stat_p"]]), info = inf('css stat p'))
      expect_true(same(attr(s, 'norm_factors'), ref[["css_stat_nf"]]), info = inf('css stat nf'))
    }

    # TMM
    s <- size_factors(tx, 'tmm', cpus = 1)
    expect_true(same(attr(s, 'norm_factors'), ref[["tmm_f"]]), info = inf('tmm f'))
    expect_true(same(s * 1e6, colSums(x) * ref[["tmm_f"]]), info = inf('tmm libsize'))
    # colSums() sums in long double, as size_factors() does; R built without
    # one (R-hub's nold) can differ in the last bit on fractional counts.
    if (isTRUE(capabilities('long.double')))
      expect_identical(unname(attr(s, 'lib_size')), as.vector(colSums(x)) + 0, info = inf('tmm N'))
    else
      expect_equal(unname(attr(s, 'lib_size')), as.vector(colSums(x)), tolerance = 1e-15, info = inf('tmm N'))
    expect_true(same(normalize(tx, 'tmm', cpus = 1), t(ref[["tmm_cpm"]])), info = inf('tmm cpm'))

    # RLE
    if (!is.null(ref[["rle"]])) {
      expect_true(same(size_factors(tx, 'rle', cpus = 1), ref[["rle"]]), info = inf('rle'))
      if (!is.null(ref[["rle_table"]])) {
        expect_true(same(ref[["rle_dds"]], ref[["rle"]]), info = inf('rle dds'))
        expect_true(same(normalize(tx, 'rle', cpus = 1), t(ref[["rle_table"]])), info = inf('rle table'))
      }
    }
    else if (all(colSums(x) > 0))
      expect_error(size_factors(tx, 'rle'), 'No feature is non-zero in every sample', info = inf('rle'))

    # RLE, poscounts: as estimateSizeFactors(dds); the matrix function
    # doesn't scale to a geometric mean of 1.
    if (!is.null(ref[["rle_pos"]])) {
      expect_true(same(size_factors(tx, 'rle_poscounts', cpus = 1), ref[["rle_pos"]]), info = inf('pos'))
      expect_true(same(normalize(tx, 'rle_poscounts', cpus = 1), t(ref[["rle_pos_table"]])), info = inf('pos table'))
    }
    if (!is.null(ref[["rle_pos_matrix"]]) && all(colSums(x) > 0))
      expect_true(
        same(size_factors(tx, 'rle_poscounts', cpus = 1), gm1(ref[["rle_pos_matrix"]])),
        info = inf('pos matrix') )

    # GMPR: GMPR() gives NA for a sample with no qualifying pair (ecodive:
    # an error) and for a factor of exactly 1 (ecodive: 1).
    if (!is.null(ref[["gmpr"]])) {
      g <- ref[["gmpr"]]
      s <- tryCatch(size_factors(tx, 'gmpr', cpus = 1), error = function (e) e)
      if (inherits(s, 'error')) {
        expect_true(grepl('shares fewer than 4 features', conditionMessage(s)), info = inf('gmpr'))
        expect_true(anyNA(g), info = inf('gmpr'))
      }
      else {
        ok <- !is.na(g)
        expect_true(same(s[ok], g[ok]), info = inf('gmpr'))
        expect_true(all(s[!ok] == 1), info = inf('gmpr NA'))
        expect_true(same(normalize(tx, 'gmpr', cpus = 1), tx / s), info = inf('gmpr table'))
      }
    }
  }

  # PyDESeq2 (MIT), a permissive cross-check.
  for (tab in names(fx$pydeseq2)) {
    tx <- t(fx$tables[[tab]])
    py <- fx$pydeseq2[[tab]]
    if (!anyNA(py$ratio))
      expect_true(same(size_factors(tx, 'rle', cpus = 1), py$ratio, 1e-10), info = tab)
    expect_true(same(size_factors(tx, 'rle_poscounts', cpus = 1), py$poscounts, 1e-10), info = tab)
  }

  # The crafted cases' outcomes.
  s <- size_factors(t(fx$tables$identical), 'css', cpus = 1)
  expect_identical(attr(s, 'quantile'), 0.5)   # metagenomeSeq fails
  expect_null(fx$ref[["identical"]]$css_p)
  expect_identical(unname(attr(size_factors(t(fx$tables$identical), 'tmm'), 'norm_factors')), rep(1, 4))
  expect_identical(unname(attr(size_factors(t(fx$tables$trim_none), 'tmm'), 'norm_factors')), c(1, 1))
  expect_error(size_factors(t(fx$tables$one_nz), 'css'), "Sample 1 has only one non-zero value; cannot perform CSS")
  expect_error(size_factors(t(fx$tables$isolated), 'gmpr'), "Sample 4 shares fewer than 4 features")
  expect_identical(attr(size_factors(t(fx$tables$sparse_uq), 'tmm'), 'reference'), 1L)



  # The result. ====

  set.seed(3)
  x <- matrix(rpois(24 * 30, 6) * rbinom(24 * 30, 1, 0.7), 24, 30,
              dimnames = list(paste0('S', 1:24), paste0('F', 1:30)))
  x[, 1:3] <- x[, 1:3] + 1L   # features positive everywhere (RLE)
  meta <- data.frame(row.names = rownames(x), grp = rep(c('a', 'b', 'c'), 8),
                     v = seq(0, 1, length.out = 24), w = sin(1:24))
  norms <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')

  s <- size_factors(x, 'tmm')
  expect_identical(names(attributes(s)), c('names', 'norm', 'norm_factors', 'lib_size', 'reference'))
  expect_identical(names(s), rownames(x))
  expect_identical(attr(s, 'norm'), 'tmm')
  expect_identical(names(attributes(size_factors(x, 'css'))), c('names', 'norm', 'norm_factors', 'quantile'))
  expect_identical(names(attributes(size_factors(x, 'gmpr'))), c('names', 'norm'))
  expect_identical(attr(size_factors(x, 'TMM'), 'norm'), 'tmm')
  expect_null(names(size_factors(unname(x), 'rle')))

  # Logical and sparse tables.
  lg <- x > 2
  expect_identical(size_factors(lg, 'tmm'), size_factors(lg * 1, 'tmm'))
  expect_identical(css_size_factors_stat(lg), css_size_factors_stat(lg * 1))
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(css_size_factors_stat(Matrix::Matrix(x, sparse = TRUE)), css_size_factors_stat(x))
  if (requireNamespace('slam', quietly = TRUE)) {
    expect_identical(size_factors(slam::as.simple_triplet_matrix(x), 'gmpr'), size_factors(x, 'gmpr'))
    expect_identical(css_size_factors_stat(slam::as.simple_triplet_matrix(x)), css_size_factors_stat(x))
  }

  # 'percent' and 'none'.
  expect_identical(as.vector(size_factors(x, 'percent')), as.vector(rowSums(x)) + 0)
  expect_identical(as.vector(size_factors(x, 'none')), rep(1, 24))
  expect_identical(normalize(x, 'percent'), x / size_factors(x, 'percent'))

  # normalize() is dividing by the factors, for every class and margin.
  for (nm in norms) {
    sf <- size_factors(x, nm, cpus = 1)
    z  <- normalize(x, nm, cpus = 1)
    expect_identical(z, x / sf, info = nm)
    expect_identical(normalize(t(x), nm, margin = 2, cpus = 1), t(x / sf), info = nm)
    expect_identical(size_factors(t(x), nm, margin = 2), sf, info = nm)
    if (requireNamespace('Matrix', quietly = TRUE)) {
      sp <- Matrix::Matrix(x, sparse = TRUE)
      zs <- normalize(sp, nm, cpus = 1)
      expect_true(inherits(zs, 'dgCMatrix'), info = nm)
      expect_identical(as.matrix(zs), z, info = nm)
      expect_identical(size_factors(sp, nm), sf, info = nm)
      expect_identical(as.matrix(normalize(methods::as(sp, 'TsparseMatrix'), nm)), z, info = nm)
      expect_true(inherits(normalize(Matrix::Matrix(x, sparse = FALSE), nm), 'dgeMatrix'), info = nm)
    }
    if (requireNamespace('slam', quietly = TRUE)) {
      st <- normalize(slam::as.simple_triplet_matrix(x), nm, cpus = 1)
      expect_true(inherits(st, 'simple_triplet_matrix'), info = nm)
      expect_identical(as.matrix(st), z, info = nm)
    }
  }

  # The same for any number of threads (run_parallel() threads from 100
  # tasks: 150 samples).
  set.seed(4)
  big <- matrix(rpois(150 * 120, 4) * rbinom(150 * 120, 1, 0.5), 150, 120)
  big[, 1:2] <- big[, 1:2] + 1L
  for (nm in norms) {
    s1 <- size_factors(big, nm, cpus = 1)
    z1 <- normalize(big, nm, cpus = 1)
    for (cp in c(2L, 4L)) {
      expect_identical(size_factors(big, nm, cpus = cp), s1, info = nm)
      expect_identical(normalize(big, nm, cpus = cp), z1, info = nm)
    }
  }
  s1 <- css_size_factors_stat(big, cpus = 1)
  expect_identical(css_size_factors_stat(big, cpus = 4), s1)
  expect_identical(attr(s1, 'quantile'), attr(size_factors(big, 'css'), 'quantile'))



  # Through every function with `norm`. ====

  for (nm in norms) {
    xn <- normalize(x, nm)
    expect_equal(bray(x, norm = nm), bray(xn), info = nm)
    expect_equal(euclidean(x, norm = nm, pairs = 1:5), euclidean(xn, pairs = 1:5), info = nm)
    expect_equal(no_display(pca(x, norm = nm, n_axes = 2)), no_display(pca(xn, n_axes = 2)),
                 check.attributes = FALSE, info = nm)
    expect_identical(attr(pca(x, norm = nm, n_axes = 2), 'norm'), nm)
    expect_equal(no_display(rda(x, data = meta, formula = ~ v, norm = nm)), no_display(rda(xn, data = meta, formula = ~ v)),
                 check.attributes = FALSE, info = nm)
    x12 <- x[, 1:12]
    n12 <- normalize(x12, nm)
    expect_equal(no_display(lda(x12, 'grp', meta, norm = nm)), no_display(lda(n12, 'grp', meta)),
                 check.attributes = FALSE, info = nm)
    expect_equal(no_display(plsda(x, 'grp', meta, norm = nm)), no_display(plsda(xn, 'grp', meta)),
                 check.attributes = FALSE, info = nm)
    expect_equal(no_display(oplsda(x, rep(c('a', 'b'), 12), norm = nm)),
                 no_display(oplsda(xn, rep(c('a', 'b'), 12))), check.attributes = FALSE, info = nm)
    expect_equal(simper(x, 'grp', meta, norm = nm, permutations = 0)$table,
                 simper(xn, 'grp', meta, permutations = 0)$table, info = nm)
    expect_equal(varpart(x, ~ v, ~ w, data = meta, norm = nm)$fractions,
                 varpart(xn, ~ v, ~ w, data = meta)$fractions, info = nm)
    expect_equal(bray_balanced(x, norm = nm), bray_balanced(xn), info = nm)
    expect_equal(da_wilcoxon(x, 'grp', meta, norm = nm)$p_value,
                 da_wilcoxon(xn, 'grp', meta, norm = 'none')$p_value, info = nm)
    expect_identical(attr(da_wilcoxon(x, 'grp', meta, norm = nm), 'norm'), nm)
    expect_equal(cross_assoc(x12, meta[, c('v', 'w')], norm = nm)$estimate,
                 cross_assoc(n12, meta[, c('v', 'w')], norm = 'none')$estimate, info = nm)
  }

  # envfit() and pcoa_biplot(): only the samples that match `ord` set the
  # factors, so an extra one (even with NA) changes nothing.
  ord   <- pcoa(bray(x), n_axes = 2)
  extra <- rbind(x, other = c(NA, 1:29))
  for (nm in norms) {
    r1 <- envfit(ord, counts = x, norm = nm, permutations = 9, cpus = 1)
    expect_equal(r1, envfit(ord, counts = normalize(x, nm), permutations = 9, cpus = 1), info = nm)
    expect_identical(envfit(ord, counts = extra, norm = nm, permutations = 9, cpus = 1), r1, info = nm)
    b1 <- pcoa_biplot(ord, x, norm = nm)
    expect_equal(unclass(b1), unclass(pcoa_biplot(ord, normalize(x, nm))), info = nm)
    expect_identical(pcoa_biplot(ord, extra, norm = nm), b1, info = nm)
  }
  # As for 'chisq' (whose feature totals now leave out unmatched samples).
  r1 <- envfit(ord, counts = x, norm = 'chisq', permutations = 9, cpus = 1)
  expect_identical(envfit(ord, counts = extra, norm = 'chisq', permutations = 9, cpus = 1), r1)



  # Errors. ====

  e <- x
  e[3, ] <- 0
  for (nm in norms)
    expect_error(size_factors(e, nm), "Sample 'S3' has no counts; cannot perform", info = nm)
  expect_error(normalize(e, 'tmm'), "Sample 'S3' has no counts; cannot perform TMM normalization")
  expect_error(bray(unname(e), norm = 'gmpr'), "Sample 3 has no counts; cannot perform GMPR")
  expect_identical(size_factors(e, 'percent')[[3]], 0)

  neg <- x
  neg[2, 2] <- -1
  expect_error(size_factors(neg, 'tmm'), 'negative values; cannot perform TMM normalization')
  expect_error(normalize(neg, 'rle_poscounts'), 'negative values; cannot perform RLE \\(poscounts\\)')
  expect_error(bray(neg, norm = 'css'), 'negative values; cannot perform CSS')
  expect_error(css_size_factors_stat(neg), 'negative values; cannot perform CSS')

  na <- x
  na[2, 2] <- NA
  expect_error(size_factors(na, 'tmm'), 'must not contain NA')
  expect_error(css_size_factors_stat(na), 'must not contain NA')
  expect_error(pca(na, norm = 'gmpr'), 'NA')
  expect_error(bray(na, norm = 'tmm'), "Sample 'S2' has NA, NaN, or infinite values; cannot perform TMM")

  expect_error(size_factors(x), '`norm` is required')
  expect_error(size_factors(x, 2), '`norm` must be one of')
  expect_error(size_factors(x, 'clr'), "`norm = 'clr'` is not a size-factor normalization")
  expect_error(size_factors(x, 'chisq'), 'not a size-factor normalization')
  expect_error(normalize(x, 'r'), "should be one of")      # 'rclr', 'rle', 'rle_poscounts'
  expect_identical(normalize(x, 'rle'), x / size_factors(x, 'rle'))   # exact match wins

  expect_error(random_forest(x, meta$v, norm = 'tmm'), "`norm = 'tmm'` computes each sample's size factor")
  expect_error(simper(x, 'grp', meta, norm = 'log'), 'negative values')
  expect_error(bray_balanced(x, norm = 'clr'), "such as 'none', 'percent', 'hellinger' or 'tmm'")

  # RLE needs a feature with a count in every sample.
  z <- x
  z[1, 1:3] <- 0
  expect_error(size_factors(z, 'rle'), "use norm = 'rle_poscounts' or 'gmpr'")
  expect_true(all(is.finite(size_factors(z, 'rle_poscounts'))))

  # Small tables.
  one <- x[1, , drop = FALSE]
  expect_identical(attr(size_factors(one, 'css'), 'quantile'), 0.5)
  expect_identical(unname(attr(size_factors(one, 'tmm'), 'norm_factors')), 1)
  expect_identical(as.vector(size_factors(one, 'rle')), 1)
  expect_identical(as.vector(size_factors(one, 'rle_poscounts')), 1)
  expect_error(size_factors(one, 'gmpr'), 'shares fewer than 4 features')
  two <- x[1:2, ]
  for (nm in norms) expect_identical(length(size_factors(two, nm)), 2L, info = nm)

  # CSS: values so small that the zeros' -eps outweigh them.
  tiny <- rbind(c(1e-300, 2e-300, 3e-300, rep(0, 20)), c(1, 2, 3, rep(0, 20)))
  expect_error(size_factors(tiny, 'css'), 'too small for CSS normalization')

  # A sample with one non-zero value: cumNormStat()'s rules allow it.
  o <- rbind(c(5, 0, 0, 0), c(3, 4, 9, 2), c(1, 7, 2, 8))
  expect_error(size_factors(o, 'css'), 'only one non-zero value')
  expect_true(all(is.finite(css_size_factors_stat(o))))
  expect_error(css_size_factors_stat(rbind(c(0, 0), c(1, 2))), 'Sample 1 has no counts')

#})
