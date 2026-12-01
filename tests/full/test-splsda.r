#test_that("splsda", {

  # Inputs and reference results, written by data-raw/expected/splsda.r.
  ref <- readRDS(file.path('expected', 'splsda.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...)
    splsda(counts, cs$groups, n_features = cs$keep, norm = cs$norm,
           pseudocount = cs$pseudocount, scale = cs$scale, n_axes = cs$k,
           tol = cs$tol, max_iters = cs$max_iters, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  # `x` with each column's sign matched to `y`'s.
  plain <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }
  match_signs <- function (x, y) {
    x <- plain(x)
    sweep(x, 2, sign(colSums(x * y)), '*')
  }



  # Same as mixOmics::splsda(), up to the sign of each component. ====

  for (cs in ref$cases) {

    lbl <- cs$name
    ord <- if (lbl == 'dune_unconv') suppressWarnings(fit_case(cs)) else fit_case(cs)
    k   <- cs$k
    mx  <- cs$expected

    expect_identical(dim(ord), c(nrow(cs$counts), as.integer(k)), info = lbl)
    expect_identical(colnames(ord), paste0('sPLSDA', seq_len(k)), info = lbl)

    expect_equal(match_signs(ord, mx$scores), mx$scores, tolerance = 1e-10, info = lbl)
    expect_equal(match_signs(attr(ord, 'weights'), mx$weights), mx$weights, tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'), mx$prop, tolerance = 1e-10, info = lbl)
    expect_identical(attr(ord, 'n_iters'), mx$iter, info = lbl)

    # The same features, in the same order but for ties in |weight|.
    for (a in seq_len(k)) {
      sel <- attr(ord, 'selected')[[a]]
      expect_identical(sort(sel), sort(mx$selected[[a]]), info = paste(lbl, a))
      w <- abs(attr(ord, 'weights')[sel, a])
      expect_true(all(diff(w) <= 1e-12), info = paste(lbl, a))
      expect_equal(abs(attr(ord, 'weights')[mx$selected[[a]], a]), w[order(-w)], tolerance = 1e-12,
                   check.attributes = FALSE, info = paste(lbl, a))
    }
  }

  # n_features: exact counts, and ties at the threshold keep both (as
  # mixOmics does).
  ord <- fit_case(case('dune_mgmt'))
  expect_identical(lengths(attr(ord, 'selected'), use.names = FALSE), c(5L, 8L, 3L))
  expect_identical(unname(colSums(attr(ord, 'weights') != 0)), c(5, 8, 3))
  tie <- fit_case(case('dune_tie'))
  expect_identical(sort(attr(tie, 'selected')[[1]]), c('Dup', 'Poatriv'))

  # Not converged: a warning, and still mixOmics' (whose max.iter allows one
  # more iteration).
  expect_warning(fit_case(case('dune_unconv')), 'did not converge in 3 iterations')


  # All features kept: plsda()'s components.
  cs <- case('dune_all')
  sp <- fit_case(cs)
  pl <- plsda(cs$counts, cs$groups, n_axes = 3, cpus = 1)
  expect_equal(plain(sp), plain(pl), tolerance = 1e-12)
  for (a in c('weights', 'loadings', 'y_loadings', 'vip', 'eig', 'prop', 'trace', 'centroids'))
    expect_equal(attr(sp, a), attr(pl, a), tolerance = 1e-12, check.attributes = FALSE, info = a)
  expect_identical(
    splsda(cs$counts, cs$groups, n_features = 1000, n_axes = 3, tol = 1e-20, max_iters = 50, cpus = 1)[, ],
    splsda(cs$counts, cs$groups, n_features = 30, n_axes = 3, tol = 1e-20, max_iters = 50, cpus = 1)[, ] )



  # Sparse input: the same results; identical for any number of threads. ====

  cs  <- case('big_site')
  ord <- fit_case(cs)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_equal(fit_case(cs, counts = Matrix::Matrix(cs$counts, sparse = TRUE)), ord, tolerance = 1e-12)
    expect_equal(fit_case(cs, counts = methods::as(Matrix::Matrix(cs$counts, sparse = TRUE), 'TsparseMatrix')), ord, tolerance = 1e-12)
  }
  if (requireNamespace('slam', quietly = TRUE))
    expect_equal(fit_case(cs, counts = slam::as.simple_triplet_matrix(cs$counts)), ord, tolerance = 1e-12)
  expect_equal(no_display(fit_case(cs, counts = t(cs$counts), margin = 2L)), no_display(ord), tolerance = 1e-12)

  for (nm in c('big_site', 'dune_clr')) {
    cs  <- case(nm)
    one <- fit_case(cs, cpus = 1)
    for (cpus in unique(c(2L, max_cpus)))
      expect_identical(fit_case(cs, cpus = cpus), one, info = paste(nm, cpus))
  }



  # The result. ====

  cs  <- case('dune_mgmt')
  ord <- fit_case(cs)
  lev <- levels(cs$groups)

  expect_identical(class(ord), c('ecodive_splsda', 'ecodive_ord', 'matrix', 'array'))
  expect_identical(
    names(attributes(no_display(ord))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'loadings', 'weights',
      'y_loadings', 'vip', 'groups', 'centroids', 'selected', 'n_iters', 'center',
      'scale', 'norm', 'pseudocount', 'class') )
  expect_identical(attr(ord, 'method'), 'splsda')
  expect_identical(attr(ord, 'display')$title, 'Sparse Partial Least Squares Discriminant Analysis')
  expect_identical(names(attr(ord, 'selected')), colnames(ord))
  expect_identical(dimnames(attr(ord, 'weights')), list(colnames(cs$counts), colnames(ord)))
  expect_identical(dimnames(attr(ord, 'centroids')), list(lev, colnames(ord)))
  expect_equal(attr(ord, 'center'), colMeans(cs$counts))
  expect_equal(attr(ord, 'scale'), apply(cs$counts, 2, stats::sd))
  expect_identical(attr(ord, 'norm'), 'none')
  expect_equal(unname(colSums(attr(ord, 'weights')^2)), rep(1, 3), tolerance = 1e-12)
  tt <- crossprod(plain(ord))
  expect_equal(tt[upper.tri(tt)], rep(0, 3), tolerance = 1e-10)
  expect_true(all(apply(plain(ord), 2, function (v) v[which.max(abs(v))] > 0)))
  expect_equal(attr(ord, 'eig'), attr(ord, 'prop') * attr(ord, 'trace'), tolerance = 1e-12)
  expect_equal(unname(colMeans(attr(ord, 'vip')^2)), rep(1, 3), tolerance = 1e-12)
  print_out <- capture.output(print(ord))
  expect_true(any(grepl('^# A matrix: 20 samples . 3 axes$', print_out)))

  # Hellinger (no scaling): no `scale` attribute.
  o <- fit_case(case('dune_hellinger'))
  expect_null(attr(o, 'scale'))
  expect_identical(attr(o, 'norm'), 'hellinger')

  # plot(): the samples, titled by the method; the rank plot shows each
  # component's selected features, by weight.
  pdf(NULL)
  expect_silent(plot(ord))
  expect_silent(plot(ord, type = 'rank', axes = 2))
  dev.off()
  rs <- ecodive:::rank_source(ord, axes = 2)
  expect_identical(sort(rs$feature), sort(attr(ord, 'selected')[[2]]))
  expect_equal(rs$effect, unname(attr(ord, 'weights')[rs$feature, 2]))

  # Groups through `data` or count_ord(); n_axes from n_features.
  meta <- data.frame(row.names = rownames(cs$counts), mgmt = cs$groups)
  expect_identical(no_display(splsda(cs$counts, 'mgmt', meta, n_features = c(5, 8, 3), cpus = 1)), no_display(ord))
  expect_identical(
    no_display(count_ord(cs$counts, 'splsda', 'mgmt', meta, n_features = c(5, 8, 3), cpus = 1)),
    no_display(ord) )
  o <- splsda(cs$counts, cs$groups, cpus = 1)
  expect_identical(colnames(o), c('sPLSDA1', 'sPLSDA2'))
  expect_identical(lengths(attr(o, 'selected'), use.names = FALSE), c(10L, 10L))
  expect_equal(plain(splsda(cs$counts, cs$groups, n_features = 5, n_axes = 3, cpus = 1))[, 1], plain(ord)[, 1])



  # predict(): as mixOmics' predict(). ====

  pr  <- ref$predict
  fit <- splsda(cs$counts[pr$train, ], cs$groups[pr$train], n_features = pr$keep, cpus = 1)
  new <- cs$counts[-pr$train, ]
  sc  <- predict(fit, new, type = 'scores')
  expect_equal(match_signs(sc, pr$scores), pr$scores, tolerance = 1e-10)
  expect_identical(dimnames(sc), list(rownames(new), colnames(fit)))
  for (h in 1:3) {
    expect_equal(unname(predict(fit, new, n_axes = h, type = 'dummy')), pr$dummy[, , h], tolerance = 1e-10, info = h)
    expect_identical(as.character(predict(fit, new, n_axes = h)), pr$max[, h], info = h)
    expect_identical(as.character(predict(fit, new, n_axes = h, prediction = 'centroids')), pr$centroids[, h], info = h)
    expect_identical(as.character(predict(fit, new, n_axes = h, prediction = 'mahalanobis')), pr$mahalanobis[, h], info = h)
  }
  cl <- predict(fit, new)
  expect_identical(levels(cl), lev)
  expect_identical(names(cl), rownames(new))

  # The fit's own samples get their own scores back; sparse new samples and
  # reordered or extra features give the same.
  expect_equal(predict(fit, cs$counts[pr$train, ], type = 'scores'), plain(fit), tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(predict(fit, cbind(Extra = 1, new[, rev(colnames(new))]), type = 'scores'), sc, tolerance = 1e-12)
  expect_equal(predict(fit, t(new), margin = 2L, type = 'scores'), sc, tolerance = 1e-12)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_equal(predict(fit, Matrix::Matrix(new, sparse = TRUE), type = 'scores'), sc, tolerance = 1e-12)
  expect_equal(unname(predict(fit, unname(new), type = 'scores')), unname(sc), tolerance = 1e-12)
  expect_warning(o <- predict(fit, new[, -1], type = 'scores'), '1 of the fit\'s 30 features is not in `counts`')
  expect_warning(predict(fit, new[, -(1:2)], type = 'scores'), '2 of the fit\'s 30 features are not')
  expect_equal(o, predict(fit, cbind(new[, -1], Achimill = 0), type = 'scores'), tolerance = 1e-12)

  # CLR: new samples normalized on their own, as the fit's.
  cc  <- case('dune_clr')
  fit_clr <- fit_case(cc)
  expect_equal(predict(fit_clr, cc$counts, type = 'scores'), plain(fit_clr), tolerance = 1e-10, check.attributes = FALSE)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_equal(predict(fit_clr, Matrix::Matrix(cc$counts, sparse = TRUE), type = 'scores'),
                 predict(fit_clr, cc$counts, type = 'scores'), tolerance = 1e-12)

  # More samples: all three distances as mixOmics'.
  pb  <- ref$predict_big
  fb  <- splsda(pb$counts[1:60, ], pb$groups[1:60], n_features = pb$keep, n_axes = 3, cpus = 1)
  nb  <- pb$counts[61:200, ]
  for (h in 1:3) {
    expect_identical(as.character(predict(fb, nb, n_axes = h)), pb$max[, h], info = h)
    expect_identical(as.character(predict(fb, nb, n_axes = h, prediction = 'cent')), pb$centroids[, h], info = h)
    expect_identical(as.character(predict(fb, nb, n_axes = h, prediction = 'maha')), pb$mahalanobis[, h], info = h)
  }

  # Mahalanobis: an exact tie is no group (NA), as mixOmics' "a/b" label.
  ys <- ecodive:::splsda_dummy(factor(c('a', 'a', 'b', 'b')), TRUE)
  tie <- ecodive:::splsda_classify(
    matrix(c(0, 1), 2), matrix(c(-1, -1.5, 1, 1.5), 4), matrix(0, 2, 1),
    factor(c('a', 'a', 'b', 'b')), ys, 'mahalanobis' )
  expect_identical(tie, c(NA, 2L))

  # A singular within-group covariance (one sample per group): an error, as
  # in mixOmics.
  m4 <- matrix(c(1, 5, 2, 8, 3, 1, 4, 0, 2, 7, 6, 5), 4, 3, dimnames = list(LETTERS[1:4], c('x', 'y', 'z')))
  f4 <- splsda(m4, c('a', 'b', 'c', 'd'), n_features = 2, n_axes = 2, cpus = 1)
  expect_error(predict(f4, m4, prediction = 'mahalanobis'), 'within-group covariance of the scores is singular')

  # Invalid input to predict().
  expect_error(predict(fit),                                 'the new samples')
  expect_error(predict(fit, new, prediction = 'nope'),       '`prediction` must be one of')
  expect_error(predict(fit, new, prediction = NA),           '`prediction` must be one of')
  expect_error(predict(fit, new, type = 'nope'),             '`type` must be one of')
  expect_error(predict(fit, new, n_axes = 4),                'more than the fit\'s 3 components')
  expect_error(predict(fit, new, n_axes = 0),                '`n_axes` must be a whole number')
  expect_warning(predict(fit, new[, 1:5, drop = FALSE], type = 'scores'), '25 of the fit\'s 30 features are not')
  expect_error(predict(fit, unname(new[, 1:5])),             'has 5 features, but the fit has 30')
  noname <- new; colnames(noname) <- paste0('z', seq_len(ncol(noname)))
  expect_error(predict(fit, noname),                         'none of the fit\'s features')
  bad <- fit; attr(bad, 'norm') <- NULL
  expect_error(predict(bad, new),                            'must be an splsda\\(\\) result')
  bad <- fit; attr(bad, 'norm') <- 'tmm'
  expect_error(predict(bad, new),                            'depends on all the samples')
  expect_error(predict(fit_clr, cc$counts - 2),              'NA, NaN, or infinite')
  bad <- new; bad[1, 1] <- NA
  expect_error(predict(fit, bad),                            'must not contain NA')
  expect_equal(predict(fit, new > 2, type = 'scores'), predict(fit, (new > 2) + 0, type = 'scores'))
  empty <- suppressWarnings(splsda(matrix(3, 4, 2), c('a', 'b', 'a', 'b'), cpus = 1))
  expect_error(predict(empty, matrix(3, 4, 2)),              'no components')



  # splsda_tune(): leave-one-out, as mixOmics::tune.splsda(). ====

  cv <- ref$cv
  for (lo in cv$loo) {
    lbl <- paste(lo$prediction, lo$measure)
    tu  <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 3,
                       n_folds = 30, prediction = lo$prediction, measure = lo$measure, cpus = 1)
    expect_equal(matrix(tu$error$error, 3), lo$error, tolerance = 1e-12, info = lbl)
    expect_identical(unname(tu$n_features), as.integer(lo$keep), info = lbl)
    expect_equal(unname(tu$error_class), lo$error_class, tolerance = 1e-12, info = lbl)
    expect_identical(dim(tu$folds), c(30L, 1L), info = lbl)
    expect_true(all(is.na(tu$error$error_sd)), info = lbl)
    expect_identical(tu$n_axes, NA_integer_, info = lbl)
  }


  # Repeated M-fold on shared folds (the `folds` matrix), as mixOmics' own
  # fits and predictions on those folds.
  for (mf in cv$mfold) {
    lbl <- paste(mf$prediction, mf$measure)
    tu  <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 3,
                       folds = cv$folds, prediction = mf$prediction, measure = mf$measure, cpus = 1)
    expect_equal(matrix(tu$error$error, 3), mf$error, tolerance = 1e-12, info = lbl)
    expect_identical(unname(tu$n_features), as.integer(mf$keep), info = lbl)
    expect_equal(unname(tu$error_repeats), mf$error_repeats, tolerance = 1e-12, info = lbl)
    expect_identical(tu$n_axes, ecodive:::splsda_choose_axes(tu$error_repeats, 0.01), info = lbl)
    expect_identical(unname(tu$folds), cv$folds, info = lbl)
  }


  # The number of components: mixOmics' choices from its repeats' errors.
  for (nc in ref$ncomp)
    expect_identical(ecodive:::splsda_choose_axes(nc$values, 0.01), as.integer(nc$ncomp))
  expect_identical(ecodive:::splsda_choose_axes(matrix(c(.5, .5, .5, .4, .4, .4), 3), 0.01), 2L)
  expect_identical(ecodive:::splsda_choose_axes(matrix(c(.5, .5, .5, .5, .5, .5), 3), 0.01), 1L)
  expect_identical(ecodive:::splsda_choose_axes(matrix(c(.5, .6, .4, .5, .7, .4), 3), 0.01), 1L)
  expect_identical(ecodive:::splsda_choose_axes(matrix(.5, 2, 2), 0.01), NA_integer_)


  # Drawn folds: stratified, reproducible, identical for any cpus; a list
  # of grids; folds as a column of `data` or a vector.
  big <- case('big_site')
  tu1 <- splsda_tune(big$counts, big$groups, n_features = list(c(3, 10), c(2, 40, 100)),
                     n_folds = 4, n_repeats = 3, seed = 5, cpus = 1)
  expect_identical(class(tu1), 'ecodive_splsda_tune')
  expect_identical(names(tu1), c('error', 'n_features', 'n_axes', 'error_repeats', 'error_class', 'folds'))
  expect_identical(names(tu1$error), c('component', 'n_features', 'error', 'error_sd'))
  expect_identical(tu1$error$n_features, c(3L, 10L, 2L, 40L))
  expect_identical(dim(tu1$folds), c(110L, 3L))
  expect_identical(dimnames(tu1$error_class), list(levels(big$groups), c('sPLSDA1', 'sPLSDA2')))
  expect_true(tu1$n_axes %in% 1:2)
  for (r in 1:3) {
    tab <- table(big$groups, tu1$folds[, r])
    expect_true(all(apply(tab, 1, function (x) max(x) - min(x) <= 1)), info = r)
  }
  expect_identical(attr(tu1, 'method'), 'splsda_tune')
  expect_identical(attr(tu1, 'prediction'), 'max')
  expect_identical(attr(tu1, 'measure'), 'ber')
  for (cpus in unique(c(2L, max_cpus)))
    expect_identical(
      splsda_tune(big$counts, big$groups, n_features = list(c(3, 10), c(2, 40, 100)),
                  n_folds = 4, n_repeats = 3, seed = 5, cpus = cpus),
      tu1, info = cpus )
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_equal(
      splsda_tune(Matrix::Matrix(big$counts, sparse = TRUE), big$groups,
                  n_features = list(c(3, 10), c(2, 40, 100)), n_folds = 4, n_repeats = 3, seed = 5, cpus = 1),
      tu1, tolerance = 1e-12 )
  expect_false(identical(
    splsda_tune(big$counts, big$groups, n_features = 3, n_axes = 1, n_folds = 4, n_repeats = 2, seed = 6, cpus = 1)$folds,
    splsda_tune(big$counts, big$groups, n_features = 3, n_axes = 1, n_folds = 4, n_repeats = 2, seed = 5, cpus = 1)$folds ))

  meta <- data.frame(row.names = rownames(cv$counts), g = cv$groups, f = cv$folds[, 1])
  t1 <- splsda_tune(cv$counts, 'g', meta, n_features = cv$grid, n_axes = 2, folds = 'f',
                    prediction = 'mahalanobis', measure = 'overall', cpus = 1)
  t2 <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 2, folds = cv$folds[, 1],
                    prediction = 'mahalanobis', measure = 'overall', cpus = 1)
  t3 <- splsda_tune(cv$counts, cv$groups, n_features = cv$grid, n_axes = 2,
                    folds = as.data.frame(cv$folds[, 1, drop = FALSE]),
                    prediction = 'mahalanobis', measure = 'overall', cpus = 1)
  expect_identical(t1$error, t2$error)
  expect_identical(t1$error, t3$error)
  expect_identical(attr(t1, 'prediction'), 'mahalanobis')

  # The default: one component per group.
  t4 <- splsda_tune(cv$counts, cv$groups, n_features = 5, n_folds = 3, n_repeats = 1, cpus = 1)
  expect_identical(length(t4$n_features), 3L)

  # CLR, and a fold whose training samples lack a group: its samples are
  # never predicted correctly, and nothing fails.
  t5 <- splsda_tune(cv$counts, cv$groups, n_features = 5, n_axes = 1, norm = 'clr', pseudocount = 1,
                    folds = ifelse(cv$groups == 'c', 1, 2), cpus = 1)
  expect_equal(t5$error_class[['c', 1]], 1)
  t6 <- splsda_tune(cv$counts, cv$groups, n_features = 5, n_axes = 1, prediction = 'centroids',
                    folds = ifelse(cv$groups == 'c', 1, 2), cpus = 1)
  expect_equal(t6$error_class[['c', 1]], 1)
  t8 <- splsda_tune(cv$counts, cv$groups, n_features = 5, n_axes = 2, prediction = 'mahalanobis',
                    folds = ifelse(cv$groups == 'c', 1, 2), cpus = 1)
  expect_equal(unname(t8$error_class['c', ]), c(1, 1))

  # Training folds too small for the components: those predictions count as
  # errors.
  t7 <- suppressWarnings(splsda_tune(m4, c('a', 'a', 'b', 'b'), n_features = 1, n_axes = 3, folds = c(1, 2, 1, 2), cpus = 1))
  expect_identical(t7$error_class[, 3], c(a = 1, b = 1))

  # print() and plot().
  out <- capture.output(print(tu1))
  expect_true(grepl('^sPLS-DA tuning: 2 components, 4 folds, 3 repeats; balanced error rate, "max" prediction$', out[[1]]))
  expect_true(any(grepl('Number of components: [12]$', out)))
  out <- capture.output(print(t2))
  expect_true(any(grepl('not chosen', out)))
  expect_true(grepl('overall error rate', out[[1]]))
  pdf(NULL)
  expect_identical(plot(tu1), tu1)
  expect_silent(plot(t2, main = 'x'))
  expect_silent(plot(t4))
  dev.off()


  # Invalid input to splsda_tune().
  X <- cv$counts; g <- cv$groups
  expect_error(splsda_tune(X),                                     '`groups` is required')
  expect_error(splsda_tune(X, g, prediction = 'x'),                '`prediction` must be one of')
  expect_error(splsda_tune(X, g, measure = 'auc'),                 '`measure` must be one of')
  expect_error(splsda_tune(X, g, norm = 'tmm'),                    'depends on all the samples')
  expect_error(splsda_tune(X, g, alpha = 1),                       '`alpha` must be a number between 0 and 1')
  expect_error(splsda_tune(X, g, seed = 1.5),                      '`seed` must be a whole number')
  expect_error(splsda_tune(X, g, tol = 0),                         '`tol` must be a number greater than 0')
  expect_error(splsda_tune(X, g, scale = 1),                       '`scale` must be TRUE or FALSE')
  expect_error(splsda_tune(X, g, max_iters = 0),                   '`max_iters` must be a whole number of at least 1')
  expect_error(splsda_tune(X, g, n_features = list()),             '`n_features` must not be empty')
  expect_error(splsda_tune(X, g, n_features = 0),                  '`n_features` must be whole numbers')
  expect_error(splsda_tune(X, g, n_features = list(2, 3), n_axes = 3), '`n_features` has 2 grids')
  expect_error(splsda_tune(X, g, n_folds = 1),                     '`n_folds` must be a whole number of at least 2')
  expect_error(splsda_tune(X, g, n_folds = 31),                    'at most the number of samples')
  expect_error(splsda_tune(X, g, n_repeats = 0),                   '`n_repeats` must be a whole number')
  expect_error(splsda_tune(X, g, folds = matrix(1, 5, 1)),         'one row per sample')
  expect_error(splsda_tune(X, g, folds = matrix(1, 30, 0)),        'at least one column')
  expect_error(splsda_tune(X, g, folds = rep(1, 30)),              'at least two folds')
  expect_error(splsda_tune(X, g, folds = c(NA, rep(1:2, length.out = 29))), 'must not contain NAs')
  expect_error(splsda_tune(X, g, folds = c(1, rep(2, 29))),        'leaves fewer than two training samples')
  expect_error(splsda_tune(X, 'g', data.frame(g = g, f = 1)[1:2, ]), 'rows')
  expect_error(splsda_tune(X, 'g', list(g = g), folds = 'g'),      '`data` must be a data.frame')



  # Edge cases of splsda(). ====

  m <- m4

  # Two samples: one component.
  o <- splsda(m[1:2, ], c('a', 'b'), n_features = 1, n_axes = 3, cpus = 1)
  expect_identical(dim(o), c(2L, 1L))

  # More components than the table can fit: fewer, with a warning.
  dup <- cbind(x = m[, 'x'], x2 = m[, 'x'] * 2)
  expect_warning(o <- splsda(dup, c('a', 'a', 'b', 'b'), n_features = 1, n_axes = 3, cpus = 1), 'only 1 of the first 2 components')
  expect_identical(ncol(o), 1L)

  # Unnamed input: features by position.
  o <- splsda(unname(m), c('a', 'b', 'a', 'b'), n_features = 2, cpus = 1)
  expect_true(is.integer(attr(o, 'selected')[[1]]))
  expect_null(names(attr(o, 'center')))
  expect_identical(colnames(predict(o, unname(m), type = 'scores')), colnames(o))

  # Every feature constant: no components.
  expect_warning(o <- splsda(matrix(3, 4, 2), c('a', 'b', 'a', 'b'), cpus = 1), 'only 0 of the first 2')
  expect_identical(dim(o), c(4L, 0L))
  expect_identical(unname(attr(o, 'scale')), c(0, 0))

  # Constant features: never selected, weight 0.
  cs2 <- cs; cs2$counts <- cbind(cs$counts, Const = 3)
  o <- splsda(cs2$counts, cs2$groups, n_features = 31, n_axes = 2, cpus = 1)
  expect_identical(unname(attr(o, 'weights')['Const', ]), c(0, 0))
  expect_false('Const' %in% unlist(attr(o, 'selected')))



  # Invalid input to splsda(). ====

  g4 <- c('a', 'b', 'a', 'b')
  expect_error(splsda(m),                                   '`groups` is required')
  expect_error(splsda(m, rep('a', 4)),                      'at least two different values')
  expect_error(splsda(m, g4, n_features = 0),               '`n_features` must be whole numbers')
  expect_error(splsda(m, g4, n_features = 1.5),             '`n_features` must be whole numbers')
  expect_error(splsda(m, g4, n_features = 'a'),             '`n_features` must be whole numbers')
  expect_error(splsda(m, g4, n_features = 1:3, n_axes = 2), '`n_features` has 3 values')
  expect_error(splsda(m, g4, scale = NA),                   '`scale` must be TRUE or FALSE')
  expect_error(splsda(m, g4, max_iters = 0),                '`max_iters` must be a whole number')
  expect_error(splsda(m, g4, tol = -1),                     '`tol` must be a number greater than 0')
  expect_error(splsda(m, g4, tol = NA),                     '`tol` must be a number greater than 0')
  expect_error(splsda(m, g4, n_axes = 0),                   '`n_axes` must be a whole number')
  expect_error(splsda(m, g4, cpus = 0),                     'cpus')

#})
