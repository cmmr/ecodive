#test_that("batch_combat_seq", {

  # batch_combat_seq(): against sva's ComBat_seq() (Artistic-2.0) and the
  # edgeR outputs that its clean-room parts reproduce, stored by
  # data-raw/expected/batch_combat_seq.r; invariants; threads and table
  # classes; arguments; printing and plotting.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  fx <- readRDS(file.path('expected', 'batch_combat_seq.rds'))

  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }
  rel_diff <- function (a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  }

  dat <- data.frame(g = factor(fx$group), g2 = factor(fx$group2), x = fx$x)
  fms <- list(null = NULL, group = ~ g, covar = ~ g + x, deficient = ~ g2, shrink = NULL, shrink_d = ~ g)

  # Designs without covariates are one-way (each batch fitted on its own):
  # edgeR converges there to 1e-10. With covariates edgeR's Levenberg fits
  # stop at its tolerance (ecodive's run to convergence), so the
  # estimates agree to about 1e-4, and a count may differ by one where a
  # probability lies on a quantile's boundary.
  oneway <- c(null = TRUE, group = FALSE, covar = FALSE, deficient = FALSE, shrink = TRUE, shrink_d = FALSE)


  #--------------------------------------------------
  # The corrected counts and the estimates.
  #--------------------------------------------------
  for (nm in names(fx$cases)) {
    cs  <- fx$cases[[nm]]
    r   <- fx$results[[nm]]
    k   <- r$keep
    res <- batch_combat_seq(
      fx$counts, fx$batch, fms[[nm]], dat, shrink = isTRUE(cs$shrink),
      shrink_disp = isTRUE(cs$shrink.disp), cpus = 1L )
    d   <- ecodive:::batch_combat_seq_details(fx$counts, fx$batch, fms[[nm]], dat)

    n_diff <- sum(plain(res) != t(r$adjusted))
    if (oneway[[nm]]) expect_identical(n_diff, 0L, info = nm)
    else              expect_true(n_diff <= 2L, info = nm)
    expect_identical(unname(which(attr(res, 'adjusted'))), as.integer(k), info = nm)
    expect_identical(plain(res)[, -k], fx$counts[, -k], info = nm)
    expect_true(all(plain(res) == round(plain(res))), info = nm)

    tol <- if (oneway[[nm]]) 1e-9 else 3e-4
    expect_true(rel_diff(d$common, r$disp_common) < tol, info = nm)
    expect_true(rel_diff(d$delta_hat[k, ], r$phi_hat) < tol, info = nm)
    expect_true(max(abs(d$gamma_hat[k, ] - r$gamma_hat)) < tol / 3, info = nm)
    expect_true(rel_diff(t(d$mu_hat)[k, ], r$mu_hat) < tol, info = nm)

    be <- attr(res, 'batch_effects')
    gs <- matrix(be$gamma_star, ncol = 3L)[k, ]
    ps <- matrix(be$delta_star, ncol = 3L)[k, ]
    expect_true(max(abs(gs - r$gamma_star)) < tol / 3, info = nm)
    expect_true(rel_diff(ps, r$phi_star) < tol, info = nm)
    expect_true(all(is.na(matrix(be$gamma_hat, ncol = 3L)[-k, ])), info = nm)
    expect_equal(attr(res, 'common_dispersion'), stats::setNames(d$common, c('b1', 'b2', 'b3')), info = nm)
    expect_true(rel_diff(attr(res, 'dispersion')[k], rowMeans(r$phi_star)) < tol, info = nm)
  }

  # edgeR's glmFit(prior.count = 1e-4) with a dispersion per observation:
  # its coefficients (prior counts) and fitted values (without).
  e <- fx$edger
  k <- fx$results$group$keep
  y <- t(fx$counts)[k, ]
  g <- .Call(ecodive:::C_combat_seq_glm, y, e$design, e$phi, log(colSums(y)))
  expect_true(max(abs(g[[1]] - e$coefficients)) < 2e-4)
  expect_true(rel_diff(g[[2]], e$fitted) < 2e-4)

  # The common and genewise dispersions of batch b1 (with `~ g`).
  d <- ecodive:::batch_combat_seq_details(fx$counts, fx$batch, ~ g, dat)
  expect_true(rel_diff(d$common[[1]], e$common) < 1e-9)
  expect_true(rel_diff(d$delta_hat[k, 1], e$tagwise) < 1e-9)


  #--------------------------------------------------
  # Threads, table classes and orientation.
  #--------------------------------------------------
  x  <- fx$counts
  r1 <- batch_combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(batch_combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, cpus = cpus), r1)
  r2 <- batch_combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, n_shrink_features = 20, seed = 3L, cpus = 1L)
  expect_identical(batch_combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, n_shrink_features = 20, seed = 3L, cpus = 4L), r2)
  expect_false(identical(plain(r2), plain(r1)) && identical(attr(r2, 'batch_effects'), attr(r1, 'batch_effects')))

  r0 <- batch_combat_seq(x, fx$batch, cpus = 1L)
  expect_identical(plain(batch_combat_seq(Matrix::Matrix(x, sparse = TRUE), fx$batch, cpus = 1L)), plain(r0))
  expect_identical(plain(batch_combat_seq(slam::as.simple_triplet_matrix(x), fx$batch, cpus = 1L)), plain(r0))
  expect_identical(t(plain(batch_combat_seq(t(x), fx$batch, margin = 2L, cpus = 1L))), plain(r0))
  xi <- x; storage.mode(xi) <- 'integer'
  expect_identical(batch_combat_seq(xi, fx$batch, cpus = 1L), r0)

  # Zeros stay zero; counts of 1 are kept.
  expect_true(all(plain(r0)[x <= 1] == x[x <= 1]))

  # Permuting the samples permutes the result.
  o <- c(26:1)
  expect_identical(plain(batch_combat_seq(x[o, ], fx$batch[o], cpus = 1L)), plain(r0)[o, ])

  # The wrapper.
  expect_identical(batch_correct(x, 'combat_seq', fx$batch, ~ g, dat, cpus = 1L),
                   batch_combat_seq(x, fx$batch, ~ g, dat, cpus = 1L))
  expect_identical(batch_correct(x, 'ComBat-seq', 'b', data = data.frame(b = fx$batch), cpus = 1L), r0)


  #--------------------------------------------------
  # Shrinkage on the log scale: a large batch, where
  # sva's products of densities underflow to 0, still
  # shrinks.
  #--------------------------------------------------
  set.seed(7)
  big <- matrix(stats::rnbinom(300 * 12, mu = rep(stats::rgamma(12, 2, 0.02), each = 300), size = 3), 300, 12)
  bb  <- rep(c('u', 'v'), each = 150)
  big[bb == 'v', 1:4] <- big[bb == 'v', 1:4] * 2
  s1 <- batch_combat_seq(big, bb, shrink = TRUE, cpus = 1L)
  s0 <- batch_combat_seq(big, bb, cpus = 1L)
  e1 <- attr(s1, 'batch_effects')
  expect_true(all(is.finite(e1$gamma_star)) && any(e1$gamma_star != e1$gamma_hat))
  expect_identical(attr(s0, 'batch_effects')$gamma_star, attr(s0, 'batch_effects')$gamma_hat)


  #--------------------------------------------------
  # Printing and plotting.
  #--------------------------------------------------
  out <- utils::capture.output(print(r0))
  expect_true(any(grepl('Batch-corrected (ComBat-seq)', out, fixed = TRUE)))
  grDevices::pdf(NULL)
  expect_silent(plot(r0))
  expect_silent(plot(r1, type = 'means'))
  grDevices::dev.off()


  #--------------------------------------------------
  # Arguments and errors.
  #--------------------------------------------------
  expect_error(batch_combat_seq(x + 0.5, fx$batch), '`counts` must be whole numbers')
  expect_error(batch_combat_seq(x), '`batch` is required')
  expect_error(batch_combat_seq(x, fx$batch, shrink = NA), '`shrink` must be TRUE or FALSE')
  expect_error(batch_combat_seq(x, fx$batch, shrink_disp = 1), '`shrink_disp` must be TRUE or FALSE')
  expect_error(batch_combat_seq(x, fx$batch, seed = 1.5), '`seed` must be an integer')
  expect_error(batch_combat_seq(x, fx$batch, n_shrink_features = 0), '`n_shrink_features` must be NULL')
  expect_error(batch_combat_seq(x, fx$batch, n_shrink_features = 'a'), '`n_shrink_features` must be NULL')
  expect_error(batch_combat_seq(x, fx$batch, shrink = TRUE, n_shrink_features = 1000),
               '`n_shrink_features` must be less than the number of features adjusted \\(57\\)')
  expect_error(batch_combat_seq(x, c(rep('a', 25), 'b')), 'Each batch needs at least 2 samples')
  expect_error(batch_combat_seq(x, rep('a', 26)), 'at least two batches')
  expect_error(batch_combat_seq(x, fx$batch, ~ b, data.frame(b = fx$batch)), 'Covariates and batch are confounded')

  # No feature with counts in every batch.
  z <- matrix(0, 6, 3); z[1:3, 1] <- 5; z[4:6, 2] <- 5
  expect_error(batch_combat_seq(z, rep(c('a', 'b'), each = 3)), 'No feature has a count above 0 in every batch')

  # A batch without a feature of 5 or more counts.
  z <- matrix(c(1, 0, 2, 1, 10, 12, 9, 11, 0, 1, 1, 0, 8, 9, 13, 10), 8, 2)
  expect_error(batch_combat_seq(z, rep(c('a', 'b'), each = 4)), "Batch 'a' has no feature with 5 or more counts")

#})
