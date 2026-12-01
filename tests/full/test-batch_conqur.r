#test_that("batch_conqur", {

  # batch_conqur() and batch_conqur_tune(): against ConQuR 2.0 (GPL-3, run
  # for its outputs only), given ConQuR's own random draws, stored by
  # data-raw/expected/batch_conqur.r; the quantile regression solvers;
  # invariants; threads and table classes; arguments; the wrapper,
  # printing and plotting.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  fx <- readRDS(file.path('expected', 'batch_conqur.rds'))

  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }
  r2 <- function (x) {
    k <- rowSums(x) > 0
    permanova(bray(x[k, ], cpus = 1L), fx$batch[k], permutations = 0, cpus = 1L)$r2[[1]]
  }

  # ConQuR's cases, through the internal hook with ConQuR's draws.
  run_case <- function (cs, draws) {
    counts <- fx$counts; margin <- 1L; cpus <- 1L
    info   <- ecodive:::batch_input()
    design <- ecodive:::batch_design(fx$batch, ~ sex + age, fx$covar, info, 1L)
    o <- ecodive:::conqur_options(
      design, cs$batch_ref, isTRUE(cs$logistic_lasso),
      if (is.null(cs$quantile_type)) 'standard' else cs$quantile_type,
      isTRUE(cs$simple_match),
      if (is.null(cs$lambda_quantile)) '2p/n' else cs$lambda_quantile,
      isTRUE(cs$interplt), 0.4999,
      if (is.null(cs$taus)) seq(0.005, 0.995, by = 0.005) else cs$taus,
      isTRUE(cs$libsize), 10L )
    ecodive:::conqur_core(info, design, o, 0L, 1L, draws = draws)$adjusted
  }

  # Count by count where ConQuR's fits are exact: simple matching is
  # identical; the regressions differ only where a quantile regression's
  # solution is not unique (any optimal vertex; quantreg's differs). The
  # lasso (quantreg's interior point stops short of the optimum), the
  # composite (cqrReg's coordinate descent, likewise) and the library-size
  # model (ConQuR compares continuous quantiles exactly) agree in
  # distribution: the batch R^2 after correction.
  share <- c(standard = 0.03, ref2 = 0.03, taus = 0.06, interp = 0.03, simple = 0,
             llasso = 0.04, lasso = 0.15, lasso_log = 0.35, composite = 0.35,
             libsize = 0.3, penalized = 0.2)
  for (nm in names(fx$cases)) {
    r   <- fx$results[[nm]]
    res <- run_case(fx$cases[[nm]], list(U = r$U, folds = r$folds))
    expect_true(mean(res != r$out) <= share[[nm]], info = nm)
    expect_true(abs(r2(res) - r2(r$out)) < 0.005, info = nm)
    expect_true(all(res == round(res)) && all(res >= 0), info = nm)
  }
  expect_identical(run_case(fx$cases$simple, NULL), fx$results$simple$out)


  #--------------------------------------------------
  # The quantile regression solver: the optimum
  # (no descent along any coordinate), the intercept-
  # only fit is a sample quantile, and the lasso's.
  #--------------------------------------------------
  obj <- function (X, y, b, t, lam = 0) { r <- y - X %*% b; sum(r * (t - (r < 0))) + sum(lam * abs(b)) }
  set.seed(1)
  X <- cbind(1, matrix(stats::rnorm(60 * 3), 60))
  y <- drop(X %*% c(2, 1, -1, 0.5)) + stats::rexp(60)
  taus <- c(0.1, 0.5, 0.9)
  for (lam in list(NULL, c(0, 1, 1, 1))) {
    B <- .Call(ecodive:::C_rq_simplex, X, y, taus, lam, TRUE)
    expect_equal(.Call(ecodive:::C_rq_simplex, X, y, taus, lam, FALSE)[, 2], B[, 2], tolerance = 1e-12)
    l <- if (is.null(lam)) 0 else lam
    for (k in seq_along(taus)) {
      o0 <- obj(X, y, B[, k], taus[[k]], l)
      for (j in 1:4) for (h in c(-1e-4, 1e-4)) {
        b <- B[, k]; b[[j]] <- b[[j]] + h
        expect_true(obj(X, y, b, taus[[k]], l) >= o0 - 1e-12)
      }
    }
  }
  B <- .Call(ecodive:::C_rq_simplex, matrix(1, 60, 1), y, taus, NULL, TRUE)
  expect_equal(as.vector(B), unname(stats::quantile(y, taus, type = 1)))

  # Ties (unjittered counts, repeated rows): degenerate vertices, where
  # rows other than the basis' fit exactly. Still optimal.
  Xt <- cbind(1, rep(c(0, 1), 15))
  yt <- rep(c(1, 1, 2, 3, 3, 5), 5)
  for (tt in c(0.2, 0.5, 0.8)) {
    bt <- .Call(ecodive:::C_rq_simplex, Xt, yt, tt, NULL, FALSE)[, 1]
    o0 <- obj(Xt, yt, bt, tt)
    for (j in 1:2) for (h in c(-1e-3, 1e-3)) {
      b <- bt; b[[j]] <- b[[j]] + h
      expect_true(obj(Xt, yt, b, tt) >= o0 - 1e-12)
    }
  }

  # The composite fit: no descent along any coordinate.
  Z  <- X[, -1]
  tc <- seq(0.1, 0.9, by = 0.1)
  cb <- .Call(ecodive:::C_cqr_composite, Z, y, tc, 0.5)
  cobj <- function (v) {
    e <- y - drop(Z %*% v[1:3]); s <- 0.5 * sum(abs(v[1:3]))
    for (k in seq_along(tc)) { r <- e - v[3 + k]; s <- s + sum(r * (tc[[k]] - (r < 0))) }
    s
  }
  o0 <- cobj(cb)
  for (j in seq_along(cb)) for (h in c(-1e-4, 1e-4)) {
    v <- cb; v[[j]] <- v[[j]] + h
    expect_true(cobj(v) >= o0 - 1e-12)
  }

  # A taxon (203 non-zero counts, 199 levels) whose composite fit once
  # stalled at a degenerate vertex (residuals rounded to zero: two rows
  # trading places with steps of length zero). It converges in a few
  # hundred steps, and no coordinate descends.
  dg <- readRDS(file.path('expected', 'cqr_degenerate.rds'))
  td <- seq(0.005, 0.995, by = 0.005)
  cd <- .Call(ecodive:::C_cqr_composite, dg$Z, dg$W, td, dg$lambda)
  expect_true(attr(cd, 'steps') >= 0L && attr(cd, 'steps') < 2000L)
  dobj <- function (v) {
    e <- dg$W - drop(dg$Z %*% v[1:4]); s <- dg$lambda * sum(abs(v[1:4]))
    for (k in seq_along(td)) { r <- e - v[4 + k]; s <- s + sum(r * (td[[k]] - (r < 0))) }
    s
  }
  o0 <- dobj(cd)
  for (j in c(1:4, 5, 104, 203)) for (h in c(-1e-4, 1e-4)) {
    v <- cd; v[[j]] <- v[[j]] + h
    expect_true(dobj(v) >= o0 - 1e-9)
  }


  #--------------------------------------------------
  # Threads, table classes, orientation, seeds.
  #--------------------------------------------------
  x   <- fx$counts
  cov <- fx$covar
  tq  <- seq(0.05, 0.95, by = 0.05)
  a1  <- batch_conqur(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(batch_conqur(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = cpus), a1)
  l1 <- batch_conqur(x, fx$batch, ~ sex + age, cov, logistic_lasso = TRUE, quantile_type = 'lasso',
                     taus = tq, cpus = 1L)
  expect_identical(batch_conqur(x, fx$batch, ~ sex + age, cov, logistic_lasso = TRUE,
                                quantile_type = 'lasso', taus = tq, cpus = 4L), l1)
  expect_identical(
    plain(batch_conqur(Matrix::Matrix(x, sparse = TRUE), fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)),
    plain(a1) )
  expect_identical(
    plain(batch_conqur(slam::as.simple_triplet_matrix(x), fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)),
    plain(a1) )
  expect_identical(
    t(plain(batch_conqur(t(x), fx$batch, ~ sex + age, cov, margin = 2L, taus = tq, cpus = 1L))),
    plain(a1) )
  a2 <- batch_conqur(x, fx$batch, ~ sex + age, cov, taus = tq, seed = 2L, cpus = 1L)
  expect_false(identical(plain(a2), plain(a1)))

  # The attributes.
  expect_identical(attr(a1, 'method'), 'conqur')
  expect_identical(attr(a1, 'ref_batch'), '0')
  expect_null(attr(a1, 'batch_effects'))
  nnz <- colSums(x > 0)
  expect_identical(unname(attr(a1, 'adjusted')), unname(nnz > 5))
  expect_identical(plain(a1)[, nnz <= 5], x[, nnz <= 5])
  expect_identical(names(attr(a1, 'adjusted')), colnames(x))

  # The other options run, and give counts.
  for (args in list(
      list(ref_batch = '2'), list(interpolate = TRUE), list(simple_match = TRUE),
      list(quantile_type = 'composite'), list(libsize = TRUE),
      list(quantile_type = 'lasso', lambda_quantile = '2p/logn', interpolate = TRUE),
      list(libsize = TRUE, logistic_lasso = TRUE, interpolate = TRUE) )) {
    z <- do.call(batch_conqur, c(list(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = 2L), args))
    expect_true(inherits(z, 'ecodive_batch') && all(plain(z) == round(plain(z))) && all(plain(z) >= 0),
                info = paste(names(args), collapse = ' '))
  }
  expect_identical(attr(batch_conqur(x, fx$batch, ref_batch = '2', taus = tq), 'ref_batch'), '2')
  # The default reference: the first batch.
  expect_identical(batch_conqur(x, fx$batch, ~ sex + age, cov, ref_batch = '0', taus = tq, cpus = 1L), a1)

  # Without covariates, and a covariate constant among a taxon's non-zero
  # samples (dropped from its regressions).
  z <- batch_conqur(x, fx$batch, taus = tq, cpus = 1L)
  expect_true(all(dim(z) == dim(x)))
  cov2 <- cov; cov2$flag <- factor(ifelse(x[, 3] > 0, 'a', 'b'))
  z <- batch_conqur(x, fx$batch, ~ flag, cov2, taus = tq, cpus = 1L)
  expect_true(all(plain(z) == round(plain(z))))

  # The wrapper.
  expect_identical(batch_correct(x, 'conqur', fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L), a1)
  expect_identical(batch_correct(x, 'conditional quantile regression', fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L), a1)


  #--------------------------------------------------
  # Tuning.
  #--------------------------------------------------
  tn <- batch_conqur_tune(
    x, fx$batch, ~ sex + age, cov, ref_batch = c('0', '1'),
    quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
    prevalence = c(0.2, 0.6, 1), taus = tq, cpus = 2L )
  st <- attr(tn, 'strategies')
  expect_identical(names(st), c('band', 'taxa', 'strategy', 'r_squared', 'r_squared_original'))
  expect_identical(st$band, c('0.2-0.6', '0.6-1'))
  expect_true(all(st$r_squared <= st$r_squared_original))
  expect_true(attr(tn, 'ref_batch') %in% c('0', '1'))
  expect_identical(names(attr(tn, 'r_squared')), c('0', '1'))
  expect_true(all(plain(tn) == round(plain(tn))))
  expect_identical(
    batch_conqur_tune(x, fx$batch, ~ sex + age, cov, ref_batch = c('0', '1'),
                      quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
                      prevalence = c(0.2, 0.6, 1), taus = tq, cpus = 1L), tn )
  tn2 <- batch_conqur_tune(
    x[, 20:24], fx$batch, ref_batch = '1', logistic_lasso = c(FALSE, TRUE),
    quantile_type = 'composite', simple_match = FALSE, lambda_quantile = c('2p/n', '2p/logn'),
    interpolate = TRUE, prevalence = c(0, 1), taus = tq, cpus = 2L )
  expect_identical(nrow(attr(tn2, 'strategies')), 1L)
  expect_error(batch_conqur_tune(x, fx$batch, ref_batch = 'q'), '`ref_batch` must be one or more of the batches')
  expect_error(batch_conqur_tune(x, fx$batch, logistic_lasso = NA), '`logistic_lasso` must be TRUE, FALSE, or both')
  expect_error(batch_conqur_tune(x, fx$batch, quantile_type = 'x'), '`quantile_type` must be one or more')
  expect_error(batch_conqur_tune(x, fx$batch, lambda_quantile = 'x'), '`lambda_quantile` must be one or both')
  expect_error(batch_conqur_tune(x, fx$batch, prevalence = 0.5), '`prevalence` must be two or more')
  expect_error(batch_conqur_tune(x + 0.5, fx$batch), '`counts` must be whole numbers')
  expect_error(batch_conqur_tune(x), '`batch` is required')

  # A band too sparse to score (taxa present in fewer than 3 samples):
  # the original counts.
  sp <- x[, 1:3]; sp[, 1] <- 0; sp[1:2, 1] <- 4
  tn3 <- batch_conqur_tune(sp, fx$batch, prevalence = c(0, 0.05, 1), simple_match = TRUE,
                           quantile_type = 'standard', taus = tq, cpus = 1L)
  expect_identical(attr(tn3, 'strategies')$strategy[[1]], 'original')
  expect_true(is.na(attr(tn3, 'strategies')$r_squared[[1]]))
  expect_identical(
    ecodive:::conqur_label(list(simple_match = FALSE, quantile_type = 'lasso', lambda_quantile = '2p/n',
                                logistic_lasso = TRUE, interpolate = TRUE)),
    'logistic lasso + lasso (2p/n), interpolated' )


  #--------------------------------------------------
  # Printing and plotting.
  #--------------------------------------------------
  out <- utils::capture.output(print(a1))
  expect_true(any(grepl('Batch-corrected (ConQuR)', out, fixed = TRUE)))
  grDevices::pdf(NULL)
  expect_silent(plot(a1))
  expect_error(plot(a1, type = 'shrinkage'), 'estimates no batch effects')
  grDevices::dev.off()


  #--------------------------------------------------
  # Arguments and errors.
  #--------------------------------------------------
  expect_error(batch_conqur(x + 0.5, fx$batch), '`counts` must be whole numbers')
  expect_error(batch_conqur(x), '`batch` is required')
  expect_error(batch_conqur(x, fx$batch, ref_batch = 'q'), '`ref_batch` must be one of the batches')
  expect_error(batch_conqur(x, fx$batch, quantile_type = 'x'), '`quantile_type` must be')
  expect_error(batch_conqur(x, fx$batch, lambda_quantile = 'x'), '`lambda_quantile` must be')
  expect_error(batch_conqur(x, fx$batch, delta = 0.5), '`delta` must be a single number in \\(0, 0.5\\)')
  expect_error(batch_conqur(x, fx$batch, taus = c(0, 0.5)), '`taus` must be quantile levels')
  expect_error(batch_conqur(x, fx$batch, n_folds = 2), '`n_folds` must be a whole number')
  expect_error(batch_conqur(x, fx$batch, interpolate = NA), '`interpolate` must be TRUE or FALSE')
  expect_error(batch_conqur(x, fx$batch, seed = 'a'), '`seed` must be an integer')

#})
