#test_that("spiec_easi", {

  # spiec_easi_mb() and spiec_easi_glasso(): the solvers against
  # scikit-learn 1.9.1 (data-raw/expected/spiec_easi.py), the pipeline and
  # StARS against SpiecEasi 1.1.2 (GPL; its outputs only, with pulsar's
  # subsamples recorded: data-raw/expected/spiec_easi_refs.r), optimality
  # conditions, the StARS rule, threading, input types and argument checks.

  ref    <- readRDS(file.path('expected', 'spiec_easi.rds'))
  plain  <- function (d) as.vector(unclass(d))
  maxabs <- function (a, b) max(abs(a - b))
  low    <- function (D) lower.tri(diag(D))


  #--------------------------------------------------------------------
  # The graphical lasso against scikit-learn's graphical_lasso() (no
  # penalty on the diagonal), iteration for iteration: same tolerances and
  # iteration caps.
  #--------------------------------------------------------------------
  for (g in ref$glasso) {
    S    <- ref$cors[[g$table]]
    got  <- .Call(C_se_glasso, S, g$alpha, 0L, g$max_iter, g$tol, g$tol, NULL)
    info <- paste(g$table, g$alpha, g$tol)
    expect_identical(got[[3]], 0L, info = info)
    # scikit-learn's run at alpha = 0.3, tol = 1e-4 on d20 doesn't converge:
    # it cycles for 100 iterations, which accumulates rounding.
    tl <- if (g$n_iter == g$max_iter) 1e-6 else 1e-10
    expect_identical(got[[4]], as.integer(g$n_iter == g$max_iter), info = info)
    expect_true(maxabs(got[[2]], g$prec) <= tl * max(abs(g$prec)), info = info)
    if (!is.null(g$cov))
      expect_true(maxabs(got[[1]], g$cov) <= tl * max(abs(g$cov)), info = info)
  }

  # The node-wise lasso against scikit-learn's Lasso(fit_intercept = FALSE)
  # on the standardized clr data.
  S <- ref$cors$d20
  for (l in ref$lasso) {
    got <- t(vapply(1:20, function (i) {
      o <- setdiff(1:20, i)
      w <- .Call(C_se_lasso_gram, S[o, o], S[o, i], 1, l$alpha, 100000L, 1e-14)
      expect_identical(w[20], 1)
      append(w[1:19], 0, after = i - 1L)
    }, numeric(20)))
    expect_true(maxabs(got, l$coef) <= 1e-10, info = l$alpha)
  }

  # lambda = 0: the inverse of S (n > D). A clr correlation matrix is
  # singular (the clr sums to 0), so this takes another one.
  S0  <- cor(matrix(sin(1:400) + cos((1:400)^2), 50, 8))
  got <- .Call(C_se_glasso, S0, 0, 1L, 100L, 1e-4, 1e-4, NULL)
  expect_identical(got[[3]], 0L)
  expect_true(maxabs(got[[2]], solve(S0)) <= 1e-10 * max(abs(solve(S0))))

  # A singular S at lambda = 0 fails: 45 features of 40 samples.
  expect_identical(.Call(C_se_glasso, ref$cors$d45, 0, 1L, 100L, 1e-4, 1e-4, NULL)[[3]], 1L)


  #--------------------------------------------------------------------
  # Against SpiecEasi, given pulsar's subsamples. huge's solvers and
  # scikit-learn's stop at different tolerances, so ecodive runs at a tight
  # one here.
  #--------------------------------------------------------------------
  for (r in ref$spieceasi) {

    x    <- ref$tables[[r$table]]
    D    <- ncol(x)
    info <- paste(r$table, r$method, r$sym)

    # The lambda path.
    fn <- if (r$method == 'mb') spiec_easi_mb else spiec_easi_glasso
    lp <- attr(suppressWarnings(fn(x, n_subsamples = 2L, cpus = 2L)), 'lambda')
    expect_true(maxabs(lp, r$lambda) <= 1e-12 * r$lambda[1], info = info)

    # StARS: the same selection and (where the problem is well posed: p < n,
    # or the top of the path) the same edge counts, but for pairs at the
    # solvers' tolerance; the instability, to the same. With p > n, only
    # the top of the path is fitted: each lambda's fit depends only on the
    # ones before it.
    wp  <- if (r$table == 'd20') seq_along(r$lambda) else 1:7
    d <- suppressWarnings(spiec_easi_details(
      x, r$method, rule = r$sym, lambda = r$lambda[seq_len(min(max(wp) + 1L, 20L))],
      subsamples = r$subsamples, tol = 1e-8, max_iters = 1000L, cpus = 2L ))
    cnt <- round(d$frequencies * 20)[, wp]
    expect_true(sum(cnt != r$counts[, wp]) <= 6L, info = info)
    expect_true(max(abs(cnt - r$counts[, wp])) <= 1L, info = info)
    expect_true(maxabs(d$instability[wp], r$summary[wp]) <= 1e-3, info = info)
    expect_identical(d$selected, as.integer(r$selected), info = info)

    # The full data's edges along the well-posed path. At the largest lambda,
    # huge reports the pair at exactly lambda_max with a weight of 1e-16.
    for (k in setdiff(wp, 1L)) {
      Q <- d$path[, , k]
      A <- if (r$method == 'glasso') Q != 0
           else if (r$sym == 'or') Q != 0 | t(Q) != 0
           else Q != 0 & t(Q) != 0
      expect_identical(A[low(D)], r$edges[, k], info = paste(info, k))
    }

    # The estimates (precision, or coefficients) at the selected lambda and
    # the next, and the result's weights.
    for (i in which(r$at <= r$selected + 1L)) {
      k <- r$at[i]
      expect_true(maxabs(d$path[, , k], r$est[[i]]) <= 1e-4 * max(abs(r$est[[i]])), info = paste(info, k))
    }
    expect_identical(plain(d$result) != 0, r$refit, info = info)
    expect_true(maxabs(plain(d$result), r$weights) <= 1e-5, info = info)
    expect_equal(attr(d$result, 'lambda_selected'), r$lambda[r$selected], tolerance = 1e-12)
  }


  #--------------------------------------------------------------------
  # Optimality (KKT) at every lambda of a path, on the full data.
  #--------------------------------------------------------------------
  x <- ref$tables$d20
  S <- cor(.Call(C_spiec_easi_clr, x, 1L, 1, 1L))
  for (m in c('mb', 'glasso')) {
    d <- spiec_easi_details(
      x, m, tol = 1e-12, max_iters = 5000L, n_subsamples = 2L,
      lambda_min_ratio = if (m == 'mb') 1e-3 else 0.02, cpus = 1L )
    for (k in seq_along(d$lambda)) {
      lam  <- d$lambda[k]
      info <- paste(m, k)
      if (m == 'mb') {
        B <- d$path[, , k]
        for (i in 1:20) {
          o  <- setdiff(1:20, i)
          b  <- B[o, i]
          gr <- S[o, i] - S[o, o] %*% b
          nz <- b != 0
          expect_true(all(abs(gr[!nz]) <= lam + 1e-8), info = info)
          expect_true(all(abs(gr[nz] - lam * sign(b[nz])) <= 1e-8), info = info)
        }
      }
      else {
        P  <- d$path[, , k]
        W  <- solve(P)
        G  <- W - S
        nz <- P != 0
        expect_true(all(abs(G[!nz]) <= lam + 1e-8), info = info)
        expect_true(all(abs(G[nz] - lam * sign(P[nz])) <= 1e-8), info = info)
      }
    }
    # At lambda_max the network is empty, and beyond it.
    expect_true(all(d$path[, , 1][low(20)] == 0), info = m)
  }
  expect_warning(
    r <- spiec_easi_glasso(x, lambda = c(2, 1.5), n_subsamples = 2L, cpus = 1L),
    'smallest lambda' )
  expect_true(all(r == 0))
  expect_identical(attr(r, 'stability'), rep(0, 190))


  #--------------------------------------------------------------------
  # The StARS rule.
  #--------------------------------------------------------------------
  expect_identical(stars_select(c(0, 0.01, 0.04, 0.06, 0.2), 0.05), 3L)
  expect_identical(stars_select(c(0, 0.01, 0.05, 0.06), 0.05), 3L)     # at the cap
  expect_identical(stars_select(c(0.1, 0.2, 0.3), 0.05), 1L)           # never under
  expect_identical(stars_select(c(0, 0.01, 0.02), 0.05), 3L)           # end of path
  # Monotonization: a dip after the cap is passed doesn't count.
  inst <- stars_instability(cbind(c(0, 0, 0), c(10, 0, 0), c(20, 20, 20)), 20, 3)
  expect_equal(inst$raw, c(0, 4 * 0.25 / 3, 0))
  expect_equal(inst$monotone, c(0, 1 / 3, 1 / 3))
  expect_identical(stars_select(c(0, 0.06, 0.06, 0.06), 0.05), 1L)


  #--------------------------------------------------------------------
  # The result.
  #--------------------------------------------------------------------
  set.seed(1)
  n <- 60; D <- 12
  basis <- matrix(rnorm(n * D), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.4)
  basis[, 4] <- -basis[, 3] + rnorm(n, sd = 0.4)
  counts <- matrix(
    rpois(n * D, exp(basis + 3)), n, D,
    dimnames = list(paste0('s', 1:n), paste0('f', 1:D)) )

  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {

    r <- fn(counts, cpus = 1L)
    m <- attr(r, 'method')
    expect_true(inherits(r, 'ecodive_dist') && inherits(r, 'dist'), info = m)
    expect_identical(
      setdiff(names(attributes(r)), c('Size', 'Labels', 'Diag', 'Upper', 'class')),
      c('method', 'n_samples', 'lambda_selected', 'max_instability', 'lambda',
        'instability', 'stability', 'display'), info = m )
    expect_identical(attr(r, 'Labels'), colnames(counts), info = m)
    expect_identical(attr(r, 'n_samples'), 60L, info = m)
    expect_identical(attr(r, 'max_instability'), 0.05, info = m)
    expect_identical(length(attr(r, 'lambda')), 20L, info = m)
    expect_true(all(diff(attr(r, 'lambda')) < 0), info = m)
    expect_true(all(diff(stats::na.omit(attr(r, 'instability'))) >= 0), info = m)
    expect_true(attr(r, 'lambda_selected') %in% attr(r, 'lambda'), info = m)
    expect_true(all(abs(r) <= 1), info = m)
    st <- attr(r, 'stability')
    expect_identical(length(st), length(r), info = m)
    expect_true(all(st >= 0 & st <= 1 & (st * 20) %% 1 == 0), info = m)
    expect_true(all(st[plain(r) != 0] > 0), info = m)

    # The planted dependencies are found, with the right signs.
    M <- as.matrix(r)
    expect_true(M['f1', 'f2'] > 0 && M['f3', 'f4'] < 0, info = m)

    # Titles.
    expect_identical(
      display_title(r),
      if (m == 'spiec_easi_mb') 'SPIEC-EASI (neighbourhood selection)'
      else 'SPIEC-EASI (graphical lasso)', info = m )

    # cpus, seed.
    for (cp in c(2L, 4L))
      expect_identical(fn(counts, cpus = cp), r, info = paste(m, cp))
    r1 <- fn(counts, seed = 1L, cpus = 2L)
    expect_identical(fn(counts, seed = 1L, cpus = 3L), r1, info = m)
    expect_false(identical(attr(r1, 'instability'), attr(r, 'instability')), info = m)

    # Sparse and dense input, and margin = 2.
    expect_identical(fn(Matrix::Matrix(counts, sparse = TRUE), cpus = 2L), r, info = m)
    expect_identical(fn(slam::as.simple_triplet_matrix(counts), cpus = 2L), r, info = m)
    expect_identical(fn(t(counts), margin = 2L, cpus = 2L), r, info = m)

    # feature_assoc().
    expect_identical(feature_assoc(counts, m, cpus = 1L), r, info = m)

    # A network of the non-zero entries.
    net <- assoc_network(r)
    expect_identical(nrow(net$edges), sum(r != 0), info = m)
    expect_identical(attr(net, 'threshold'), 0, info = m)
    ap <- assoc_pairs(r)
    expect_identical(nrow(ap), sum(r != 0), info = m)
    expect_identical(names(ap), c('from', 'to', 'association', 'stability'), info = m)
    expect_identical(ap$stability, st[match(ap$association, plain(r))], info = m)
    expect_identical(nrow(assoc_pairs(r, threshold = 0)), length(r), info = m)

    # clust: the stability is reordered with the triangle.
    rc <- fn(counts, clust = 'average', cpus = 2L)
    o  <- attr(rc, 'order')
    expect_identical(as.matrix(rc), as.matrix(r)[o, o], info = m)
    S1 <- as.matrix(structure(attr(r, 'stability'), Size = D, class = 'dist'))
    S2 <- as.matrix(structure(attr(rc, 'stability'), Size = D, class = 'dist'))
    expect_equal(unname(S2), unname(S1[o, o]), info = m)

    # Plots.
    pdf(NULL)
    expect_identical(plot(r), r, info = m)
    expect_identical(plot(r, type = 'stability'), r, info = m)
    expect_identical(plot(r, type = 'stability', main = 'x'), r, info = m)
    dev.off()
  }

  expect_identical(match_feature_assoc('glasso')$id, 'spiec_easi_glasso')
  expect_identical(match_feature_assoc('neighbourhood selection')$id, 'spiec_easi_mb')
  expect_identical(match_feature_assoc('spiec_easi_mb')$sparse, TRUE)
  expect_error(match_feature_assoc('spiec_easi'), 'matches multiple')
  pdf(NULL)
  expect_error(plot(bray(counts), type = 'stability'), 'StARS path')
  dev.off()

  # rule = 'and' keeps a subset of 'or''s edges, given the same subsamples.
  ro <- suppressWarnings(spiec_easi_mb(counts, lambda = attr(spiec_easi_mb(counts, cpus = 2L), 'lambda')[6], cpus = 2L))
  ra <- suppressWarnings(spiec_easi_mb(counts, rule = 'and', lambda = attr(ro, 'lambda'), cpus = 2L))
  expect_true(all(ro[ra != 0] != 0))
  expect_true(sum(ra != 0) <= sum(ro != 0))

  # The weights of MB are SpiecEasi's symBeta(): (b_ij + b_ji) / 2.
  d <- suppressWarnings(spiec_easi_details(counts, 'mb', lambda = 0.1, n_subsamples = 2L, cpus = 1L))
  B <- d$path[, , 1]
  W <- (B + t(B)) / 2
  expect_equal(plain(d$result), W[low(D)])


  #--------------------------------------------------------------------
  # StARS stops at the first lambda above the cap: the same selection and
  # weights as along the whole path. By rounds, with or without each
  # subsample's correlations kept, or each subsample's whole path (when the
  # saved states would need too much memory): the same results.
  #--------------------------------------------------------------------
  for (m in c('mb', 'glasso')) {
    fn   <- if (m == 'mb') spiec_easi_mb else spiec_easi_glasso
    r    <- fn(counts, cpus = 2L)
    full <- spiec_easi_details(counts, m, cpus = 2L)
    inst <- attr(r, 'instability')
    kx   <- which(inst > 0.05)[1]
    expect_true(!is.na(kx) && kx < 20L, info = m)
    expect_true(all(is.na(inst[-seq_len(kx)])), info = m)
    expect_identical(inst[seq_len(kx)], full$instability[seq_len(kx)], info = m)
    expect_identical(plain(r), plain(full$result), info = m)
    expect_identical(attr(r, 'stability'), attr(full$result, 'stability'), info = m)
    bytes <- 20 * 12^2 * 8
    for (sb in c(bytes, 0)) {
      d <- spiec_easi_details(counts, m, cpus = 2L, details = FALSE, state_bytes = sb)
      expect_identical(d, r, info = paste(m, sb))
      d <- spiec_easi_details(counts, m, cpus = 2L, state_bytes = sb)
      expect_identical(d$frequencies, full$frequencies, info = paste(m, sb))
      expect_identical(d$subsamples, full$subsamples, info = paste(m, sb))
    }
  }


  #--------------------------------------------------------------------
  # Subsample sizes, and the recorded subsamples.
  #--------------------------------------------------------------------
  d <- spiec_easi_details(counts, 'mb', n_subsamples = 3L, cpus = 1L)
  expect_identical(dim(d$subsamples), c(48L, 3L))          # floor(0.8 * 60)
  expect_true(all(apply(d$subsamples, 2, function (s) !is.unsorted(s) && !anyDuplicated(s))))
  big <- counts[rep(1:60, 3), ]
  d <- suppressWarnings(spiec_easi_details(big, 'mb', n_subsamples = 2L, n_lambdas = 3L, cpus = 1L))
  expect_identical(nrow(d$subsamples), 134L)               # floor(10 * sqrt(180))
  d <- suppressWarnings(spiec_easi_details(counts, 'mb', n_subsamples = 2L, subsample_size = 30L, n_lambdas = 3L, cpus = 1L))
  expect_identical(nrow(d$subsamples), 30L)
  # Given subsamples are used as they are.
  s <- matrix(c(1:30, 31:60), 30)
  d <- suppressWarnings(spiec_easi_details(counts, 'glasso', subsamples = s, n_lambdas = 3L, cpus = 1L))
  expect_identical(d$subsamples, s)


  #--------------------------------------------------------------------
  # Warnings and edge cases.
  #--------------------------------------------------------------------

  # A feature with zero variance after the clr: an isolated node.
  cz <- counts * 1.0
  cz[, 12] <- exp(rowMeans(log(cz[, 1:11] + 1))) - 1
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    expect_warning(r <- fn(cz, cpus = 1L), 'zero variance after the clr \\(f12\\) has no edges')
    expect_true(all(as.matrix(r)[12, ] == 0))
    expect_true(all(is.finite(r)))
  }
  # Two such features; unnamed features are numbered.
  cz2 <- counts * 1.0
  cz2[, 11] <- cz2[, 12] <- exp(rowMeans(log(cz2[, 1:10] + 1))) - 1
  expect_warning(spiec_easi_mb(cz2, cpus = 1L), '2 features with zero variance after the clr [(]f11, f12[)] have no edges')
  expect_warning(spiec_easi_mb(unname(cz), cpus = 1L), 'zero variance after the clr [(]12[)] has no edges')

  # The selection at the end of the path, or above the cap everywhere.
  expect_warning(
    spiec_easi_mb(counts, lambda_min_ratio = 0.9, n_lambdas = 3L, cpus = 1L),
    'smallest lambda of the path' )
  expect_warning(
    r <- spiec_easi_mb(counts, lambda = c(0.05, 0.01), max_instability = 1e-9, cpus = 1L),
    'above `max_instability`' )
  expect_identical(attr(r, 'lambda_selected'), 0.05)

  # The graphical lasso's failure with more features than samples.
  x60 <- ref$tables$d60
  expect_error(spiec_easi_glasso(x60, lambda = 0, cpus = 1L), 'graphical lasso failed at lambda = 0')
  d <- suppressWarnings(spiec_easi_details(x60, 'glasso', n_subsamples = 4L, cpus = 2L))
  expect_true(d$n_fit < 20L)
  expect_true(all(is.na(d$instability[-seq_len(d$n_fit)])))
  expect_true(d$selected <= d$n_fit)
  pdf(NULL)
  expect_true(inherits(plot(d$result, type = 'stability'), 'ecodive_dist'))
  dev.off()

  # Non-convergence at or above the selected lambda.
  warns <- function (expr) {
    w <- character()
    withCallingHandlers(expr, warning = function (e) {
      w <<- c(w, conditionMessage(e))
      invokeRestart('muffleWarning') })
    w
  }
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    w <- warns(fn(counts, lambda = c(0.2, 0.05), max_instability = 1, max_iters = 1L, tol = 1e-12, cpus = 1L))
    expect_true(any(grepl('did not converge within `max_iters` \\(1\\)', w)))
  }

  # Minimal tables: 3 features, 4 samples.
  r <- suppressWarnings(spiec_easi_mb(counts[1:4, 1:3], cpus = 1L))
  expect_identical(attr(r, 'Size'), 3L)
  expect_true(all(is.finite(r)))
  r <- suppressWarnings(spiec_easi_glasso(counts[1:4, 1:3], cpus = 1L))
  expect_true(all(is.finite(r)))

  # Unnamed features.
  r <- spiec_easi_mb(unname(counts), cpus = 1L)
  expect_null(attr(r, 'Labels'))


  #--------------------------------------------------------------------
  # Argument checks.
  #--------------------------------------------------------------------
  expect_error(spiec_easi_mb(counts[, 1:2]), 'at least 3 features')
  expect_error(spiec_easi_mb(counts[1:3, ]), 'at least 4 samples')
  expect_error(spiec_easi_mb(counts, rule = 'xor'), "'arg' should be one of")
  expect_error(spiec_easi_mb(counts, n_lambdas = 0), '`n_lambdas` must be')
  expect_error(spiec_easi_mb(counts, lambda_min_ratio = 1), '`lambda_min_ratio` must be')
  expect_error(spiec_easi_mb(counts, lambda = c(0.1, 0.2)), '`lambda` must be')
  expect_error(spiec_easi_mb(counts, lambda = -1), '`lambda` must be')
  expect_error(spiec_easi_mb(counts, n_subsamples = 1), '`n_subsamples` must be')
  expect_error(spiec_easi_mb(counts, subsample_size = 60), 'smaller than the number of samples')
  expect_error(spiec_easi_mb(counts, subsample_size = 1), '`subsample_size` must be')
  expect_error(spiec_easi_mb(counts, max_instability = 0), '`max_instability` must be')
  expect_error(spiec_easi_mb(counts, max_instability = 1.5), '`max_instability` must be')
  expect_error(spiec_easi_mb(counts, max_iters = 0), '`max_iters` must be')
  expect_error(spiec_easi_mb(counts, tol = 0), '`tol` must be')
  expect_error(spiec_easi_mb(counts, pseudocount = -1), 'pseudocount')
  expect_error(spiec_easi_mb(counts, seed = 1.5), 'seed')
  expect_error(spiec_easi_mb(counts, clust = 'x'), '`clust` must be')
  expect_error(spiec_easi_glasso(-counts), 'negative')



  # -----------------------------------------------------------------------
  # The ends of the lambda path.
  # -----------------------------------------------------------------------

  # The neighbourhood lasso at lambda = 0: ordinary least squares.
  d20 <- ref$tables$d20
  r0  <- suppressWarnings(spiec_easi_mb(d20, lambda = c(0.1, 0), max_instability = 1, n_subsamples = 3L, cpus = 1L))
  expect_identical(attr(r0, 'lambda_selected'), 0)

  # The graphical lasso failing at the end of the path on every subsample:
  # StARS keeps the lambda before it, and says so.
  w <- warns(r <- spiec_easi_glasso(
    x60, lambda = c(0.9, 0.5, 0), n_subsamples = 3L, max_instability = 1, cpus = 1L ))
  expect_true(any(grepl('failed at lambda = 0 and below', w)))
  expect_identical(attr(r, 'lambda_selected'), 0.5)

  # plot(type = 'stability') takes logs, and a title-less result.
  grDevices::pdf(NULL)
  expect_error(plot(r0, type = 'stability'), 'needs positive lambdas')
  r1 <- suppressWarnings(spiec_easi_mb(d20, n_subsamples = 3L, n_lambdas = 3L, cpus = 1L))
  attr(r1, 'display') <- NULL
  expect_true(inherits(plot(r1, type = 'stability'), 'ecodive_dist'))
  # A single lambda; and its pairs, strictly non-zero.
  r2 <- suppressWarnings(spiec_easi_mb(counts, lambda = 0.1, n_subsamples = 3L, cpus = 1L))
  expect_true(inherits(plot(r2, type = 'stability'), 'ecodive_dist'))
  grDevices::dev.off()
  expect_stdout(print(assoc_pairs(r2)), 'pairs with |r| > 0', fixed = TRUE)

#})
