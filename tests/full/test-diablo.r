#test_that("diablo", {

  # Inputs and reference results, written by data-raw/expected/diablo.r.
  ref <- readRDS(file.path('expected', 'diablo.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  grp <- ref$groups
  fit_case <- function (cs, cpus = 1, blocks = ref$blocks[cs$use], tol = cs$tol,
                        max_iters = cs$max_iters, ...)
    diablo(blocks, grp, n_features = cs$keep, design = cs$design,
           norm = cs$norm, pseudocount = cs$pseudocount, scale = cs$scale,
           n_axes = cs$k, tol = tol, max_iters = max_iters, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  plain <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }
  # Each component's sign, from the first block (every block flips with it).
  signs <- function (res, mx) sign(colSums(plain(res$scores[[1]]) * mx$scores[[1]]))
  flip  <- function (x, s) sweep(plain(x), 2, s, '*')



  # Same as mixOmics::block.splsda(), up to each component's sign. ====

  for (cs in ref$cases) {

    lbl <- cs$name
    res <- if (lbl == 'unconverged') suppressWarnings(fit_case(cs)) else fit_case(cs)
    mx  <- cs$expected
    k   <- cs$k
    s   <- signs(res, mx)

    expect_inherits(res, 'ecodive_diablo', info = lbl)
    expect_identical(names(res$scores), cs$use, info = lbl)
    # The same iterations when mixOmics' (LAPACK's) starting vectors have
    # diablo()'s signs; otherwise the same fixed point (tol = 1e-24).
    if (mx$aligned) expect_identical(as.integer(res$n_iters), mx$iter, info = lbl)
    else expect_true(cs$tol <= 1e-20, info = lbl)

    for (b in cs$use) {
      ord <- res$scores[[b]]
      expect_inherits(ord, 'ecodive_ord', info = lbl)
      expect_identical(dim(ord), c(48L, as.integer(k)), info = lbl)
      expect_identical(colnames(ord), paste0('DIABLO', seq_len(k)), info = lbl)
      expect_equal(flip(ord, s), mx$scores[[b]], tolerance = 1e-10, info = paste(lbl, b))
      expect_equal(flip(attr(ord, 'weights'), s), mx$weights[[b]], tolerance = 1e-10, info = paste(lbl, b))
      expect_equal(attr(ord, 'prop'), mx$prop[[b]], tolerance = 1e-10, info = paste(lbl, b))
      sel <- attr(ord, 'selected')
      for (a in seq_len(k))
        expect_identical(sel[[a]], mx$selected[[b]][[a]], info = paste(lbl, b, a))
    }
    expect_equal(flip(res$y_scores, s), mx$y_scores, tolerance = 1e-10, info = lbl)
    expect_equal(flip(res$y_weights, s), mx$y_weights, tolerance = 1e-10, info = lbl)
    expect_equal(unname(res$block_weights), mx$block_weights, tolerance = 1e-10, info = lbl)
    expect_equal(unname(res$design), mx$design, info = lbl)
  }


  # The unconverged case warns, as mixOmics does.
  cs <- case('unconverged')
  expect_warning(fit_case(cs), 'did not converge in 3 iterations')


  # circosPlot()'s similarity and plotVar()'s coordinates come from the
  # stored correlations.
  cs  <- case('three')
  res <- fit_case(cs)
  mx  <- cs$expected
  S   <- ecodive:::diablo_similarity(res, names(res$scores), 1:2)
  m   <- match(rownames(mx$circos), rownames(S))
  expect_false(anyNA(m))
  expect_equal(unname(S[m, m]), unname(mx$circos), tolerance = 1e-10)
  s <- signs(res, mx)
  for (b in cs$use) {
    pv <- mx$plotvar[mx$plotvar$block == b, ]
    fc <- attr(res$scores[[b]], 'feature_cor')
    expect_equal(unname(flip(fc[pv$feature, , drop = FALSE], s)), unname(cbind(pv$x, pv$y)),
                 tolerance = 1e-10, info = b)
  }


  # Group means of the selected features, on the normalized scale.
  x <- ref$blocks$metab
  gm <- attr(res$scores$metab, 'group_means')
  expect_equal(gm, t(rowsum(x[, rownames(gm)], grp)) / rep(as.vector(table(grp)), each = nrow(gm)),
               tolerance = 1e-12)
  x <- ref$blocks$micro + 1
  x <- log(x) - rowMeans(log(x))
  gm <- attr(res$scores$micro, 'group_means')
  expect_equal(gm, t(rowsum(x[, rownames(gm)], grp)) / rep(as.vector(table(grp)), each = nrow(gm)),
               tolerance = 1e-12)


  # The blocks' correlations, and the block weights as correlations.
  for (h in 1:2) {
    th <- sapply(res$scores, function (o) unclass(o)[, h])
    expect_equal(unname(res$correlation[, , h]), unname(cor(th)), tolerance = 1e-12)
    expect_equal(unname(res$block_weights[, h]), unname(cor(th, res$y_scores[, h])[, 1]), tolerance = 1e-12)
  }


  # Result layout and attributes.
  expect_identical(names(res), c('scores', 'design', 'y_weights', 'y_scores', 'block_weights', 'correlation', 'n_iters'))
  expect_identical(attr(res, 'method'), 'diablo')
  expect_identical(attr(res, 'display')$title, 'DIABLO (Block Sparse PLS-DA)')
  expect_identical(attr(res$scores$micro, 'display')$title, 'DIABLO: micro')
  expect_identical(attr(res$scores$micro, 'method'), 'diablo')
  expect_identical(dimnames(res$design), list(c(cs$use, 'Y'), c(cs$use, 'Y')))
  expect_identical(attr(res$scores$micro, 'norm'), 'clr')
  expect_identical(attr(res$scores$metab, 'norm'), 'none')
  expect_identical(levels(attr(res$scores$micro, 'groups')), levels(grp))
  expect_identical(names(attr(res$scores$micro, 'groups')), rownames(ref$blocks$micro))
  expect_equal(attr(res$scores$metab, 'center'), colMeans(ref$blocks$metab), tolerance = 1e-12)
  expect_equal(attr(res$scores$metab, 'scale'), apply(ref$blocks$metab, 2, sd), tolerance = 1e-12)



  # One block: splsda() (the same iteration). ====

  cs  <- case('one')
  one <- fit_case(cs)
  one <- fit_case(cs, tol = 1e-24, max_iters = 2000)
  sp  <- splsda(ref$blocks$micro, grp, n_features = c(6, 3), norm = 'clr', pseudocount = 1,
                tol = 1e-30, max_iters = 2000, n_axes = 2)
  s   <- sign(colSums(plain(one$scores$micro) * plain(sp)))
  expect_equal(flip(one$scores$micro, s), plain(sp), tolerance = 1e-8)
  expect_equal(flip(attr(one$scores$micro, 'weights'), s), plain(attr(sp, 'weights')), tolerance = 1e-8)
  expect_equal(attr(one$scores$micro, 'prop'), attr(sp, 'prop'), tolerance = 1e-8)
  expect_equal(flip(attr(one$scores$micro, 'y_loadings'), s), plain(attr(sp, 'y_loadings')), tolerance = 1e-8)



  # Inputs. ====

  # Any table type, either margin, data frames, and samples in another
  # order give the same fit.
  cs  <- case('three')
  ref_fit <- fit_case(cs)
  bl  <- ref$blocks
  alt <- list(
    micro = Matrix::Matrix(bl$micro, sparse = TRUE),
    metab = as.data.frame(bl$metab),
    host  = t(bl$host)[, rev(seq_len(48))] )
  res <- diablo(alt, grp, n_features = cs$keep, norm = cs$norm, pseudocount = cs$pseudocount,
                margin = list(micro = 1, metab = 1, host = 2), tol = cs$tol, max_iters = cs$max_iters)
  expect_equal(res, ref_fit, tolerance = 1e-12)
  alt$micro <- slam::as.simple_triplet_matrix(bl$micro)
  res <- diablo(alt, grp, n_features = cs$keep, norm = cs$norm, pseudocount = cs$pseudocount,
                margin = c(1, 1, 2), tol = cs$tol, max_iters = cs$max_iters)
  expect_equal(res, ref_fit, tolerance = 1e-12)

  # Groups from `data`.
  meta <- data.frame(state = grp, row.names = rownames(bl$micro))
  res <- diablo(bl, 'state', meta[48:1, , drop = FALSE], n_features = cs$keep, norm = cs$norm,
                pseudocount = cs$pseudocount, tol = cs$tol, max_iters = cs$max_iters)
  expect_equal(res, ref_fit, tolerance = 1e-12)

  # Settings by position, and one n_features for every block.
  r1 <- diablo(bl, grp, n_features = list(8, 5, 6), norm = c('clr', 'none', 'none'),
               pseudocount = list(1, NULL, NULL))
  r2 <- diablo(bl, grp, n_features = list(micro = 8, metab = 5, host = 6),
               norm = list(host = 'none', micro = 'clr', metab = 'none'),
               pseudocount = list(micro = 1, metab = NULL, host = NULL))
  expect_identical(r1, r2)
  r3 <- diablo(bl[2:3], grp, n_features = 5)
  expect_identical(vapply(attr(r3$scores$metab, 'selected'), length, integer(1)), c(DIABLO1 = 5L, DIABLO2 = 5L))
  expect_identical(vapply(attr(r3$scores$host, 'selected'), length, integer(1)), c(DIABLO1 = 5L, DIABLO2 = 5L))

  # NULL n_features keeps everything; values above p too.
  r4 <- diablo(bl[2:3], grp, n_features = NULL)
  r5 <- diablo(bl[2:3], grp, n_features = 1000)
  expect_identical(r4, r5)
  expect_identical(length(attr(r4$scores$metab, 'selected')[[1]]), 25L)

  # n_axes from n_features' length.
  r6 <- diablo(bl[2:3], grp, n_features = list(metab = c(3, 3, 3), host = 4))
  expect_identical(ncol(r6$scores$metab), 3L)

  # Unnamed lists and tables without sample names.
  un  <- lapply(bl[2:3], unname)
  r7  <- diablo(unname(un), as.character(grp), n_features = 4)
  expect_identical(names(r7$scores), c('block1', 'block2'))
  expect_null(rownames(r7$scores$block1))
  r8  <- diablo(bl[2:3], grp, n_features = 4)
  expect_equal(plain(r7$scores$block1), plain(r8$scores$metab), tolerance = 1e-12)

  # design: 'full', 'null', a number, a matrix (by name).
  expect_identical(diablo(bl, grp, design = 'full', n_features = 4)$design,
                   diablo(bl, grp, design = 1, n_features = 4)$design)
  dz <- diablo(bl, grp, design = 'null', n_features = 4)$design
  expect_identical(unname(dz), rbind(cbind(matrix(0, 3, 3), 1), c(1, 1, 1, 0)))
  dmx <- matrix(c(0, .2, .5, .2, 0, .8, .5, .8, 0), 3, dimnames = list(c('host', 'micro', 'metab'), c('host', 'micro', 'metab')))
  d1 <- ecodive:::diablo_design(dmx, names(bl))
  expect_identical(d1['micro', 'metab'], 0.8)
  expect_identical(d1['host', 'micro'], 0.2)
  expect_identical(d1['Y', 'host'], 1)

  # A tie at the n_features boundary keeps both features (as splsda()).
  top <- attr(diablo(bl[2:3], grp, n_features = 1, n_axes = 1)$scores$metab, 'selected')[[1]]
  dup <- list(metab = cbind(bl$metab, dup = bl$metab[, top]), host = bl$host)
  r9  <- diablo(dup, grp, n_features = 1, n_axes = 1)
  expect_identical(sort(attr(r9$scores$metab, 'selected')[[1]]), sort(c(top, 'dup')))

  # Constant features are dropped (weight 0).
  cst <- list(metab = cbind(bl$metab, k = 3), host = bl$host)
  r11 <- diablo(cst, grp, n_features = 26)
  expect_identical(unname(attr(r11$scores$metab, 'weights')['k', ]), c(0, 0))
  expect_equal(plain(r11$scores$metab), plain(diablo(bl[2:3], grp, n_features = 26)$scores$metab),
               tolerance = 1e-12)

  # Two groups; a singleton group.
  g2 <- factor(ifelse(grp == 'ctrl', 'ctrl', 'case'))
  r12 <- diablo(bl[2:3], g2, n_features = 4)
  expect_identical(dim(r12$y_weights), c(2L, 2L))
  g1 <- grp; levels(g1) <- c(levels(g1), 'one'); g1[[1]] <- 'one'
  r13 <- diablo(bl[2:3], g1, n_features = 4)
  expect_identical(nrow(r13$y_weights), 4L)

  # The fit stops early, with a warning, when nothing is left.
  tiny <- list(a = bl$metab[, 1:2], b = bl$host[, 1:3])
  r14 <- diablo(tiny, grp, n_axes = 2, n_features = 2)
  expect_identical(ncol(r14$scores$a), 2L)
  r15 <- suppressWarnings(diablo(list(a = bl$metab[, 1, drop = FALSE], b = bl$host), grp, n_axes = 3))
  expect_identical(ncol(r15$scores$a), 1L)  # capped at the smallest block's features
  lin <- list(a = cbind(f1 = 1:48, f2 = 2 * (1:48)), b = cbind(g1 = (1:48)^2, g2 = 48:1 + 0.5))
  expect_warning(diablo(lin, grp, n_axes = 2), 'only 1 of the first 2 components')



  # No component at all: a first block with no covariance with the groups.
  cst2 <- list(a = matrix(3, 48, 4, dimnames = list(rownames(bl$metab), paste0('k', 1:4))), b = bl$metab)
  expect_warning(diablo(cst2, grp), 'only 0 of the first 2 components')
  r16 <- suppressWarnings(diablo(cst2, grp))
  expect_identical(dim(r16$scores$a), c(48L, 0L))
  expect_identical(dim(as.data.frame(r16)), c(0L, 4L))
  expect_error(predict(r16, cst2), '`object` has no components')
  expect_error(plot(r16), '`x` has no components to plot')
  expect_warning(diablo(rev(cst2), grp, n_axes = 1), 'only 0 of the first 1 components')
  r17 <- suppressWarnings(diablo(rev(cst2), grp, n_axes = 1))
  expect_identical(ncol(r17$scores$a), 0L)

  # NULL settings in lists take the defaults.
  r18 <- diablo(bl[2:3], grp, norm = list(NULL, 'none'), margin = list(NULL, 1), scale = list(NULL, TRUE),
                n_features = list(metab = NULL, host = 30))
  expect_identical(r18, diablo(bl[2:3], grp, n_features = NULL))
  expect_error(diablo(bl), 'groups')



  # Monotone criterion: without thresholding, each block's update maximizes
  # its terms of the SGCCA objective (Horst scheme), so the objective of
  # component 1 never falls as more iterations are allowed (Tenenhaus et al.
  # 2014). (With n_features, the threshold moves with every update, and
  # the objective need not rise.) ====

  crit <- function (res) {
    C  <- res$design
    yy <- c(lapply(res$scores, function (o) unclass(o)[, 1]), list(Y = res$y_scores[, 1]))
    s  <- 0
    for (i in seq_along(yy)) for (j in seq_along(yy)) if (i != j) s <- s + C[i, j] * cov(yy[[i]], yy[[j]])
    s
  }
  set.seed(42)
  rb <- list(a = matrix(rnorm(30 * 40), 30), b = matrix(rnorm(30 * 20), 30), c = matrix(rnorm(30 * 15), 30))
  rg <- factor(rep(1:3, 10))
  cr <- vapply(1:12, function (it) crit(suppressWarnings(
    diablo(rb, rg, design = 0.7, n_axes = 1, max_iters = it, tol = 1e-30))), numeric(1))
  expect_true(all(diff(cr) >= -1e-12))
  expect_true(cr[[12]] > cr[[1]])



  # Identical for any number of threads. ====

  for (nm in c('three', 'matrix')) {
    cs  <- case(nm)
    one <- fit_case(cs, cpus = 1)
    for (cpus in unique(c(2L, max_cpus)))
      expect_identical(fit_case(cs, cpus = cpus), one, info = paste(nm, cpus))
  }
  big <- list(
    a = matrix(rpois(300 * 400, 2), 300, dimnames = list(paste0('s', 1:300), paste0('a', 1:400))),
    b = matrix(rnorm(300 * 150), 300, dimnames = list(paste0('s', 1:300), paste0('b', 1:150))) )
  bg <- factor(rep(1:3, 100))
  one <- diablo(big, bg, n_features = list(a = 20, b = 10), norm = list(a = 'clr', b = 'none'),
                pseudocount = list(a = 1, b = NULL), cpus = 1)
  for (cpus in unique(c(2L, max_cpus)))
    expect_identical(diablo(big, bg, n_features = list(a = 20, b = 10), norm = list(a = 'clr', b = 'none'),
                            pseudocount = list(a = 1, b = NULL), cpus = cpus), one)



  # predict(): mixOmics' predict(), every distance and vote. ====

  pc  <- ref$predict
  tr  <- pc$train
  bl  <- ref$blocks
  fit <- diablo(lapply(bl, function (x) x[tr, ]), grp[tr], n_features = pc$keep, n_axes = 3,
                tol = 1e-24, max_iters = 2001, norm = list(micro = 'clr', metab = 'none', host = 'none'),
                pseudocount = list(micro = 1, metab = NULL, host = NULL))
  new <- lapply(bl, function (x) x[-tr, ])

  sc <- predict(fit, new, type = 'scores')
  dm <- predict(fit, new, type = 'dummy')
  s  <- sign(colSums(plain(fit$scores$micro) * 1))  # (any fixed signs)
  for (b in names(bl)) {
    ss <- sign(colSums(plain(sc[[b]]) * pc$scores[[b]]))
    expect_equal(flip(sc[[b]], ss), pc$scores[[b]], tolerance = 1e-10, info = b)
    expect_equal(unname(dm[[b]]), matrix(pc$dummy[[b]][, , 3], nrow(dm[[b]])), tolerance = 1e-10, info = b)
    expect_identical(rownames(sc[[b]]), rownames(bl$micro)[-tr])
  }

  for (pr in c('max', 'centroids', 'mahalanobis')) for (h in 1:3) {
    lbl <- paste(pr, h)
    blk <- predict(fit, new, n_axes = h, prediction = pr, type = 'blocks')
    for (b in names(bl))
      expect_identical(as.character(blk[[b]]), pc$class[[pr]][[b]][, h], info = paste(lbl, b))
    mj <- predict(fit, new, n_axes = h, prediction = pr, vote = 'majority')
    wv <- predict(fit, new, n_axes = h, prediction = pr)
    expect_identical(as.character(mj), unname(pc$majority[[paste0(pr, '.dist')]][, h]), info = lbl)
    expect_identical(as.character(wv), unname(pc$weighted[[paste0(pr, '.dist')]][, h]), info = lbl)
    expect_identical(levels(wv), levels(grp))
  }
  expect_true(anyNA(unlist(pc$majority)))  # The fixture has tied majority votes.

  # A block missing from the new data: left out, with a warning.
  two <- new[c('micro', 'host')]
  expect_warning(predict(fit, two), 'Block .metab. is not in `counts`')
  for (pr in c('max', 'centroids', 'mahalanobis')) {
    wv <- suppressWarnings(predict(fit, two, prediction = pr))
    mj <- suppressWarnings(predict(fit, two, prediction = pr, vote = 'majority'))
    expect_identical(as.character(wv), unname(pc$weighted_two[[paste0(pr, '.dist')]][, 3]), info = pr)
    expect_identical(as.character(mj), unname(pc$majority_two[[paste0(pr, '.dist')]][, 3]), info = pr)
  }

  # New samples matched by name across blocks; features by name.
  new2 <- new
  new2$metab <- new2$metab[nrow(new2$metab):1, rev(seq_len(ncol(new2$metab)))]
  new2$host  <- cbind(new2$host, extra = 1)
  expect_identical(predict(fit, new2), predict(fit, new))
  new3 <- new
  new3$metab <- new3$metab[, -1]
  expect_warning(predict(fit, new3), '1 of the fit.s 25 features is not in `counts`')

  # Plural messages, data frames, unscaled fits, unnamed features.
  expect_warning(predict(fit, new['micro']), 'Blocks .metab., .host. are not in `counts`, so they are left out')
  new4 <- new; new4$metab <- as.data.frame(new4$metab[, -(1:2)])
  expect_warning(predict(fit, new4), '2 of the fit.s 25 features are not in `counts`')
  fu <- diablo(lapply(bl[2:3], function (x) x[tr, ]), grp[tr], scale = FALSE, n_features = 3)
  expect_identical(length(predict(fu, new[2:3], prediction = 'centroids')), 20L)
  fn <- diablo(lapply(bl[2:3], function (x) unname(x[tr, ])), grp[tr], n_features = 3)
  expect_identical(length(predict(fn, lapply(new[2:3], unname))), 20L)
  df_n <- as.data.frame(fn)
  expect_identical(df_n$feature[1:3], as.character(attr(fn$scores$metab, 'selected')$DIABLO1))
  pdf(NULL); expect_identical(plot(fn, type = 'loadings'), fn); dev.off()

  # Errors.
  expect_error(predict(fit), '`counts` \\(the new samples\\) is required')
  expect_error(predict(fit, new, prediction = 'x'), '`prediction` must be one of')
  expect_error(predict(fit, new, vote = 'x'), '`vote` must be one of')
  expect_error(predict(fit, list(bl$micro)), 'named list of tables')
  expect_error(predict(fit, list(other = bl$micro)), 'blocks the fit doesn\'t: \'other\'')
  expect_error(predict(fit, new, n_axes = 4), '`n_axes` \\(4\\) is more than the fit\'s 3 components')
  expect_error(predict(structure(list(), class = 'ecodive_diablo'), new), 'must be a diablo\\(\\) result')
  bad <- new; bad$host <- bad$host[1:5, ]
  expect_error(predict(fit, bad), 'different samples')
  bad <- lapply(new, unname); bad$host <- bad$host[1:5, ]
  expect_error(predict(fit, bad), 'different numbers of samples')
  bad <- new; colnames(bad$metab) <- paste0('z', 1:25)
  expect_error(predict(fit, bad), 'Block "metab": `counts` has none of the fit\'s features')
  bad <- new; bad$metab <- unname(bad$metab)[, 1:3]
  expect_error(predict(fit, bad), 'has 3 features, but the fit has 25')
  bad <- new; bad$metab[1, 1] <- Inf
  expect_error(predict(fit, bad), 'Block "metab"')
  fit_tmm <- diablo(lapply(bl[1:2], function (x) x[tr, ]), grp[tr], norm = list(micro = 'tmm', metab = 'none'), n_features = 3)
  expect_error(predict(fit_tmm, new[1:2]), 'depends on all the samples together')
  expect_identical(length(predict(fit, lapply(new, unname))), 20L)



  # Tuning: mixOmics' tune.block.splsda() (leave-one-out) and perf(). ====

  cvb  <- ref$cv_blocks
  cvx  <- list(micro = ref$blocks$micro, metab = ref$blocks$metab)
  args <- list(norm = list(micro = 'clr', metab = 'none'), pseudocount = list(micro = 1, metab = NULL))
  tune <- function (...) do.call(diablo_tune, c(list(cvx, grp, n_features = ref$grid, n_axes = 2), args, list(...)))

  for (lo in ref$loo) {
    lbl <- paste(lo$prediction, lo$measure, lo$vote)
    tu  <- tune(prediction = lo$prediction, measure = lo$measure, vote = lo$vote, n_folds = 48, cpus = max_cpus)
    expect_equal(matrix(tu$error$error, ncol = 2), lo$error, tolerance = 1e-12, info = lbl)
    expect_identical(lapply(tu$n_features, unname), lapply(lo$keep, as.integer), info = lbl)
    expect_equal(unname(tu$error_class), lo$error_class, tolerance = 1e-12, info = lbl)
    expect_true(is.na(tu$n_axes))
  }

  # perf(): per-block overall errors, and both votes' overall and balanced
  # errors. The model is "tuned" with one candidate per component, so its
  # `performance` is the fixed model's. Block weights: perf() averages them
  # over all the model's components, so the weighted vote is compared at
  # the last component only.
  pk <- lapply(ref$perf$keep, function (v) as.list(v))
  pf <- lapply(c(overall = 'overall', ber = 'ber'), function (meas)
    do.call(diablo_tune, c(list(cvx, grp, n_features = pk, measure = meas, n_folds = 48), args))$performance )
  fx <- function (df, h, pr, v) df$error[df$component == h & df$prediction == pr & df$vote == v]
  dists <- c(max = 'max.dist', centroids = 'centroids.dist', mahalanobis = 'mahalanobis.dist')
  for (pr in names(dists)) for (h in 1:2) {
    lbl <- paste(pr, h)
    for (b in cvb)
      expect_equal(fx(pf$overall, h, pr, b), ref$perf$blocks[[b]][h, match(pr, names(dists))],
                   tolerance = 1e-12, info = paste(lbl, b))
    expect_equal(fx(pf$overall, h, pr, 'majority'), ref$perf$majority[[dists[[pr]]]][4, h], tolerance = 1e-12, info = lbl)
    expect_equal(fx(pf$ber, h, pr, 'majority'), ref$perf$majority[[dists[[pr]]]][5, h], tolerance = 1e-12, info = lbl)
    if (h == 2) {
      expect_equal(fx(pf$overall, h, pr, 'weighted'), ref$perf$weighted[[dists[[pr]]]][4, h], tolerance = 1e-12, info = lbl)
      expect_equal(fx(pf$ber, h, pr, 'weighted'), ref$perf$weighted[[dists[[pr]]]][5, h], tolerance = 1e-12, info = lbl)
    }
  }

  # Repeated M-fold on shared folds.
  for (mf in ref$mfold) {
    lbl <- paste(mf$prediction, mf$measure, mf$vote)
    tu  <- tune(prediction = mf$prediction, measure = mf$measure, vote = mf$vote, folds = ref$folds, cpus = max_cpus)
    expect_equal(matrix(tu$error$error, ncol = 2), mf$error, tolerance = 1e-12, info = lbl)
    expect_identical(lapply(tu$n_features, unname), lapply(mf$keep, as.integer), info = lbl)
    expect_equal(unname(tu$error_repeats), mf$error_repeats, tolerance = 1e-12, info = lbl)
  }

  # The number of components: mixOmics' choice from its repeats' errors.
  expect_identical(ecodive:::splsda_choose_axes(ref$ncomp$values, 0.01), as.integer(ref$ncomp$ncomp))


  # Tuning: layout, reproducibility, threads.
  tu1 <- tune(n_repeats = 3, n_folds = 3, cpus = 1)
  expect_inherits(tu1, 'ecodive_diablo_tune')
  expect_identical(names(tu1), c('error', 'n_features', 'n_axes', 'error_repeats', 'error_class', 'performance', 'folds'))
  expect_identical(names(tu1$error), c('component', 'micro', 'metab', 'error', 'error_sd'))
  expect_identical(nrow(tu1$error), 12L)
  expect_identical(dim(tu1$folds), c(48L, 3L))
  expect_identical(rownames(tu1$folds), rownames(ref$blocks$micro))
  expect_identical(nrow(tu1$performance), 2L * 3L * 4L)
  expect_true(tu1$n_axes %in% 1:2)
  for (cpus in unique(c(2L, max_cpus)))
    expect_identical(tune(n_repeats = 3, n_folds = 3, cpus = cpus), tu1, info = cpus)
  expect_false(identical(tune(n_repeats = 3, n_folds = 3, seed = 1, cpus = 1)$folds, tu1$folds))

  # The folds: stratified, as splsda_tune()'s.
  st <- splsda_tune(ref$blocks$metab, grp, n_features = 2, n_axes = 1, n_folds = 3, n_repeats = 3)
  expect_identical(unname(tu1$folds), unname(st$folds))

  # folds as a vector, or a column of data.
  meta <- data.frame(grp = grp, fold = ref$folds[, 1], row.names = rownames(ref$blocks$micro))
  ta <- do.call(diablo_tune, c(list(cvx, 'grp', meta, n_features = ref$grid, n_axes = 1, folds = 'fold'), args))
  tb <- do.call(diablo_tune, c(list(cvx, grp, n_features = ref$grid, n_axes = 1, folds = ref$folds[, 1]), args))
  expect_identical(ta$error, tb$error)
  expect_identical(unname(ta$folds), unname(tb$folds))

  # A single grid for every block.
  tc <- diablo_tune(lapply(cvx, identity)[2:1], grp, n_features = c(2, 4), n_axes = 1, n_folds = 4,
                    n_repeats = 1, norm = c('none', 'clr'), pseudocount = list(NULL, 1))
  expect_identical(nrow(tc$error), 4L)
  expect_identical(names(tc$n_features), c('metab', 'micro'))
  td <- diablo_tune(cvx[2], grp, n_features = 3, n_folds = 4, n_repeats = 1)
  expect_identical(ncol(td$error_repeats), 2L)

  # Components that a fold can't fit count as errors.
  tl <- suppressWarnings(diablo_tune(lin, grp, n_features = 1, n_axes = 3, n_folds = 4, n_repeats = 1))
  expect_identical(tl$error$error[tl$error$component == 3], 1)
  expect_error(diablo_tune(cvx, grp, n_features = list(micro = list(2, 3, 4), metab = 2), n_axes = 2),
               '`n_features` has 3 grids for block "micro"')
  expect_error(diablo_tune(cvx), 'groups')

  # Tuning errors.
  expect_error(tune(alpha = 2), '`alpha` must be a number between 0 and 1')
  expect_error(tune(seed = 1.5), '`seed` must be a whole number')
  expect_error(tune(n_folds = 100), '`n_folds` \\(100\\) must be at most the number of samples \\(48\\)')
  expect_error(tune(folds = matrix(1, 3, 1)), '`folds` must have one row per sample \\(48\\)')
  expect_error(tune(folds = matrix(0L, 48, 0)), 'at least one column')
  expect_error(tune(folds = c(NA, rep(1:2, 47))[1:48]), 'must not contain NAs')
  expect_error(tune(folds = rep(1, 48)), 'at least two folds')
  expect_error(tune(folds = c(1, rep(2, 47))), 'Fold 2 leaves fewer than two training samples')
  expect_error(tune(measure = 'x'), '`measure` must be one of')
  expect_error(diablo_tune(cvx, grp, norm = list(micro = 'tmm', metab = 'none')), 'Block "micro": `norm = "tmm"`')

  # mahalanobis on a singular covariance: no group (an error), not a stop.
  sing <- diablo_tune(list(a = cbind(x = rep(1:2, 24) + 0, y = rep(1:2, 24) * 2 + 0), b = ref$blocks$metab),
                      grp, n_features = 1, n_axes = 2, prediction = 'mahalanobis', n_folds = 4, n_repeats = 1)
  expect_true(all(is.finite(sing$error$error)))



  # Errors and messages of diablo(). ====

  bl <- ref$blocks
  expect_error(diablo(bl$micro, grp), 'must be a list of tables')
  expect_error(diablo(list(), grp), 'must be a list of tables')
  expect_error(diablo(stats::setNames(bl[1:2], c('a', '')), grp), 'must be named \\(or none\\)')
  expect_error(diablo(stats::setNames(bl[1:2], c('a', 'a')), grp), 'unique; \'a\' is repeated')
  expect_error(diablo(stats::setNames(bl[1:2], c('a', 'Y')), grp), '"Y" is reserved')
  expect_error(diablo(list(a = bl$micro, b = bl$metab[1:40, ]), grp), 'Blocks "a" and "b" have different samples')
  expect_error(diablo(list(a = unname(bl$micro), b = unname(bl$metab)[1:40, ]), grp), 'different numbers of samples \\(48, 40\\)')
  dupn <- bl$metab; rownames(dupn)[2] <- rownames(dupn)[1]
  expect_error(diablo(list(a = bl$micro, b = dupn), grp), 'Block "b" has repeated sample names')
  expect_error(diablo(list(a = dupn, b = bl$micro), grp), 'Block "a" has repeated sample names')
  na <- bl$metab; na[3, 3] <- NA
  expect_error(diablo(list(a = bl$micro, b = na), grp), 'Block "b": `counts` must not contain NA')
  expect_error(diablo(list(a = bl$micro, b = bl$metab), grp, norm = list(a = 'none', b = 'clr')),
               'Block "b": `counts` contains negative values; cannot perform CLR')
  expect_error(diablo(list(a = bl$micro, b = bl$metab), grp, norm = list(a = 'none', b = 3)), 'Block "b": `norm` must be one of')
  expect_error(diablo(list(a = bl$micro, b = bl$metab), grp, scale = list(TRUE, 'x')), 'Block "b": `scale` must be TRUE or FALSE')
  expect_error(diablo(list(a = bl$micro, b = bl$metab), grp, margin = list(1, 3)), 'Block "b"')
  expect_error(diablo(list(a = bl$micro, b = bl$metab[1, , drop = FALSE]), grp[1]), 'at least 2 samples')
  expect_warning(diablo(list(a = bl$micro, b = bl$metab), grp, norm = list(a = 'clr', b = 'none')), 'Block "a":')
  expect_error(diablo(bl, grp, norm = list(micro = 'clr', metab = 'none')), '`norm` must have one value per block')
  expect_error(diablo(bl, grp, norm = c('clr', 'none')), '`norm` must have one value, or one per block \\(3\\)')
  expect_error(diablo(bl, grp, n_features = list(1, 2, c(1, 2, 3)), n_axes = 2),
               '`n_features` has 3 values for block "host"')
  expect_error(diablo(bl, grp, n_features = 0), '`n_features` must be whole numbers of at least 1')
  expect_error(diablo(bl, grp, design = 2), '`design` must be between 0 and 1')
  expect_error(diablo(bl, grp, design = 'x'), '`design` must be one of')
  expect_error(diablo(bl, grp, design = TRUE), '`design` must be a number between 0 and 1')
  expect_error(diablo(bl, grp, design = diag(2)), 'must be a 3 x 3 matrix')
  expect_error(diablo(bl, grp, design = matrix(c(0, .1, .2, .3, 0, .1, .2, .1, 0), 3)), 'must be symmetric')
  expect_error(diablo(bl, grp, design = matrix(c(0, -1, 0, -1, 0, 0, 0, 0, 0), 3)), 'between 0 and 1')
  dmb <- matrix(0, 3, 3, dimnames = list(letters[1:3], letters[1:3]))
  expect_error(diablo(bl, grp, design = dmb), 'row and column names must be the blocks')
  expect_error(diablo(bl, grp, tol = 0), '`tol` must be a number greater than 0')
  expect_error(diablo(bl, grp, max_iters = 0), '`max_iters` must be a whole number of at least 1')
  expect_error(diablo(bl, grp[1:5]), '')
  expect_error(diablo(bl, rep('a', 48)), 'at least two different values')
  expect_error(diablo(bl, replace(grp, 1, NA)), '')



  # print(), as.data.frame() and plot(). ====

  cs  <- case('three')
  res <- fit_case(cs)
  out <- capture.output(print(res))
  expect_true(grepl('DIABLO \\(Block Sparse PLS-DA\\): 3 blocks, 48 samples, 3 groups, 2 components', out[[1]]))
  expect_true(any(grepl('Design: 0.1 between blocks', out)))
  rm4 <- diablo(bl, grp, n_features = 4, design = ecodive:::diablo_design(dmx, names(bl))[1:3, 1:3])
  expect_true(any(grepl('Design \\(1 with the groups\\)', capture.output(print(rm4)))))
  expect_identical(length(capture.output(print(diablo(bl[1], grp, n_features = 3)))), 3L)

  df <- as.data.frame(res)
  expect_identical(names(df), c('block', 'component', 'feature', 'weight'))
  expect_identical(nrow(df), as.integer(sum(unlist(cs$keep))))
  expect_identical(df$feature[df$block == 'micro' & df$component == 'DIABLO1'],
                   attr(res$scores$micro, 'selected')$DIABLO1)

  pdf(NULL)
  expect_identical(plot(res), res)
  expect_identical(plot(res, type = 'diablo', axis = 2, legend = NULL), res)
  expect_identical(plot(res, type = 'diablo'), res)
  expect_identical(plot(res, type = 'variables', blocks = 1:2), res)
  expect_identical(plot(res, type = 'loadings', axis = 2, col = c('red', 'blue', 'green')), res)
  expect_identical(plot(res, type = 'circos', cutoff = 0.3), res)
  expect_identical(plot(res, type = 'circos', axis = 1, blocks = c('host', 'micro'), col = 1:3), res)
  expect_identical(plot(res, type = 'samples', axes = c(2, 1), blocks = 'metab', main = 'x', col = 2:4), res)
  r1 <- diablo(bl[2:3], grp, n_features = 3, n_axes = 1)
  expect_identical(plot(r1), r1)
  expect_identical(plot(r1, type = 'circos', cutoff = 1), r1)
  expect_error(plot(r1, type = 'variables'), 'needs at least two components')
  expect_error(plot(res, type = 'diablo', blocks = 'micro'), 'needs at least two blocks')
  expect_error(plot(res, type = 'x'), '`type` must be one of')
  expect_error(plot(res, blocks = 'x'), '`blocks` must name blocks')
  expect_error(plot(res, axes = c(1, 5)), '`axes` must be two component numbers from 1 to 2')
  expect_error(plot(res, type = 'variables', axes = 3), '`axes` must be two component numbers')
  expect_error(plot(res, type = 'loadings', axis = 3), '`axis` must be a component number from 1 to 2')
  expect_error(plot(res, type = 'circos', axis = 3), '`axis` must be component numbers')
  expect_error(plot(res, type = 'circos', cutoff = 2), '`cutoff` must be a number between 0 and 1')
  expect_identical(plot(tu1), tu1)
  tpc <- diablo_tune(cvx, grp, n_features = list(micro = list(c(2, 5), 3), metab = list(4, c(2, 6))),
                     norm = c('clr', 'none'), pseudocount = list(1, NULL), n_folds = 4, n_repeats = 1)
  expect_identical(nrow(tpc$error), 4L)
  expect_identical(plot(tpc), tpc)
  dev.off()

  out <- capture.output(print(tu1))
  expect_true(grepl('DIABLO tuning: 2 components, 3 folds, 3 repeats; balanced error rate, "max" prediction, weighted vote', out[[1]]))
  expect_true(any(grepl('Number of components: [12]', out)))
  expect_true(any(grepl('not chosen', capture.output(print(tune(n_folds = 4, n_repeats = 1))))))
  t1 <- do.call(diablo_tune, c(list(cvx, grp, n_features = ref$grid, n_axes = 1, n_folds = 2, n_repeats = 1,
                                    measure = 'overall'), args))
  out <- capture.output(print(t1))
  expect_true(grepl('1 component, 2 folds, 1 repeat; overall error rate', out[[1]]))
  pdf(NULL); expect_identical(plot(t1), t1); dev.off()
  expect_true(grepl('1 component$', capture.output(print(r1))[[1]]))

#})
