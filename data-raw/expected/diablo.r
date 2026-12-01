# Writes tests/full/expected/diablo.rds: inputs and reference results for
# test-diablo.r, so that the tests need no reference package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/diablo.r
#
# Reference: mixOmics (AGPL-3; outputs only, never its source), 6.26.0
# (Bioconductor 3.18, the newest for R 4.3, as available where these
# fixtures were made), run on the normalized tables:
#
#   fit       block.splsda(X, Y, ncomp, keepX, design, scale, tol, max.iter):
#             variates, loadings, prop_expl_var, weights, iter, and
#             selectVar()'s features for each component; for the first
#             case also circosPlot()'s similarity matrix and plotVar()'s
#             coordinates.
#   predict   predict(fit, newdata) of a train / test split, all distances:
#             variates, predict (dummy), class, MajorityVote, WeightedVote;
#             and with a block missing from newdata.
#   loo       tune.block.splsda(validation = 'loo'): error.rate,
#             choice.keepX, error.rate.class; and perf(validation = 'loo')
#             of the chosen model: error rates per block, MajorityVote and
#             WeightedVote.
#   mfold     Repeated M-fold cross-validation on shared folds (stored
#             here; the tests pass them as diablo_tune()'s `folds`):
#             tune.block.splsda()'s procedure run with mixOmics'
#             block.splsda() and predict() on each fold, since
#             tune.block.splsda() draws its own folds.
#   ncomp     tune.block.splsda(validation = 'Mfold', nrepeat = 3):
#             choice.ncomp's errors per repeat and choice.
#
# Each fit case holds:
#   name, use                 The blocks used (of `blocks`; groups `groups`).
#   norm, pseudocount, scale  diablo()'s per-block arguments; mixOmics gets
#                             the tables after the same normalization.
#   keep, k, design, tol,     diablo()'s n_features, n_axes, design, tol,
#   max_iters                 max_iters (mixOmics' max.iter is max_iters - 1).
#   expected                  mixOmics' results, and `aligned`: whether its
#                             starting vectors had diablo()'s signs (then
#                             the iterations are the same, not only their
#                             fixed point).

suppressMessages(library(mixOmics))
stopifnot(packageVersion('mixOmics') == '6.26.0')


# Three blocks on 48 samples in groups of 20, 16 and 12: counts (a
# microbiome), and two blocks of continuous values, partly driven by it.
set.seed(20261201)
n   <- 48
grp <- factor(rep(c('ctrl', 'dis', 'rec'), c(20, 16, 12)))
gi  <- as.integer(grp)
sam <- sprintf('S%02d', seq_len(n))

mu    <- matrix(rexp(40, 0.25), 3, 40, byrow = TRUE)
mu[2, 1:6]  <- mu[2, 1:6] * 3
mu[3, 7:10] <- mu[3, 7:10] * 4
micro <- matrix(rpois(n * 40, mu[gi, ]) * rbinom(n * 40, 1, 0.7), n, 40,
                dimnames = list(sam, sprintf('otu%02d', 1:40)))

lat   <- log1p(micro[, 1:5]) %*% matrix(rnorm(5 * 3), 5, 3)
metab <- matrix(rnorm(n * 25), n, 25, dimnames = list(sam, sprintf('met%02d', 1:25)))
metab[, 1:3] <- metab[, 1:3] + lat
metab[, 4:6] <- metab[, 4:6] + 1.5 * (gi == 3)

host <- matrix(rnorm(n * 30), n, 30, dimnames = list(sam, sprintf('gene%02d', 1:30)))
host[, 1:4] <- host[, 1:4] + 1.2 * (gi == 2) + 0.5 * lat[, 1]

blocks <- list(micro = micro, metab = metab, host = host)


# The normalizations, in base R.
transform <- function (m, norm, pseudocount = NULL) {
  m <- m + 0
  switch(
    EXPR      = norm,
    none      = m,
    hellinger = sqrt(m / rowSums(m)),
    clr       = { l <- log(m + pseudocount); l - rowMeans(l) } )
}

norm_all <- function (bl, norm, pc)
  lapply(names(bl), function (b) transform(bl[[b]], norm[[b]], pc[[b]])) |>
    stats::setNames(names(bl))

NORM <- list(micro = 'clr', metab = 'none', host = 'none')
PC   <- list(micro = 1, metab = NULL, host = NULL)


cs <- function (name, use, keep, k, design = 0.1, scale = TRUE, tol = 1e-6,
                max_iters = 101L, extra = FALSE, norm = NORM[use], pc = PC[use]) {
  bl <- blocks[use]
  x  <- norm_all(bl, norm, pc)
  m  <- suppressWarnings(mixOmics::block.splsda(
    x, grp, ncomp = k, keepX = lapply(keep[use], rep_len, k), design = design,
    scale = scale, tol = tol, max.iter = max_iters - 1L ))
  exp <- list(
    scores   = lapply(m$variates[use], function (v) unname(as.matrix(v))),
    weights  = lapply(m$loadings[use], function (v) unname(as.matrix(v))),
    y_scores = unname(as.matrix(m$variates$Y)),
    y_weights = unname(as.matrix(m$loadings$Y)),
    prop     = lapply(m$prop_expl_var[use], unname),
    block_weights = unname(as.matrix(m$weights)),
    design   = unname(m$design),
    iter     = as.integer(m$iter),
    selected = lapply(use, function (b) lapply(seq_len(k), function (a)
      selectVar(m, comp = a, block = b)[[b]]$name)) |> stats::setNames(use) )
  # Whether LAPACK's starting singular vectors (svd() of each deflated
  # block's cross-product with Y, as mixOmics' init = "svd") all point the
  # way of the first block's, as diablo() aligns them: then both start
  # from the same vectors and run the same iterations.
  Xd <- lapply(m$X[use], function (v) v)
  Yd <- m$ind.mat
  al <- TRUE
  for (h in seq_len(k)) {
    v1 <- svd(crossprod(Xd[[1]], Yd))$v[, 1]
    for (q in seq_along(use)) if (sum(svd(crossprod(Xd[[q]], Yd))$v[, 1] * v1) < 0) al <- FALSE
    D <- 0
    for (q in seq_along(use)) {
      t <- m$variates[[use[[q]]]][, h]
      D <- D + t %*% crossprod(t, Yd) / sum(t^2)
      Xd[[q]] <- Xd[[q]] - t %*% crossprod(t, Xd[[q]]) / sum(t^2)
    }
    Yd <- Yd - D / length(use)
  }
  exp$aligned <- al

  if (extra) {
    grDevices::pdf(NULL)
    cp <- circosPlot(m, cutoff = 0.7)
    pv <- plotVar(m, style = 'graphics', plot = TRUE)
    grDevices::dev.off()
    exp$circos <- unclass(cp)[, ]
    exp$plotvar <- data.frame(block = pv$Block, feature = pv$names, x = pv$x, y = pv$y)
  }
  list(
    name = name, use = use, keep = keep[use], k = k,
    norm = norm, pseudocount = pc, scale = scale, design = design,
    tol = tol, max_iters = max_iters, expected = exp )
}

K1 <- list(micro = c(8, 4), metab = c(5, 5), host = c(6, 3))
K2 <- list(micro = c(3, 12, 6), metab = c(2, 9, 4), host = c(10, 2, 5))
dm <- matrix(c(0, 0.2, 0.5, 0.2, 0, 0.8, 0.5, 0.8, 0), 3, 3,
             dimnames = list(names(blocks), names(blocks)))

# The iterations stop on the change in the weights, so fits that start
# from differently signed vectors (see `aligned`) stop at slightly different
# points: those cases use tol = 1e-24, which converges fully.
TIGHT <- 1e-24
cases <- list(
  cs('three',       names(blocks), K1, 2, extra = TRUE, tol = TIGHT, max_iters = 2001L),
  cs('three_full',  names(blocks), K2, 3, design = 1, tol = TIGHT, max_iters = 2001L),
  cs('two_null',    c('micro', 'metab'), list(micro = 40, metab = 25), 2, design = 0),
  cs('matrix',      names(blocks), K2, 3, design = dm, tol = TIGHT, max_iters = 2001L),
  cs('one',         'micro', list(micro = c(6, 3)), 2),
  cs('unscaled',    c('micro', 'host'), K1, 2, scale = FALSE, tol = TIGHT, max_iters = 2001L,
     norm = list(micro = 'hellinger', host = 'none'), pc = list(micro = NULL, host = NULL)),
  cs('unconverged', c('micro', 'metab'), K2, 3, design = 1, max_iters = 3L) )


# Predictions: a train / test split, every distance and vote.
train <- c(1:12, 21:30, 37:42)
xn    <- norm_all(blocks, NORM, PC)
m  <- mixOmics::block.splsda(
  lapply(xn, function (x) x[train, ]), grp[train], ncomp = 3,
  keepX = list(micro = c(6, 3, 4), metab = c(4, 4, 2), host = c(5, 2, 3)), design = 0.1,
  tol = TIGHT, max.iter = 2000 )
pm <- predict(m, lapply(xn, function (x) x[-train, ]))
pm2 <- suppressWarnings(predict(m, lapply(xn[c('micro', 'host')], function (x) x[-train, ])))
cl <- function (p, d) lapply(p$class[[d]], unname)
predict_case <- list(
  train  = train,
  keep   = list(micro = c(6, 3, 4), metab = c(4, 4, 2), host = c(5, 2, 3)),
  scores = lapply(pm$variates, function (v) unname(v)),
  dummy  = lapply(pm$predict, function (v) unname(v)),
  class  = lapply(c(max = 'max.dist', centroids = 'centroids.dist', mahalanobis = 'mahalanobis.dist'),
                  function (d) cl(pm, d)),
  majority = lapply(pm$MajorityVote, unname),
  weighted = lapply(pm$WeightedVote, unname),
  weighted_two = lapply(pm2$WeightedVote, unname),
  majority_two = lapply(pm2$MajorityVote, unname) )


# Cross-validation: two blocks, smaller grids.
cvb  <- c('micro', 'metab')
cvx  <- xn[cvb]
grid <- list(micro = c(3, 8, 20), metab = c(2, 6))

loo <- list()
for (run in list(
    list(dist = 'max.dist', meas = 'BER', weighted = TRUE),
    list(dist = 'centroids.dist', meas = 'overall', weighted = TRUE),
    list(dist = 'mahalanobis.dist', meas = 'BER', weighted = FALSE))) {
  tu <- suppressMessages(tune.block.splsda(
    cvx, grp, ncomp = 2, test.keepX = grid, validation = 'loo', dist = run$dist,
    measure = run$meas, weighted = run$weighted, design = 0.1 ))
  nm <- paste(run$dist, run$meas, run$weighted)
  loo[[nm]] <- list(
    prediction = sub('.dist', '', run$dist, fixed = TRUE), measure = tolower(run$meas),
    vote = if (run$weighted) 'weighted' else 'majority',
    error = unname(tu$error.rate), keep = lapply(tu$choice.keepX, unname),
    error_class = unname(do.call(cbind, tu$error.rate.class)) )
}

# perf() of one model, leave-one-out.
pk <- list(micro = c(8, 3), metab = c(2, 6))
pf <- suppressMessages(perf(
  mixOmics::block.splsda(cvx, grp, ncomp = 2, keepX = pk, design = 0.1),
  validation = 'loo' ))
perf_case <- list(
  keep     = pk,
  blocks   = lapply(pf$error.rate, unname),
  majority = lapply(pf$MajorityVote.error.rate, unname),
  weighted = lapply(pf$WeightedVote.error.rate, unname) )


# Repeated M-fold on shared folds: tune.block.splsda()'s procedure with
# mixOmics' own fit and prediction. Stratified folds, drawn here.
set.seed(11)
n_rep <- 2
folds <- vapply(seq_len(n_rep), function (r) {
  f <- integer(n)
  for (l in levels(grp)) {
    i <- which(grp == l)
    f[i] <- sample(rep_len(1:4, length(i)))
  }
  f
}, integer(n))

combos <- expand.grid(grid, KEEP.OUT.ATTRS = FALSE)
mfold_run <- function (dist, measure, vote) {
  chosen <- lapply(cvb, function (b) integer(0)) |> stats::setNames(cvb)
  err <- list(); reps <- matrix(NA_real_, n_rep, 2)
  for (h in 1:2) {
    e <- matrix(NA_real_, nrow(combos), n_rep)
    for (c in seq_len(nrow(combos))) for (r in seq_len(n_rep)) {
      pred <- character(n)
      for (f in 1:4) {
        te <- which(folds[, r] == f)
        kx <- lapply(cvb, function (b) c(chosen[[b]], combos[c, b])) |> stats::setNames(cvb)
        m  <- suppressWarnings(mixOmics::block.splsda(
          lapply(cvx, function (x) x[-te, ]), grp[-te], ncomp = h, keepX = kx, design = 0.1 ))
        pm <- suppressWarnings(predict(m, lapply(cvx, function (x) x[te, , drop = FALSE])))
        v  <- if (vote == 'weighted') pm$WeightedVote else pm$MajorityVote
        pred[te] <- v[[dist]][, h]
      }
      wrong <- is.na(pred) | pred != as.character(grp)
      e[c, r] <- if (measure == 'overall') mean(wrong) else mean(tapply(wrong, grp, mean))
    }
    me <- rowMeans(e)
    best <- which.min(me)
    for (b in cvb) chosen[[b]] <- c(chosen[[b]], combos[best, b])
    err[[h]] <- me
    reps[, h] <- e[best, ]
  }
  list(prediction = sub('.dist', '', dist, fixed = TRUE), measure = measure, vote = vote,
       error = do.call(cbind, err), keep = chosen, error_repeats = reps)
}
mfold <- list(
  max_ber      = mfold_run('max.dist', 'ber', 'weighted'),
  centroids_ov = mfold_run('centroids.dist', 'overall', 'majority') )


# The number of components: mixOmics' choice from its repeats' errors.
set.seed(5)
tn <- suppressMessages(tune.block.splsda(
  cvx, grp, ncomp = 3, test.keepX = list(micro = c(3, 8), metab = c(2, 6)),
  validation = 'Mfold', folds = 4, nrepeat = 3, dist = 'centroids.dist', design = 0.1 ))
ncomp <- list(values = unname(tn$choice.ncomp$values), ncomp = tn$choice.ncomp$ncomp)


ref <- list(
  mixomics = as.character(packageVersion('mixOmics')),
  blocks = blocks, groups = grp,
  cases = cases, predict = predict_case, cv_blocks = cvb, grid = grid,
  loo = loo, perf = perf_case, folds = folds, mfold = mfold, ncomp = ncomp )

saveRDS(ref, 'tests/full/expected/diablo.rds', version = 2)
