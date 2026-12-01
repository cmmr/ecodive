# Writes tests/full/expected/splsda.rds: inputs and reference results for
# test-splsda.r, so that the tests need no reference package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/splsda.r
#
# Reference: mixOmics (GPL; outputs only, never its source), 6.26.0
# (Bioconductor 3.18, the newest for R 4.3, as available where these
# fixtures were made), run on the normalized table:
#
#   fit       splsda(x, groups, ncomp, keepX, scale, tol, max.iter):
#             variates$X, loadings$X, prop_expl_var$X, iter, and
#             selectVar()'s features for each component.
#   predict   predict(fit, newdata, dist = 'all') of a train / test split:
#             variates, predict (the dummy matrix per component) and class.
#   loo       tune.splsda(validation = 'loo'): error.rate, choice.keepX and
#             error.rate.class, for max.dist, centroids.dist and
#             mahalanobis.dist, BER and overall. Leave-one-out folds need no sharing.
#   mfold     Repeated M-fold cross-validation on shared folds (stored
#             here; the tests pass them as splsda_tune()'s `folds`):
#             tune.splsda()'s procedure (Rohart et al. 2017) run with
#             mixOmics' splsda() and predict() on each fold, since
#             tune.splsda() draws its own folds.
#   ncomp     tune.splsda(validation = 'Mfold', nrepeat = 5): the error of
#             each repeat with the chosen keepX (choice.ncomp$values) and
#             the number of components chosen (choice.ncomp$ncomp).
#
# Each fit case holds:
#   name, counts, groups      The table (samples in rows) and its groups.
#   norm, pseudocount, scale  splsda()'s arguments; mixOmics gets the table
#                             after the same normalization, in base R.
#   keep, k, tol, max_iters   splsda()'s n_features, n_axes, tol, max_iters
#                             (mixOmics' max.iter is max_iters - 1).
#   expected                  mixOmics' results.

suppressMessages({ library(vegan); library(mixOmics) })
stopifnot(packageVersion('mixOmics') == '6.26.0')

data(dune, dune.env)
dune <- as.matrix(dune)

set.seed(20261130)
n   <- 110
big <- matrix(rpois(n * 40, 3) * rbinom(n * 40, 1, 0.4), n, 40)
dimnames(big) <- list(sprintf('S%03d', seq_len(n)), sprintf('F%02d', 1:40))
site <- factor(sample(c('a', 'b', 'c'), n, TRUE))
big[site == 'b', 2:6] <- big[site == 'b', 2:6] + 2
big[site == 'c', 7:9] <- big[site == 'c', 7:9] + 3


# The normalizations, in base R.
transform <- function (m, norm, pseudocount = NULL) {
  m <- m + 0
  switch(
    EXPR      = norm,
    none      = m,
    hellinger = sqrt(m / rowSums(m)),
    clr       = { l <- log(m + pseudocount); l - rowMeans(l) } )
}

# dune with a copy of the species whose weight is largest on component 1:
# the two tie, and keepX = 1 keeps both.
dup <- cbind(dune, Dup = dune[, 'Poatriv'])

cs <- function (name, counts, groups, keep, k, norm = 'none', scale = TRUE,
                pseudocount = NULL, tol = 1e-6, max_iters = 101L) {
  x <- transform(counts, norm, pseudocount)
  m <- suppressWarnings(mixOmics::splsda(
    x, groups, ncomp = k, keepX = rep_len(keep, k), scale = scale, tol = tol,
    max.iter = max_iters - 1L ))
  list(
    name = name, counts = counts, groups = groups, keep = keep, k = k,
    norm = norm, pseudocount = pseudocount, scale = scale, tol = tol,
    max_iters = max_iters,
    expected = list(
      scores   = unname(as.matrix(m$variates$X)),
      weights  = unname(as.matrix(m$loadings$X)),
      prop     = unname(m$prop_expl_var$X),
      iter     = as.integer(m$iter),
      selected = lapply(seq_len(k), function (a) selectVar(m, comp = a)$name) ))
}

cases <- list(
  cs('dune_mgmt',      dune, dune.env$Management, c(5, 8, 3), 3),
  cs('dune_tight',     dune, dune.env$Management, c(5, 8, 3), 3, tol = 1e-15, max_iters = 10001L),
  cs('dune_one',       dune, dune.env$Management, 1, 2),
  cs('dune_all',       dune, dune.env$Management, 30, 3, tol = 1e-15, max_iters = 10001L),
  cs('dune_hellinger', dune, dune.env$Management, c(4, 6), 2, norm = 'hellinger', scale = FALSE),
  cs('dune_clr',       dune, dune.env$Moisture, 10, 4, norm = 'clr', pseudocount = 1),
  cs('dune_tie',       dup,  dune.env$Management, 1, 1, tol = 1e-15, max_iters = 10001L),
  cs('dune_unconv',    dune, dune.env$Management, c(5, 8, 3), 3, max_iters = 3L),
  cs('big_site',       big,  site, c(3, 5, 8, 10, 4), 5) )


# Predictions: a train / test split of dune.
train <- c(1:5, 7:12, 14:20)
m <- mixOmics::splsda(dune[train, ], dune.env$Management[train], ncomp = 3, keepX = c(5, 8, 3))
pm <- suppressWarnings(predict(m, dune[-train, ], dist = 'all'))
predict_dune <- list(
  train    = train,
  keep     = c(5, 8, 3),
  scores   = unname(pm$variates),
  dummy    = unname(pm$predict),
  max      = unname(pm$class$max.dist),
  centroids = unname(pm$class$centroids.dist),
  mahalanobis = unname(pm$class$mahalanobis.dist) )

# A larger test set for the class rules.
set.seed(3)
p_big  <- 30
g4     <- factor(rep(letters[1:4], length.out = 200))
mu     <- matrix(rexp(p_big, 0.2), 4, p_big, byrow = TRUE)
mu[2, 1:5] <- mu[2, 1:5] * 3; mu[3, 6:10] <- mu[3, 6:10] * 3; mu[4, 11:14] <- mu[4, 11:14] * 3
x4     <- matrix(rpois(200 * p_big, mu[as.integer(g4), ]), 200, p_big)
dimnames(x4) <- list(paste0('S', 1:200), paste0('F', 1:p_big))
m  <- mixOmics::splsda(x4[1:60, ], g4[1:60], ncomp = 3, keepX = c(4, 4, 4))
pm <- predict(m, x4[61:200, ], dist = 'all')
predict_big <- list(
  counts = x4, groups = g4, keep = 4,
  max       = unname(pm$class$max.dist),
  centroids = unname(pm$class$centroids.dist),
  mahalanobis = unname(pm$class$mahalanobis.dist) )


# Cross-validation data: 30 samples in groups of 14, 10 and 6.
set.seed(7)
mu  <- matrix(rexp(25, 0.2), 3, 25, byrow = TRUE)
mu[2, 1:5] <- mu[2, 1:5] * 3; mu[3, 6:10] <- mu[3, 6:10] * 3
cvg <- factor(rep(c('a', 'b', 'c'), length.out = 30))
cvx <- matrix(rpois(30 * 25, mu[as.integer(cvg), ]), 30, 25)
cvx[, 1:10] <- rpois(300, 3)
dimnames(cvx) <- list(paste0('S', 1:30), paste0('F', 1:25))
cvg <- factor(rep(c('a', 'b', 'c'), c(14, 10, 6)))
grid <- c(2, 5, 10)

loo <- list()
for (dist in c('max.dist', 'centroids.dist', 'mahalanobis.dist')) for (meas in c('BER', 'overall')) {
  set.seed(1)
  tu <- suppressMessages(tune.splsda(
    cvx, cvg, ncomp = 3, test.keepX = grid, validation = 'loo', dist = dist, measure = meas ))
  loo[[paste(dist, meas)]] <- list(
    prediction = sub('.dist', '', dist, fixed = TRUE), measure = tolower(meas),
    error = unname(tu$error.rate), keep = unname(tu$choice.keepX),
    error_class = unname(tu$error.rate.class) )
}


# Repeated M-fold on shared folds: tune.splsda()'s procedure with mixOmics'
# own fit and prediction. Stratified folds, drawn here.
set.seed(11)
n_rep <- 3
folds <- vapply(seq_len(n_rep), function (r) {
  f <- integer(30)
  for (l in levels(cvg)) {
    i <- which(cvg == l)
    f[i] <- sample(rep_len(1:4, length(i)))
  }
  f
}, integer(30))

mfold_run <- function (dist, measure) {
  chosen <- integer(0)
  err <- list(); reps <- matrix(NA_real_, n_rep, 3)
  for (h in 1:3) {
    e <- matrix(NA_real_, length(grid), n_rep)
    for (c in seq_along(grid)) for (r in seq_len(n_rep)) {
      pred <- character(30)
      for (f in 1:4) {
        te <- which(folds[, r] == f)
        m  <- suppressWarnings(mixOmics::splsda(
          cvx[-te, ], cvg[-te], ncomp = h, keepX = c(chosen, grid[c]) ))
        pm <- suppressWarnings(predict(m, cvx[te, , drop = FALSE], dist = dist))
        pred[te] <- pm$class[[dist]][, h]
      }
      wrong <- pred != as.character(cvg)
      e[c, r] <- if (measure == 'overall') mean(wrong) else mean(tapply(wrong, cvg, mean))
    }
    me <- rowMeans(e)
    best <- which.min(me)
    chosen <- c(chosen, grid[best])
    err[[h]] <- me
    reps[, h] <- e[best, ]
  }
  list(prediction = sub('.dist', '', dist, fixed = TRUE), measure = measure,
       error = do.call(cbind, err), keep = chosen, error_repeats = reps)
}
mfold <- list(
  max_ber       = mfold_run('max.dist', 'ber'),
  centroids_all = mfold_run('centroids.dist', 'overall'),
  maha_ber      = mfold_run('mahalanobis.dist', 'ber') )


# The number of components: mixOmics' choices from its repeats' errors.
ncomp <- list()
for (sd in c(2, 6, 10, 12, 13)) {
  set.seed(sd)
  g  <- factor(rep(letters[1:4], length.out = 36))
  mu <- matrix(rexp(30, 0.2), 4, 30, byrow = TRUE)
  mu[2, 1:5] <- mu[2, 1:5] * 3; mu[3, 6:10] <- mu[3, 6:10] * 3; mu[4, 11:14] <- mu[4, 11:14] * 3
  x  <- matrix(rpois(36 * 30, mu[as.integer(g), ]), 36, 30)
  x[, 1:6] <- rpois(36 * 6, 4)
  set.seed(sd)
  tu <- suppressMessages(tune.splsda(
    x, g, ncomp = 4, test.keepX = c(3, 8, 15), folds = 3, nrepeat = 5,
    dist = 'max.dist', measure = 'BER' ))
  ncomp[[length(ncomp) + 1]] <- list(
    values = unname(as.matrix(tu$choice.ncomp$values)), ncomp = tu$choice.ncomp$ncomp )
}


saveRDS(
  list(
    cases   = cases,
    predict = predict_dune,
    predict_big = predict_big,
    cv      = list(counts = cvx, groups = cvg, grid = grid, loo = loo,
                   folds = folds, mfold = mfold),
    ncomp   = ncomp ),
  file.path('tests', 'full', 'expected', 'splsda.rds'),
  version = 2 )
