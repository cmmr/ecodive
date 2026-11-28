# Writes the input tables and SpiecEasi's outputs for the reference
# comparisons of spiec_easi_mb() and spiec_easi_glasso() into
# data-raw/expected/spiec_easi/. Then run data-raw/expected/spiec_easi.py
# (scikit-learn's outputs) and data-raw/expected/spiec_easi.r (folds
# everything into the fixtures).
#
# Run from the package root, with SpiecEasi 1.1.2 (GPL; output only,
# installed from the jsDelivr mirror of github.com/zdk123/SpiecEasi, tag
# 1.1.1) and its CRAN dependencies huge 2.0.1 and pulsar 0.3.14 installed:
#
#     Rscript data-raw/expected/spiec_easi_refs.r
#
# StARS draws its subsamples with R's RNG inside pulsar. To compare
# selections exactly, each run calls pulsar() itself, with the same
# arguments as spiec.easi() and a wrapper around SpiecEasi's estimator that
# records the rows of each subsample it is given; spiec.easi() is run too,
# and its StARS summary must be identical. The recorded subsamples are
# given to ecodive's internal spiec_easi_details(subsamples =).

suppressPackageStartupMessages(library(SpiecEasi))

dir <- file.path('data-raw', 'expected', 'spiec_easi')
dir.create(dir, showWarnings = FALSE)

# Counts from log-normal "basis" abundances with planted dependencies:
# 2 on 1, 4 on 3 (negative), 6 on 5 and 1, and a chain 7 - 8 - 9.
make_table <- function (n, D, shift) {
  b <- matrix(rnorm(n * D), n, D)
  b[, 2] <- b[, 1] + rnorm(n, sd = 0.5)
  b[, 4] <- -b[, 3] + rnorm(n, sd = 0.5)
  b[, 6] <- 0.6 * b[, 5] + 0.4 * b[, 1] + rnorm(n, sd = 0.7)
  b[, 8] <- b[, 7] + rnorm(n, sd = 0.6)
  b[, 9] <- b[, 8] + rnorm(n, sd = 0.6)
  matrix(
    rpois(n * D, exp(b + shift)), n, D,
    dimnames = list(sprintf('s%03d', 1:n), sprintf('otu%02d', 1:D)) )
}

set.seed(20261128)
tables <- list(
  d20 = make_table(100, 20, 3),    # n > D
  d60 = make_table(40, 60, 2.5) )  # p > n, some zeros
for (nm in names(tables))
  utils::write.table(
    tables[[nm]], file.path(dir, paste0(nm, '.tsv')),
    sep = '\t', quote = FALSE, col.names = NA )

# The correlation matrix of the clr (x + 1), for scikit-learn.
for (nm in names(tables)) {
  x <- tables[[nm]]
  z <- t(apply(x + 1, 1, function (r) log(r) - mean(log(r))))
  utils::write.table(
    formatC(cor(z), digits = 17, format = 'g'),
    file.path(dir, paste0(nm, '_cor.tsv')),
    sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE )
}


run <- function (table, method, sym = 'or') {

  x  <- tables[[table]]
  se <- spiec.easi(
    x, method = method, sym = sym, nlambda = 20, lambda.min.ratio = 1e-3,
    pulsar.params = list(rep.num = 20, seed = 1), verbose = FALSE )

  # The same StARS, recording the subsamples.
  z <- se$est$data
  rownames(z) <- seq_len(nrow(z))
  rec <- new.env()
  rec$subs <- list()
  f <- function (data, lambda, ...) {
    rec$subs[[length(rec$subs) + 1L]] <- as.integer(rownames(data))
    if (method == 'mb')
      SpiecEasi::sparseiCov(data, method = 'mb', lambda = lambda, sym = sym)
    else
      SpiecEasi::sparseiCov(data, method = 'glasso', lambda = lambda)
  }
  out <- pulsar::pulsar(
    z, fun = f, fargs = list(lambda = se$lambda), criterion = 'stars',
    thresh = 0.05, rep.num = 20, seed = 1, refit = FALSE )
  stopifnot(identical(out$stars$summary, se$select$stars$summary))

  D   <- ncol(x)
  L   <- length(se$lambda)
  low <- lower.tri(diag(D))
  sel <- getOptInd(se)

  # Edge counts over the subsamples (lower triangle, column-wise as in
  # `dist`), per lambda.
  counts <- sapply(out$stars$merge, function (m) round(as.matrix(m)[low] * 20))
  storage.mode(counts) <- 'integer'

  # The full data's edges per lambda, and its estimates at a few lambdas.
  edges <- sapply(se$est$path, function (a) as.matrix(a)[low] != 0)
  at    <- sort(unique(c(2L, sel, min(sel + 4L, L), L %/% 2L + 1L, L)))
  est   <- lapply(at, function (k) {
    if (method == 'mb') as.matrix(se$est$beta[[k]])     # column i = node i
    else                as.matrix(se$est$icov[[k]]) })

  weights <- if (method == 'mb') {
    as.matrix(symBeta(getOptBeta(se), mode = 'ave'))[low]
  } else {
    p <- as.matrix(getOptiCov(se))
    w <- -p / sqrt(outer(diag(p), diag(p)))
    (w * (as.matrix(getRefit(se)) != 0))[low]
  }

  list(
    table      = table,
    method     = method,
    sym        = sym,
    lambda     = se$lambda,
    subsamples = do.call(cbind, rec$subs),
    counts     = counts,
    summary    = se$select$stars$summary,
    selected   = sel,
    edges      = edges,
    at         = at,
    est        = est,
    weights    = weights,
    refit      = as.matrix(getRefit(se))[low] != 0 )
}

runs <- list(
  run('d20', 'glasso'),
  run('d20', 'mb'),
  run('d20', 'mb', 'and'),
  run('d60', 'glasso'),
  run('d60', 'mb') )
saveRDS(runs, file.path(dir, 'spieceasi.rds'), version = 2)


# Speed, against SpiecEasi (single core), on these tables and a larger one.
time_it <- function (expr) system.time(expr)[['elapsed']]
set.seed(1)
big <- make_table(200, 150, 3)
speed <- do.call(rbind, lapply(names(c(tables, big = list(big))), function (nm) {
  x <- c(tables, big = list(big))[[nm]]
  do.call(rbind, lapply(c('mb', 'glasso'), function (m) data.frame(
    table = nm, method = m, n = nrow(x), D = ncol(x),
    seconds = time_it(spiec.easi(
      x, method = m, nlambda = 20, lambda.min.ratio = 1e-3,
      pulsar.params = list(rep.num = 20, seed = 1), verbose = FALSE )) )))
}))
utils::write.table(speed, file.path(dir, 'speed_spieceasi.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
print(speed)
utils::capture.output(sessionInfo(), file = file.path(dir, 'sessionInfo.txt'))
