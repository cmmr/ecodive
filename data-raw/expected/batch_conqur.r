# Writes tests/full/expected/batch_conqur.rds: inputs, ConQuR's results,
# and ConQuR's random draws, for test-batch_conqur.r, so that the tests
# need no reference package.
#
# Run from the package root, with ConQuR 2.0 (GitHub wdl2459/ConQuR) and
# its dependencies installed:
#
#     Rscript data-raw/expected/batch_conqur.r
#
# ConQuR is GPL-3, so batch_conqur() is a clean-room implementation: this
# script only runs ConQuR, with the user's permission to trace (as data)
# the arguments and results of the base-R and glmnet calls it makes. With
# num_core = 1 it runs in this process and draws from R's random number
# generator: one runif(n+) per fitted taxon (the jitter of its n+ non-zero
# counts) and, for the logistic lasso, cv.glmnet()'s folds,
# sample(rep(1:10, length = n)), regenerated here from .Random.seed as
# cv.glmnet() was entered. batch_conqur()'s tests pass the same draws to
# ecodive's internal conqur_core(draws =).
#
# The table is simulated (ConQuR's Sample_Data is not redistributed): 120
# samples in three batches of different depth and presence rates, two
# covariates, and 24 taxa from rare to everywhere.

suppressPackageStartupMessages({ library(ConQuR); library(doParallel) })
cat('ConQuR', format(packageVersion('ConQuR')), ' quantreg', format(packageVersion('quantreg')),
    ' glmnet', format(packageVersion('glmnet')), ' cqrReg', format(packageVersion('cqrReg')), '\n')
options(warn = -1)

set.seed(20261201)
n <- 120; J <- 24
batchid <- factor(rep(c('0', '1', '2'), times = c(40, 45, 35)))
covar <- data.frame(
  sex = factor(sample(c('0', '1'), n, TRUE)),
  age = round(rnorm(n, 50, 8)) )
prev  <- seq(0.06, 1, length.out = J)
depth <- c(1, 1.8, 0.7)[as.integer(batchid)]
pres  <- c(1, 0.8, 1.2)[as.integer(batchid)]
taxa <- sapply(seq_len(J), function (j) {
  p  <- pmin(1, prev[[j]] * pres * (1 + 0.2 * (covar$sex == '1')))
  on <- stats::rbinom(n, 1, p)
  mu <- stats::rgamma(1, 2, 0.05) * depth * exp(0.01 * (covar$age - 50))
  on * (1 + stats::rnbinom(n, mu = mu, size = 0.8))
})
dimnames(taxa) <- list(sprintf('S%03d', seq_len(n)), sprintf('T%02d', seq_len(J)))

# Recorded draws.
rec <- new.env()
suppressMessages({
  trace('runif', exit = quote(rec$U[[length(rec$U) + 1L]] <- returnValue()),
        where = asNamespace('stats'), print = FALSE)
  trace('cv.glmnet', tracer = quote(rec$seeds[[length(rec$seeds) + 1L]] <- get('.Random.seed', globalenv())),
        where = asNamespace('glmnet'), print = FALSE)
})

P  <- 1 + 2 + 2           # intercept, sex1, age, two batch indicators
taus0 <- seq(0.005, 0.995, by = 0.005)
cases <- list(
  standard   = list(),
  ref2       = list(batch_ref = '2'),
  taus       = list(taus = seq(0.05, 0.95, by = 0.05)),
  interp     = list(interplt = TRUE),
  simple     = list(simple_match = TRUE),
  llasso     = list(logistic_lasso = TRUE),
  lasso      = list(quantile_type = 'lasso'),
  lasso_log  = list(quantile_type = 'lasso', lambda_quantile = '2p/logn'),
  composite  = list(quantile_type = 'composite', taus = seq(0.05, 0.95, by = 0.05)),
  libsize    = list(libsize = TRUE),
  penalized  = list(logistic_lasso = TRUE, quantile_type = 'lasso', interplt = TRUE) )

nnz <- colSums(taxa > 0)
results <- lapply(names(cases), function (nm) {
  cs <- cases[[nm]]
  rec$U <- list(); rec$seeds <- list()
  args <- c(list(tax_tab = taxa, batchid = batchid, covariates = covar,
                 batch_ref = '0', num_core = 1), cs)
  args <- args[!duplicated(names(args), fromLast = TRUE)]
  fun  <- if (isTRUE(cs$libsize)) ConQuR_libsize else ConQuR
  args$libsize <- NULL
  set.seed(match(nm, names(cases)))
  out <- do.call(fun, args)

  # The draws, per taxon (by ConQuR's rules for which taxa draw).
  qt <- if (is.null(cs$quantile_type)) 'standard' else cs$quantile_type
  jitter <- if (isTRUE(cs$simple_match) || isTRUE(cs$libsize)) integer(0)
            else if (qt == 'standard') which(nnz > P) else which(nnz >= 2)
  need  <- if (qt == 'lasso') nnz >= 2 else nnz > P
  lasso <- if (isTRUE(cs$logistic_lasso)) which(need & pmin(nnz, n - nnz) >= 9) else integer(0)
  stopifnot(length(rec$U) == length(jitter), length(rec$seeds) == length(lasso))
  U <- rep(list(numeric(0)), J); folds <- rep(list(integer(0)), J)
  for (k in seq_along(jitter)) U[[jitter[[k]]]] <- rec$U[[k]]
  for (k in seq_along(lasso)) {
    assign('.Random.seed', rec$seeds[[k]], globalenv())
    folds[[lasso[[k]]]] <- sample(rep(seq(10), length = n))
  }
  list(out = unname(as.matrix(out)), U = U, folds = if (length(lasso)) folds)
})
names(results) <- names(cases)

saveRDS(
  list(
    version = c(ConQuR = format(packageVersion('ConQuR')), quantreg = format(packageVersion('quantreg')),
                glmnet = format(packageVersion('glmnet')), cqrReg = format(packageVersion('cqrReg'))),
    counts = taxa, batch = batchid, covar = covar, cases = cases, results = results ),
  file.path('tests', 'full', 'expected', 'batch_conqur.rds'),
  version = 2, compress = 'xz' )
