# Writes tests/full/expected/secom.rds: inputs and ANCOMBC's results for
# test-secom.r, so that the tests need no reference package.
#
# Run from the package root, with ANCOMBC 2.4.0 (Bioconductor 3.18, R 4.3)
# and its imports installed (Hmisc 5.1-2, DescTools 0.99.54, energy 1.7-11
# are GPL: run for their outputs only):
#
#     Rscript data-raw/expected/secom.r
#
# ANCOMBC is Artistic-2.0. Its secom_linear() and secom_dist() are called as
# they are, on TreeSummarizedExperiment objects built from simulated tables.
#
# Cross-validation: ANCOMBC draws each split with sample() inside a
# foreach/doRNG loop. sample() is traced here to record the training sets it
# draws, so that ecodive's secom_details(splits =) can be run on the same
# splits and its losses compared exactly.
#
# Feature names are given in sorted order: ANCOMBC sorts the features by
# name before correlating them, and then applies its false-positive filter
# with the flags of the unsorted table (see ?secom_pearson, "Differences
# from ANCOMBC"); with sorted names both orders agree.

suppressPackageStartupMessages({
  library(ANCOMBC)
  library(TreeSummarizedExperiment)
})
stopifnot(packageVersion('ANCOMBC') == '2.4.0')


# n samples of D features: log abundances with a few related pairs, taxon
# means `mu`, sample biases (log sampling fractions) `logc`; Poisson counts.
sim_table <- function (n, D, mu = 4, sd_mu = 1.2, sd_c = 1, track = integer(0)) {
  basis <- matrix(rnorm(n * D), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.4)            # positive
  basis[, 4] <- -basis[, 3] + rnorm(n, sd = 0.5)           # negative
  basis[, 6] <- basis[, 5]^2 + rnorm(n, sd = 0.3)          # nonlinear
  logc <- rnorm(n, sd = sd_c)
  # Taxa whose abundance also follows the sampling fraction: after the
  # bias correction they still correlate with it (the false-positive
  # filter's target).
  for (j in track) basis[, j] <- 1.5 * logc + rnorm(n, sd = 0.05)
  lam <- exp(sweep(basis, 2, rnorm(D, mu, sd_mu), '+') + logc)
  x <- matrix(rpois(n * D, lam), n, D)
  dimnames(x) <- list(sprintf('s%02d', seq_len(n)), sprintf('taxon%03d', seq_len(D)))
  x
}

# ANCOMBC's preprocessing, as the docs show it: features present in at
# least half the samples, then samples with at least 1,000 reads in them.
prefilter <- function (x) {
  x <- x[, colMeans(x > 0) >= 0.5, drop = FALSE]
  x[rowSums(x) >= 1000, , drop = FALSE]
}

as_tse <- function (x, genus = NULL) {
  rd <- S4Vectors::DataFrame(Genus = if (is.null(genus)) colnames(x) else genus)
  rownames(rd) <- colnames(x)
  TreeSummarizedExperiment(assays = list(counts = t(x)), rowData = rd)
}

# Lower triangle (a dist's packed order) of a square matrix.
packed <- function (m) unname(m[lower.tri(m)])

# Runs `expr` with sample() traced; returns list(value, splits): the
# training sets drawn by the CV (calls with size n1 from 1:n), as columns.
with_splits <- function (expr, n, n1) {
  rec <- new.env()
  rec$s <- list()
  suppressMessages(trace(
    'sample', where = asNamespace('base'), print = FALSE,
    exit = bquote({
      .v <- returnValue()
      if (length(.v) == .(n1) && !missing(size) && size == .(n1) && length(x) == .(n))
        assign('s', c(get('s', envir = .(rec)), list(.v)), envir = .(rec))
    }) ))
  on.exit(suppressMessages(untrace('sample', where = asNamespace('base'))))
  value <- expr
  list(value = value, splits = do.call(cbind, rec$s))
}

# The packed positions of the non-zero entries of a packed vector.
nz <- function (v) which(!is.na(v) & v != 0)

linear_case <- function (tse, x, method, tax_level = NULL, bias_x = NULL,
                         pseudo = 0, corr_cut = 0.5, wins = c(0.05, 0.95),
                         table = 'zeros', keep_y = FALSE) {
  n  <- nrow(x)
  n1 <- n - floor(n / log(n))
  set.seed(42)
  run <- with_splits(suppressWarnings(secom_linear(
    data = list(tse), assay_name = 'counts', tax_level = tax_level,
    pseudo = pseudo, prv_cut = 0.5, lib_cut = 1000, corr_cut = corr_cut,
    wins_quant = wins, method = method, soft = FALSE, thresh_len = 100,
    n_cv = 10, thresh_hard = 0, max_p = 0.005, n_cl = 1 )), n, n1)
  res <- run$value
  stopifnot(ncol(run$splits) == 10, identical(rownames(res$corr), colnames(x)))
  list(
    table       = table,
    pseudocount = pseudo,
    max_bias_corr = corr_cut,
    winsorize   = wins,
    method      = method,
    splits      = run$splits,
    s_diff_hat  = res$s_diff_hat,
    y_hat       = if (keep_y) t(res$y_hat),
    corr        = packed(res$corr),
    corr_p      = packed(res$corr_p),
    mat_cooccur = as.integer(packed(res$mat_cooccur)),
    occur       = as.integer(diag(res$mat_cooccur)),
    cv_error    = res$cv_error,
    thresh_grid = res$thresh_grid,
    thresh_opt  = res$thresh_opt,
    corr_th     = nz(packed(res$corr_th)),
    corr_fl     = nz(packed(res$corr_fl)) )
}

dist_case <- function (tse, x, R, tax_level = NULL, pseudo = 0, table = 'zeros') {
  set.seed(42)
  res <- suppressWarnings(secom_dist(
    data = list(tse), assay_name = 'counts', tax_level = tax_level,
    pseudo = pseudo, prv_cut = 0.5, lib_cut = 1000, corr_cut = 0.5,
    wins_quant = c(0.05, 0.95), R = R, thresh_hard = 0, max_p = 0.005,
    n_cl = 1 ))
  stopifnot(identical(rownames(res$dcorr), colnames(x)))
  list(
    table       = table,
    pseudocount = pseudo,
    permutations = R,
    s_diff_hat  = res$s_diff_hat,
    dcorr       = packed(res$dcorr),
    dcorr_hits  = as.integer(round(packed(res$dcorr_p) * (R + 1))),
    mat_cooccur = as.integer(packed(res$mat_cooccur)),
    dcorr_fl    = nz(packed(res$dcorr_fl)) )
}


set.seed(2026)
out <- list(versions = list(
  R = format(getRversion()), ANCOMBC = format(packageVersion('ANCOMBC')),
  Hmisc = format(packageVersion('Hmisc')), DescTools = format(packageVersion('DescTools')),
  energy = format(packageVersion('energy')) ))


# 1. 36 samples of 60 taxa with zeros (zeros are missing values), two taxa
#    tracking the sampling fractions.
raw  <- sim_table(34, 46, mu = 2.6, sd_mu = 1.6, track = c(7, 8))
tse  <- as_tse(raw)
x    <- prefilter(raw)
cat('zeros:', dim(x), ' zero fraction', mean(x == 0), '\n')
out$tables <- list(zeros = list(counts = x))
out$zeros_pearson  <- linear_case(tse, x, 'pearson', keep_y = TRUE)
out$zeros_spearman <- linear_case(tse, x, 'spearman')
out$zeros_filter   <- linear_case(tse, x, 'pearson', corr_cut = 0.3, wins = c(0.1, 0.9))
out$zeros_distance <- dist_case(tse, x, R = 199)


# 2. The same table with pseudocount 1 for the correlations.
out$pc_pearson <- linear_case(tse, x, 'pearson', pseudo = 1)


# 3. Genera of a finer table: the biases from the 100 ASVs (filtered), the
#    correlations between the 20 genera (summed over all ASVs, then filtered
#    as ANCOMBC does: prevalence over all samples, the samples kept for the
#    biases).
raw   <- sim_table(40, 100, mu = 2.5)
genus <- sprintf('g%02d', rep(1:20, each = 5))
tse   <- as_tse(raw, genus)
fine  <- prefilter(raw)
agg   <- t(rowsum(t(raw), genus))
agg   <- agg[rownames(fine), colMeans(agg > 0) >= 0.5, drop = FALSE]
cat('aggregated:', dim(fine), '->', dim(agg), '\n')
out$tables$agg <- list(counts = agg, bias_counts = fine)
out$agg_pearson  <- linear_case(tse, agg, 'pearson', tax_level = 'Genus', table = 'agg', keep_y = TRUE)
out$agg_distance <- dist_case(tse, agg, R = 99, tax_level = 'Genus', table = 'agg')


# 4. Distance correlation with 60 or more samples in every pair (63 to
#    79), where ecodive uses Huo & Szekely's O(n log n) algorithm (the
#    other distance cases, with fewer, use the direct one).
raw <- sim_table(80, 14, mu = 5, sd_mu = 2, sd_c = 0.7)
tse <- as_tse(raw)
x   <- prefilter(raw)
cat('large:', dim(x), ' zero fraction', mean(x == 0), '\n')
out$tables$large <- list(counts = x)
out$large_distance <- dist_case(tse, x, R = 99, table = 'large')


for (nm in grep('_', names(out), value = TRUE)) {
  o <- out[[nm]]
  x <- out$tables[[o$table]]$counts
  cat(sprintf(
    '%-15s D = %3d, n = %2d, pairs with < 10 in common: %d, threshold: %s\n', nm,
    ncol(x), nrow(x), sum(o$mat_cooccur < 10),
    if (!is.null(o$thresh_opt)) format(o$thresh_opt) else '-' ))
}

saveRDS(out, 'tests/full/expected/secom.rds', version = 2, compress = 'xz')
cat('Size:', file.size('tests/full/expected/secom.rds'), 'bytes\n')
