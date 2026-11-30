# Writes tests/full/expected/deseq2.rds: inputs and reference results for
# test-deseq2.r, so that the tests need no reference package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/deseq2.r
#
# Two stages. With DESeq2 and apeglm installed (set DESEQ2_LIB to the
# library holding them), the tables are simulated and written to
# data-raw/expected/deseq2/, and DESeq2 1.42.1 (Bioconductor 3.18, LGPL)
# and apeglm 1.24.0 (GPL-2) are run on them (for their outputs only); their
# results are written there too. data-raw/expected/deseq2.py does the same
# with PyDESeq2 0.6.0 (MIT; run for its outputs only). Every real number in
# those files is a hexadecimal float, read back exactly. Then, with or
# without the references, the files are folded into the .rds.
#
# Cases (features x samples, written samples x features):
#   a  12 samples, 2 groups, no zeros, norm 'rle' (DESeq2's "ratio").
#   b  40 samples, ~ g + x (3 groups, a numeric covariate), zeros,
#      'rle_poscounts'; also the LRT of ~ g + x against ~ x.
#   c  17 samples in cells of 7, 7 and 3, with planted outliers: replaced
#      and refitted in a 7-sample cell, filtered in the 3-sample cell.
#   d  a's table with fit_type 'mean'.
#   f  18 samples, 3 groups: apeglm shrinkage of both coefficients,
#      contrasts, and the four alternative hypotheses with lfcThreshold.
#   g  a large-effect table (apeglm's prior scale capped at 1).
#   h  10 samples, zeros: size factors of type "iterate".
#   i  4 samples, 2 + 2: two residual degrees of freedom (DESeq2's
#      simulated prior variance).
#
# For each case DESeq2 runs as DESeq() does by default, and (cases a, b,
# f) also step by step with tight dispersion tolerances (dispTol = 1e-12,
# maxit = 1000), whose estimates are close to the optimum ecodive solves
# for.

dir  <- file.path('data-raw', 'expected', 'deseq2')
hexs <- function (x) ifelse(is.na(x), 'NA', sprintf('%a', x))
hex  <- function (x) { x[x %in% c('NA', '')] <- NA; as.numeric(x) }
wcsv <- function (df, f) {
  for (nm in names(df)) if (is.double(df[[nm]])) df[[nm]] <- hexs(df[[nm]])
  utils::write.csv(df, file.path(dir, f), row.names = FALSE, quote = FALSE)
}
rcsv <- function (f) {
  df <- utils::read.csv(file.path(dir, f), colClasses = 'character', check.names = FALSE)
  for (nm in names(df)) if (!nm %in% c('feature', 'sample', 'g', 'covariate', 'name', 'kind'))
    df[[nm]] <- if (all(df[[nm]] %in% c('TRUE', 'FALSE', 'NA'))) as.logical(df[[nm]]) else hex(df[[nm]])
  df
}

lib <- Sys.getenv('DESEQ2_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))

if (requireNamespace('DESeq2', quietly = TRUE)) {

  suppressPackageStartupMessages(library(DESeq2))
  stopifnot(packageVersion('DESeq2') == '1.42.1')
  stopifnot(packageVersion('apeglm') == '1.24.0')
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)


  #--------------------------------------------------------
  # Tables.
  #--------------------------------------------------------
  sim <- function (seed, g, D, mu = 60, a0 = 0.05, a1 = 2, lfc = 1.5, n_de = D %/% 10,
                   zero = 0, plus1 = FALSE) {
    set.seed(seed)
    n   <- length(g)
    sf  <- exp(stats::rnorm(n, 0, 0.3))
    m   <- exp(stats::rnorm(D, log(mu), 1.3))
    a   <- a0 + a1 / m
    M   <- outer(sf, m)
    de  <- seq_len(n_de)
    g2  <- g == levels(g)[[2]]
    M[g2, de] <- M[g2, de] * 2^lfc
    K <- matrix(stats::rnbinom(n * D, mu = M, size = rep(1 / a, each = n)), n, D)
    if (zero > 0) K[matrix(stats::runif(n * D) < zero, n, D)] <- 0L
    if (plus1) K <- K + 1L
    dimnames(K) <- list(sprintf('S%02d', seq_len(n)), sprintf('F%03d', seq_len(D)))
    K
  }

  tables <- list()
  g_a <- factor(rep(c('a', 'b'), each = 6))
  tables$a <- list(K = sim(101, g_a, 200, plus1 = TRUE), meta = data.frame(g = g_a))

  # b: the first seed whose parametric trend DESeq2 fits.
  for (seed in 201:260) {
    g_b <- factor(rep(c('a', 'b', 'c'), length.out = 40))
    set.seed(seed + 1000)
    x_b <- round(stats::rnorm(40), 2)
    K_b <- sim(seed, g_b, 200, mu = 30, a0 = 0.1, a1 = 3, zero = 0.1)
    dd  <- DESeqDataSetFromMatrix(t(K_b), data.frame(g = g_b, x = x_b), ~ g + x)
    dd  <- suppressMessages(DESeq(dd, sfType = 'poscounts', quiet = TRUE))
    if (attr(dispersionFunction(dd), 'fitType') == 'parametric') break
  }
  tables$b <- list(K = K_b, meta = data.frame(g = g_b, x = x_b))

  g_c <- factor(rep(c('A', 'B', 'C'), c(7, 7, 3)))
  K_c <- sim(301, g_c, 200, mu = 80, plus1 = TRUE)
  K_c[2, 1:8]   <- K_c[2, 1:8] * 20L + 100L
  K_c[16, 9:16] <- K_c[16, 9:16] * 20L + 100L
  tables$c <- list(K = K_c, meta = data.frame(g = g_c))

  g_f <- factor(rep(c('a', 'b', 'c'), each = 6))
  K_f <- sim(401, g_f, 200, plus1 = TRUE)
  K_f[g_f != 'a', 191:195] <- 0L
  tables$f <- list(K = K_f, meta = data.frame(g = g_f))

  set.seed(501)
  g_g <- factor(rep(c('a', 'b'), each = 6))
  m_g <- exp(stats::rnorm(150, log(200), 1))
  M_g <- outer(rep(1, 12), m_g)
  M_g[g_g == 'b', ] <- M_g[g_g == 'b', ] * rep(exp(stats::rnorm(150, 0, 3)), each = 6)
  K_g <- matrix(stats::rnbinom(12 * 150, mu = M_g, size = 10), 12, 150)
  dimnames(K_g) <- list(sprintf('S%02d', 1:12), sprintf('F%03d', 1:150))
  tables$g <- list(K = K_g, meta = data.frame(g = g_g))

  g_h <- factor(rep(c('a', 'b'), each = 5))
  tables$h <- list(K = sim(601, g_h, 200, mu = 30, zero = 0.3), meta = data.frame(g = g_h))

  set.seed(701)
  g_i <- factor(c('a', 'a', 'b', 'b'))
  s_i <- exp(stats::runif(300, log(0.3), log(300)))
  K_i <- matrix(stats::rnbinom(4 * 300, mu = rep(exp(stats::rnorm(300, 5, 1)), each = 4),
                               size = rep(s_i, each = 4)), 4, 300)
  dimnames(K_i) <- list(sprintf('S%02d', 1:4), sprintf('F%03d', 1:300))
  tables$i <- list(K = K_i, meta = data.frame(g = g_i))

  for (nm in names(tables)) {
    storage.mode(tables[[nm]]$K) <- 'integer'
    wcsv(data.frame(sample = rownames(tables[[nm]]$K), tables[[nm]]$K, check.names = FALSE),
         sprintf('%s_counts.csv', nm))
    wcsv(data.frame(sample = rownames(tables[[nm]]$K), tables[[nm]]$meta), sprintf('%s_meta.csv', nm))
  }


  #--------------------------------------------------------
  # DESeq2.
  #--------------------------------------------------------
  write_fit <- function (dds, case) {
    mc <- as.data.frame(mcols(dds))
    keep <- c('baseMean', 'allZero', 'dispGeneEst', 'dispFit', 'dispMAP',
              'dispersion', 'dispOutlier', 'betaIter', 'deviance', 'maxCooks', 'replace',
              grep('^(Intercept|g_|x$|SE_)', names(mc), value = TRUE))
    mc <- mc[, intersect(keep, names(mc)), drop = FALSE]
    wcsv(data.frame(feature = rownames(dds), mc, check.names = FALSE), sprintf('%s_mcols.csv', case))
    df <- dispersionFunction(dds)
    info <- c(
      prior_var = attr(df, 'dispPriorVar'), var_log = attr(df, 'varLogDispEsts'),
      if (attr(df, 'fitType') == 'parametric') attr(df, 'coefficients') else c(mean = mcols(dds)$dispFit[[1]]))
    wcsv(data.frame(name = names(info), value = unname(info)), sprintf('%s_info.csv', case))
    wcsv(data.frame(sample = colnames(dds), sf = sizeFactors(dds)), sprintf('%s_sf.csv', case))
    if ('replaceCounts' %in% assayNames(dds))
      wcsv(data.frame(sample = colnames(dds), t(assays(dds)[['replaceCounts']]), check.names = FALSE),
           sprintf('%s_replace_counts.csv', case))
  }
  write_res <- function (res, case, name) {
    md <- metadata(res)
    wcsv(data.frame(feature = rownames(res), as.data.frame(res)[, c('baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')]),
         sprintf('%s_res_%s.csv', case, name))
    if (!is.null(md$filterNumRej))
      wcsv(data.frame(theta = md$filterNumRej$theta, num_rej = md$filterNumRej$numRej,
                      threshold = unname(md$filterThreshold)),
           sprintf('%s_filter_%s.csv', case, name))
  }
  tight <- function (dds) {
    dds <- estimateDispersionsGeneEst(dds, dispTol = 1e-12, maxit = 1000, quiet = TRUE)
    dds <- estimateDispersionsFit(dds, quiet = TRUE)
    dds <- estimateDispersionsMAP(dds, dispTol = 1e-12, maxit = 1000, quiet = TRUE)
    nbinomWaldTest(dds, quiet = TRUE)
  }
  make <- function (case, design, sf_type = 'ratio') {
    t <- tables[[case]]
    dds <- DESeqDataSetFromMatrix(t(t$K), t$meta, design)
    list(dds = dds, sf_type = sf_type)
  }

  # a and d.
  m <- make('a', ~ g)
  dds <- DESeq(m$dds, quiet = TRUE)
  write_fit(dds, 'a'); write_res(results(dds, name = 'g_b_vs_a'), 'a', 'gb')
  ddt <- tight(estimateSizeFactors(m$dds))
  write_fit(ddt, 'a_tight'); write_res(results(ddt, name = 'g_b_vs_a'), 'a_tight', 'gb')
  dds <- DESeq(m$dds, fitType = 'mean', quiet = TRUE)
  write_fit(dds, 'd'); write_res(results(dds, name = 'g_b_vs_a'), 'd', 'gb')

  # b and its LRT.
  m <- make('b', ~ g + x)
  dds <- DESeq(m$dds, sfType = 'poscounts', quiet = TRUE)
  write_fit(dds, 'b')
  short <- c(g_b_vs_a = 'gb', g_c_vs_a = 'gc', x = 'x', g_B_vs_A = 'gB', g_C_vs_A = 'gC')
  for (nm in c('g_b_vs_a', 'g_c_vs_a', 'x')) write_res(results(dds, name = nm), 'b', short[[nm]])
  ddt <- tight(estimateSizeFactors(m$dds, type = 'poscounts'))
  write_fit(ddt, 'b_tight')
  for (nm in c('g_b_vs_a', 'g_c_vs_a', 'x')) write_res(results(ddt, name = nm), 'b_tight', short[[nm]])
  dds <- DESeq(m$dds, sfType = 'poscounts', test = 'LRT', reduced = ~ x, quiet = TRUE)
  write_fit(dds, 'e')
  write_res(results(dds, name = 'g_c_vs_a'), 'e', 'g')

  # c: outliers.
  m <- make('c', ~ g)
  dds <- DESeq(m$dds, quiet = TRUE)
  write_fit(dds, 'c')
  for (nm in c('g_B_vs_A', 'g_C_vs_A')) write_res(results(dds, name = nm), 'c', short[[nm]])

  # f: shrinkage, contrasts, thresholds.
  m <- make('f', ~ g)
  dds <- DESeq(m$dds, quiet = TRUE)
  write_fit(dds, 'f')
  for (nm in c('g_b_vs_a', 'g_c_vs_a')) {
    k <- short[[nm]]
    write_res(results(dds, name = nm), 'f', k)
    s  <- lfcShrink(dds, coef = nm, type = 'apeglm', quiet = TRUE)
    pc <- priorInfo(s)$prior.control
    wcsv(data.frame(feature = rownames(s), shrunk = s$log2FoldChange, shrunk_se = s$lfcSE),
         sprintf('f_shrink_%s.csv', k))
    wcsv(data.frame(name = c('prior_var', 'prior_scale'), value = c(pc$prior.var, pc$prior.scale)),
         sprintf('f_shrink_%s_info.csv', k))
  }
  write_res(results(dds, contrast = c('g', 'c', 'b')), 'f', 'cb')
  write_res(results(dds, contrast = c('g', 'b', 'c')), 'f', 'bc')
  for (alt in c('greaterAbs', 'lessAbs', 'greater', 'less'))
    write_res(results(dds, name = 'g_b_vs_a', lfcThreshold = 0.5, altHypothesis = alt), 'f', paste0('thr_', alt))
  write_res(results(dds, name = 'g_b_vs_a', alpha = 0.05), 'f', 'a05')
  ddt <- tight(estimateSizeFactors(m$dds))
  write_fit(ddt, 'f_tight'); write_res(results(ddt, name = 'g_b_vs_a'), 'f_tight', 'gb')

  # g: large effects.
  m <- make('g', ~ g)
  dds <- DESeq(m$dds, quiet = TRUE)
  write_fit(dds, 'g'); write_res(results(dds, name = 'g_b_vs_a'), 'g', 'gb')
  s  <- lfcShrink(dds, coef = 'g_b_vs_a', type = 'apeglm', quiet = TRUE)
  pc <- priorInfo(s)$prior.control
  wcsv(data.frame(feature = rownames(s), shrunk = s$log2FoldChange, shrunk_se = s$lfcSE), 'g_shrink_gb.csv')
  wcsv(data.frame(name = c('prior_var', 'prior_scale'), value = c(pc$prior.var, pc$prior.scale)), 'g_shrink_gb_info.csv')

  # h: iterate size factors.
  m <- make('h', ~ g)
  wcsv(data.frame(sample = rownames(tables$h$K), sf = sizeFactors(estimateSizeFactors(m$dds, type = 'iterate'))),
       'h_sf.csv')

  # i: two residual degrees of freedom.
  m <- make('i', ~ g)
  dds <- suppressMessages(DESeq(m$dds, fitType = 'mean', quiet = TRUE))
  write_fit(dds, 'i')
  mc <- as.data.frame(mcols(dds))[, c('allZero', 'dispGeneEst', 'dispFit')]
  wcsv(data.frame(feature = rownames(dds), mc), 'i_mcols.csv')
}



#--------------------------------------------------------
# Fold the files into the .rds.
#--------------------------------------------------------
files <- list.files(dir, pattern = '[.]csv$')
files <- files[!grepl('^py_f_res_thr_|_filter_(thr_|a05|bc|cb)', files)]  # reported, not tested
out <- list()
for (f in files) {
  key <- sub('[.]csv$', '', f)
  df  <- rcsv(f)
  if (grepl('_(counts|replace_counts)$', key)) {
    K <- as.matrix(df[, -1, drop = FALSE])
    storage.mode(K) <- 'integer'
    rownames(K) <- df$sample
    out[[key]] <- K
  }
  else if (grepl('_meta$', key)) {
    rownames(df) <- df$sample
    df$sample <- NULL
    if ('x' %in% names(df)) df$x <- as.numeric(df$x)
    out[[key]] <- df
  }
  else if (grepl('_info$', key)) {
    out[[key]] <- stats::setNames(df$value, df$name)
  }
  else out[[key]] <- df
}
out$versions <- c(DESeq2 = '1.42.1', apeglm = '1.24.0', PyDESeq2 = '0.6.0')
saveRDS(out, file.path('tests', 'full', 'expected', 'deseq2.rds'), version = 2, compress = 'xz')
cat('wrote', length(out), 'objects,', file.size(file.path('tests', 'full', 'expected', 'deseq2.rds')), 'bytes\n')
