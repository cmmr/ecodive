# Writes tests/full/expected/normalization_factors.rds: input tables and
# reference size factors and normalized tables for size_factors() and the
# `norm` choices 'css', 'tmm', 'rle', 'rle_poscounts' and 'gmpr', used by
# tests/full/test-normalization_factors.r, so that the tests need no
# reference package.
#
# Run from the package root, with metagenomeSeq 1.43.0, edgeR 4.0.16,
# DESeq2 1.42.1 (Bioconductor 3.18) and GUniFrac 1.9 installed, in two steps
# (the second folds in PyDESeq2's size factors):
#
#     Rscript data-raw/expected/normalization_factors.r inputs
#     python  data-raw/expected/normalization_factors.py
#     Rscript data-raw/expected/normalization_factors.r
#
# References:
# * metagenomeSeq (Artistic-2.0; ported, see src/norm_css.c):
#   cumNormStatFast() and cumNormStat() on an MRexperiment (on a plain
#   matrix they fail under R >= 4.2: `class(obj) == "MRexperiment"`),
#   calcNormFactors() and MRcounts(norm = TRUE) after cumNorm().
# * edgeR (GPL >= 2; outputs only): calcNormFactors(method = "TMM"), cpm()
#   with the TMM library sizes.
# * DESeq2 (LGPL >= 3; outputs only): estimateSizeFactorsForMatrix() and
#   estimateSizeFactors(dds, type = "ratio" / "poscounts"),
#   counts(dds, normalized = TRUE).
# * GUniFrac (GPL-3; outputs only): GMPR() (features in rows).
# * PyDESeq2 0.7.0 (MIT): DeseqDataSet.fit_size_factors() with
#   fit_type "ratio" and "poscounts" (normalization_factors.py).

stopifnot(
  packageVersion('metagenomeSeq') == '1.43.0',
  packageVersion('edgeR')         == '4.0.16',
  packageVersion('DESeq2')        == '1.42.1',
  packageVersion('GUniFrac')      == '1.9' )

suppressPackageStartupMessages({
  library(metagenomeSeq)
  library(edgeR)
  library(DESeq2)
  library(GUniFrac)
})

out_dir <- file.path('data-raw', 'expected', 'normalization_factors')
dir.create(out_dir, showWarnings = FALSE)


# ---- Input tables: features in rows, samples in columns ------------------

make_tables <- function () {

  set.seed(20261129)
  tabs <- list()

  # (a) 6 samples x 40 features, every count positive.
  tabs$pos <- sapply(1:6, function (i) rpois(40, rexp(40, 1 / 30) * runif(1, 0.5, 3)) + 1L)

  # (b) 30 x 300 simulated, about 70% zeros.
  mu <- rexp(300, 1 / 8)
  tabs$sim <- sapply(1:30, function (i)
    rpois(300, mu * runif(1, 0.3, 4) * rbinom(300, 1, runif(1, 0.15, 0.45))))

  # (c) Crafted cases.

  # Ties in M and A (TMM): repeated count pairs.
  tabs$ties <- cbind(
    c(10, 10, 10, 20, 20, 5, 5, 5, 8, 8, 3, 3, 40, 1, 1),
    c(20, 20, 20, 20, 20, 5, 5, 10, 8, 8, 6, 6, 10, 1, 2),
    c( 5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19),
    c(10, 10, 12, 12, 30, 30, 1, 1, 2, 2, 4, 4, 9, 9, 9) )

  # Ties so that TMM's trims leave no feature (M = a, a, b, b).
  tabs$trim_none <- cbind(c(10, 10, 10, 10, 0), c(10, 10, 20, 20, 5))

  # Even numbers of values for every median (RLE: 10 positive features;
  # GMPR: pairs sharing 6 features counting at least 2).
  tabs$even <- cbind(
    c(4, 9, 2, 7, 3, 8, 6, 5, 11, 13),
    c(5, 3, 9, 2, 6, 7, 8, 4, 12, 15),
    c(8, 8, 3, 3, 9, 2, 5, 7, 10, 17),
    c(2, 6, 5, 9, 7, 4, 3, 8, 14, 11) )

  # Identical samples (CSS: no percentile qualifies; TMM, RLE: 1).
  tabs$identical <- matrix(c(3, 0, 7, 1, 12, 5, 0, 9), 8, 4)

  # A sample (4) sharing fewer than 4 features counting at least 2 with
  # every other; counts of 1 don't count (GMPR's min_ct).
  tabs$isolated <- cbind(
    c(5, 3, 8, 2, 6, 9, 4, 1, 1, 0),
    c(4, 6, 2, 5, 7, 3, 8, 1, 0, 1),
    c(9, 2, 4, 7, 3, 5, 6, 0, 1, 1),
    c(1, 1, 1, 1, 9, 0, 0, 7, 8, 0) )

  # Counts of 1 (GMPR's min_ct = 2).
  tabs$ones <- cbind(
    c(1, 1, 2, 3, 4, 1, 6, 1, 8, 2, 1, 5),
    c(1, 2, 1, 4, 3, 1, 1, 7, 9, 3, 2, 1),
    c(2, 1, 1, 5, 6, 2, 3, 1, 1, 4, 6, 1) )

  # TMM: most upper quartiles are 0 (the reference is then the sample with
  # the largest sum of square-root counts).
  x <- matrix(0, 40, 7)
  x[cbind(c(1:12, 3:8, 5:9, 1:3, 30:33, 2:6, 7:10), rep(1:7, c(12, 6, 5, 3, 4, 5, 4)))] <-
    c(30, 5, 7, 2, 9, 4, 3, 8, 6, 1, 2, 11, 4, 4, 9, 2, 3, 5, 20, 1, 7, 3, 8,
      2, 2, 2, 6, 3, 9, 1, 5, 7, 2, 4, 6, 9, 3, 1, 8)
  x[14:29, 1] <- 1:16
  tabs$sparse_uq <- x

  # TMM: the threshold of that rule (median upper quartile 2e-20 or 2e-22).
  base <- sapply(1:5, function (i) rpois(40, 20)) + 1
  for (tiny in c(1e-19, 1e-21)) {
    x <- base
    x[1:35, ] <- x[1:35, ] * tiny
    x[36:40, 1] <- x[36:40, 1] * 50
    tabs[[sprintf('tiny_%g', tiny)]] <- x
  }

  # Non-integer values (CSS, TMM, RLE).
  tabs$frac <- tabs$pos[1:20, 1:5] / 7
  tabs$frac[c(2, 9, 17), 2] <- 0

  # A sample with a single non-zero value: cumNormStatFast() refuses it,
  # cumNormStat() (MaAsLin 2's CSS) doesn't.
  tabs$one_nz <- cbind(c(5, 0, 0, 0, 0, 0), c(3, 4, 0, 9, 2, 1), c(0, 7, 1, 2, 8, 3))

  # TMM's trims: two samples sharing m = 2 .. 40 features.
  for (m in c(2:12, 15, 19, 20, 21, 25, 33, 34, 40)) {
    a <- rpois(45, 12) + 1L
    b <- rpois(45, 9)  + 1L
    b[-seq_len(m)] <- 0L
    a[m + 1:3] <- 0L   # some features in a only
    tabs[[sprintf('share_%02d', m)]] <- cbind(a, b)
  }

  tabs
}


tabs <- make_tables()

if (identical(commandArgs(TRUE), 'inputs')) {
  for (nm in c('pos', 'sim', 'even', 'ties', 'ones')) {
    write.table(t(tabs[[nm]]), file.path(out_dir, paste0('counts-', nm, '.csv')),
                sep = ',', row.names = FALSE, col.names = FALSE)
  }
  quit(save = 'no')
}


# ---- Reference results --------------------------------------------------

try_na <- function (expr) tryCatch(suppressWarnings(suppressMessages(expr)), error = function (e) NULL)

reference <- function (x) {
  res <- list()
  int <- all(x == round(x))
  mr  <- newMRexperiment(x)

  # CSS
  res$css_p      <- try_na(cumNormStatFast(mr))
  res$css_stat_p <- try_na(cumNormStat(mr))
  if (!is.null(res$css_p)) {
    res$css_nf    <- metagenomeSeq::calcNormFactors(x, p = res$css_p)$normFactors
    res$css_table <- MRcounts(cumNorm(mr, p = res$css_p), norm = TRUE)
  }
  if (!is.null(res$css_stat_p))
    res$css_stat_nf <- metagenomeSeq::calcNormFactors(x, p = res$css_stat_p)$normFactors

  # TMM
  res$tmm_f   <- edgeR::calcNormFactors(x, method = 'TMM')
  res$tmm_cpm <- cpm(x, lib.size = colSums(x) * res$tmm_f)

  # RLE
  res$rle <- try_na(estimateSizeFactorsForMatrix(x))
  if (!is.null(res$rle) && any(!is.finite(res$rle))) res$rle <- NULL
  if (int && all(colSums(x) > 0)) {
    dds <- DESeqDataSetFromMatrix(x, data.frame(g = rep(1, ncol(x))), ~1)
    d2  <- try_na(estimateSizeFactors(dds, type = 'poscounts'))
    res$rle_pos       <- sizeFactors(d2)
    res$rle_pos_table <- counts(d2, normalized = TRUE)
    if (!is.null(res$rle)) {
      d1 <- estimateSizeFactors(dds)
      res$rle_dds       <- sizeFactors(d1)
      res$rle_table     <- counts(d1, normalized = TRUE)
    }
  }
  res$rle_pos_matrix <- try_na(estimateSizeFactorsForMatrix(x, type = 'poscounts'))

  # GMPR
  if (int) res$gmpr <- try_na(GMPR(x))

  res
}

ref <- lapply(tabs, reference)


# ---- PyDESeq2 -----------------------------------------------------------

pydeseq2 <- list()
for (nm in c('pos', 'sim', 'even', 'ties', 'ones')) {
  f <- file.path(out_dir, paste0('pydeseq2-', nm, '.csv'))
  if (!file.exists(f)) stop('Run normalization_factors.py first: ', f, ' is missing.')
  p <- read.csv(f)
  pydeseq2[[nm]] <- list(ratio = p$ratio, poscounts = p$poscounts)
}


saveRDS(
  list(tables = tabs, ref = ref, pydeseq2 = pydeseq2),
  file.path('tests', 'full', 'expected', 'normalization_factors.rds'),
  version = 2 )
