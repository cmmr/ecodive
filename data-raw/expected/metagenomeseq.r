# Writes tests/full/expected/metagenomeseq.rds: inputs and reference results
# for test-metagenomeseq.r, so that the tests need no reference package.
#
# Run from the package root, with metagenomeSeq 1.56.0 (Bioconductor 3.24,
# Artistic-2.0), limma 4.0.0 (GPL; run for its outputs only) and glmnet 5.2
# in the libraries set by MGS_LIB (both install from source on R >= 4.3;
# limma 4 needs statmod):
#
#     MGS_LIB=<lib> Rscript data-raw/expected/metagenomeseq.r
#
# limma 4's squeezeVar() estimates the prior of fitFeatureModel()'s positive
# variances, whose df differ, by fitFDistUnequalDF1(); limma 3.58 (with
# metagenomeSeq 1.43.0, Bioconductor 3.18, whose R code is 1.56.0's but for
# fitZig()'s eBayes(legacy = TRUE)) used the original fitFDist(). fitZig()'s
# results are the same with either.
#
# Cases (written samples x features):
#   a  lungData (the vignette's example): the samples with a smoking
#      status, filterData(present = 30, depth = 1), cumNorm(),
#      fitFeatureModel(~ SmokingStatus); fitZig(~ SmokingStatus) and
#      fitZig(~ SmokingStatus + SampleType).
#   b  a sparse simulated 40 x 300 table (NB, size 0.4), two groups, with
#      some all-zero and rare features: fitFeatureModel(), and fitZig().
#   c  b with szero = TRUE (also with glmnet's threshold at 1e-14), and
#      with spos = FALSE.
#   d  features hitting every exclusion rule: one positive value in a
#      group, all positive, constant positive values, positive in one
#      group only, all zero; a single excluded feature (one-feature
#      eBayes in the fallback).
#   e  fitZig() on b: with a covariate, useCSSoffset = FALSE, dfMethod =
#      "default", and maxit = 1, 2, 3 (z and the fit after each).
#   f  three groups: fitFeatureModel() on two of them (the MRexperiment
#      subset before cumNorm(), as metagenomeseq(contrast = )).
#   g  b with libSize() as the normalization factors (norm = 'percent').
#   h  every feature positive in every sample: equal df, so limma 4's
#      squeezeVar() uses fitFDist().

lib <- Sys.getenv('MGS_LIB')
if (nzchar(lib)) .libPaths(c(strsplit(lib, ':', fixed = TRUE)[[1]], .libPaths()))
suppressMessages({ library(metagenomeSeq); library(limma); library(glmnet) })
stopifnot(
  packageVersion('metagenomeSeq') == '1.56.0', packageVersion('limma') == '4.0.0',
  packageVersion('glmnet') == '5.2' )

ref <- list(versions = c(metagenomeSeq = '1.56.0', limma = '4.0.0', glmnet = '5.2'))

# x: samples x features.
mr <- function (x, nf = NULL) {
  obj <- newMRexperiment(t(x))
  if (is.null(nf)) suppressMessages(cumNorm(obj, p = cumNormStatFast(obj)))
  else { normFactors(obj) <- nf; obj }
}

# fitFeatureModel() with glmnet(thresh = 1e-14), for szero = TRUE: glmnet's
# default threshold (1e-7) stops its penalized logistic fits up to about 1e-2
# from the optimum on nearly separated features (1e-5 with 1e-14); ecodive
# solves them to convergence. (Only the call is changed, by running metagenomeSeq's own
# functions with a `glmnet` that sets thresh.)
ffm_tight <- local({
  e <- new.env(parent = asNamespace('metagenomeSeq'))
  e$glmnet <- function (...) glmnet::glmnet(..., thresh = 1e-14)
  e$fitZeroLogNormal <- metagenomeSeq:::fitZeroLogNormal
  environment(e$fitZeroLogNormal) <- e
  f <- metagenomeSeq::fitFeatureModel
  environment(f) <- e
  f
})

ffm <- function (x, grp, szero = FALSE, spos = TRUE, nf = NULL, tight = FALSE) {
  obj <- mr(x, nf)
  mod <- model.matrix(~ grp)
  fn  <- if (tight) ffm_tight else fitFeatureModel
  fit <- suppressWarnings(fn(obj, mod, szero = szero, spos = spos))
  z   <- fit@fitZeroLogNormal
  # MRcoefs(fit)'s adjPvalues are p.adjust(pvalues, "fdr"), but it finds a
  # fitFeatureModel() result by its call's name, which `fn` hides.
  padj <- p.adjust(fit@pvalues, 'fdr')
  list(
    norm_factors = unname(normFactors(obj)),
    log_fc       = unname(z$logFC),
    adj_factor   = unname(z$adjFactor),
    se           = unname(z$se),
    fitln        = unname(as.matrix(z$fitln)),
    fitzero      = unname(as.matrix(z$fitzero)),
    tau_pos      = z$tauPos,
    tau_zero     = z$tauZero,
    exclude      = sort(unname(z$exclude)),
    zero_exclude = sort(unname(z$zeroExclude)),
    p_value      = unname(fit@pvalues),
    p_adjusted   = unname(padj) )
}

zig <- function (x, mod, css = TRUE, df = 'modified', maxit = 10, z = FALSE) {
  obj <- mr(x)
  fit <- suppressWarnings(fitZig(
    obj, mod, useCSSoffset = css,
    control = zigControl(maxit = maxit, dfMethod = df, verbose = FALSE) ))
  K   <- setdiff(seq_len(ncol(mod)), 1L)
  out <- list(
    norm_factors = unname(normFactors(obj)),
    coef         = unname(fit@fit$coefficients),
    sdu          = unname(fit@fit$stdev.unscaled),
    sigma        = unname(fit@fit$sigma),
    df           = unname(fit@fit$df.residual),
    amean        = unname(fit@fit$Amean),
    active       = unname(as.vector(fit@stillActive)),
    zero_coef    = unname(fit@zeroCoef$zeroCoef),
    df_prior     = fit@eb$df.prior,
    s2_prior     = fit@eb$s2.prior,
    t            = unname(fit@eb$t[, K, drop = FALSE]),
    p_value      = unname(fit@eb$p.value[, K, drop = FALSE]),
    n_effective  = unname(calculateEffectiveSamples(fit)),
    p_adjusted   = sapply(K, function (k)
      MRcoefs(fit, by = k, number = ncol(x), group = 4)[colnames(x), 'adjPvalues']) )
  if (z) out$z <- unname(t(fit@z))
  out
}


#--------------------------------------------------------
# a: lungData.
#--------------------------------------------------------
data(lungData)
lung <- lungData[, -which(is.na(pData(lungData)$SmokingStatus))]
lung <- filterData(lung, present = 30, depth = 1)
xa   <- t(MRcounts(lung))
storage.mode(xa) <- 'integer'
pa   <- data.frame(
  smoking = as.character(pData(lung)$SmokingStatus),
  site    = as.character(pData(lung)$SampleType), stringsAsFactors = FALSE )
ref$a <- list(
  x = xa, meta = pa,
  ffm  = ffm(xa, pa$smoking),
  zig1 = zig(xa, model.matrix(~ smoking, pa)),
  zig2 = zig(xa, model.matrix(~ smoking + site, pa)) )


#--------------------------------------------------------
# b, c, e, g: a sparse simulated table.
#--------------------------------------------------------
set.seed(94)
n <- 40; D <- 300
mu <- exp(runif(D, -1, 5))
xb <- matrix(rnbinom(n * D, mu = rep(mu, each = n), size = 0.4), n, D)
xb[21:40, 1:25] <- xb[21:40, 1:25] * 4L
xb[, 290:291] <- 0L                                  # all zero
xb[, 292] <- 0L; xb[c(3, 30), 292] <- 5L             # two values
colnames(xb) <- sprintf('f%03d', 1:D)
rownames(xb) <- sprintf('s%02d', 1:n)
gb  <- rep(c('ctrl', 'trt'), each = 20)
age <- round(runif(n, 20, 70))
ref$b <- list(x = xb, groups = gb, age = age, ffm = ffm(xb, gb), zig = zig(xb, model.matrix(~ gb)))
ref$c <- list(
  szero       = ffm(xb, gb, szero = TRUE),
  szero_tight = ffm(xb, gb, szero = TRUE, tight = TRUE),
  nospos      = ffm(xb, gb, spos = FALSE) )
ref$e <- list(
  cov   = zig(xb, model.matrix(~ gb + age)),
  nocss = zig(xb, model.matrix(~ gb), css = FALSE),
  dfdef = zig(xb, model.matrix(~ gb), df = 'default'),
  it1   = zig(xb[, 1:60], model.matrix(~ gb), maxit = 1, z = TRUE),
  it2   = zig(xb[, 1:60], model.matrix(~ gb), maxit = 2, z = TRUE),
  it3   = zig(xb[, 1:60], model.matrix(~ gb), maxit = 3, z = TRUE) )
ref$g <- list(ffm = ffm(xb, gb, nf = rowSums(xb)))


#--------------------------------------------------------
# d: the exclusion rules.
#--------------------------------------------------------
set.seed(7)
n  <- 16
gd <- rep(c('a', 'b'), each = 8)
xd <- matrix(rnbinom(n * 40, mu = 30, size = 1), n, 40)
xd[, 1]  <- c(5, rep(0, 7), 3, 8, 0, 2, 9, 0, 4, 1)      # one positive in a
xd[, 2]  <- rpois(n, 50) + 1                             # all positive
xd[, 3]  <- c(7, 7, 0, 7, 0, 7, 7, 0, 7, 0, 7, 7, 7, 0, 7, 7)   # constant positives
xd[, 4]  <- c(rep(0, 8), 3, 1, 4, 1, 5, 9, 2, 6)         # positive in b only
xd[, 5]  <- 0                                            # all zero
xd[, 6]  <- c(1, 0, 0, 0, 0, 0, 0, 2, 3, 0, 0, 0, 0, 0, 0, 4)   # few positives
xd[, 7]  <- c(rpois(14, 20) + 1, 0, 0)                   # all but two positive
colnames(xd) <- sprintf('d%02d', 1:40)
rownames(xd) <- sprintf('s%02d', 1:n)
ref$d <- list(x = xd, groups = gd, ffm = ffm(xd, gd), nospos = ffm(xd, gd, spos = FALSE))
# A single excluded feature.
xd1 <- xd[, c(1, 8:40)]
ref$d1 <- list(x = xd1, ffm = ffm(xd1, gd))


#--------------------------------------------------------
# f: two of three groups.
#--------------------------------------------------------
set.seed(11)
n  <- 30
gf <- rep(c('x', 'y', 'z'), each = 10)
xf <- matrix(rnbinom(n * 120, mu = rep(exp(runif(120, 0, 4)), each = n), size = 0.6), n, 120)
xf[gf == 'z', 1:10] <- xf[gf == 'z', 1:10] * 3L
colnames(xf) <- sprintf('g%03d', 1:120)
keep <- gf != 'y'
ref$f <- list(x = xf, groups = gf, ffm = ffm(xf[keep, ], factor(gf[keep], c('x', 'z'))))


#--------------------------------------------------------
# h: equal df.
#--------------------------------------------------------
set.seed(21)
xh <- matrix(rnbinom(12 * 50, mu = rep(exp(runif(50, 2, 5)), each = 12), size = 2) + 1L, 12, 50)
colnames(xh) <- sprintf('h%02d', 1:50)
gh <- rep(c('a', 'b'), each = 6)
ref$h <- list(x = xh, groups = gh, ffm = ffm(xh, gh))


saveRDS(ref, 'tests/full/expected/metagenomeseq.rds', version = 2, compress = 'xz')
cat('Wrote tests/full/expected/metagenomeseq.rds,',
    file.size('tests/full/expected/metagenomeseq.rds'), 'bytes\n')
