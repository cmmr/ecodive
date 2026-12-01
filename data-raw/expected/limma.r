# Writes tests/full/expected/limma.rds: inputs and reference results for
# test-limma.r, so that the tests need no reference package.
#
# Run from the package root, with limma 4.0.0 and edgeR 5.0.0
# (Bioconductor 3.24; both GPL, run for their outputs only) and statmod in
# the library set by LIMMA_LIB (they install from source on R >= 4.3):
#
#     LIMMA_LIB=<lib> Rscript data-raw/expected/limma.r
#
# Cases (written samples x features):
#   a  12 samples, 2 groups, 500 NB features: edgeR's filterByExpr(), TMM
#      (normLibSizes()), voom(save.plot = TRUE), lmFit(), eBayes(),
#      topTable() with confint.
#   b  40 samples, ~ g + x (3 groups, a numeric covariate), sparse
#      (microbiome-like): as a, plus the F-test of g, the contrast b - c
#      (contrasts.fit()), voom with span = 0.5 (adaptive.span = FALSE, as
#      limma < 3.61), and voom without filtering on the column totals.
#   c  limma() on b's table: lmFit() + eBayes() of the log relative
#      abundances (normalize(, 'log'), pseudocount 0.5), with and without
#      trend = TRUE; and of the rclr (zeros missing: unequal df, limma 4's
#      default eBayes(), i.e. fitFDistUnequalDF1(), with and without trend).
#   d  fitFDist() / squeezeVar() on designed vectors: equal and unequal
#      df, zeros, a majority of zeros, NA and df 0, one value, spline
#      trends for 2 to 300 values (with tied covariates); and
#      trigammaInverse() and statmod's logmdigamma() on grids.
#   e  filterByExpr() on 16 random tables and designs.
#   f  normLibSizes(method = "RLE") on a table with an odd number of
#      all-positive features (ecodive's 'rle' takes the median of log
#      ratios, edgeR's of ratios: equal for an odd number).

lib <- Sys.getenv('LIMMA_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({ library(limma); library(edgeR); library(statmod) })
stopifnot(packageVersion('limma') == '4.0.0', packageVersion('edgeR') == '5.0.0')

ref <- list(versions = c(limma = '4.0.0', edgeR = '5.0.0'))

# limma's results for a voom (or plain) fit, as plain vectors: the
# hyperparameters, and topTable()'s columns for each of `coefs` (with
# `full`, also the fit's unscaled SDs, sigma and df).
tables <- function (fit, eb, coefs, full = FALSE) {
  out <- list(
    amean    = unname(fit$Amean),
    df_prior = eb$df.prior,
    s2_prior = unname(eb$s2.prior),
    s2_post  = unname(eb$s2.post) )
  if (full) {
    out$stdev_unscaled <- unname(fit$stdev.unscaled)
    out$sigma          <- unname(fit$sigma)
    out$df_residual    <- unname(fit$df.residual)
    out$df_total       <- unname(eb$df.total)
  }
  out$top <- lapply(stats::setNames(coefs, coefs), function (cf) {
    tt <- topTable(eb, coef = cf, number = Inf, sort.by = 'none', confint = TRUE)
    data.frame(logFC = tt$logFC, CI.L = tt$CI.L, t = tt$t, p = tt$P.Value, adj = tt$adj.P.Val)
  })
  out
}

voom_ref <- function (cnt, design, weights = FALSE, ...) {
  y <- DGEList(cnt)
  keep <- filterByExpr(y, design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  v <- voom(y, design, save.plot = TRUE, ...)
  fit <- lmFit(v, design)
  eb  <- eBayes(fit)
  c(list(
    keep    = unname(keep),
    lib     = y$samples$lib.size * y$samples$norm.factors,
    nf      = y$samples$norm.factors,
    span    = v$span,
    xy      = unname(cbind(v$voom.xy$x, v$voom.xy$y)),
    line    = unname(cbind(v$voom.line$x, v$voom.line$y)),
    weights = if (weights) unname(v$weights) ),
    tables(fit, eb, colnames(design)[-1], full = weights) )
}


#--------------------------------------------------------
# a: 12 samples, 2 groups.
#--------------------------------------------------------
set.seed(87)
n  <- 12; G <- 500
mu <- exp(rnorm(G, 3, 1.8))
a  <- matrix(rnbinom(G * n, mu = mu %o% runif(n, 0.5, 2), size = 3), G, n)
a[1:15, 7:12] <- a[1:15, 7:12] * 3
rownames(a) <- paste0('f', seq_len(G))
colnames(a) <- paste0('s', seq_len(n))
a_meta <- data.frame(g = rep(c('a', 'b'), each = 6), row.names = colnames(a))
storage.mode(a) <- 'integer'
ref$a_counts <- t(a)
ref$a_meta   <- a_meta
ref$a        <- voom_ref(a, model.matrix(~ g, a_meta), weights = TRUE)


#--------------------------------------------------------
# b: 40 samples, ~ g + x, sparse.
#--------------------------------------------------------
n  <- 40; G <- 400
mu <- exp(rnorm(G, 1, 2.2))
b  <- matrix(rnbinom(G * n, mu = mu %o% exp(rnorm(n, 0, 0.6)), size = 0.6), G, n)
b[1:10, 1:13] <- b[1:10, 1:13] * 5
rownames(b) <- paste0('t', seq_len(G))
colnames(b) <- paste0('s', seq_len(n))
b_meta <- data.frame(
  g = rep(c('a', 'b', 'c'), length.out = n), x = round(rnorm(n), 3),
  row.names = colnames(b) )
Xb <- model.matrix(~ g + x, b_meta)
storage.mode(b) <- 'integer'
ref$b_counts <- t(b)
ref$b_meta   <- b_meta
ref$b        <- voom_ref(b, Xb)

y  <- DGEList(b); keep <- filterByExpr(y, Xb)
y  <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
v  <- voom(y, Xb)
fb <- lmFit(v, Xb)
eb <- eBayes(fb)
tt <- topTable(eb, coef = c('gb', 'gc'), number = Inf, sort.by = 'none')
ref$b_f <- data.frame(F = tt$F, p = tt$P.Value, adj = tt$adj.P.Val)
ec <- eBayes(contrasts.fit(fb, c(0, 1, -1, 0)))
tt <- topTable(ec, number = Inf, sort.by = 'none', confint = TRUE)
ref$b_contrast <- data.frame(
  logFC = tt$logFC, CI.L = tt$CI.L, t = tt$t, p = tt$P.Value, adj = tt$adj.P.Val,
  df_prior = ec$df.prior )

v5 <- voom(y, Xb, span = 0.5, adaptive.span = FALSE)
e5 <- eBayes(lmFit(v5, Xb))
ref$b_span05 <- tables(lmFit(v5, Xb), e5, 'x')

y0 <- DGEList(b)
v0 <- voom(y0, Xb, save.plot = TRUE)
e0 <- eBayes(lmFit(v0, Xb))
ref$b_nofilter <- c(
  list(n_xy = length(v0$voom.xy$x), lib = y0$samples$lib.size),
  tables(lmFit(v0, Xb), e0, 'gb') )


#--------------------------------------------------------
# c: limma() on b's table.
#--------------------------------------------------------
lb <- log(t(b) + 0.5)
lb <- lb - log(rowSums(t(b) + 0.5))
fl <- lmFit(t(lb), Xb)
ref$c_log   <- tables(fl, eBayes(fl), c('gb', 'x'))
ref$c_trend <- tables(fl, eBayes(fl, trend = TRUE), 'x')
tt <- topTable(eBayes(fl), coef = c('gb', 'gc'), number = Inf, sort.by = 'none')
ref$c_f <- data.frame(F = tt$F, p = tt$P.Value, adj = tt$adj.P.Val)

# rclr: the clr of each sample's non-zero values, zeros missing; of the
# features in at least 6 samples (most then have residual df).
keep_rc <- rowSums(b > 0) >= 6
rc <- t(apply(t(b[keep_rc, ]), 1, function (x) {
  z <- x == 0; v <- rep(NA_real_, length(x))
  v[!z] <- log(x[!z]) - mean(log(x[!z])); v }))
fr <- suppressWarnings(lmFit(t(rc), Xb))
ref$c_rclr_keep <- keep_rc
# limma 4's eBayes() default: fitFDistUnequalDF1() for the unequal df.
ref$c_rclr <- tables(fr, eBayes(fr), c('gb', 'x'), full = TRUE)
ref$c_rclr_trend <- tables(fr, eBayes(fr, trend = TRUE), c('gb', 'x'))


#--------------------------------------------------------
# d: fitFDist() and squeezeVar() on designed vectors.
#--------------------------------------------------------
set.seed(2026)
d <- list()
ff <- function (x, df1, cov = NULL) {
  r <- suppressWarnings(fitFDist(x, df1, covariate = cov))
  list(x = x, df1 = df1, cov = cov, scale = unname(r$scale), df2 = r$df2)
}
x1 <- rf(200, 5, 12) * 1.7
d$equal     <- ff(x1, 5)
d$unequal   <- ff(x1, sample(c(2, 3, 5, 8), 200, TRUE))
x2 <- x1; x2[1:7] <- 0
d$zeros     <- ff(x2, 5)
d$half      <- ff(c(rep(0, 6), 1, 2, 3), 4)
d$allzero   <- ff(rep(0, 5), 3)
x3 <- x1; x3[c(4, 9)] <- NA; dd3 <- rep(6, 200); dd3[c(2, 3)] <- 0
d$na_df0    <- ff(x3, dd3)
d$tiny      <- ff(c(x1[1:50], 1e-30, 1e-20), 7)
d$one       <- ff(2.5, 4)
d$two       <- ff(c(1, 3), 4)
d$constant  <- ff(rep(2, 10), 5)
d$bigdf     <- ff(x1, 1e6)
for (G in c(2, 3, 4, 5, 6, 10, 29, 30, 31, 300)) {
  cv <- sort(runif(G, 0, 12))
  xs <- exp(sin(cv / 2)) * rf(G, 4, 10)
  d[[paste0('trend', G)]] <- ff(xs, 4, cv)
}
for (u in c(2, 3, 4)) {
  cv <- sort(sample(seq_len(u), 40, TRUE))
  d[[paste0('ties', u)]] <- ff(exp(sin(cv)) * rf(40, 4, 10), 4, cv)
}
cv <- runif(60, 0, 10); xs <- exp(-0.2 * cv) * rf(60, 3, 8); xs[c(5, 6)] <- NA
d$trend_na <- ff(xs, 3, cv)
d$trend_unequal <- ff(exp(-0.2 * cv) * rf(60, 3, 8), sample(2:6, 60, TRUE), cv)
ref$fdist <- d

s2 <- rchisq(200, 6) / 6 * 0.8; dfv <- rep(6, 200); dfv[1:3] <- 0
sq <- squeezeVar(s2, dfv)
ref$squeeze <- list(var = s2, df = dfv, var_post = sq$var.post, var_prior = sq$var.prior, df_prior = sq$df.prior)
am <- runif(200, 0, 8)
sq <- squeezeVar(s2 * exp(-0.2 * am), 6, covariate = am)
ref$squeeze_trend <- list(var = s2 * exp(-0.2 * am), df = 6, cov = am,
                          var_post = sq$var.post, var_prior = sq$var.prior, df_prior = sq$df.prior)

tg <- c(1e-8, 1e-6 - 1e-12, 1e-6, 1e-4, 0.01, 0.1, 0.5, 1, 2, 10, 100, 1e4, 1e7, 1e7 + 1, 1e9)
ref$trigamma_inverse <- data.frame(x = tg, y = trigammaInverse(tg))
lg <- c(1e-3, 0.1, 0.5, 1, 2.5, 5, 9.99, 10, 50, 1e3, 1e6, 1e10)
ref$logmdigamma <- data.frame(x = lg, y = logmdigamma(lg))


#--------------------------------------------------------
# e: filterByExpr() on random tables and designs.
#--------------------------------------------------------
set.seed(4)
ref$filter <- lapply(1:16, function (k) {
  n  <- sample(c(5:20, 30), 1)
  G  <- 30
  y  <- matrix(rnbinom(G * n, mu = exp(rnorm(G, 2.5, 1.5)) %o% runif(n, .3, 3), size = 1), G, n)
  if (k %% 4 == 0) y <- y + round(runif(G * n), 1) else storage.mode(y) <- 'integer'
  meta <- data.frame(
    g = rep(c('a', 'b', 'c'), length.out = n)[sample(n)], x = round(rnorm(n), 2) )
  f <- list(~ g, ~ x, ~ g + x)[[1 + k %% 3]]
  list(counts = t(y), meta = meta, formula = f,
       keep = unname(filterByExpr(y, model.matrix(f, meta)))) })


#--------------------------------------------------------
# f: edgeR's RLE factors (odd number of all-positive features).
#--------------------------------------------------------
set.seed(6)
r <- matrix(rnbinom(10 * 61, mu = 50, size = 4) + 1L, 61, 10)
ref$rle_counts <- t(r)
ref$rle_nf     <- normLibSizes(DGEList(r), method = 'RLE')$samples$norm.factors


saveRDS(ref, file.path('tests', 'full', 'expected', 'limma.rds'), version = 2)
