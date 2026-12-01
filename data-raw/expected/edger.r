# Writes tests/full/expected/edger.rds: inputs and reference results for
# test-edger.r, so that the tests need no reference package.
#
# Run from the package root, with edgeR 5.0.0 and limma 4.0.0
# (Bioconductor 3.24; both GPL, run for their outputs only) in the library
# set by EDGER_LIB (they install from source on R >= 4.3):
#
#     EDGER_LIB=<lib> Rscript data-raw/expected/edger.r
#
# Cases (written samples x features):
#   a  12 samples, 2 groups, 500 NB features: filterByExpr(), TMM,
#      glmQLFit() (the dispersion, average.ql.dispersion, AveLogCPM,
#      adjusted deviances and df, the prior and posterior, fitted values,
#      log fold changes), glmQLFTest().
#   b  40 samples, ~ g + x (3 groups, a numeric covariate), sparse
#      (microbiome-like): as a, plus each coefficient, the F-test of g
#      (coef = 2:3), the contrast b - c, and abundance.trend = FALSE.
#   c  10 samples, 2 groups, small counts, no filtering.
#   d  fitFDistUnequalDF1() on designed vectors (with and without a
#      covariate; zeros, NA, df below 0.01, equal df, more than 500
#      values), and weightedLowess() on designed scatterplots.
# Only case a keeps its fitted values (the fixture's size).

lib <- Sys.getenv('EDGER_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({ library(limma); library(edgeR) })
stopifnot(packageVersion('limma') == '4.0.0', packageVersion('edgeR') == '5.0.0')

ref <- list(versions = c(limma = '4.0.0', edgeR = '5.0.0'))

# edgeR's QL pipeline on `cnt` (samples x features), as the User's Guide.
ql <- function (cnt, design, coefs = list(), contrasts = list(), trend = TRUE, filter = TRUE, fitted = FALSE) {
  d    <- DGEList(t(cnt))
  keep <- if (filter) filterByExpr(d, design) else rep(TRUE, ncol(cnt))
  d    <- d[keep, , keep.lib.sizes = FALSE]
  d    <- normLibSizes(d)
  fit  <- glmQLFit(d, design, abundance.trend = trend)
  tab  <- function (tt) data.frame(          # (no logFC for several coefficients)
    logFC = if (is.null(tt$table$logFC)) NA_real_ else tt$table$logFC,
    logCPM = tt$table$logCPM, F = tt$table$F, p = tt$table$PValue,
    df_total = tt$df.total )
  list(
    keep          = unname(keep),
    lib_size      = d$samples$lib.size,
    norm_factors  = d$samples$norm.factors,
    dispersion    = fit$dispersion[1],
    average_ql    = fit$average.ql.dispersion,
    ave_log_cpm   = unname(fit$AveLogCPM),
    deviance_adj  = unname(fit$deviance.adj),
    df_adj        = unname(fit$df.residual.adj),
    df_prior      = unname(fit$df.prior),
    s2_prior      = unname(fit$s2.prior),
    s2_post       = unname(fit$s2.post),
    fitted        = if (fitted) unname(fit$fitted.values),
    coef          = lapply(coefs, function (j) tab(glmQLFTest(fit, coef = j))),
    contrast      = lapply(contrasts, function (cc) tab(glmQLFTest(fit, contrast = cc))) )
}


#--------------------------------------------------------
# a: 12 samples, 2 groups.
#--------------------------------------------------------
set.seed(1)
mu <- exp(runif(500, 0, 6))
a  <- matrix(rnbinom(12 * 500, mu = rep(mu, each = 12), size = 3), 12, 500)
a[7:12, 1:30] <- a[7:12, 1:30] * 3
colnames(a) <- paste0('f', 1:500)
ref$a_counts <- a
ref$a_groups <- rep(c('a', 'b'), each = 6)
ref$a <- ql(a, model.matrix(~ g, data.frame(g = ref$a_groups)), coefs = list(gb = 2), fitted = TRUE)


#--------------------------------------------------------
# b: 40 samples, ~ g + x, sparse.
#--------------------------------------------------------
set.seed(2)
mu <- exp(rnorm(800, 1, 2)); pz <- runif(800, 0, 0.7)
b  <- matrix(rnbinom(40 * 800, mu = rep(mu, each = 40), size = 0.7), 40, 800) *
      matrix(rbinom(40 * 800, 1, rep(1 - pz, each = 40)), 40, 800)
colnames(b) <- paste0('t', 1:800)
meta <- data.frame(g = rep(c('a', 'b', 'c'), length.out = 40), x = round(rnorm(40), 3))
b[meta$g == 'b', 1:40] <- b[meta$g == 'b', 1:40] * 4
b <- b[, colSums(b) > 0]
ref$b_counts <- b
ref$b_meta   <- meta
Xb <- model.matrix(~ g + x, meta)
ref$b <- ql(b, Xb, coefs = list(gb = 2, gc = 3, x = 4, g = 2:3), contrasts = list(bc = c(0, 1, -1, 0)))
ref$b_notrend <- ql(b, Xb, coefs = list(gb = 2), trend = FALSE)


#--------------------------------------------------------
# c: small counts, no filtering.
#--------------------------------------------------------
set.seed(3)
mu <- exp(runif(300, -3, 1.5))
cc <- matrix(rnbinom(10 * 300, mu = rep(mu, each = 10), size = 1), 10, 300)
cc <- cc[, colSums(cc) > 0]
colnames(cc) <- paste0('s', seq_len(ncol(cc)))
ref$c_counts <- cc
ref$c_groups <- rep(c('a', 'b'), each = 5)
ref$c <- ql(cc, model.matrix(~ g, data.frame(g = ref$c_groups)), coefs = list(gb = 2), filter = FALSE)


#--------------------------------------------------------
# d: fitFDistUnequalDF1() and weightedLowess().
#--------------------------------------------------------
fu <- function (x, df1, cov = NULL) {
  r <- fitFDistUnequalDF1(x, df1, covariate = cov)
  list(x = x, df1 = df1, cov = cov, scale = unname(r$scale), df2 = r$df2)
}
set.seed(7)
d   <- list()
G   <- 200
df1 <- round(runif(G, 0.3, 10), 4)
d$df6    <- fu(round(2 * rf(G, df1, 6), 6), df1)
d$df60   <- fu(round(2 * rf(G, df1, 60), 6), df1)
d$df3    <- fu(round(2 * rf(G, df1, 3), 6), df1)
x <- round(2 * rf(G, df1, 6), 6); x[1:5] <- 0
d$zeros  <- fu(x, df1)
x <- round(2 * rf(G, df1, 6), 6); x[1:3] <- NA
d$na     <- fu(x, df1)
dd <- df1; dd[1:3] <- c(0.005, 0.001, 0.0099)
d$tinydf <- fu(round(2 * rf(G, df1, 6), 6), dd)
x <- round(2 * rf(G, df1, 6), 6); x[1:120] <- 0
d$maj0   <- fu(x, df1)
d$equal  <- fu(round(2 * rf(G, 4, 6), 6), rep(4, G))
d$two    <- fu(c(1.3, 2.9), c(3, 4))
for (G in c(30, 600)) {
  df1 <- round(runif(G, 0.3, 12), 4); cv <- round(runif(G, -2, 8), 4)
  d[[paste0('cov', G)]] <- fu(round(exp(0.3 * sin(cv)) * rf(G, df1, 7), 6), df1, cv)
}
df1 <- c(round(runif(150, 1e-4, 1e-3), 6), round(runif(450, 3, 9), 4)); cv <- round(runif(600), 4)
d$cov_tiny <- fu(round(rf(600, df1, 7), 6), df1, cv)
cv <- round(runif(300), 4)
d$cov_equal <- fu(round(rf(300, 4, 7), 6), rep(4, 300), cv)
x <- round(rf(700, 4, 7), 6); x[1:5] <- NA; cv <- round(runif(700), 4)
d$cov_na <- fu(x, rep(4, 700), cv)
df1 <- round(runif(300, 50, 900), 3); cv <- round(runif(300), 4)
d$cov_bigdf <- fu(round(rf(300, df1, 7), 6), df1, cv)
ref$ufd <- d

wl <- list()
for (k in 1:4) {
  n  <- c(50, 400, 300, 600)[k]
  x  <- if (k == 3) round(runif(n) * 5) else round(runif(n, -2, 8), 4)
  y  <- round(sin(x) + rnorm(n, sd = 0.3), 4)
  w  <- round(runif(n, 0.1, 3), 4)
  sp <- c(0.5, 0.3, 0.3, 1)[k]
  wl[[k]] <- list(x = x, y = y, w = w, span = sp,
                  fit = weightedLowess(x, y, w, span = sp, iterations = 1, npts = 200)$fitted)
}
ref$wlowess <- wl

saveRDS(ref, file.path('tests', 'full', 'expected', 'edger.rds'), version = 2)
