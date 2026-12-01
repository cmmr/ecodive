# Writes tests/full/expected/edger_lrt.rds: inputs and reference results for
# test-edger_lrt.r (edger_lrt(), edger_exact()) and for edger(robust =
# TRUE), so that the tests need no reference package.
#
# Run from the package root, with edgeR 5.0.0 and limma 4.0.0
# (Bioconductor 3.24; both GPL, run for their outputs only) in the library
# set by EDGER_LIB:
#
#     EDGER_LIB=<lib> Rscript data-raw/expected/edger_lrt.r
#
# Cases (written samples x features):
#   a  12 samples, 2 groups, 500 NB features (as edger.r's case a):
#      filterByExpr(), TMM; estimateDisp() with the design and classic
#      (group, no design); glmFit() + glmLRT(); exactTest() (with counts
#      above 900, the beta approximation).
#   b  40 samples, ~ g + x (3 groups), sparse: estimateDisp(), glmLRT() of
#      each coefficient, of g (coef = 2:3) and of the contrast b - c;
#      classic estimateDisp() by g, exactTest() of b vs a and c vs b.
#   c  10 samples, small counts, one sample with a tiny library, no
#      filtering (features with fewer than 5 counts, inside the AveLogCPM
#      range): both pipelines.
#   p  Poisson counts, 12 samples: glmLRT() with tiny dispersions.
#   q  glmQLFit(robust = TRUE): case a with outlier features, and case b.
#   r  fitFDistUnequalDF1(robust = TRUE) on designed vectors (with and
#      without a covariate; no outliers; NA; df below 0.01; zeros).
#   l  locfitByCol() on designed matrices (ties, unsorted x).

lib <- Sys.getenv('EDGER_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({ library(limma); library(edgeR) })
stopifnot(packageVersion('limma') == '4.0.0', packageVersion('edgeR') == '5.0.0')

ref <- list(versions = c(limma = '4.0.0', edgeR = '5.0.0'))

prep <- function (cnt, design, filter = TRUE, group = NULL) {
  d    <- DGEList(t(cnt), group = group)
  keep <- if (filter) filterByExpr(d, design) else rep(TRUE, ncol(cnt))
  d    <- d[keep, , keep.lib.sizes = FALSE]
  list(d = normLibSizes(d), keep = unname(keep))
}

disp <- function (e) list(
  common   = e$common.dispersion, trended = unname(e$trended.dispersion),
  tagwise  = unname(e$tagwise.dispersion), prior_df = e$prior.df,
  prior_n  = e$prior.n, span = e$span, ave_log_cpm = unname(e$AveLogCPM) )

lrt <- function (cnt, design, coefs = list(), contrasts = list(), filter = TRUE) {
  p <- prep(cnt, design, filter)
  e <- estimateDisp(p$d, design)
  f <- glmFit(e, design)
  tab <- function (tt) data.frame(
    logFC = if (is.null(tt$table$logFC)) NA_real_ else tt$table$logFC,
    logCPM = tt$table$logCPM, LR = tt$table$LR, p = tt$table$PValue )
  c(list(keep = p$keep, lib_size = p$d$samples$lib.size, norm_factors = p$d$samples$norm.factors),
    disp(e),
    list(coef     = lapply(coefs, function (j) tab(glmLRT(f, coef = j))),
         contrast = lapply(contrasts, function (cc) tab(glmLRT(f, contrast = cc)))) )
}

exact <- function (cnt, group, pairs, filter = TRUE) {
  design <- model.matrix(~ factor(group))
  p <- prep(cnt, design, filter, group = factor(group))
  e <- estimateDisp(p$d)
  c(list(keep = p$keep), disp(e),
    list(tests = lapply(pairs, function (pr) {
      tt <- exactTest(e, pair = pr)
      data.frame(logFC = tt$table$logFC, logCPM = tt$table$logCPM, p = tt$table$PValue) })) )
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
Xa <- model.matrix(~ g, data.frame(g = ref$a_groups))
ref$a_lrt   <- lrt(a, Xa, coefs = list(gb = 2))
ref$a_exact <- exact(a, ref$a_groups, list(ab = c('a', 'b')))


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
b[meta$g == 'c', 41:45] <- 0
b <- b[, colSums(b) > 0]
ref$b_counts <- b
ref$b_meta   <- meta
Xb <- model.matrix(~ g + x, meta)
ref$b_lrt   <- lrt(b, Xb, coefs = list(gb = 2, gc = 3, x = 4, g = 2:3), contrasts = list(bc = c(0, 1, -1, 0)))
ref$b_exact <- exact(b, meta$g, list(ba = c('a', 'b'), cb = c('b', 'c')))


#--------------------------------------------------------
# c: small counts, a tiny library, no filtering.
#--------------------------------------------------------
set.seed(9)
mu <- exp(runif(300, -1, 4))
cc <- matrix(rnbinom(10 * 300, mu = rep(mu, each = 10), size = 2), 10, 300)
cc[1, ] <- rbinom(300, 3, 0.02)
cc[1, 1:12] <- 4; cc[-1, 1:12] <- 0
cc <- cc[, colSums(cc) > 0]
colnames(cc) <- paste0('s', seq_len(ncol(cc)))
ref$c_counts <- cc
ref$c_groups <- rep(c('a', 'b'), each = 5)
Xc <- model.matrix(~ g, data.frame(g = ref$c_groups))
ref$c_lrt   <- lrt(cc, Xc, coefs = list(gb = 2), filter = FALSE)
ref$c_exact <- exact(cc, ref$c_groups, list(ab = c('a', 'b')), filter = FALSE)


#--------------------------------------------------------
# p: Poisson counts (dispersions below 1e-4: edgeR's series deviance).
#--------------------------------------------------------
set.seed(12)
pc <- matrix(rpois(12 * 150, rep(exp(seq(3, 7, length.out = 150)), each = 12)), 12, 150)
colnames(pc) <- paste0('p', 1:150)
ref$p_counts <- pc
ref$p_lrt    <- lrt(pc, Xa, coefs = list(gb = 2))


#--------------------------------------------------------
# q: glmQLFit(robust = TRUE).
#--------------------------------------------------------
qlr <- function (cnt, design, coef, trend = TRUE) {
  p <- prep(cnt, design)
  f <- glmQLFit(p$d, design, robust = TRUE, abundance.trend = trend)
  t <- glmQLFTest(f, coef = coef)
  list(keep = p$keep, dispersion = f$dispersion[1], average_ql = f$average.ql.dispersion,
       ave_log_cpm = unname(f$AveLogCPM), deviance_adj = unname(f$deviance.adj),
       df_adj = unname(f$df.residual.adj),
       s2_prior = unname(f$s2.prior), df_prior = unname(f$df.prior), s2_post = unname(f$s2.post),
       F = t$table$F, p = t$table$PValue, df_total = t$df.total)
}
qa <- a
set.seed(4)
k  <- 101:112
qa[, k] <- qa[, k] * matrix(rexp(12 * length(k), 1 / 3), 12)   # hypervariable
qa[, k] <- round(qa[, k])
ref$q_counts <- qa
ref$q_a       <- qlr(qa, Xa, 2)
ref$q_a_flat  <- qlr(qa, Xa, 2, trend = FALSE)
ref$q_b       <- qlr(b, Xb, 2)


#--------------------------------------------------------
# r: fitFDistUnequalDF1(robust = TRUE).
#--------------------------------------------------------
fr <- function (x, df1, cov = NULL) {
  r <- suppressWarnings(fitFDistUnequalDF1(x, df1, covariate = cov, robust = TRUE))
  list(x = x, df1 = df1, cov = cov, scale = unname(r$scale), df2 = r$df2,
       df2_outlier = if (is.null(r$df2.outlier)) NA_real_ else r$df2.outlier,
       df2_shrunk = if (is.null(r$df2.shrunk)) NULL else unname(r$df2.shrunk))
}
set.seed(7)
rr <- list()
for (s in 1:8) {
  G   <- c(300, 80, 600, 300, 200, 300, 300, 300)[s]
  df1 <- if (s == 5) rep(4, G) else round(runif(G, 0.3, 10), 4)
  cv  <- if (s %in% c(2, 3, 8)) round(runif(G, -2, 8), 4) else NULL
  x   <- round((if (!is.null(cv)) exp(0.3 * sin(cv)) else 1) * 2 * rf(G, df1, 6), 6)
  nout <- c(6, 3, 20, 0, 4, 6, 6, 6)[s]
  if (nout) { k <- sample(G, nout); x[k] <- round(x[k] * runif(nout, 10, 60), 6) }
  if (s == 6) { x[1:3] <- NA }
  if (s == 7) { df1[1:3] <- c(0.005, 0.001, 0.0099); x[4:6] <- 0 }
  if (s == 8) { x[1:2] <- NA }
  rr[[s]] <- fr(x, df1, cv)
}
ref$ufd_robust <- rr


#--------------------------------------------------------
# l: locfitByCol().
#--------------------------------------------------------
ll <- list()
for (s in 1:4) {
  set.seed(30 + s)
  n <- c(200, 500, 33, 900)[s]
  x <- round(runif(n, 0, 10), c(1, 0, 2, 1)[s])
  Y <- cbind(round(sin(x) + rnorm(n), 4), round(cos(x) + rnorm(n), 4), x)
  sp <- c(0.3, 0.6249112, 0.5, 0.33)[s]
  ll[[s]] <- list(x = x, Y = Y, span = sp,
                  fit = edgeR:::locfitByCol(Y, x, weights = 1, span = sp, degree = 0))
}
ref$locfit <- ll

saveRDS(ref, file.path('tests', 'full', 'expected', 'edger_lrt.rds'), version = 2)
