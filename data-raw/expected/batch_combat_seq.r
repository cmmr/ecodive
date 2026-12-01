# Writes tests/full/expected/batch_combat_seq.rds: inputs and reference
# results for test-batch_combat_seq.r, so that the tests need no reference
# package.
#
# Run from the package root, with sva and edgeR installed:
#
#     Rscript data-raw/expected/batch_combat_seq.r
#
# The reference is sva's ComBat_seq() (Artistic License 2.0), whose code is
# identical in sva 3.50.0 (Bioconductor 3.18) and 3.60.0; the committed
# fixture comes from sva 3.50.0 with edgeR 4.0.16 in R 4.3.3. For the
# intermediate estimates (each batch's common and genewise dispersions,
# gamma_hat, mu_hat, gamma_star), ComBat_seq()'s own R code is sourced from
# sva's tarball (SVA_SRC: the directory holding R/ComBat_seq.R and
# R/helper_seq.R) and made to return them; that is Artistic-2.0 code, read
# and run as is. edgeR (GPL) is only run: its estimateGLMCommonDisp(),
# estimateGLMTagwiseDisp(prior.df = 0) and glmFit(prior.count = 1e-4)
# outputs are stored for the clean-room parts.
#
# Tables (genes x samples for sva; transposed for ecodive): a simulated
# count table with three batches of planted shifts, a group effect, a
# continuous covariate, genes absent from a batch (left unchanged), and
# batch designs that exercise sva's two dispersion paths (a batch with too
# few residual df, and one where a group level is absent).

suppressPackageStartupMessages({ library(sva); library(edgeR) })
cat('sva', format(packageVersion('sva')), ' edgeR', format(packageVersion('edgeR')), '\n')

SVA_SRC <- Sys.getenv('SVA_SRC')
if (!nzchar(SVA_SRC) || !file.exists(file.path(SVA_SRC, 'R', 'ComBat_seq.R')))
  stop('Set SVA_SRC to the unpacked sva source directory.')

# ComBat_seq(), made to return its intermediates.
local({
  src <- readLines(file.path(SVA_SRC, 'R', 'ComBat_seq.R'))
  i   <- grep('^ComBat_seq <- function', src)
  src <- src[i:length(src)]
  src[1] <- sub('ComBat_seq', 'ComBat_seq_details', src[1])
  k <- grep('#dimnames(adjust_counts) <- dimnames(counts)', src, fixed = TRUE)
  src <- append(src, after = k - 1L, values = paste(
    '  return(list(adjust = adjust_counts, keep = keep, disp_common = disp_common,',
    'phi_hat = phi_hat, gamma_hat = gamma_hat, mu_hat = mu_hat,',
    'gamma_star = gamma_star_mat, phi_star = phi_star_mat))' ))
  eval(parse(text = readLines(file.path(SVA_SRC, 'R', 'helper_seq.R'))), globalenv())
  eval(parse(text = src), globalenv())
})

quiet <- function (expr) { utils::capture.output(r <- expr); r }

set.seed(20261201)
G <- 60; n <- 26
batch <- rep(c('b1', 'b2', 'b3'), times = c(10, 12, 4))
group <- c(rep(0:1, 5), rep(0:1, 6), 0, 1, 0, 1)
x     <- round(rnorm(n), 2)
mu    <- rgamma(G, 1.2, 0.02) + 1
shift <- matrix(1, G, n)
shift[1:20, batch == 'b2'] <- 2.5
shift[15:35, batch == 'b3'] <- 0.5
shift[40:50, group == 1] <- shift[40:50, group == 1] * 2
y <- matrix(rnbinom(G * n, mu = mu * shift, size = 4), G, n,
            dimnames = list(sprintf('G%02d', seq_len(G)), sprintf('S%02d', seq_len(n))))
y[1:2, batch == 'b3'] <- 0                     # absent from a batch
y[3, ] <- 0; y[3, 5] <- 2                      # absent from two

# group2: a level absent from b3 (rank deficient there).
group2 <- group; group2[batch == 'b3'] <- 0

cases <- list(
  null      = list(group = NULL, covar = NULL),
  group     = list(group = group, covar = NULL),
  covar     = list(group = group, covar = 'x'),          # b3: too few residual df
  deficient = list(group = group2, covar = NULL),         # b3: rank deficient
  shrink    = list(group = NULL, covar = NULL, shrink = TRUE),
  shrink_d  = list(group = group, covar = NULL, shrink = TRUE, shrink.disp = TRUE) )

results <- lapply(cases, function (cs) {
  cm <- if (is.null(cs$covar)) NULL else cbind(x = x)
  args <- list(y, batch, group = cs$group, covar_mod = cm,
               shrink = isTRUE(cs$shrink), shrink.disp = isTRUE(cs$shrink.disp))
  a <- quiet(do.call(ComBat_seq, args))
  d <- quiet(do.call(ComBat_seq_details, args))
  stopifnot(all(unname(a[d$keep, ]) == d$adjust))
  d$adjust <- NULL
  d$adjusted <- a
  d
})

# edgeR's clean-room parts, on batch b1 of the kept genes.
keep <- results$group$keep
yb   <- y[keep, batch == 'b1']
Xb   <- cbind(1, group = group[batch == 'b1'])
cd   <- estimateGLMCommonDisp(yb, design = Xb, subset = nrow(yb))
tw   <- estimateGLMTagwiseDisp(yb, design = Xb, dispersion = cd, prior.df = 0)
Xf   <- cbind(model.matrix(~ -1 + factor(batch)), group = group)
phi  <- matrix(runif(length(keep) * n, 0.05, 0.5), length(keep), n)
gf   <- glmFit(y[keep, ], Xf, dispersion = phi, offset = log(colSums(y[keep, ])), prior.count = 1e-4)
edger <- list(
  common = cd, tagwise = tw, phi = phi, design = Xf,
  coefficients = unname(gf$coefficients), unshrunk = unname(gf$unshrunk.coefficients),
  fitted = unname(gf$fitted.values) )

saveRDS(
  list(
    version = c(sva = format(packageVersion('sva')), edgeR = format(packageVersion('edgeR'))),
    counts = t(y), batch = batch, group = group, group2 = group2, x = x,
    cases = cases, results = results, edger = edger ),
  file.path('tests', 'full', 'expected', 'batch_combat_seq.rds'),
  version = 2, compress = 'xz' )
