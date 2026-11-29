# Writes tests/full/expected/niche_breadth.rds: inputs and reference results
# for test-niche_breadth.r, so that the tests need no reference package.
#
# Run from the package root, with the references installed (a scratch
# library first in R_LIBS):
#
#     Rscript data-raw/expected/niche_breadth.r
#
# References:
#
#   * EcoNiche 1.0.3 (CRAN; MIT, the port source): niche_width_calc(),
#     levins_calc_binned(), levins_calc_group() on its plant_otu example.
#   * spaa 0.2.5 (CRAN; GPL-2) niche.width(), MicroNiche 1.0.0 (CRAN; GPL-2)
#     levins.Bn(), hurlberts.Bn(), feinsingers.PS(), microeco 2.4.3 (CRAN;
#     GPL-3) trans_niche$cal_niche_breadth(), and vegan 2.6-4 (GPL-2)
#     quasiswap_count: outputs only.
#   * EcolUtils 0.1 spec.gen() (github.com/GuillemSalazar/EcolUtils, its
#     master branch's files fetched from jsDelivr on 2026-11-29 and
#     installed with R CMD INSTALL; R/EcolUtils_functions.R has MD5
#     5f4cbe0de0bd4326e33b74dc7146a3af; no licence, so all rights
#     reserved): run as a black box with the user's permission
#     (2026-11-29), its code never read. Its null tables are those of
#     n calls of vegan::permatswap(x, 'quasiswap', times = 1) after the
#     same set.seed() (checked here), so they are stored, and the tests give
#     them to ecodive through niche_test_core(null_tables =).

stopifnot(
  packageVersion('EcoNiche')   == '1.0.3',
  packageVersion('spaa')       == '0.2.5',
  packageVersion('MicroNiche') == '1.0.0',
  packageVersion('microeco')   == '2.4.3',
  packageVersion('vegan')      == '2.6.4',
  packageVersion('EcolUtils')  == '0.1' )
suppressPackageStartupMessages({
  library(vegan)
  library(spaa)
  library(MicroNiche)
  library(EcolUtils)
  library(microeco)
})
grDevices::pdf(NULL)  # MicroNiche and EcolUtils draw plots

out <- list()


# A small count table, samples x features.
set.seed(3)
t1 <- matrix(
  rnbinom(12 * 15, mu = 8, size = 0.4), 12, 15,
  dimnames = list(paste0('S', 1:12), paste0('F', 1:15)) )
storage.mode(t1) <- 'integer'
out$t1 <- t1


# spaa: states are rows, species columns; the values as given.
out$spaa <- list(
  levins  = unlist(niche.width(t1, method = 'levins')),
  shannon = unlist(niche.width(t1, method = 'shannon')) )


# microeco: taxa x samples, the values as given.
local({
  d  <- microtable$new(
    otu_table = as.data.frame(t(t1)),
    sample_table = data.frame(row.names = rownames(t1), g = rep('a', nrow(t1))) )
  tn <- trans_niche$new(dataset = d)
  invisible(utils::capture.output(tn$cal_niche_breadth(method = 'levins')))
  r  <- tn$res_niche_breadth
  out$microeco <<- list(
    levins     = stats::setNames(r$Levins, r$Taxa),
    levins_std = stats::setNames(r$Levins_Standardized, r$Taxa) )
})


# MicroNiche: taxa x samples (column 1 the taxon), summed within the
# environments; groups of equal size, so its sums give the same p as
# ecodive's means. Resources r: each environment's share of envInfo's sum.
local({
  data(df, package = 'MicroNiche', envir = environment())
  df <- df[1:20, ]
  si  <- rep(c('R1', 'R2', 'R3', 'R4'), each = 10)
  set.seed(2)
  env <- round(stats::runif(40, 4, 8), 2)
  set.seed(1); L <- suppressWarnings(levins.Bn(df, 4, si))
  set.seed(1); H <- suppressWarnings(hurlberts.Bn(df, 4, si, env))
  set.seed(1); P <- suppressWarnings(feinsingers.PS(df, 4, si, env))
  x <- t(as.matrix(df[, -1])); colnames(x) <- df[[1]]
  storage.mode(x) <- 'double'
  out$micronn <<- list(
    counts = x, groups = si, env = env,
    levins_bn = stats::setNames(L$Bn, rownames(L)),
    hurlbert  = stats::setNames(H$Bn, rownames(H)),
    feinsinger = stats::setNames(P$PS, rownames(P)) )
})


# EcoNiche on a subset of its plant_otu example (OTUs x samples): 60
# samples, the OTUs present in at least 3 of them.
local({
  data(plant_otu, plant_env, package = 'EcoNiche', envir = environment())
  otu <- plant_otu[, 1:60]
  otu <- otu[rowSums(otu > 0) >= 3, ]
  env <- plant_env[colnames(otu), ]

  # Samples as states, the values as given (no filtering).
  w <- EcoNiche::niche_width_calc(otu, min_occ = 1L, min_abund = 0, method = 'both')

  # Bins of an axis, with counts made relative abundances first, then the
  # bins' means (EcoNiche's recommended settings).
  b <- EcoNiche::levins_calc_binned(
    otu, env, axis_var = 'SOC', nbin = 5L, bin_method = 'equal_freq',
    agg_fun = 'mean', otu_mode = 'count', min_occ = 3L, min_abund = 5 )
  x   <- as.numeric(env$SOC)
  brk <- unique(as.numeric(stats::quantile(x, seq(0, 1, length.out = 6), type = 7)))
  bin <- cut(x, breaks = brk, include.lowest = TRUE, right = TRUE)

  # The abundance-weighted community mean of B_std.
  g <- EcoNiche::levins_calc_group(
    otu, env, levins_df = w, grad = 'SOC', width_col = 'levins_Bstd',
    make_plot = FALSE )$data

  counts <- t(otu)
  storage.mode(counts) <- 'integer'
  out$econiche <<- list(
    counts = counts, bins = as.character(bin),
    width  = w, binned = b, community = stats::setNames(g$CommLevinsWidth, g$Sample) )
})


# EcolUtils spec.gen(): its outputs, and its null tables rebuilt.
spec_case <- function (x, method, n, seed = 1L) {
  set.seed(seed)
  r <- spec.gen(x, niche.width.method = method, n = n)
  set.seed(seed)
  tabs <- lapply(seq_len(n), function (i) permatswap(x, 'quasiswap', times = 1)$perm[[1]])
  # The rebuilt tables give spec.gen()'s means exactly.
  f <- switch(
    method,
    levins     = function (m) unlist(niche.width(m, method = 'levins')),
    shannon    = function (m) unlist(niche.width(m, method = 'shannon')),
    occurrence = function (m) colSums(m > 0) )
  stopifnot(isTRUE(all.equal(colMeans(t(sapply(tabs, f))), r$mean.simulated, tolerance = 1e-14,
                             check.attributes = FALSE)))
  arr <- array(unlist(tabs), c(dim(x), n))
  storage.mode(arr) <- 'integer'
  list(
    x = x, method = method, tables = arr,
    observed = r$observed, mean = r$mean.simulated, lower = r$lowCI,
    upper = r$uppCI, sign = as.character(r$sign) )
}
out$spec <- list(
  levins     = spec_case(t1, 'levins', 50L),
  shannon    = spec_case(t1, 'shannon', 50L),
  occurrence = local({
    # A table where observed occurrences fall on the interval's ends.
    set.seed(1)
    x <- matrix(rnbinom(10 * 12, mu = 3, size = 0.5), 10, 12)
    x <- x[, colSums(x) > 0]
    dimnames(x) <- list(paste0('S', seq_len(nrow(x))), paste0('F', seq_len(ncol(x))))
    storage.mode(x) <- 'integer'
    spec_case(x, 'occurrence', 30L)
  }) )


# vegan's quasiswap_count, statistically: each feature's null mean and sd
# of Levins' B (values as given) over many tables.
vegan_stats <- function (x, nsim) {
  set.seed(1)
  s <- simulate(nullmodel(x, 'quasiswap_count'), nsim = nsim)
  B <- apply(s, 3, function (m) { p <- sweep(m, 2, colSums(m), '/'); 1 / colSums(p ^ 2) })
  list(x = x, nsim = nsim, mean = rowMeans(B), sd = apply(B, 1, stats::sd))
}
set.seed(4)
t2 <- matrix(rnbinom(8 * 10, mu = 30, size = 0.2), 8, 10)
t2 <- t2[rowSums(t2) > 0, colSums(t2) > 0]
storage.mode(t2) <- 'integer'
out$vegan_b <- list(t1 = vegan_stats(t1, 5000L), t2 = vegan_stats(t2, 5000L))


# vegan's quasiswap_count on tiny tables: the frequency of every final
# table (as its column-major values joined by commas) over 10^5 draws.
vegan_freq <- function (x, nsim = 1e5L) {
  set.seed(1)
  s <- simulate(nullmodel(x, 'quasiswap_count'), nsim = nsim)
  tab <- table(apply(s, 3, paste, collapse = ','))
  list(x = x, nsim = nsim, freq = stats::setNames(as.integer(tab), names(tab)))
}
out$vegan_freq <- list(
  a = vegan_freq(matrix(c(3L, 1L, 0L, 2L, 1L, 0L), 2, 3)),
  b = vegan_freq(matrix(c(4L, 0L, 1L, 0L, 3L, 1L, 2L, 1L, 0L), 3, 3)) )
# (A binary table such as matrix(c(1, 0, 1, 1, 1, 0, 0, 1, 1), 3) can't be
# used: when r2dtable() gives 2 * a permutation matrix, every move keeps the
# fill, and vegan loops forever.)

saveRDS(out, file.path('tests', 'full', 'expected', 'niche_breadth.rds'), version = 2)
