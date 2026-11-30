# Writes tests/full/expected/nestedness.rds: inputs and reference results for
# test-nestedness.r, so that the tests need no reference package.
#
# Run from the package root, with vegan in a scratch library first in
# R_LIBS, and FALCON's R files at hand:
#
#     Rscript data-raw/expected/nestedness.r <FALCON>/R   # writes the inputs
#     python data-raw/expected/nestedness.py <nestedness_calculator dir>
#     Rscript data-raw/expected/nestedness.r <FALCON>/R   # folds in its outputs
#
# References:
#
#   * vegan 2.7-8 (CRAN; GPL-2): nestednodf(), oecosimu(), nullmodel() and
#     simulate(): outputs only.
#   * FALCON (github.com/sjbeckett/FALCON; MIT, the port source): NODF() and
#     WNODF() from R/MEASURES/NODF.R and WNODF.R (master, fetched through
#     jsDelivr on 2026-11-30; MD5 5b87dd1ee3d5aef2acba65ac03e2f30b and
#     2a8a62f407d62f4ae77e8e9eacd27721). They use the table's order (as
#     ecodive's order = FALSE), and give NaN with an empty row or column.
#   * nestedness_calculator (github.com/tsakim/nestedness; MIT): see
#     nestedness.py; its NODF / 100 is order-free (as order = TRUE), for
#     binary tables with no empty row or column.
#
# vegan's null tables are recorded through the statistic function that
# oecosimu() calls, so that the tests can give exactly the same tables to
# ecodive (nodf_test_core(null_tables =)) and compare z and p with vegan's.

stopifnot(packageVersion('vegan') == '2.7.8')
suppressPackageStartupMessages(library(vegan))

args <- commandArgs(TRUE)
stopifnot(length(args) == 1)
falcon <- args[[1]]
stopifnot(
  unname(tools::md5sum(file.path(falcon, 'MEASURES', 'NODF.R')))  == '5b87dd1ee3d5aef2acba65ac03e2f30b',
  unname(tools::md5sum(file.path(falcon, 'MEASURES', 'WNODF.R'))) == '2a8a62f407d62f4ae77e8e9eacd27721' )
source(file.path(falcon, 'MEASURES', 'NODF.R'))
source(file.path(falcon, 'MEASURES', 'WNODF.R'))

dir <- file.path('data-raw', 'expected', 'nestedness')
dir.create(dir, showWarnings = FALSE)
out <- list()


#------------------------------------------------------------------------------
# Tables.
#------------------------------------------------------------------------------
data(sipoo, dune)
set.seed(1)

sparse <- matrix(0, 40, 300)
cells  <- sample(length(sparse), 900)
sparse[cells] <- rnbinom(900, mu = 6, size = 0.5) + 1
dimnames(sparse) <- list(paste0('S', 1:40), paste0('F', 1:300))

# A perfectly nested table, values falling away from the corner.
nested <- outer(1:6, 1:6, function (i, j) ifelse(i + j <= 7, 20 - 2 * i - j, 0))

# Every sample and every feature with the same fill: NODF 0.
equal <- 1 * (outer(1:6, 1:6, function (i, j) (j - i) %% 6) < 3)

# Ties in the fills and totals.
ties <- matrix(c(
  3, 1, 0, 2, 0,
  1, 3, 2, 0, 0,
  2, 2, 0, 0, 1,
  0, 1, 1, 0, 0,
  1, 0, 0, 1, 0,
  5, 5, 5, 5, 5 ), 6, 5, byrow = TRUE)

# An empty sample and an empty feature.
empty <- matrix(rpois(56, 1.2), 7, 8)
empty[3, ] <- 0
empty[, 5] <- 0

out$tables <- list(
  sipoo  = as.matrix(sipoo),
  dune   = as.matrix(dune),
  sparse = sparse,
  nested = nested,
  equal  = equal,
  ties   = ties,
  empty  = empty )


#------------------------------------------------------------------------------
# nestednodf() and FALCON.
#------------------------------------------------------------------------------
vg <- list()
for (nm in names(out$tables)) {
  x <- out$tables[[nm]]
  for (o in c(TRUE, FALSE)) {
    key <- function (w, wb) sprintf('%s_%s_%s%s', nm, if (o) 'sorted' else 'given',
                                     if (w) 'weighted' else 'binary', if (wb) '_wbinary' else '')
    vg[[key(FALSE, FALSE)]] <- nestednodf(x, order = o)$statistic
    vg[[key(TRUE, FALSE)]]  <- nestednodf(x, order = o, weighted = TRUE)$statistic
    vg[[key(TRUE, TRUE)]]   <- nestednodf(x, order = o, weighted = TRUE, wbinary = TRUE)$statistic
  }
}
out$vegan <- vg
out$vegan_fill <- vapply(out$tables, function (x) nestednodf(x)$fill, numeric(1))

out$falcon <- t(vapply(
  out$tables[names(out$tables) != 'empty'],
  function (x) c(nodf = NODF(x), wnodf = WNODF(x)), numeric(2) ))


#------------------------------------------------------------------------------
# nestedness_calculator: inputs for nestedness.py, and its outputs once run.
#------------------------------------------------------------------------------
py_in <- c('sipoo', 'dune', 'nested', 'equal', 'ties')
for (nm in py_in)
  utils::write.table(
    1 * (out$tables[[nm]] > 0), file.path(dir, paste0(nm, '.tsv')),
    sep = '\t', row.names = FALSE, col.names = FALSE )
res_file <- file.path(dir, 'nestedness_calculator.tsv')
if (file.exists(res_file)) {
  r <- utils::read.table(res_file, sep = '\t', header = TRUE)
  out$nestedness_calculator <- stats::setNames(r$nodf, r$table)
} else message('Run nestedness.py, then this script again.')


#------------------------------------------------------------------------------
# oecosimu(): the null tables it evaluates, and its z, means and p.
#------------------------------------------------------------------------------
record <- function (x, method, nsimul, ..., seed) {
  tabs <- list()
  stat <- function (m, ...) {
    tabs[[length(tabs) + 1L]] <<- m
    nestednodf(m, ...)$statistic
  }
  res <- list()
  for (alt in c('greater', 'less', 'two.sided')) {
    tabs <- list()
    set.seed(seed)
    s <- oecosimu(x, stat, method, nsimul = nsimul, alternative = alt, ...)$oecosimu
    res[[alt]] <- s$pval
  }
  sims <- tabs[-1]  # the first call is on the observed table
  stopifnot(length(sims) == nsimul)
  list(
    tables = sims, statistic = s$statistic, means = s$means, z = s$z,
    simulated = s$simulated, pval = res )
}

hook <- list()
bin <- c('r00', 'r0', 'r1', 'r2', 'c0', 'curveball', 'quasiswap', 'swap', 'tswap')
for (m in bin) {
  hook[[m]] <- record(out$tables$sipoo, m, 19, seed = 11)
  hook[[m]]$tables <- lapply(hook[[m]]$tables, function (t) { storage.mode(t) <- 'integer'; t })
}
for (m in c('r00_samp', 'r0_samp', 'c0_samp', 'swsh_samp')) {
  hook[[m]] <- record(out$tables$dune, m, 19, weighted = TRUE, seed = 12)
  hook[[paste0(m, '_wbinary')]] <-
    record(out$tables$dune, m, 19, weighted = TRUE, wbinary = TRUE, seed = 12)
}
hook$given <- record(out$tables$sipoo, 'r0', 19, order = FALSE, seed = 13)
out$hook <- hook


#------------------------------------------------------------------------------
# Null means and sds of 999 tables, for statistical comparisons: the
# sequential models with burnin and thinning enough for a fresh table each
# time.
#------------------------------------------------------------------------------
dist <- list()
seqm <- c('curveball', 'swap', 'tswap')
for (m in bin) {
  set.seed(21)
  thin <- if (m %in% seqm) 200 else 1
  s <- oecosimu(out$tables$sipoo, nestednodf, m, nsimul = 999,
                burnin = if (m %in% seqm) 10000 else 0, thin = thin)$oecosimu
  dist[[m]] <- rbind(mean = s$means, sd = apply(s$simulated, 1, stats::sd))
}
for (m in c('r00_samp', 'r0_samp', 'c0_samp', 'swsh_samp')) {
  set.seed(22)
  s <- oecosimu(out$tables$dune, nestednodf, m, nsimul = 999, weighted = TRUE)$oecosimu
  dist[[m]] <- rbind(mean = s$means, sd = apply(s$simulated, 1, stats::sd))
}
out$dist <- dist

# r1 and r2: each feature's mean frequency in 4000 tables.
for (m in c('r1', 'r2')) {
  set.seed(23)
  sims <- simulate(nullmodel(out$tables$sipoo, m), nsim = 4000)
  out[[paste0(m, '_freq')]] <- rbind(
    mean = apply(sims, 2, function (a) mean(colSums(a))),
    sd   = apply(sims, 2, function (a) stats::sd(colSums(a))) )
}

#------------------------------------------------------------------------------
# quasiswap's law on two tiny tables: each binary table's chance of being
# where the quasiswaps stop, exactly, from r2dtable's start (the multiple
# hypergeometric law) and moves of one unit from a diagonal (a, d) to the
# other (b, c) when a + d - b - c >= 2, at a uniformly random 2 x 2
# submatrix: the rule that vegan's outputs were found to follow (see
# plans/nestedness.md).
#------------------------------------------------------------------------------
qs_exact <- function (x) {
  r <- rowSums(x); cs <- colSums(x); st <- list()
  rec <- function (i, cs, acc) {
    if (i > length(r)) { if (all(cs == 0)) st[[length(st) + 1]] <<- acc; return(invisible()) }
    rows <- function (k, rem, cs, cur) {
      if (k > length(cs)) { if (rem == 0) rec(i + 1, cs, rbind(acc, cur)); return(invisible()) }
      for (v in 0:min(rem, cs[k])) { c2 <- cs; c2[k] <- c2[k] - v; rows(k + 1, rem - v, c2, c(cur, v)) }
    }
    rows(1, r[i], cs, NULL)
  }
  rec(1, cs, NULL)
  keys <- vapply(st, paste, '', collapse = '')
  p0 <- vapply(st, function (m) exp(sum(lfactorial(r)) + sum(lfactorial(cs)) -
                                     lfactorial(sum(r)) - sum(lfactorial(m))), 0)
  bin <- vapply(st, function (m) all(m <= 1), TRUE)
  P <- matrix(0, length(st), length(st))
  for (s in which(!bin)) {
    m <- st[[s]]; to <- integer(0)
    for (i1 in 1:(nrow(m) - 1)) for (i2 in (i1 + 1):nrow(m))
      for (j1 in 1:(ncol(m) - 1)) for (j2 in (j1 + 1):ncol(m)) {
        a <- m[i1, j1]; b <- m[i1, j2]; c <- m[i2, j1]; d <- m[i2, j2]; m2 <- m
        if (a >= 1 && d >= 1 && a + d - b - c >= 2) m2[cbind(c(i1, i2, i1, i2), c(j1, j2, j2, j1))] <- c(a - 1, d - 1, b + 1, c + 1)
        else if (b >= 1 && c >= 1 && b + c - a - d >= 2) m2[cbind(c(i1, i2, i1, i2), c(j1, j2, j2, j1))] <- c(a + 1, d + 1, b - 1, c - 1)
        else next
        to <- c(to, match(paste(m2, collapse = ''), keys))
      }
    for (t in to) P[s, t] <- P[s, t] + 1 / length(to)
  }
  tr <- which(!bin); ab <- which(bin)
  B  <- solve(diag(length(tr)) - P[tr, tr, drop = FALSE], P[tr, ab, drop = FALSE])
  stats::setNames(p0[ab] + as.vector(p0[tr] %*% B), keys[ab])
}

out$qs_exact <- lapply(
  list(matrix(c(1, 1, 0, 1, 0, 1, 0, 1, 0), 3), matrix(c(1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1), 4)),
  function (tb) list(table = tb, p = qs_exact(tb)) )

out$versions <- c(vegan = as.character(packageVersion('vegan')), R = as.character(getRversion()))

saveRDS(out, file.path('tests', 'full', 'expected', 'nestedness.rds'), version = 2, compress = 'xz')
cat('Wrote', file.size(file.path('tests', 'full', 'expected', 'nestedness.rds')), 'bytes\n')
