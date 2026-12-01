# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Reference values for lefse(taxonomy =), from LEfSe 1.1.2 run on leaf-level
# tables whose feature names are the lineages joined by "|", so that
# LEfSe's add_missing_levels() builds the clades
# (data-raw/expected/lefse_taxonomy.py).
#
# Run three times:
#
#   Rscript data-raw/expected/lefse_taxonomy.r                    # writes the inputs
#   PYTHONHASHSEED=0 python data-raw/expected/lefse_taxonomy.py   # LEfSe's outputs
#   Rscript data-raw/expected/lefse_taxonomy.r                    # folds them into
#                                                                 # tests/full/expected/lefse_taxonomy.rds
#
# Every leaf has a lineage of its own (no feature is named like a clade), so
# that LEfSe's clades and ecodive's are the same sums. ecodive itself is
# not used.

dir <- file.path('data-raw', 'expected', 'lefse_taxonomy')
dir.create(dir, showWarnings = FALSE, recursive = TRUE)

ranks <- c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus')


#------------------------------------------------------------------------------
# The taxonomy: one kingdom, 4 phyla, then 1-3 children per clade, down to
# about 60 genera; one leaf's lineage stops at its family (a family of its
# own).
#------------------------------------------------------------------------------
make_taxonomy <- function () {
  pre <- c('k__', 'p__', 'c__', 'o__', 'f__', 'g__')
  tab <- matrix('k__Bacteria', 1, 1)
  kids <- list(4L, 1:3, 1:2, 1:3, 2:4)
  for (r in 2:6) {
    nk  <- vapply(seq_len(nrow(tab)), function (i) {
      k <- kids[[r - 1L]]
      if (length(k) == 1L) k else sample(k, 1L) }, 1L)
    idx <- rep(seq_len(nrow(tab)), nk)
    nm  <- paste0(pre[[r]], unlist(lapply(nk, function (k) LETTERS[seq_len(k)])), seq_along(idx))
    tab <- cbind(tab[idx, , drop = FALSE], nm)
  }
  tab <- tab[seq_len(min(nrow(tab), 60L)), , drop = FALSE]
  # A leaf whose genus is unknown, in a family of its own.
  tab <- rbind(tab, c(tab[1L, 1:4], 'f__Solo', NA))
  colnames(tab) <- ranks
  tab
}

lineage <- function (tab) {
  apply(tab, 1L, function (z) paste(z[!is.na(z)], collapse = '|'))
}

make_input <- function (name, tab, cls, sub, mu, eff) {
  n <- length(cls)
  D <- nrow(tab)
  x <- matrix(0L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), lineage(tab)))
  for (j in seq_len(D)) x[, j] <- rpois(n, mu[[j]] * eff[, j])
  utils::write.csv(x, file.path(dir, paste0(name, '_counts.csv')), row.names = FALSE, quote = FALSE)
  utils::write.csv(
    data.frame(class = cls, subclass = if (is.null(sub)) '' else sub),
    file.path(dir, paste0(name, '_meta.csv')), row.names = FALSE, quote = FALSE )
}

# The leaves under the clade of `tab` named `nm` at rank `r`.
under <- function (tab, r, nm) which(!is.na(tab[, r]) & tab[, r] == nm)

if (!file.exists(file.path(dir, 'cases.csv'))) {

  set.seed(20261130)
  tab <- make_taxonomy()
  D   <- nrow(tab)
  utils::write.csv(tab, file.path(dir, 'taxonomy.csv'), row.names = FALSE, quote = FALSE, na = '')
  mu  <- exp(stats::runif(D, log(1), log(300)))
  fam <- unique(tab[, 'Family'])
  cl  <- unique(tab[, 'Class'])

  # Two classes, 20 + 20: a family richer in b, a class richer in a, one
  # genus richer in b.
  cls <- rep(c('a', 'b'), each = 20)
  eff <- matrix(1, 40, D)
  eff[cls == 'b', under(tab, 5L, fam[[2]])] <- 3
  eff[cls == 'a', under(tab, 3L, cl[[3]])]  <- 3
  eff[cls == 'b', D - 3L] <- 4
  make_input('two', tab, cls, NULL, mu, eff)

  # Three classes of 15.
  cls <- rep(c('a', 'b', 'c'), each = 15)
  eff <- matrix(1, 45, D)
  eff[cls == 'a', under(tab, 4L, unique(tab[, 'Order'])[[2]])] <- 3
  eff[cls == 'b', under(tab, 2L, unique(tab[, 'Phylum'])[[3]])] <- 2
  eff[cls == 'c', under(tab, 5L, fam[[5]])] <- 0.3
  make_input('three', tab, cls, NULL, mu, eff)

  # Two classes with two subclasses each.
  cls <- rep(c('a', 'b'), c(22, 24))
  sub <- c(rep(c('s1', 's2'), c(12, 10)), rep(c('s1', 's2'), c(12, 12)))
  eff <- matrix(1, 46, D)
  eff[cls == 'b', under(tab, 5L, fam[[3]])] <- 3
  eff[cls == 'b' & sub == 's1', under(tab, 5L, fam[[6]])] <- 4
  eff[cls == 'a', under(tab, 3L, cl[[2]])] <- 2.5
  make_input('sub', tab, cls, sub, mu, eff)

  cases <- data.frame(
    name       = c('two', 'three', 'sub'),
    input      = c('two', 'three', 'sub'),
    wilc       = c(1,     1,       1),
    multiclass = c(0,     0,       0),
    same_subcl = c(0,     0,       0),
    min_c      = c(10,    10,      10),
    n_boots    = c(30,    30,      30),
    f          = c(0.67,  0.67,    0.67) )
  utils::write.csv(cases, file.path(dir, 'cases.csv'), row.names = FALSE, quote = FALSE)

  message('Wrote the inputs; now run data-raw/expected/lefse_taxonomy.py.')
  quit(save = 'no')
}


#------------------------------------------------------------------------------
# Fold LEfSe's outputs into the fixture. Clade names come back with "|".
#------------------------------------------------------------------------------
cases <- utils::read.csv(file.path(dir, 'cases.csv'), stringsAsFactors = FALSE)
rd    <- function (f, ...) utils::read.csv(file.path(dir, f), stringsAsFactors = FALSE, check.names = FALSE, ...)
bar   <- function (s) gsub('.', '|', s, fixed = TRUE)

tab <- as.matrix(rd('taxonomy.csv', colClasses = 'character', na.strings = ''))

inputs <- list()
for (inp in unique(cases$input)) {
  meta   <- rd(paste0(inp, '_meta.csv'), colClasses = 'character')
  counts <- as.matrix(rd(paste0(inp, '_counts.csv')))
  colnames(counts) <- sprintf('F%02d', seq_len(ncol(counts)))
  inputs[[inp]] <- list(
    counts   = counts,
    class    = meta$class,
    subclass = if (all(is.na(meta$subclass) | meta$subclass == '')) NULL else meta$subclass )
}

out <- list(taxonomy = tab, inputs = inputs, cases = list())
for (i in seq_len(nrow(cases))) {
  cs   <- cases[i, ]
  nm   <- cs$name
  kw   <- rd(paste0(nm, '_kw.csv'))
  wil  <- rd(paste0(nm, '_wilcoxon.csv'))
  lda  <- rd(paste0(nm, '_lda.csv'))
  jit  <- if (nrow(lda)) as.matrix(rd(paste0(nm, '_jitter.csv'))) else NULL
  bts  <- if (nrow(lda)) as.matrix(utils::read.csv(file.path(dir, paste0(nm, '_boots.csv')), header = FALSE)) else NULL
  mns  <- rd(paste0(nm, '_means.csv'))
  norm <- as.matrix(rd(paste0(nm, '_norm.csv')))
  colnames(norm) <- bar(colnames(norm))
  if (!is.null(jit)) { colnames(jit) <- bar(colnames(jit)); rownames(jit) <- NULL }
  if (!is.null(bts)) dimnames(bts) <- NULL
  out$cases[[nm]] <- list(
    settings = as.list(cs),
    kw_p     = stats::setNames(kw$p, bar(kw$feature)),
    wilcoxon = stats::setNames(as.logical(wil$pass), bar(wil$feature)),
    lda      = stats::setNames(lda$score, bar(lda$feature)),
    jitter   = jit,
    boots    = if (!is.null(bts)) t(bts) + 1L,     # m x n_boots, 1-based
    means    = { m <- t(as.matrix(mns[, -1])); colnames(m) <- bar(mns$feature); m },
    norm     = if (nm == 'two') norm )   # the rescaled table, for one case
}

saveRDS(out, file.path('tests', 'full', 'expected', 'lefse_taxonomy.rds'), version = 2)
message('Wrote tests/full/expected/lefse_taxonomy.rds')
