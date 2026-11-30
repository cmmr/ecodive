# Expected results for tests/full/test-pacmap.r, from the Python package
# pacmap 0.9.1. Run from the package root, with ecodive installed:
#
#     Rscript data-raw/expected/pacmap.r
#     python data-raw/expected/pacmap.py data-raw/expected/pacmap
#     Rscript data-raw/expected/pacmap.r
#
# The first run writes the inputs to data-raw/expected/pacmap/:
#
#   * exact_<case>.txt: n; the packed lower triangle of the distances; the
#     starting coordinates P (ecodive's PCoA start, before the factor 0.01);
#     the pair counts (ecodive:::pacmap_counts()); n_axes, the learning
#     rate and the three phases.
#   * quality_<data>.txt: coordinates, for PaCMAP's own end-to-end runs.
#   * counts.csv: a grid of (n, n_neighbors, mn_ratio, fp_ratio).
#
# pacmap.py reads them and writes, for each exact case, the shared random
# draws, PaCMAP's pairs given those draws, and snapshots of PaCMAP's own
# layout code run in double precision from those pairs (exact_<case>_out.txt);
# PaCMAP's embeddings of the quality data for three random states
# (quality_<data>_out.txt); and PaCMAP's pair counts on the grid
# (counts_out.csv). Once those exist, this script folds everything into
# tests/full/expected/pacmap.rds. Numbers are hexadecimal floats, read back
# exactly.

dir <- file.path('data-raw', 'expected', 'pacmap')
dir.create(dir, showWarnings = FALSE)

hexs <- function (x) sprintf('%a', x)


#--------------------------------------------------------------
# Inputs.
#--------------------------------------------------------------

# A swiss roll: 600 points on a rolled-up sheet in 3D.
make_swiss <- function () {
  set.seed(1)
  n  <- 600
  tt <- 1.5 * pi * (1 + 2 * runif(n))
  hh <- 21 * runif(n)
  cbind(tt * cos(tt), hh, tt * sin(tt))
}

# GEMS-like gut microbiome counts: 300 samples of 150 taxa from three
# community types (enterotype-like), log-normal abundances with
# overdispersed Poisson counts at uneven depths.
make_gems <- function () {
  set.seed(2)
  n <- 300; p <- 150
  type <- rep(1:3, c(120, 100, 80))
  base <- -seq(0, 6, length.out = p) + rnorm(p, 0, 0.5)
  prof <- sapply(1:3, function (k) base + rnorm(p, 0, 1.5))
  depth <- round(exp(rnorm(n, log(8000), 0.4)))
  x <- t(vapply(seq_len(n), function (i) {
    lam <- exp(prof[, type[[i]]] + rnorm(p, 0, 0.8))
    rpois(p, depth[[i]] * lam / sum(lam))
  }, numeric(p)))
  storage.mode(x) <- 'integer'
  x
}

hellinger <- function (x) sqrt(x / rowSums(x))

write_exact <- function (case, dm, n_axes, n_neighbors, mn_ratio, fp_ratio, lr, phases) {
  n      <- attr(dm, 'Size')
  dv     <- as.vector(dm)
  P      <- ecodive:::pcoa_start(dv, n, n_axes, 1L)
  counts <- ecodive:::pacmap_counts(n, n_neighbors, mn_ratio, fp_ratio)
  writeLines(c(
    paste('n', n),
    paste('n_axes', n_axes),
    paste('counts', paste(counts, collapse = ' ')),
    paste('lr', hexs(lr)),
    paste('phases', paste(phases, collapse = ' ')),
    paste(c('dist', hexs(dv)), collapse = ' '),
    paste(c('P', hexs(as.vector(P))), collapse = ' ') ),
    file.path(dir, paste0('exact_', case, '.txt')) )
}

make_inputs <- function () {

  swiss <- make_swiss()
  gems  <- make_gems()
  hg    <- hellinger(gems)

  # Coordinates; for the GEMS-like data, the counts, whose Hellinger
  # transform sqrt(x / rowSums(x)) pacmap.py computes (exactly: one
  # division and one square root, each correctly rounded).
  writeLines(c(
    paste('n', nrow(swiss)), paste('ncol', ncol(swiss)),
    paste(c('coords', hexs(as.vector(swiss))), collapse = ' ') ),
    file.path(dir, 'quality_swiss.txt') )
  writeLines(c(
    paste('n', nrow(gems)), paste('ncol', ncol(gems)),
    paste(c('counts', as.vector(gems)), collapse = ' ') ),
    file.path(dir, 'quality_gems.txt') )

  # Exact cases: PaCMAP's defaults on 80 GEMS-like samples; other settings
  # and 3 axes on 50 swiss-roll points; and 9 samples, where the pair
  # counts are rearranged.
  write_exact('gems80',  stats::dist(hg[1:80, ]),     2L, 10L, 0.5, 2, 1,   c(100L, 100L, 250L))
  write_exact('swiss50', stats::dist(swiss[1:50, ]),  3L, 5L,  1,   3, 0.5, c(50L, 30L, 20L))
  write_exact('small9',  stats::dist(swiss[51:59, ]), 2L, 10L, 0.5, 2, 1,   c(100L, 100L, 250L))

  grid <- expand.grid(
    n           = c(4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 30, 60, 200),
    n_neighbors = c(1, 2, 3, 5, 10, 15),
    mn_ratio    = c(0, 0.5, 1, 1.5, 2.5),
    fp_ratio    = c(0.5, 1, 2, 3) )
  write.csv(grid, file.path(dir, 'counts.csv'), row.names = FALSE, quote = FALSE)
}


#--------------------------------------------------------------
# Results.
#--------------------------------------------------------------
read_kv <- function (path) {
  lines <- readLines(path)
  lines <- lines[nzchar(lines) & !startsWith(lines, '#')]
  parts <- strsplit(lines, ' ', fixed = TRUE)
  fx    <- lapply(parts, function (p) p[-1])
  names(fx) <- vapply(parts, `[[`, '', 1)
  fx
}

read_exact <- function (case) {

  fi <- read_kv(file.path(dir, paste0('exact_', case, '.txt')))
  fo <- read_kv(file.path(dir, paste0('exact_', case, '_out.txt')))

  n  <- as.integer(fi$n)
  k  <- as.integer(fi$n_axes)
  ct <- as.integer(fi$counts)
  L  <- as.integer(fo$draws_len)

  snaps <- as.integer(fo$snapshots)
  Y     <- array(as.numeric(fo$Y), c(n, k, length(snaps)))

  list(
    dm        = structure(as.numeric(fi$dist), Size = n, Diag = FALSE, Upper = FALSE, class = 'dist'),
    P         = matrix(as.numeric(fi$P), n, k),
    counts    = ct,
    lr        = as.numeric(fi$lr),
    phases    = as.integer(fi$phases),
    draws_mn  = matrix(as.integer(fo$draws_mn), n, L, byrow = TRUE),
    draws_fp  = matrix(as.integer(fo$draws_fp), n, L, byrow = TRUE),
    nb        = matrix(as.integer(fo$pair_nb), n, ct[[1]], byrow = TRUE),
    mn        = matrix(as.integer(fo$pair_mn), n, ct[[2]], byrow = TRUE),
    fp        = matrix(as.integer(fo$pair_fp), n, ct[[3]], byrow = TRUE),
    snapshots = snaps,
    Y         = Y,
    Y_f32     = matrix(as.numeric(fo$Y_f32), n, k) )
}

read_quality <- function (nm, n) {
  fo <- read_kv(file.path(dir, paste0('quality_', nm, '_out.txt')))
  states <- as.integer(fo$random_states)
  array(as.numeric(fo$Y), c(n, 2L, length(states)))
}


if (!file.exists(file.path(dir, 'counts.csv'))) {
  make_inputs()
  message('Inputs written; now run pacmap.py, then this script again.')
} else {
  data  <- list(swiss = make_swiss(), gems = make_gems())
  exact <- lapply(c(gems80 = 'gems80', swiss50 = 'swiss50', small9 = 'small9'), read_exact)
  quality <- list(
    swiss = read_quality('swiss', nrow(data$swiss)),
    gems  = read_quality('gems',  nrow(data$gems)) )
  counts <- read.csv(file.path(dir, 'counts_out.csv'), stringsAsFactors = FALSE)
  saveRDS(
    list(data = data, exact = exact, quality = quality, counts = counts),
    'tests/full/expected/pacmap.rds', version = 2, compress = 'xz' )
}
