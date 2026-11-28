# Expected results for tests/tinytests/test-diffusion_map.r, from pydiffmap
# 0.2.0.1 and scanpy 1.13.0. Run from the package root:
#
#     Rscript data-raw/expected/diffusion_map.r
#     python data-raw/expected/diffusion_map.py data-raw/expected/diffusion_map
#     Rscript data-raw/expected/diffusion_map.r
#
# The first run writes the input distances (dist_<data>.txt: n, then the
# packed lower triangle, as hexadecimal floats) and the list of cases
# (cases.csv) to data-raw/expected/diffusion_map/. diffusion_map.py reads
# them (dist_<data>.txt holds coordinates instead for Euclidean
# distances) and writes one result file per case, <case>.txt. Once those exist,
# this script folds everything into tests/tinytests/expected/
# diffusion_map.rds: a list with `dm` (the inputs: dist objects, or
# coordinates whose stats::dist() Euclidean distances are the input) and
# `cases`, one element per case (see diffusion_map.py for the fields).
# Every number is a hexadecimal float, read back exactly.

dir <- file.path('data-raw', 'expected', 'diffusion_map')
dir.create(dir, showWarnings = FALSE)

hexs <- function (x) sprintf('%a', x)


#--------------------------------------------------------------
# Inputs.
#--------------------------------------------------------------
make_inputs <- function () {

  set.seed(1)

  # A swiss roll: 300 points on a rolled-up sheet in 3D.
  n  <- 300
  tt <- 1.5 * pi * (1 + 2 * runif(n))
  hh <- 21 * runif(n)
  swiss <- cbind(tt * cos(tt), hh, tt * sin(tt))

  # Communities along a gradient: Gaussian species responses, Poisson
  # counts, Bray-Curtis dissimilarities. 100 samples (Lanczos) and 40
  # (the dense solver).
  grad <- function (n, n_taxa) {
    pos <- sort(runif(n, 0, 10))
    opt <- runif(n_taxa, -1, 11)
    lam <- outer(pos, opt, function (p, o) 60 * exp(-(p - o)^2 / 4))
    x   <- matrix(rpois(length(lam), lam), n)
    x   <- x[, colSums(x) > 0]
    stopifnot(all(rowSums(x) > 0))
    ecodive::bray(x)
  }
  bray100 <- grad(100, 40)
  bray40  <- grad(40,  25)

  # Two well separated clusters: a disconnected neighbour graph.
  clusters <- rbind(
    matrix(rnorm(60), 30) + 0,
    matrix(rnorm(60), 30) + 50 )

  # Coordinates (Euclidean distances, computed by stats::dist() here and
  # with the same arithmetic in diffusion_map.py) or distances.
  dms <- list(swiss = swiss, bray100 = bray100, bray40 = bray40, clusters = clusters)
  for (nm in names(dms)) {
    d <- dms[[nm]]
    writeLines(
      if (is.matrix(d)) c(
        paste('n', nrow(d)), paste('ncol', ncol(d)),
        paste(c('coords', hexs(as.vector(d))), collapse = ' ') )
      else c(
        paste('n', attr(d, 'Size')),
        paste(c('dist', hexs(as.vector(d))), collapse = ' ') ),
      file.path(dir, paste0('dist_', nm, '.txt')) )
  }

  # kernel: gaussian (pydiffmap), adaptive or umap (scanpy). epsilon: NA
  # for 'bgh'.
  cases <- read.csv(header = TRUE, strip.white = TRUE, text = '
    case,              data,     kernel,   n_neighbors, epsilon, alpha, n_axes
    swiss_bgh,         swiss,    gaussian, 15,          NA,      0.5,   4
    swiss_eps,         swiss,    gaussian, 10,          0.5,     1,     4
    swiss_adaptive,    swiss,    adaptive, 15,          NA,      1,     4
    swiss_umap,        swiss,    umap,     15,          NA,      1,     4
    bray100_bgh,       bray100,  gaussian, 15,          NA,      0.5,   4
    bray100_alpha0,    bray100,  gaussian, 10,          NA,      0,     4
    bray100_adaptive,  bray100,  adaptive, 10,          NA,      0.5,   4
    bray100_umap,      bray100,  umap,     10,          NA,      1,     4
    bray40_bgh,        bray40,   gaussian, 8,           NA,      1,     5
    bray40_adaptive,   bray40,   adaptive, 8,           NA,      1,     5
    bray40_umap,       bray40,   umap,     8,           NA,      0.5,   5
    clusters_eps,      clusters, gaussian, 5,           2,       0.5,   4
  ')
  write.csv(cases, file.path(dir, 'cases.csv'), row.names = FALSE, quote = FALSE)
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

num <- function (x) if (identical(x, 'NA')) NA_real_ else as.numeric(x)

# Coordinates as a matrix, or distances as a dist object.
read_dist <- function (nm) {
  fx <- read_kv(file.path(dir, paste0('dist_', nm, '.txt')))
  n  <- as.integer(fx$n)
  if (!is.null(fx$coords))
    return (matrix(as.numeric(fx$coords), nrow = n))
  structure(as.numeric(fx$dist), Size = n, Diag = FALSE, Upper = FALSE, class = 'dist')
}

read_case <- function (row, n) {

  fx <- read_kv(file.path(dir, paste0(row$case, '.txt')))
  k  <- as.integer(row$n_axes)

  res <- list(
    case        = row$case,
    data        = row$data,
    kernel      = row$kernel,
    n_neighbors = as.integer(row$n_neighbors),
    epsilon     = as.double(row$epsilon),
    alpha       = as.double(row$alpha),
    n_axes      = k,
    eps_used    = num(fx$eps_used),
    dimension   = num(fx$dimension),
    knn_same    = as.logical(fx$knn_same),
    eig         = as.numeric(fx$eig),
    psi         = matrix(as.numeric(fx$psi), nrow = n),
    q           = as.numeric(fx$q) )

  if (!is.null(fx$kernel_i)) {
    res$kernel_i <- as.integer(fx$kernel_i)
    res$kernel_j <- as.integer(fx$kernel_j)
    res$kernel_x <- as.numeric(fx$kernel_x)
  }
  if (!is.null(fx$scanpy_evals)) {
    res$scanpy_evals <- as.numeric(fx$scanpy_evals)
    res$scanpy_dc    <- matrix(as.numeric(fx$scanpy_dc), nrow = n)
  }
  if (!is.null(fx$pydiffmap_evals)) {
    res$pydiffmap_evals <- as.numeric(fx$pydiffmap_evals)
    res$pydiffmap_dmap  <- matrix(as.numeric(fx$pydiffmap_dmap), nrow = n)
  }
  res
}


if (!file.exists(file.path(dir, 'cases.csv'))) {
  make_inputs()
  message('Inputs written; now run diffusion_map.py, then this script again.')
} else {
  cases <- read.csv(file.path(dir, 'cases.csv'), stringsAsFactors = FALSE)
  dms   <- lapply(c(swiss = 'swiss', bray100 = 'bray100', bray40 = 'bray40', clusters = 'clusters'), read_dist)
  res   <- lapply(seq_len(nrow(cases)), function (i)
    read_case(cases[i, ], NROW(as.matrix(dms[[cases$data[[i]]]]))) )
  names(res) <- cases$case
  saveRDS(list(dm = dms, cases = res), 'tests/tinytests/expected/diffusion_map.rds', version = 2)
}
