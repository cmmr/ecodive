# Folds the outputs of data-raw/expected/spiec_easi_refs.r (SpiecEasi) and
# data-raw/expected/spiec_easi.py (scikit-learn) into
# tests/tinytests/expected/spiec_easi.rds. Run from the package root:
#
#     Rscript data-raw/expected/spiec_easi_refs.r
#     python3 -I data-raw/expected/spiec_easi.py data-raw/expected/spiec_easi
#     Rscript data-raw/expected/spiec_easi.r

dir <- file.path('data-raw', 'expected', 'spiec_easi')

read_table <- function (nm)
  as.matrix(utils::read.delim(file.path(dir, paste0(nm, '.tsv')), row.names = 1, check.names = FALSE))
read_cor <- function (nm) {
  m <- as.matrix(utils::read.table(file.path(dir, paste0(nm, '_cor.tsv'))))
  dimnames(m) <- NULL
  m
}

tables <- list(d20 = read_table('d20'), d60 = read_table('d60'))
cors   <- list(d20 = read_cor('d20'))
cors$d45 <- read_cor('d60')[1:45, 1:45]


# scikit-learn's graphical_lasso(): one entry per (table, alpha, tol).
g <- utils::read.delim(file.path(dir, 'sklearn_glasso.tsv'))
key <- paste(g$table, g$alpha, g$tol)
glasso <- lapply(unique(key), function (k) {
  s <- g[key == k, ]
  p <- nrow(cors[[s$table[1]]])
  mat <- function (w) {
    s2 <- s[s$what == w, ]
    if (!nrow(s2)) return (NULL)
    m <- matrix(0, p, p)
    m[cbind(s2$i, s2$j)] <- s2$value
    m[cbind(s2$j, s2$i)] <- s2$value
    m
  }
  list(
    table = s$table[1], alpha = s$alpha[1], tol = s$tol[1],
    max_iter = if (s$tol[1] < 1e-4) 1000L else 100L, n_iter = s$n_iter[1],
    cov = mat('cov'), prec = mat('prec') )
})

# scikit-learn's Lasso, node-wise: coef[i, j] is feature j's coefficient
# in the regression of feature i (0 on the diagonal).
l <- utils::read.delim(file.path(dir, 'sklearn_lasso.tsv'))
lasso <- lapply(unique(l$alpha), function (a) {
  s <- l[l$alpha == a, ]
  m <- matrix(0, 20, 20)
  m[cbind(s$node, s$j)] <- s$coef
  list(table = 'd20', alpha = a, coef = m)
})


# SpiecEasi's runs (see spiec_easi_refs.r).
spieceasi <- lapply(readRDS(file.path(dir, 'spieceasi.rds')), function (r) {
  r$weights <- r$weights * r$refit   # symBeta() of an AND fit keeps OR-only entries
  storage.mode(r$subsamples) <- 'integer'
  r
})

saveRDS(
  list(tables = tables, cors = cors, glasso = glasso, lasso = lasso, spieceasi = spieceasi),
  file.path('tests', 'tinytests', 'expected', 'spiec_easi.rds'),
  version = 2, compress = 'xz' )
