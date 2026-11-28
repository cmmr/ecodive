
# abundance_heatmap(): features chosen by rank, values against direct R,
# orders against dist_clust_order() / hclust() and the stored references
# (pheatmap, ComplexHeatmap, seaborn/SciPy as q2-feature-table calls it),
# input types and threads, the drawing options, and errors. Also the shared
# kernel C_feature_prevalence() against direct R.

fx   <- readRDS(file.path('expected', 'abundance_heatmap.rds'))
cts  <- fx$counts
grp  <- fx$groups
prop <- cts / rowSums(cts)

pdf(NULL)

ah <- function (...) abundance_heatmap(..., cpus = 1L)

# The rank order of direct R: largest first, ties in input order, never-
# present features out.
r_rank <- function (stat, means = colMeans(prop)) {
  o <- order(-stat, -means, seq_along(stat))
  colnames(prop)[o[means[o] > 0]]
}


#--------------------------------------------------
# Which features.
#--------------------------------------------------
med  <- apply(prop, 2, stats::median)
mx   <- apply(prop, 2, max)
prev <- colMeans(prop > 0)
expect_identical(ah(cts, n_features = 10, clust = 'none')$features, utils::head(r_rank(colMeans(prop)), 10))
expect_identical(ah(cts, n_features = 10, clust = 'none', rank = 'median')$features, utils::head(r_rank(med), 10))
expect_identical(ah(cts, n_features = 10, clust = 'none', rank = 'max')$features, utils::head(r_rank(mx), 10))
expect_identical(ah(cts, n_features = 10, clust = 'none', rank = 'prevalence')$features, utils::head(r_rank(prev), 10))
expect_identical(ah(cts, n_features = TRUE, clust = 'none')$features, r_rank(colMeans(prop)))
expect_identical(ah(cts, n_features = Inf, clust = 'none')$features, r_rank(colMeans(prop)))

# Ties go to the feature first in `counts`; never-present features are out.
tie <- cbind(a = c(1, 2, 0), b = c(2, 1, 0), c = c(0, 0, 0), d = c(1, 1, 4))
rownames(tie) <- c('x', 'y', 'z')
expect_identical(ah(tie, clust = 'none')$features, c('d', 'a', 'b'))
expect_identical(ah(tie[, c(2, 1, 3, 4)], clust = 'none')$features, c('d', 'b', 'a'))
expect_identical(ah(tie, clust = 'none', rank = 'prevalence')$features, c('d', 'a', 'b'))
expect_identical(ah(tie[, c(2, 1, 3, 4)], clust = 'none', rank = 'prevalence')$features, c('d', 'b', 'a'))
# Prevalence first, then the mean.
pv <- cbind(a = c(9, 0, 0), b = c(1, 1, 1), c = c(0, 5, 5))
expect_identical(ah(pv, clust = 'none', rank = 'prevalence')$features, c('b', 'c', 'a'))
expect_identical(ah(pv, clust = 'none', rank = 'max')$features, c('a', 'c', 'b'))

# By name: those, in that order (with clust = 'none'), even if all zero.
r <- ah(tie, n_features = c('c', 'b'), clust = 'none')
expect_identical(r$features, c('c', 'b'))
expect_identical(unname(r$values['c', ]), c(0, 0, 0))


#--------------------------------------------------
# Values.
#--------------------------------------------------
r <- ah(cts, n_features = 12, clust = 'none')
expect_equal(r$values, t(100 * prop[, r$features]), tolerance = 1e-14)
expect_identical(r$samples, seq_len(nrow(cts)))
expect_identical(colnames(r$values), rownames(cts))

# The centred clr, as composition_barplot()'s heatmap.
r  <- ah(cts, n_features = 12, clust = 'none', norm = 'clr')
cb <- composition_barplot(cts, n_features = 12, heatmap = TRUE, clust = 'none', cpus = 1L)
expect_equal(r$values, cb$clr[r$features, rownames(cts)], tolerance = 1e-12)
pc <- min(cts[cts > 0]) / 2
lg <- log(cts + pc)
cl <- lg - rowMeans(lg)
cl <- t(cl[, r$features])
expect_equal(r$values, cl - rowMeans(cl), tolerance = 1e-12)
expect_equal(ah(cts, n_features = 12, clust = 'none', norm = 'clr', pseudocount = 1)$values,
             { l <- log(cts + 1); l <- t((l - rowMeans(l))[, r$features]); l - rowMeans(l) },
             tolerance = 1e-12)

# "Other": the rest, as the last row; left out when the rest is all zero.
r <- ah(cts, n_features = 5, clust = 'none', other = TRUE)
expect_identical(rownames(r$values)[6], 'Other')
expect_equal(unname(r$values['Other', ]), unname(100 - colSums(r$values[1:5, ])), tolerance = 1e-12)
expect_identical(r$features, rownames(r$values)[1:5])
expect_identical(nrow(ah(tie, other = TRUE)$values), 3L)
r <- ah(cbind(Other = c(5, 1, 2), b = c(1, 2, 3), c = c(1, 1, 1)), n_features = 2, other = TRUE, clust = 'none')
expect_identical(rownames(r$values), c('Other', 'b', 'Other.1'))

# Group means: each group's mean of its samples' values, in group order.
r <- ah(cts, groups = grp, group_means = TRUE, n_features = 10, clust = 'none')
p <- t(100 * prop[, r$features])
expect_equal(r$values, cbind(A = rowMeans(p[, grp == 'A']), B = rowMeans(p[, grp == 'B'])), tolerance = 1e-14)
g2 <- factor(grp, levels = c('B', 'A'))
r  <- ah(cts, groups = g2, group_means = TRUE, n_features = 10, clust = 'none', norm = 'clr')
cl <- ah(cts, n_features = 10, clust = 'none', norm = 'clr')$values
expect_equal(r$values, cbind(B = rowMeans(cl[, grp == 'B']), A = rowMeans(cl[, grp == 'A'])), tolerance = 1e-14)
expect_identical(r$samples, c(which(grp == 'B'), which(grp == 'A')))


#--------------------------------------------------
# Orders.
#--------------------------------------------------
bc <- bray(cts)
for (cl in setdiff(DIST_CLUST, 'none')) {
  r <- ah(cts, clust = cl, n_features = 12)
  expect_identical(r$samples, dist_clust_order(bc, cl), info = cl)

  # Features: Euclidean distances of the drawn rows (log10 percent, zeros
  # at the scale's bottom), in rank order.
  rk <- utils::head(r_rank(colMeans(prop)), 12)
  z  <- log10(t(100 * prop[, rk]))
  z[!is.finite(z)] <- r$breaks[[1]]
  z  <- pmax(z, r$breaks[[1]])
  fo <- if (cl == 'pcoa') dist_clust_order(stats::dist(z), 'pcoa') else stats::hclust(stats::dist(z), cl)$order
  expect_identical(r$features, rk[fo], info = cl)

  if (cl != 'pcoa') {
    expect_identical(r$hclust_samples$order, r$samples, info = cl)
    expect_identical(r$hclust_features$labels[r$hclust_features$order], r$features, info = cl)
  }
  else {
    expect_null(r$hclust_samples)
    expect_null(r$hclust_features)
  }
}
expect_identical(ah(cts, clust = 'none')$samples, seq_len(16))
expect_identical(ah(cts, clust = FALSE)$samples, seq_len(16))
expect_identical(ah(cts, clust = NULL)$samples, seq_len(16))

# Other drawn scales: features clustered on what is drawn.
for (sc in c('sqrt', 'linear')) {
  r  <- ah(cts, col_scale = sc, n_features = 12)
  rk <- utils::head(r_rank(colMeans(prop)), 12)
  v  <- t(100 * prop[, rk])
  z  <- if (sc == 'sqrt') sqrt(v) else v
  expect_identical(r$features, rk[stats::hclust(stats::dist(z), 'average')$order], info = sc)
}
r  <- ah(cts, norm = 'clr', n_features = 12)
rk <- utils::head(r_rank(colMeans(prop)), 12)
expect_identical(r$features, rk[stats::hclust(stats::dist(r$values[match(rk, r$features), ]), 'average')$order])

# Other metrics, and `dm`.
expect_identical(ah(cts, metric = 'jaccard')$samples, dist_clust_order(jaccard(cts), 'average'))
expect_identical(ah(cts, metric = 'aitchison', pseudocount = 1)$samples,
                 dist_clust_order(aitchison(cts, pseudocount = 1), 'average'))
eu <- stats::dist(log10(cts + 1))
expect_identical(ah(cts, dm = eu)$samples, stats::hclust(eu, 'average')$order)
uu <- unweighted_unifrac(ecodive::ex_counts, ecodive::ex_tree)
expect_identical(abundance_heatmap(ecodive::ex_counts, dm = uu)$samples, dist_clust_order(uu, 'average'))
# Matched by labels, else by position.
rev_dm <- stats::as.dist(as.matrix(eu)[16:1, 16:1])
expect_identical(ah(cts, dm = rev_dm)$samples, stats::hclust(eu, 'average')$order)
nolab <- eu
attr(nolab, 'Labels') <- NULL
expect_identical(ah(cts, dm = nolab)$samples, stats::hclust(eu, 'average')$order)
big_dm <- stats::dist(rbind(log10(cts + 1), extra = 1))
expect_identical(ah(cts, dm = big_dm)$samples, stats::hclust(eu, 'average')$order)
expect_identical(ah(cts, dm = eu, clust = 'complete')$samples, stats::hclust(eu, 'complete')$order)

# A similarity's order is that of 1 - it (as dist_clust_order()).
sim <- rho_p(t(cts) + 1)
expect_identical(ah(cts, dm = sim)$samples, dist_clust_order(sim, 'average'))

# Groups: sorted by group, keeping the clustered order within each.
base <- dist_clust_order(bc, 'average')
r    <- ah(cts, groups = grp)
expect_identical(r$samples, c(base[grp[base] == 'A'], base[grp[base] == 'B']))
expect_inherits(ah(cts, groups = grp, dendrogram = FALSE)$hclust_samples, 'hclust')
meta <- data.frame(row.names = rownames(cts), site = grp, pH = seq(5, 8, length.out = 16))
expect_identical(ah(cts, groups = 'site', data = meta)$samples, r$samples)
r <- ah(cts, groups = factor(grp, levels = c('B', 'A')))
expect_identical(r$samples, c(base[grp[base] == 'B'], base[grp[base] == 'A']))
gna <- grp
gna[c(1, 9)] <- NA
r <- ah(cts, groups = gna)
expect_identical(utils::tail(r$samples, 2), base[base %in% c(1, 9)])

# The references' orders.
z <- function (cl) {
  r <- ah(cts, n_features = 12, clust = cl)
  list(features = r$features, samples = rownames(cts)[r$samples])
}
expect_identical(z('average'),  fx$pheatmap$average)
expect_identical(z('complete'), fx$pheatmap$complete)
expect_identical(z('average'),  fx$complexheatmap$no_reorder)
expect_false(identical(z('average'), fx$complexheatmap$reorder))
# q2-feature-table / seaborn: the same tree (cophenetic distances) on
# log10(count + 1), and here (no tied merges) the same leaf order.
r <- ah(cts, dm = eu)
expect_equal(as.vector(stats::cophenetic(r$hclust_samples)), fx$seaborn$cophenetic_samples, tolerance = 1e-12)
expect_identical(r$samples, as.integer(fx$seaborn$leaves_samples))


#--------------------------------------------------
# Input types, margins and threads.
#--------------------------------------------------
full <- function (x, ...) {
  r <- abundance_heatmap(x, n_features = 15, ...)
  r[c('values', 'features', 'samples', 'breaks', 'hclust_samples', 'hclust_features')]
}
ref <- full(cts, cpus = 1L)
for (cpus in c(2L, 4L)) expect_identical(full(cts, cpus = cpus), ref, info = cpus)
expect_identical(full(t(cts), margin = 2L, cpus = 1L), ref)
for (rk in c('median', 'max', 'prevalence')) {
  r1 <- full(cts, rank = rk, cpus = 1L)
  expect_identical(full(cts, rank = rk, cpus = 4L), r1, info = rk)
  expect_identical(full(t(cts), rank = rk, margin = 2L, cpus = 2L), r1, info = rk)
}
if (requireNamespace('Matrix', quietly = TRUE)) {
  expect_identical(full(Matrix::Matrix(cts, sparse = TRUE), cpus = 2L), ref)
  expect_identical(full(methods::as(Matrix::Matrix(cts, sparse = TRUE), 'TsparseMatrix'), cpus = 1L), ref)
  expect_identical(full(Matrix::Matrix(cts, sparse = TRUE), rank = 'max', cpus = 2L), full(cts, rank = 'max', cpus = 1L))
}
if (requireNamespace('slam', quietly = TRUE)) {
  expect_identical(full(slam::as.simple_triplet_matrix(cts), cpus = 1L), ref)
  expect_identical(full(slam::as.simple_triplet_matrix(cts), rank = 'prevalence', cpus = 2L),
                   full(cts, rank = 'prevalence', cpus = 1L))
}
ref_clr <- full(cts, norm = 'clr', cpus = 1L)
expect_identical(full(cts, norm = 'clr', cpus = 4L), ref_clr)
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(full(Matrix::Matrix(cts, sparse = TRUE), norm = 'clr', cpus = 2L), ref_clr)

# A large table, so that threads run.
big <- cts[rep(seq_len(16), 20), ]
big[cbind(seq_len(320), rep(seq_len(25), length.out = 320))] <- seq_len(320)
rownames(big) <- paste0('X', seq_len(320))
b1 <- full(big, cpus = 1L, rank = 'median', clust = 'ward.D2')
expect_identical(full(big, cpus = 4L, rank = 'median', clust = 'ward.D2'), b1)


#--------------------------------------------------
# Samples left out, and small tables.
#--------------------------------------------------
z0 <- rbind(cts[1:5, ], Z = 0, cts[6:16, ])
expect_warning(ah(z0), "Left out 1 sample whose counts are all zero: 'Z'")
r  <- suppressWarnings(ah(z0))
expect_identical(r$samples, c(1:5, 7:17)[dist_clust_order(bc, 'average')])
r  <- suppressWarnings(ah(z0, dm = stats::dist(log10(z0 + 1))))
expect_identical(r$samples, c(1:5, 7:17)[stats::hclust(eu, 'average')$order])
expect_warning(ah(unname(z0)), "Left out 1 sample whose counts are all zero: '6'")
r  <- suppressWarnings(ah(unname(z0)))
expect_warning(ah(rbind(z0, Y = 0)), "Left out 2 samples whose counts are all zero: 'Z', 'Y'")
expect_identical(colnames(r$values)[1:2], as.character(r$samples[1:2]))

r <- ah(cts[1:2, ])                     # fewer than 3 samples: input order
expect_identical(r$samples, 1:2)
expect_null(r$hclust_samples)
r <- ah(cts, n_features = 2)            # fewer than 3 features: rank order
expect_identical(r$features, utils::head(r_rank(colMeans(prop)), 2))
expect_null(r$hclust_features)
r <- ah(cts[1, , drop = FALSE])
expect_identical(dim(r$values), c(sum(cts[1, ] > 0), 1L))
r <- ah(matrix(5, 4, 4))                # identical samples and features
expect_identical(r$samples, dist_clust_order(bray(matrix(5, 4, 4)), 'average'))
expect_identical(ah(matrix(5, 4, 4), clust = 'pcoa')$samples, 1:4)
expect_identical(nrow(ah(cts, n_features = 1)$values), 1L)
expect_identical(ah(cts > 0)$features, ah(cts * 0 + (cts > 0))$features)


#--------------------------------------------------
# The colour scale.
#--------------------------------------------------
r <- ah(cts, n_features = 12)
v <- r$values
expect_equal(r$breaks[[1]], floor(log10(min(v[v > 0]))))
expect_equal(r$breaks[[65]], log10(max(v)))
expect_identical(r$col, grDevices::hcl.colors(64, 'YlOrRd', rev = TRUE))
r <- ah(cts, n_features = 12, zlim = c(0.5, 50))
expect_equal(range(r$breaks), log10(c(0.5, 50)))
r <- ah(cts, col_scale = 'sqrt')
expect_equal(range(r$breaks), c(0, sqrt(max(r$values))))
r <- ah(cts, col_scale = 'sqrt', zlim = c(1, 4))
expect_equal(range(r$breaks), c(1, 2))
r <- ah(cts, col_scale = 'linear', col = c('white', 'black'))
expect_equal(range(r$breaks), c(0, max(r$values)))
expect_identical(r$col, c('white', 'black'))
r <- ah(cts, norm = 'clr')
expect_equal(range(r$breaks), c(-1, 1) * max(abs(r$values)))
expect_identical(r$col, grDevices::hcl.colors(65, 'Blue-Red 3'))
expect_equal(range(ah(cts, norm = 'clr', zlim = c(-2, 3))$breaks), c(-2, 3))
expect_equal(range(ah(tie, n_features = 'c')$breaks), c(-1, 2))           # nothing above 0
expect_equal(range(ah(matrix(5, 4, 4))$breaks), c(1, log10(25)))           # one value
expect_equal(range(ah(matrix(5, 4, 4), col_scale = 'sqrt')$breaks), c(0, 5))
expect_equal(range(ah(matrix(1, 2, 10))$breaks), c(1, 2))                  # all 10%
expect_equal(range(ah(tie, n_features = 'c', col_scale = 'sqrt')$breaks), c(0, 1))
expect_equal(range(ah(matrix(5, 4, 4), norm = 'clr')$breaks), c(-1, 1))
expect_equal(range(ah(tie, n_features = 'c', col_scale = 'linear')$breaks), c(0, 1))

expect_identical(ecodive:::ah_log_ticks(0.01, 40), c(0.01, 0.1, 1, 10))
expect_identical(ecodive:::ah_log_ticks(3, 40), c(5, 10, 20))
expect_identical(ecodive:::ah_log_ticks(3, 4), c(3, 4))
expect_identical(ecodive:::ah_fmt_tick(c(0.001, 0.1, 1, 100)), c('0.001', '0.1', '1', '100'))
expect_identical(ecodive:::ah_fmt_cell(c(0.0123, 2, 38, 100, 3.21, 0, -1.25, NA)),
                 c('0.012', '2.0', '38', '100', '3.2', '0', '-1.2', ''))


#--------------------------------------------------
# Drawing: every option, under pdf(NULL); par() restored; R's RNG untouched.
#--------------------------------------------------
set.seed(1)
seed <- .Random.seed
mai  <- graphics::par('mai')
mfr  <- graphics::par('mfrow')
fg   <- rep(c('Firmicutes', 'Bacteroidota', NA, 'Proteobacteria', 'Actinobacteriota'), 5)
names(fg) <- colnames(cts)
meta$pH[3] <- NA
meta$ok    <- rep(c(TRUE, FALSE), 8)
meta$zone  <- ifelse(grp == 'A', 'north', 'south')
draw <- list(
  list(cts),
  list(cts, col_scale = 'sqrt'),
  list(cts, col_scale = 'linear', key = FALSE),
  list(cts, norm = 'clr', cell_values = TRUE, n_features = 6),
  list(cts, annotations = c('site', 'pH', 'ok'), data = meta, feature_groups = fg),
  list(cts, annotations = meta[16:1, c('pH', 'site')], feature_groups = unname(fg), other = TRUE, n_features = 10),
  list(cts, groups = 'site', data = meta, annotations = 'pH', legend = 'bottom'),
  list(cts, groups = 'site', data = meta, annotations = 'zone', group_means = TRUE, cell_values = TRUE, other = TRUE),
  list(cts, groups = grp, dendrogram = FALSE, legend = NULL),
  list(cts, annotations = data.frame(x = c(NA, rep(c('a', 'b'), length.out = 15)), y = c(NA, 2:16))),
  list(cts, legend = FALSE, main = 'Mine', sub = 'Mine too', useRaster = FALSE),
  list(cts, main = NULL, sub = '', clust = 'pcoa'),
  list(cts, sub = paste(rep('a long subtitle', 20), collapse = ' ')),
  list(big, n_features = 10),
  list(big[1:200, ], groups = rep(1:5, 40), annotations = data.frame(v = 1:200), legend = 'bottom') )
for (i in seq_along(draw)) {
  expect_silent(do.call(abundance_heatmap, c(draw[[i]], cpus = 1L)), info = i)
  expect_identical(graphics::par('mai'), mai, info = i)
  expect_identical(graphics::par('mfrow'), mfr, info = i)
}
expect_identical(.Random.seed, seed)

# Many legend blocks: they wrap into more columns and rows.
many <- as.data.frame(lapply(stats::setNames(1:9, paste0('var', 1:9)), function (k) letters[(seq_len(16) + k) %% 4 + 1]))
rownames(many) <- rownames(cts)
grDevices::pdf(NULL, width = 7, height = 8)
expect_silent(ah(cts, annotations = many))
grDevices::dev.off()
grDevices::pdf(NULL, width = 3.5, height = 8)
expect_silent(ah(cts, annotations = many, legend = "bottom"))
grDevices::dev.off()

expect_warning(ah(big, cell_values = TRUE), 'too small to print')

# The trees: one segment per branch, three per merge.
hc <- stats::hclust(stats::dist(1:5))
plot.new()
expect_null(ecodive:::heatmap_tree(hc, 1:5, 1, 1))
expect_null(ecodive:::heatmap_tree(hc, 1:5, 1, -1, horiz = TRUE))
hc$height[] <- 0
expect_null(ecodive:::heatmap_tree(hc, 1:5, 1, 1))

# Returned invisibly.
expect_identical(withVisible(abundance_heatmap(ecodive::ex_counts))$visible, FALSE)


#--------------------------------------------------
# Errors.
#--------------------------------------------------
expect_error(ah(cts, n_features = 0), '`n_features` must be at least 1')
expect_error(ah(cts, n_features = -1), 'must be a number of at least 0')
expect_error(ah(cts, n_features = c('OTU1', 'nope')), "not in `counts`: 'nope'")
expect_error(ah(cts, n_features = c('OTU1', 'OTU1')), 'distinct feature names')
expect_error(ah(cts, n_features = character(0)), 'distinct feature names')
expect_error(ah(cts, rank = 'sum'), '`rank` must be one of')
expect_error(ah(cts, norm = 'percentage'), '`norm` must be one of')
expect_error(ah(cts, col_scale = 'log2'), '`col_scale` must be one of')
expect_error(ah(cts, clust = 'ward'), '`clust` must be NULL, FALSE')
expect_error(ah(cts, col_scale = 'log', norm = 'clr'), '`col_scale` is for norm = "percent"')
expect_error(ah(cts, norm = 'clr', other = TRUE), '`other` is for norm = "percent"')
expect_error(ah(cts, dendrogram = NA), '`dendrogram` must be TRUE or FALSE')
expect_error(ah(cts, cell_values = 'yes'), '`cell_values` must be TRUE or FALSE')
expect_error(ah(cts, legend = 'top'), '`legend` must be "right", "bottom"')
expect_error(ah(cts, group_means = TRUE), '`group_means = TRUE` needs `groups`')
expect_error(ah(cts, groups = grp, group_means = TRUE, dm = eu), 'the columns are groups')
expect_error(ah(cts, zlim = c(0, 10)), '`zlim` must be two increasing numbers, the first above 0')
expect_error(ah(cts, zlim = c(-1, 10), col_scale = 'sqrt'), 'at least 0')
expect_error(ah(cts, zlim = c(5, 1), col_scale = 'linear'), '`zlim` must be two increasing numbers.')
expect_error(ah(cts, col = 'red'), '`col` must be a vector of at least 2 colours')
expect_error(ah(cts, col = list('red', 'blue')), '`col` must be a vector')
expect_error(ah(cts * 0), 'no sample with counts above 0')
expect_error(ah(cts, metric = 'unweighted_unifrac'), 'needs a tree: give its distances as `dm`')
expect_error(ah(cts, metric = 'beta_mpd'), 'needs a tree')
expect_error(ah(cts, dm = as.matrix(eu)), '`dm` must be a distance matrix')
expect_error(ah(cts, dm = stats::dist(c(a = 1, b = 2))), "16 samples of `counts` have no distances in `dm`")
expect_error(ah(cts, dm = stats::dist(as.matrix(eu)[1:15, 1])), "1 sample of `counts` has no distances in `dm`: 'S16'")
expect_error(ah(unname(cts), dm = stats::dist(1:5)), '`dm` has 5 samples, but `counts` has 16')
na_dm <- eu
na_dm[3] <- NA
expect_error(ah(cts, dm = na_dm), 'must not contain NA')
expect_error(ah(cts, annotations = 'site'), '`data` is not given')
expect_error(ah(cts, annotations = 'nope', data = meta), "not in `data`: 'nope'")
expect_error(ah(cts, annotations = 'site', data = list(1)), '`data` must be a data.frame')
expect_error(ah(cts, annotations = 1:16), 'column names of `data`, or a data frame')
expect_error(ah(cts, annotations = data.frame(x = 1:3)), '`annotations` has 3 rows')
expect_error(ah(cts, annotations = data.frame(x = I(as.list(1:16)))), 'must be a vector')
expect_error(ah(cts, groups = grp, group_means = TRUE, annotations = 'pH', data = meta),
             "each annotation needs one value per group, but 'pH' varies within 'A', 'B'")
expect_error(ah(cts, feature_groups = 1:3), '`feature_groups` has 3 values')
expect_error(ah(cts + NA), 'must not contain NA')
expect_error(ah(-cts), 'must not contain negative')
expect_identical(length(ah(cts, annotations = meta[, 0])), 7L)


#--------------------------------------------------
# The shared kernel: C_feature_prevalence().
#--------------------------------------------------
kp <- function (x, group, G, det, norm = 1L, margin = 1L, cpus = 1L)
  .Call(ecodive:::C_feature_prevalence, x, margin, norm, as.integer(group), as.integer(G), as.double(det), numeric(0), cpus)

g3  <- c(0, 1, 2, 0, 1, 2, 0, 1, 2, 0, -1, 1, 2, 0, 1, 2)
det <- c(0, 0.001, 0.01, 0.1)
k   <- kp(cts, g3, 3, det)
expect_identical(k$n_samples, tabulate(g3 + 1, 3))
for (g in 0:2) {
  pg <- prop[g3 == g, , drop = FALSE]
  expect_equal(k$sum[g + 1, ], unname(colSums(pg)), tolerance = 1e-14)
  expect_equal(k$median[g + 1, ], unname(apply(pg, 2, stats::median)), tolerance = 1e-15)
  expect_equal(k$max[g + 1, ], unname(apply(pg, 2, max)), tolerance = 1e-15)
  for (t in seq_along(det))
    expect_identical(k$n_present[g + 1, , t], as.integer(colSums(pg > det[[t]])), info = t)
}
# Counts (norm 'none'), an empty group, and threads, margins and types.
k <- kp(cts, g3, 4, c(0, 5, 50), norm = 0L)
expect_identical(k$n_samples[[4]], 0L)
expect_true(all(is.nan(k$median[4, ])) && all(is.nan(k$max[4, ])))
expect_identical(k$n_present[1, , 2], as.integer(colSums(cts[g3 == 0, ] > 5)))
expect_equal(k$median[2, ], as.double(apply(cts[g3 == 1, ], 2, stats::median)), tolerance = 0)
big2 <- big[rep(seq_len(320), 8), ]   # enough stored values for threads
gb <- rep(0:3, 640)
kb <- kp(big2, gb, 4, det)
expect_identical(kp(big2, gb, 4, det, cpus = 4L), kb)
expect_identical(kp(t(big2), gb, 4, det, margin = 2L, cpus = 2L), kb)
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(kp(Matrix::Matrix(big2, sparse = TRUE), gb, 4, det, cpus = 3L), kb)
if (requireNamespace('slam', quietly = TRUE))
  expect_identical(kp(slam::as.simple_triplet_matrix(big2), gb, 4, det, cpus = 2L), kb)

dev.off()
