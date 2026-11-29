# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Abundance Heatmap
#'
#' A heatmap of the most abundant features (rows) across samples (columns),
#' coloured by relative abundance on a log scale, with the samples clustered
#' by their community distances (Bray-Curtis by default, or any distance
#' matrix such as UniFrac through `dm`), the features clustered by their
#' drawn values, and colour bars for sample metadata above the columns: the
#' second most common microbiome figure, after stacked bars.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features), or
#'        proportions; see **Input Types**. Samples whose counts are all
#'        zero are left out, with a warning.
#'
#' @param groups  Sorts the samples into panels, one per group, separated by
#'        a gap and labelled beneath, and draws the groups as the top
#'        annotation bar: the name of a column of `data`, or a vector with
#'        one value per sample (matched by name when both are named, as for
#'        [permanova()]). Every distinct value is a group, in the order of a
#'        factor's levels or else sorted; `NA` is a group of its own. With
#'        `group_means = TRUE`, one column per group instead. Default:
#'        `NULL`, no panels.
#'
#' @param data  A data frame of sample metadata, with one row per sample,
#'        when `groups` or `annotations` names its columns.
#'
#' @param annotations  Colour bars above the columns, one per variable: the
#'        names of columns of `data`, or a data frame with one row per
#'        sample (matched by row name when both have names, else in order).
#'        Factor, character and logical columns take one colour per value;
#'        numeric ones a `"Viridis"` gradient. With `group_means = TRUE`,
#'        each must have one value per group. Default: `NULL`.
#'
#' @param feature_groups  Each feature's higher-level group, such as its
#'        phylum, drawn as a colour bar left of the rows: a vector with one
#'        value per feature, matched to the features by name when its values
#'        are named by every feature of `counts`, else by position. `NA` is
#'        the group `"Unassigned"`. Default: `NULL`.
#'
#' @param n_features  How many features to draw: the `n_features` ranked
#'        highest by `rank` (a whole number of at least 1, or `Inf` or
#'        `TRUE` for all), or a character vector of feature names to draw
#'        those. Default: `30`.
#'
#' @param rank  How the features are ranked, on each sample's proportions
#'        over the drawn samples: `"mean"` (the default), `"median"` or
#'        `"max"` relative abundance, or `"prevalence"` (the fraction of
#'        samples where it is present; ties broken by the mean). Ties go to
#'        the feature first in `counts`.
#'
#' @param metric  The [beta_div()] metric whose distances order the samples,
#'        computed over **all** features. Default: `"bray"` (Bray-Curtis).
#'        Ignored when `dm` is given. A metric that needs a `tree` needs
#'        `dm` instead.
#'
#' @param dm  Optional distances between the samples that order them, such
#'        as `unweighted_unifrac(counts, tree)`: any `dist`, matched to the
#'        samples by its labels when both have names, else by position.
#'        Default: `NULL`, from `metric`.
#'
#' @param clust  How to order the samples (within each group, with
#'        `groups`) and the features: one of [stats::hclust()]'s linkage
#'        methods (`"average"`, the default, `"complete"`, `"single"`,
#'        `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or
#'        `"centroid"`) for its leaf order; `"pcoa"` along the first axis of
#'        [pcoa()]; or `"none"`, `FALSE` or `NULL` to keep the samples'
#'        input order and the features' rank order. The same values as
#'        [beta_div()]'s `clust`.
#'
#' @param norm  What the colours show: `"percent"` (the default), each
#'        sample's relative abundances in percent; or `"clr"`, the centred
#'        log ratios of [composition_barplot()]'s heatmap.
#'
#' @param col_scale  How percentages map to colours: `"log"` (the default,
#'        log10), `"sqrt"` or `"linear"`. Only for `norm = "percent"`.
#'
#' @param dendrogram  Draw the trees of the clustered axes (when `clust` is
#'        a linkage method). The samples' tree is not drawn when `groups`
#'        splits them into panels. Default: `TRUE`.
#'
#' @param group_means  With `groups`, draw one column per group, the mean
#'        of its samples' values (ampvis2's `group_by`), in the groups'
#'        order, instead of one column per sample. Default: `FALSE`.
#'
#' @param cell_values  Print each cell's value in it (ampvis2's
#'        `plot_values`), to 2 significant digits. Default: `FALSE`.
#'
#' @param other  Add a row `"Other"` at the bottom: the total of the
#'        features not drawn (ampvis2's `showRemainingTaxa`). Only for
#'        `norm = "percent"`; left out when the other features are all zero.
#'        Default: `FALSE`.
#'
#' @param pseudocount  Added to every count before taking logs: for
#'        `norm = "clr"`, and for a log-ratio `metric` such as
#'        `"aitchison"`. Default: `NULL`, by the rule every log-ratio method
#'        in ecodive shares: none when `counts` has no zeros, else half its
#'        smallest non-zero value. For `norm = "clr"` no warning is given,
#'        as in [composition_barplot()].
#'
#' @param legend  Where to draw the annotation bars' legends: `"right"` (the
#'        default), `"bottom"`, or `NULL` (or `FALSE`) for none. The colour
#'        key is always on the right.
#'
#' @param col  The colour scale, from the smallest value to the largest.
#'        Default: [grDevices::hcl.colors()]'s `"YlOrRd"` palette (light for
#'        low, dark for high) for percentages, and its `"Blue-Red 3"`
#'        palette, symmetric about 0, for `norm = "clr"`.
#'
#' @param key  Draw the colour key on the right. Default: `TRUE`.
#'
#' @param ...  Passed on to [graphics::image()], such as `useRaster`. `main`
#'        and `sub` replace the title and subtitle; `zlim`, two values in the
#'        units drawn (percent, or clr), sets the colour scale's range:
#'        values outside it take the end colours (with `col_scale = "log"`,
#'        values below `zlim[1]` take the lowest colour, as ampvis2's
#'        `min_abundance`).
#'
#' @details
#' **Which features.** Each sample's counts are divided by their sum, and
#' the features are ranked by `rank` over the drawn samples (whatever
#' `norm`). Features whose proportion is zero in every sample are never
#' drawn unless named in `n_features`.
#'
#' **What is drawn.** With `norm = "percent"`, each sample's relative
#' abundance in percent. On the log scale (`col_scale = "log"`), zeros have
#' no colour: they are left blank (white), and the key shows them as a
#' separate `"0"` box under the scale, which runs from the smallest non-zero
#' value drawn, rounded down to a power of 10, to the largest. A log scale
#' spreads out small differences among rare features and shrinks large ones
#' among abundant features; `"sqrt"` and `"linear"` do less of that.
#'
#' With `norm = "clr"`, the drawn features' centred log ratios: each
#' sample's clr (\eqn{\log(x + c)} minus the sample's mean of those logs
#' over **every** feature, with \eqn{c} the pseudocount), minus the
#' feature's mean clr over the drawn samples: exactly
#' [composition_barplot()]'s heatmap. Red is above the feature's average,
#' blue below. Relative abundances are compositional (each sample is closed
#' to 100%), so a feature can look more abundant only because others
#' dropped; the clr compares each feature with the sample's geometric mean
#' instead, which closure doesn't change. The covariance biplot of [pca()]
#' with `norm = "clr"` is the other compositional reading of a table.
#'
#' **Order of the samples.** By `clust`, from the distances `dm` or else
#' `beta_div(counts, metric)` over all features (the community distances
#' that [permanova()] tests): the same order as
#' `plot(beta_div(counts, metric, clust = clust))`. With `groups`, the
#' samples are then sorted by group, keeping that order within each group.
#' With `group_means = TRUE`, the columns are the groups, in their order.
#'
#' **Order of the features.** By `clust`, on the Euclidean distances between
#' the features' drawn rows (log10 percentages with zeros at the bottom of
#' the scale, square roots, percentages, or centred log ratios), or with
#' `"pcoa"` along their first principal component. `"none"` keeps the
#' `rank` order, the highest at the top. The `"Other"` row is always last.
#' Neither tree is reordered after clustering, so its leaves are in
#' [stats::hclust()]'s order. Fewer than 3 samples or features keep their
#' order.
#'
#' Up to 60 sample columns are labelled with their names; more are drawn
#' without names. The subtitle says how the features were chosen and how
#' the samples were ordered.
#'
#' @section Differences from pheatmap, phyloseq, ampvis2 and others:
#' * pheatmap and ComplexHeatmap cluster both axes by complete linkage on
#'   Euclidean distances of the values shown, and ComplexHeatmap then
#'   reorders each tree by the rows' and columns' means; [stats::heatmap()]
#'   also reorders by means, and scales the rows by default. Here the
#'   samples are clustered by average linkage on their community distances
#'   over all features, and the trees are not reordered. Give `dm =
#'   dist(...)` and `clust = "complete"` for pheatmap's sample order.
#' * phyloseq's `plot_heatmap()` orders both axes by an NMDS of Bray-Curtis
#'   distances and colours on a log-4 scale with zeros in black.
#' * ampvis2's `amp_heatmap()` shows the top 10 features by mean, on a log10
#'   scale floored at 0.1% (here `zlim = c(0.1, 100)`), and averages groups
#'   (here `group_means = TRUE`); its values are printed by default (here
#'   `cell_values = TRUE`).
#' * microViz's `comp_heatmap()` orders by optimal leaf ordering of Ward's
#'   clustering.
#' * QIIME 2's `feature-table heatmap` colours \eqn{\log_{10}(count + 1)} of
#'   raw counts, and seaborn (which it uses) and SciPy order the leaves of
#'   tied merges differently from R's [stats::hclust()].
#'
#' @return Invisibly, a list of what was drawn:
#'
#' * `values`: the drawn values, features (and `"Other"`) by sample columns
#'   (or groups, with `group_means = TRUE`), in their drawn order: percent,
#'   or centred clr. Gaps are not included.
#' * `features`: the drawn features' names, from the top.
#' * `samples`: the drawn samples' positions in `counts` (counting those
#'   left out), in their drawn order.
#' * `breaks`: the colour scale's breaks, in the units mapped to colours:
#'   log10 percent for `col_scale = "log"`, the square root of percent for
#'   `"sqrt"`, percent for `"linear"`, or clr.
#' * `col`: the colours between the `breaks`.
#' * `hclust_samples`, `hclust_features`: the [stats::hclust()] trees that
#'   ordered the samples and the features, or `NULL`.
#'
#' @references
#' Andersen, K. S., Kirkegaard, R. H., Karst, S. M., & Albertsen, M.
#' (2018). ampvis2: an R package to analyse and visualise 16S rRNA amplicon
#' data. *bioRxiv*, 299537. \doi{10.1101/299537}
#'
#' Gu, Z., Eils, R., & Schlesner, M. (2016). Complex heatmaps reveal
#' patterns and correlations in multidimensional genomic data.
#' *Bioinformatics*, 32(18), 2847-2849. \doi{10.1093/bioinformatics/btw313}
#'
#' McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for
#' reproducible interactive analysis and graphics of microbiome census data.
#' *PLoS ONE*, 8(4), e61217. \doi{10.1371/journal.pone.0061217}
#'
#' Rajaram, S., & Oono, Y. (2010). NeatMap: non-clustering heat map
#' alternatives in R. *BMC Bioinformatics*, 11, 45.
#' \doi{10.1186/1471-2105-11-45}
#'
#' @seealso [composition_barplot()], [beta_div()], [plot.ecodive_dist()]
#'
#' @export
#' @examples
#'     # Four body sites (ex_counts has samples in rows).
#'     abundance_heatmap(ex_counts)
#'
#'     # A larger table: 30 samples along a gradient, 40 features.
#'     n <- 30; p <- 40
#'     grad   <- seq(0, 1, length.out = n)
#'     counts <- round(outer(1 - grad, 2^(-(1:p) / 6)) * 400 +
#'                     outer(grad, 2^(-(p:1) / 6)) * 400)
#'     dimnames(counts) <- list(paste0('S', 1:n), paste0('Genus', 1:p))
#'     counts <- counts[order((1:n * 7) %% n), ]   # shuffled
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       site      = ifelse(as.integer(sub('S', '', rownames(counts))) <= 15, 'A', 'B'),
#'       pH        = round(5 + 3 * grad[as.integer(sub('S', '', rownames(counts)))], 1) )
#'     phylum <- rep(c('Firmicutes', 'Bacteroidota', 'Proteobacteria',
#'                     'Actinobacteriota'), each = 10)
#'
#'     abundance_heatmap(counts, annotations = 'pH', data = meta,
#'                       feature_groups = phylum, n_features = 20)
#'
#'     # Panels by group, and group means with their values.
#'     abundance_heatmap(counts, groups = 'site', data = meta, n_features = 15)
#'     abundance_heatmap(counts, groups = 'site', data = meta, n_features = 15,
#'                       group_means = TRUE, cell_values = TRUE, other = TRUE)
#'
#'     # Samples ordered by UniFrac distances; the compositional reading.
#'     abundance_heatmap(ex_counts, dm = unweighted_unifrac(ex_counts, ex_tree))
#'     res <- abundance_heatmap(ex_counts, norm = 'clr')
#'     round(res$values, 2)
abundance_heatmap <- function (
    counts, groups = NULL, data = NULL, annotations = NULL,
    feature_groups = NULL, n_features = 30, rank = 'mean',
    metric = 'bray', dm = NULL, clust = 'average', norm = 'percent',
    col_scale = 'log', dendrogram = TRUE, group_means = FALSE,
    cell_values = FALSE, other = FALSE, margin = 1L, pseudocount = NULL,
    legend = 'right', col = NULL, key = TRUE, cpus = n_cpus(), ... ) {

  args        <- list(...)
  scale_given <- !missing(col_scale)

  validate_counts()
  validate_margin()
  validate_cpus()
  validate_clust()
  if (is.null(clust)) clust <- 'none'

  for (a in c('dendrogram', 'group_means', 'cell_values', 'other', 'key'))
    if (!isTRUE(get(a)) && !isFALSE(get(a)))
      stop('`', a, '` must be TRUE or FALSE.', call. = FALSE)

  rank      <- ah_choice(rank, 'rank', c('mean', 'median', 'max', 'prevalence'))
  norm      <- ah_choice(norm, 'norm', c('percent', 'clr'))
  col_scale <- ah_choice(col_scale, 'col_scale', c('log', 'sqrt', 'linear'))
  if (norm == 'clr' && scale_given)
    stop('`col_scale` is for norm = "percent"; norm = "clr" is drawn on a scale symmetric about 0.', call. = FALSE)
  if (norm == 'clr' && other)
    stop('`other` is for norm = "percent": the remaining features have no single clr.', call. = FALSE)
  if (norm == 'clr') col_scale <- 'clr'

  legend <- cb_legend(legend)
  if (group_means && is.null(groups))
    stop('`group_means = TRUE` needs `groups`.', call. = FALSE)
  if (group_means && !is.null(dm))
    stop('`dm` orders samples, but with `group_means = TRUE` the columns are groups, in their order.', call. = FALSE)

  zlim <- ah_zlim(args[['zlim']], col_scale)
  if (!is.null(col) && (!(is.character(col) || is.numeric(col)) || length(col) < 2))
    stop('`col` must be a vector of at least 2 colours.', call. = FALSE)

  if (is.character(n_features)) {
    if (length(n_features) == 0 || anyNA(n_features) || anyDuplicated(n_features))
      stop('`n_features` must be a number, or distinct feature names.', call. = FALSE)
  }
  else {
    n_features <- plot_count(n_features, 'n_features')
    if (n_features < 1) stop('`n_features` must be at least 1.', call. = FALSE)
  }

  vals <- stored_values(counts)
  if (!all(is.finite(vals)))
    stop('`counts` must not contain NA, NaN, or infinite values.', call. = FALSE)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'


  #--------------------------------------------------
  # Names and sizes, by `margin`.
  #--------------------------------------------------
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  n      <- dims[[margin]]
  p      <- dims[[3L - margin]]
  snames <- dn[[margin]]
  fnames <- dn[[3L - margin]]
  if (is.null(fnames)) fnames <- paste('Feature', seq_len(p))
  fnames <- as.character(fnames)


  #--------------------------------------------------
  # The samples with counts, and the features to draw.
  #--------------------------------------------------
  mt   <- .Call(C_comp_bar_means, counts, margin, cpus)
  keep <- which(mt$totals > 0)
  if (length(keep) == 0)
    stop('`counts` has no sample with counts above 0, so there is nothing to draw.', call. = FALSE)
  if (length(keep) < n) {
    drop <- setdiff(seq_len(n), keep)
    warning(
      sprintf('Left out %d sample%s whose counts are all zero: %s',
        length(drop), if (length(drop) == 1) '' else 's',
        name_list(if (is.null(snames)) drop else snames[drop]) ),
      call. = FALSE )
  }
  means <- mt$means

  if (is.character(n_features)) {
    feat <- match(n_features, fnames)
    if (anyNA(feat))
      stop('`n_features` names features that are not in `counts`: ',
           name_list(n_features[is.na(feat)]), '.', call. = FALSE)
    chosen <- sprintf('%d named feature%s of %d', length(feat), if (length(feat) == 1) '' else 's', p)
  }
  else {
    stat <- ah_rank_stat(counts, margin, rank, keep, n, means, cpus)
    pos  <- if (rank == 'prevalence') order(-stat, -means, seq_len(p)) else order(-stat, seq_len(p))
    pos  <- pos[means[pos] > 0]
    feat <- utils::head(pos, n_features)
    chosen <- sprintf(
      '%d of %d features, by %s', length(feat), p,
      switch(rank, mean = 'mean relative abundance', median = 'median relative abundance',
             max = 'maximum relative abundance', prevalence = 'prevalence') )
  }
  R        <- length(feat)
  has_rest <- other && any(means[-feat] > 0)


  #--------------------------------------------------
  # Their values in each sample with counts: percent, or centred clr.
  #--------------------------------------------------
  pc  <- if (norm == 'clr') ah_pseudocount(counts, pseudocount) else 0
  seg <- rep(-1L, p)
  seg[feat] <- seq_len(R) - 1L
  res <- .Call(
    C_comp_bar_segments, counts, margin, seg, R + has_rest,
    if (has_rest) R else -1L, keep - 1L, if (norm == 'clr') seg else NULL,
    R, as.double(pc), cpus )

  V <- if (norm == 'clr') res$clr - rowMeans(res$clr) else 100 * res$proportions
  if (has_rest) V <- rbind(V, 100 * res$proportions[R + 1L, ])


  #--------------------------------------------------
  # The samples' order: by `clust`, then by group; or the groups.
  #--------------------------------------------------
  g <- cb_groups(groups, data, n, snames)
  m <- length(keep)

  d_name <- NULL
  if (!is.null(dm)) {
    d      <- ah_dm(dm, n, snames, keep)
    d_name <- plot_title(dm, 'the given distances')
  }

  base   <- seq_len(m)
  hc_s   <- NULL
  if (!group_means && clust != 'none' && m >= 3) {
    if (is.null(dm)) {
      mm     <- ah_metric(metric)
      d_name <- mm$name
      d      <- ah_beta(counts, mm$id, margin, pseudocount, cpus)
      if (m < n) d <- cb_dist_subset(d, keep)
    }
    o    <- ah_order(d, clust, cpus)
    base <- o$order
    hc_s <- o$hclust
  }

  panels <- NULL
  ord    <- base
  if (!is.null(g)) {
    codes <- as.integer(g)[keep]
    ord   <- base[order(codes[base])]   # stable: keeps `base` within groups
    runs  <- rle(codes[ord])
    lev   <- levels(g)
    panels <- list(
      lengths = runs$lengths,
      labels  = ifelse(is.na(lev), 'NA', lev)[runs$values] )
  }
  samples <- keep[ord]

  cnames <- if (is.null(snames)) as.character(samples) else as.character(snames[samples])
  V      <- V[, ord, drop = FALSE]

  if (group_means) {
    gi <- rep(seq_along(panels$lengths), panels$lengths)
    V  <- vapply(
      seq_along(panels$lengths),
      function (k) rowMeans(V[, gi == k, drop = FALSE]),
      double(nrow(V)) )
    V  <- matrix(V, ncol = length(panels$lengths))
    cnames <- panels$labels
  }


  #--------------------------------------------------
  # The colour scale, and the features' order on it.
  #--------------------------------------------------
  sc <- ah_scale(V, col_scale, zlim, col)
  Z  <- sc$z

  base_f <- seq_len(R)
  hc_f   <- NULL
  if (clust != 'none' && R >= 3) {
    zf <- Z[seq_len(R), , drop = FALSE]
    zf[is.na(zf)] <- sc$breaks[[1]]   # zeros on the log scale: its bottom
    rownames(zf) <- fnames[feat]
    o  <- ah_order(stats::dist(zf), clust, cpus)
    base_f <- o$order
    hc_f   <- o$hclust
  }
  rows <- c(base_f, if (has_rest) R + 1L)
  V    <- V[rows, , drop = FALSE]
  Z    <- Z[rows, , drop = FALSE]
  fdrawn <- fnames[feat[base_f]]
  rnames <- c(fdrawn, if (has_rest) make.unique(c(fdrawn, 'Other'))[[R + 1L]])
  dimnames(V) <- list(rnames, cnames)
  dimnames(Z) <- list(rnames, cnames)


  #--------------------------------------------------
  # The bars: groups and annotations above, feature groups at the left.
  #--------------------------------------------------
  strips <- list()
  if (!is.null(g)) {
    gtitle <- if (!is.null(data) && is.character(groups) && length(groups) == 1) groups else 'Group'
    gf     <- g[samples]
    if (group_means) gf <- gf[!duplicated(as.integer(gf))]
    strips[[1]] <- ah_strip(gf, gtitle, factor = TRUE)
  }
  strips <- c(strips, ah_annotations(annotations, data, n, snames, samples, if (group_means) panels))

  fstrip <- NULL
  if (!is.null(feature_groups)) {
    fg  <- cb_feature_groups(feature_groups, fnames, p, !is.null(dn[[3L - margin]]))
    lev <- attr(fg, 'levels_order')
    v   <- fg[feat[base_f]]
    fstrip <- ah_strip(factor(v, levels = lev[lev %in% v]), 'Feature group', factor = TRUE)
    if (has_rest) fstrip$col <- c(fstrip$col, NA)
  }


  #--------------------------------------------------
  # Draw.
  #--------------------------------------------------
  how <- if (group_means) 'columns are group means'
         else ah_order_name(clust, d_name, !is.null(g) && clust != 'none', m)

  ah_draw(
    Z = Z, V = if (cell_values) V, sc = sc, panels = if (!group_means) panels,
    group_labels = if (group_means) NULL else panels$labels,
    strips = strips, fstrip = fstrip,
    hc_s = if (dendrogram && is.null(panels)) hc_s,
    s_leaf = if (!is.null(hc_s)) match(seq_len(m), base),
    hc_f = if (dendrogram) hc_f, f_leaf = if (!is.null(hc_f)) match(seq_len(R), base_f),
    sub = paste0(chosen, '; ', how), legend = legend, key = key, args = args )

  invisible(list(
    values = V, features = fdrawn, samples = samples, breaks = sc$breaks,
    col = sc$col, hclust_samples = hc_s, hclust_features = hc_f ))
}



# `v` checked as one of `choices`, for argument `arg`.
ah_choice <- function (v, arg, choices) {
  if (!is.character(v) || length(v) != 1 || is.na(v) || !v %in% choices)
    stop('`', arg, '` must be one of ', paste0('"', choices, '"', collapse = ', '), '.', call. = FALSE)
  v
}


# `zlim` (from `...`): NULL, or two increasing finite numbers (above 0 on
# the log scale).
ah_zlim <- function (zlim, col_scale) {
  if (is.null(zlim)) return (NULL)
  ok <- is.numeric(zlim) && length(zlim) == 2 && all(is.finite(zlim)) && zlim[[1]] < zlim[[2]]
  if (ok && col_scale %in% c('log', 'sqrt')) ok <- zlim[[1]] >= 0
  if (ok && col_scale == 'log') ok <- zlim[[1]] > 0
  if (!ok)
    stop(
      '`zlim` must be two increasing numbers',
      if (col_scale == 'log') ', the first above 0' else if (col_scale == 'sqrt') ', at least 0',
      '.', call. = FALSE )
  as.double(zlim)
}


# The clr's pseudocount, by the shared rule, without its warning about
# zeros (as composition_barplot()).
ah_pseudocount <- function (counts, pseudocount) {
  what <- 'the clr'
  if (is.null(pseudocount))
    withCallingHandlers(
      log_pseudocount(counts, NULL, what, constant_ok = TRUE),
      warning = function (w) {
        if (grepl('^Zeros detected', conditionMessage(w))) invokeRestart('muffleWarning')
      } )
  else log_pseudocount(counts, pseudocount, what, constant_ok = TRUE)
}


# Each feature's ranking statistic over the samples `keep` (of `n`):
# its mean proportion, or from C_feature_prevalence(), the median or
# maximum proportion, or the fraction of samples where it is present.
ah_rank_stat <- function (counts, margin, rank, keep, n, means, cpus) {
  if (rank == 'mean') return (means)
  grp <- rep(-1L, n)
  grp[keep] <- 0L
  k <- .Call(C_feature_prevalence, counts, margin, NORM_PERCENT, grp, 1L, 0, numeric(0), cpus)
  switch(
    rank,
    median     = as.vector(k$median),
    max        = as.vector(k$max),
    prevalence = as.vector(k$n_present) / length(keep) )
}


# The metric `metric` (match_metric()'s list), which must not need a tree.
ah_metric <- function (metric) {
  mm <- match_metric(metric, div = 'beta')
  if (isTRUE(mm$phylo) || any(c('tree', 'taxa_dm') %in% mm$params))
    stop(
      sprintf('`metric = "%s"` needs a tree: give its distances as `dm` instead, ', mm$id),
      sprintf('such as dm = %s(counts, tree).', mm$id), call. = FALSE )
  mm
}


# beta_div()'s distances of `metric` (an ID) between all samples, with
# `pseudocount` for metrics that take one.
ah_beta <- function (counts, metric, margin, pseudocount, cpus) {
  beta_div(counts, metric, margin = margin, pseudocount = pseudocount, cpus = cpus)
}


# The distances of `dm` between the samples `keep` of `counts` (n samples
# named `snames`, or NULL): matched by labels when both have them, else by
# position.
ah_dm <- function (dm, n, snames, keep) {

  if (!inherits(dm, 'dist'))
    stop('`dm` must be a distance matrix (a `dist`).', call. = FALSE)
  size <- attr(dm, 'Size', exact = TRUE)
  lab  <- attr(dm, 'Labels', exact = TRUE)
  if (anyNA(dm))
    stop('`dm` must not contain NA distances.', call. = FALSE)

  if (!is.null(snames) && !is.null(lab)) {
    idx <- match(snames[keep], lab)
    if (anyNA(idx))
      stop(
        sprintf('%d sample%s of `counts` %s no distances in `dm`: %s',
          sum(is.na(idx)), if (sum(is.na(idx)) == 1) '' else 's',
          if (sum(is.na(idx)) == 1) 'has' else 'have', name_list(snames[keep][is.na(idx)])),
        call. = FALSE )
  }
  else {
    if (size != n)
      stop(sprintf('`dm` has %d samples, but `counts` has %d.', size, n), call. = FALSE)
    idx <- keep
  }

  if (identical(as.integer(idx), seq_len(size))) return (dm)
  ah_dist_subset(dm, idx)
}


# The distances of `d` between its elements `idx` (in any order), as a
# dist: element (i, j) of the result is element (idx[i], idx[j]) of `d`.
ah_dist_subset <- function (d, idx) {
  n   <- attr(d, 'Size', exact = TRUE)
  m   <- length(idx)
  ij  <- which(lower.tri(matrix(0, m, m)), arr.ind = TRUE)
  a   <- idx[ij[, 2]]
  b   <- idx[ij[, 1]]
  lo  <- pmin(a, b)
  hi  <- pmax(a, b)
  k   <- n * (lo - 1) - lo * (lo - 1) / 2 + hi - lo
  lab <- attr(d, 'Labels', exact = TRUE)
  structure(
    as.vector(d)[k], Size = m, Labels = if (!is.null(lab)) lab[idx],
    Diag = FALSE, Upper = FALSE, method = attr(d, 'method', exact = TRUE),
    class = class(d) )
}


# The order that `clust` (not 'none') gives the elements of `d`, as
# dist_clust_order() finds it, and for a linkage method its hclust() tree.
# Returns list(order, hclust).
ah_order <- function (d, clust, cpus) {
  if (clust %in% c('pcoa', 'none')) {
    # Identical elements (all distances 0) have no PCoA axis: pcoa() warns,
    # and their order is kept.
    o <- withCallingHandlers(
      dist_clust_order(d, clust, cpus),
      warning = function (w) {
        if (grepl('eigenvalues are > 0', conditionMessage(w))) invokeRestart('muffleWarning')
      } )
    return (list(order = o, hclust = NULL))
  }
  if (is_similarity(d)) {
    a <- attributes(d)
    d <- 1 - d
    attributes(d) <- a
  }
  dd <- d
  class(dd) <- 'dist'
  hc <- stats::hclust(dd, method = clust)
  list(order = hc$order, hclust = hc)
}


# How the samples were ordered, for the subtitle.
ah_order_name <- function (clust, d_name, grouped, m) {
  if (clust == 'none' || m < 3) return ('samples in input order')
  nm  <- sub(' (Dissimilarity|Distance)$', '', d_name)
  how <- if (clust == 'pcoa') sprintf('samples ordered by %s PCoA axis 1', nm)
         else sprintf('samples clustered by %s (%s linkage)', nm, clust)
  if (grouped) how <- paste(how, 'within groups')
  how
}



# The values `V` on the colour scale: list(z (log10, sqrt or percent, or
# clr; zeros NA on the log scale; clamped to the scale), breaks, col, at
# (the key's tick positions, in z's units), labels (theirs), zero (whether
# the key has a separate "0" box), title (the key's)).
ah_scale <- function (V, col_scale, zlim, col) {

  pal <- if (!is.null(col)) col
         else if (col_scale == 'clr') grDevices::hcl.colors(65, 'Blue-Red 3')
         else grDevices::hcl.colors(64, 'YlOrRd', rev = TRUE)
  k   <- length(pal)
  fin <- V[is.finite(V)]

  if (col_scale == 'log') {
    nz <- fin[fin > 0]
    lo <- if (!is.null(zlim)) zlim[[1]] else if (length(nz)) 10 ^ floor(log10(min(nz))) else 0.1
    hi <- if (!is.null(zlim)) zlim[[2]] else if (length(nz)) max(nz) else 100
    if (!(hi > lo)) hi <- lo * 10
    lim <- log10(c(lo, hi))
    z   <- V
    z[V > 0]   <- log10(V[V > 0])
    z[!(V > 0)] <- NA
    at  <- ah_log_ticks(lo, hi)
    labels <- ah_fmt_tick(at)
    at  <- log10(at)
  }
  else if (col_scale == 'sqrt') {
    lo  <- if (!is.null(zlim)) zlim[[1]] else 0
    hi  <- if (!is.null(zlim)) zlim[[2]] else max(c(fin, 0))
    if (!(hi > lo)) hi <- lo + 1
    lim <- sqrt(c(lo, hi))
    z   <- sqrt(V)
    at  <- pretty(c(lo, hi), 5)
    at  <- at[at >= lo & at <= hi]
    labels <- ah_fmt_tick(at)
    at  <- sqrt(at)
  }
  else {
    if (!is.null(zlim)) lim <- zlim
    else if (col_scale == 'clr') {
      top <- max(c(abs(fin), 0))
      if (!(top > 0)) top <- 1
      lim <- c(-top, top)
    }
    else {
      lim <- c(0, max(c(fin, 0)))
      if (!(lim[[2]] > 0)) lim[[2]] <- 1
    }
    z  <- V
    at <- pretty(lim, 5)
    at <- at[at >= lim[[1]] & at <= lim[[2]]]
    labels <- ah_fmt_tick(at)
  }

  z <- pmin(pmax(z, lim[[1]]), lim[[2]])
  list(
    z = z, breaks = seq(lim[[1]], lim[[2]], length.out = k + 1L), col = pal,
    at = at, labels = labels, zero = col_scale == 'log',
    title = if (col_scale == 'clr') 'clr' else '%' )
}


# Ticks of a log scale from `lo` to `hi`: the powers of 10 between them,
# or 1, 2 and 5 times them when fewer than 2 powers fit.
ah_log_ticks <- function (lo, hi) {
  e  <- seq(floor(log10(lo)), ceiling(log10(hi)))
  at <- 10 ^ e
  ok <- function (v) v[v >= lo * (1 - 1e-9) & v <= hi * (1 + 1e-9)]
  if (length(ok(at)) >= 2) return (ok(at))
  at <- ok(sort(c(at, 2 * at, 5 * at)))
  if (length(at) == 0) at <- c(lo, hi)
  at
}


# Tick labels: "0.01", "0.1", "1", "10", "100".
ah_fmt_tick <- function (at) {
  vapply(at, function (v) format(signif(v, 6), scientific = FALSE, trim = TRUE, drop0trailing = TRUE), '')
}


# Cell values: 2 significant digits ("0.012", "3.2", "2.0", "46", "100"),
# and "0".
ah_fmt_cell <- function (v) {
  out <- sub('\\.$', '', trimws(formatC(v, digits = 2, format = 'fg', flag = '#')))
  out[v == 0] <- '0'
  out[is.na(v)] <- ''
  out
}



# An annotation bar: one colour per column of `v` (a factor, or numbers).
# Returns list(col, title, labels, legend_col): the legend's entries.
ah_strip <- function (v, title, factor = FALSE) {
  if (!factor && is.numeric(v) && !is.factor(v)) {
    look <- ord_plot_look(list(f = NULL, values = as.double(v)), NULL, NULL)
    return (list(
      col = look$col, title = title, labels = look$legend,
      legend_col = look$legend_col ))
  }
  f <- if (is.factor(v)) v else factor(v)
  if (anyNA(f)) f <- addNA(f, ifany = TRUE)
  look <- ord_plot_look(list(f = f, values = NULL), NULL, NULL)
  list(col = look$col, title = title, labels = look$legend, legend_col = look$legend_col)
}


# The annotation bars from `annotations` (column names of `data`, or a data
# frame with one row per sample), for the drawn `samples` (positions among
# the n samples named `snames`). With `panels` (group means), one value per
# group, which every sample of the group must share.
ah_annotations <- function (annotations, data, n, snames, samples, panels) {

  if (is.null(annotations)) return (list())

  if (is.character(annotations) && is.null(dim(annotations))) {
    if (is.null(data))
      stop('`annotations` names columns, but `data` is not given.', call. = FALSE)
    if (!is.data.frame(data) && !is.matrix(data))
      stop('`data` must be a data.frame.', call. = FALSE)
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    bad  <- setdiff(annotations, names(data))
    if (length(bad))
      stop('`annotations` names columns that are not in `data`: ', name_list(bad), '.', call. = FALSE)
    df <- data[, annotations, drop = FALSE]
  }
  else if (is.data.frame(annotations)) {
    df <- annotations
  }
  else {
    stop('`annotations` must be column names of `data`, or a data frame.', call. = FALSE)
  }

  if (ncol(df) == 0) return (list())
  dn  <- if (.row_names_info(df) > 0) rownames(df) else NULL
  idx <- match_rows(snames, n, dn, nrow(df), ref = '`counts`', what = '`annotations`')
  df  <- df[idx[samples], , drop = FALSE]

  lapply(names(df), function (nm) {
    v <- df[[nm]]
    if (!is.atomic(v) || !is.null(dim(v)))
      stop('Column ', name_list(nm), ' of `annotations` must be a vector.', call. = FALSE)
    if (!is.null(panels)) {
      gi <- rep(seq_along(panels$lengths), panels$lengths)
      one <- vapply(seq_along(panels$lengths), function (k) {
        u <- unique(v[gi == k])
        length(u) == 1
      }, logical(1))
      if (!all(one))
        stop(
          'With `group_means = TRUE`, each annotation needs one value per group, but ',
          name_list(nm), ' varies within ', name_list(panels$labels[!one]), '.', call. = FALSE )
      v <- v[!duplicated(gi)]
    }
    ah_strip(v, nm)
  })
}



# Draws the heatmap: `Z` (the values on the colour scale, rows top-down)
# with the bars `strips` above it and `fstrip` at its left, the trees, the
# labels, the key and the legends, all sized in inches from the figure.
#   V             the values to print in the cells, or NULL;
#   sc            the colour scale (ah_scale());
#   panels        list(lengths, labels) of the groups' runs of columns, for
#                 the gaps between them, or NULL;
#   group_labels  the panels' labels beneath, or NULL;
#   hc_s, s_leaf  the samples' tree (or NULL), and each of its leaves'
#                 column;
#   hc_f, f_leaf  the features' tree (or NULL), and each of its leaves'
#                 row (counted from the top).
ah_draw <- function (
    Z, V, sc, panels, group_labels, strips, fstrip, hc_s, s_leaf, hc_f,
    f_leaf, sub, legend, key, args ) {

  R  <- nrow(Z)
  m  <- ncol(Z)
  xs <- seq_len(m)
  if (!is.null(panels)) xs <- xs + rep(seq_along(panels$lengths) - 1L, panels$lengths)
  W  <- max(xs)
  names_on <- m <= 60

  main <- plot_arg(args, 'main', 'Abundance Heatmap')
  sub  <- plot_arg(args, 'sub', sub)
  args <- plot_drop(args, c('main', 'sub', 'zlim'))

  old <- graphics::par('mai')
  on.exit(graphics::par(mai = old))

  fin <- graphics::par('fin')
  csi <- graphics::par('csi')
  lcex <- 0.7
  lh   <- csi * lcex * 1.25   # a legend line
  sh   <- 0.15                # a bar's height (or width)
  sgap <- 0.04
  bg   <- graphics::par('bg')
  if (identical(bg, 'transparent')) bg <- 'white'


  #--------------------------------------------------
  # Sizes, in inches.
  #--------------------------------------------------
  text_on <- function (s) is.character(s) && length(s) >= 1 && any(nzchar(s))
  if (text_on(sub)) {
    sw  <- graphics::strwidth(sub, 'inch', cex = 0.8)
    if (sw > 0.95 * fin[[1]])
      sub <- paste(strwrap(sub, width = max(20, floor(nchar(sub) * 0.95 * fin[[1]] / sw))), collapse = '\n')
  }
  nlines <- function (s) if (text_on(s)) length(strsplit(paste(s, collapse = '\n'), '\n')[[1]]) else 0
  titleH <- nlines(main) * csi * graphics::par('cex.main') * 1.15
  subH   <- nlines(sub) * csi * 0.8 * 1.15

  nS      <- length(strips)
  stripsH <- nS * (sh + sgap)
  treeS   <- if (!is.null(hc_s)) 0.6 else 0
  treeF   <- if (!is.null(hc_f)) 0.6 else 0
  fsw     <- if (!is.null(fstrip)) sh + sgap else 0

  top  <- 0.1 + titleH + subH + 0.1 + treeS + stripsH + 0.05
  ncex <- lcex
  namew <- if (names_on) max(graphics::strwidth(colnames(Z), 'inch', cex = ncex), 0) + 0.1 else 0.05
  grph  <- if (!is.null(group_labels)) csi * 0.8 * 1.2 + 0.05 else 0
  alw   <- if (nS) max(graphics::strwidth(vapply(strips, `[[`, '', 'title'), 'inch', cex = lcex)) + 0.1 else 0
  left  <- max(treeF + fsw + 0.05, alw, 0.1) + 0.1

  blocks <- list()
  if (!is.null(legend)) {
    blocks <- c(strips, if (!is.null(fstrip)) list(fstrip))
    blocks <- lapply(blocks, function (b) {
      b$w <- 0.12 + 0.08 + max(
        graphics::strwidth(b$labels, 'inch', cex = lcex),
        graphics::strwidth(b$title, 'inch', cex = lcex * 1.07, font = 2) - 0.2 ) + 0.15
      b$h <- lh * (1 + length(b$labels)) + 0.1
      b
    })
  }

  # Legends at the bottom: in rows across the figure.
  legh <- 0
  brow <- NULL
  if (identical(legend, 'bottom') && length(blocks)) {
    avail <- fin[[1]] - left - 0.1
    brow  <- integer(length(blocks))
    r <- 1L; used <- 0
    for (i in seq_along(blocks)) {
      if (used > 0 && used + blocks[[i]]$w > avail) { r <- r + 1L; used <- 0 }
      brow[[i]] <- r
      used <- used + blocks[[i]]$w
    }
    legh <- sum(vapply(split(blocks, brow), function (bb) max(vapply(bb, `[[`, 0, 'h')), 0)) + 0.1
  }
  bottom <- namew + grph + legh + 0.15

  pinH <- fin[[2]] - top - bottom
  rcex <- min(lcex, 0.9 * pinH / R / csi)
  rlw  <- max(graphics::strwidth(rownames(Z), 'inch', cex = rcex), 0) + 0.15

  # The key and the legends at the right: in columns, top-down from the
  # top of the bars.
  rblocks <- list()
  if (key) {
    keyH <- min(1.6, max(0.6, 0.5 * pinH))
    kw   <- 0.15 + 0.08 + max(graphics::strwidth(c(sc$labels, '0'), 'inch', cex = lcex)) + 0.2
    rblocks[[1]] <- list(
      key = TRUE, w = max(kw, graphics::strwidth(sc$title, 'inch', cex = lcex * 1.07, font = 2) + 0.1),
      h = lh + 0.05 + keyH + (if (sc$zero) 0.3 else 0) + 0.15, keyH = keyH )
  }
  if (identical(legend, 'right')) rblocks <- c(rblocks, blocks)
  ytop0 <- pinH + bottom + treeS + stripsH
  rcol  <- integer(length(rblocks))
  colw  <- numeric(0)
  if (length(rblocks)) {
    avail <- ytop0 - 0.1
    r <- 1L; used <- 0
    for (i in seq_along(rblocks)) {
      if (used > 0 && used + rblocks[[i]]$h > avail) { r <- r + 1L; used <- 0 }
      rcol[[i]] <- r
      used <- used + rblocks[[i]]$h
    }
    colw <- vapply(split(rblocks, rcol), function (bb) max(vapply(bb, `[[`, 0, 'w')), 0)
  }
  right <- rlw + sum(colw) + 0.1

  graphics::par(mai = c(bottom, left, top, right))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, W + 0.5), ylim = c(0.5, R + 0.5), xaxs = 'i', yaxs = 'i')

  X   <- function (v) graphics::grconvertX(v, 'inches', 'user')
  Y   <- function (v) graphics::grconvertY(v, 'inches', 'user')
  px0 <- graphics::grconvertX(0.5, 'user', 'inches')
  px1 <- graphics::grconvertX(W + 0.5, 'user', 'inches')
  py0 <- graphics::grconvertY(0.5, 'user', 'inches')
  py1 <- graphics::grconvertY(R + 0.5, 'user', 'inches')


  #--------------------------------------------------
  # The cells, and their values.
  #--------------------------------------------------
  heatmap_panel(Z, xs, sc$col, sc$breaks, args)

  if (!is.null(V)) {
    lab <- ah_fmt_cell(V)
    w1  <- max(graphics::strwidth(lab, 'inch', cex = 1), 0)
    vcex <- min(lcex, 0.9 * (px1 - px0) / W / max(w1, 1e-9), 0.8 * (py1 - py0) / R / csi)
    if (vcex < 0.4) {
      warning('The cells are too small to print their values: enlarge the plot, or draw fewer cells.', call. = FALSE)
    }
    else {
      bin <- .bincode(as.vector(Z), sc$breaks, TRUE, TRUE)
      cc  <- sc$col[bin]
      cc[is.na(cc)] <- bg
      rgb <- grDevices::col2rgb(cc) / 255
      dark <- colSums(rgb * c(0.299, 0.587, 0.114)) < 0.5
      graphics::text(
        rep(xs, each = R), rep(R:1, times = m), lab, cex = vcex,
        col = ifelse(dark, 'white', 'black'), xpd = NA )
    }
  }


  #--------------------------------------------------
  # Labels: features at the right, samples and groups beneath.
  #--------------------------------------------------
  graphics::text(X(px1 + 0.05), R:1, rownames(Z), adj = c(0, 0.5), cex = rcex, xpd = NA)
  if (names_on) {
    ncex <- min(lcex, 0.9 * (px1 - px0) / W / csi)
    graphics::text(xs, Y(py0 - 0.05), colnames(Z), srt = 90, adj = c(1, 0.5), cex = ncex, xpd = NA)
  }
  if (!is.null(group_labels)) {
    ends <- xs[cumsum(panels$lengths)]
    mids <- ends - (panels$lengths - 1) / 2
    graphics::text(mids, Y(py0 - namew - 0.05), group_labels, adj = c(0.5, 1), cex = 0.8, font = 2, xpd = NA)
  }


  #--------------------------------------------------
  # The bars, and the trees.
  #--------------------------------------------------
  for (k in seq_len(nS)) {
    yb <- py1 + 0.05 + (nS - k) * (sh + sgap)
    graphics::rect(xs - 0.5, Y(yb), xs + 0.5, Y(yb + sh), col = strips[[k]]$col, border = NA, xpd = NA)
    graphics::text(X(px0 - 0.05), Y(yb + sh / 2), strips[[k]]$title, adj = c(1, 0.5), cex = lcex, xpd = NA)
  }
  if (!is.null(fstrip)) {
    graphics::rect(
      X(px0 - sgap - sh), R:1 - 0.5, X(px0 - sgap), R:1 + 0.5,
      col = fstrip$col, border = NA, xpd = NA )
  }
  if (!is.null(hc_s))
    heatmap_tree(hc_s, xs[s_leaf], py1 + 0.05 + stripsH, treeS - 0.1)
  if (!is.null(hc_f))
    heatmap_tree(hc_f, R + 1 - f_leaf, px0 - fsw - 0.05, -(treeF - 0.1), horiz = TRUE)


  #--------------------------------------------------
  # Title, key and legends.
  #--------------------------------------------------
  ytitle <- py1 + 0.05 + stripsH + treeS + 0.1
  if (text_on(sub))
    graphics::text(
      mean(c(0.5, W + 0.5)), Y(ytitle), sub, adj = c(0.5, 0), cex = 0.8, xpd = NA )
  if (text_on(main))
    graphics::text(
      mean(c(0.5, W + 0.5)), Y(ytitle + subH + 0.05), main, adj = c(0.5, 0),
      cex = graphics::par('cex.main'), font = graphics::par('font.main'), xpd = NA )

  if (length(rblocks)) {
    xcol <- px1 + rlw + c(0, cumsum(colw))
    ycur <- rep(ytop0, length(colw))
    for (i in seq_along(rblocks)) {
      b <- rblocks[[i]]
      r <- rcol[[i]]
      if (isTRUE(b$key)) ah_draw_key(sc, xcol[[r]], ycur[[r]], b$keyH, lh, lcex, bg)
      else ah_draw_block(b, xcol[[r]], ycur[[r]], lh, lcex)
      ycur[[r]] <- ycur[[r]] - b$h
    }
  }

  if (!is.null(brow)) {
    ytop <- py0 - namew - grph - 0.1
    for (r in unique(brow)) {
      x <- px0
      for (i in which(brow == r)) {
        ah_draw_block(blocks[[i]], x, ytop, lh, lcex)
        x <- x + blocks[[i]]$w
      }
      ytop <- ytop - max(vapply(blocks[brow == r], `[[`, 0, 'h'))
    }
  }

  invisible()
}


# The colour key: its title, the scale from `sc$breaks[1]` (bottom) to the
# last break (top), its ticks, and on the log scale a separate box for 0.
# `x` and `ytop` (inches) are its top-left corner.
ah_draw_key <- function (sc, x, ytop, keyH, lh, lcex, bg) {
  X   <- function (v) graphics::grconvertX(v, 'inches', 'user')
  Y   <- function (v) graphics::grconvertY(v, 'inches', 'user')
  brk <- sc$breaks
  k   <- length(sc$col)
  graphics::text(X(x), Y(ytop - lh / 2), sc$title, adj = c(0, 0.5), cex = lcex * 1.07, font = 2, xpd = NA)
  y1 <- ytop - lh - 0.05
  y0 <- y1 - keyH
  yb <- y0 + (brk - brk[[1]]) / (brk[[k + 1L]] - brk[[1]]) * keyH
  graphics::rect(X(x), Y(yb[-(k + 1L)]), X(x + 0.15), Y(yb[-1L]), col = sc$col, border = NA, xpd = NA)
  graphics::rect(X(x), Y(y0), X(x + 0.15), Y(y1), xpd = NA)
  ya <- y0 + (sc$at - brk[[1]]) / (brk[[k + 1L]] - brk[[1]]) * keyH
  graphics::segments(X(x + 0.15), Y(ya), X(x + 0.2), Y(ya), xpd = NA)
  graphics::text(X(x + 0.23), Y(ya), sc$labels, adj = c(0, 0.5), cex = lcex, xpd = NA)
  if (sc$zero) {
    zb <- y0 - 0.3
    graphics::rect(X(x), Y(zb), X(x + 0.15), Y(zb + 0.15), col = bg, xpd = NA)
    graphics::text(X(x + 0.23), Y(zb + 0.075), '0', adj = c(0, 0.5), cex = lcex, xpd = NA)
  }
  invisible()
}


# A legend block: its title (bold), then a box and a label per entry.
# `x` and `ytop` (inches) are its top-left corner.
ah_draw_block <- function (b, x, ytop, lh, lcex) {
  X <- function (v) graphics::grconvertX(v, 'inches', 'user')
  Y <- function (v) graphics::grconvertY(v, 'inches', 'user')
  graphics::text(X(x), Y(ytop - lh / 2), b$title, adj = c(0, 0.5), cex = lcex * 1.07, font = 2, xpd = NA)
  yc <- ytop - lh * (seq_along(b$labels) + 0.5)
  graphics::rect(X(x), Y(yc - 0.06), X(x + 0.12), Y(yc + 0.06), col = b$legend_col, border = 'grey40', xpd = NA)
  graphics::text(X(x + 0.2), Y(yc), b$labels, adj = c(0, 0.5), cex = lcex, xpd = NA)
  invisible()
}
