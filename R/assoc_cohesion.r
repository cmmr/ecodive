# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Cohesion (Herren & McMahon 2017), written from the paper and the
# documentation of their script (CohesionScript v1.1, GPL-2), whose outputs
# settled its details; none of its code was read. See
# plans/network_roles.md and src/assoc_cohesion.c.



#' Cohesion
#'
#' Two numbers per sample that summarise how connected its community is
#' (Herren & McMahon 2017): **positive cohesion** and **negative
#' cohesion**, the sums of each feature's relative abundance times its
#' positive, or negative, **connectedness** (its average null-corrected
#' correlation with the other features). Used as predictors of community
#' turnover and stability.
#'
#' @param counts  A numeric matrix of count data (samples \eqn{\times}
#'        features). Typically contains absolute abundances (integer
#'        counts), although proportions are also accepted. Herren & McMahon
#'        advise against rarefying it first: rarefying weakens
#'        correlations.
#'
#' @param x  Associations to use instead of the null-corrected
#'        correlations: a result of an association method, such as
#'        [sparcc()], [rho_p()] or [spiec_easi_mb()], or a symmetric matrix
#'        with the features' names, over the same features as `counts`
#'        (matched by name; features missing from `x` are dropped with a
#'        warning). Its values are used as they are (the script's "custom
#'        correlation matrix", which bypasses the null model). Default
#'        `NULL`: the null model's corrected correlations.
#'
#' @param null_model  How the null model shuffles the data: `'taxa_shuffle'`
#'        (the default, the paper's) permutes each other feature's values
#'        across the samples; `'row_shuffle'` permutes, in each sample, the
#'        other features' non-zero values among them (zeros stay). Herren & McMahon found the row
#'        shuffle better for even samples, and the taxa shuffle better when
#'        some features make up more than 20% of the community.
#'
#' @param n_draws  How many shuffles per feature. Default `200`, as the
#'        paper's.
#'
#' @param persistence  Keep only the features present in more than
#'        `ceiling(persistence * n)` of the \eqn{n} samples (the script's
#'        `pers.cutoff` and rule). Default `0.05`, the paper's. Its README
#'        suggests features in at least 5 to 10 samples.
#'
#' @param min_abundance  Also keep only the features whose mean relative
#'        abundance is at least this. Default `0`: no abundance filter.
#'
#' @param margin  If your samples are in the matrix's rows, set to `1L`
#'        (the default). If they are in columns, set to `2L`. Ignored when
#'        `counts` has a non-matrix class (phyloseq, rbiom, ...).
#'
#' @param seed  An integer seed for the null model's shuffles. Default `0L`.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @return A data frame of class `c("ecodive_cohesion", "data.frame")`, one
#'   row per sample (in the order of `counts`), with `sample`, `positive`
#'   and `negative` (`NA` for a sample without counts). Attributes:
#'
#'   * `method`: `"assoc_cohesion"`.
#'   * `connectedness`: a data frame of the kept features, with `feature`,
#'     `positive` and `negative`.
#'   * `null_model`: `"taxa_shuffle"`, `"row_shuffle"`, or `"custom"` when
#'     `x` was given; and `n_draws` (with the null model).
#'   * `dropped`: the features left out, by the filters or (with `x`) for
#'     missing from `x`.
#'   * `display`: the title (see [ecodive_display]).
#'
#'   `plot()` draws negative against positive cohesion.
#'
#' @details
#' As Herren & McMahon's paper describes it, and their script's outputs
#' show:
#'
#' 1. **Relative abundances** \eqn{a_{ki}}: each sample's counts over its
#'    total, of all features. Samples whose total is 0 are left out (their
#'    cohesion is `NA`).
#' 2. **Filters**: the features present in more than `ceiling(persistence
#'    * n)` samples, with mean relative abundance at least `min_abundance`,
#'    are kept. Their relative abundances stay those of step 1.
#' 3. **Observed correlations** \eqn{r_{ij}}: Pearson's, over the samples,
#'    between the kept features' relative abundances.
#' 4. **Null model**: for each focal feature \eqn{i}, `n_draws` times, the
#'    other features are shuffled (`null_model`) and their correlations
#'    with \eqn{i} computed; \eqn{i}'s own values are kept. The expected
#'    correlation \eqn{e_{ij}} is the median over the draws (as
#'    [stats::median()]: the mean of the two middle values for an even
#'    `n_draws`), and the corrected correlation is \eqn{c_{ij} = r_{ij} -
#'    e_{ij}}. With `x`, \eqn{c_{ij}} are its values instead.
#' 5. **Connectedness** of feature \eqn{i}: the mean of its positive
#'    \eqn{c_{ij}} over \eqn{j \ne i} (positive connectedness), and the mean
#'    of its negative ones (negative connectedness); 0 when there are none.
#'    A feature with the same relative abundance in every sample has no
#'    correlations, and connectedness 0.
#' 6. **Cohesion** of sample \eqn{k}: \eqn{\sum_i a_{ki} \cdot} positive
#'    connectedness, and \eqn{\sum_i a_{ki} \cdot} negative connectedness,
#'    over the kept features.
#'
#' Each draw's random numbers come from its own stream, so results are the
#' same for any `cpus`.
#'
#' **Size.** The null model takes time \eqn{O(p^2 n \cdot} `n_draws`\eqn{)}
#' for \eqn{p} kept features and \eqn{n} samples, split over `cpus` threads:
#' 500 features over 100 samples with 200 draws take about 10 seconds on 4
#' threads (the script's README gives 30 to 60 minutes). Only the kept features' relative
#' abundances are held as a dense matrix.
#'
#' **Caveats** (from the script's README): time series sampled at high
#' frequency (daily, say) may not leave enough time between samples for
#' real changes in abundance, and autocorrelation can inflate correlations;
#' and samples from sites that share few features can give spurious
#' correlations.
#'
#' **Differences from the script** (CohesionScript v1.1):
#'
#' * Medians are of exact draws from seeded streams, so results are
#'   reproducible (the script uses R's random numbers, and its README asks
#'   users to set a seed "before each randomization").
#' * `min_abundance` is an addition, as the README suggests.
#'
#' **Same names in other packages.** igraph's `cohesion()` is a different
#' measure: a graph's vertex connectivity.
#'
#' @references
#' Herren, C. M., & McMahon, K. D. (2017). Cohesion: a method for
#' quantifying the connectivity of microbial communities. *The ISME
#' Journal*, 11, 2426–2438.
#'
#' @seealso [assoc_network()], [sparcc()].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(40 * 15), 40, 15)
#'     basis[, 2:5] <- basis[, 2:5] + basis[, 1]
#'     counts <- matrix(
#'       rpois(600, exp(basis + 4)), 40, 15,
#'       dimnames = list(paste0('S', 1:40), paste0('OTU', 1:15)) )
#'
#'     coh <- assoc_cohesion(counts, n_draws = 50)
#'     coh
#'     attr(coh, 'connectedness')
#'     plot(coh)
#'
#'     # SparCC correlations instead of the null model
#'     assoc_cohesion(counts, x = sparcc(counts, n_draws = 10))
#'
assoc_cohesion <- function (
    counts, x = NULL, null_model = 'taxa_shuffle', n_draws = 200L,
    persistence = 0.05, min_abundance = 0, margin = 1L, seed = 0L,
    cpus = n_cpus() ) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  null_model <- network_choice(null_model, c('taxa_shuffle', 'row_shuffle'), 'null_model')

  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > 1e6)
    stop('`n_draws` must be a whole number from 1 to 1e6.', call. = FALSE)
  n_draws <- as.integer(n_draws)

  if (!is.numeric(persistence) || length(persistence) != 1L || is.na(persistence) ||
      persistence < 0 || persistence > 1)
    stop('`persistence` must be a single number from 0 to 1.', call. = FALSE)

  if (!is.numeric(min_abundance) || length(min_abundance) != 1L || is.na(min_abundance) ||
      min_abundance < 0 || min_abundance > 1)
    stop('`min_abundance` must be a single number from 0 to 1.', call. = FALSE)

  validate_seed()
  validate_cpus()

  st <- feature_mean_rel(counts, margin, cpus)
  D  <- length(st$mean)
  ns <- length(st$totals)
  feats <- if (is.null(st$features)) as.character(seq_len(D)) else st$features
  smps  <- if (is.null(st$samples))  as.character(seq_len(ns)) else st$samples
  used  <- st$totals > 0
  n     <- sum(used)
  if (n < 3L) stop('`counts` must have at least 3 samples with counts.', call. = FALSE)


  #--------------------------------------------------------
  # Filters.
  #--------------------------------------------------------
  keep <- st$n_present > ceiling(persistence * n) & st$mean >= min_abundance

  cmat <- NULL
  if (!is.null(x)) {
    cmat <- cohesion_input(x)
    miss <- keep & !feats %in% rownames(cmat)
    if (any(miss)) {
      warning(
        sum(miss), ' feature', if (sum(miss) > 1L) 's' else '', ' of `counts` ',
        if (sum(miss) > 1L) 'are' else 'is', ' missing from `x` and ',
        if (sum(miss) > 1L) 'were' else 'was', ' dropped.', call. = FALSE )
      keep <- keep & !miss
    }
  }
  if (sum(keep) < 2L)
    stop('Fewer than two features pass the filters.', call. = FALSE)


  #--------------------------------------------------------
  # Corrected correlations.
  #--------------------------------------------------------
  rel <- .Call(C_feature_rel_dense, counts, margin, which(keep) - 1L, cpus)
  ru  <- rel[used, , drop = FALSE]

  if (is.null(cmat)) {
    r <- suppressWarnings(stats::cor(ru))
    r[is.na(r)] <- 0
    e <- .Call(C_cohesion_null, ru, if (null_model == 'taxa_shuffle') 1L else 2L,
               n_draws, seed, -1L, cpus)
    cc <- r - e
  }
  else {
    k  <- feats[keep]
    cc <- cmat[k, k, drop = FALSE]
    cc[is.na(cc)] <- 0
  }
  diag(cc) <- 0


  #--------------------------------------------------------
  # Connectedness (column i: focal feature i), and cohesion.
  #--------------------------------------------------------
  side_mean <- function (v) if (length(v)) mean(v) else 0
  pos <- apply(cc, 2L, function (v) side_mean(v[v > 0]))
  neg <- apply(cc, 2L, function (v) side_mean(v[v < 0]))

  coh_pos <- coh_neg <- rep(NA_real_, ns)
  coh_pos[used] <- as.vector(ru %*% pos)
  coh_neg[used] <- as.vector(ru %*% neg)

  res <- data.frame(sample = smps, positive = coh_pos, negative = coh_neg, stringsAsFactors = FALSE)
  class(res) <- c('ecodive_cohesion', 'data.frame')
  attr(res, 'method') <- 'assoc_cohesion'
  attr(res, 'connectedness') <- data.frame(
    feature = feats[keep], positive = unname(pos), negative = unname(neg),
    stringsAsFactors = FALSE )
  attr(res, 'null_model') <- if (is.null(cmat)) null_model else 'custom'
  if (is.null(cmat)) attr(res, 'n_draws') <- n_draws
  attr(res, 'dropped') <- feats[!keep]
  set_display(res, title = 'Cohesion')
}



# The associations `x` of assoc_cohesion(), as a square matrix with the
# features' names; dissimilarities are refused.
cohesion_input <- function (x) {

  if (inherits(x, 'dist')) {
    info <- feature_assoc_info(dist_metric_of(x))
    if (!is.null(info) && identical(info$kind, 'dissimilarity'))
      stop(
        '`x` is from ', info$id, '(), a dissimilarity, not an association ',
        'on a correlation scale.', call. = FALSE )
    m <- as.matrix(x)
  }
  else m <- x

  if (!is.matrix(m) || !is.numeric(m) || nrow(m) != ncol(m) ||
      is.null(rownames(m)) || !identical(rownames(m), colnames(m)))
    stop(
      '`x` must be an association result or a square numeric matrix with ',
      'the features\' names as row and column names.', call. = FALSE )
  m
}



# The header lines of print().
cohesion_label <- function (x) {
  title <- plot_title(x, 'Cohesion')
  conn  <- attr(x, 'connectedness', exact = TRUE)
  if (is.null(conn)) return (title)
  nm <- attr(x, 'null_model', exact = TRUE)
  c(title, sprintf(
    '%d features kept, %d dropped; %s',
    nrow(conn), length(attr(x, 'dropped', exact = TRUE)),
    if (identical(nm, 'custom')) 'associations given'
    else sprintf('null model: %s, %d draws', gsub('_', ' ', nm), attr(x, 'n_draws', exact = TRUE)) ))
}



#' Plot cohesion
#'
#' Draws a result of [assoc_cohesion()]: each sample's negative cohesion
#' against its positive cohesion.
#'
#' @param x  A result of [assoc_cohesion()].
#'
#' @param groups  Optional: a vector with one value per sample (in the order
#'        of `x`) that colours the points. Used only for drawing.
#'
#' @param labels  Whether to label the points with the samples' names.
#'        Default `FALSE`.
#'
#' @param legend  Where to put the legend of `groups`: a keyword such as
#'        `"topright"` (the default), or `NULL` for none.
#'
#' @param ...  Passed on to [graphics::plot()], such as `main` or `pch`.
#'
#' @details The title is the result's (see [ecodive_display]); the subtitle
#'   gives the number of features.
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(600, 20), 40, 15,
#'                      dimnames = list(NULL, paste0('OTU', 1:15)))
#'     coh <- assoc_cohesion(counts, n_draws = 20)
#'     plot(coh, groups = rep(c('a', 'b'), each = 20))
#'
plot.ecodive_cohesion <- function (x, groups = NULL, labels = FALSE, legend = 'topright', ...) {

  args   <- list(...)
  legend <- plot_legend_pos(legend)
  df     <- as.data.frame(unclass(x), stringsAsFactors = FALSE)

  col <- PLOT_HIGHLIGHT
  lev <- NULL
  if (!is.null(groups)) {
    if (length(groups) != nrow(df))
      stop('`groups` must have one value per sample.', call. = FALSE)
    g   <- as.factor(groups)
    lev <- levels(g)
    col <- plot_palette(length(lev))[as.integer(g)]
  }

  ok  <- !is.na(df$positive)
  conn <- attr(x, 'connectedness', exact = TRUE)
  plot_do(graphics::plot, args, list(
    x = df$positive[ok], y = df$negative[ok], pch = 19,
    col = if (length(col) > 1L) col[ok] else col,
    xlab = 'Positive cohesion', ylab = 'Negative cohesion',
    main = plot_title(x, 'Cohesion'),
    sub  = if (is.null(conn)) NULL else sprintf('%d features', nrow(conn)) ))

  if (isTRUE(labels) && any(ok))
    plot_label(df$positive[ok], df$negative[ok], df$sample[ok], col = 'black', pos = 3, cex = 0.75)
  if (!is.null(legend) && !is.null(lev))
    plot_legend(legend, lev, plot_palette(length(lev)), pch = 19)

  invisible(x)
}
