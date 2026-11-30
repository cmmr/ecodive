# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The robustness and vulnerability of an association network, written from
# the papers cited below. The implementations (Yuan et al.'s scripts and
# ggClusterNet, unlicensed; igraph, GPL) were run for their outputs only;
# none of their source was read. See plans/network_roles.md and
# src/network_robustness.c.



#' Network vulnerability
#'
#' How much each feature holds an association network together: the drop
#' in the network's global efficiency when the feature is removed
#' (Gol'dshtein et al. 2004), as Yuan et al. (2021) report it for microbial
#' co-occurrence networks. The network's vulnerability is the largest drop.
#'
#' @param net  An association network from [assoc_network()].
#'
#' @param lengths  The length of a path: `'hops'` (the default), its number
#'        of edges, as Yuan et al. (2021) and ggClusterNet count it; or
#'        `'distance'`, the sum of its edges' lengths \eqn{d} (the
#'        `distance` column of `net$edges`), as [assoc_network()]'s shortest
#'        paths.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @return A data frame of class
#'   `c("ecodive_network_vulnerability", "data.frame")`, one row per feature
#'   of `net` (in its order), with `feature` and `vulnerability` (`NA` for a
#'   feature without edges). Attributes: `method`
#'   (`"assoc_network_vulnerability"`), `efficiency` (\eqn{E}, the global
#'   efficiency of the network), `vulnerability` (the network's: the
#'   largest of the features'), `lengths`, and `display` (the title; see
#'   [ecodive_display]).
#'
#'   `plot()` draws the most vulnerable features as a dot chart.
#'
#' @details
#' Only the features with at least one edge are taken as the network, as in
#' the networks of Yuan et al. (2021) and MENAP, which hold only linked
#' features. Of those \eqn{N} nodes:
#'
#' * **Global efficiency** (Latora & Marchiori 2001):
#'   \deqn{E = \frac{1}{N(N - 1)} \sum_{i \ne j} \frac{1}{d_{ij}},}
#'   where \eqn{d_{ij}} is the length of the shortest path between \eqn{i}
#'   and \eqn{j}, and pairs with no path add 0 (igraph's
#'   `global_efficiency()` of the network without its isolated features).
#' * **Vulnerability** of node \eqn{i}: \eqn{V_i = (E - E_{-i}) / E}, where
#'   \eqn{E_{-i}} is the efficiency of the network without \eqn{i} and its
#'   edges, over its own \eqn{N - 1} nodes (as ggClusterNet's
#'   `info.centrality.vertex()`). A node whose removal splits the network
#'   has a large \eqn{V_i}; one whose removal shortens no path (by leaving
#'   fewer pairs to average over) can have \eqn{V_i < 0}.
#'
#' With `lengths = 'distance'`, an edge of length \eqn{d = 0} (\eqn{r = 1})
#' isn't used, as by [assoc_network()]'s shortest paths.
#'
#' **Size.** Each of the \eqn{N} removals runs a search from every node in
#' the removed node's component: \eqn{O(N^2 (N + E))} time for \eqn{E}
#' edges in all, split over `cpus` threads. 1,000 nodes with 5,000 edges
#' take about 10 seconds on 4 threads.
#'
#' **Differences from ggClusterNet** (2.00, `Vulnerability.micro()`): it
#' takes a phyloseq object and builds its own network; this function takes
#' any network from [assoc_network()].
#'
#' @references
#' Latora, V., & Marchiori, M. (2001). Efficient behavior of small-world
#' networks. *Physical Review Letters*, 87, 198701.
#'
#' Gol'dshtein, V., Koganov, G. A., & Surdutovich, G. I. (2004).
#' Vulnerability and hierarchy of complex networks. arXiv:cond-mat/0409298.
#'
#' Yuan, M. M., Guo, X., Wu, L., Zhang, Y., Xiao, N., Ning, D., et al.
#' (2021). Climate warming enhances microbial network complexity and
#' stability. *Nature Climate Change*, 11, 343–348.
#'
#' @seealso [assoc_network()], [assoc_network_robustness()].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:6]   <- basis[, 2:6]   + basis[, 1]
#'     basis[, 12:15] <- basis[, 12:15] + basis[, 11]
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 60, 20,
#'       dimnames = list(NULL, paste0('OTU', 1:20)) )
#'     net <- assoc_network(sparcc(counts, n_draws = 10))
#'
#'     v <- assoc_network_vulnerability(net)
#'     v
#'     plot(v)
#'
assoc_network_vulnerability <- function (net, lengths = 'hops', cpus = n_cpus()) {

  network_check(net)
  lengths <- network_choice(lengths, c('hops', 'distance'), 'lengths')
  validate_cpus()

  feats <- net$nodes$feature
  e     <- net$edges
  if (lengths == 'distance') e <- e[e$distance > 0, , drop = FALSE]
  g     <- network_linked(feats, e$from, e$to)
  n     <- length(g$nodes)

  vul <- rep(NA_real_, length(feats))
  eff <- 0
  if (n >= 2L) {
    len <- if (lengths == 'hops') rep(1, nrow(e)) else as.double(e$distance)
    res <- .Call(
      C_network_efficiency, n, g$from - 1L, g$to - 1L, len, lengths == 'hops', cpus )
    eff   <- res[[1]] / (n * (n - 1))
    eff_i <- if (n > 2L) res[[2]] / ((n - 1) * (n - 2)) else rep(0, n)
    vul[g$nodes] <- (eff - eff_i) / eff
  }

  res <- data.frame(feature = feats, vulnerability = vul, stringsAsFactors = FALSE)
  class(res) <- c('ecodive_network_vulnerability', 'data.frame')
  attr(res, 'method')        <- 'assoc_network_vulnerability'
  attr(res, 'efficiency')    <- eff
  attr(res, 'vulnerability') <- if (all(is.na(vul))) NA_real_ else max(vul, na.rm = TRUE)
  attr(res, 'lengths')       <- lengths
  set_display(res, title = title_of('Vulnerability', display_title(net)))
}



#' Network robustness
#'
#' How well an association network withstands the loss of its features:
#' features are removed at random (or the most connected ones first), and
#' after each removal the share of features that survive, the share in the
#' largest connected component, and the natural connectivity are measured,
#' as Yuan et al. (2021) and the MENAP, iNAP and ggClusterNet pipelines do.
#'
#' @param net  An association network from [assoc_network()].
#'
#' @param counts  The count table the network was estimated from, with the
#'        features' names. Each feature's **mean relative abundance** (its
#'        share of each sample's total, averaged over the samples) weights
#'        its associations. Needed when `weighted = TRUE`.
#'
#' @param removal  Which features go first: `'random'` (the default), in
#'        random order; or targeted, in a fixed order: `'degree'` or
#'        `'betweenness'` (the highest centrality in `net$nodes` first, ties
#'        in the network's order), or `'keystone'` (the keystone features,
#'        those whose Zi-Pi `role` in `net$nodes` is not peripheral, by
#'        decreasing within-module degree; then the others by decreasing
#'        degree).
#'
#' @param fractions  The shares of the features removed: numbers from 0 to
#'        1. Default `seq(0.05, 1, by = 0.05)`.
#'
#' @param n_draws  How many random orders. Default `100`, as Yuan et al.
#'        (2021). Ignored for targeted removal, which has one order.
#'
#' @param weighted  If `TRUE` (the default), a feature's associations are
#'        weighted by its partners' mean relative abundances (Yuan et al.'s
#'        `abundance.weighted = TRUE`); if `FALSE`, unweighted, and `counts`
#'        isn't needed.
#'
#' @param margin  If your samples are in the matrix's rows, set to `1L`
#'        (the default). If they are in columns, set to `2L`. Ignored when
#'        `counts` has a non-matrix class (phyloseq, rbiom, ...).
#'
#' @param natural_connectivity  Whether to compute the natural
#'        connectivity, the costly measure (see **Size**). Default `TRUE`;
#'        with `FALSE`, its columns are `NA`.
#'
#' @param seed  An integer seed for the random orders. Default `0L`.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @return A data frame of class
#'   `c("ecodive_network_robustness", "data.frame")`, one row per value of
#'   `fractions` (in increasing order), with `fraction`, `n_removed`, and
#'   the mean and standard deviation over the draws of each measure:
#'   `surviving`, `surviving_sd`, `lcc_fraction`, `lcc_fraction_sd`,
#'   `natural_connectivity` and `natural_connectivity_sd` (standard
#'   deviations are `NA` for targeted removal).
#'
#'   Attributes: `method` (`"assoc_network_robustness"`), `removal`,
#'   `weighted` and `n_draws` (1 for targeted removal); `robustness` (the
#'   area under the surviving fraction's curve, see **Details**);
#'   `robustness_half` (the surviving fraction with half the features
#'   removed, Yuan et al.'s robustness, when `fractions` has 0.5); `draws`
#'   (a matrix of each draw's surviving fraction: one row per fraction,
#'   one column per draw); and `display` (the title; see
#'   [ecodive_display]).
#'
#'   `plot()` draws the three curves.
#'
#' @details
#' Only the features with at least one edge are taken as the network, as in
#' the networks of Yuan et al. (2021) and MENAP, which hold only linked
#' features. Of those \eqn{N} nodes, \eqn{k = } `round(f * N)` (R's
#' rounding, as the references') are removed for each fraction \eqn{f}.
#'
#' * **Surviving fraction** (Montesinos-Navarro et al. 2017; Yuan et al.
#'   2021): after the removal, a remaining node \eqn{i} goes extinct when
#'   \eqn{\sum_j b_j r_{ij} \le 0}, the sum over the remaining nodes \eqn{j}
#'   linked to \eqn{i}, with \eqn{r_{ij}} the edge's association and
#'   \eqn{b_j} the mean relative abundance of \eqn{j} (or 1 when `weighted
#'   = FALSE`). So a node goes extinct when it has lost all its edges, or
#'   when its negative associations outweigh its positive ones. Extinctions
#'   don't cascade. The surviving fraction is the number of remaining nodes
#'   that don't go extinct, over \eqn{N}.
#' * **Largest component fraction**: the size of the largest connected
#'   component of the remaining nodes, over \eqn{N}.
#' * **Natural connectivity** (Wu et al. 2010) of the remaining nodes:
#'   \eqn{\ln(\frac{1}{M} \sum_i e^{\lambda_i})}, where \eqn{\lambda_i} are
#'   the \eqn{M} eigenvalues of their binary adjacency matrix (as
#'   ggClusterNet's attack curves; unlike `natural_connectivity` in
#'   [assoc_network()]'s `global`, it is neither weighted nor normalised).
#'   `NA` when no nodes remain.
#'
#' **Random removal.** Each draw takes one random order of the \eqn{N}
#' nodes, from its own random stream, and each fraction removes the first
#' \eqn{k} nodes of it. So one draw's curves are monotone, and results are
#' the same for any `cpus`.
#'
#' **Robustness index**: the area under the mean surviving fraction against
#' the fraction removed, by the trapezoidal rule over \eqn{[0, 1]}: from no
#' node removed to all removed (both computed, whether or not they are in
#' `fractions`).
#'
#' **Size.** Each draw takes \eqn{O(F (N + E))} time for \eqn{F} fractions
#' and \eqn{E} edges, and draws are split over `cpus` threads. Natural
#' connectivity adds the eigenvalues of each remaining component, dense,
#' \eqn{O(k^3)} for \eqn{k} nodes, for every fraction and draw: with the
#' defaults, a network of 1,000 nodes and 5,000 edges takes about a minute
#' on 4 threads (a second without natural connectivity), and one of 300
#' nodes a few seconds.
#'
#' **Differences from Yuan et al.'s scripts and ggClusterNet**
#' (`rand.remov.once()`, whose outputs were compared on given removals):
#'
#' * They draw each fraction's removals independently, rather than as the
#'   beginnings of one order per draw; each fraction's mean is the same in
#'   expectation.
#' * Given the whole matrix of associations, they count features without
#'   edges among the \eqn{N} nodes, where they are always extinct; here
#'   they are left out.
#' * Targeted removal follows `net$nodes` (degrees and betweenness are not
#'   recomputed as nodes are removed).
#'
#' @references
#' Montesinos-Navarro, A., Hiraldo, F., Tella, J. L., & Blanco, G. (2017).
#' Network structure embracing mutualism–antagonism continuums increases
#' community robustness. *Nature Ecology & Evolution*, 1, 1661–1669.
#'
#' Wu, J., Barahona, M., Tan, Y.-J., & Deng, H.-Z. (2010). Natural
#' connectivity of complex networks. *Chinese Physics Letters*, 27, 078902.
#'
#' Yuan, M. M., Guo, X., Wu, L., Zhang, Y., Xiao, N., Ning, D., et al.
#' (2021). Climate warming enhances microbial network complexity and
#' stability. *Nature Climate Change*, 11, 343–348.
#'
#' @seealso [assoc_network()], [assoc_network_vulnerability()].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:6]   <- basis[, 2:6]   + basis[, 1]
#'     basis[, 12:15] <- basis[, 12:15] - basis[, 11]
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 60, 20,
#'       dimnames = list(NULL, paste0('OTU', 1:20)) )
#'     net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)
#'
#'     rob <- assoc_network_robustness(net, counts, n_draws = 20)
#'     rob
#'     plot(rob)
#'
assoc_network_robustness <- function (
    net, counts = NULL, removal = 'random', fractions = seq(0.05, 1, by = 0.05),
    n_draws = 100L, weighted = TRUE, margin = 1L, natural_connectivity = TRUE,
    seed = 0L, cpus = n_cpus() ) {

  network_robustness_core(
    net = net, counts = counts, removal = removal, fractions = fractions,
    n_draws = n_draws, weighted = weighted, margin = margin,
    natural_connectivity = natural_connectivity, seed = seed, cpus = cpus )
}



# assoc_network_robustness(), with an internal hook: `orders`, a matrix of
# removal orders (one column per draw, of the linked features' positions in
# net$nodes, 1-based), replacing the random ones (for exact comparisons
# with other software).
network_robustness_core <- function (
    net, counts = NULL, removal = 'random', fractions = seq(0.05, 1, by = 0.05),
    n_draws = 100L, weighted = TRUE, margin = 1L, natural_connectivity = TRUE,
    seed = 0L, cpus = n_cpus(), orders = NULL ) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  network_check(net)
  removal <- network_choice(removal, c('random', 'degree', 'betweenness', 'keystone'), 'removal')

  if (!is.numeric(fractions) || length(fractions) < 1L || anyNA(fractions) ||
      any(fractions < 0) || any(fractions > 1))
    stop('`fractions` must be numbers from 0 to 1.', call. = FALSE)
  fractions <- sort(unique(as.double(fractions)))

  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > 1e7)
    stop('`n_draws` must be a whole number from 1 to 1e7.', call. = FALSE)
  n_draws <- as.integer(n_draws)

  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted))
    stop('`weighted` must be TRUE or FALSE.', call. = FALSE)

  if (!is.logical(natural_connectivity) || length(natural_connectivity) != 1L ||
      is.na(natural_connectivity))
    stop('`natural_connectivity` must be TRUE or FALSE.', call. = FALSE)

  validate_seed()
  validate_cpus()

  feats <- net$nodes$feature
  e     <- net$edges
  g     <- network_linked(feats, e$from, e$to)
  n     <- length(g$nodes)
  if (n == 0L) stop('The network has no edges.', call. = FALSE)


  #--------------------------------------------------------
  # Each linked feature's weight: its mean relative abundance.
  #--------------------------------------------------------
  b <- rep(1, n)
  if (weighted) {
    if (is.null(counts))
      stop(
        '`weighted = TRUE` needs `counts`, the table the network was made ',
        'from, for the features\' mean relative abundances.', call. = FALSE )
    ab <- feature_mean_rel(counts, margin, cpus)
    if (is.null(ab$features) || !all(feats[g$nodes] %in% ab$features))
      stop(
        '`counts` must have every feature of the network that has edges, ',
        'with the same names.', call. = FALSE )
    b <- ab$mean[match(feats[g$nodes], ab$features)]
  }


  #--------------------------------------------------------
  # Removal orders: random (in C), or one targeted order.
  #--------------------------------------------------------
  if (removal != 'random') {
    nd  <- net$nodes[g$nodes, , drop = FALSE]
    key <- switch(
      removal,
      degree      = list(-nd$degree),
      betweenness = list(-nd$betweenness),
      keystone    = {
        if (is.null(nd$role) || all(is.na(nd$within_module)))
          stop(
            '`removal = "keystone"` needs the Zi-Pi roles of a network made ',
            'with `clusters = "greedy"`.', call. = FALSE )
        ks <- !is.na(nd$role) & nd$role != 'peripheral'
        list(!ks, ifelse(ks, -nd$within_module, 0), -nd$degree)
      } )
    orders  <- matrix(do.call(order, c(key, list(seq_len(n)))), ncol = 1L)
    n_draws <- 1L
  }
  else if (!is.null(orders)) {
    orders  <- matrix(match(orders, g$nodes), nrow = n)
    n_draws <- ncol(orders)
  }

  # The numbers removed: those asked for, and none and all (for the area).
  k_frac <- as.integer(round(fractions * n))
  k_all  <- sort(unique(c(0L, k_frac, n)))
  nc     <- natural_connectivity

  res <- .Call(
    C_network_robustness, n, g$from - 1L, g$to - 1L,
    as.double(pmin(pmax(e$association, -1), 1)), as.double(b), k_all,
    if (is.null(orders)) NULL else orders - 1L, n_draws, seed, nc, cpus )

  idx  <- match(k_frac, k_all)
  surv <- res[[1]][idx, , drop = FALSE]
  lcc  <- res[[2]][idx, , drop = FALSE]
  nat  <- if (nc) res[[3]][idx, , drop = FALSE] else matrix(NA_real_, length(idx), n_draws)
  nat[is.nan(nat)] <- NA_real_

  row_sd <- function (m) if (n_draws < 2L) rep(NA_real_, nrow(m)) else apply(m, 1L, stats::sd)
  out <- data.frame(
    fraction                = fractions,
    n_removed               = k_frac,
    surviving               = rowMeans(surv),
    surviving_sd            = row_sd(surv),
    lcc_fraction            = rowMeans(lcc),
    lcc_fraction_sd         = row_sd(lcc),
    natural_connectivity    = rowMeans(nat),
    natural_connectivity_sd = row_sd(nat) )

  # The robustness index: the area under the mean surviving fraction, over
  # [0, 1], from no node removed to all removed.
  xs   <- c(0, fractions, 1)
  ys   <- rowMeans(res[[1]])[match(c(0L, k_frac, n), k_all)]
  keep <- !duplicated(xs)
  xs   <- xs[keep]
  ys   <- ys[keep]
  area <- sum(diff(xs) * (ys[-1] + ys[-length(ys)]) / 2)

  half <- which(abs(fractions - 0.5) < 1e-12)

  class(out) <- c('ecodive_network_robustness', 'data.frame')
  attr(out, 'method')     <- 'assoc_network_robustness'
  attr(out, 'removal')    <- removal
  attr(out, 'weighted')   <- weighted
  attr(out, 'n_draws')    <- n_draws
  attr(out, 'robustness') <- area
  if (length(half)) attr(out, 'robustness_half') <- out$surviving[[half[[1]]]]
  attr(out, 'draws') <- unname(surv)
  set_display(out, title = title_of('Robustness', display_title(net)))
}



# Stops unless `net` is a network from assoc_network().
network_check <- function (net) {
  if (!inherits(net, 'ecodive_network') || !is.list(net) ||
      !is.data.frame(net$nodes) || !is.data.frame(net$edges))
    stop('`net` must be a network from assoc_network().', call. = FALSE)
  invisible(net)
}


# The features with edges, as positions in `feats` (in its order), and the
# edges between them as 1-based positions among those.
network_linked <- function (feats, from, to) {
  nodes <- which(feats %in% c(from, to))
  list(nodes = nodes, from = match(from, feats[nodes]), to = match(to, feats[nodes]))
}


# Each feature's mean relative abundance (its share of each sample's total,
# averaged over the samples with a non-zero total), prevalence (samples it
# is in) and names.
feature_mean_rel <- function (counts, margin = 1L, cpus = n_cpus()) {

  validate_counts()
  validate_margin()

  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals) && !is.logical(vals) || !all(is.finite(vals)) || any(vals < 0))
    stop('`counts` must have non-negative, finite values.', call. = FALSE)
  remove('vals')

  res <- .Call(C_feature_rel_stats, counts, margin, cpus)
  dn  <- switch(
    get_matrix_package(counts),
    base   = dimnames(counts),
    slam   = counts$dimnames,
    Matrix = counts@Dimnames )
  f   <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
  s   <- if (length(dn[[margin]]))      as.character(dn[[margin]])
  list(
    features  = f,
    samples   = s,
    mean      = res[[1]],
    n_present = res[[2]],
    totals    = res[[3]] )
}



# The header lines of the two results' print().
network_vulnerability_label <- function (x) {
  title <- plot_title(x, 'Vulnerability')
  eff   <- attr(x, 'efficiency', exact = TRUE)
  v     <- attr(x, 'vulnerability', exact = TRUE)
  if (is.null(eff) || is.null(v) || !'vulnerability' %in% names(x)) return (title)
  top <- if (is.na(v)) 'none' else x$feature[which(x$vulnerability == v)[1]]
  c(title, sprintf(
    'Global efficiency %s; vulnerability %s (%s)',
    plot_num(eff), plot_num(v), top ))
}

network_robustness_label <- function (x) {
  title <- plot_title(x, 'Robustness')
  rob   <- attr(x, 'robustness', exact = TRUE)
  if (is.null(rob)) return (title)
  rm  <- attr(x, 'removal', exact = TRUE)
  nd  <- attr(x, 'n_draws', exact = TRUE)
  hf  <- attr(x, 'robustness_half', exact = TRUE)
  c(title, sprintf(
    '%s removal%s; robustness index %s%s',
    plot_cap(rm), if (identical(rm, 'random')) sprintf(' (%d draws)', nd) else '',
    plot_num(rob),
    if (is.null(hf)) '' else sprintf(', surviving at half removed %s', plot_num(hf)) ))
}



#' Plot network robustness or vulnerability
#'
#' Draws a result of [assoc_network_robustness()] or
#' [assoc_network_vulnerability()].
#'
#' @param x  A result of [assoc_network_robustness()] or
#'        [assoc_network_vulnerability()].
#'
#' @param which  For robustness: which curves to draw, one or more of
#'        `'surviving'`, `'lcc_fraction'` and `'natural_connectivity'`
#'        (default all three, side by side).
#'
#' @param n_features  For vulnerability: how many of the most vulnerable
#'        features to draw. Default `30`.
#'
#' @param ...  Passed on to [graphics::plot()] or [graphics::dotchart()],
#'        such as `main` or `col`.
#'
#' @details
#' **Robustness**: each measure's mean over the draws against the fraction
#' of features removed, with a band of \eqn{\pm 1} standard deviation (for
#' random removal). The subtitle gives the robustness index.
#'
#' **Vulnerability**: the features' vulnerabilities, largest first, as a
#' dot chart. The subtitle gives the network's global efficiency.
#'
#' Titles are the results' (see [ecodive_display]).
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     basis[, 2:6] <- basis[, 2:6] + basis[, 1]
#'     counts <- matrix(rpois(1200, exp(basis + 4)), 60, 20,
#'                      dimnames = list(NULL, paste0('OTU', 1:20)))
#'     net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)
#'     plot(assoc_network_robustness(net, counts, n_draws = 20))
#'     plot(assoc_network_vulnerability(net))
#'
plot.ecodive_network_robustness <- function (
    x, which = c('surviving', 'lcc_fraction', 'natural_connectivity'), ... ) {

  args  <- list(...)
  cols  <- c('surviving', 'lcc_fraction', 'natural_connectivity')
  if (!is.character(which) || length(which) < 1L || anyNA(which) || !all(which %in% cols))
    stop('`which` must name one or more of ', paste0('"', cols, '"', collapse = ', '), '.', call. = FALSE)
  which <- unique(which)
  labs  <- c(
    surviving = 'Surviving fraction', lcc_fraction = 'Largest component fraction',
    natural_connectivity = 'Natural connectivity' )

  title <- plot_arg(args, 'main', plot_title(x, 'Robustness'))
  args  <- plot_drop(args, 'main')
  sub   <- sprintf('Robustness index %s', plot_num(attr(x, 'robustness', exact = TRUE)))
  multi <- length(which) > 1L
  if (multi) {
    old <- graphics::par(mfrow = c(1L, length(which)), oma = c(0, 0, 2.5, 0))
    on.exit(graphics::par(old))
  }

  df <- as.data.frame(unclass(x))
  for (w in which) {
    m  <- df[[w]]
    s  <- df[[paste0(w, '_sd')]]
    ok <- !is.na(m)
    lo <- m - ifelse(is.na(s), 0, s)
    hi <- m + ifelse(is.na(s), 0, s)
    yl <- range(c(lo[ok], hi[ok], 0), finite = TRUE)
    if (!all(is.finite(yl))) yl <- c(0, 1) # nocov: the 0 keeps range() finite
    plot_do(graphics::plot, args, list(
      x = df$fraction, y = m, type = 'n', xlim = c(0, 1), ylim = yl,
      xlab = 'Fraction of features removed', ylab = labs[[w]],
      main = if (multi) labs[[w]] else title,
      sub  = if (w == which[[1]]) sub else NULL ))
    if (any(ok & !is.na(s)))
      graphics::polygon(
        c(df$fraction[ok], rev(df$fraction[ok])), c(lo[ok], rev(hi[ok])),
        col = grDevices::adjustcolor(PLOT_MUTED, 0.3), border = NA )
    graphics::lines(df$fraction[ok], m[ok], lwd = 2, col = plot_arg(args, 'col', PLOT_HIGHLIGHT))
    graphics::points(df$fraction[ok], m[ok], pch = 19, cex = 0.6, col = plot_arg(args, 'col', PLOT_HIGHLIGHT))
  }
  if (multi) graphics::mtext(title, side = 3, outer = TRUE, line = 0.5, font = 2, cex = 1.2)

  invisible(x)
}



#' @rdname plot.ecodive_network_robustness
#' @export
plot.ecodive_network_vulnerability <- function (x, n_features = 30, ...) {

  args <- list(...)
  if (!is.numeric(n_features) || length(n_features) != 1L || is.na(n_features) || n_features < 1)
    stop('`n_features` must be at least 1.', call. = FALSE)

  df <- as.data.frame(unclass(x))
  df <- df[!is.na(df$vulnerability), , drop = FALSE]
  df <- df[order(-df$vulnerability, seq_len(nrow(df))), , drop = FALSE]
  df <- df[seq_len(min(nrow(df), n_features)), , drop = FALSE]
  if (nrow(df) == 0L) stop('No feature has a vulnerability: the network has no edges.', call. = FALSE)

  v <- rev(df$vulnerability)
  names(v) <- rev(df$feature)
  plot_do(graphics::dotchart, plot_dot_args(args), list(
    x = v, pch = 19, color = PLOT_HIGHLIGHT, xlab = 'Vulnerability',
    main = plot_title(x, 'Vulnerability') ))
  graphics::title(sub = plot_arg(args, 'sub', sprintf(
    'Global efficiency %s', plot_num(attr(x, 'efficiency', exact = TRUE)) )))
  invisible(x)
}
