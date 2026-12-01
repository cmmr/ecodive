# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The CoDa-dendrogram, written from Egozcue & Pawlowsky-Glahn (2005) and
# Pawlowsky-Glahn & Egozcue (2011, open access), and checked against the
# outputs of compositions::CoDaDendrogram() (GPL >= 2), whose code was not
# read. See plans/coda_dendrogram.md.


#' CoDa-Dendrogram
#'
#' Draws the balances of a sequential binary partition of the features as a
#' dendrogram (Egozcue & Pawlowsky-Glahn 2005; Pawlowsky-Glahn & Egozcue
#' 2011). For each balance it shows where the partition splits the features,
#' the balance's mean, its variance, and optionally box plots of its
#' distribution, for all samples or for several groups at once.
#'
#' The plot is drawn at once, and a table of the balances is returned
#' invisibly.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features, see
#'        `margin`), or proportions, or an object of one of the types in
#'        **Input Types**. Counts, proportions and the output of
#'        [replace_zeros()] are all accepted.
#'
#' @param basis  The partition, as a sequential binary partition: a
#'        \eqn{(D - 1) \times D} matrix of `1`, `-1` and `0`, one row per
#'        balance (`1` for the numerator's features, `-1` for the
#'        denominator's), as [ilr()] takes it. Columns are matched to the
#'        features by name when both have names. The rows may come in any
#'        order, but they must nest: one row splits every feature, and each
#'        group of two or more features is split by exactly one other row.
#'        Row names name the balances. An orthonormal basis that is not an
#'        SBP has no tree, and is an error. Give `basis` or `tree`, not both.
#'
#' @param tree  The partition, as a `phylo` object whose tips include every
#'        feature: each internal node is one balance, its first child (in
#'        `tree$edge`) the numerator, as in [philr()]. The tree is pruned to
#'        the features and resolved as [philr()] does it (see **The tree**
#'        there). `NULL` (the default) uses the tree inside `counts` (a
#'        phyloseq, rbiom or TreeSummarizedExperiment object, or
#'        `attr(counts, 'tree')`) when it has one; `FALSE`, or `NULL` with no
#'        tree to be found, clusters the features instead (see **The
#'        partition**).
#'
#' @param groups  The samples' groups, overlaid in one colour each: the name
#'        of a column of `data`, or a vector with one value per sample
#'        (matched to the samples by name when both are named). Default
#'        `NULL`: all samples together.
#'
#' @param data  A data frame of sample metadata, with one row per sample
#'        (matched by row name, else in order), when `groups` names one of
#'        its columns.
#'
#' @param pseudocount  Added to every value before taking logs. `NULL` (the
#'        default) adds nothing when `counts` has no zeros, and otherwise
#'        uses half the smallest non-zero value, with a warning. See
#'        **Pseudocount**.
#'
#' @param limits  The interval \eqn{(-u, u)} that every balance's axis
#'        stands for, as `c(-u, u)`. Default `NULL`: \eqn{u} is the largest
#'        absolute 5% or 95% quantile of any balance (in any group), rounded
#'        up to a round number by [pretty()]. Means and quantiles beyond the
#'        limits are drawn at the axis' end, with an open circle.
#'
#' @param type  `"boxplot"` (the default) draws, on each balance's axis, a
#'        box from the first to the third quartile, whiskers to the 5% and
#'        95% quantiles, and a tick at the median. `"mean"` draws the
#'        partition, means and variances only.
#'
#' @param horiz  `TRUE` (the default) draws the paper's orientation: the
#'        features as rows, labelled on the left, the balances' axes
#'        vertical and their variances horizontal, growing to the right.
#'        `FALSE` draws compositions' orientation: the features along the
#'        bottom (the numerator side on the right), the axes horizontal and
#'        the variances vertical, growing upwards.
#'
#' @param labels  Whether to label the features: `TRUE` (the default),
#'        `FALSE`, or a number, to label only the first that many (from the
#'        numerator end).
#'
#' @param legend  Where to put the legend of the groups: one of
#'        `"topright"` (the default), `"topleft"`, `"bottomright"`, ...
#'        (as [graphics::legend()] takes them), or `NULL` for none.
#'
#' @param col  The colours: one per group, in the order of the groups'
#'        levels (or named by level), else one for everything. Default
#'        `NULL`: the palette of ecodive's other plots for groups, and the
#'        foreground colour without.
#'
#' @param ...  Passed to [graphics::plot.default()]: `main`, `sub`, `xlab`,
#'        `ylab`, `cex`, ...
#'
#' @return Invisibly, a `data.frame` with one row per balance (in preorder,
#'   the root first) and group (in level order), with columns
#'   * `balance`: the balance's name (see **The partition**);
#'   * `numerator`, `denominator`: its two groups of features, joined by
#'     `", "`;
#'   * `group`: the group (`NA` without `groups`);
#'   * `n`: the group's number of samples;
#'   * `mean`, `var`: the balance's mean and variance (divisor \eqn{n - 1};
#'     `NA` for a group of one sample);
#'   * `var_prop`: `var` as a share of the group's total variance, the sum
#'     of `var` over the balances;
#'   * `q05`, `q25`, `q50`, `q75`, `q95`: the balance's 5%, 25%, 50%, 75%
#'     and 95% quantiles ([stats::quantile()]'s type 7);
#'   * `x`, `y`: where the group's mean is drawn, in the plot's coordinates.
#'
#'   Attributes: `sbp`, the partition used (one row per balance, in the
#'   table's order, one column per feature); `limits`, the axes' \eqn{(-u,
#'   u)}; `layout_group`, the group that placed the axes (`NA` without
#'   groups); and `pseudocount`, the pseudocount used (`0` for none).
#'
#' @details
#' A sequential binary partition (SBP) splits the \eqn{D} features into two
#' groups, then splits each group in two, until every feature is on its own:
#' \eqn{D - 1} splits. Each split gives one **balance**, an ilr coordinate:
#' for a numerator group \eqn{G_+} of \eqn{r} features and a denominator
#' group \eqn{G_-} of \eqn{s},
#' \deqn{b = \sqrt{\frac{r s}{r + s}} \log \frac{(\prod_{j \in G_+}
#'   x_j)^{1/r}}{(\prod_{k \in G_-} x_k)^{1/s}},}
#' as computed by [ilr()] with `basis = sbp` and by [balance()]. Because the
#' balances are coordinates in an orthonormal basis, **their variances add
#' up to the total variance** of the composition (the sum of the variances
#' of its clr values, or of all its log-ratio variances divided by \eqn{D}).
#'
#' The CoDa-dendrogram (Pawlowsky-Glahn & Egozcue 2011, section 5) shows,
#' with `horiz = TRUE`:
#'
#' 1. **The partition**, as the links of a dendrogram. Each balance has a
#'    vertical **axis**, as long as it takes to join its two groups (its
#'    length means nothing). Every axis stands for the same interval
#'    \eqn{(-u, u)} (`limits`), \eqn{+u} at the numerator's end (the top),
#'    so marks on different axes can be compared by their place along
#'    them.
#' 2. **The mean** of each balance, where the axis meets the thick line
#'    leaving it.
#' 3. **The variance** of each balance, as the length of that thick line,
#'    which runs right to the axis of the balance above it (or, for the
#'    first balance, to the edge of the plot). The thick lines along any
#'    path from a feature to the right edge add up to at most the total
#'    variance, shown on the variance axis; a long line is a balance that
#'    explains much of the variance.
#' 4. Optionally (`type = "boxplot"`), **box plots** of each balance, on its
#'    axis, in the axis' \eqn{(-u, u)} scale.
#'
#' Features join their balance's axis by thin grey lines, which have no
#' meaning. With `horiz = FALSE`, the same plot is turned a quarter turn, as
#' compositions draws it: features along the bottom, the first balance at
#' the top, variances measured upwards.
#'
#' @section Groups:
#' With `groups`, each group's means, variances and box plots are drawn in
#' its colour on the same axes, as Pawlowsky-Glahn & Egozcue (2011, Figure
#' 1) overlay two groups. The axes are placed by **the group with the
#' largest total variance** (the paper plots "the most variable sample
#' first"), so its thick lines join the axes; the other groups' means sit
#' on the same axes, and their thick lines may stop short of the axis above
#' or run past it. Box plots of the groups stand side by side on each axis,
#' in level order. A group of one sample has a mean but no variance or box
#' plot (with a warning).
#'
#' To read it: a balance whose groups' means lie well apart while their
#' variances are similar may discriminate between the groups (check it with
#' a test, e.g. [alpha_ttest()] on the [balance()]); means that coincide
#' carry no information about the groups, even where the variances differ
#' (Pawlowsky-Glahn & Egozcue 2011, section 5).
#'
#' @section The partition:
#' The partition comes from, in order:
#'
#' * `basis`, an SBP given as a matrix. Its balances keep its row names,
#'   else they are named `b1`, `b2`, ... by their row.
#' * `tree`, or the tree inside `counts`: each internal node is a balance,
#'   named by the node labels when every node has a distinct one, as
#'   [philr()] names its coordinates (so the balances are `philr()`'s
#'   coordinates with uniform weights), else `n1`, `n2`, ... in the order of
#'   `philr()`'s columns. [philr()]'s weighted coordinates are not balances
#'   and are not drawn.
#' * Otherwise, **clustering**: Ward's method ([stats::hclust()]'s
#'   `"ward.D2"`) on the features' distances \eqn{\sqrt{\tau_{ij}}}, the
#'   square roots of their log-ratio variances ([vlr()], with the same
#'   pseudocount), which are Euclidean distances between the features'
#'   sample-centred log values. Each merge is a balance, its second branch
#'   (`merge[, 2]`) the numerator, as compositions' `CoDaDendrogram(mergetree
#'   =)` reads a merge, named `b1`, `b2`, ... in preorder. This is ecodive's
#'   choice: Pawlowsky-Glahn & Egozcue (2011, section 6) suggest choosing a
#'   partition with the help of the variation array ([variation_array()])
#'   and the biplot, and compositions' example clusters the features' clr
#'   values with Ward's method. A partition chosen with knowledge of the
#'   features (e.g. a phylogeny) is usually easier to interpret.
#'
#' The features are drawn in the partition's preorder, numerator first, so
#' that each balance's numerator lies above (with `horiz = FALSE`, to the
#' right of) its denominator.
#'
#' **Other packages**: compositions' `CoDaDendrogram()` draws the same plot
#' in the orientation of `horiz = FALSE`, with axes of \eqn{(-4, 4)} by
#' default (`limits = c(-4, 4)` here); its name is spelled differently, so
#' neither function masks the other.
#'
#' @inheritSection documentation Input Types
#' @inheritSection log_ratio_pseudocount_section Pseudocount
#'
#' @references
#' Egozcue, J. J., & Pawlowsky-Glahn, V. (2005). Groups of parts and their
#' balances in compositional data analysis. *Mathematical Geology*, 37,
#' 795–828. \doi{10.1007/s11004-005-7381-9}
#'
#' Pawlowsky-Glahn, V., & Egozcue, J. J. (2011). Exploring compositional
#' data with the CoDa-dendrogram. *Austrian Journal of Statistics*, 40,
#' 103–113. \doi{10.17713/ajs.v40i1&2.202}
#'
#' Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G., & Barceló-Vidal,
#' C. (2003). Isometric logratio transformations for compositional data
#' analysis. *Mathematical Geology*, 35, 279–300.
#' \doi{10.1023/A:1023818214614}
#'
#' Morton, J. T., Sanders, J., Quinn, R. A., et al. (2017). Balance trees
#' reveal microbial niche differentiation. *mSystems*, 2, e00162-16.
#' \doi{10.1128/mSystems.00162-16}
#'
#' @seealso [ilr()] and [balance()] for the balances; [philr()] for a
#'   tree's; [variation_array()] for choosing a partition; [tree_plot()] to
#'   draw values on a tree.
#'
#' @export
#' @examples
#'     # Six genera, partitioned by Ward clustering
#'     x <- ex_counts[, 1:6]
#'     coda_dendrogram(x, pseudocount = 1)
#'
#'     # A partition of your own, and two groups of samples
#'     sbp <- rbind(
#'       all     = c( 1,  1,  1, -1, -1, -1),
#'       left    = c( 1, -1, -1,  0,  0,  0),
#'       left_2  = c( 0,  1, -1,  0,  0,  0),
#'       right   = c( 0,  0,  0,  1, -1, -1),
#'       right_2 = c( 0,  0,  0,  0,  1, -1) )
#'     grp <- rep(c('A', 'B'), length.out = nrow(x))
#'     coda_dendrogram(x, sbp, groups = grp, pseudocount = 1)
#'
#'     # Turned, as compositions draws it; the table of balances
#'     res <- coda_dendrogram(x, sbp, horiz = FALSE, type = 'mean', pseudocount = 1)
#'     res[, c('balance', 'mean', 'var', 'var_prop')]
#'
coda_dendrogram <- function (
    counts, basis = NULL, tree = NULL, groups = NULL, data = NULL,
    margin = 1L, pseudocount = NULL, limits = NULL,
    type = c('boxplot', 'mean'), horiz = TRUE, labels = TRUE,
    legend = 'topright', col = NULL, cpus = n_cpus(), ... ) {

  type  <- match.arg(type)
  if (!isTRUE(horiz) && !isFALSE(horiz))
    stop('`horiz` must be TRUE or FALSE.', call. = FALSE)
  n_lab <- plot_count(labels, 'labels')
  pos   <- plot_legend_pos(legend)
  lim   <- cd_limits(limits)

  if (!is.null(basis) && !is.null(tree) && !isFALSE(tree))
    stop('Give `basis` or `tree`, not both.', call. = FALSE)


  # The table, and the tree's partition (whose errors come before the
  # pseudocount's warning).
  info <- log_ratio_input(
    'a CoDa-dendrogram',
    check = function (features) {
      if (is.null(basis) && !is.null(tree) && !isFALSE(tree))
        philr_tree(tree, features) })
  D  <- info$D
  pc <- pseudocount
  fn <- info$features


  # The partition, as an SBP.
  if (!is.null(basis)) {
    sbp <- cd_basis_sbp(basis, D, fn)
    how <- 'given'
  }
  else if (!is.null(info$check)) {
    tr <- info$check
    warn_unrooted(tree)
    if (tr$n_poly > 0L)
      warning(
        sprintf(
          '`tree` has %d %s with more than two children; resolved with zero-length branches, as ape::multi2di(random = FALSE) does. Resolve the tree first to choose how.',
          tr$n_poly, if (tr$n_poly == 1L) 'node' else 'nodes' ),
        call. = FALSE )
    sbp <- sbp_from_phylo(tr$phylo)
    how <- 'from the tree'
  }
  else {
    v   <- vlr(counts, margin = margin, pseudocount = if (pc > 0) pc, cpus = cpus)
    hc  <- stats::hclust(sqrt(v), 'ward.D2')
    sbp <- sbp_from_hclust(hc$merge, D)
    how <- 'Ward clustering of log-ratio variances'
  }

  if (is.null(colnames(sbp)))
    colnames(sbp) <- if (!is.null(fn)) fn else as.character(seq_len(D))
  fn <- colnames(sbp)


  # Balances in preorder, numerator first. A nested SBP's basis is
  # orthonormal, so ilr()'s check is not needed: its coordinates are
  # ilr(counts, basis = sbp) to the last bit.
  rn  <- cd_renumber(sbp_tree(sbp))
  sbp <- sbp[rn$ord, , drop = FALSE]
  w   <- tree_walk(rn$phy)

  B <- .Call(
    C_log_ratio_coords, counts, margin, -1L, basis_csr(sbp_basis(sbp)), pc, cpus )
  if (margin == 2L) B <- t(B)


  # Statistics per group; the group that places the axes.
  g  <- cd_groups(info, groups, data)
  st <- lapply(g$idx, cd_stats, B = B)
  nk <- length(st)

  tot <- vapply(st, function (s) sum(s$var), 0)
  if (!any(!is.na(tot)))
    stop(
      if (is.null(g$f)) 'A CoDa-dendrogram needs at least 2 samples.'
      else 'A CoDa-dendrogram needs a group of at least 2 samples.', call. = FALSE )
  lay_k <- which.max(tot)

  one <- which(is.na(tot))
  if (length(one))
    warning(
      sprintf(
        '%s %s one sample: no variance or box plot is drawn for %s.',
        paste0('"', g$lev[one], '"', collapse = ', '),
        if (length(one) == 1L) 'has' else 'have',
        if (length(one) == 1L) 'it' else 'them' ),
      call. = FALSE )

  if (is.null(lim)) {
    q <- unlist(lapply(st, function (s) c(s$q[1L, ], s$q[5L, ])))
    m <- max(abs(q))
    lim <- if (m > 0) c(-1, 1) * max(pretty(c(0, m))) else c(-1, 1)
  }
  u <- lim[[2L]]


  # The layout: leaves' rows, axes' spans and heights.
  lay <- cd_layout(w, D, st[[lay_k]]$mean, st[[lay_k]]$var, u)


  # Each group's mean on each axis.
  at <- lapply(st, function (s) cd_at(s$mean, lay, u))


  # Draw.
  nm <- rownames(sbp)
  pal <- cd_colours(g, col)
  cd_draw(
    lay = lay, st = st, at = at, g = g, pal = pal, lay_k = lay_k, u = u,
    fn = fn, n_lab = n_lab, type = type, horiz = horiz, pos = pos, how = how,
    args = list(...) )


  # The table.
  num <- apply(sbp, 1L, function (r) paste(fn[r > 0], collapse = ', '))
  den <- apply(sbp, 1L, function (r) paste(fn[r < 0], collapse = ', '))
  out <- do.call(rbind, lapply(seq_len(nk), function (k) {
    s  <- st[[k]]
    h  <- lay$h
    xy <- if (horiz) list(h, at[[k]]) else list(at[[k]], h)
    data.frame(
      balance = nm, numerator = unname(num), denominator = unname(den),
      group = if (is.null(g$f)) NA_character_ else g$lev[[k]],
      n = s$n, mean = s$mean, var = s$var, var_prop = s$var / sum(s$var),
      q05 = s$q[1L, ], q25 = s$q[2L, ], q50 = s$q[3L, ], q75 = s$q[4L, ],
      q95 = s$q[5L, ], x = xy[[1L]], y = xy[[2L]],
      stringsAsFactors = FALSE ) }))
  nb  <- nrow(sbp)
  out <- out[order(rep(seq_len(nb), nk)), , drop = FALSE]
  rownames(out) <- NULL

  attr(out, 'sbp')          <- sbp
  attr(out, 'limits')       <- c(-u, u)
  attr(out, 'layout_group') <- if (is.null(g$f)) NA_character_ else g$lev[[lay_k]]
  attr(out, 'pseudocount')  <- pc
  invisible(out)
}



# Checks `limits`: NULL, or c(-u, u) with u > 0. Returns it as doubles.
cd_limits <- function (limits) {
  if (is.null(limits)) return (NULL)
  if (!is.numeric(limits) || length(limits) != 2L || !all(is.finite(limits)) ||
      !(limits[[2L]] > 0) || limits[[1L]] != -limits[[2L]])
    stop('`limits` must be NULL or c(-u, u), with u > 0.', call. = FALSE)
  as.double(limits)
}



# The SBP of `basis` (columns in the features' order), as checked by
# ilr_basis(); sbp_tree() checks that its rows nest. Unnamed rows are named
# b1, b2, ... by row.
cd_basis_sbp <- function (basis, D, features) {
  b <- ilr_basis(basis, D, features)
  if (!b$sbp)
    stop(
      '`basis` must be a sequential binary partition (a matrix of 1, -1 and 0): ',
      'an orthonormal basis has no tree to draw.', call. = FALSE )
  sbp <- sign(b$basis)
  if (is.null(rownames(basis))) rownames(sbp) <- paste0('b', seq_len(nrow(sbp)))
  sbp
}



#------------------------------------------------------------------------------
# Partitions as trees. sbp_tree() checks that the rows of `sbp` nest, and
# returns them as a phylo object: tip j is feature j, node D + r is row r,
# and each node's first child (in `edge`) is its numerator. tree_walk() then
# gives the preorder, the parents and the leaves' rows. sbp_from_phylo() and
# sbp_from_hclust() go the other way.
#------------------------------------------------------------------------------
sbp_tree <- function (sbp) {

  bad <- function (...) stop(
    '`basis` is not a sequential binary partition: ', ..., call. = FALSE )

  nb   <- nrow(sbp)
  D    <- ncol(sbp)
  pos  <- sbp > 0
  neg  <- sbp < 0
  supp <- pos | neg
  size <- rowSums(supp)

  root <- which(size == D)
  if (length(root) != 1L)
    bad(if (length(root)) 'more than one row' else 'no row', ' splits every feature.')

  # In a nested partition, a row is known by its first feature and its size.
  key <- paste(cd_first(supp), size)
  dup <- anyDuplicated(key)
  if (dup) bad(sprintf('rows %d and %d overlap.', match(key[[dup]], key), dup))

  # Each group: a feature, or the row whose features it holds.
  kid <- function (grp, side) {
    m <- rowSums(grp)
    f <- cd_first(grp)
    k <- match(paste(f, m), key)
    multi <- which(m > 1L)
    miss  <- multi[is.na(k[multi])]
    if (!length(miss)) {
      km   <- k[multi]
      miss <- multi[rowSums(supp[km, , drop = FALSE] != grp[multi, , drop = FALSE]) > 0L]
    }
    if (length(miss))
      bad(sprintf('no row splits the %s of row %d.', side, miss[[1L]]))
    ifelse(m == 1L, f, D + k)
  }
  ch <- rbind(kid(pos, 'numerator'), kid(neg, 'denominator'))

  # Every row but the root is split off by exactly one other.
  n_par <- tabulate(ch[ch > D] - D, nb)
  odd   <- which(n_par != (seq_len(nb) != root))
  if (length(odd)) bad(sprintf('row %d is not split off by exactly one other row.', odd[[1L]]))   # nocov

  edge <- cbind(rep(D + seq_len(nb), each = 2L), as.vector(ch))
  storage.mode(edge) <- 'integer'
  dimnames(edge) <- NULL
  structure(
    list(edge = edge, Nnode = nb, tip.label = as.character(seq_len(D))),
    class = 'phylo' )
}


# The first TRUE column of each row of a logical matrix (each row has one).
cd_first <- function (m) {
  w <- which(t(m)) - 1L
  r <- w %/% ncol(m)
  w[!duplicated(r)] %% ncol(m) + 1L
}


# `phy`, with its internal nodes renumbered in preorder (node D + k is the
# k-th), and `ord`, the old numbers (minus D) in that order.
cd_renumber <- function (phy) {
  D   <- length(phy$tip.label)
  pre <- tree_walk(phy)$pre
  ord <- pre[pre > D] - D
  phy$edge[] <- c(seq_len(D), D + order(ord))[phy$edge]
  list(phy = phy, ord = ord)
}


# The SBP of a binary phylo object, one row per internal node (node D + k
# is row k): each node's first child is the numerator, as philr_tree() makes
# them.
sbp_from_phylo <- function (phy) {
  D   <- length(phy$tip.label)
  nb  <- as.integer(phy$Nnode)
  w   <- tree_walk(phy)
  ty  <- w$y[seq_len(D)]
  sbp <- matrix(0, nb, D, dimnames = list(phy$node.label, phy$tip.label))
  for (k in seq_len(nb)) {
    v  <- D + k
    f  <- w$first[[v]]
    sbp[k, ty >= w$lo[[v]] & ty <= w$hi[[v]]] <- -1
    sbp[k, ty >= w$lo[[f]] & ty <= w$hi[[f]]] <- 1
  }
  sbp
}


# The SBP of an hclust() merge matrix of D features: one row per merge, the
# second branch the numerator (as compositions' mergetree), rows in
# preorder, named b1, b2, ...
sbp_from_hclust <- function (merge, D) {
  nb   <- D - 1L
  kid  <- ifelse(merge < 0L, -merge, D + merge)
  edge <- cbind(rep(D + seq_len(nb), each = 2L), as.vector(t(kid[, 2:1, drop = FALSE])))
  storage.mode(edge) <- 'integer'
  phy <- structure(
    list(edge = edge, Nnode = nb, tip.label = as.character(seq_len(D))),
    class = 'phylo' )
  sbp <- sbp_from_phylo(cd_renumber(phy)$phy)
  dimnames(sbp) <- list(paste0('b', seq_len(nb)), NULL)
  sbp
}



#------------------------------------------------------------------------------
# Groups: list(f (factor or NULL), lev (the used levels), idx (each used
# level's samples), all (all levels, for colours)).
#------------------------------------------------------------------------------
cd_groups <- function (info, groups, data) {
  n <- info$n
  if (is.null(groups))
    return (list(f = NULL, lev = NA_character_, idx = list(seq_len(n))))
  g <- plot_groups(n, info$samples, groups, data, ref = '`counts`')
  f <- if (is.null(g$f)) addNA(factor(g$values), ifany = TRUE) else g$f
  used <- which(tabulate(as.integer(f), nlevels(f)) > 0L)
  lev  <- levels(f)
  list(
    f = f, title = g$title, all = lev, used = used,
    lev = ifelse(is.na(lev[used]), 'NA', lev[used]),
    idx = lapply(used, function (j) which(as.integer(f) == j)) )
}


# The group's colours: one per used level, from ord_plot_look() as the
# ordination plots colour groups; without groups, `col` or the foreground.
cd_colours <- function (g, col) {
  if (is.null(g$f))
    return (if (is.null(col)) graphics::par('fg') else col[[1L]])
  look <- ord_plot_look(list(f = factor(g$all, levels = g$all, exclude = NULL)), col, NULL)
  look$pal[g$used]
}


# Statistics of the balances (columns of B) over the samples `i`.
cd_stats <- function (i, B) {
  b <- B[i, , drop = FALSE]
  n <- length(i)
  list(
    n    = n,
    mean = colMeans(b),
    var  = if (n > 1L) apply(b, 2L, stats::var) else rep(NA_real_, ncol(b)),
    q    = apply(b, 2L, stats::quantile,
                 probs = c(0.05, 0.25, 0.5, 0.75, 0.95), type = 7L, names = FALSE) )
}



#------------------------------------------------------------------------------
# The layout along the features (`p`, rows: 1 to D) and along the
# variances (`h`: 0 at the leaves, the root's bar ending at W). Returns
# list(leaf (each feature's row), lo, hi (each axis' denominator and
# numerator ends), p (where each balance's mean, clamped to the limits,
# meets its axis), h (each axis' height), top (the height its thick line
# runs to: its parent's axis, W for the root), parent (row, 0 for the
# root), W).
#------------------------------------------------------------------------------
cd_layout <- function (w, D, mean, var, u) {

  nb   <- D - 1L
  pre  <- w$pre[w$pre > D] - D
  par  <- pmax(w$parent[D + seq_len(nb)] - D, 0L)
  p    <- c(w$y[seq_len(D)], numeric(nb))
  lo   <- hi <- numeric(nb)
  frac <- (pmin(pmax(mean, -u), u) + u) / (2 * u)

  for (r in rev(pre)) {
    v <- D + r
    lo[[r]] <- p[[w$last[[v]]]]
    hi[[r]] <- p[[w$first[[v]]]]
    p[[v]]  <- lo[[r]] + frac[[r]] * (hi[[r]] - lo[[r]])
  }

  S <- numeric(nb)
  for (r in pre) S[[r]] <- var[[r]] + if (par[[r]] > 0L) S[[par[[r]]]] else 0
  W <- max(S)
  h <- W - S

  list(
    leaf = p[seq_len(D)], lo = lo, hi = hi, p = p[D + seq_len(nb)], h = h,
    top = h + var, parent = par, leaf_parent = w$parent[seq_len(D)] - D, W = W )
}


# Where values `v` (one per balance) fall on the axes, clamped to (-u, u).
cd_at <- function (v, lay, u) {
  lay$lo + (pmin(pmax(v, -u), u) + u) / (2 * u) * (lay$hi - lay$lo)
}



#------------------------------------------------------------------------------
# Drawing.
#------------------------------------------------------------------------------
cd_draw <- function (lay, st, at, g, pal, lay_k, u, fn, n_lab, type, horiz, pos, how, args) {

  D  <- length(lay$leaf)
  nb <- D - 1L
  nk <- length(st)
  W  <- lay$W
  Wp <- if (W > 0) W else 1

  # (h, p) -> (x, y).
  seg <- function (h0, p0, h1, p1, ...)
    if (horiz) graphics::segments(h0, p0, h1, p1, ...) else graphics::segments(p0, h0, p1, h1, ...)
  pts <- function (h, p, ...)
    if (horiz) graphics::points(h, p, ...) else graphics::points(p, h, ...)

  # Labels and the room they take.
  lab_i <- if (n_lab > 0) seq_len(min(D, n_lab)) else integer(0)
  lab_i <- order(-lay$leaf)[lab_i]
  pin   <- graphics::par('pin')
  span  <- if (horiz) pin[[2L]] else pin[[1L]]
  cex   <- min(0.8, 0.8 * span / D / max(graphics::strheight('Mg', 'inches', cex = 1), 1e-3))
  lab_in <- if (length(lab_i)) max(graphics::strwidth(fn[lab_i], 'inches', cex = cex)) + 0.05 else 0

  # Box plots stand side by side across each axis, 0.07 inch apart; those
  # of the axes next to the leaves reach past them, so the labels move out.
  bk     <- if (type == 'boxplot') which(vapply(st, function (s) s$n > 1L, TRUE)) else integer(0)
  half   <- length(bk) * 0.07 / 2
  gap_in <- half + 0.05

  # Room for every group's thick lines, which may run past the root's end.
  ends <- unlist(lapply(st, function (s) lay$h + s$var))
  hmax <- max(c(Wp, ends), na.rm = TRUE)

  b   <- if (horiz) c(0, hmax * 1.02, 0.5, D + 0.5) else c(0.5, D + 0.5, 0, hmax * 1.02)
  lab <- if (horiz) c(lab_in + gap_in, 0, 0, 0) else c(0, 0, lab_in + gap_in, 0)
  win <- tree_window(b, lab, 0, asp = FALSE)
  s_h <- if (horiz) win$sx else win$sy   # user units per inch, along h

  tot   <- vapply(st, function (s) sum(s$var), 0)
  vlab  <- sprintf('Variance (total = %s%s)', plot_num(tot[[lay_k]]),
                   if (is.null(g$f)) '' else paste0(' in ', g$lev[[lay_k]]))
  sub   <- sprintf('Partition: %s; axes (%s, %s)', how, plot_num(-u), plot_num(u))
  defaults <- list(
    main = 'CoDa-dendrogram', sub = sub,
    xlab = if (horiz) vlab else '', ylab = if (horiz) '' else vlab )

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    c(defaults, list(
      type = 'n', axes = FALSE, xlim = win$xlim, ylim = win$ylim,
      xaxs = 'i', yaxs = 'i' )))

  # The variance axis, measured from the root's end.
  tk <- pretty(c(0, W))
  tk <- tk[tk <= W * (1 + 1e-9)]
  if (!isFALSE(args[['axes']]) && !identical(args[[if (horiz) 'xaxt' else 'yaxt']], 'n'))
    graphics::axis(if (horiz) 1L else 2L, at = W - tk, labels = format(tk, trim = TRUE))

  fg <- graphics::par('fg')

  # Leaves to their axes; the axes.
  seg(0, lay$leaf, lay$h[lay$leaf_parent], lay$leaf, col = 'grey60')
  seg(lay$h, lay$lo, lay$h, lay$hi, col = fg)

  # Each group's variances (the layout's first), box plots and means.
  ord <- c(lay_k, setdiff(seq_len(nk), lay_k))
  for (k in ord) {
    v <- st[[k]]$var
    if (anyNA(v)) next
    seg(lay$h, at[[k]], lay$h + v, at[[k]], col = pal[[k]], lwd = 3, lend = 1)
  }

  if (length(bk)) {
    bw <- 0.07 * s_h
    for (j in seq_along(bk)) {
      k   <- bk[[j]]
      q   <- st[[k]]$q
      qa  <- lapply(1:5, function (i) cd_at(q[i, ], lay, u))
      c0  <- lay$h + (j - (length(bk) + 1) / 2) * bw
      c1  <- c0 - 0.4 * bw
      c2  <- c0 + 0.4 * bw
      seg(c0, qa[[1L]], c0, qa[[2L]], col = pal[[k]])
      seg(c0, qa[[4L]], c0, qa[[5L]], col = pal[[k]])
      seg(c1, qa[[2L]], c2, qa[[2L]], col = pal[[k]])
      seg(c1, qa[[4L]], c2, qa[[4L]], col = pal[[k]])
      seg(c1, qa[[2L]], c1, qa[[4L]], col = pal[[k]])
      seg(c2, qa[[2L]], c2, qa[[4L]], col = pal[[k]])
      seg(c1, qa[[3L]], c2, qa[[3L]], col = pal[[k]], lwd = 2, lend = 1)
      out <- q[1L, ] < -u | q[5L, ] > u
      if (any(out)) {
        e <- ifelse(q[1L, out] < -u, lay$lo[out], lay$hi[out])
        pts(c0[out], e, pch = 1, cex = 0.5, col = pal[[k]])
      }
    }
  }

  for (k in ord) {
    m   <- st[[k]]$mean
    out <- abs(m) > u
    pts(lay$h, at[[k]], pch = ifelse(out, 1, 16), cex = 0.6, col = pal[[k]])
  }

  # Feature labels.
  if (length(lab_i)) {
    gap <- gap_in * s_h
    if (horiz) graphics::text(-gap, lay$leaf[lab_i], fn[lab_i], adj = c(1, 0.5), cex = cex, xpd = NA)
    else       graphics::text(lay$leaf[lab_i], -gap, fn[lab_i], adj = c(1, 0.5), srt = 90, cex = cex, xpd = NA)
  }

  # Groups' legend, with each group's total variance.
  if (!is.null(g$f))
    plot_legend(
      pos, ifelse(is.na(tot), g$lev, sprintf('%s (%s)', g$lev, vapply(tot, plot_num, ''))), pal,
      pch = NA, title = g$title, lty = 1 )

  invisible()
}
