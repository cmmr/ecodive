# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# root_midpoint() wraps C_root_midpoint() (src/root_midpoint.c), a C port of
# TreeNode.root_at_midpoint() from scikit-bio 0.7.4; see plans/root_midpoint.md.
# Those ported parts are under scikit-bio's license:
#
# Copyright (c) 2013--, scikit-bio development team.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright notice,
#   this list of conditions and the following disclaimer.
#
# * Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
#
# * Neither the names scikit-bio, skbio, or biocore nor the names of its
#   contributors may be used to endorse or promote products derived from
#   this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.


#' Root a phylogenetic tree at its midpoint
#'
#' Puts the root halfway along the longest path between two tips (the
#' tree's diameter), so that the two most distant tips are equally far from
#' it (midpoint rooting, Farris 1972). This is how QIIME 2 roots the trees
#' that FastTree, IQ-TREE and RAxML write, which are unrooted.
#'
#' @param tree  A `phylo` object with branch lengths, as from [read_tree()].
#'        Rooted or unrooted; its root need not be node `Ntip + 1`. Not a
#'        phyloseq or rbiom object: replace the tree inside one yourself.
#'
#' @param edge_labels  How to treat node labels (`tree$node.label`). `FALSE`
#'        (the default) keeps each label with its node, as QIIME 2 and
#'        `ape::root(edgelabel = FALSE)` do. `TRUE` treats each label as
#'        belonging to the branch above its node, as support values do, and
#'        moves it with that branch when the branch changes direction, as
#'        `phangorn::midpoint(node.labels = "support")` does. See
#'        **Node labels**.
#'
#' @details
#' **Why root a tree?** Several of ecodive's functions treat node
#' `Ntip + 1` as the root, and their results depend on where it is. A
#' Newick file from FastTree, IQ-TREE or RAxML starts at a node with three
#' children (a "basal trichotomy"), which only marks where the file starts.
#' Root such a tree first, e.g. `tree <- root_midpoint(read_tree(file))`.
#'
#' | Function | Depends on the root? |
#' |:---------|:---------------------|
#' | [faith()] | yes: each taxon's path up to the root is counted |
#' | [unweighted_unifrac()], [normalized_unifrac()], [generalized_unifrac()], [variance_adjusted_unifrac()] | yes |
#' | [weighted_unifrac()] | no (a branch's weight is the same seen from either end) |
#' | [philr()], [philr_distance()] | yes: each balance contrasts a node's two child clades |
#' | [rpca_phylo()] | yes: rooting decides which tip sets are clades |
#' | [dpcoa()], [mpd()], [mntd()], [weighted_mpd()], [weighted_mntd()], [mpd_ses()], [mntd_ses()], [beta_mpd()], [beta_mntd()], [beta_nti()] | no: they use distances along the tree |
#'
#' The root-dependent functions above warn when the root has three or more
#' children and isn't at the tree's midpoint (to a relative tolerance of
#' 1e-8), which is how an unrooted tree looks.
#'
#' **The method.** It ports scikit-bio's `TreeNode.root_at_midpoint()`,
#' as QIIME 2 calls it (`reset = True`):
#'
#' 1. A rooted tree is first unrooted: a root with two children is merged
#'    with one of them, and the two branches become one.
#' 2. The diameter and its two end tips are found.
#' 3. From the end tip farther from their common ancestor, the climb goes
#'    up branch by branch until half the diameter is reached. If it is
#'    reached exactly at a node, that node becomes the root; otherwise a new
#'    root node is inserted on the branch.
#' 4. The branches between the new and the old root change direction,
#'    keeping their lengths.
#'
#' Tips keep their numbers and labels; the root is node `Ntip + 1`, and the
#' other nodes are numbered in preorder, as [read_tree()] and ape number
#' them. Distances between tips don't change.
#'
#' **Ties.** When several tip pairs share the longest distance, the pair
#' chosen, and so the root, follows the order of the children in the tree
#' (the order in the Newick text), as in scikit-bio: among equally long
#' paths down from a node, the first child's wins. Zero-length branches are
#' climbed through, so when the midpoint falls on several nodes joined by
#' zero-length branches, the lowest on the climbing side becomes the root.
#'
#' **A root with three children.** When the midpoint is an existing node,
#' that node keeps all its neighbours as children, so the root can have
#' three or more ([ape::is.rooted()] then says `FALSE`, as with scikit-bio's
#' result). ecodive's functions use it as the root all the same, and don't
#' warn about it, because it is at the midpoint. `ape::multi2di()` adds a
#' zero-length branch if a two-child root is needed.
#'
#' **The assumption.** Midpoint rooting assumes that evolution ran at
#' roughly equal rates along all lineages. 16S trees only approximate
#' this; Hess & De Moraes Russo (2007) tested how often it finds the root
#' that an outgroup gives. It needs no outgroup, which is why pipelines use
#' it.
#'
#' **Node labels.** Trees from FastTree and IQ-TREE often hold support
#' values as node labels. A support value belongs to a branch, not to a
#' node (Czech et al. 2017), so with the default `edge_labels = FALSE` the
#' supports on the path between the old and the new root end up on the
#' wrong side of their branches. Use `edge_labels = TRUE` for support
#' values: each label then moves with its branch. With
#' `edge_labels = FALSE`, an inserted root is labelled `""`; with `TRUE`,
#' both parts of the branch the root splits keep the branch's label, the
#' root's label is `""`, and the label of a branch that merges the old
#' root's two branches comes from the child that isn't merged into the
#' root. Branches above tips have no labels.
#'
#' **Differences from scikit-bio.**
#' * A two-tip tree keeps both tips, rooted halfway between them
#'   (scikit-bio's `unroot()` drops one).
#' * A tree whose tip-to-tip distances are all 0 is an error, rather than
#'   returned unchanged and unrooted.
#' * A root with one child is dropped with its branch, which lies on no
#'   path between tips (scikit-bio leaves it as an unnamed tip).
#' * The result is numbered as ape numbers trees, and has no root edge.
#' * With `edge_labels = TRUE` (scikit-bio's `branch_attrs = ["name"]`),
#'   tips' labels never move to internal nodes.
#'
#' Negative branch lengths are allowed, as in scikit-bio, though the
#' midpoint of a tree with them may not mean much.
#'
#' **Same names in other packages.** `phangorn::midpoint()`,
#' `phytools::midpoint.root()` and `castor::root_at_midpoint()` do the
#' same; `ape::root()` roots on an outgroup or a node. None is masked.
#'
#' @return A `phylo` object: the same tips and the same distances between
#'         them, rooted at the midpoint, in `'cladewise'` order. `node.label`
#'         is kept when the input has one.
#'
#' @references
#' Farris, J. S. (1972). Estimating phylogenetic trees from distance
#' matrices. *American Naturalist*, 106(951), 645-668. \doi{10.1086/282802}
#'
#' Hess, P. N., & De Moraes Russo, C. A. (2007). An empirical test of the
#' midpoint rooting method. *Biological Journal of the Linnean Society*,
#' 92(4), 669-674. \doi{10.1111/j.1095-8312.2007.00864.x}
#'
#' Czech, L., Huerta-Cepas, J., & Stamatakis, A. (2017). A critical review on
#' the use of support values in tree viewers and bioinformatics toolkits.
#' *Molecular Biology and Evolution*, 34(6), 1535-1542.
#' \doi{10.1093/molbev/msx055}
#'
#' @seealso [read_tree()]
#'
#' @export
#' @examples
#'     tree <- root_midpoint(ex_tree)
#'     faith(ex_counts, tree = tree)
#'
#'     # An unrooted tree, as FastTree writes them.
#'     tree <- read_tree("((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;")
#'     tree <- root_midpoint(tree)
#'     tree$edge
#'     tree$edge.length
#'
root_midpoint <- function (tree, edge_labels = FALSE) {

  if (!(identical(edge_labels, TRUE) || identical(edge_labels, FALSE)))
    stop('`edge_labels` must be TRUE or FALSE.', call. = FALSE)

  tree <- tree_check(tree)
  ntip <- length(tree$tip.label)

  res <- .Call(C_root_midpoint, tree$edge, tree$edge.length, ntip, edge_labels)

  out <- list(
    edge        = res[[1]],
    edge.length = res[[2]],
    Nnode       = res[[3]],
    tip.label   = tree$tip.label )

  if (!is.null(tree$node.label)) {
    src <- res[[4]]
    lab <- rep('', length(src))
    lab[src > 0L] <- tree$node.label[src[src > 0L] - ntip]
    out$node.label <- lab
  }

  attr(out, 'class') <- 'phylo'
  attr(out, 'order') <- 'cladewise'
  out
}


# Checks a tree for root_midpoint() and tree_plot(), and returns it with an
# integer edge matrix and double edge lengths. With `lengths = FALSE`, a tree
# without branch lengths (edge.length NULL or empty) is fine, and is
# returned with edge.length NULL.
tree_check <- function (tree, lengths = TRUE) {

  bad <- function (...) stop('`tree` ', ..., call. = FALSE)

  if (!inherits(tree, 'phylo'))
    bad('must be a phylo object, e.g. from read_tree().')

  edge <- tree$edge
  if (!is.matrix(edge) || ncol(edge) != 2L || !is.numeric(edge) || anyNA(edge))
    bad('must have an `edge` matrix of two columns of node numbers.')

  ntip <- length(tree$tip.label)
  if (ntip < 2L)
    bad('must have at least two tips.')

  n_node <- tree$Nnode
  if (!is.numeric(n_node) || length(n_node) != 1L || is.na(n_node) || n_node < 1)
    bad('must have `Nnode`, the number of internal nodes.')

  N <- ntip + as.integer(n_node)
  if (any(edge != round(edge)) || any(edge < 1) || any(edge > N))
    bad('has node numbers outside 1 to Ntip + Nnode (', N, ').')
  storage.mode(edge) <- 'integer'

  if (anyDuplicated(edge[, 2L]))
    bad('has a node with more than one parent.')

  n_roots <- N - length(unique(edge[, 2L]))
  if (n_roots != 1L)
    bad('must have one root; it has ', n_roots, '.')
  if (!all(seq_len(ntip) %in% edge[, 2L]))
    bad('has a tip with no parent.')

  if (any(edge[, 1L] <= ntip))
    bad('has a tip (node 1 to Ntip) with children.')

  if (!all(seq.int(ntip + 1L, N) %in% edge[, 1L]))
    bad('has an internal node without children.')

  len <- tree$edge.length
  if (is.null(len) || length(len) == 0L) {
    if (lengths) bad('needs branch lengths (`edge.length`) for midpoint rooting.')
    tree$edge.length <- NULL
    len <- NULL
  }
  else {
    if (!is.numeric(len) || length(len) != nrow(edge))
      bad('must have one branch length per row of `edge`.')
    if (!all(is.finite(len)))
      bad('has ', sum(!is.finite(len)), ' missing or infinite branch lengths.')
    storage.mode(len) <- 'double'
  }

  lab <- tree$node.label
  if (!is.null(lab) && length(lab) != n_node)
    bad('must have one node label per internal node, or none.')

  tree$edge <- edge
  if (!is.null(len)) tree$edge.length <- len
  tree
}


# Warns when the root that ecodive's tree walks use (node Ntip + 1) has three
# or more children and isn't at the tree's midpoint: an unrooted tree, whose
# results depend on where its Newick text starts.
warn_unrooted <- function (tree) {

  edge <- tree$edge
  len  <- tree$edge.length
  if (is.null(len) || !is.matrix(edge) || nrow(edge) != length(len)) return (invisible())

  storage.mode(edge) <- 'integer'
  storage.mode(len)  <- 'double'
  b <- .Call(C_root_balance, edge, len, length(tree$tip.label))

  if (length(b) == 3L && b[[1]] >= 3 && b[[2]] - b[[3]] > 1e-8 * abs(b[[2]]))
    warning(
      '`tree` looks unrooted: its root has ', b[[1]], ' children and is not ',
      'at the midpoint, so the result depends on where the tree was rooted. ',
      'Root it first, e.g. with root_midpoint().', call. = FALSE )

  invisible()
}
