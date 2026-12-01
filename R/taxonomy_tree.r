# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit


# A tree of clades from a taxonomy table, for lefse(taxonomy =) and
# tree_plot(). ecodive doesn't parse taxonomy: it takes the table a caller
# already has (phyloseq's tax_table(), rbiom's taxonomy, any matrix or data
# frame with one column per rank, highest rank first), or lineage strings
# split on ";" and nothing else.
#
# A clade is a lineage prefix: a feature's names from rank 1 to rank r, so
# the same name under two parents is two clades. A lineage stops at its
# first missing rank (NA or ""). Labels join a clade's names with "|", as
# MetaPhlAn and LEfSe do.



# `taxonomy` as a character matrix (rows: features, columns: ranks, named),
# its rows matched to `features` (a character vector, or NULL to keep them
# all). `counts` is the original counts argument, for `taxonomy = TRUE`.
taxonomy_table <- function (taxonomy, features = NULL, counts = NULL) {

  bad <- function (...) stop('`taxonomy` ', ..., call. = FALSE)

  if (isTRUE(taxonomy)) taxonomy <- taxonomy_embedded(counts)

  if (is.factor(taxonomy)) taxonomy <- as.character(taxonomy)

  # Lineage strings: split on ";", each name trimmed of spaces.
  if (is.character(taxonomy) && is.null(dim(taxonomy))) {
    if (length(taxonomy) == 0L) bad('has no features.')
    nm  <- names(taxonomy)
    lst <- strsplit(ifelse(is.na(taxonomy), '', taxonomy), ';', fixed = TRUE)
    lst <- lapply(lst, trimws)
    R   <- max(1L, lengths(lst))
    tab <- matrix(NA_character_, length(lst), R)
    for (r in seq_len(R)) tab[, r] <- vapply(lst, function (s) if (length(s) >= r) s[[r]] else NA_character_, '')
    rownames(tab) <- nm
    colnames(tab) <- paste0('Rank', seq_len(R))
  }

  else if (is.data.frame(taxonomy) || is.matrix(taxonomy)) {
    rn <- rownames(taxonomy)
    if (is.data.frame(taxonomy)) {
      if (.row_names_info(taxonomy) <= 0) rn <- NULL
      if (ncol(taxonomy) && names(taxonomy)[[1]] == '.otu') {
        rn <- as.character(taxonomy[[1]])
        taxonomy <- taxonomy[-1L]
      }
      cn  <- names(taxonomy)
      tab <- vapply(taxonomy, as.character, character(nrow(taxonomy)))
      tab <- matrix(tab, nrow(taxonomy), length(cn))
    }
    else {
      cn  <- colnames(taxonomy)
      tab <- matrix(as.character(taxonomy), nrow(taxonomy), ncol(taxonomy))
    }
    if (ncol(tab) == 0L || nrow(tab) == 0L) bad('must have at least one row and one column.')
    if (is.null(cn)) cn <- paste0('Rank', seq_len(ncol(tab)))
    rownames(tab) <- rn
    colnames(tab) <- cn
  }

  else {
    bad('must be a matrix or data frame with one column per rank, a ',
        'character vector of ";"-separated lineages, or TRUE.')
  }

  tab[!is.na(tab) & tab == ''] <- NA

  if (is.null(features)) return (tab)

  # Rows matched by name, else by position.
  D  <- length(features)
  rn <- rownames(tab)
  if (!is.null(rn) && all(features %in% rn)) {
    if (anyDuplicated(rn)) bad('has duplicated row names.')
    tab <- tab[match(features, rn), , drop = FALSE]
  }
  else if (nrow(tab) == D) {
    rownames(tab) <- features
  }
  else {
    miss <- if (is.null(rn)) character(0) else setdiff(features, rn)
    bad('has ', nrow(tab), ' rows, but `counts` has ', D, ' features',
        if (length(miss)) paste0(
          ', and these features have no row: ',
          paste0('"', utils::head(miss, 5L), '"', collapse = ', '),
          if (length(miss) > 5L) ', ...' ),
        '.')
  }
  tab
}


# The taxonomy table embedded in a phyloseq, rbiom or (Tree)SummarizedExperiment
# object, for `taxonomy = TRUE`.
taxonomy_embedded <- function (counts) {
  tax <- NULL
  if (inherits(counts, 'phyloseq')) {
    tt <- counts@tax_table
    if (!is.null(tt) && length(tt)) tax <- tt@.Data
  }
  else if (inherits(counts, 'rbiom')) {
    tax <- counts$taxonomy
  }
  else if (inherits(counts, 'SummarizedExperiment')) {
    rd <- counts@elementMetadata
    if (!is.null(rd) && length(rd) > 0L) {
      tax <- as.data.frame(rd)
      if (!is.null(counts@NAMES)) rownames(tax) <- counts@NAMES
    }
  }
  if (is.null(tax) || (!is.null(dim(tax)) && ncol(tax) == 0L))
    stop('`taxonomy = TRUE` needs a taxonomy table in `counts` (a phyloseq, ',
         'rbiom or TreeSummarizedExperiment object with one).', call. = FALSE)
  tax
}


# The clade tree of a taxonomy table `tab` (from taxonomy_table()). Returns
# list(
#   tree:  a phylo of the clades (unit branches; an unlabelled root above
#          rank 1; children sorted by name in the C locale; numbered as ape
#          numbers trees, in preorder), with attribute `ranks`;
#   clade: each feature's clade at each rank (rows of `tab` x ranks), as
#          1-based indices into the clades below; NA past its lineage;
#   clades: a data frame of the clades in preorder: `label`, `name`, `rank`
#          (1-based), `node` (its node number in `tree`), `parent` (its
#          parent clade, 0 for rank 1), `first` (its first feature);
#   rank1: the rank-1 clades, in the order of their first feature ).
taxonomy_tree <- function (tab) {

  D <- nrow(tab)
  R <- ncol(tab)

  # A lineage stops at its first missing rank.
  if (R > 1L) for (r in 2:R) tab[is.na(tab[, r - 1L]), r] <- NA

  # Clades rank by rank: each feature's clade code at rank r, unique to
  # its whole lineage.
  code  <- matrix(NA_integer_, D, R)
  prev  <- rep(0L, D)
  lab   <- character(0)
  info  <- NULL
  n_cl  <- 0L
  plab  <- rep('', D)
  for (r in seq_len(R)) {
    has <- !is.na(tab[, r])
    if (!any(has)) break
    key <- paste(prev[has], tab[has, r], sep = '\r')
    uk  <- unique(key)
    loc <- match(key, uk)
    first <- which(has)[match(seq_along(uk), loc)]
    code[has, r] <- n_cl + loc
    l <- if (r == 1L) tab[first, 1L] else paste(plab[first], tab[first, r], sep = '|')
    info <- rbind(info, data.frame(
      name   = tab[first, r],
      rank   = r,
      parent = prev[first],
      first  = first,
      stringsAsFactors = FALSE ))
    lab   <- c(lab, l)
    plab[has] <- l[loc]
    prev  <- ifelse(has, code[, r], 0L)
    n_cl  <- n_cl + length(uk)
  }

  if (n_cl == 0L)
    stop('`taxonomy` gives no clades: every feature lacks a name at the first rank.', call. = FALSE)

  dup <- unique(lab[duplicated(lab)])
  if (length(dup))
    stop('`taxonomy` gives different lineages the same label (a name contains "|"): ',
         paste0('"', utils::head(dup, 5L), '"', collapse = ', '), '.', call. = FALSE)

  info$label <- lab

  # Preorder: the lineages' names in order, rank by rank (C locale), a
  # clade before its children.
  nm <- matrix(NA_character_, n_cl, R)
  for (r in seq_len(R)) {
    at <- info$rank >= r
    nm[at, r] <- tab[cbind(info$first[at], r)]
  }
  ord  <- do.call(order, c(lapply(seq_len(R), function (r) nm[, r]),
                           list(na.last = FALSE, method = 'radix')))
  pos  <- integer(n_cl)
  pos[ord] <- seq_len(n_cl)
  info <- info[ord, , drop = FALSE]
  info$parent <- ifelse(info$parent > 0L, pos[pmax(info$parent, 1L)], 0L)
  rownames(info) <- NULL
  code[] <- pos[code]

  # Node numbers: tips (clades with no child) 1..Ntip in preorder, the root
  # Ntip + 1, the other clades after it in preorder.
  is_tip <- !seq_len(n_cl) %in% info$parent
  ntip   <- sum(is_tip)
  node   <- integer(n_cl)
  node[is_tip]  <- seq_len(ntip)
  node[!is_tip] <- ntip + 1L + seq_len(n_cl - ntip)
  info$node <- node

  pnode <- ifelse(info$parent > 0L, node[pmax(info$parent, 1L)], ntip + 1L)
  tree  <- list(
    edge        = cbind(pnode, node, deparse.level = 0L),
    edge.length = rep(1, n_cl),
    Nnode       = n_cl - ntip + 1L,
    tip.label   = info$label[is_tip],
    node.label  = c('', info$label[!is_tip]) )
  storage.mode(tree$edge) <- 'integer'
  class(tree) <- 'phylo'
  attr(tree, 'order') <- 'cladewise'
  attr(tree, 'ranks') <- colnames(tab)

  r1 <- which(info$rank == 1L)
  list(
    tree   = tree,
    clade  = code,
    clades = info,
    rank1  = r1[order(info$first[r1])] )
}
