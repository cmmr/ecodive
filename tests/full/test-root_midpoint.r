# root_midpoint(), and the warning that root-dependent functions give for a
# tree that looks unrooted (warn_unrooted()).
# Fixtures: data-raw/expected/root_midpoint.r (scikit-bio 0.7.4's
# TreeNode.root_at_midpoint(); phangorn's midpoint() for root positions).

fx <- readRDS(file.path('expected', 'root_midpoint.rds'))

# The canonical form of a rooted tree, as data-raw/expected/root_midpoint.r
# writes it: one row per node in preorder (children in order), with the row
# of its parent, the smallest tip number below it, its numbers of tips and
# of nodes below it, the length of the branch above it and its label.
canon <- function (tree) {
  ntip <- length(tree$tip.label)
  N    <- ntip + tree$Nnode
  kids <- split(seq_len(nrow(tree$edge)), factor(tree$edge[, 1], levels = seq_len(N)))
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  ord  <- integer(0); pe <- integer(N); pe[root] <- NA
  stack <- root
  while (length(stack)) {
    v <- stack[1]; stack <- stack[-1]
    ord <- c(ord, v)
    e <- kids[[v]]
    pe[tree$edge[e, 2]] <- e
    stack <- c(tree$edge[e, 2], stack)
  }
  row <- integer(N); row[ord] <- seq_along(ord)
  mt <- nt <- nn <- integer(N)
  for (v in rev(ord)) {
    if (v <= ntip) { mt[v] <- v; nt[v] <- 1L; nn[v] <- 1L }
    else {
      ch <- tree$edge[kids[[v]], 2]
      mt[v] <- min(mt[ch]); nt[v] <- sum(nt[ch]); nn[v] <- 1L + sum(nn[ch])
    }
  }
  par <- rep(0L, N)
  par[tree$edge[, 2]] <- row[tree$edge[, 1]]
  lab <- c(rep('', ntip), if (is.null(tree$node.label)) rep('', tree$Nnode) else tree$node.label)
  data.frame(
    row = row[ord], parent = par[ord], min_tip = mt[ord], n_tips = nt[ord],
    n_nodes = nn[ord],
    length = ifelse(is.na(pe[ord]), NA_real_, tree$edge.length[pe[ord]]),
    name = lab[ord], stringsAsFactors = FALSE )
}

# Each tip's distance from the root (edges in preorder).
tip_depths <- function (tr) {
  d <- numeric(length(tr$tip.label) + tr$Nnode)
  for (i in seq_len(nrow(tr$edge)))
    d[tr$edge[i, 2]] <- d[tr$edge[i, 1]] + tr$edge.length[i]
  setNames(d[seq_along(tr$tip.label)], tr$tip.label)
}

# Patristic distances, O(n^2), in plain R.
patristic <- function (tr) {
  ntip <- length(tr$tip.label)
  par  <- integer(ntip + tr$Nnode); len <- numeric(ntip + tr$Nnode)
  par[tr$edge[, 2]] <- tr$edge[, 1]; len[tr$edge[, 2]] <- tr$edge.length
  anc <- lapply(seq_len(ntip), function (t) {
    v <- t; d <- 0; nodes <- t; dist <- 0
    while (par[v] > 0) { d <- d + len[v]; v <- par[v]; nodes <- c(nodes, v); dist <- c(dist, d) }
    list(nodes = nodes, dist = dist)
  })
  m <- matrix(0, ntip, ntip, dimnames = list(tr$tip.label, tr$tip.label))
  for (i in seq_len(ntip)) for (j in seq_len(ntip)) if (i < j) {
    a <- match(anc[[i]]$nodes, anc[[j]]$nodes)
    f <- which(!is.na(a))[1]
    m[i, j] <- m[j, i] <- anc[[i]]$dist[f] + anc[[j]]$dist[a[f]]
  }
  m
}

# A random tree of n tips as a phylo list, without ape: pairs joined at
# random, numbered in the order made (so the root is the last node, not
# Ntip + 1); `rooted = FALSE` ends with a basal trichotomy.
rand_phylo <- function (n, rooted, seed) {
  set.seed(seed)
  on.exit(rm('.Random.seed', envir = globalenv()))
  pool <- seq_len(n); nxt <- n; edge <- NULL
  while (length(pool) > (if (rooted) 2L else 3L)) {
    ij <- sample.int(length(pool), 2L)
    nxt <- nxt + 1L
    edge <- rbind(edge, c(nxt, pool[ij[1]]), c(nxt, pool[ij[2]]))
    pool <- c(pool[-ij], nxt)
  }
  nxt  <- nxt + 1L
  edge <- rbind(edge, cbind(nxt, pool))
  structure(list(
    edge = unname(edge), edge.length = rexp(nrow(edge)),
    Nnode = nxt - n, tip.label = paste0('t', seq_len(n)),
    node.label = paste0('n', seq_len(nxt - n)) ), class = 'phylo')
}

check_rooted <- function (r, tr, info) {
  ntip <- length(tr$tip.label)
  expect_inherits(r, 'phylo', info = info)
  expect_identical(attr(r, 'order'), 'cladewise', info = info)
  expect_identical(r$tip.label, tr$tip.label, info = info)
  expect_identical(typeof(r$edge), 'integer', info = info)
  expect_identical(nrow(r$edge), ntip + r$Nnode - 1L, info = info)
  # The root is Ntip + 1, and the edges are in preorder: each parent is
  # the root or was a child on an earlier row.
  expect_identical(setdiff(r$edge[, 1], r$edge[, 2]), ntip + 1L, info = info)
  expect_true(all(match(r$edge[, 1], c(ntip + 1L, r$edge[, 2])) <= seq_len(nrow(r$edge))), info = info)
  # Internal nodes numbered in order of appearance.
  int <- unique(c(ntip + 1L, r$edge[r$edge[, 2] > ntip, 2]))
  expect_identical(int, seq.int(ntip + 1L, ntip + r$Nnode), info = info)
  # Distances between tips unchanged.
  p0 <- patristic(tr); p1 <- patristic(r)
  expect_equal(p1, p0[rownames(p1), colnames(p1)], tolerance = 1e-12, info = info)
  # The diameter's ends are D / 2 from the root, and no tip is farther.
  D <- max(p0)
  d <- tip_depths(r)
  expect_equal(max(d), D / 2, tolerance = 1e-12, info = info)
  ends <- which(p0 == D, arr.ind = TRUE)[1, ]
  expect_equal(unname(d[ends]), c(D, D) / 2, tolerance = 1e-12, info = info)
}


#________________________________________________________
# scikit-bio's results.
#________________________________________________________
for (key in names(fx$expected)) {
  nm   <- sub('/.*', '', key)
  mode <- sub('.*/', '', key)
  r    <- root_midpoint(read_tree(fx$trees[[nm]]), edge_labels = mode == 'edge')
  e    <- canon(r)
  x    <- fx$expected[[key]]
  expect_identical(e[, -6], x[, -6], info = key)
  ok <- !is.na(x$length)
  expect_identical(is.na(e$length), !ok, info = key)
  expect_true(all(abs(e$length[ok] - x$length[ok]) <= 1e-15 * pmax(abs(x$length[ok]), 1)), info = key)
}

# The docstring example: ((d:3,e:4)f:2,((a:1,b:1)c:2,g:1)h:3);
r <- root_midpoint(read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;'))
expect_identical(r$edge, matrix(c(6L,7L,7L,6L,8L,9L,9L,8L, 7L,3L,4L,8L,9L,1L,2L,5L), 8L))
expect_identical(r$edge.length, c(2, 3, 4, 3, 2, 1, 1, 1))
expect_identical(r$node.label, c('', 'f', 'h', 'c'))
expect_identical(r$Nnode, 4L)
expect_null(r$root.edge)

# With edge labels the labels move with their branches: h's branch to f,
# whose label is now on the branch above h.
r <- root_midpoint(read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;'), edge_labels = TRUE)
expect_identical(r$node.label, c('', 'f', 'f', 'c'))


#________________________________________________________
# Where phangorn puts the root (output only; no ties).
#________________________________________________________
for (nm in names(fx$phangorn)) {
  p <- fx$phangorn[[nm]]
  d <- tip_depths(root_midpoint(read_tree(fx$trees[[nm]])))
  expect_true(max(abs(d[names(p$depth)] - p$depth)) < 1e-12, info = nm)
}


#________________________________________________________
# Invariants on random trees, rooted and unrooted, whose
# root isn't node Ntip + 1.
#________________________________________________________
for (s in 1:6) {
  tr <- rand_phylo(c(5, 12, 30, 2, 3, 40)[s], rooted = s %% 2 == 0, seed = s)
  r  <- root_midpoint(tr)
  check_rooted(r, tr, info = paste('seed', s))
  # Idempotent: rooting again puts the root at the same place.
  expect_equal(tip_depths(root_midpoint(r)), tip_depths(r), tolerance = 1e-12, info = paste('seed', s))
  # Labels: a node's label stays with the node, so each input label is
  # used at most once, and an inserted root is "".
  lab <- r$node.label
  expect_true(all(lab[nzchar(lab)] %in% tr$node.label), info = paste('seed', s))
  expect_false(anyDuplicated(lab[nzchar(lab)]) > 0, info = paste('seed', s))
}

# A tree without node labels gives none.
tr <- rand_phylo(9, rooted = FALSE, seed = 11)
tr$node.label <- NULL
expect_null(root_midpoint(tr)$node.label)
expect_null(root_midpoint(tr, edge_labels = TRUE)$node.label)

# Double edge numbers and integer lengths are accepted; root.edge dropped.
tr <- read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;')
tr2 <- tr
storage.mode(tr2$edge) <- 'double'
tr2$edge.length <- as.integer(tr2$edge.length)
tr2$root.edge <- 7
expect_identical(root_midpoint(tr2), root_midpoint(tr))


#________________________________________________________
# Edge cases.
#________________________________________________________

# Two tips: the root halfway, with both tips (two branches of D / 2).
r <- root_midpoint(read_tree('(a:1,b:3);'))
expect_identical(r$edge, matrix(c(3L, 3L, 2L, 1L), 2L))
expect_identical(r$edge.length, c(2, 2))
r <- root_midpoint(read_tree('(a:2,b:2);'))  # already at the midpoint
expect_identical(r$edge, matrix(c(3L, 3L, 1L, 2L), 2L))
expect_identical(r$edge.length, c(2, 2))
r <- root_midpoint(read_tree('((a:1)x:1,b:2);'))  # unrooted, then two tips
expect_identical(r$Nnode, 1L)
expect_equal(sort(r$edge.length), c(2, 2))

# Three tips, a star.
r <- root_midpoint(read_tree('(a:1,b:2,c:3);'))
expect_equal(tip_depths(r), c(a = 1.5, b = 2.5, c = 2.5))

# A root with one child: dropped with its branch.
r <- root_midpoint(read_tree('(((a:1,b:3)x:1,(e:2,f:1)y:2)c:1)o;'))
expect_identical(r$Nnode, 3L)
expect_equal(tip_depths(r), c(a = 2, b = 4, e = 4, f = 3))

# Case 1 with a three-child root: no unrooted warning from faith().
r <- root_midpoint(read_tree('((a:2,b:1)x:1,c:1,d:1)r;'))
expect_identical(sum(r$edge[, 1] == 5L), 3L)
cnt <- matrix(1:8, 2, dimnames = list(c('s1', 's2'), c('a', 'b', 'c', 'd')))
expect_silent(faith(cnt, tree = r))

# A 100,000-tip caterpillar: no recursion, linear time.
n  <- 100000L
cat_tree <- structure(list(
  edge = cbind(c(rep(seq.int(n + 1L, 2L * n - 1L), each = 2L)),
               as.vector(rbind(seq_len(n - 1L), c(seq.int(n + 2L, 2L * n - 1L), n)))),
  edge.length = rep(c(1, 0.5), n - 1L),
  Nnode = n - 1L, tip.label = paste0('t', seq_len(n)) ), class = 'phylo')
tm <- system.time(r <- root_midpoint(cat_tree))[['elapsed']]
expect_true(r$Nnode %in% c(n - 2L, n - 1L))
expect_identical(nrow(r$edge), n + r$Nnode - 1L)
expect_true(tm < 10)
d <- tip_depths(r)
expect_equal(max(d), (1 + 0.5 * (n - 2) + 1) / 2)


#________________________________________________________
# Downstream: faith() and UniFrac on the rooted tree equal
# scikit-bio's on its rooted tree; root-invariant metrics
# don't change.
#________________________________________________________
tr  <- read_tree(fx$trees[['rand50']])
rt  <- root_midpoint(tr)
ds  <- fx$downstream
cnt <- fx$counts

f <- faith(cnt, tree = rt)
fr <- ds[ds$metric == 'faith_pd', ]
expect_equal(unname(f[fr$sample1]), fr$value, tolerance = 1e-14)

for (m in c('unweighted_unifrac', 'weighted_unifrac')) {
  d  <- as.matrix(get(m)(cnt, tree = rt))
  dm <- ds[ds$metric == m, ]
  expect_equal(d[cbind(dm$sample1, dm$sample2)], dm$value, tolerance = 1e-14, info = m)
}

expect_equal(as.vector(suppressWarnings(weighted_unifrac(cnt, tree = tr))),
             as.vector(weighted_unifrac(cnt, tree = rt)), tolerance = 1e-12)
expect_equal(mpd(cnt, tree = tr), mpd(cnt, tree = rt), tolerance = 1e-12)
expect_equal(as.vector(dpcoa(cnt, tree = tr, n_axes = 2)),
             as.vector(dpcoa(cnt, tree = rt, n_axes = 2)), tolerance = 1e-8)


#________________________________________________________
# The unrooted-tree warning.
#________________________________________________________
msg <- 'looks unrooted'
expect_warning(faith(cnt, tree = tr), msg)
expect_warning(unweighted_unifrac(cnt, tree = tr), msg)
expect_warning(normalized_unifrac(cnt, tree = tr), msg)
expect_warning(generalized_unifrac(cnt, tree = tr), msg)
expect_warning(variance_adjusted_unifrac(cnt, tree = tr), msg)
expect_warning(alpha_div(cnt, 'faith', tree = tr), msg)
expect_warning(beta_div(cnt, 'unweighted_unifrac', tree = tr), msg)
expect_silent(weighted_unifrac(cnt, tree = tr))
expect_silent(mpd(cnt, tree = tr))
expect_silent(faith(cnt, tree = rt))
expect_silent(unweighted_unifrac(cnt, tree = rt))
expect_silent(faith(ecodive::ex_counts, tree = ecodive::ex_tree))

# One warning per call, even when rarefied many times.
w <- character(0)
withCallingHandlers(
  alpha_div_rarefied(cnt, 'faith', tree = tr, depth = 5, times = 3),
  warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
expect_identical(sum(grepl(msg, w)), 1L)

w <- character(0)
withCallingHandlers(
  rpca_phylo(cnt, tree = tr, min_sample_count = 0, min_feature_count = 0),
  warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
expect_true(any(grepl(msg, w)))

w <- character(0)
withCallingHandlers(
  philr(cnt, tree = tr, pseudocount = 1),
  warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
expect_true(any(grepl(msg, w)))
expect_silent(philr(cnt, tree = rt, pseudocount = 1))

# The midpoint test: a root with three children at the midpoint is
# rooted; a slightly shifted one isn't; no lengths, no check.
expect_silent(warn_unrooted(read_tree('(a:1,b:1,c:1);')))
expect_warning(warn_unrooted(read_tree('(a:1,b:1.001,c:1);')), msg)
expect_silent(warn_unrooted(read_tree('((a:1,b:2):1,c:1);')))
expect_silent(warn_unrooted(structure(list(edge = cbind(c(4L, 4L, 4L), 1:3), Nnode = 1L,
  tip.label = c('a', 'b', 'c')), class = 'phylo')))
expect_identical(.Call(C_root_balance, cbind(c(3L, 3L), 1:2), c(1, 2), 2L), c(2, 2, 1))


#________________________________________________________
# Errors.
#________________________________________________________
good <- read_tree('((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;')
bad  <- function (f) { tr <- good; f(tr) }

expect_error(root_midpoint(good, edge_labels = NA), '`edge_labels` must be TRUE or FALSE')
expect_error(root_midpoint(good, edge_labels = 'yes'), '`edge_labels` must be TRUE or FALSE')
expect_error(root_midpoint(unclass(good)), 'must be a phylo object')
expect_error(root_midpoint(bad(function (t) { t$edge <- t$edge[, 1]; t })), 'two columns')
expect_error(root_midpoint(bad(function (t) { t$edge[1, 1] <- NA; t })), 'two columns')
expect_error(root_midpoint(read_tree('(a:1);')), 'at least two tips')
expect_error(root_midpoint(bad(function (t) { t$Nnode <- NULL; t })), '`Nnode`')
expect_error(root_midpoint(bad(function (t) { t$edge[1, 1] <- 99L; t })), 'outside 1 to Ntip')
expect_error(root_midpoint(bad(function (t) { t$edge[1, 2] <- 1.5; t })), 'outside 1 to Ntip')
expect_error(root_midpoint(bad(function (t) { t$edge[2, 2] <- t$edge[3, 2]; t })), 'more than one parent')
expect_error(root_midpoint(bad(function (t) { t$edge <- t$edge[-2, ]; t$edge.length <- t$edge.length[-2]; t })), 'one root; it has 2')
expect_error(root_midpoint(bad(function (t) { t$edge <- rbind(t$edge, c(7L, 6L)); t$edge.length <- c(t$edge.length, 1); t })), 'one root; it has 0')
expect_error(root_midpoint(bad(function (t) { t$edge[t$edge[, 1] == 7L, 1] <- 1L; t })), 'a tip')
expect_error(root_midpoint(bad(function (t) { t$Nnode <- 4L; t$edge[t$edge == 9L] <- 8L; t })), 'outside 1 to Ntip|without children|more than one parent|one root')
expect_error(root_midpoint(read_tree('((a,b),c);')), 'needs branch lengths')
expect_error(root_midpoint(bad(function (t) { t$edge.length <- t$edge.length[-1]; t })), 'one branch length per row')
expect_error(root_midpoint(bad(function (t) { t$edge.length[2] <- NA; t })), '1 missing or infinite')
expect_error(root_midpoint(bad(function (t) { t$edge.length[2:3] <- Inf; t })), '2 missing or infinite')
expect_error(root_midpoint(bad(function (t) { t$node.label <- 'x'; t })), 'one node label per internal node')
expect_error(root_midpoint(read_tree('((a:0,b:0):0,c:0);')), 'needs branch lengths')
expect_error(root_midpoint(bad(function (t) { t$edge.length[] <- 0; t })), 'positive tip-to-tip distance')

# A tip with no parent; an internal node without children.
t1 <- structure(list(edge = cbind(c(4L, 4L, 5L), c(2L, 5L, 3L)), edge.length = c(1, 1, 1),
  Nnode = 2L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t1), 'one root; it has 2|tip with no parent')
t2 <- structure(list(edge = cbind(c(1L, 4L, 4L), c(3L, 1L, 2L)), edge.length = c(1, 1, 1),
  Nnode = 1L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t2), 'a tip')
t3 <- structure(list(edge = cbind(c(4L, 4L, 4L, 4L), c(1L, 2L, 3L, 5L)), edge.length = c(1, 1, 1, 1),
  Nnode = 2L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t3), 'internal node without children')
# The root a tip: tip 1 has no parent, and nodes 4, 5 form a cycle.
t4 <- structure(list(edge = cbind(c(4L, 4L, 5L, 5L), c(2L, 5L, 3L, 4L)), edge.length = c(1, 1, 1, 1),
  Nnode = 2L, tip.label = c('a', 'b', 'c')), class = 'phylo')
expect_error(root_midpoint(t4), 'tip with no parent')
# A cycle not reachable from the root.
t5 <- structure(list(
  edge = cbind(c(6L, 6L, 7L, 7L, 8L, 8L), c(1L, 2L, 3L, 8L, 4L, 7L)), edge.length = rep(1, 6),
  Nnode = 3L, tip.label = c('a', 'b', 'c', 'd', 'e')), class = 'phylo')
expect_error(root_midpoint(t5), 'one root|cycle')
t6 <- structure(list(
  edge = cbind(c(6L, 6L, 6L, 7L, 7L, 8L, 8L), c(1L, 2L, 5L, 3L, 8L, 4L, 7L)), edge.length = rep(1, 7),
  Nnode = 3L, tip.label = c('a', 'b', 'c', 'd', 'e')), class = 'phylo')
expect_error(root_midpoint(t6), 'cycle')
