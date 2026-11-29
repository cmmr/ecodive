# Writes tests/full/expected/root_midpoint.rds: input trees and scikit-bio's
# midpoint-rooted versions of them, in a canonical form, for
# test-root_midpoint.r, so that the tests need no reference package.
#
# Run from the package root, with ecodive installed:
#
#     Rscript data-raw/expected/root_midpoint.r inputs   # the input trees
#     python data-raw/expected/root_midpoint.py          # scikit-bio's outputs
#     Rscript data-raw/expected/root_midpoint.r          # folds them in
#
# References:
# * scikit-bio 0.7.4 (BSD-3): TreeNode.root_at_midpoint(reset=True,
#   branch_attrs=[], root_name=None), QIIME 2's call, and the same with
#   branch_attrs=["name"]; faith_pd(), unweighted_unifrac() and
#   weighted_unifrac() on its rooted 50-tip tree. Lengths are hexadecimal
#   floats, read back exactly.
# * phangorn and phytools (GPL; output only, run as black boxes): midpoint()
#   and midpoint.root(), compared with ecodive on where the root is (the
#   tips below each child of the root, and every tip's distance from the
#   root). Printed, and phangorn's results stored for the trees without
#   ties.
#
# The canonical form of a rooted tree: one row per node in preorder
# (children in order), giving the row of its parent, the smallest tip
# number below it, its numbers of tips and of nodes below it (itself
# included), the length of the branch above it and its label.

dir <- file.path('data-raw', 'expected', 'root_midpoint')
dir.create(dir, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(TRUE)

fmt <- function (x) sprintf('%.17g', x)


# ---- Input trees -------------------------------------------------------

# A random tree of n tips t1 .. tn, made by joining random pairs; internal
# nodes are labelled n1, n2, ... and the root `root`. Unrooted trees end in a
# basal trichotomy. Lengths have `digits` significant digits.
rand_tree <- function (n, rooted, digits = 17) {
  fmt <- function (x) sprintf('%.*g', digits, x)
  nodes <- paste0('t', seq_len(n))
  k     <- 0L
  while (length(nodes) > (if (rooted) 2L else 3L)) {
    ij <- sample.int(length(nodes), 2L)
    k  <- k + 1L
    nodes <- c(nodes[-ij], sprintf(
      '(%s:%s,%s:%s)n%d',
      nodes[ij[1]], fmt(rexp(1)), nodes[ij[2]], fmt(rexp(1)), k ))
  }
  paste0('(', paste0(nodes, ':', fmt(rexp(length(nodes))), collapse = ','), ')root;')
}

# A phylo as Newick, lengths with 17 significant digits.
to_newick <- function (tree) {
  ntip <- length(tree$tip.label)
  kids <- split(seq_len(nrow(tree$edge)), factor(tree$edge[, 1], levels = seq_len(ntip + tree$Nnode)))
  lab  <- function (v) if (v <= ntip) tree$tip.label[v] else if (is.null(tree$node.label)) '' else tree$node.label[v - ntip]
  rec  <- function (v) {
    e <- kids[[v]]
    if (!length(e)) return (lab(v))
    paste0('(', paste0(vapply(e, function (i)
      paste0(rec(tree$edge[i, 2]), ':', fmt(tree$edge.length[i])), ''), collapse = ','),
      ')', lab(v))
  }
  paste0(rec(setdiff(tree$edge[, 1], tree$edge[, 2])), ';')
}

make_inputs <- function () {
  library(ecodive)
  set.seed(81)
  trees <- c(
    doc            = '((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;',
    ex_tree        = to_newick(ex_tree),
    rand50         = rand_tree(50, rooted = FALSE),
    rand500        = rand_tree(500, rooted = TRUE),
    rand10000      = rand_tree(10000, rooted = FALSE, digits = 8),
    ties_balanced  = '((a:1,b:1)n1:1,(c:1,d:1)n2:1,((e:1,f:1)n4:1,(g:1,h:1)n5:1)n6:1)r;',
    ties_caterpillar = '(a:1,(b:1,(c:1,(d:1,(e:1,(f:1,g:1)n5:1)n4:1)n3:1)n2:1)n1:1)r;',
    ties_two_diameters = '((a:2,b:2)x:1,(c:3,d:1)y:1,(e:2,f:2)z:1)r;',
    case1_node     = '((a:2,b:1)x:1,c:1,d:1)r;',
    case1_root     = '((a:1,b:1)x:1,(c:1,d:1)y:1,e:0.5)r;',
    zero_tip       = '((a:0,b:1)x:2,(c:1,d:0)y:1,e:3)r;',
    zero_mid       = '((a:2,b:1)x:0,(c:2,d:1)y:0,e:1)r;',
    zero_mid2      = '((a:2,(b:0,z:0)y:0)x:0,c:2,d:1)r;',
    polytomy       = '((a:1,b:2,c:3,d:1)x:2,(e:1,f:1,g:5)y:1,h:2)r;',
    one_child      = '((a:1,(b:2)p:1)x:1,c:3,d:2)r;',
    one_child_root = '(((a:1,b:3)x:1)c:1)o;',
    one_child_root2 = '(((a:1,b:3)x:1,(e:2,f:1)y:2)c:1)o;',
    chosen_one_child = '((a:1)p:1,(b:1,c:2)x:1)r;',
    star3          = '(a:1,b:2,c:3)r;',
    rooted_side1   = '(a:1,(b:1,c:2)x:1)r;',
    negative       = '((a:3,b:-1)x:1,c:2,d:1)r;',
    two_tips       = '(a:1,b:3)r;' )

  writeLines(
    c('name\tnewick', paste0(names(trees), '\t', trees)),
    file.path(dir, 'trees.tsv') )

  # Counts on rand50 for the downstream checks: 6 samples, many zeros.
  tips   <- read_tree(trees[['rand50']])$tip.label
  counts <- matrix(rpois(6 * 50, 3) * rbinom(6 * 50, 1, 0.4), 6, 50,
                   dimnames = list(paste0('S', 1:6), tips))
  write.csv(counts, file.path(dir, 'counts.csv'), quote = FALSE)
}

if (identical(args, 'inputs')) {
  make_inputs()
  quit(save = 'no')
}


# ---- Fold scikit-bio's outputs in, and cross-check ------------------------

library(ecodive)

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

trees <- read.delim(file.path(dir, 'trees.tsv'), stringsAsFactors = FALSE, quote = '')
trees <- setNames(trees$newick, trees$name)

read_rooted <- function (f) read.delim(
  file.path(dir, f), stringsAsFactors = FALSE,
  colClasses = c(length = 'character', name = 'character'), quote = '')
ref <- read_rooted('rooted.tsv')
if (file.exists(file.path(dir, 'rooted_large.tsv')))  # not committed
  ref <- rbind(ref, read_rooted('rooted_large.tsv'))
ref$length <- ifelse(nzchar(ref$length), as.numeric(ref$length), NA_real_)
ref$name[is.na(ref$name)] <- ''

expected <- list()
cat('ecodive vs scikit-bio (largest relative length difference):\n')
for (nm in setdiff(names(trees), 'two_tips')) {
  for (mode in c('node', 'edge')) {
    r <- ref[ref$tree == nm & ref$mode == mode, -(1:2)]
    if (!nrow(r)) next
    rownames(r) <- NULL
    tr <- read_tree(trees[[nm]])
    t0 <- proc.time()[[3]]
    rt <- root_midpoint(tr, edge_labels = mode == 'edge')
    secs <- proc.time()[[3]] - t0
    e  <- canon(rt)
    same <- identical(e[, c(1:5, 7)], r[, c(1:5, 7)])
    rd   <- max(c(0, abs(e$length - r$length) / pmax(abs(r$length), 1e-300)), na.rm = TRUE)
    cat(sprintf('  %-20s %-4s structure %s, %g%s\n', nm, mode,
                if (same) 'identical' else 'DIFFERENT', rd,
                if (nm == 'rand10000' && mode == 'node') sprintf(' (%.3f s)', secs) else ''))
    if (!same) { print(head(merge(e, r, by = 'row'), 20)) }
    if (nm != 'rand10000') expected[[paste0(nm, '/', mode)]] <- r
  }
}

# The two-tip tree, by hand: the root halfway between the tips; b (the
# farther from the root) is climbed from, so it comes first.
expected[['two_tips/node']] <- expected[['two_tips/edge']] <- data.frame(
  row = 1:3, parent = c(0L, 1L, 1L), min_tip = c(1L, 2L, 1L),
  n_tips = c(2L, 1L, 1L), n_nodes = c(3L, 1L, 1L),
  length = c(NA, 2, 2), name = c('', '', ''), stringsAsFactors = FALSE )

# Downstream.
counts <- as.matrix(read.csv(file.path(dir, 'counts.csv'), row.names = 1, check.names = FALSE))
ds     <- read.delim(file.path(dir, 'downstream.tsv'), stringsAsFactors = FALSE,
                     colClasses = 'character', quote = '')
ds$value <- as.numeric(ds$value)
rt  <- root_midpoint(read_tree(trees[['rand50']]))
f   <- faith(counts, tree = rt)
fr  <- setNames(ds$value[ds$metric == 'faith_pd'], ds$sample1[ds$metric == 'faith_pd'])
cat(sprintf('faith(): largest relative difference %g\n', max(abs(f[names(fr)] - fr) / fr)))
for (m in c('unweighted_unifrac', 'weighted_unifrac')) {
  d  <- as.matrix(get(m)(counts, tree = rt))
  dm <- ds[ds$metric == m, ]
  v  <- d[cbind(dm$sample1, dm$sample2)]
  cat(sprintf('%s(): largest absolute difference %g\n', m, max(abs(v - dm$value))))
}


# ---- phangorn and phytools (GPL, output only) ----------------------------

# Where the root is: each tip's distance from it, and the tips below each of
# its children (as sorted strings), in a canonical order.
root_position <- function (tree) {
  ntip <- length(tree$tip.label)
  N    <- ntip + tree$Nnode
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  dep  <- numeric(N); par <- integer(N); par[tree$edge[, 2]] <- tree$edge[, 1]
  pl   <- numeric(N); pl[tree$edge[, 2]] <- tree$edge.length
  depth <- function (v) { d <- 0; while (v != root) { d <- d + pl[v]; v <- par[v] }; d }
  top   <- function (v) { while (par[v] != root) v <- par[v]; v }
  sides <- vapply(seq_len(ntip), top, 1L)
  groups <- sort(vapply(split(tree$tip.label, sides), function (x) paste(sort(x), collapse = ','), ''))
  list(
    depth  = setNames(vapply(seq_len(ntip), depth, 0), tree$tip.label),
    groups = unname(groups) )
}

phangorn <- list()
lib <- Sys.getenv('REF_LIB', unset = NA)
if (!is.na(lib) && requireNamespace('phangorn', lib.loc = lib, quietly = TRUE)) {

  loadNamespace('phangorn', lib.loc = lib)
  loadNamespace('phytools', lib.loc = lib)
  cat(sprintf('\nphangorn %s, phytools %s vs ecodive (root position):\n',
              packageVersion('phangorn', lib.loc = lib), packageVersion('phytools', lib.loc = lib)))
  for (nm in names(trees)) {
    tr <- read_tree(trees[[nm]])
    e  <- root_position(root_midpoint(tr))
    for (pkg in c('phangorn', 'phytools')) {
      o <- tryCatch(
        if (pkg == 'phangorn') phangorn::midpoint(tr) else phytools::midpoint.root(tr),
        error = function (err) conditionMessage(err) )
      if (is.character(o)) { cat(sprintf('  %-20s %-8s error: %s\n', nm, pkg, o)); next }
      p  <- root_position(o)
      dd <- max(abs(p$depth[names(e$depth)] - e$depth))
      cat(sprintf('  %-20s %-8s groups %s, depths %g\n', nm, pkg,
                  if (identical(p$groups, e$groups)) 'same' else 'DIFFER', dd))
      if (pkg == 'phangorn' && nm != 'rand10000') phangorn[[nm]] <- p
    }
  }
}

out <- list(
  trees    = trees[setdiff(names(trees), 'rand10000')],
  expected = expected[order(names(expected))],
  counts   = counts,
  downstream = ds,
  phangorn = phangorn )
saveRDS(out, file.path('tests', 'full', 'expected', 'root_midpoint.rds'), version = 2)
cat('wrote tests/full/expected/root_midpoint.rds\n')
