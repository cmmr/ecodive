#test_that("lefse_taxonomy", {

  # lefse(taxonomy =) and the clade tree: LEfSe 1.1.2 on leaf-level tables
  # whose names are lineages (its add_missing_levels() builds the clades),
  # with its jitter and subsamples injected; taxonomy_tree() and
  # taxonomy_table() by hand; input forms, threads, the wrapper, errors.
  # Fixture: data-raw/expected/lefse_taxonomy.r and .py.

  fx  <- readRDS(file.path('expected', 'lefse_taxonomy.rds'))
  rel <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
  tax <- fx$taxonomy


  # -----------------------------------------------------------------------
  # LEfSe 1.1.2, with its jitter and subsamples.
  # -----------------------------------------------------------------------

  for (nm in names(fx$cases)) {
    cs  <- fx$cases[[nm]]
    st  <- cs$settings
    inp <- fx$inputs[[st$input]]

    r0 <- lefse(inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax,
                p_adjust = 'none', min_subgroup = st$min_c, cpus = 1L)
    sc <- r0$feature[r0$wilcoxon %in% TRUE]
    expect_true(setequal(sc, names(cs$lda)), info = nm)

    d <- lefse_details(
      inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax,
      p_adjust = 'none', min_subgroup = st$min_c, n_boots = st$n_boots,
      boot_fraction = st$f, jitter = cs$jitter[, sc, drop = FALSE],
      boots = cs$boots, cpus = 2L )
    r <- d$result
    f <- r$feature

    # The same clades, every one tested.
    expect_true(setequal(f, names(cs$kw_p)), info = nm)
    expect_true(rel(attr(r, 'means')[, f], cs$means[, f]) < 1e-12, info = nm)
    ok <- !is.na(cs$kw_p[f])
    expect_identical(is.na(r$p_value), unname(!ok), info = nm)
    expect_true(rel(r$p_value[ok], cs$kw_p[f][ok]) < 1e-12, info = nm)
    expect_identical(unname(r$wilcoxon), unname(cs$wilcoxon[f]), info = nm)
    i <- match(names(cs$lda), f)
    expect_true(rel(r$lda_score[i], unname(cs$lda)) < 1e-6, info = nm)
    expect_identical(r$reject[i], unname(cs$lda) > 2, info = nm)
    expect_identical(sum(r$reject), sum(cs$lda > 2), info = nm)

    # Without injected draws, the tests agree; the scores are close.
    expect_identical(r0$p_value, r$p_value, info = nm)
    expect_identical(r0$wilcoxon, r$wilcoxon, info = nm)
  }

  # The rescaled clade table is LEfSe's, bit for bit.
  inp <- fx$inputs$two
  env <- new.env()
  env$counts <- inp$counts; env$margin <- 1L; env$taxonomy <- tax; env$cpus <- 1L
  tt  <- lefse_clades(env, list(features = colnames(inp$counts), n = nrow(inp$counts), samples = NULL), inp$counts)
  mul <- ifelse(tt$div == 0, 0, 1e6 / tt$div)
  norm <- .Call(C_lefse_columns, env$counts, 1L, mul, seq_len(nrow(tt$clades)) - 1L, 1L)
  expect_identical(unname(norm), unname(fx$cases$two$norm[, tt$clades$label]))


  # -----------------------------------------------------------------------
  # The result.
  # -----------------------------------------------------------------------

  inp <- fx$inputs$sub
  r   <- lefse(inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax, cpus = 1L)
  tr  <- attr(r, 'tree')
  expect_inherits(tr, 'phylo')
  expect_identical(names(r)[1:4], c('feature', 'rank', 'clade', 'enriched'))
  expect_identical(levels(r$rank), colnames(tax))
  expect_identical(attr(r, 'ranks'), colnames(tax))
  expect_identical(sort(c(tr$tip.label, tr$node.label[-1])), sort(r$feature))
  expect_identical(colnames(attr(r, 'means')), r$feature)
  expect_identical(r$clade, sub('.*\\|', '', r$feature))
  expect_identical(as.integer(r$rank), lengths(strsplit(r$feature, '|', fixed = TRUE)))
  # Rows in preorder: each clade after its parent, children by name.
  par <- sub('\\|[^|]*$', '', r$feature)
  expect_true(all(match(par[r$rank != 'Kingdom'], r$feature) < which(r$rank != 'Kingdom')))
  expect_identical(r$feature, r$feature[order(r$feature, method = 'radix')])

  # Threads, and sparse input.
  r1 <- lefse(inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax, cpus = 1L)
  r4 <- lefse(inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax, cpus = 4L)
  expect_identical(r1, r4)
  if (requireNamespace('slam', quietly = TRUE)) {
    st <- slam::as.simple_triplet_matrix(inp$counts)
    expect_identical(lefse(st, inp$class, subgroups = inp$subclass, taxonomy = tax, cpus = 2L), r1)
  }
  if (requireNamespace('Matrix', quietly = TRUE)) {
    dg <- methods::as(t(inp$counts), 'CsparseMatrix')
    expect_identical(lefse(dg, inp$class, subgroups = inp$subclass, taxonomy = tax, margin = 2L, cpus = 2L), r1)
  }

  # Through da_test(), and the plot.
  expect_identical(da_test(inp$counts, 'lefse', inp$class, subgroups = inp$subclass, taxonomy = tax, cpus = 1L), r1)
  grDevices::pdf(NULL)
  expect_identical(withVisible(plot(r1))$value, r1)
  lay <- plot(r1, type = 'cladogram')
  grDevices::dev.off()
  expect_identical(nrow(lay), length(tr$tip.label) + tr$Nnode)

  # taxonomy = NULL is unchanged; a one-rank taxonomy of the feature names
  # tests the features themselves.
  x   <- fx$inputs$two$counts
  g   <- fx$inputs$two$class
  r0  <- lefse(x, g, cpus = 1L)
  rf  <- lefse(x, g, taxonomy = cbind(Feature = colnames(x)), cpus = 1L)
  i   <- match(r0$feature, rf$feature)
  expect_identical(rf$kw_stat[i], r0$kw_stat)
  expect_identical(rf$p_value[i], r0$p_value)
  expect_identical(rf$wilcoxon[i], r0$wilcoxon)
  expect_identical(unname(attr(rf, 'means')[, i]), unname(attr(r0, 'means')))

  # total = NULL: the clade sums as they are.
  rn <- lefse_details(x, g, taxonomy = tax, total = NULL, cpus = 1L)
  expect_true(is.na(attr(rn$result, 'total')))
  kg <- rn$result$feature == 'k__Bacteria'
  expect_equal(as.vector(attr(rn$result, "means")[, kg]), as.vector(tapply(rowSums(x), g, mean)), tolerance = 1e-12)


  # -----------------------------------------------------------------------
  # taxonomy_tree() by hand.
  # -----------------------------------------------------------------------

  tb <- rbind(
    c('B', 'x',  'u'),
    c('A', 'y',  NA),
    c('B', 'x',  'v'),
    c('A', 'y',  'w'),
    c('B', NA,   'z'),     # stops at rank 1: z is never reached
    c(NA,  'q',  'q'),     # no rank-1 name: in no clade
    c('C', 'y',  ''),      # "" is missing; y under C is another clade
    c('A', 'Y',  'w') )
  colnames(tb) <- c('R1', 'R2', 'R3')
  tt <- taxonomy_tree(taxonomy_table(tb))
  cl <- tt$clades
  expect_identical(cl$label, c('A', 'A|Y', 'A|Y|w', 'A|y', 'A|y|w', 'B', 'B|x', 'B|x|u', 'B|x|v', 'C', 'C|y'))
  expect_identical(cl$rank, c(1L, 2L, 3L, 2L, 3L, 1L, 2L, 3L, 3L, 1L, 2L))
  expect_identical(cl$name, c('A', 'Y', 'w', 'y', 'w', 'B', 'x', 'u', 'v', 'C', 'y'))
  expect_identical(cl$parent, c(0L, 1L, 2L, 1L, 4L, 0L, 6L, 7L, 7L, 0L, 10L))
  tr <- tt$tree
  expect_identical(tr$tip.label, c('A|Y|w', 'A|y|w', 'B|x|u', 'B|x|v', 'C|y'))
  expect_identical(tr$node.label, c('', 'A', 'A|Y', 'A|y', 'B', 'B|x', 'C'))
  expect_identical(tr$Nnode, 7L)
  expect_identical(tr$edge.length, rep(1, 11))
  expect_identical(attr(tr, 'ranks'), colnames(tb))
  expect_identical(tr$edge[, 2L], cl$node)
  expect_identical(tr$edge[1L, 1L], 6L)    # the root, Ntip + 1
  # Each feature's clades.
  expect_identical(tt$clade[1, ], c(6L, 7L, 8L))
  expect_identical(tt$clade[2, ], c(1L, 4L, NA))
  expect_identical(tt$clade[5, ], c(6L, NA, NA))
  expect_identical(tt$clade[6, ], c(NA_integer_, NA, NA))
  expect_identical(tt$clade[7, ], c(10L, 11L, NA))
  # Rank-1 clades in the order of their first feature.
  expect_identical(cl$label[tt$rank1], c('B', 'A', 'C'))
  # A tree tree_plot() can draw: valid and in preorder.
  expect_identical(tree_preorder(tr), c(6L, 7L, 8L, 1L, 9L, 2L, 10L, 11L, 3L, 4L, 12L, 5L))

  # The divisor: rank-1 clades and the feature with no rank-1 name.
  x8 <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8,  8, 7, 6, 5, 4, 3, 2, 1), 2, byrow = TRUE)
  res <- .Call(C_lefse_clades, x8, 1L, {m <- tt$clade; m[is.na(m)] <- 0L; m - 1L},
               nrow(cl), tt$rank1 - 1L, 1L)
  expect_identical(res$div, rowSums(x8))
  dense <- matrix(0, 2, nrow(cl))
  dense[cbind(res$i, res$j)] <- res$v
  expect_identical(dense[, 1L], x8[, 2] + x8[, 4] + x8[, 8])
  expect_identical(dense[, 6L], x8[, 1] + x8[, 3] + x8[, 5])
  expect_identical(dense[, 11L], x8[, 7])

  # A one-child clade, and a deeper tree's walk.
  t1 <- taxonomy_tree(taxonomy_table(rbind(c('A', 'b', 'c'), c('A', 'b', 'd'))))
  expect_identical(t1$tree$node.label, c('', 'A', 'A|b'))
  expect_identical(t1$tree$Nnode, 3L)


  # -----------------------------------------------------------------------
  # Input forms of `taxonomy`.
  # -----------------------------------------------------------------------

  x  <- fx$inputs$two$counts
  g  <- fx$inputs$two$class
  ref <- lefse(x, g, taxonomy = tax, cpus = 1L)

  # By row names, in any order; extra rows are fine.
  tn <- tax
  rownames(tn) <- colnames(x)
  tn <- rbind(tn[rev(seq_len(nrow(tn))), ], extra = rep('k__Other', ncol(tn)))
  expect_identical(lefse(x, g, taxonomy = tn, cpus = 1L), ref)

  # A data frame, with factors, and rbiom's `.otu` column.
  df <- data.frame(.otu = colnames(x), tax, stringsAsFactors = TRUE)
  df <- df[sample(nrow(df)), ]
  expect_identical(lefse(x, g, taxonomy = df, cpus = 1L), ref)

  # Lineage strings, by name and by position; spaces around ";" trimmed.
  lin <- apply(tax, 1L, function (z) paste(z[!is.na(z)], collapse = '; '))
  rl  <- lefse(x, g, taxonomy = stats::setNames(lin, colnames(x)), cpus = 1L)
  expect_identical(rl$feature, ref$feature)
  expect_identical(rl$kw_stat, ref$kw_stat)
  expect_identical(levels(rl$rank), paste0('Rank', 1:6))
  expect_identical(lefse(x, g, taxonomy = factor(lin), cpus = 1L)$p_value, ref$p_value)
  tl <- taxonomy_table(c(a = 'k__A;p__B; ;c__C', b = NA, c = 'k__A'))
  expect_identical(unname(tl[1, ]), c('k__A', 'p__B', NA, 'c__C'))
  expect_identical(unname(tl[2, ]), rep(NA_character_, 4))

  # taxonomy = TRUE: stand-ins for phyloseq, rbiom and SummarizedExperiment
  # objects, with the same slots (as test-validate.r's).
  cls  <- new.env()
  mock <- function (name, ...) new(getClass(name, where = cls), ...)
  setClass('mock_otu', contains = 'matrix', representation(taxa_are_rows = 'logical'), where = cls)
  setClass('mock_tax', contains = 'matrix', where = cls)
  setClass('mock_list', representation(data = 'list'), where = cls)
  setClass('phyloseq', representation(otu_table = 'ANY', tax_table = 'ANY'), where = cls)
  setClass('SummarizedExperiment',
           representation(assays = 'ANY', elementMetadata = 'ANY', NAMES = 'ANY'), where = cls)
  obj <- mock('phyloseq', otu_table = mock('mock_otu', x, taxa_are_rows = FALSE), tax_table = mock('mock_tax', tn))
  expect_identical(lefse(obj, g, taxonomy = TRUE, cpus = 1L), ref)
  obj@tax_table <- NULL
  expect_error(lefse(obj, g, taxonomy = TRUE), 'needs a taxonomy table')
  se <- mock('SummarizedExperiment', assays = mock('mock_list', data = list(t(x))),
             elementMetadata = as.data.frame(tax), NAMES = colnames(x))
  expect_identical(lefse(se, g, taxonomy = TRUE, cpus = 1L), ref)
  se@elementMetadata <- data.frame(row.names = colnames(x))
  expect_error(lefse(se, g, taxonomy = TRUE), 'needs a taxonomy table')
  for (k in c('SummarizedExperiment', 'phyloseq', 'mock_list', 'mock_tax', 'mock_otu'))
    removeClass(k, where = cls)
  remove('cls')
  rb <- structure(list(counts = t(x), taxonomy = df), class = 'rbiom')
  expect_identical(lefse(rb, g, taxonomy = TRUE, cpus = 1L), ref)
  expect_error(lefse(x, g, taxonomy = TRUE), 'needs a taxonomy table')


  # -----------------------------------------------------------------------
  # Errors.
  # -----------------------------------------------------------------------

  expect_error(lefse(x, g, taxonomy = list(1)), 'must be a matrix or data frame')
  expect_error(lefse(x, g, taxonomy = tax[1:5, ]), 'has 5 rows, but `counts` has')
  tm <- tax[1:5, ]
  rownames(tm) <- colnames(x)[1:5]
  expect_error(lefse(x, g, taxonomy = tm), 'these features have no row: "F06"')
  tm <- rbind(tn, tn[1, , drop = FALSE])
  expect_error(lefse(x, g, taxonomy = tm), 'duplicated row names')
  expect_error(lefse(x, g, taxonomy = matrix(NA_character_, ncol(x), 2)), 'gives no clades')
  expect_error(lefse(x, g, taxonomy = matrix(character(0), 0, 2)), 'at least one row and one column')
  expect_error(lefse(x, g, taxonomy = character(0)), 'has no features')
  tb2 <- rbind(c('A|B', 'C'), c('A', 'B|C'))
  expect_error(taxonomy_tree(taxonomy_table(tb2)), 'same label .*"A\\|B\\|C"')

#})
