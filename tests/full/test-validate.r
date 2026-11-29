#test_that("validation", {
  
  env <- new.env()
  
  
  
  
  # assert_integer_counts() ====
  
  env$counts <- counts_p
  expect_error(assert_integer_counts(env))



  # validate_pairs() ====

  # Samples in columns: counts has 5, so 10 pairs.
  env$margin <- 2L

  env$counts <- matrix(nrow = 5, ncol = 0)
  expect_error(validate_pairs(env))

  env$counts <- counts

  env$pairs <- function (i,j) list()
  expect_error(validate_pairs(env))

  env$pairs <- TRUE; expect_error(validate_pairs(env))
  env$pairs <- 1.5;  expect_error(validate_pairs(env))
  env$pairs <- -1;   expect_error(validate_pairs(env))
  env$pairs <- 100;  expect_error(validate_pairs(env))

  env$pairs <- 2:5
  expect_silent(validate_pairs(env))

  env$pairs <- c(F,F,T,T,T,F,F,F,F,F)
  expect_silent(validate_pairs(env))




  # validate_alpha() ====

  env$alpha <- 1L
  expect_silent(validate_alpha(env))




  # validate_cpus() ====

  env$cpus <- 1
  expect_silent(validate_cpus(env))

  # Beyond the integer range: a clear error, not a failure inside C.
  env$cpus <- 1e10
  expect_error(validate_cpus(env), '`cpus` must be')
  env$cpus <- Inf
  expect_error(validate_cpus(env), '`cpus` must be')
  env$cpus <- 1


  # validate_seed() ====

  # -2^31 is NA_integer_.
  env$seed <- -2^31
  expect_error(validate_seed(env), '`seed` must be')
  env$seed <- -2^31 + 1
  expect_silent(validate_seed(env))
  expect_identical(env$seed, -.Machine$integer.max)




  # validate_power() ====

  env$power <- 1L
  expect_silent(validate_power(env))



  
  # validate_norm() ====

  env$norm <- 'badoption'
  expect_error(validate_norm(env))

  env$norm <- 'chord'
  expect_silent(validate_norm(env))

  env$counts <- counts
  env$norm   <- 'percent'
  expect_silent(validate_norm(env))

  env$counts <- counts
  env$norm   <- 'binary'
  expect_silent(validate_norm(env))

  env$counts <- counts
  env$norm   <- 'clr'
  expect_silent(validate_norm(env))

  env$counts <- counts
  env$norm   <- 'none'
  expect_silent(validate_norm(env))



  # validate_margin() ====

  # A fractional margin was truncated to 1.
  for (bad in list(1.5, 0, 3, NA, '1', c(1, 2))) {
    env$margin <- bad
    expect_error(validate_margin(env), '`margin` must be 1 or 2')
  }
  env$margin <- 2
  expect_silent(validate_margin(env))
  expect_identical(env$margin, 2L)



  # validate_tree() ====

  env$counts <- counts[1:3,,drop=FALSE]
  env$margin <- 1L
  tree2      <- tree
  tree2$edge.length <- as.integer(tree$edge.length * 100)
  tree2$edge <- matrix(
    data     = as.numeric(tree$edge),
    nrow     = nrow(tree$edge),
    ncol     = ncol(tree$edge),
    dimnames = dimnames(tree$edge) )
  env$tree <- tree2
  expect_silent(validate_tree(env))
  
  env$counts <- t(counts[1:3,,drop=FALSE])
  env$margin <- 2L
  expect_silent(validate_tree(env))

  
  env$counts <- counts[,1:4,drop=FALSE]
  env$margin <- 1L
  env$tree   <- tree
  expect_silent(validate_tree(env))
  
  env$counts <- t(counts[,1:4,drop=FALSE])
  env$margin <- 2L
  expect_silent(validate_tree(env))

  



  # validate_counts() ====

  env$tree   <- NULL
  env$counts <- counts
  env$margin <- 1L
  attr(env$counts, 'tree') <- tree
  expect_silent(validate_counts(env))

  # An rbiom-like object whose table is a data frame (samples in columns)
  # works like the matrix in every function that takes counts.
  rb_m <- matrix((1:200 * 7) %% 11, 10, dimnames = list(paste0('F', 1:10), paste0('S', 1:20)))
  rb   <- structure(list(counts = as.data.frame(rb_m)), class = 'rbiom')
  expect_identical(pca(rb, cpus = 1), pca(rb_m, margin = 2, cpus = 1))
  expect_identical(normalize(rb, 'percent', cpus = 1), normalize(rb_m, 'percent', margin = 2, cpus = 1))
  expect_identical(rarefy(rb, depth = 30, cpus = 1), rarefy(rb_m, depth = 30, margin = 2, cpus = 1))
  expect_identical(bray(rb, cpus = 1), bray(rb_m, margin = 2, cpus = 1))
  expect_identical(shannon(rb, cpus = 1), shannon(rb_m, margin = 2, cpus = 1))
  rb_o <- pcoa(bray(rb_m, margin = 2, cpus = 1), cpus = 1)
  expect_identical(pcoa_biplot(rb_o, rb, cpus = 1), pcoa_biplot(rb_o, rb_m, margin = 2, cpus = 1))
  expect_identical(
    envfit(rb_o, counts = rb, permutations = 9, cpus = 1),
    envfit(rb_o, counts = rb_m, margin = 2, permutations = 9, cpus = 1) )



  
  
  # validate_pseudocount() ====
  
  # Mock constants used in validate.r
  NORM_PERCENT <- 1L
  NORM_CLR     <- 2L
  
  # 1. Ignore when norm is NOT CLR
  # ----------------------------------------------------------------
  env$norm        <- NORM_PERCENT
  env$pseudocount <- 999
  env$counts      <- matrix(1:4, 2, 2)
  expect_silent(validate_pseudocount(env))
  expect_equal(env$pseudocount, 0)
  
  
  # 2. Explicit Pseudocount (Valid)
  # ----------------------------------------------------------------
  env$norm        <- NORM_CLR
  env$pseudocount <- 0.1
  expect_silent(validate_pseudocount(env))
  expect_equal(env$pseudocount, 0.1)
  
  
  # 3. Explicit Pseudocount (Invalid inputs)
  # ----------------------------------------------------------------
  env$norm <- NORM_CLR
  
  env$pseudocount <- -1
  expect_error(validate_pseudocount(env), "pseudocount` must be a single positive number")
  
  env$pseudocount <- 0
  expect_error(validate_pseudocount(env), "pseudocount` must be a single positive number")
  
  env$pseudocount <- c(1, 2)
  expect_error(validate_pseudocount(env), "pseudocount` must be a single positive number")
  
  env$pseudocount <- NA_real_
  expect_error(validate_pseudocount(env), "pseudocount` must be a single positive number")
  
  env$pseudocount <- "string"
  expect_error(validate_pseudocount(env), "pseudocount` must be a single positive number")
  
  
  # 4. Data Validation: Negative / Infinite / NA values in counts
  # ----------------------------------------------------------------
  env$norm        <- NORM_CLR
  env$pseudocount <- NULL
  
  env$counts <- matrix(c(1, 2, -1, 4), 2, 2)
  expect_error(validate_pseudocount(env), "contains negative values")
  
  env$counts <- matrix(c(1, 2, Inf, 4), 2, 2)
  expect_error(validate_pseudocount(env), "contains non-finite values")
  
  env$counts <- matrix(c(1, 2, NA, 4), 2, 2)
  expect_error(validate_pseudocount(env), "contains non-finite values")
  
  
  # 5. Auto-detection: Dense Matrix
  # ----------------------------------------------------------------
  env$norm <- NORM_CLR
  
  # Case: No zeros -> No change
  env$counts      <- matrix(1:4, 2, 2)
  env$pseudocount <- NULL
  expect_silent(validate_pseudocount(env))
  expect_equal(env$pseudocount, 0)
  
  # Case: Zeros present -> Warning + Default (min/2)
  env$counts      <- matrix(c(0, 10, 20, 30), 2, 2) # min non-zero is 10
  env$pseudocount <- NULL
  expect_warning(validate_pseudocount(env), "Zeros detected")
  expect_equal(env$pseudocount, 5) # 10 / 2
  
  # Case: All zeros -> Error
  env$counts      <- matrix(0, 2, 2)
  env$pseudocount <- NULL
  expect_error(validate_pseudocount(env), "`counts` contains only zeros; cannot perform CLR")
  env$norm <- NORM_LOG
  expect_error(validate_pseudocount(env), "`counts` contains only zeros; cannot perform log normalization")
  env$norm <- NORM_CLR
  
  # Case: All same value -> Error
  env$counts      <- matrix(1, 2, 2)
  env$pseudocount <- NULL
  expect_error(validate_pseudocount(env), "`counts` contains a single unique value")
  
  
  # 6. Auto-detection: Sparse Matrix (slam::simple_triplet_matrix)
  # ----------------------------------------------------------------
  
  if (requireNamespace("slam", quietly=TRUE)) {
  
  # Case: Implicit zeros (v has length < nrow*ncol)
  # Matrix: 10  0
  #          0 20
  stm <- slam::simple_triplet_matrix(i=c(1,2), j=c(1,2), v=c(10,20), nrow=2, ncol=2)
  
  env$counts      <- stm
  env$pseudocount <- NULL
  expect_warning(validate_pseudocount(env), "Zeros detected")
  expect_equal(env$pseudocount, 5) # 10 / 2
  
  # Case: Explicit zeros in v
  stm_explicit <- slam::simple_triplet_matrix(i=c(1,1,2,2), j=c(1,2,1,2), v=c(10,0,0,20), nrow=2, ncol=2)
  
  env$counts      <- stm_explicit
  env$pseudocount <- NULL
  expect_warning(validate_pseudocount(env), "Zeros detected")
  expect_equal(env$pseudocount, 5)
  }
  
  
  # 7. Auto-detection: Sparse Matrix (Matrix::dgCMatrix)
  # ----------------------------------------------------------------
  if (requireNamespace("Matrix", quietly=TRUE)) {
  
  # Case: Implicit zeros
  dgc <- Matrix::Matrix(c(10, 0, 0, 20), 2, 2, sparse=TRUE)
  
  env$counts      <- dgc
  env$pseudocount <- NULL
  expect_warning(validate_pseudocount(env), "Zeros detected")
  expect_equal(env$pseudocount, 5) # 10 / 2
  
  # Case: Fully dense sparse matrix (no zeros)
  dgc_full <- Matrix::Matrix(c(1:4), 2, 2, sparse=TRUE)
  
  env$counts      <- dgc_full
  env$pseudocount <- NULL
  expect_silent(validate_pseudocount(env))
  expect_equal(env$pseudocount, 0)
  }




  # validate_counts() with rbiom, phyloseq and (Tree)SummarizedExperiment
  # objects: small stand-ins with the same slots, then the real objects
  # where their packages are installed.

  env$tree   <- NULL
  env$counts <- 1:10
  expect_silent(validate_counts(env))

  mc  <- matrix(c(0, 1, 2, 3, 0, 5, 4, 4), 2, dimnames = list(c('a', 'b'), paste0('OTU', 1:4)))
  mt  <- read_tree('((OTU1:1,OTU2:1):1,(OTU3:1,OTU4:1):1);')
  cls <- new.env()
  mock <- function (name, ...) new(getClass(name, where = cls), ...)
  setClass('mock_otu', contains = 'matrix', representation(taxa_are_rows = 'logical'), where = cls)
  setClass('mock_list', representation(data = 'list'), where = cls)
  setClass('phyloseq', representation(otu_table = 'ANY', phy_tree = 'ANY'), where = cls)
  setClass('SummarizedExperiment', representation(assays = 'ANY'), where = cls)
  setClass('TreeSummarizedExperiment', representation(assays = 'ANY', rowTree = 'list'), where = cls)

  ref_f <- faith(mc, tree = mt)
  ref_s <- shannon(mc)
  ps_rows <- mock('phyloseq', otu_table = mock('mock_otu', t(mc), taxa_are_rows = TRUE),  phy_tree = mt)
  ps_cols <- mock('phyloseq', otu_table = mock('mock_otu', mc,    taxa_are_rows = FALSE), phy_tree = mt)
  expect_identical(faith(ps_rows), ref_f)    # the tree from the object
  expect_identical(faith(ps_cols), ref_f)
  se  <- mock('SummarizedExperiment', assays = mock('mock_list', data = list(t(mc))))
  tse <- mock('TreeSummarizedExperiment', assays = mock('mock_list', data = list(t(mc))), rowTree = list(mt))
  expect_identical(shannon(se), ref_s)
  expect_identical(faith(tse), ref_f)
  rb  <- structure(list(counts = t(mc), tree = mt), class = 'rbiom')
  expect_identical(faith(rb), ref_f)
  expect_identical(faith(structure(mc, tree = mt)), ref_f)  # a `tree` attribute
  # An rbiom object holding a data frame.
  rb$counts <- as.data.frame(t(mc))
  expect_identical(shannon(rb), ref_s)
  # Remove the stand-in classes, which R's class cache would otherwise
  # return in place of the real phyloseq / SummarizedExperiment classes
  # below and in later test files (they fail validObject() there).
  for (k in c('TreeSummarizedExperiment', 'SummarizedExperiment', 'phyloseq', 'mock_list', 'mock_otu'))
    removeClass(k, where = cls)
  remove('cls')

  # Repeated (i, j) entries of a triplet matrix are summed before the
  # checks for negative values.
  if (requireNamespace('slam', quietly = TRUE)) {
    sd <- matrix(c(3, 1, 2, 3, 0, 5, 4, 4), 2)
    st <- slam::as.simple_triplet_matrix(sd)
    st$i <- c(st$i, 1L); st$j <- c(st$j, 1L); st$v <- c(st$v, -1)
    sd[1, 1] <- 2
    expect_equal(as.vector(bray(st, norm = 'hellinger')), as.vector(bray(sd, norm = 'hellinger')))
    st$v[length(st$v)] <- -4
    expect_error(bray(st, norm = 'hellinger'), 'negative values')
  }

  if (requireNamespace('rbiom', quietly = TRUE)) {

    hmp50 <- do.call(`::`, list('rbiom', 'hmp50'))

    env$tree   <- NULL
    env$counts <- Matrix::t(hmp50$counts)
    expect_silent(validate_counts(env))

    env$tree   <- NULL
    env$counts <- hmp50
    expect_silent(validate_counts(env))

    conversions <- list(
      phyloseq                 = 'convert_to_phyloseq',
      TreeSummarizedExperiment = 'convert_to_TSE',
      SummarizedExperiment     = 'convert_to_SE' )

    for (pkg in names(conversions)) {
      if (!requireNamespace(pkg, quietly = TRUE)) next
      convert    <- do.call(`::`, list('rbiom', conversions[[pkg]]))
      env$tree   <- NULL
      env$counts <- convert(hmp50)
      expect_silent(validate_counts(env), info = pkg)
    }
  }

#})
