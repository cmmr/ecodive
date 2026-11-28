# Expected results for tests/tinytests/test-assembly_processes.r. Run from
# the package root:
#
#     Rscript data-raw/expected/assembly_processes.r
#
# Writes tests/tinytests/expected/assembly_processes.rds, so that the tests
# need no reference package.
#
# picante 1.8.4, iCAMP 1.9.1 and vegan 2.6-4 (all GPL-2) are output only:
# this script runs them, and their source was never read. Stegen et al.'s
# scripts (no licence) were neither read nor run. ape 5.8.1's
# cophenetic.phylo() gives picante and iCAMP their distances.
#
# What was established from outputs (see plans/assembly_processes.md,
# "Decisions made while implementing"):
#
#   * picante's comdistnt(): weighted = 1/2 [sum_i p_ik min_j d_ij +
#     sum_j p_jl min_i d_ij], unweighted = [sum_i min_j d_ij + sum_j min_i
#     d_ij] / (S_k + S_l); comdist(): sum_ij p_ik p_jl d_ij (unweighted:
#     the mean of the cross block). iCAMP's bmntd() and bmpd() agree.
#   * iCAMP's bNTIn.p() index is (obs - mean(null)) / sd(null) over its
#     detail.null values (checked below), its null a taxa shuffle over
#     every tip of `dis`.
#   * iCAMP's RC.pc(): alpha = (#{null < obs} + #{null == obs} / 2) / rand,
#     RC = 2 alpha - 1 (checked below on its detail.null values); its null
#     communities draw taxa with probability proportional to occupancy and
#     the remaining individuals proportional to mean relative abundance
#     (checked on crafted tables against simulated alternatives).
#   * vegan's raupcrick(): (1 + #{null shared >= obs shared}) / (nsimul + 1),
#     and its null tables are those of oecosimu(method = "r1") after the
#     same set.seed(): rebuilt here and handed to ecodive's internal hook.
#   * iCAMP's qpen(): strict inequalities at both thresholds.
#
# The result is a list:
#
#   counts, tree    a 16 x 120 table rarefied to 400 (two groups of 8 with
#                   different composition, one taxon absent everywhere) and
#                   an rtree(120) over its taxa;
#   groups          the samples' groups;
#   obs             picante's comdistnt() / comdist(), weighted and not
#                   (lower triangles);
#   perms, null     25 shuffles (each row: for every taxon, the position of
#                   the taxon whose tip it takes) and picante's weighted
#                   and unweighted comdistnt() of the table on each shuffled
#                   distance matrix (25 x 120 each);
#   icamp_bnti      iCAMP's bNTIn.p() with 2,000 draws: null mean, null sd
#                   and the index (statistical comparisons only);
#   icamp_rc        iCAMP's RC.pc() with 2,000 draws: RC and the observed
#                   Bray-Curtis;
#   vegan_rc        vegan's raupcrick() on 10 of sipoo's islands: the table,
#                   the 49 null tables of a seeded call, and its result;
#                   and the result of a 1,999-draw call (statistics only);
#   qpen            crafted beta NTI and RC matrices (values at the
#                   thresholds) and qpen()'s processes for them.

suppressMessages({
  library(ape)
  library(picante)
  library(iCAMP)
  library(vegan)
})
stopifnot(packageVersion('picante') == '1.8.4', packageVersion('iCAMP') == '1.9.1')

plain_tree <- function (tr) {
  structure(list(
    edge = unname(tr$edge), edge.length = tr$edge.length,
    tip.label = tr$tip.label, Nnode = tr$Nnode ), class = 'phylo')
}
low <- function (m) { m <- as.matrix(m); unname(m[lower.tri(m)]) }

set.seed(2026)
n <- 16; D <- 120
tree <- rtree(D)
taxa <- tree$tip.label
grp  <- rep(c('A', 'B'), each = n / 2)

# Each group favours one half of the tips, in tree order.
ord  <- tree$edge[tree$edge[, 2] <= D, 2]
pref <- matrix(0, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), taxa))
for (i in seq_len(n)) {
  w <- rgamma(D, 0.3)
  half <- if (grp[[i]] == 'A') ord[1:60] else ord[61:120]
  w[half] <- w[half] * 6
  w[sample(D, 50)] <- 0
  w[[7]] <- 0                                # a taxon absent everywhere
  pref[i, ] <- w / sum(w)
}
counts <- t(apply(pref, 1, function (p) tabulate(sample(D, 400, TRUE, p), D)))
dimnames(counts) <- dimnames(pref)
storage.mode(counts) <- 'integer'
stopifnot(all(rowSums(counts) == 400))

dis <- cophenetic(tree)[taxa, taxa]

obs <- list(
  wmntd = low(comdistnt(counts, dis, abundance.weighted = TRUE)),
  mntd  = low(comdistnt(counts, dis, abundance.weighted = FALSE)),
  wmpd  = low(comdist(counts, dis, abundance.weighted = TRUE)),
  mpd   = low(comdist(counts, dis, abundance.weighted = FALSE)) )
stopifnot(
  max(abs(obs$wmntd - low(bmntd(counts, dis, abundance.weighted = TRUE)))) < 1e-12,
  max(abs(obs$wmpd  - low(bmpd(counts, dis, abundance.weighted = TRUE))))  < 1e-12 )


# Shuffles: taxon f takes the tip of taxon perms[r, f].
R     <- 25
perms <- t(replicate(R, sample(D)))
null  <- list(wmntd = matrix(0, R, n * (n - 1) / 2), mntd = matrix(0, R, n * (n - 1) / 2))
for (r in seq_len(R)) {
  d2 <- dis[perms[r, ], perms[r, ]]
  dimnames(d2) <- list(taxa, taxa)
  null$wmntd[r, ] <- low(comdistnt(counts, d2, abundance.weighted = TRUE))
  null$mntd[r, ]  <- low(comdistnt(counts, d2, abundance.weighted = FALSE))
}


# iCAMP's beta NTI: its index is the SES of its own null values.
bn <- bNTIn.p(
  counts, dis, nworker = 1, rand = 2000, weighted = TRUE,
  output.bMNTD = TRUE, detail.null = TRUE )
rnd <- as.matrix(bn$rand[, -(1:2)])
storage.mode(rnd) <- 'double'
key <- paste(bn$rand[, 1], bn$rand[, 2])
m   <- as.matrix(bn$index)
ij  <- which(lower.tri(m), arr.ind = TRUE)
pos <- match(paste(rownames(m)[ij[, 1]], colnames(m)[ij[, 2]]), key)
nm  <- rowMeans(rnd)[pos]
ns  <- apply(rnd, 1, sd)[pos]
ses <- (low(bn$betaMNTD.obs) - nm) / ns
cat('iCAMP bNTIn.p(): index vs SES of its nulls, max |diff|:', max(abs(ses - low(m))), '\n')
cat('iCAMP observed betaMNTD vs picante, max |diff|:', max(abs(low(bn$betaMNTD.obs) - obs$wmntd)), '\n')
icamp_bnti <- list(mean = nm, sd = ns, index = low(m), n_draws = 2000L)


# iCAMP's RC_bray: its index from its own null values.
rcp <- RC.pc(counts, rand = 2000, nworker = 1, detail.null = TRUE, output.bray = TRUE, silent = TRUE)
rnd <- as.matrix(rcp$rand[, -(1:2)])
storage.mode(rnd) <- 'double'
key <- paste(rcp$rand[, 1], rcp$rand[, 2])
m   <- as.matrix(rcp$index)
pos <- match(paste(rownames(m)[ij[, 1]], colnames(m)[ij[, 2]]), key)
bc  <- low(rcp$BC.obs)
a   <- vapply(seq_along(pos), function (k) {
  v <- rnd[pos[k], ]
  (sum(v < bc[k]) + sum(v == bc[k]) / 2) / length(v) }, numeric(1))
cat('iCAMP RC.pc(): index vs formula on its nulls, max |diff|:', max(abs((2 * a - 1) - low(m))), '\n')
icamp_rc <- list(rc = low(m), bray = bc, n_draws = 2000L)


# vegan's raupcrick(), and its null tables from oecosimu().
data(sipoo)
vc <- as.matrix(sipoo)[1:10, ]
vc <- vc[, colSums(vc) > 0]
storage.mode(vc) <- 'double'
set.seed(42); vr <- raupcrick(vc, nsimul = 49)
set.seed(42); oe <- oecosimu(vc, function (x) as.vector(x), method = 'r1', nsimul = 49)
tabs <- lapply(seq_len(49), function (r)
  matrix(as.integer(oe$oecosimu$simulated[, r]), nrow(vc), dimnames = dimnames(vc)))
set.seed(7); vbig <- raupcrick(vc, nsimul = 1999)
vegan_rc <- list(
  counts = vc, tables = tabs, result = as.vector(vr), n_draws = 49L,
  big = as.vector(vbig), big_draws = 1999L )


# qpen(): strict inequalities.
qn <- letters[1:5]
b  <- matrix(0, 5, 5, dimnames = list(qn, qn)); rc <- b
b[lower.tri(b)]  <- c(1.96, -1.96, 2.5, 0.1, 0.2, -3, 1.97, -1.97, 0, 0.5)
rc[lower.tri(rc)] <- c(0.99, 0.2, 0.1, 0.95, -0.95, 0.5, -1, 1, -0.951, 0.951)
b  <- b + t(b); rc <- rc + t(rc)
cm <- matrix(c(5,3,0,1, 0,2,4,1, 1,1,1,1, 3,0,0,2, 1,2,3,4), 5, byrow = TRUE,
             dimnames = list(qn, paste0('t', 1:4)))
q  <- suppressWarnings(qpen(comm = cm, bNTI = b, RC = rc, sig.bNTI = 1.96, sig.rc = 0.95))
qr <- q$result
lab <- c(
  Homogeneous.Selection = 'homogeneous selection', Heterogeneous.Selection = 'heterogeneous selection',
  Homogenizing.Dispersal = 'homogenizing dispersal', Dispersal.Limitation = 'dispersal limitation',
  Undominated = 'undominated' )
# qpen's rows are (larger, smaller) sample pairs; put them in triangle order.
key <- paste(qr$sample2, qr$sample1)
ij5 <- which(lower.tri(b), arr.ind = TRUE)
pos <- match(paste(qn[ij5[, 2]], qn[ij5[, 1]]), key)
qpen_res <- list(beta_nti = b, rc = rc, process = unname(lab[as.character(qr$process[pos])]))


saveRDS(
  list(
    counts = counts, tree = plain_tree(tree), groups = grp, obs = obs,
    perms = perms, null = null, icamp_bnti = icamp_bnti, icamp_rc = icamp_rc,
    vegan_rc = vegan_rc, qpen = qpen_res ),
  'tests/tinytests/expected/assembly_processes.rds', version = 2 )
