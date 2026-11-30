# `pacmap()`: Pairwise Controlled Manifold Approximation

**Priority:** 88. **Tier:** port from PaCMAP (Apache-2.0). Read
[README.md](README.md) first.


## What it is

PaCMAP (Wang, Huang, Rudin & Shaposhnik 2021) is a neighbour-embedding
method like t-SNE and UMAP. It optimises three kinds of pairs (near
neighbours, mid-near pairs and further pairs), with weights that change
over the course of the fit. That aims to keep both local and global
structure. Growing use in single-cell work and, increasingly, microbiome
work.


## Design

- **Signature:** `pacmap(dm, n_axes = 2L, n_neighbors = 10L, mn_ratio = 0.5, fp_ratio = 2, n_iters = 450L, init = 'pcoa', learning_rate = 1, seed = 0L, cpus = n_cpus())`.
  - The argument names follow PaCMAP's (`n_neighbors`, `MN_ratio`,
    `FP_ratio`, `num_iters`), mapped to ecodive's conventions:
    `n_iters` is an exact count, as for tsne.
  - `init`: `'pcoa'` (ecodive's equivalent of PaCMAP's PCA start), or a
    matrix.
- **Result:** an `ecodive_ord` matrix with columns `PaCMAP1..`; `eig` and
  `prop` are `NA`. Attributes `n_neighbors`, `mn_ratio`, `fp_ratio`,
  `n_iters`.
- **Wrapper:** joins `ORDINATIONS`, with aliases `pacmap` and
  `pairwisecontrolledmanifoldapproximation`.
- **Licensing:** PaCMAP's LICENSE file is **Apache-2.0** (© 2020 Wang,
  Huang, Rudin, Shaposhnik; checked). PyPI's classifiers also say MIT, but
  the LICENSE file governs.
  - Ported files keep the Apache header and notices, as
    `src/pcg_basic.c` does.
  - Add a `Files:` stanza with the full Apache text to `inst/COPYRIGHTS`,
    and the authors as `cph` in `DESCRIPTION`.
- **Masking:** none in R.


## Reference implementations

- **Port from:** PaCMAP 0.9.1 (Python with numba; maintained),
  [LICENSE](https://raw.githubusercontent.com/YingfanWang/PaCMAP/master/LICENSE).
  - It uses Annoy for approximate neighbours. ecodive takes `dm`, so use
    exact neighbours from `knn_from_dist()` and **document that
    difference**.
  - It samples mid-near and further pairs at random. Use PCG with `seed`,
    and generate the pairs per sample from (seed, sample index), so that
    results don't depend on the thread count.
- **Python fixture:** PaCMAP on `dm` (it accepts precomputed distances via
  `distance = 'precomputed'` — verify this), written by
  `data-raw/expected/pacmap.py`.
  - Compare the pair-selection rules and one optimisation step from a
    fixed start and fixed pairs, exactly.
  - Compare final layouts by quality only: neighbours kept and global
    structure (seed-equivalent differences are fine).
- **ecodive code to reuse:** `src/umap.c`'s SGD layout loop and the
  thread pool. PaCMAP updates all points each iteration (full-batch Adam),
  which parallelises deterministically.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title comes from `ord_result()` automatically: pass
  `from = dv$title` (the input distance matrix's title, from
  `dist_vector()`), e.g. "PaCMAP of Bray-Curtis Dissimilarity". The
  existing `plot.ecodive_ord()` uses it.
- The existing plot types need no extra attributes.
- Test: `display$title` for one call.

## Tests

- Pair selection and one step match the Python fixture exactly.
- Quality on the GEMS-like and swiss-roll data matches PaCMAP's within
  tolerance.
- Results are identical for any `cpus`, and the same `seed` gives the same
  result; a smoke-test line.


## Docs

- An Rd page, the method table in `vignettes/ordination.Rmd`, the
  reference index, and NEWS.
- The `inst/COPYRIGHTS` stanza (Apache).


## References

- Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding
  how dimension reduction tools work: an empirical approach to deciphering
  t-SNE, UMAP, TriMap, and PaCMAP for data visualization. *Journal of
  Machine Learning Research*, 22(201), 1–73.


## Decisions made while implementing

Asked up front (the user's answers, 2026-11-30):

- **`init = 'pcoa'` is 0.01 × the PCoA scores of `dm`, unscaled.** For
  Euclidean distances on more than 100 features (PaCMAP's PCA path, the
  usual microbiome case) this is exactly PaCMAP's start; its min-max
  rescaling of low-dimensional tables can't be recovered from `dm`. With
  fewer than `n_axes` positive eigenvalues it falls back to `'random'`.
- **A matrix `init` is used as given**, as `tsne()` and `umap()` do (PaCMAP
  standardizes the columns and multiplies by 1e-4; the docs say how to match
  it).
- **`n_iters` is the exact total** (phases 100, 100, rest; shorter runs stop
  part way through the schedule, so `n_iters = 150` is phase 1 and half of
  phase 2), **or three numbers**, PaCMAP's `num_iters` tuple. PaCMAP's
  single-number form counts only phase 3.

Made while implementing:

- **PaCMAP 0.9.1 has no precomputed-distance mode** (checked: its
  `distance` takes euclidean, manhattan, angular, hamming or dot). So the
  fixtures run PaCMAP's own functions as plain Python (each numba function's
  `py_func`, rebuilt with new globals: numpy's float32 mapped to float64,
  `calculate_dist()` reading the R distances, `compute_nearest_neighbors()`
  returning exact neighbours, and `np.random.seed()`/`randint()` reading
  shared draws). Everything else (generate_pair(), pacmap(), the gradient
  and Adam) is PaCMAP's code.
- **Shared draws:** one stream of uniform integers per sample for its
  mid-near pairs and one for its further pairs. PaCMAP reseeds numba's
  generator per mid-near pair (`random_state + i * n_MN + j`) and per
  sample for further pairs (`random_state + i`), so its streams overlap
  between samples; ecodive uses PCG with `seed` and stream `2i + 1`
  (mid-near) and `2i + 2` (further) for sample `i`, read in order; the
  random start uses stream 0 (`rng_norm()`, 1e-4 × standard normals, as
  PaCMAP). The test hook (`pacmap_pairs(draws = list(mn, fp))`) reads the
  draws from R instead.
- **Double precision** throughout (PaCMAP uses single). Each sample's
  gradient is summed by one thread over the pairs it belongs to, merged in
  PaCMAP's serial pair order (each pair is evaluated twice, once for each
  of its samples), then Adam updates all samples. Results are identical for
  any `cpus`, and agree with PaCMAP's code run in double precision to about
  1e-14 after 450 iterations. Not bit for bit: PaCMAP's `x ** 2` goes
  through libm's `pow()`, which is not always correctly rounded (18 in
  20,000 random squares differ from `x * x` in the last bit); ecodive keeps
  `x * x`.
- **Neighbours are exact** (`knn_from_dist()`, the sample itself never
  among them; ties to the lower index), `n_neighbors + 50` of them (at most
  `n - 1`) ranked by `d^2 / sigma_i / sigma_j` with a stable sort (ties to
  the closer neighbour; numba's argsort is unstable). `sigma_i` is the mean
  of the 4th to 6th neighbour distances, at least 1e-10; with fewer than 4
  neighbours (n = 4), the mean of all of them (PaCMAP's would be NaN).
- **Pair counts** follow `PaCMAP.decide_num_pairs()` exactly (R's
  `round()` halves to even, as Python's), including its rearrangement for
  small `n` and its error when no neighbour or further pairs are left (so
  2 or 3 samples are an error with the defaults, as in PaCMAP; fewer than 2
  return zeros, as `umap()`). Two guards PaCMAP lacks: at most `n - 6`
  mid-near pairs (each needs 6 new candidates; PaCMAP loops forever), and
  further pairs at most `n - 1 - n_neighbors` after the rearrangement
  (never binding in exact arithmetic; guards rounding). Checked against
  PaCMAP on a 1,560-case grid.
- **Result:** centered and `ord_flip()`ped (PaCMAP's gradients and Adam
  are translation- and sign-equivariant, so this changes nothing else).
  Attributes `init`, `n_iters` (the total run), `n_neighbors`,
  `n_mid_near`, `n_further` (the counts used per sample) and `mn_ratio`,
  `fp_ratio` (as given). The display name is "Pairwise Controlled Manifold
  Approximation" (the registry's full name, like the other methods'), so
  the title is "Pairwise Controlled Manifold Approximation of Bray-Curtis
  Dissimilarity"; `plot()`'s subtitle gives the three pair counts.
- **Arguments:** `n_neighbors` whole >= 1, `mn_ratio` >= 0, `fp_ratio` > 0,
  `learning_rate` > 0; a constant `init` column is an error (it would stay
  constant), as in `umap()`; divergence to non-finite coordinates is an
  error. No `distance`, `apply_pca`, `intermediate`, `transform()` or
  `LocalMAP`.
- **Aliases** `pacmap` and `pairwisecontrolledmanifoldapproximation`,
  checked against every registry: no clashes. (`dist_ord(dm, 'p')` is now
  ambiguous between `pacmap` and `pcoa`.)
- **Licensing:** PaCMAP's LICENSE (Apache-2.0, © 2020 Wang, Huang, Rudin,
  Shaposhnik) has no NOTICE file (checked on PyPI's sdist and jsDelivr).
  `src/pacmap.c` and `R/pacmap.r` carry the Apache header and list the
  changes; the `inst/COPYRIGHTS` stanza refers to the full Apache text in
  the `src/pcg_basic.c` stanza, as item 83's does, rather than repeating it;
  the four authors are `ctb`/`cph` in `DESCRIPTION`.
- **Fixture data:** a 600-point swiss roll and GEMS-like counts (300
  samples, 150 taxa, three community types; Hellinger-transformed, so that
  PaCMAP can take them as Euclidean), plus three exact cases (80 GEMS-like
  samples with PaCMAP's defaults; 50 swiss-roll points with 3 axes,
  `n_neighbors = 5`, ratios 1 and 3, phases (50, 30, 20), learning rate
  0.5; 9 samples, where the counts are rearranged).
- **A faster start from `pca()` is documented, not built in** (added
  after review, 2026-11-30, at the user's request). The PCoA start reads
  all distances at every Lanczos step: at n = 10,000 (10 Gaussian
  clusters, 30 dimensions) it is 2.9 s of 6.1 s on one core, where PaCMAP
  takes 2.9 s in all from the 30 features. `pca()` of the table takes
  0.01 s and, for Euclidean distances, gives the same axes up to signs
  (the same layout, to 1e-12 on iris); for Bray-Curtis, a Hellinger PCA
  start gave the same quality as the PCoA start (5 seeds). `pacmap()`
  takes only `dm`, so the recipe `init = 0.01 * pca(counts, norm = ...,
  n_axes = 2)` is in the docs and examples. A looser Lanczos tolerance for
  the PCoA start (1e-4) was tried: quality unchanged, but only 8 steps to
  5 (about 3.0 s to 1.9 s), and the user judged the gain not worth the
  extra code, so `pacmap()` keeps `pcoa()`'s exact axes.
- **Quality** is compared with PaCMAP end to end (its FAISS neighbours,
  PCA start and, for the GEMS-like data, PCA to 100 dimensions) by 10-NN
  preservation, trustworthiness and random triplet accuracy (5,000 fixed
  triplets), for three seeds each.


## Outcome (from the implementing session's final report)

**Item 88, done 2026-11-30.** Commits `0d87b4b` (work), plus the tick commit.

- Tests: 50,277 in the full suite (+1,744 from 48,533; test-pacmap.r has
  1,731), 660 in the CRAN suite (+1 from 659), on an -O2 install. `R CMD
  check --no-manual --ignore-vignettes`: 1 NOTE (installed size, as
  before). Coverage of the new code: `R/pacmap.r` 100%, `src/pacmap.c`
  every line run (gcov shows 5 lines with negative, i.e. thread-raced,
  counters).
- References (PaCMAP 0.9.1): pair counts identical to
  `decide_num_pairs()` on all 1,560 grid cases (with ecodive's `n - 6`
  cap on mid-near pairs); neighbour, mid-near and further pairs identical
  given shared draws (3 cases: n = 80, 50, 9); the layout from the same
  pairs and start agrees with PaCMAP's code run in double precision to at
  most 8e-14 (on coordinates of size 5 to 12) at every snapshot up to
  450 iterations, and with PaCMAP's compiled single-precision code to
  2e-5. The PCoA start matches `pcoa_start()` exactly.
- Quality, 3 seeds each (10-NN kept / trustworthiness / triplet accuracy):
  swiss roll (n = 600) ecodive 0.78-0.80 / 0.996-0.998 / 0.62-0.64,
  PaCMAP 0.77 / 0.996-0.997 / 0.616; GEMS-like Hellinger (n = 300, 150
  taxa) ecodive 0.39-0.41 / 0.937-0.940 / 0.77-0.83, PaCMAP 0.40 /
  0.940-0.943 / 0.80-0.82.
- Identical results for cpus 1, 2 and 4 (n = 150 and 600, PCoA and random
  starts, and the PCG pairs).
- Speed (10 Gaussian clusters in 30 dimensions, defaults): PaCMAP 0.51 s,
  1.4 s, 2.8 s at n = 2,000, 5,000, 10,000 (numba, warmed up, from the
  feature table). ecodive from the distances: 0.50 s, 2.1 s, 6.2 s on 1
  core; 0.30 s, 0.95 s, 3.2 s on 4 (plus 0.03-0.9 s for `euclidean()`).
  At n = 10,000 on 1 core: PCoA start 2.6 s, validating `dm` 0.8 s, pairs
  0.6 s, layout 1.7 s (0.7 s on 4 cores). `umap()` takes 9.6 s on the
  same input.
- Open: the PCoA start dominates at large n (as for `tsne()` and
  `umap()`); `init = 'random'` avoids it.
