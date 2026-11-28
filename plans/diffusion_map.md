# `diffusion_map()`: diffusion maps

**Priority:** 70. **Tier:** port from pydiffmap (MIT) or scanpy (BSD-3).
Read [README.md](README.md) first.


## What it is

Diffusion maps (Coifman & Lafon 2006) build a Markov chain on a kernel
over the samples, and take the leading non-trivial eigenvectors of its
transition matrix, scaled by powers of their eigenvalues. Distances on the
map approximate "diffusion distances", which suit continuous gradients and
trajectories. Common in single-cell work (scanpy, destiny), and growing in
microbiome time series.


## Design

- **Signature:** `diffusion_map(dm, n_axes = 3L, n_neighbors = 15L, epsilon = 'bgh', alpha = 0.5, t = 1, cpus = n_cpus())`.
  - **Kernel:** Gaussian on `dm`, restricted to each sample's
    `n_neighbors` nearest neighbours.
  - **`epsilon`:** a number, or the Berry–Harlim–Giannakis automatic
    choice (`'bgh'`), as pydiffmap offers.
  - **`alpha`:** the density normalisation (Coifman–Lafon α; 0.5 is the
    Fokker–Planck form, 1 the Laplace–Beltrami form). `t` is the diffusion
    time.
  - **Pick one convention and document it.** scanpy's default kernel is
    UMAP's fuzzy graph; its `method = 'gauss'` uses Haghverdi et al.'s
    (2016) adaptive Gaussian; destiny is different again. Stating the
    convention matters more than matching all of them.
- **Result:** an `ecodive_ord` matrix with columns `DC1..`.
  - `eig` holds the eigenvalues of the transition matrix (excluding the
    trivial 1); `prop` is `NA`.
  - Attributes `epsilon`, `alpha`, `t`, `n_neighbors`.
- **Wrapper:** joins `ORDINATIONS`, with aliases `diffusionmap`, `diffmap`,
  `dmap`. Check them against existing names.
- **Masking:** none (destiny's is `DiffusionMap`).


## Reference implementations

- **Port from:** pydiffmap 0.2.0.1 (MIT), the textbook Coifman–Lafon form
  with α normalisation and the Berry–Harlim–Giannakis bandwidth choice.
  Unmaintained since 2021, but the maths is stable.
  - Alternatives: scanpy 1.13 `tl.diffmap` (BSD-3; the maths is in its
    `DPT` class); linfa-reduction `DiffusionMap` (MIT/Apache).
- **Not this:** scikit-learn's `SpectralEmbedding` is Laplacian
  eigenmaps, not a diffusion map.
- **Output-only fixture:** destiny `DiffusionMap` (GPL-3) is optional, as a
  quality comparison only, since its kernel differs.
- **Python fixture:** pydiffmap on a precomputed kernel
  (`data-raw/expected/diffusion_map.py`): eigenvalues and eigenvectors at
  1e-10, sign-matched.
- **ecodive code to reuse:**
  - `knn_from_dist()` (`src/knn.c`) for neighbours;
  - block Lanczos (`src/lanczos.c`) for the top eigenvectors of the
    symmetrised kernel D^{-1/2} K D^{-1/2}, which has the same
    eigenvalues as the transition matrix.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title comes from `ord_result()` automatically: pass
  `from = dv$title` (the input distance matrix's title, from
  `dist_vector()`), e.g. "Diffusion Map of Bray-Curtis Dissimilarity".
  The existing `plot.ecodive_ord()` uses it.
- The existing plot types need no extra attributes.
- Test: `display$title` for one call.

## Tests

- Matches pydiffmap at 1e-10 (sign-matched) on a swiss roll and a Bray
  table.
- Eigenvalues lie in (0, 1], with the trivial one dropped.
- A disconnected kNN graph gives an error or warning, as `isomap()` does.
- Results are identical for any `cpus`; a smoke-test line.


## Docs

An Rd page, an entry in the method table of `vignettes/ordination.Rmd`, the
reference index, and NEWS.


## References

- Coifman, R. R., & Lafon, S. (2006). Diffusion maps. *Applied and
  Computational Harmonic Analysis*, 21, 5–30.
- Berry, T., Harlim, J., & Giannakis, D. (2015). Nonparametric forecasting
  of low-dimensional dynamical systems. *Physical Review E*, 91, 032915.
- Haghverdi, L., Büttner, M., Wolf, F. A., Buettner, F., & Theis, F. J.
  (2016). Diffusion pseudotime robustly reconstructs lineage branching.
  *Nature Methods*, 13, 845–848.


## Decisions made while implementing

Asked up front (the user's answers, 2026-11-28):

- **Coordinates: Coifman–Lafon.** Each component is \(\lambda^t \psi\), with
  \(\psi\) the transition matrix's right eigenvector scaled so that
  \(\sum_i \pi_i \psi_i^2 = 1\) (\(\pi\) the stationary distribution), so
  that Euclidean distance on the map is diffusion distance. pydiffmap's
  scaling (\(\sqrt{-1/\text{eval}_L}\) on unit vectors) and scanpy's raw
  unit eigenvectors of \(T\) are converted in the tests, not offered.
- **Kernels: all three.** `kernel = 'gaussian'` (pydiffmap's, the
  default), `'adaptive'` (scanpy's `method = 'gauss'`, Haghverdi et al.)
  and `'umap'` (scanpy's default, built by `C_umap_graph()` from
  `src/umap.c`, i.e. uwot's double-precision fuzzy graph).
- **`n_neighbors` excludes the sample itself** (as `isomap()`); pydiffmap's
  `k` and scanpy's `n_neighbors` are `n_neighbors + 1`. The Gaussian kernel
  always keeps \(K_{ii} = 1\), even among duplicates (pydiffmap would drop
  the sample's own entry if `k` duplicates came first).
- **Disconnected graphs: warn and continue.** With \(c\) components the
  eigenvalue 1 repeats \(c\) times; the \(c - 1\) non-trivial eigenvectors
  are built explicitly (Gram-Schmidt of the component indicators 2, 3, ...
  against the constant vector, in the basis \(u_m = \sqrt{d}\) on component
  \(m\)), so they are well defined and exactly constant on each component.
  Attributes `components` and `membership`, as `isomap()`.

Made while implementing:

- **Signature:** `diffusion_map(dm, n_axes = 3L, n_neighbors = 15L,
  kernel = 'gaussian', epsilon = 'bgh', alpha = 0.5, t = 1, cpus =
  n_cpus())`. `epsilon` with another kernel is an error; `alpha` must be in
  [0, 1]; `t >= 0` (real). Components with non-positive eigenvalues are
  dropped with `ord_keep()`'s warning.
- **Result attributes:** `method`, `eig` (the transition matrix's
  eigenvalues), `prop` (`NA`), `kernel`, `epsilon` (`NA` unless Gaussian),
  `alpha`, `t`, `n_neighbors`, `components`, `membership`. BGH's intrinsic
  dimension estimate is computed in C but not returned.
- **`epsilon = 'bgh'`** is the exact power of 2. pydiffmap returns
  `exp(log(2^e))`, which can be 1 ulp off; irrelevant at 1e-15.
  `'bgh_generous'`, variable bandwidths, weight/density functions,
  bandwidth normalization and out-of-sample extension are not ported.
- **Adaptive kernel with \(\sigma_i = \sigma_j = 0\)** (more than half of
  both samples' neighbours are duplicates) gives 0/0 in scanpy; here it
  is an error.
- **Eigensolver.** \(T = D^{-1/2} K_\alpha D^{-1/2}\), with the eigenvalue-1
  vectors \(u_m\) moved to \(s\): \(B = T - (1 - s) \sum u_m u_m'\). Dense QL
  (`lz_sym_eigen`) up to 64 samples (\(s = -1\)). Above that, block
  Lanczos (`lanczos.c`, unchanged) on \(f(B) = ((2B - (1+s)I)/(1-s))^5\),
  with \(s\) a tenth of the band below Gershgorin's bound
  \(\min_i (2T_{ii} - 1)\) (\(-1\) without a diagonal), a basis of up to
  100 vectors (64 MB cap per block), Rayleigh-Ritz every 4 steps, then a
  Rayleigh-Ritz step with \(B\) itself. Diffusion-map eigenvalues cluster
  just below 1 (tiny gaps), where plain Lanczos needed hundreds of steps:
  the odd quintic keeps their order and spreads them, which made the
  default runs 2-4x faster than plain Lanczos, and a larger basis than the
  default 60 also improved accuracy (swiss roll with eigenvalues 0.999998,
  0.999995: 6e-10 to 6e-11).
- **Aliases** `diffusionmap` (the same letters as the name), `diffmap`
  (scanpy's) and `dmap`, checked against every registry: no clashes.
- **References.** scanpy is fed ecodive's exact neighbours through its own
  `_connectivity.gauss(knn = True)` (the default sparse, median path) and
  `_connectivity.umap()`; its `compute_transitions()` matrix is
  eigendecomposed in double precision (scanpy's `tl.diffmap()` rounds to
  single precision, compared at 1e-4 only). For `alpha != 1`, scanpy's
  kernels go through pydiffmap's normalization and eigensolver. umap-learn
  computes the fuzzy graph in single precision, so `kernel = 'umap'`
  matches scanpy at about 1e-7; ecodive's eigen stage is also checked on
  scanpy's own kernel (n <= 100) at 1e-10.
- **destiny** was not run: it is optional, and its kernel differs.
- **Masking:** none.


## Outcome (from the implementing session's final report)

**Item 70, done 2026-11-28.** Commits `e652583` (work), plus the tick commit.

- Tests: 39,541 at home (+187 from 39,354), 548 in CRAN mode (+1 from
  547), before merging items 48 and 65. `R CMD check --no-manual
  --ignore-vignettes`: 1 NOTE (installed size, as before).
- References (12 cases: swiss roll n = 300, Bray-Curtis n = 100 and 40,
  two clusters; Gaussian with `bgh` and given epsilon, alpha 0 / 0.5 / 1,
  adaptive and UMAP kernels): eigenvalues within 4e-15 relative and
  components within 1.4e-10 (largest: swiss roll, epsilon 0.5, whose top
  eigenvalues 0.999998 and 0.999995 nearly tie; elsewhere at most 3e-12) of
  pydiffmap 0.2.0.1 and of scanpy 1.13.0's transition matrix in double
  precision; epsilon chosen identically; kernel row sums within 1e-13. UMAP
  kernel: within 1e-7 (eigenvalues 9e-9, components 1.7e-7), as umap-learn
  works in single precision; on scanpy's own kernel, ecodive's eigen stage
  agrees at 1e-10. scanpy's own single-precision `tl.diffmap()` output
  agrees at 1e-4.
- Identical results for cpus 1, 2 and 4 (all three kernels, n = 700).
- Speed (Bray-Curtis gradient, default settings, 3 components): n = 2,000
  0.36 s on 1 core (0.25 s on 4), pydiffmap 0.27 s; n = 5,000 1.22 s
  (0.91 s on 4), pydiffmap 1.03 s. Adaptive/UMAP kernels 0.16-0.86 s on 1
  core. On 10-D Gaussian noise with 10 components (eigenvalues within 1e-5
  of 1), 2.0 s against pydiffmap's 1.1 s at n = 2,000: ARPACK's cheaper
  steps win when the leading eigenvalues are extremely clustered.
- Open: destiny was not run (optional, different kernel). Lanczos is
  slower than ARPACK on extremely clustered spectra with many components.
