# Code coverage of the full test suite

The full suite (`tests/full/`) aims at 100% line coverage of `R/` and
`src/` (see [README.md](README.md), "Tests"). Lines that tests can't
reasonably reach are tagged `# nocov` (or wrapped in `# nocov start` /
`# nocov end`; in C, inside a comment: `// # nocov start`), always with a
short reason in the same comment.


## How to measure

covr runs `R CMD INSTALL --install-tests` on a copy of the source
directory, so both suites run (the CRAN suite, then the full suite):

```r
# From a clean copy of the checkout: no src/*.o, src/*.so or src/*.dll.
cov <- covr::package_coverage('.', type = 'tests', quiet = FALSE)
covr::percent_coverage(cov)
covr::tally_coverage(cov, by = 'line')   # per line; aggregate by file
covr::zero_coverage(cov)                 # the uncovered lines
```

The whole run takes about 40 minutes on 4 cores (the package is compiled
at `-O0` with `--coverage`, and every R line is traced), against about 3
minutes for the suites themselves at `-O2`. covr compiles in place, so run
it on a copy (e.g. a `git archive HEAD` extract), never on the checkout:
its `-O0` objects would be reused by a later `R CMD INSTALL`.

For one area, run `covr::package_coverage(type = 'none', code = ...)` with
`code` running a few test files of `tests/full/` through
`tinytest::run_test_file(f, at_home = TRUE)` (after `source('helper.r')`
and attaching the namespace, as `tests/tinytest.r` does).


## Result (2026-11-28)

The full covr run of the merged branch (commit 6162720) gave **99.80%**:

| | Baseline (bcb9b64) | After (6162720) |
|---|---:|---:|
| **Total** | 45,021 of 46,006, **97.86%** | 45,774 of 45,864, **99.80%** |
| `R/` | 20,477 of 21,175, 96.70% | 21,106 of 21,115, 99.96% |
| `src/` | 24,544 of 24,831, 98.84% | 24,668 of 24,749, 99.67% |
| Files at 100% | 76 of 215 | 186 of 214 |

The totals shrink because nocov lines no longer count. One more line,
`R/cpus.r:466`, was covered after that run (commit 91c9bd0, checked with
a partial run), so `R/` is at 21,107 of 21,115.

Both suites pass against an `-O2` install (tinytest 1.4.3). The CRAN
suite is unchanged (596 results). The full suite grew from 41,090 to
41,749 results and from 3m 30s to 3m 34s (4 cores, Linux), about 2%.

### What changed

- New tests in 74 files of `tests/full/` (one of them new,
  `test-design.r`): argument errors with their messages, edge cases,
  sparse inputs, `cpus` variants and every option value.
- The `at_home()` gates are gone from every test file that was touched
  (the runner always passes `at_home = TRUE` to the full suite). The
  16 untouched files still have theirs.
- 121 lines or regions in `R/` and `src/` gained a nocov tag, each with
  its reason in the same comment: allocation failures, user interrupts,
  checks the R layer already makes, branches that depend on the machine
  (`src/cpus.c`: cgroup layouts, more than 1024 CPUs, old kernels),
  `.onLoad()`/`.onUnload()` (run outside covr's tracing), forked
  children (exit without writing gcov's counts), and rejection branches
  of random-number samplers with negligible probability.
- Two of those tags rest on "no input found" rather than "unreachable",
  and say so in their comments; drop them if you'd rather keep them as
  gaps: the "fit diverged" path truncation in `R/coda_lasso.r`, and the
  Vardi-Zhang branch of the spatial median in `src/permdisp.c`.
- `cca_sqrt_c()` in `src/cca.c` has no caller and is tagged; it could be
  deleted along with its declaration in `src/ecodive.h`.

### Bugs found and fixed

- `ancombc()` and `ancombc2()` crashed (segfault) on two identical
  features: zero variances made the EM's weights NaN, and
  `np_quantile_sorted()` indexed memory with `(int) NaN`. It now returns
  NaN (f27d472).
- Those NaN coefficients made `ancombc_trend()` report w = 0, p = 0 and
  reject; non-finite coefficients are now non-estimable (p = 1)
  (42ca115).
- `decontam_frequency_plot()` stopped with "need finite 'xlim' values" on
  log axes for a feature with no counts; it now draws empty axes
  (629ff25).
- `ord_method_name(NULL)` failed before reaching its NULL branch
  (a5cb131).
- `print.ecodive_test()` padded short statistics ("F =     2") (eef89db).

Smaller oddities left alone: an empty shrinkage plot in
`R/batch_correct.r` still lets `range()` warn, and
`community_types_row()` fails on a result without a `method` attribute
(real results always have one).


## What's left (89 lines)

**Lines that run only on worker threads (about 45 lines).** Mostly the
`return NULL;` that ends a thread worker, and a few loop lines inside
workers: `src/batch_combat.c` 373, 397, 441-442, 460, 631;
`src/batch_mmuphin.c` 459; `src/nmds.c` 387, 405, 428-431, 785;
`src/assembly.c` 433, 454, 891; `src/permdisp.c` 98-114, 530; `src/knn.c`
106-143; `src/tsne.c` 450, 820, 1042; `src/rarefy.c` 204, 411;
`src/rarefied.c` 96; `src/diffusion_map.c` 266; `src/lanczos.c` 562;
`src/pam.c` 165; `src/proportionality.c` 139; `src/umap.c` 763;
`src/sourcetracker.c` 263; `src/phylo_structure.c` 276-291, 462-493, 670;
`src/random_forest.c` 715, 764, 1623-1663; `src/assembly.c` 756, 816;
`src/feature_lm.c` 273. These lines do run: earlier covr runs counted
many of them (`src/rarefy.c:204` and `src/batch_combat.c:460` in the
baseline, `src/permdisp.c` 98-114 when its test file ran alone), but
which of them read 0 changes from run to run. The cause isn't pinned
down; compiling with `-fprofile-update=atomic` (thread-safe counters) is
the first thing to try. They are not tagged nocov, since they're
reachable.

**Numerical corner cases no test input reached (reachable in
principle):**
- `R/dmm.r` 306-309 (Laplace approximation undefined), `src/dmm.c`
  410-411 (line search fails) and 553-561 (k-means refills an empty
  cluster);
- `R/neutral_model.r` 680-682 (two equally good minima);
- `src/dbmem.c` 347-349 and `src/lefse.c` 390 (a Householder column
  with an exactly zero tail), `src/lefse.c` 605 (a zero LDA direction);
- `src/maaslin3.c` 526-528 (the mixed model's line search finds no
  decrease);
- `src/permanova.c` 122-123 (a permuted column inside the basis);
- `src/feature_lmm.c` 331 (the REML bracket growing upwards);
- `R/da_sensitivity.r` 298 (re-raising a warning that only the
  non-base runs produced).


## Baseline (2026-11-28, commit bcb9b64)

covr 3.6.4, R 4.3.3, gcc 13.3 (Ubuntu 24.04), tinytest 1.4.3. A first
run gave 95.67%, but with Ubuntu's tinytest 1.4.1, which stops a test
file at any `exit_if_not()` call, even a true one: eight full-suite files
(rarefy, rarefied_diversity, rarefaction_curve, hill_extrapolation,
decontam, batch_correct, qmp, ecomatrix) never ran past it. Use tinytest
1.4.3 or later.

Of the 215 files covr counted (122 in `R/`, 93 in `src/`), 76 were fully
covered. The other 139, by uncovered lines:

| File | Lines | Uncovered | Coverage |
|---|---:|---:|---:|
| `src/random_forest.c` | 1010 | 68 | 93.27% |
| `R/coda_lasso.r` | 602 | 64 | 89.37% |
| `R/alpha_tests.r` | 720 | 36 | 95.00% |
| `R/cross_assoc.r` | 411 | 36 | 91.24% |
| `R/random_forest.r` | 827 | 33 | 96.01% |
| `src/ancombc.c` | 929 | 29 | 96.88% |
| `R/coda_diagnostics.r` | 332 | 21 | 93.67% |
| `R/assembly_processes.r` | 297 | 19 | 93.60% |
| `R/da_design.r` | 175 | 18 | 89.71% |
| `src/phylo_structure.c` | 615 | 18 | 97.07% |
| `R/print.r` | 190 | 17 | 91.05% |
| `src/cpus.c` | 134 | 17 | 87.31% |
| `R/batch_correct.r` | 269 | 15 | 94.42% |
| `R/longitudinal.r` | 435 | 15 | 96.55% |
| `R/decontam.r` | 438 | 14 | 96.80% |
| `R/design.r` | 220 | 14 | 93.64% |
| `src/spiec_easi.c` | 606 | 14 | 97.69% |
| `R/envfit.r` | 255 | 13 | 94.90% |
| `R/mantel_regression.r` | 317 | 13 | 95.90% |
| `R/neutral_model.r` | 392 | 13 | 96.68% |
| `src/dmm.c` | 492 | 13 | 97.36% |
| `R/cpus.r` | 224 | 12 | 94.64% |
| `R/phylo_structure.r` | 223 | 12 | 94.62% |
| `R/plot_alpha.r` | 149 | 12 | 91.95% |
| `R/ternary_plot.r` | 383 | 12 | 96.87% |
| `src/assembly.c` | 582 | 11 | 98.11% |
| `R/spiec_easi.r` | 202 | 10 | 95.05% |
| `R/zzz.r` | 10 | 10 | 0.00% |
| `src/permdisp.c` | 271 | 10 | 96.31% |
| `R/ancombc_posthoc.r` | 282 | 9 | 96.81% |
| `R/batch_combat.r` | 65 | 9 | 86.15% |
| `R/da_sensitivity.r` | 428 | 9 | 97.90% |
| `R/linda.r` | 218 | 9 | 95.87% |
| `R/plot_ord.r` | 374 | 9 | 97.59% |
| `R/validate.r` | 415 | 9 | 97.83% |
| `src/batch_combat.c` | 340 | 9 | 97.35% |
| `R/dirmult_lm.r` | 205 | 8 | 96.10% |
| `R/indicator_species.r` | 277 | 8 | 97.11% |
| `R/lefse.r` | 291 | 8 | 97.25% |
| `R/sourcetracker.r` | 241 | 8 | 96.68% |
| `R/log_ratio_transforms.r` | 153 | 7 | 95.42% |
| `R/maaslin3.r` | 298 | 7 | 97.65% |
| `R/pairwise.r` | 98 | 7 | 92.86% |
| `src/envfit.c` | 266 | 7 | 97.37% |
| `R/alpha_test.r` | 82 | 6 | 92.68% |
| `R/dmm.r` | 120 | 6 | 95.00% |
| `R/dpcoa.r` | 95 | 6 | 93.68% |
| `R/feature_volatility.r` | 289 | 6 | 97.92% |
| `R/moran_i.r` | 203 | 6 | 97.04% |
| `R/principal_response_curves.r` | 340 | 6 | 98.24% |
| `src/parallel.c` | 136 | 6 | 95.59% |
| `R/ancombc.r` | 182 | 5 | 97.25% |
| `R/assoc_network.r` | 208 | 5 | 97.60% |
| `R/assoc_network_compare.r` | 197 | 5 | 97.46% |
| `R/batch_mmuphin.r` | 55 | 5 | 90.91% |
| `R/community_types.r` | 149 | 5 | 96.64% |
| `R/da_tests.r` | 238 | 5 | 97.90% |
| `R/dbmem.r` | 133 | 5 | 96.24% |
| `R/mantel.r` | 224 | 5 | 97.77% |
| `R/normalize.r` | 57 | 5 | 91.23% |
| `R/plot_network.r` | 145 | 5 | 96.55% |
| `R/plot_rank.r` | 156 | 5 | 96.79% |
| `R/rarefaction_curve.r` | 258 | 5 | 98.06% |
| `R/umap.r` | 83 | 5 | 93.98% |
| `src/batch_mmuphin.c` | 397 | 5 | 98.74% |
| `src/philr.c` | 281 | 5 | 98.22% |
| `src/rng_binomial.c` | 122 | 5 | 95.90% |
| `src/umap.c` | 501 | 5 | 99.00% |
| `R/composition_barplot.r` | 343 | 4 | 98.83% |
| `R/dirmult_ttest.r` | 147 | 4 | 97.28% |
| `R/hill_extrapolation.r` | 360 | 4 | 98.89% |
| `R/plot.r` | 74 | 4 | 94.59% |
| `R/rpca_phylo.r` | 63 | 4 | 93.65% |
| `src/assoc_network.c` | 333 | 4 | 98.80% |
| `src/maaslin3.c` | 538 | 4 | 99.26% |
| `src/permanova.c` | 231 | 4 | 98.27% |
| `src/rpca_phylo.c` | 342 | 4 | 98.83% |
| `R/da_test.r` | 98 | 3 | 96.94% |
| `R/pcoa_biplot.r` | 46 | 3 | 93.48% |
| `R/permdisp.r` | 143 | 3 | 97.90% |
| `R/philr.r` | 166 | 3 | 98.19% |
| `R/plot_da.r` | 105 | 3 | 97.14% |
| `R/plot_tables.r` | 244 | 3 | 98.77% |
| `R/replace_zeros.r` | 216 | 3 | 98.61% |
| `R/valencia.r` | 146 | 3 | 97.95% |
| `R/varpart.r` | 322 | 3 | 99.07% |
| `src/bioenv.c` | 240 | 3 | 98.75% |
| `src/dbmem.c` | 329 | 3 | 99.09% |
| `src/hill_extrapolation.c` | 448 | 3 | 99.33% |
| `src/lefse.c` | 382 | 3 | 99.21% |
| `src/rarefied.c` | 84 | 3 | 96.43% |
| `src/sourcetracker.c` | 316 | 3 | 99.05% |
| `R/assoc_pairs.r` | 118 | 2 | 98.31% |
| `R/beta_partition.r` | 240 | 2 | 99.17% |
| `R/ecodive_test.r` | 97 | 2 | 97.94% |
| `R/fastancom.r` | 196 | 2 | 98.98% |
| `R/plot_dist.r` | 117 | 2 | 98.29% |
| `R/plot_varpart.r` | 85 | 2 | 97.65% |
| `R/qmp.r` | 107 | 2 | 98.13% |
| `R/sparcc.r` | 122 | 2 | 98.36% |
| `src/ancom.c` | 224 | 2 | 99.11% |
| `src/dbrda.c` | 685 | 2 | 99.71% |
| `src/diffusion_map.c` | 361 | 2 | 99.45% |
| `src/dirmult.c` | 216 | 2 | 99.07% |
| `src/dirmult_lm.c` | 329 | 2 | 99.39% |
| `src/ecomatrix.c` | 367 | 2 | 99.46% |
| `src/feature_lm.c` | 292 | 2 | 99.32% |
| `src/nmds.c` | 765 | 2 | 99.74% |
| `src/pca.c` | 303 | 2 | 99.34% |
| `src/tsne.c` | 669 | 2 | 99.70% |
| `R/ancom.r` | 89 | 1 | 98.88% |
| `R/assoc_network_diff.r` | 88 | 1 | 98.86% |
| `R/bioenv.r` | 145 | 1 | 99.31% |
| `R/capda.r` | 109 | 1 | 99.08% |
| `R/cca.r` | 121 | 1 | 99.17% |
| `R/dbrda.r` | 140 | 1 | 99.29% |
| `R/enterotype.r` | 98 | 1 | 98.98% |
| `R/feature_assoc.r` | 50 | 1 | 98.00% |
| `R/forward_select.r` | 204 | 1 | 99.51% |
| `R/lda.r` | 95 | 1 | 98.95% |
| `R/mantel_correlogram.r` | 148 | 1 | 99.32% |
| `R/ord_utils.r` | 121 | 1 | 99.17% |
| `R/permanova.r` | 207 | 1 | 99.52% |
| `R/plot_ancombc.r` | 109 | 1 | 99.08% |
| `R/plot_log_ratio.r` | 109 | 1 | 99.08% |
| `R/procrustes.r` | 148 | 1 | 99.32% |
| `R/rarefied.r` | 237 | 1 | 99.58% |
| `R/rarefy.r` | 75 | 1 | 98.67% |
| `src/cca.c` | 239 | 1 | 99.58% |
| `src/coda_lasso_pairwise.c` | 309 | 1 | 99.68% |
| `src/feature_lmm.c` | 304 | 1 | 99.67% |
| `src/gower.c` | 213 | 1 | 99.53% |
| `src/isomap.c` | 310 | 1 | 99.68% |
| `src/knn.c` | 69 | 1 | 98.55% |
| `src/lanczos.c` | 607 | 1 | 99.84% |
| `src/moran_i.c` | 120 | 1 | 99.17% |
| `src/principal_response_curves.c` | 114 | 1 | 99.12% |
| `src/proportionality.c` | 131 | 1 | 99.24% |
| `src/sparcc.c` | 342 | 1 | 99.71% |
