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

The whole run takes about 35 minutes on 4 cores (the package is compiled
at `-O0` with `--coverage`, and every R line is traced), against about 3
minutes for the suites themselves at `-O2`. covr compiles in place, so run
it on a copy (e.g. a `git archive HEAD` extract), never on the checkout:
its `-O0` objects would be reused by a later `R CMD INSTALL`.

For one area, run `covr::package_coverage(type = 'none', code = ...)` with
`code` running a few test files of `tests/full/` through
`tinytest::run_test_file(f, at_home = TRUE)` (after `source('helper.r')`
and attaching the namespace, as `tests/tinytest.r` does).


## Baseline (2026-11-28, commit 4c5f3d5)

covr 3.6.4, R 4.3.3, gcc 13.3 (Ubuntu 24.04). Both suites passed (596
results in the CRAN suite, 35,310 in the full suite, 3m 2s at `-O2` on 4
cores).

| | Covered lines | Coverage |
|---|---:|---:|
| **Total** | 43,960 of 45,950 | **95.67%** |
| `R/` | 19,871 of 21,175 | 93.84% |
| `src/` | 24,089 of 24,775 | 97.23% |

Of the 215 files covr counts (122 in `R/`, 93 in `src/`), 74 were fully
covered. The other 141, by uncovered lines:

| File | Lines | Uncovered | Coverage |
|---|---:|---:|---:|
| `src/rarefy.c` | 316 | 238 | 24.68% |
| `R/hill_extrapolation.r` | 360 | 140 | 61.11% |
| `R/rarefaction_curve.r` | 258 | 124 | 51.94% |
| `R/decontam.r` | 438 | 120 | 72.60% |
| `R/batch_correct.r` | 269 | 88 | 67.29% |
| `src/rarefied.c` | 86 | 86 | 0.00% |
| `R/rarefied.r` | 237 | 77 | 67.51% |
| `src/random_forest.c` | 1010 | 68 | 93.27% |
| `R/coda_lasso.r` | 602 | 64 | 89.37% |
| `R/alpha_tests.r` | 720 | 36 | 95.00% |
| `R/cross_assoc.r` | 411 | 36 | 91.24% |
| `src/hill_extrapolation.c` | 438 | 34 | 92.24% |
| `R/qmp.r` | 107 | 33 | 69.16% |
| `R/random_forest.r` | 827 | 33 | 96.01% |
| `R/batch_mmuphin.r` | 55 | 30 | 45.45% |
| `src/ancombc.c` | 929 | 29 | 96.88% |
| `R/batch_combat.r` | 65 | 28 | 56.92% |
| `src/batch_combat.c` | 329 | 26 | 92.10% |
| `R/coda_diagnostics.r` | 332 | 21 | 93.67% |
| `src/ecomatrix.c` | 366 | 21 | 94.26% |
| `R/print.r` | 190 | 20 | 89.47% |
| `R/assembly_processes.r` | 297 | 19 | 93.60% |
| `R/da_design.r` | 175 | 18 | 89.71% |
| `R/rarefy.r` | 75 | 18 | 76.00% |
| `src/cpus.c` | 134 | 17 | 87.31% |
| `R/longitudinal.r` | 435 | 15 | 96.55% |
| `src/permdisp.c` | 271 | 15 | 94.46% |
| `R/design.r` | 220 | 14 | 93.64% |
| `src/spiec_easi.c` | 606 | 14 | 97.69% |
| `R/envfit.r` | 255 | 13 | 94.90% |
| `R/mantel_regression.r` | 317 | 13 | 95.90% |
| `R/neutral_model.r` | 392 | 13 | 96.68% |
| `src/batch_mmuphin.c` | 372 | 13 | 96.51% |
| `src/dmm.c` | 492 | 13 | 97.36% |
| `R/cpus.r` | 224 | 12 | 94.64% |
| `R/phylo_structure.r` | 223 | 12 | 94.62% |
| `R/plot_alpha.r` | 149 | 12 | 91.95% |
| `R/ternary_plot.r` | 383 | 12 | 96.87% |
| `R/spiec_easi.r` | 202 | 10 | 95.05% |
| `R/validate.r` | 415 | 10 | 97.59% |
| `R/zzz.r` | 10 | 10 | 0.00% |
| `R/ancombc_posthoc.r` | 282 | 9 | 96.81% |
| `R/da_sensitivity.r` | 428 | 9 | 97.90% |
| `R/linda.r` | 218 | 9 | 95.87% |
| `R/plot_ord.r` | 374 | 9 | 97.59% |
| `R/dirmult_lm.r` | 205 | 8 | 96.10% |
| `R/indicator_species.r` | 277 | 8 | 97.11% |
| `R/lefse.r` | 291 | 8 | 97.25% |
| `R/sourcetracker.r` | 241 | 8 | 96.68% |
| `src/phylo_structure.c` | 615 | 8 | 98.70% |
| `R/log_ratio_transforms.r` | 153 | 7 | 95.42% |
| `R/maaslin3.r` | 298 | 7 | 97.65% |
| `R/pairwise.r` | 98 | 7 | 92.86% |
| `src/assembly.c` | 582 | 7 | 98.80% |
| `src/envfit.c` | 266 | 7 | 97.37% |
| `R/alpha_test.r` | 82 | 6 | 92.68% |
| `R/dmm.r` | 120 | 6 | 95.00% |
| `R/dpcoa.r` | 95 | 6 | 93.68% |
| `R/feature_volatility.r` | 289 | 6 | 97.92% |
| `R/moran_i.r` | 203 | 6 | 97.04% |
| `R/principal_response_curves.r` | 340 | 6 | 98.24% |
| `src/get.c` | 11 | 6 | 45.45% |
| `src/parallel.c` | 136 | 6 | 95.59% |
| `src/rarefaction_curve.c` | 166 | 6 | 96.39% |
| `src/rng_binomial.c` | 119 | 6 | 94.96% |
| `src/umap.c` | 501 | 6 | 98.80% |
| `R/ancombc.r` | 182 | 5 | 97.25% |
| `R/assoc_network.r` | 208 | 5 | 97.60% |
| `R/assoc_network_compare.r` | 197 | 5 | 97.46% |
| `R/community_types.r` | 149 | 5 | 96.64% |
| `R/da_tests.r` | 238 | 5 | 97.90% |
| `R/dbmem.r` | 133 | 5 | 96.24% |
| `R/mantel.r` | 224 | 5 | 97.77% |
| `R/normalize.r` | 57 | 5 | 91.23% |
| `R/plot_network.r` | 145 | 5 | 96.55% |
| `R/plot_rank.r` | 156 | 5 | 96.79% |
| `R/umap.r` | 83 | 5 | 93.98% |
| `src/philr.c` | 281 | 5 | 98.22% |
| `R/composition_barplot.r` | 343 | 4 | 98.83% |
| `R/dirmult_ttest.r` | 147 | 4 | 97.28% |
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
| `src/knn.c` | 69 | 3 | 95.65% |
| `src/lefse.c` | 383 | 3 | 99.22% |
| `R/assoc_pairs.r` | 118 | 2 | 98.31% |
| `R/beta_partition.r` | 240 | 2 | 99.17% |
| `R/ecodive_test.r` | 97 | 2 | 97.94% |
| `R/fastancom.r` | 196 | 2 | 98.98% |
| `R/plot_dist.r` | 117 | 2 | 98.29% |
| `R/plot_varpart.r` | 85 | 2 | 97.65% |
| `R/sparcc.r` | 122 | 2 | 98.36% |
| `src/ancom.c` | 224 | 2 | 99.11% |
| `src/dbrda.c` | 685 | 2 | 99.71% |
| `src/diffusion_map.c` | 361 | 2 | 99.45% |
| `src/dirmult.c` | 216 | 2 | 99.07% |
| `src/dirmult_lm.c` | 329 | 2 | 99.39% |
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
| `src/alpha_tests.c` | 405 | 1 | 99.75% |
| `src/cca.c` | 239 | 1 | 99.58% |
| `src/coda_lasso_pairwise.c` | 309 | 1 | 99.68% |
| `src/feature_lmm.c` | 304 | 1 | 99.67% |
| `src/gower.c` | 213 | 1 | 99.53% |
| `src/isomap.c` | 310 | 1 | 99.68% |
| `src/lanczos.c` | 607 | 1 | 99.84% |
| `src/mantel.c` | 305 | 1 | 99.67% |
| `src/moran_i.c` | 120 | 1 | 99.17% |
| `src/principal_response_curves.c` | 114 | 1 | 99.12% |
| `src/proportionality.c` | 131 | 1 | 99.24% |
