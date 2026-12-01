# Choose DIABLO's Numbers of Features and Components by Cross-Validation

Estimates by repeated, stratified cross-validation how well a
[`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md) model
classifies new samples, for every combination of the blocks' candidate
numbers of features, one component at a time, and chooses each block's
number of features for each component and the number of components (as
`mixOmics::tune.block.splsda()`).

## Usage

``` r
diablo_tune(
  counts,
  groups,
  data = NULL,
  n_features = c(5, 10, 20),
  design = 0.1,
  margin = 1L,
  norm = "none",
  pseudocount = NULL,
  scale = TRUE,
  n_axes = 2L,
  prediction = "max",
  vote = "weighted",
  measure = "ber",
  n_folds = 5L,
  folds = NULL,
  n_repeats = 10L,
  alpha = 0.01,
  max_iters = 500L,
  tol = 1e-06,
  seed = 0L,
  cpus = n_cpus()
)

# S3 method for class 'ecodive_diablo_tune'
print(x, ...)

# S3 method for class 'ecodive_diablo_tune'
plot(x, ...)
```

## Arguments

- counts:

  A named list of two or more tables (one is allowed) over the same
  samples: count tables of any type ecodive reads, or numeric matrices
  or data frames of other measurements (such as log intensities, which
  may be negative, with `norm = "none"`). When every table has sample
  names, the samples are matched by name (the first table's order is
  kept); otherwise they must be in the same order. Unnamed lists are
  named `"block1"`, `"block2"`, etc.

- groups:

  The group of each sample: a vector with one value per sample, or the
  name of a column of `data`. As for
  [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md).

- data:

  A data frame with a column named by `groups`, its rows matched to the
  samples by name (or in order).

- n_features:

  The numbers of features to try (`mixOmics`' `test.keepX`): one vector
  of candidates for every block, or a list with one element per block
  (matched by name, or in order): a vector of candidates for every
  component, or a list of one vector per component (a single value fixes
  that component's number, as `mixOmics`' `already.tested.X`). Every
  combination of the blocks' candidates is tried for each component.
  Values above a block's number of features become that number. Default:
  `c(5, 10, 20)` for every block.

- design:

  How strongly the blocks' components are linked to each other (each
  block's link to the groups is always 1): one number between 0 and 1
  for every pair of blocks, `"full"` (1) or `"null"` (0), or a symmetric
  matrix with one row and column per block (matched by name when it has
  names). Default: `0.1` (Singh et al. 2019's recommendation: mostly
  discrimination; see Details).

- margin, norm, pseudocount, scale:

  As for [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md):
  one value for every block, or a list (or vector) with one per block.
  `scale` scales each block's features to unit variance.

- n_axes:

  The number of components to tune. Default: `2`, or the length of
  `n_features`' per-component lists.

- prediction:

  How each block assigns a held-out sample to a group: `"max"`,
  `"centroids"` or `"mahalanobis"`, as for
  [predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_diablo.md).
  Default: `"max"` (`mixOmics`' default).

- vote:

  How the blocks' groups are combined: `"weighted"` (the default, as
  `mixOmics`' `weighted = TRUE`) or `"majority"`.

- measure:

  The error to minimize: `"ber"`, the balanced error rate (the mean of
  the groups' error rates; the default), or `"overall"`, the proportion
  of samples misclassified.

- n_folds:

  The number of folds. Each repeat splits the samples into `n_folds`
  folds with about the same share of each group (stratified; drawn with
  `seed`). `n_folds` equal to the number of samples is leave-one-out
  cross-validation, which is run once whatever `n_repeats`. Default:
  `5`.

- folds:

  The folds instead: a vector with each sample's fold (any labels), or a
  column name of `data`, for one repeat; or a matrix with one row per
  sample and one column per repeat. Overrides `n_folds`, `n_repeats` and
  `seed`. Default: `NULL`.

- n_repeats:

  How many times to repeat the cross-validation with new folds
  (`mixOmics`' `nrepeat`). At least 3 are needed to choose the number of
  components. Default: `10`.

- alpha:

  The significance level of the t-tests that choose the number of
  components. Default: `0.01`.

- max_iters:

  The most iterations to run for each component (`mixOmics`' `max.iter`,
  which allows one more). Default: `500`.

- tol:

  The iterations for a component stop once the largest squared change in
  any block's (unit-length) weights is below `tol` (`mixOmics`' `tol`).
  Default: `1e-6`.

- seed:

  An integer seed for the folds. Default: `0`.

- cpus:

  How many threads to use. Results are the same for any number.

- x:

  An `ecodive_diablo_tune` result.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  arguments for
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  (such as `main`); not used by
  [`print()`](https://rdrr.io/r/base/print.html).

## Value

A list of class `ecodive_diablo_tune`:

- `error`: a data frame with one row per component and combination
  tried: `component`, one column per block (its number of features),
  `error` (the mean over repeats) and `error_sd` (the standard deviation
  over repeats; `NA` with one repeat).

- `n_features`: the chosen numbers of features, a list with one vector
  per block (one value per component), ready for
  [`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md)'s
  `n_features`.

- `n_axes`: the chosen number of components (see Details), or `NA` with
  fewer than 3 repeats.

- `error_repeats`: each repeat's error at each component's chosen
  numbers of features (repeats \\\times\\ components).

- `error_class`: each group's error rate at each component's chosen
  numbers of features, averaged over repeats.

- `performance`: the cross-validated errors of the chosen model with 1,
  2, ... components, for every `prediction`, by each block alone and by
  both votes (as `mixOmics::perf()`): a data frame with `component`,
  `prediction`, `vote` (`"majority"`, `"weighted"`, or the block whose
  own predictions they are), `error` and `error_sd`.

- `folds`: each sample's fold in each repeat (samples \\\times\\
  repeats).

Attributes `method` (`"diablo_tune"`), `prediction`, `vote`, `measure`
and `alpha`.

## Details

For component \\h\\, with the numbers of features already chosen for
components \\1 \dots h - 1\\, every combination of the blocks'
candidates is fitted to each fold's training samples, the held-out
samples are classified by each block (`prediction`) and the blocks'
votes combined (`vote`), and the error (`measure`) is computed over all
samples for each repeat. The combination with the smallest mean error
over repeats is chosen (the first in the order of `error`, where the
first block's candidates vary fastest, on ties). Each fold is
normalized, centred and scaled on its own training samples. Held-out
samples that can't be classified (a tied majority vote, or a fold that
can't fit the components) count as errors.

The number of components is chosen as by
[`splsda_tune()`](https://cmmr.github.io/ecodive/reference/splsda_tune.md):
from component 1, component \\h\\ replaces the best so far when a
one-sided paired t-test of the repeats' errors says it is better at
level `alpha`.

**Folds** are stratified by group, as `mixOmics`' are (each fold has
about the same share of each group), and drawn from `seed`, so results
are the same on every run and for any `cpus`; `n_folds` equal to the
number of samples is leave-one-out, run once. Pass `folds` to use your
own.

**Cost**: each component fits (number of combinations) \\\times\\
`n_folds` \\\times\\ `n_repeats` models, so a grid of 3 values for each
of 3 blocks fits 27 models per fold and component. The fits of one fold
run in parallel on `cpus` threads.

**Matching mixOmics**: with the same folds, the errors, chosen numbers
of features and per-group errors equal `mixOmics::tune.block.splsda()`'s
(leave-one-out, or M-fold with the folds `mixOmics` drew), and the
`performance` errors equal `mixOmics::perf()`'s for the same model,
except the weighted vote of models with fewer components than fitted:
`perf()` weights each block by its correlations averaged over all the
model's components, and `performance` by those of the components used.

## References

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt,
S. J., & Lê Cao, K.-A. (2019). DIABLO: an integrative approach for
identifying key molecular drivers from multi-omics assays.
*Bioinformatics*, 35, 3055–3062.
[doi:10.1093/bioinformatics/bty1054](https://doi.org/10.1093/bioinformatics/bty1054)

## See also

[`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md),
[`predict.ecodive_diablo()`](https://cmmr.github.io/ecodive/reference/predict.ecodive_diablo.md),
[`splsda_tune()`](https://cmmr.github.io/ecodive/reference/splsda_tune.md)

## Examples

``` r
    set.seed(1)
    grp   <- rep(c('a', 'b'), each = 20)
    micro <- matrix(rpois(40 * 30, 5), 40, 30,
                    dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
    micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
    metab <- matrix(rnorm(40 * 20), 40, 20,
                    dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
    metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2

    tn <- diablo_tune(list(micro = micro, metab = metab), grp,
                      n_features = c(2, 5, 10), n_repeats = 3, cpus = 2)
    tn
#> DIABLO tuning: 2 components, 5 folds, 3 repeats; balanced error rate, "max" prediction, weighted vote
#>  component micro metab error error_sd
#>  DIABLO1   2     2     0.000 0.000   
#>  DIABLO2   2     2     0.000 0.000   
#> Number of components: 1
    plot(tn)

    res <- diablo(list(micro = micro, metab = metab), grp,
                  n_features = tn$n_features)
```
