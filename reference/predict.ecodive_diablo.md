# Predict the Groups of New Samples from a DIABLO Model

Places new samples on each block's components of a
[`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md) fit,
assigns them to a group in each block by one of `mixOmics`' prediction
distances, and combines the blocks' groups by a (weighted) vote.

## Usage

``` r
# S3 method for class 'ecodive_diablo'
predict(
  object,
  counts,
  margin = 1L,
  n_axes = NULL,
  prediction = "max",
  vote = "weighted",
  type = "class",
  cpus = n_cpus(),
  ...
)
```

## Arguments

- object:

  A [`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md)
  result.

- counts:

  The new samples: a named list of tables, a subset of the fit's blocks
  (matched by name), each with the fit's features (matched by name;
  extra features are ignored, missing ones taken as 0 with a warning).
  Blocks of the fit that are missing are left out of the vote, with a
  warning.

- margin:

  The margin containing samples in each table: one value, or one per
  block. Default: `1`.

- n_axes:

  How many of the fit's components to use. Default: all.

- prediction:

  How each block assigns a group (`mixOmics`' `dist`): `"max"` (the
  largest predicted dummy variable), `"centroids"` (the nearest group
  centroid of the block's components) or `"mahalanobis"` (the nearest in
  Mahalanobis distance), as
  [predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)
  for [`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md).
  Default: `"max"`.

- vote:

  How the blocks' groups are combined: `"weighted"` (each block's vote
  weighted by its `block_weights`, averaged over all the fit's
  components; `mixOmics`' `WeightedVote`) or `"majority"`
  (`MajorityVote`). Default: `"weighted"`.

- type:

  What to return: `"class"` (the voted group), `"blocks"` (each block's
  group: a data frame with one factor column per block), `"scores"` (a
  list of each block's components) or `"dummy"` (a list of each block's
  predicted dummy matrix). Default: `"class"`.

- cpus:

  How many threads to use for normalizing `counts`.

- ...:

  Not used.

## Value

For `type = "class"`, a factor with the fit's groups as levels, named by
sample; `NA` where the majority vote is tied (or a block's Mahalanobis
distances tie). Otherwise as `type` describes.

## Details

Each block predicts on its own, exactly as an
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md) fit of
that block would (its own components, Y loadings and centroids). The
majority vote takes the group that most blocks predict, or `NA` when two
or more groups tie for most. The weighted vote sums each group's block
weights and takes the largest; a tie goes to the group whose label sorts
last (as `mixOmics`'s does; sorted by bytes, as in the C locale), so it
is never `NA` unless every block is. A block whose Mahalanobis distances
tie exactly gives `NA` and doesn't vote (`mixOmics` labels it `"a/b"`, a
label of its own in the majority vote).

New samples are normalized as the fit's were (`norm`, `pseudocount`),
then centred and scaled by the fit's feature means and standard
deviations. Only normalizations that treat each sample on its own can be
used (see
[predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)).

## References

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md),
[`diablo_tune()`](https://cmmr.github.io/ecodive/reference/diablo_tune.md)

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
    train <- c(1:15, 21:35)

    res <- diablo(list(micro = micro[train, ], metab = metab[train, ]),
                  grp[train], n_features = 5)
    predict(res, list(micro = micro[-train, ], metab = metab[-train, ]))
#> s16 s17 s18 s19 s20 s36 s37 s38 s39 s40 
#>   a   a   a   a   a   b   b   b   b   b 
#> Levels: a b
    predict(res, list(micro = micro[-train, ], metab = metab[-train, ]),
            type = 'blocks', prediction = 'centroids')
#>     micro metab
#> s16     a     a
#> s17     a     a
#> s18     a     a
#> s19     a     a
#> s20     a     a
#> s36     b     b
#> s37     b     b
#> s38     b     b
#> s39     b     b
#> s40     b     b
```
