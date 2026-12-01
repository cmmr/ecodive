# Find and Browse Differential Abundance Methods

Programmatic access to the list of differential-abundance methods that
[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md) runs,
and their associated functions.

## Usage

``` r
list_da_tests(
  val = c("data.frame", "list", "func", "id", "name"),
  nm = c(NA, "id", "name")
)

match_da_test(method)
```

## Arguments

- val:

  Sets the return value for this function call. See "Value" section
  below. Default: `"data.frame"`

- nm:

  What value to use for the names of the returned object. Default is
  `"id"` when `val` is `"list"` or `"func"`, otherwise the default is
  `NA` (no name).

- method:

  The name of a DA method to search for. Supports partial matching. All
  non-alpha characters are ignored.

## Value

**`match_da_test()`**

A `list` with the following elements.

- `name` : Method name, e.g. `"Welch t-test"`

- `id` : Method ID - also the name of the function, e.g. `"da_ttest"`

- `design` : `"groups"` (one grouping, given as `groups`) or `"formula"`
  (a model, given as `formula` and/or `groups`)

- `effect` : The result's column of effect sizes, e.g. `"log2_fc"`, or
  `NA` (ANCOM gives none)

- `base` : The base of the effect sizes' logs: `"e"`, `"2"`, or `"norm"`
  (natural logs for a log-ratio `norm`, no logs otherwise); `NA` without
  effect sizes

- `zero_free_ok` : Whether the method may be given a table with its
  zeros replaced
  ([`replace_zeros()`](https://cmmr.github.io/ecodive/reference/replace_zeros.md)):
  `FALSE` for the methods that model counts

- `signed` : Whether the effect sizes have a direction, so that they
  rank the features for
  [`log_ratio_features()`](https://cmmr.github.io/ecodive/reference/log_ratio_features.md)
  and rank plots: `FALSE` for LEfSe's LDA scores (a magnitude, with the
  class in `enriched`) and for ANCOM

- `func` : The function for this method, e.g.
  [`ecodive::da_ttest`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md)

- `params` : Formal args for `func`, e.g. `c("counts", "groups", ...)`

**`list_da_tests()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_da_test()`
  (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of method IDs.

- `val = "name"` : A character vector of method names.

If `nm` is set, then the names of the vector or list will be the method
ID (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.frame`.

## Examples

``` r

    # A data.frame of all available methods.
    list_da_tests()
#>                                        name                id  design
#> 1    Analysis of Composition of Microbiomes             ancom  groups
#> 2                                  ANCOM-BC           ancombc formula
#> 3                                 ANCOM-BC2          ancombc2 formula
#> 4              Dirichlet-Multinomial t-test     dirmult_ttest  groups
#> 5        Dirichlet-Multinomial Linear Model        dirmult_lm formula
#> 6                    Wilcoxon Rank-Sum Test       da_wilcoxon  groups
#> 7                              Welch t-test          da_ttest  groups
#> 8                              Linear Model             da_lm formula
#> 9                                 fastANCOM         fastancom formula
#> 10                                    LinDA             linda formula
#> 11                                MaAsLin 2          maaslin2 formula
#> 12                                MaAsLin 3          maaslin3 formula
#> 13                                   DESeq2            deseq2 formula
#> 14                               limma-voom        limma_voom formula
#> 15                                    limma             limma formula
#> 16                                    edgeR             edger formula
#> 17              edgeR likelihood-ratio test         edger_lrt formula
#> 18                         edgeR exact test       edger_exact  groups
#> 19                                    LEfSe             lefse  groups
#> 20               Indicator Species Analysis indicator_species  groups
#> 21 metagenomeSeq (zero-inflated log-normal)     metagenomeseq  groups
#> 22   metagenomeSeq (zero-inflated Gaussian) metagenomeseq_zig formula
#>            effect base zero_free_ok signed
#> 1            <NA> <NA>         TRUE  FALSE
#> 2          log_fc    e         TRUE   TRUE
#> 3          log_fc    e         TRUE   TRUE
#> 4         log2_fc    2        FALSE   TRUE
#> 5        estimate    2        FALSE   TRUE
#> 6     median_diff norm         TRUE   TRUE
#> 7            diff norm         TRUE   TRUE
#> 8        estimate norm         TRUE   TRUE
#> 9         log2_fc    2         TRUE   TRUE
#> 10        log2_fc    2         TRUE   TRUE
#> 11           coef    2         TRUE   TRUE
#> 12 coef_abundance    2        FALSE   TRUE
#> 13        log2_fc    2        FALSE   TRUE
#> 14        log2_fc    2        FALSE   TRUE
#> 15       estimate norm         TRUE   TRUE
#> 16        log2_fc    2        FALSE   TRUE
#> 17        log2_fc    2        FALSE   TRUE
#> 18        log2_fc    2        FALSE   TRUE
#> 19      lda_score <NA>         TRUE  FALSE
#> 20           stat <NA>        FALSE  FALSE
#> 21         log_fc    e        FALSE   TRUE
#> 22        log2_fc    2        FALSE   TRUE

    # Find the method for 'Mann-Whitney'.
    m <- match_da_test('Mann-Whitney')
    m$id
#> [1] "da_wilcoxon"
```
