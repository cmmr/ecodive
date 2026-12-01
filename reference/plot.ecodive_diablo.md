# Plot a DIABLO Model

Plots of a
[`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md) fit:
each block's samples, the blocks' components against each other, the
selected features' correlations, their weights, and a circos plot of the
links between blocks.

## Usage

``` r
# S3 method for class 'ecodive_diablo'
print(x, ...)

# S3 method for class 'ecodive_diablo'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'ecodive_diablo'
plot(
  x,
  type = "samples",
  axes = c(1, 2),
  axis = NULL,
  blocks = NULL,
  cutoff = 0.7,
  legend = "topright",
  col = NULL,
  ...
)
```

## Arguments

- x:

  A [`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md)
  result.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  graphical parameters such as `main`; not used by
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

- row.names, optional:

  Not used.

- type:

  What to plot:

  - `"samples"` (the default): each block's samples on two components,
    coloured by group, one panel per block
    ([plot()](https://cmmr.github.io/ecodive/reference/plot.ecodive_ord.md)
    of each block's ordination; `mixOmics::plotIndiv()`).

  - `"diablo"`: the blocks' components on component `axis` against each
    other, coloured by group, with their correlations
    (`mixOmics::plotDiablo()`).

  - `"variables"`: the correlation circle of every block's selected
    features on two components, coloured by block
    (`mixOmics::plotVar()`).

  - `"loadings"`: each block's non-zero weights on component `axis`,
    coloured by the group in which the feature's mean is largest
    (`mixOmics::plotLoadings(contrib = "max")`).

  - `"circos"`: the blocks as arcs of a circle and their selected
    features as ticks, with a link between features of different blocks
    whose similarity is at least `cutoff` in absolute value, red when
    positive and blue when negative (`mixOmics::circosPlot()`). The
    similarity of two features is \\\sum_h r\_{1h} r\_{2h}\\, where
    \\r\_{ih}\\ is feature \\i\\'s correlation with its own block's
    component \\h\\ (González et al. 2012, as generalized by
    `mixOmics`), over the components `axis` (default: all).

- axes:

  For `"samples"` and `"variables"`: which two components to plot.
  Default: `c(1, 2)` (or `1` twice with one component).

- axis:

  For `"diablo"` and `"loadings"`: the component. For `"circos"`: the
  components, default all.

- blocks:

  Which blocks to plot (names or numbers). Default: all.

- cutoff:

  For `"circos"`: the smallest absolute similarity to link. Default:
  `0.7`.

- legend:

  Where to put the legend, as for
  [plot()](https://cmmr.github.io/ecodive/reference/plot.ecodive_ord.md),
  or `NULL` for none.

- col:

  Colours of the groups (or, for `"variables"` and `"circos"`, of the
  blocks).

## Value

`x`, invisibly;
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
selected features: a data frame with `block`, `component`, `feature` and
`weight`.

## References

González, I., Lê Cao, K.-A., Davis, M. J., & Déjean, S. (2012).
Visualising associations between paired 'omics' data sets. *BioData
Mining*, 5, 19.
[doi:10.1186/1756-0381-5-19](https://doi.org/10.1186/1756-0381-5-19)

## See also

[`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md)

## Examples

``` r
    set.seed(1)
    grp   <- rep(c('a', 'b', 'c'), each = 15)
    micro <- matrix(rpois(45 * 30, 5), 45, 30,
                    dimnames = list(paste0('s', 1:45), paste0('taxon', 1:30)))
    micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 8
    metab <- matrix(rnorm(45 * 20), 45, 20,
                    dimnames = list(paste0('s', 1:45), paste0('m', 1:20)))
    metab[grp == 'c', 1:2] <- metab[grp == 'c', 1:2] + 2
    metab[, 3] <- micro[, 1] / 4 + rnorm(45)

    res <- diablo(list(micro = micro, metab = metab), grp,
                  n_features = list(micro = 6, metab = 4))
    plot(res)

    plot(res, type = 'diablo')

    plot(res, type = 'variables')

    plot(res, type = 'loadings')

    plot(res, type = 'circos', cutoff = 0.5)

    as.data.frame(res)
#>    block component feature      weight
#> 1  micro   DIABLO1  taxon2  0.58857467
#> 2  micro   DIABLO1  taxon1  0.57547410
#> 3  micro   DIABLO1  taxon3  0.53861429
#> 4  micro   DIABLO1 taxon20  0.17868454
#> 5  micro   DIABLO1 taxon16  0.01626590
#> 6  micro   DIABLO1  taxon5 -0.01055058
#> 7  micro   DIABLO2 taxon21  0.64422914
#> 8  micro   DIABLO2 taxon10 -0.54883077
#> 9  micro   DIABLO2  taxon7  0.40818734
#> 10 micro   DIABLO2  taxon8 -0.32144659
#> 11 micro   DIABLO2 taxon13 -0.10657159
#> 12 micro   DIABLO2 taxon19 -0.04951030
#> 13 metab   DIABLO1      m3  0.97635491
#> 14 metab   DIABLO1      m7 -0.17154483
#> 15 metab   DIABLO1      m1 -0.13097572
#> 16 metab   DIABLO1     m18  0.01219900
#> 17 metab   DIABLO2      m1  0.73935635
#> 18 metab   DIABLO2      m2  0.62571849
#> 19 metab   DIABLO2     m17  0.18561439
#> 20 metab   DIABLO2      m9 -0.16545651
```
