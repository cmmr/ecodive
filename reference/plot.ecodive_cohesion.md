# Plot cohesion

Draws a result of
[`assoc_cohesion()`](https://cmmr.github.io/ecodive/reference/assoc_cohesion.md):
each sample's negative cohesion against its positive cohesion.

## Usage

``` r
# S3 method for class 'ecodive_cohesion'
plot(x, groups = NULL, labels = FALSE, legend = "topright", ...)
```

## Arguments

- x:

  A result of
  [`assoc_cohesion()`](https://cmmr.github.io/ecodive/reference/assoc_cohesion.md).

- groups:

  Optional: a vector with one value per sample (in the order of `x`)
  that colours the points. Used only for drawing.

- labels:

  Whether to label the points with the samples' names. Default `FALSE`.

- legend:

  Where to put the legend of `groups`: a keyword such as `"topright"`
  (the default), or `NULL` for none.

- ...:

  Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main` or `pch`.

## Value

`x`, invisibly.

## Details

The title is the result's (see
[ecodive_display](https://cmmr.github.io/ecodive/reference/ecodive_display.md));
the subtitle gives the number of features.

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(600, 20), 40, 15,
                     dimnames = list(NULL, paste0('OTU', 1:15)))
    coh <- assoc_cohesion(counts, n_draws = 20)
    plot(coh, groups = rep(c('a', 'b'), each = 20))

```
