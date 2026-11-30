# Plot a Nestedness Result

The table packed for nestedness: samples (rows, top to bottom) and
features (columns, left to right) in the order NODF used, sorted by
decreasing fill with `order = TRUE`, the non-zero cells dark (shaded by
value for WNODF), as vegan's `plot.nestednodf()` draws it. A nested
table fills the top-left corner.

## Usage

``` r
# S3 method for class 'ecodive_nodf'
plot(x, ...)
```

## Arguments

- x:

  A result of
  [`nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md) or
  [`weighted_nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md).

- ...:

  Passed to [`graphics::image()`](https://rdrr.io/r/graphics/image.html)
  (e.g. `main`, `col`).

## Value

`x`, invisibly.

## Examples

``` r
    plot(nodf(ex_counts))

    plot(weighted_nodf(ex_counts))
```
