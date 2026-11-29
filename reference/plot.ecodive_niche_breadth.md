# Plot Niche Breadth

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`niche_breadth()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
result draws each feature's breadth against its mean abundance over the
states (log scale).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`niche_breadth_test()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
result draws each feature's occurrence (the share of states it is
present in) or its breadth against its mean abundance, coloured by class
(generalist, neutral, specialist), as EcolUtils' `spec.gen()` example
does.

## Usage

``` r
# S3 method for class 'ecodive_niche_breadth'
plot(x, index = NULL, ...)

# S3 method for class 'ecodive_niche_breadth_test'
plot(x, type = c("occurrence", "breadth"), legend = "bottomright", ...)
```

## Arguments

- x:

  A
  [`niche_breadth()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  or
  [`niche_breadth_test()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  result.

- index:

  For a
  [`niche_breadth()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  result with several indices, which one to draw. Default: `NULL`, the
  first.

- ...:

  Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `pch`, `cex` or `xlim`.

- type:

  For a
  [`niche_breadth_test()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  result: `"occurrence"` (the default) or `"breadth"` (its `obs`) on the
  y axis.

- legend:

  Where the legend goes, as a
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html) keyword
  (`"topleft"`, ...), or `NULL` for none.

## Value

`x`, invisibly.

## See also

[`niche_breadth()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rnbinom(30 * 40, mu = 20, size = 0.3), 30, 40)

    plot(niche_breadth(counts))

    plot(niche_breadth_test(counts, n_draws = 99))

```
