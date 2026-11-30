# Plot a Power Curve

Draws the power of
[`permanova_power()`](https://cmmr.github.io/ecodive/reference/permanova_power.md),
[`alpha_power()`](https://cmmr.github.io/ecodive/reference/alpha_power.md)
or
[`composition_power()`](https://cmmr.github.io/ecodive/reference/composition_power.md)
against the number of samples per group: one line per metric, with the
confidence band of simulated power, a dashed line at `alpha` (the power
when there is no effect), and, when a target `power` was given, a line
at it with the required size marked.

## Usage

``` r
# S3 method for class 'ecodive_power'
plot(x, legend = "bottomright", col = NULL, ...)
```

## Arguments

- x:

  An `ecodive_power` result.

- legend:

  Where to put the legend of metrics: a keyword of
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html), or
  `NULL` for none. Default: `"bottomright"`.

- col:

  Colours of the lines, one per metric. Default: the "Dark 3" palette.

- ...:

  Passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab` or `ylim`.

## Value

`x`, invisibly.

## See also

[`permanova_power()`](https://cmmr.github.io/ecodive/reference/permanova_power.md),
[`alpha_power()`](https://cmmr.github.io/ecodive/reference/alpha_power.md),
[`composition_power()`](https://cmmr.github.io/ecodive/reference/composition_power.md)

## Examples

``` r
    pwr <- alpha_power(effect_size = 0.5, power = 0.8)
    plot(pwr)

```
