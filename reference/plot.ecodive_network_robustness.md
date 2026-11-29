# Plot network robustness or vulnerability

Draws a result of
[`assoc_network_robustness()`](https://cmmr.github.io/ecodive/reference/assoc_network_robustness.md)
or
[`assoc_network_vulnerability()`](https://cmmr.github.io/ecodive/reference/assoc_network_vulnerability.md).

## Usage

``` r
# S3 method for class 'ecodive_network_robustness'
plot(x, which = c("surviving", "lcc_fraction", "natural_connectivity"), ...)

# S3 method for class 'ecodive_network_vulnerability'
plot(x, n_features = 30, ...)
```

## Arguments

- x:

  A result of
  [`assoc_network_robustness()`](https://cmmr.github.io/ecodive/reference/assoc_network_robustness.md)
  or
  [`assoc_network_vulnerability()`](https://cmmr.github.io/ecodive/reference/assoc_network_vulnerability.md).

- which:

  For robustness: which curves to draw, one or more of `'surviving'`,
  `'lcc_fraction'` and `'natural_connectivity'` (default all three, side
  by side).

- ...:

  Passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) or
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html),
  such as `main` or `col`.

- n_features:

  For vulnerability: how many of the most vulnerable features to draw.
  Default `30`.

## Value

`x`, invisibly.

## Details

**Robustness**: each measure's mean over the draws against the fraction
of features removed, with a band of \\\pm 1\\ standard deviation (for
random removal). The subtitle gives the robustness index.

**Vulnerability**: the features' vulnerabilities, largest first, as a
dot chart. The subtitle gives the network's global efficiency.

Titles are the results' (see
[ecodive_display](https://cmmr.github.io/ecodive/reference/ecodive_display.md)).

## Examples

``` r
    set.seed(1)
    basis <- matrix(rnorm(60 * 20), 60, 20)
    basis[, 2:6] <- basis[, 2:6] + basis[, 1]
    counts <- matrix(rpois(1200, exp(basis + 4)), 60, 20,
                     dimnames = list(NULL, paste0('OTU', 1:20)))
    net <- assoc_network(sparcc(counts, n_draws = 10), threshold = 0.2)
    plot(assoc_network_robustness(net, counts, n_draws = 20))

    plot(assoc_network_vulnerability(net))

```
