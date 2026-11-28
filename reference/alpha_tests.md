# Find and Browse Alpha Diversity Tests

Programmatic access to the list of tests of alpha diversity values that
[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)
runs, and their associated functions.

## Usage

``` r
list_alpha_tests(
  val = c("data.frame", "list", "func", "id", "name", "design", "groups"),
  nm = c(NA, "id", "name"),
  groups = NULL
)

match_alpha_test(test)
```

## Arguments

- val:

  Sets the return value for this function call. See "Value" section
  below. Default: `"data.frame"`

- nm:

  What value to use for the names of the returned object. Default is
  `"id"` when `val` is `"list"` or `"func"`, otherwise the default is
  `NA` (no name).

- groups:

  Filter by the kind of variable the test takes: `"categorical"` or
  `"numeric"`. Default: `NULL` (no filtering).

- test:

  The name of a test to search for. Supports partial matching. All
  non-alpha characters are ignored.

## Value

**`match_alpha_test()`**

A `list` with the following elements.

- `name` : Test name, e.g. `"Kruskal-Wallis Test"`

- `id` : Test ID - also the name of the function, e.g. `"alpha_kruskal"`

- `design` : `"groups"` (one variable, given as `groups`) or `"formula"`
  (a model, given as `formula` and/or `groups`)

- `groups` : The kinds of variable the test takes, e.g. `"categorical"`,
  or `"categorical numeric"`.

- `func` : The function for this test, e.g.
  [`ecodive::alpha_kruskal`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)

- `params` : Formal args for `func`, e.g.
  `c("x", "groups", "data", ...)`

**`list_alpha_tests()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_alpha_test()`
  (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of test IDs.

- `val = "name"` : A character vector of test names.

- `val = "design"` : A character vector of each test's design.

- `val = "groups"` : A character vector of the kinds of variable each
  test takes.

If `nm` is set, then the names of the vector or list will be the test ID
(`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.frame`.

## Examples

``` r

    # A data.frame of all available tests.
    list_alpha_tests()
#>                     name             id  design              groups
#> 1 Wilcoxon Rank-Sum Test alpha_wilcoxon  groups         categorical
#> 2    Kruskal-Wallis Test  alpha_kruskal  groups         categorical
#> 3           Welch t-test    alpha_ttest  groups         categorical
#> 4           Linear Model       alpha_lm formula categorical numeric
#> 5       Correlation Test      alpha_cor  groups             numeric

    # The tests of a numeric variable.
    list_alpha_tests(val = 'id', groups = 'numeric')
#> [1] "alpha_lm"  "alpha_cor"

    # Find the test for 'Mann-Whitney'.
    m <- match_alpha_test('Mann-Whitney')
    m$id
#> [1] "alpha_wilcoxon"
```
