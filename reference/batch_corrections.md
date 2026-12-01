# Find and Browse Batch Correction Methods

Programmatic access to the list of batch correction methods that
[`batch_correct()`](https://cmmr.github.io/ecodive/reference/batch_correct.md)
runs, and their associated functions.

## Usage

``` r
list_batch_corrections(
  val = c("data.frame", "list", "func", "id", "name"),
  nm = c(NA, "id", "name")
)

match_batch_correction(method)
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

  The name of a batch correction method to search for. Supports partial
  matching. All non-alpha characters are ignored.

## Value

**`match_batch_correction()`**

A `list` with the following elements.

- `name` : Method name, e.g. `"ComBat-seq"`

- `id` : Method ID, e.g. `"combat_seq"`

- `means` : What the "means" plot of
  [`plot.ecodive_batch()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_batch.md)
  shows.

- `func` : The function for this method, e.g.
  [`ecodive::batch_combat_seq`](https://cmmr.github.io/ecodive/reference/batch_combat_seq.md)

- `params` : Formal args for `func`.

**`list_batch_corrections()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by
  `match_batch_correction()` (above).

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
    list_batch_corrections()
#>                       name         id              means
#> 1 MMUPHin Batch Correction    mmuphin relative abundance
#> 2                   ComBat     combat              value
#> 3               ComBat-seq combat_seq              count
#> 4                   ConQuR     conqur              count

    # Find the method for MMUPHin's adjust_batch().
    match_batch_correction('adjust_batch')$id
#> [1] "mmuphin"
```
