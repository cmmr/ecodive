# Library Size Factors

The per-sample divisors behind the library-size normalizations of
[`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)
and every function with a `norm` argument: cumulative-sum scaling (CSS,
metagenomeSeq), the trimmed mean of M-values (TMM, edgeR), relative log
expression (RLE, DESeq2's median of ratios, and its `poscounts`
variant), and the geometric mean of pairwise ratios (GMPR, GUniFrac).
`normalize(counts, norm)` divides each sample by its factor.

## Usage

``` r
size_factors(counts, norm, margin = 1L, cpus = n_cpus())
```

## Arguments

- counts:

  A count table (raw counts are best: these methods model sequencing
  depth). Non-integer values are allowed; negative, NA and infinite
  values are not.

- norm:

  Which size factors:

  - `'css'`: Cumulative-sum scaling (Paulson et al. 2013), as
    metagenomeSeq's `cumNorm()` with its default percentile
    (`cumNormStatFast()`).

  - `'tmm'`: The trimmed mean of M-values (Robinson & Oshlack 2010), as
    edgeR's `normLibSizes(method = "TMM")` (formerly
    `calcNormFactors()`), with its default trims.

  - `'rle'`: Relative log expression (Anders & Huber 2010), the median
    of ratios to the features' geometric means, as DESeq2's
    `estimateSizeFactors()`. Only features with a count in every sample
    are used, so a table where every feature has a zero can't be
    normalized this way: use `'rle_poscounts'` or `'gmpr'`.

  - `'rle_poscounts'`: DESeq2's
    `estimateSizeFactors(type = "poscounts")`: each feature's geometric
    mean is the \\n\\-th root of the product of its non-zero counts, and
    each sample's median runs over its non-zero counts.

  - `'gmpr'`: The geometric mean of pairwise ratios (Chen et al. 2018),
    as GUniFrac's `GMPR()` with its defaults (`min_ct = 2`,
    `intersect_no = 4`).

  - `'percent'`: Each sample's total (`normalize(norm = 'percent')`
    divides by it).

  - `'none'`: 1 for every sample.

  Other `norm`s of
  [`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)
  are transformations, not scalings, and are an error here.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A numeric vector of the samples' size factors, named by sample, with
attribute `norm` (the method) and, for CSS and TMM, the values behind
them:

|  |  |  |  |
|----|----|----|----|
| `norm` | Size factor \\d_n\\ | [`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md) then equals | Attributes |
| `'css'` | normFactor\\\_n\\ / 1000 | `metagenomeSeq::MRcounts(obj, norm = TRUE)` | `norm_factors` (metagenomeSeq's `normFactors()`), `quantile` (the percentile \\p\\) |
| `'tmm'` | \\N_n f_n / 10^6\\ | `edgeR::cpm()` with TMM-normalized library sizes | `norm_factors` (edgeR's `norm.factors` \\f_n\\, product 1), `lib_size` (\\N_n\\), `reference` (the reference sample's position) |
| `'rle'`, `'rle_poscounts'` | DESeq2's size factor | `counts(dds, normalized = TRUE)` |  |
| `'gmpr'` | GMPR's size factor | the counts divided by `GMPR()` |  |

So edgeR's effective library sizes are
`attr(sf, 'lib_size') * attr(sf, 'norm_factors')`, which is `sf * 1e6`.
`normalize(counts, norm)` is
[`identical()`](https://rdrr.io/r/base/identical.html) to dividing each
sample by its factor (for `'percent'`, unless every sample already sums
to 1, which
[`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)
leaves as it is).

## Details

**Every sample counts.** Each sample's factor depends on the other
samples in the table (CSS's percentile, TMM's reference sample, RLE's
geometric means, GMPR's pairs), so adding or removing samples changes
it. [`envfit()`](https://cmmr.github.io/ecodive/reference/envfit.md) and
[`pcoa_biplot()`](https://cmmr.github.io/ecodive/reference/pcoa_biplot.md)
compute the factors from the samples they analyse; other functions use
every sample of `counts`.

**The methods**, with \\x\_{nf}\\ the count of feature \\f\\ in sample
\\n\\ and \\N_n\\ the sample's total:

- **CSS**: \\p\\ is chosen from the data: each sample's non-zero values,
  sorted, are compared with their mean across samples at evenly spaced
  quantiles, and \\p\\ is the first quantile where the median absolute
  difference jumps by more than 10% (at least 0.5). normFactor\\\_n\\ is
  the sum of the sample's counts up to its \\p\\-quantile of non-zero
  values.

- **TMM**: the reference is the sample whose upper quartile of
  \\x\_{nf}/N_n\\ is closest to their mean, or, when their median is
  below \\10^{-20}\\ (in sparse tables, where most upper quartiles are
  0), the sample with the largest \\\sum_f \sqrt{x\_{nf}}\\, as in
  edgeR. For each other sample, over the features with counts in both,
  \\M\\ is the log2 ratio of their proportions and \\A\\ their mean log2
  proportion; 30% of the \\M\\ values and 5% of the \\A\\ values are
  trimmed from each end, and \\\log_2 f_n\\ is the mean of the rest,
  weighted by their inverse asymptotic variances. The \\f_n\\ are scaled
  to a product of 1.

- **RLE**: \\d_n = \exp(\mathrm{median}\_f(\log x\_{nf} - \overline{\log
  x\_{\cdot f}}))\\.

- **GMPR**: for each pair of samples sharing at least 4 features that
  count at least 2 in both, \\r\_{ij}\\ is the median of
  \\x\_{if}/x\_{jf}\\ over those features (\\r\_{ji} = 1 / r\_{ij}\\);
  \\d_i\\ is the geometric mean of \\r\_{ii} = 1\\ and the sample's
  \\r\_{ij}\\.

A sample's factor can be undefined: an empty sample (every method), a
sample with a single non-zero value (CSS), a sample with no qualifying
pair (GMPR), or, for `'rle'`, a table where every feature has a zero.
These are errors that name the sample; remove it or choose another
`norm`.

**Matching the references.** The factors match metagenomeSeq 1.43.0's
`calcNormFactors()` (with the percentile of `cumNormStatFast()`
exactly), edgeR 4.0.16's `normLibSizes()`, DESeq2 1.42.1's
`estimateSizeFactors()` and GUniFrac 1.9's `GMPR()` to about
\\10^{-15}\\, relative. Two details:

- `'rle_poscounts'` scales the factors to a geometric mean of 1, as
  `estimateSizeFactors(dds, type = "poscounts")` and PyDESeq2 do;
  `DESeq2::estimateSizeFactorsForMatrix(type = "poscounts")` doesn't, so
  its factors differ from these by one constant.

- `GMPR()` returns `NA` for a sample whose factor is exactly 1 (as when
  it shares features only with an identical sample); ecodive returns 1.

## Differences from metagenomeSeq

The CSS code is a modified port of metagenomeSeq's (Artistic License
2.0). It differs as follows:

- An empty sample is an error that names it (`cumNormStatFast()` fails
  with another message).

- When no percentile qualifies (identical samples, or a single sample),
  0.5 is used; `cumNormStatFast()` fails.

- A sample whose factor isn't positive is an error. metagenomeSeq
  subtracts `.Machine$double.eps` from every value, zeros included, so
  values below about \\10^{-15}\\ give it a negative factor, and
  negative normalized values.

- The "Default value being used." message isn't shown; the percentile is
  returned as the `quantile` attribute.

- Samples are threaded, and the matrices of sorted values and quantiles
  are never formed.

## Same names in other packages

BiocGenerics (and so DESeq2) has `sizeFactors()`, an accessor for the
size factors stored in an object; edgeR's `normLibSizes()` returns the
TMM factors \\f_n\\, which are
`attr(size_factors(counts, 'tmm'), 'norm_factors')` here.

## References

Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013).
Differential abundance analysis for microbial marker-gene surveys.
*Nature Methods*, 10, 1200–1202.
[doi:10.1038/nmeth.2658](https://doi.org/10.1038/nmeth.2658)

Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method
for differential expression analysis of RNA-seq data. *Genome Biology*,
11, R25.
[doi:10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25)

Anders, S., & Huber, W. (2010). Differential expression analysis for
sequence count data. *Genome Biology*, 11, R106.
[doi:10.1186/gb-2010-11-10-r106](https://doi.org/10.1186/gb-2010-11-10-r106)

Chen, L., Reeve, J., Zhang, L., Huang, S., Wang, X., & Chen, J. (2018).
GMPR: a robust normalization method for zero-inflated count data with
application to microbiome sequencing data. *PeerJ*, 6, e4600.
[doi:10.7717/peerj.4600](https://doi.org/10.7717/peerj.4600)

## See also

[`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md),
[`qmp_scale()`](https://cmmr.github.io/ecodive/reference/qmp.md)

## Examples

``` r
    # TMM size factors, and edgeR's normalization factors
    sf <- size_factors(ex_counts, 'tmm')
    sf
#>       Saliva         Gums         Nose        Stool 
#> 2.985317e-03 9.510128e-03 4.441747e-04 1.507122e-05 
#> attr(,"norm")
#> [1] "tmm"
#> attr(,"norm_factors")
#>      Saliva        Gums        Nose       Stool 
#>  8.65309148 10.73377912  0.43934193  0.02450605 
#> attr(,"lib_size")
#> Saliva   Gums   Nose  Stool 
#>    345    886   1011    615 
#> attr(,"reference")
#> [1] 3
    attr(sf, 'norm_factors')
#>      Saliva        Gums        Nose       Stool 
#>  8.65309148 10.73377912  0.43934193  0.02450605 

    # normalize() divides each sample by its factor
    all.equal(normalize(ex_counts, 'tmm'), ex_counts / sf)
#> [1] TRUE

    # The same normalization inside other functions
    d <- bray(ex_counts, norm = 'css')
```
