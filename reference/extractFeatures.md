# Extract coverage and the alternative-allele fraction

Extract the site coverage and the alternative-allele fraction used for
training and calling.

## Usage

``` r
extractFeatures(data, threads = 1L)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- threads:

  Workers for the count. Default value is 1

## Value

A data.frame with columns `x_sum_norm` and `total`, in that order, and
one row per input site

## Details

`total` is the sum of the A, C, G and T nucleotide counts. `x_sum_norm`
is the share of those counts that do not match the reference base. A
site with no reads has `NA` for the fraction. Pass a site table from
`asSiteTable`, `collectBasesPileup`, `simulateSites` or `callSites`.
Build that table from a BAM file with `collectBasesPileup`. `threads` is
the number of RcppParallel workers. The default is 1, which keeps
examples and the build system on a single core.

## Examples

``` r
sites <- data.frame(
    position = c("chr1:1", "chr1:2"),
    reference = c("A", "C"),
    A = c(8L, 1L),
    C = c(1L, 9L),
    G = c(0L, 0L),
    T = c(0L, 0L),
    stringsAsFactors = FALSE
)
extractFeatures(asSiteTable(sites))
#>   x_sum_norm total
#> 1  0.1111111     9
#> 2  0.1000000    10
```
