# Summarise a read-count table

Summarise site counts, depth and the share of sites with a non-reference
read on each chromosome.

## Usage

``` r
summarisePileup(data, target = NULL)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- target:

  Optional SNP positions as a `GRanges`. `NULL` skips the SNP count

## Value

A data.frame with one row per chromosome. Columns are `chromosome`,
`n_sites`, `n_snp`, `depth_min`, `depth_q1`, `depth_median`, `depth_q3`,
`depth_max` and `alt_site_fraction`

## Details

The summary reports, for each chromosome, the number of sites, depth
quantiles and the fraction of sites that carry at least one
non-reference read. Pass `target` to also count labelled SNP positions.
`n_snp` is `NA` when `target` is missing. Pass a site table from
`asSiteTable`, `collectBasesPileup`, `simulateSites` or `callSites`.
Build that table from a BAM file with `collectBasesPileup`.

## Examples

``` r
sites <- data.frame(
    position = c("chr1:10", "chr1:20", "chr1:30"),
    reference = c("A", "C", "G"),
    A = c(20L, 1L, 0L),
    C = c(0L, 19L, 0L),
    G = c(0L, 0L, 8L),
    T = c(0L, 2L, 8L),
    stringsAsFactors = FALSE
)
summarisePileup(asSiteTable(sites))
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1       chr1       3    NA        16       18           20       21        22
#>   alt_site_fraction
#> 1         0.6666667
```
