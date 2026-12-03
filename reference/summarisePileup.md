# Summarise a read-count table

Reports, for each chromosome, the number of sites, depth quantiles and
the fraction of sites that carry at least one non-reference read. Pass
`target` to also count labelled SNP positions

## Usage

``` r
summarisePileup(data, target = NULL)
```

## Arguments

- data:

  A frequency table, or a file path to one. Columns are `position`,
  `reference`, `A`, `C`, `G` and `T`. `position` has the form
  `chrZ:coordinate`

- target:

  Optional SNP labels as a data.frame, or a file path to a table, with a
  `position` column. `NULL` skips the SNP count

## Value

A data.frame with one row per chromosome

## Details

A BAM file path is not accepted here. Build the table with
`collectBasesPileup`.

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
summarisePileup(sites)
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1       chr1       3    NA        16       18           20       21        22
#>   alt_site_fraction
#> 1         0.6666667
```
