# Extract coverage and the alternative-allele fraction

These are the two features used for training and calling. `total` is the
sum of the A, C, G and T nucleotide counts. `x_sum_norm` is the share of
those counts that do not match the reference base. A site with no reads
has `NA` for the fraction.

## Usage

``` r
extractFeatures(data)
```

## Arguments

- data:

  A frequency table, or a file path to one

## Value

A data.frame with columns `x_sum_norm` and `total`, in that order, and
one row per input site

## Details

Computation runs in parallel through RcppParallel.

A BAM file path is not accepted here. Build the table with
`collectBasesPileup`.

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
extractFeatures(sites)
#>   x_sum_norm total
#> 1  0.1111111     9
#> 2  0.1000000    10
```
