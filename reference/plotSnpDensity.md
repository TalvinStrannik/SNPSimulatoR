# Plot binned coverage and SNP density

Whole-chromosome tracks are plotted from fixed-width bins rather than
from one point per site, so a long contig stays readable. SNP density is
the number of labelled SNP positions per kilobase. Without `target` that
track is zero

## Usage

``` r
plotSnpDensity(data, target = NULL, maxBins = 2000L)
```

## Arguments

- data:

  A frequency table, or a file path to one

- target:

  Optional SNP labels as a data.frame, or a file path to a table

- maxBins:

  Maximum number of bins on one chromosome. Default is 2000

## Value

A ggplot object with one column per chromosome and two rows, mean depth
and SNP density

## Examples

``` r
sites <- data.frame(
    position = paste0("chr1:", c(1000, 5000, 9000)),
    reference = c("A", "A", "A"),
    A = c(20L, 10L, 30L),
    C = c(0L, 8L, 0L),
    G = c(0L, 0L, 0L),
    T = c(0L, 0L, 1L),
    stringsAsFactors = FALSE
)
labels <- data.frame(position = "chr1:5000", stringsAsFactors = FALSE)
plotSnpDensity(sites, labels, maxBins = 5)
```
