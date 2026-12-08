# Plot binned coverage and SNP density

Plot mean coverage and SNP density in genomic bins.

## Usage

``` r
plotSnpDensity(data, target = NULL, maxBins = 2000L)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- target:

  Optional SNP positions as a `GRanges`

- maxBins:

  Maximum number of bins on one chromosome. Default value is 2000

## Value

A ggplot object with one column per chromosome and two rows, mean depth
and SNP density

## Details

Whole-chromosome tracks use fixed-width bins rather than one point per
site, so a long contig stays readable. SNP density is the number of
labelled SNP positions per kilobase. Without `target` that track is zero
on bins that contain sites. A bin with no sites is drawn as a grey band,
and the line stops there. A coverage filter removes stretches of the
chromosome from the table, and those stretches are the grey bands rather
than a slope between the neighbouring bins. `maxBins` is the maximum
number of bins on one chromosome.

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
sites <- asSiteTable(sites)
labels <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(5000L, width = 1L)
)
plotSnpDensity(sites, labels, maxBins = 5)
```
