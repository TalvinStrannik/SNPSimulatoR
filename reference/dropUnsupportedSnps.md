# Drop SNP labels that have no alternative reads

Drop labelled SNP positions whose non-reference count is zero.

## Usage

``` r
dropUnsupportedSnps(data, target)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- target:

  SNP positions as a `GRanges`

## Value

The `GRanges` of labels that still have an alternative read.
`metadata(kept)$n_dropped` is the number of removed labels

## Details

A labelled site with no non-reference reads cannot support an
alternative allele, so those labels are removed. The site table itself
is left unchanged. `metadata(kept)$n_dropped` is the number of removed
labels.

## Examples

``` r
sites <- asSiteTable(data.frame(
    position = c("chr1:10", "chr1:20"),
    reference = c("A", "C"),
    A = c(10L, 0L),
    C = c(0L, 9L),
    G = c(0L, 3L),
    T = c(0L, 0L),
    stringsAsFactors = FALSE
))
labels <- GenomicRanges::GRanges(
    c("chr1", "chr1"),
    IRanges::IRanges(c(10L, 20L), width = 1L)
)
dropUnsupportedSnps(sites, labels)
#> GRanges object with 1 range and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]     chr1        20      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
