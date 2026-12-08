# Simulate a frequency table from a fitted generator

Simulate SNP and non-SNP nucleotide counts from a fitted generator.

## Usage

``` r
simulateSites(
  fit,
  nSnp,
  nNonSnp,
  seqname = "chr22",
  start = 1L,
  seed = NULL,
  threads = 1L
)
```

## Arguments

- fit:

  An `SNPSimFit` object from `fitSimulation`

- nSnp:

  Number of SNP sites to sample

- nNonSnp:

  Number of non-SNP sites to sample

- seqname:

  Chromosome name of the simulated sites. Default value is `chr22`

- start:

  First genomic coordinate. Default value is 1

- seed:

  An optional seed for the random number generator. `NULL` does not
  reset the generator

- threads:

  Workers used by the copula sampler. Default value is 1. The bootstrap
  generator does not use them. A fixed `seed` draws the same sites for
  every `threads` value

## Value

A list with `data`, a `RangedSummarizedExperiment`, and `target`, a
`GRanges` of the SNP sites

## Details

SNP sites and non-SNP sites are sampled separately and then shuffled.
Positions start at `start` on `seqname`. `data` is a site table and
`target` is a `GRanges` of the simulated SNP sites.

## Examples

``` r
set.seed(1)
n <- 40
sites <- data.frame(
    position = paste0("chr1:", seq_len(n)),
    reference = "A",
    A = c(rpois(15, 20), rpois(25, 30)),
    C = c(rpois(15, 12), rpois(25, 1)),
    G = 0L,
    T = 0L,
    stringsAsFactors = FALSE
)
sites <- asSiteTable(sites)
labels <- SummarizedExperiment::rowRanges(sites)[1:15]
fit <- fitSimulation(
    sites, labels,
    method = "bootstrap", verbose = FALSE
)
simulateSites(fit, nSnp = 4, nNonSnp = 6, seed = 2)
#> $data
#> class: RangedSummarizedExperiment 
#> dim: 10 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(10): chr22:1 chr22:2 ... chr22:9 chr22:10
#> rowData names(1): reference
#> colnames(1): simulated
#> colData names(0):
#> 
#> $target
#> GRanges object with 4 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]    chr22         1      *
#>   [2]    chr22         2      *
#>   [3]    chr22         4      *
#>   [4]    chr22         9      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
#> 
```
