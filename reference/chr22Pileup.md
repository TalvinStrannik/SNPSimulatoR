# Chromosome 22 site table

Provide the NA12878 GRCh37 chromosome 22 window used in the vignette.

## Usage

``` r
data(chr22Pileup)
```

## Format

A one-sample `RangedSummarizedExperiment`. Assays are `A`, `C`, `G` and
`T`. `rowData$reference` is the reference base

## Source

NA12878 GRCh37 chromosome 22 pile-up

## Details

The table keeps 20,000 sites with total coverage of at least 10, from
`chr22:20454899` onward. The single sample is `NA12878`. Load it with
`data(chr22Pileup)` and pass it to `summarisePileup`, `fitSimulation` or
`callSites`. SNP positions for this window are
[`chr22Snps`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Snps.md).
