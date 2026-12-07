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

Public 10x Genomics NA12878 phased BAM,
NA12878_phased_possorted_bam.bam, GRCh37 chromosome 22

## Details

The table keeps 20000 sites with total coverage of at least 10, from
`chr22:20454899` to `chr22:20634806`. Counts come from the public 10x
Genomics NA12878 phased BAM on GRCh37, with base quality 20 and mapping
quality 20. The single sample is `NA12878`. Load it with
`data(chr22Pileup)` and pass it to `summarisePileup`, `fitSimulation` or
`callSites`. SNP positions for this window are
[`chr22Snps`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Snps.md).
