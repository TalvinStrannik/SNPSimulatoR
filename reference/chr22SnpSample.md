# Extra labelled SNP sites on chromosome 22

Provide 4000 NA12878 chromosome 22 SNP sites outside
[`chr22Pileup`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Pileup.md).

## Usage

``` r
data(chr22SnpSample)
```

## Format

A one-sample `RangedSummarizedExperiment` with 4000 rows. Assays are
`A`, `C`, `G` and `T`

## Source

Public 10x Genomics NA12878 phased BAM and the HG001 GRCh37 v4.2.1
benchmark

## Details

Every site has at least one non-reference read, and none of the
positions fall inside `chr22Pileup`. The sample name is `NA12878`, so
the table can be row-bound to that window. The ranges are the SNP
positions.
