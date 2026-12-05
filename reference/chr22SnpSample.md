# Extra labelled SNP sites on chromosome 22

Provide 2,000 NA12878 chromosome 22 SNP sites outside
[`chr22Pileup`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Pileup.md).

## Usage

``` r
data(chr22SnpSample)
```

## Format

A one-sample `RangedSummarizedExperiment` with 2,000 rows. Assays are
`A`, `C`, `G` and `T`

## Source

NA12878 GRCh37 chromosome 22 pile-up and the HG001 expert SNV catalogue

## Details

Every site has at least one non-reference read, and none of the
positions fall inside `chr22Pileup`. The sample name is `NA12878`, so
the table can be row-bound to that window. The ranges are the SNP
positions.
