# SNP positions on the chromosome 22 window

Provide HG001 expert SNP positions that fall in
[`chr22Pileup`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Pileup.md).

## Usage

``` r
data(chr22Snps)
```

## Format

A `GRanges` of width 1 on `chr22`

## Source

HG001 expert SNV catalogue on GRCh37, restricted to the chromosome 22
window

## Details

These are positions, not counts. Sites with no alternative read are
still present. `dropUnsupportedSnps` removes those labels.
