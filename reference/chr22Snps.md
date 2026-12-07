# SNP positions on the chromosome 22 window

Provide the four HG001 GRCh37 v4.2.1 benchmark SNVs that fall in
[`chr22Pileup`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Pileup.md).

## Usage

``` r
data(chr22Snps)
```

## Format

A `GRanges` of width 1 on `chr22`

## Source

HG001 GRCh37 v4.2.1 benchmark, restricted to the chromosome 22 window

## Details

These are positions, not counts. One of the four has no non-reference
read. `dropUnsupportedSnps` removes that label.
