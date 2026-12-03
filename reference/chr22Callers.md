# Callers fitted on chromosome 22

Provide six `SNPModel` callers fitted on chromosome 22.

## Usage

``` r
data(chr22Callers)
```

## Format

A named list of six `SNPModel` objects. The names are
`SUPPORTED_ML_MODELS`

## Source

NA12878 GRCh37 chromosome 22 pile-up and the HG001 expert SNV catalogue

## Details

The callers were fitted on the NA12878 GRCh37 pile-up of chromosome 22.
That table keeps sites with total coverage of at least 10, from
`chr22:16050343` to `chr22:51243203`. Labels are the 44,767 HG001 expert
single-nucleotide variants that have at least one non-reference read.
The same number of non-SNP sites is sampled from the other sites of that
table. The features are `total` and `x_sum_norm`.

Five callers are tuned by cross-validated Matthews correlation on the
same grid as `trainCallers`. The random forest is stored with 100 trees,
one candidate feature at each split and a terminal node of 300 sites.
The decision threshold is 0.5. On the held-out fifth of the sample every
caller has a Matthews correlation of about 0.97.

Load the callers with `loadChr22Callers`. Pass a loaded caller to
`callSites`.
