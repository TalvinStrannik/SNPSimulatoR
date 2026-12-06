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

The callers use the features `total` and `x_sum_norm`.

Five callers were fitted on the NA12878 GRCh37 pile-up of chromosome 22.
That table keeps sites with total coverage of at least 10, from
`chr22:16050343` to `chr22:51243203`. Labels are the 44,767 HG001 expert
single-nucleotide variants that have at least one non-reference read.
The same number of non-SNP sites is sampled from the other sites of that
table.

Five callers are tuned by cross-validated Matthews correlation on the
same grid as `trainCallers`. The random forest is stored with 100 trees,
one candidate feature at each split and a terminal node of 300 sites.
The decision threshold is 0.5. On the held-out fifth of that
chromosome-wide sample those five callers have a Matthews correlation of
about 0.97.

The SVM is an L2-regularized L2-loss linear SVC (`LiblineaR` type 2).
`LiblineaR` returns probabilities only for its logistic types, so this
caller stores a logistic calibration of the decision value, and both
features are centered and scaled with the training moments. The full
chromosome is not shipped, so this SVM is fitted on the bundled site
tables: every labelled site in `chr22Pileup` and `chr22SnpSample`, and
an equal number of non-SNP sites drawn from the window. On the held-out
fifth of that sample its Matthews correlation is 0.95.

Load the callers with `loadChr22Callers`. Pass a loaded caller to
`callSites`.
