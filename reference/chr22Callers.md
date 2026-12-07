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

Public 10x Genomics NA12878 phased BAM and the HG001 GRCh37 v4.2.1
benchmark, restricted to the bundled chromosome 22 tables

## Details

The callers use the features `total` and `x_sum_norm`.

All six were fitted on the bundled NA12878 GRCh37 site tables. The SNP
class is every labelled site with coverage of at least 10: the three
window labels that have a non-reference read, and the `chr22SnpSample`
sites that also reach that coverage. That is 3493 sites. The non-SNP
class is the same number of sites drawn from the HG001 v4.2.1
high-confidence regions on chromosome 22, at positions with no benchmark
SNV call. The window overlaps those regions in only about 16 kb, so the
non-SNP sites are taken from the rest of the chromosome and counted at
base quality 20 and mapping quality 20.

Parameters come from five-fold cross-validated Matthews correlation on
the same grid as `trainCallers`. The random forest is stored with 100
trees, one candidate feature at each split and a terminal node of 5
sites. The decision threshold is 0.5. On the held-out fifth of this
sample every caller has a Matthews correlation of 0.996.

The SVM is an L2-regularized L2-loss linear SVC (`LiblineaR` type 2).
`LiblineaR` returns probabilities only for its logistic types, so this
caller stores a logistic calibration of the decision value, and both
features are centered and scaled with the training moments.

Load the callers with `loadChr22Callers`. Pass a loaded caller to
`callSites`.
