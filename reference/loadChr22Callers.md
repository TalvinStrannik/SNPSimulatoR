# Load callers fitted on chromosome 22

Load the SNP callers stored in
[`chr22Callers`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Callers.md).

## Usage

``` r
loadChr22Callers(model = NULL)
```

## Arguments

- model:

  One or more names from `SUPPORTED_ML_MODELS`. `NULL` returns every
  caller. Default value is `NULL`

## Value

One `SNPModel` when `model` has length 1, otherwise a named list of
callers

## Details

`model = NULL` returns every caller, in the order of
`SUPPORTED_ML_MODELS`. One name returns that `SNPModel`. Pass the result
to `callSites`.

## Examples

``` r
model <- loadChr22Callers("log_reg")
data(chr22Pileup, package = "SNPSimulatoR")
head(callSites(chr22Pileup, model, probability = TRUE))
#> class: RangedSummarizedExperiment 
#> dim: 6 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(6): chr22:20454899 chr22:20454900 ... chr22:20454903
#>   chr22:20454904
#> rowData names(3): reference ML_Probability ML_Prediction
#> colnames(1): NA12878
#> colData names(0):
```
