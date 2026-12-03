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
  caller. Default is `NULL`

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
pileup <- system.file(
    "extdata", "chr22_pileup.txt",
    package = "SNPSimulatoR"
)
head(callSites(pileup, model, probability = TRUE))
#>         position reference  A  C  G  T ML_Prediction
#> 1 chr22:20454899         A 10  0  0  0   0.006636926
#> 2 chr22:20454900         G  0  0 10  0   0.006636926
#> 3 chr22:20454901         T  0  0  0 10   0.006636926
#> 4 chr22:20454902         G  0  0 10  0   0.006636926
#> 5 chr22:20454903         A 10  0  0  0   0.006636926
#> 6 chr22:20454904         C  0 11  0  0   0.006730447
```
