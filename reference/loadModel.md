# Load a caller saved by `saveModel`

Load an `SNPModel` or an `SNPTrainResult` written by `saveModel`.

## Usage

``` r
loadModel(file)
```

## Arguments

- file:

  File path of an RDS file written by `saveModel`

## Value

The stored `SNPModel` or `SNPTrainResult`

## Examples

``` r
set.seed(1)
sites <- data.frame(
    position = paste0("chr1:", 1:60),
    reference = "A",
    A = c(rep(20L, 20), rep(40L, 40)),
    C = c(rep(18L, 20), rep(1L, 40)),
    G = 0L,
    T = 0L,
    stringsAsFactors = FALSE
)
labels <- data.frame(
    position = sites$position[1:20],
    stringsAsFactors = FALSE
)
trained <- trainCallers(
    sites, labels,
    models = "log_reg", tune = FALSE, verbose = FALSE
)
path <- saveModel(trained, tempfile(fileext = ".rds"))
loadModel(path)
#> Trained SNP callers
#> Models: log_reg
#> Training sites: 48
#> Test sites: 12
```
