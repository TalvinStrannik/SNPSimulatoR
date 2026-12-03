# Save a caller or a training result

Save an `SNPModel` or an `SNPTrainResult` as one RDS file.

## Usage

``` r
saveModel(model, file)
```

## Arguments

- model:

  An `SNPModel` or an `SNPTrainResult`

- file:

  File path of the RDS file

## Value

The file path of the written RDS file. The value is invisible, so assign
it or pass it to `print` to see the path

## Details

The file stores the native model together with the feature order
`x_sum_norm`, `total` and the decision threshold. Read the file back
with `loadModel`.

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
path <- saveModel(trained$models$log_reg, tempfile(fileext = ".rds"))
loadModel(path)
#> SNP caller
#> Model: log_reg
#> Features: x_sum_norm, total
#> Threshold: 0.5
```
