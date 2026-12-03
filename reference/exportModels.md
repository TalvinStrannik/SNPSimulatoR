# Write one RDS file per trained caller

Write each trained caller to its own RDS file.

## Usage

``` r
exportModels(trained, dir = ".")
```

## Arguments

- trained:

  An `SNPTrainResult`, one `SNPModel`, or a named list of `SNPModel`
  objects

- dir:

  Directory that receives the files. It is created when missing Default
  is the current directory

## Value

The file paths of the RDS files that were written. The value is
invisible, so assign it or pass it to `print` to see the paths

## Details

Every caller, including `nnet` and `xgboost`, is written with `saveRDS`
as an `SNPModel`. The file names are `rpart.rds`, `SVM.rds`,
`log_reg.rds`, `rand_forest.rds`, `xgboost.rds` and `nnet.rds`. Read a
file back with `loadModel`.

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
    models = "rpart", tune = FALSE, verbose = FALSE
)
exportModels(trained, dir = tempdir())
```
