# Evaluate caller accuracy on the held-out test set

Evaluate trained callers on the test set held out by `trainCallers`.

## Usage

``` r
evaluateCallers(trained, metrics = SUPPORTED_ACCURACY_METRICS)
```

## Arguments

- trained:

  An `SNPTrainResult` from `trainCallers`

- metrics:

  Character vector. Any of `Accuracy`, `Precision`, `Recall`, `F1` and
  `MCC`. Default is all of them

## Value

A data.frame with one row per model

## Details

Metrics are computed once, from the probabilities stored by
`trainCallers`. The cross-validation score is used only to pick
parameters. `metrics` chooses any of `Accuracy`, `Precision`, `Recall`,
`F1` and `MCC`.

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
evaluateCallers(trained)
#>     model Accuracy Precision Recall F1 MCC
#> 1 log_reg        1         1      1  1   1
```
