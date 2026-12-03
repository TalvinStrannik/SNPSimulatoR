# Plot ROC curves for the held-out test set

Plot a receiver operating characteristic curve for each trained caller.

## Usage

``` r
plotRoc(trained)
```

## Arguments

- trained:

  An `SNPTrainResult` from `trainCallers`

## Value

A ggplot object. Each model is one curve

## Details

Curves use the scores stored for the test set held out by
`trainCallers`. A curve needs both classes and non-constant scores on
that test set.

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
plotRoc(trained)
```
