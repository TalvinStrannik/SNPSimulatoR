# Histogram of predicted SNP probabilities

These scores are classifier probabilities, not hypothesis-test p-values

## Usage

``` r
plotScores(trained, model)
```

## Arguments

- trained:

  An `SNPTrainResult` from `trainCallers`

- model:

  Name of one model stored in `trained`

## Value

A ggplot object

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
plotScores(trained, "log_reg")
```
