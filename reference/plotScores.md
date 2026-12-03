# Plot a histogram of predicted SNP probabilities

Plot the SNP probabilities predicted for the held-out test set.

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

## Details

The scores are classifier probabilities. Sites are filled by the true
class stored in the test set.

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
