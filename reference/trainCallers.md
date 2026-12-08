# Train SNP callers and keep a stratified test set

Train SNP classifiers on coverage and the alternative-allele fraction,
and hold out a stratified test set.

## Usage

``` r
trainCallers(
  data,
  target,
  models = SUPPORTED_ML_MODELS,
  tune = TRUE,
  testFraction = 0.2,
  folds = 5L,
  seed = 1,
  verbose = TRUE,
  threads = 1L
)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- target:

  SNP positions as a `GRanges`

- models:

  Character vector of model names. Default value is every supported
  model

- tune:

  If `TRUE`, select parameters on the grid. If `FALSE`, use one fixed
  parameter set

- testFraction:

  Fraction of each class held out for the final metrics Default value is
  0.2

- folds:

  Number of cross-validation folds used while tuning Default value is 5.
  It is reduced when a class is smaller than that

- seed:

  Seed for the split and the parameter search. `NULL` does not reset the
  random number generator. Default value is 1

- verbose:

  If `TRUE`, print the model being trained and the cross-validated
  Matthews correlation

- threads:

  Workers for feature extraction and for `xgboost`. The other callers
  stay on one thread. Default value is 1

## Value

An object of class `SNPTrainResult`. `models` is a named list of
`SNPModel` objects. `test` holds the held-out labels and predicted
probabilities

## Details

Features are the site coverage `total` and the alternative-allele
fraction `x_sum_norm`. The classifiers are one `rpart` tree, an L2-loss
linear SVC (`LiblineaR` type 2; both features are centered and scaled,
and the probability is a logistic calibration of the decision value),
logistic regression, `randomForest`, `xgboost` and a one-hidden-layer
`nnet`. When `tune` is `TRUE`, a short grid is compared by stratified
cross-validation on the training sites. The selection criterion is the
Matthews correlation coefficient. `evaluateCallers` scores the sites
held out by `testFraction`. The cross-validation score is used only to
pick parameters.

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
sites <- asSiteTable(sites)
labels <- SummarizedExperiment::rowRanges(sites)[1:20]
trainCallers(sites, labels, models = "rpart", tune = FALSE, verbose = FALSE)
#> Trained SNP callers
#> Models: rpart
#> Training sites: 48
#> Test sites: 12
```
