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
  verbose = TRUE
)
```

## Arguments

- data:

  A frequency table, or a file path to one

- target:

  SNP labels as a data.frame, or a file path to a table

- models:

  Character vector of model names. Default is every supported model

- tune:

  If `TRUE`, select parameters on the grid. If `FALSE`, use one fixed
  parameter set

- testFraction:

  Fraction of each class held out for the final metrics Default is 0.2

- folds:

  Number of cross-validation folds used while tuning Default is 5. It is
  reduced when a class is smaller than that

- seed:

  Seed for the split and the parameter search. `NULL` does not reset the
  random number generator. Default is 1

- verbose:

  If `TRUE`, print the model being trained and the cross-validated
  Matthews correlation

## Value

An object of class `SNPTrainResult`. `models` is a named list of
`SNPModel` objects. `test` holds the held-out labels and predicted
probabilities

## Details

Features are the site coverage `total` and the alternative-allele
fraction `x_sum_norm`. The classifiers are one `rpart` tree, a linear
SVM (`LiblineaR` type 0, so a probability is available), logistic
regression, `randomForest`, `xgboost` and a one-hidden-layer `nnet`.
When `tune` is `TRUE`, a short grid is compared by stratified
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
labels <- data.frame(
    position = sites$position[1:20],
    stringsAsFactors = FALSE
)
trainCallers(sites, labels, models = "rpart", tune = FALSE, verbose = FALSE)
#> Trained SNP callers
#> Models: rpart
#> Training sites: 48
#> Test sites: 12
```
