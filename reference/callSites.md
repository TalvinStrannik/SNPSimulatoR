# Compute a classifier score for each site

Score each site that has reads and return the SNP probability or the
class label.

## Usage

``` r
callSites(data, model, probability = FALSE, threshold = NULL, threads = 1L)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- model:

  An `SNPModel` from `trainCallers`

- probability:

  If `TRUE`, `ML_Prediction` is the SNP probability. If `FALSE`,
  `ML_Prediction` is the class label 0 or 1. Default is `FALSE`

- threshold:

  Decision threshold used when `probability` is `FALSE`. `NULL` uses the
  threshold stored in `model`. `trainCallers` stores 0.5

- threads:

  Workers used while the two features are extracted. Default is 1

## Value

A `RangedSummarizedExperiment`. The rowData column `ML_Prediction` holds
the probability or the class label

## Details

The function returns a site table. The score is stored in the rowData
column `ML_Prediction`. Sites with no reads are omitted, because their
allele fraction is undefined.

`probability = FALSE` stores a class label in `ML_Prediction`. The label
is 1 when the SNP probability is at least `threshold`, and 0 otherwise.

`probability = TRUE` stores the SNP probability in `ML_Prediction`. The
probability is a number from 0 to 1.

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
trained <- trainCallers(
    sites, labels,
    models = "rpart", tune = FALSE, verbose = FALSE
)
head(callSites(sites, trained$models$rpart, probability = TRUE))
#> class: RangedSummarizedExperiment 
#> dim: 6 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(6): chr1:1 chr1:2 ... chr1:5 chr1:6
#> rowData names(2): reference ML_Prediction
#> colnames(1): sample
#> colData names(0):
```
