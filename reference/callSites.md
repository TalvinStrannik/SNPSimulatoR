# Compute a classifier score for each site

`callSites` does not compute a hypothesis-test p-value, and it does not
write a file. It returns a frequency table. The score is stored in the
column `ML_Prediction` of that table.

## Usage

``` r
callSites(data, model, probability = FALSE, threshold = NULL)
```

## Arguments

- data:

  A frequency table, or a file path to one

- model:

  An `SNPModel` from `trainCallers`

- probability:

  If `TRUE`, `ML_Prediction` is the SNP probability. If `FALSE`,
  `ML_Prediction` is the class label 0 or 1. Default is `FALSE`

- threshold:

  Decision threshold used when `probability` is `FALSE`. `NULL` uses the
  threshold stored in `model`. `trainCallers` stores 0.5

## Value

The frequency table of the sites that were scored. The column
`ML_Prediction` holds the probability or the class label

## Details

Sites with no reads are omitted. Their allele fraction is undefined.

`probability = FALSE` stores a class label in `ML_Prediction`. The label
is 1 when the SNP probability is at least `threshold`. Otherwise the
label is 0.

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
labels <- data.frame(
    position = sites$position[1:20],
    stringsAsFactors = FALSE
)
trained <- trainCallers(
    sites, labels,
    models = "rpart", tune = FALSE, verbose = FALSE
)
head(callSites(sites, trained$models$rpart, probability = TRUE))
#>   position reference  A  C G T ML_Prediction
#> 1   chr1:1         A 20 18 0 0             1
#> 2   chr1:2         A 20 18 0 0             1
#> 3   chr1:3         A 20 18 0 0             1
#> 4   chr1:4         A 20 18 0 0             1
#> 5   chr1:5         A 20 18 0 0             1
#> 6   chr1:6         A 20 18 0 0             1
```
