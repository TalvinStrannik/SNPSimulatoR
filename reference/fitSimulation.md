# Fit a generator for SNP and non-SNP read counts

Fit a generator of nucleotide read counts separately for SNP and non-SNP
sites.

## Usage

``` r
fitSimulation(
  data,
  target,
  method = c("parametric", "empirical", "bootstrap"),
  laws = "gamma",
  minPositive = 30L,
  lower = NULL,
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

- method:

  `parametric`, `empirical` or `bootstrap`

- laws:

  Positive-count laws the parametric generator may use. Default is
  `"gamma"`. `"all"` uses `SUPPORTED_SIM_LAWS`. Ignored by the empirical
  and bootstrap generators

- minPositive:

  Minimum number of positive counts required before a continuous or
  empirical law is fitted. Default value is 30

- lower:

  Smallest total coverage kept in the sample. `NULL` detects a floor,
  and `0` turns truncation off

- verbose:

  If `TRUE`, print the class sizes and chosen laws

- threads:

  Workers used while the four channels are extracted. Default value
  is 1. The bootstrap generator does not use them

## Value

An object of class `SNPSimFit`

## Details

Three generators are available. `parametric` fits each channel as a
point mass at zero plus one positive law. The default law is gamma. Pass
several names in `laws`, or `"all"`, and the lowest Akaike information
criterion (AIC) among those candidates is kept. The candidates are
gamma, Weibull, a normal truncated at zero, log-normal, exponential,
zero-truncated Poisson and zero-truncated negative binomial. `empirical`
stores the quantile function of the positive counts. Both link the four
nucleotide channels with a Gaussian copula. Dependence is estimated on
the normal scores of the uniforms the sampler inverts, so the zero mass
is on the same scale as the draw. The total coverage is the sum of the
four channels. `bootstrap` resamples the observed sites inside each
class.

Channels are the reference count and the three other base counts sorted
from largest to smallest. On the way back, the largest alternate count
is placed on a base drawn from the substitutions observed for that
reference. A channel with fewer than `minPositive` non-zero observations
stays at zero. A channel that takes only one positive value is stored as
a narrow gamma around that value.

`lower` is the smallest total coverage that a sampled positive count may
take. `NULL` detects a floor when at least five percent of a class has
total coverage equal to the minimum. That shape is left by a coverage
filter. `0` leaves every law untruncated. A channel is truncated only
when the median of its positive counts is at or above that floor, so a
rare alternate allele that starts at one stays untruncated.

## Examples

``` r
set.seed(1)
n <- 40
sites <- data.frame(
    position = paste0("chr1:", seq_len(n)),
    reference = "A",
    A = c(rpois(15, 20), rpois(25, 30)),
    C = c(rpois(15, 12), rpois(25, 1)),
    G = 0L,
    T = 0L,
    stringsAsFactors = FALSE
)
sites <- asSiteTable(sites)
labels <- SummarizedExperiment::rowRanges(sites)[1:15]
fitSimulation(sites, labels, minPositive = 5, verbose = FALSE)
#> SNP simulation fit
#> Method: parametric
#> Laws: gamma
#> SNP sites: 15
#>   laws: x1=gamma, x2=gamma, x3=point, x4=point
#>   zero mass: 0, 0, 1, 1
#> Non-SNP sites: 25
#>   laws: x1=gamma, x2=gamma, x3=point, x4=point
#>   zero mass: 0, 0.32, 1, 1
```
