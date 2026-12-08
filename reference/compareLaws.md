# Compare positive-count laws by the Akaike information criterion

Compare positive-count laws for each nucleotide channel by the Akaike
information criterion.

## Usage

``` r
compareLaws(
  data,
  target,
  laws = "all",
  group = c("both", "snp", "non_snp"),
  minPositive = 30L,
  lower = NULL,
  threads = 1L
)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- target:

  SNP positions as a `GRanges`

- laws:

  Positive-count laws to compare. Default value is `"all"`

- group:

  `both`, `snp` or `non_snp`. Default value is `both`

- minPositive:

  Minimum number of positive counts required before a law is fitted.
  Default value is 30

- lower:

  Smallest total coverage kept in the sample. `NULL` detects a floor,
  and `0` turns truncation off

- threads:

  Workers used while the four channels are extracted. Default value is 1

## Value

A data.frame of class `LawComparison`, one row per class, channel and
law. Columns are `class`, `channel`, `law`, `status`, `aic`, `delta`,
`selected`, `p1`, `p2`, `zeroProb`, `lower`, `n` and `nPositive`

## Details

Each channel of each requested class is fitted with every law named in
`laws`. `delta` is that AIC minus the smallest finite AIC on the same
channel. The law that `fitSimulation` keeps has `delta` 0 and `selected`
equal to `TRUE`. A tie keeps the name that appears first in `laws`.

A channel with fewer than `minPositive` positive counts has
`status = "point"` and is not fitted. A channel whose positive counts
are all equal has `status = "constant"`: a narrow gamma is stored so
that sampling has a quantile function, and AIC is not used.
`status = "failed"` means that law did not converge.
`status = "moments"` means every requested fit failed and gamma moments
were used instead.

The zero probability is the observed share of zeros. It is the same for
every law of a channel, and it is separate from the AIC.

## Examples

``` r
set.seed(1)
n <- 40
sites <- data.frame(
    position = paste0("chr1:", seq_len(n)),
    reference = "A",
    A = c(rpois(15, 12), rpois(25, 30)),
    C = c(rpois(15, 8), rpois(25, 1)),
    G = 0L,
    T = 0L,
    stringsAsFactors = FALSE
)
sites <- asSiteTable(sites)
labels <- SummarizedExperiment::rowRanges(sites)[1:15]
compareLaws(
    sites, labels,
    laws = c("gamma", "poisson"),
    minPositive = 5
)
#>      class channel     law status       aic      delta selected         p1
#> 1      snp      x1   gamma fitted  75.93863 0.00000000     TRUE 24.1579155
#> 2      snp      x1 poisson fitted  75.94878 0.01014829    FALSE 13.2666437
#> 3      snp      x2   gamma fitted  76.65174 0.98929844    FALSE 10.5213703
#> 4      snp      x2 poisson fitted  75.66244 0.00000000     TRUE  9.1323459
#> 5      snp      x3   point  point        NA         NA     TRUE         NA
#> 6      snp      x4   point  point        NA         NA     TRUE         NA
#> 7  non_snp      x1   gamma fitted 152.52833 1.82804669    FALSE 38.7726716
#> 8  non_snp      x1 poisson fitted 150.70029 0.00000000     TRUE 29.6400000
#> 9  non_snp      x2   gamma fitted  34.30579 4.16616329    FALSE  4.4943799
#> 10 non_snp      x2 poisson fitted  30.13962 0.00000000     TRUE  0.6384112
#> 11 non_snp      x3   point  point        NA         NA     TRUE         NA
#> 12 non_snp      x4   point  point        NA         NA     TRUE         NA
#>          p2 zeroProb lower  n nPositive
#> 1  1.820949     0.00     0 15        15
#> 2  0.000000     0.00     0 15        15
#> 3  1.151975     0.00     0 15        15
#> 4  0.000000     0.00     0 15        15
#> 5        NA     1.00     0 15         0
#> 6        NA     1.00     0 15         0
#> 7  1.308120     0.00     0 25        25
#> 8  0.000000     0.00     0 25        25
#> 9  3.321922     0.32     0 25        17
#> 10 0.000000     0.32     0 25        17
#> 11       NA     1.00     0 25         0
#> 12       NA     1.00     0 25         0
```
