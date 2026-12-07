# Plot positive-count laws on an observed channel histogram

Plot the probability of each fitted positive-count law on the histogram
of an observed channel.

## Usage

``` r
plotLawFit(
  data,
  target,
  laws = "all",
  group = c("non_snp", "snp"),
  channels = c("x1", "x2", "x3", "x4"),
  comparison = NULL,
  minPositive = 30L,
  lower = NULL,
  xmax = NULL
)
```

## Arguments

- data:

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- target:

  SNP positions as a `GRanges`

- laws:

  Positive-count laws to plot. Default is `"all"`. Names that are absent
  from `comparison` are skipped

- group:

  `snp` or `non_snp`. Default is `non_snp`

- channels:

  Channel names. Default is `x1`, `x2`, `x3` and `x4`

- comparison:

  A `LawComparison` table from `compareLaws`. `NULL` fits `laws` itself

- minPositive:

  Minimum number of positive counts used when `comparison` is `NULL`.
  Default is 30

- lower:

  Coverage floor used when `comparison` is `NULL`. `NULL` detects a
  floor

- xmax:

  Upper limit of the read-count axis. `NULL` uses the 99th percentile of
  each channel. `Inf` shows every count

## Value

A ggplot object. The vertical axis is the fraction of sites

## Details

Bars are the fraction of observed sites in the selected class. Lines are
the probability each fitted law assigns to that integer. The probability
is computed after the same truncation and rounding that the generator
uses when it samples a count. The line is the fitted probability mass,
rather than a second sample of sites.

`comparison` reuses a table from `compareLaws`. `NULL` fits `laws` for
the requested channels. `xmax = NULL` stops each panel at the 99th
percentile. A minority bar at zero is printed as a share and left off
the panel, because every law of a channel has that same zero mass and
the Akaike information criterion compares the positive counts.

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
plotLawFit(
    sites, labels,
    laws = c("gamma", "poisson"),
    group = "non_snp", channels = "x1", minPositive = 5
)
#> Error in .readPileup(data): Pass a site table from asSiteTable, collectBasesPileup, simulateSites or callSites. A data.frame or a file goes through asSiteTable
```
