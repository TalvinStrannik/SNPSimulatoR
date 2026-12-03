# Compare observed channels with a sample from a fitted generator

Plot observed nucleotide-channel histograms against a sample from a
fitted generator.

## Usage

``` r
plotChannelFit(
  data,
  target,
  fit,
  group = c("snp", "non_snp"),
  n = NULL,
  seed = NULL,
  xmax = NULL
)
```

## Arguments

- data:

  A frequency table, or a file path to one

- target:

  SNP labels as a data.frame, or a file path to a table, with a
  `position` column

- fit:

  An `SNPSimFit` from `fitSimulation`

- group:

  `snp` or `non_snp`. Default is `snp`

- n:

  Number of sites sampled from the fit. `NULL` uses the number of
  observed sites in the selected class

- seed:

  An optional seed for the random number generator. `NULL` does not
  reset the generator. The seed fixes the sample, so the same figure can
  be produced again

- xmax:

  Upper limit of the read-count axis. `NULL` uses the 99th percentile of
  each channel. `Inf` shows every count

## Value

A ggplot object, one panel per channel. The vertical axis is the
fraction of sites in that series

## Details

Channels are the reference count (`x1`) and the other three bases sorted
from largest to smallest (`x2`, `x3`, `x4`). Each bar is the fraction of
sites inside its own series, so a sample of size `n` can be compared
with a much larger observed class. A channel that is a point mass at
zero is one bar at zero.

`n` is the number of sites sampled from the fit. It does not limit the
observed sites. The observed bars use every site of the selected class.

`xmax` is the upper limit of the read-count axis. `NULL` uses the 99th
percentile of each channel, so a few very deep sites do not set the
axis. `Inf` shows every count. When most counts are positive but a bar
at zero is much taller than the rest, that share is printed on the panel
and the bar is left off, so the positive counts keep their height.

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
labels <- data.frame(
    position = sites$position[1:15],
    stringsAsFactors = FALSE
)
fit <- fitSimulation(sites, labels, minPositive = 5, verbose = FALSE)
plotChannelFit(sites, labels, fit, n = 40, seed = 2)
```
