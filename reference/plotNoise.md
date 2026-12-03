# Compare one base column under several noise models

The original counts are plotted next to each noisy copy. `sigma` is the
noise parameter, and its meaning depends on the model, so the panels
show the shape of each noise model rather than a matched intensity.

## Usage

``` r
plotNoise(
  data,
  sigma = 0.1,
  types = SUPPORTED_NOISE,
  column = c("A", "C", "G", "T"),
  n = 5000L,
  seed = NULL
)
```

## Arguments

- data:

  A frequency table, or a file path to one

- sigma:

  A numeric vector of length 1 or 4. It sets the non-negative noise
  level. Default is 0.1

- types:

  Noise models to plot. Default is every name in `SUPPORTED_NOISE`

- column:

  Nucleotide column to plot. Default is `A`

- n:

  Maximum number of sites. `NULL` uses the whole table

- seed:

  Optional seed, reused for every model so the comparison does not
  depend on the order of the random stream

## Value

A ggplot object, one panel per model

## Examples

``` r
sites <- data.frame(
    position = paste0("chr1:", 1:20),
    reference = "A",
    A = 15L,
    C = 1L,
    G = 0L,
    T = 0L,
    stringsAsFactors = FALSE
)
plotNoise(sites, sigma = 1, n = 20, seed = 1)
```
