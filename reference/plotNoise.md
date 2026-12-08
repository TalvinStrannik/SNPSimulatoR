# Compare one base column under several noise models

Compare one nucleotide column with a noisy copy from each requested
model.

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

  A site table from `asSiteTable`, `collectBasesPileup`, `simulateSites`
  or `callSites`

- sigma:

  A numeric vector of length 1 or 4. It sets the non-negative noise
  level. Default value is 0.1

- types:

  Noise models to plot. Default value is every name in `SUPPORTED_NOISE`

- column:

  Nucleotide column to plot. Default value is `A`

- n:

  Maximum number of sites drawn from the table. Default value is 5000.
  `NULL` uses every site

- seed:

  Optional seed, reused for every model so the comparison does not
  depend on the order of the random stream

## Value

A ggplot object, one panel per model

## Details

`sigma` is the noise parameter, and its meaning depends on the model, so
the panels show the shape of each noise model. The same `seed` is reused
for every model. See `addNoise` for the definition of each model.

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
plotNoise(asSiteTable(sites), sigma = 1, n = 20, seed = 1)
```
