# Add noise to nucleotide counts

Add random noise to the A, C, G and T counts of a frequency table.

## Usage

``` r
addNoise(
  data,
  sigma = 0.1,
  type = c("lognormal", "normal_right", "poisson", "gaussian", "exponential"),
  seed = NULL
)
```

## Arguments

- data:

  A frequency table, or a file path to one

- sigma:

  A numeric vector of length 1 or 4. It sets the non-negative noise
  level. Default is 0.1

- type:

  The noise model. One name from `SUPPORTED_NOISE`. Default is
  `lognormal`

- seed:

  An optional seed for the random number generator. `NULL` does not
  reset the generator

## Value

The same frequency table, with noisy nucleotide counts added

## Details

`sigma` is the noise parameter. Its meaning depends on the model. Counts
are then rounded to non-negative integers.

`lognormal` is the default. Each positive count is multiplied by
`exp(sigma * Z)`. `Z` is a random number from the standard normal
distribution. A count of zero stays zero.

`normal_right` adds one random number from the right half of a normal
distribution. The number is `abs(Z) * sigma`, where `Z` is a standard
normal random number. The count cannot decrease.

`poisson` adds a random number from the Poisson distribution with mean
`sigma`.

`gaussian` adds a random number from the normal distribution with mean 0
and standard deviation `sigma`. A negative result is set to 0.

`exponential` adds a random number from the exponential distribution
with mean `sigma`.

The last four models can turn a zero into a positive count. A `sigma` of
length 1 is used for every nucleotide column. A `sigma` of length 4
gives one value for the A, C, G and T nucleotides, in that order. A
`sigma` of 0 leaves that column unchanged.

## Examples

``` r
sites <- data.frame(
    position = c("chr1:1", "chr1:2"),
    reference = c("A", "C"),
    A = c(10L, 0L),
    C = c(0L, 8L),
    G = c(0L, 0L),
    T = c(0L, 0L),
    stringsAsFactors = FALSE
)
addNoise(sites, sigma = 0)
#>   position reference  A C G T
#> 1   chr1:1         A 10 0 0 0
#> 2   chr1:2         C  0 8 0 0
addNoise(sites, sigma = 1, type = "poisson", seed = 1)
#>   position reference  A  C G T
#> 1   chr1:1         A 10  1 0 3
#> 2   chr1:2         C  1 10 2 1
```
