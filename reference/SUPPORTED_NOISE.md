# Noise models available to `addNoise`

Give the noise-model names accepted by `addNoise` and `plotNoise`.

## Usage

``` r
SUPPORTED_NOISE
```

## Value

Character vector of noise-model names

## Details

`sigma` is the noise parameter. For `lognormal` it is the standard
deviation of the normal distribution on the log scale. For
`normal_right` it is the standard deviation of the right half of a
normal distribution. For `poisson` it is the Poisson mean. For
`gaussian` it is the normal standard deviation. For `exponential` it is
the exponential mean. `lognormal` is the default.

## Examples

``` r
stopifnot("lognormal" %in% SUPPORTED_NOISE)
```
