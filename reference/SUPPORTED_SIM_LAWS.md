# Positive-count laws available to the parametric generator

`gamma` is the default. Pass several names to `fitSimulation` to let the
Akaike information criterion (AIC) choose among them

## Usage

``` r
SUPPORTED_SIM_LAWS
```

## Value

Character vector of positive-count law names

## Examples

``` r
stopifnot("gamma" %in% SUPPORTED_SIM_LAWS)
```
