# Positive-count laws available to the parametric generator

Give the positive-count law names accepted by the parametric generator.

## Usage

``` r
SUPPORTED_SIM_LAWS
```

## Value

Character vector of positive-count law names

## Details

`gamma` is the default of `fitSimulation`. Pass several names, or
`"all"`, to let the Akaike information criterion choose among them.
`compareLaws` and `plotLawFit` accept the same names.

## Examples

``` r
stopifnot("gamma" %in% SUPPORTED_SIM_LAWS)
```
