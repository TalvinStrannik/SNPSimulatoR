# Build a site table from a table or a file

`asSiteTable` is the entry point for a data.frame or a count file. Every
other function expects the `RangedSummarizedExperiment` this constructor
returns.

## Usage

``` r
asSiteTable(data, sample = "sample")
```

## Arguments

- data:

  A data.frame, a file path, or a site table

- sample:

  Sample name used as the single column name. Ignored when `data` is
  already a one-sample site table. Default is `sample`

## Value

A `RangedSummarizedExperiment` with assays `A`, `C`, `G` and `T`

## Details

`data` is a data.frame or a path to a delimited table with columns
`position`, `reference`, `A`, `C`, `G` and `T`. `position` has the form
`chrZ:coordinate`. A table may use `seqnames` and `start` instead of
`position`. An existing site table is returned in the same shape.
`collectBasesPileup`, `callSites` and `simulateSites` already return
this object, so they do not need `asSiteTable`.

## Examples

``` r
sites <- data.frame(
    position = c("chr1:1", "chr1:2"),
    reference = c("A", "C"),
    A = c(8L, 1L),
    C = c(1L, 9L),
    G = c(0L, 0L),
    T = c(0L, 0L),
    stringsAsFactors = FALSE
)
asSiteTable(sites)
#> class: RangedSummarizedExperiment 
#> dim: 2 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(2): chr1:1 chr1:2
#> rowData names(1): reference
#> colnames(1): sample
#> colData names(0):
```
