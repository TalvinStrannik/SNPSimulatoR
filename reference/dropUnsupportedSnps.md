# Drop SNP labels that have no alternative reads

A labelled site whose non-reference count is zero cannot support an
alternative allele. Those labels are removed. The frequency table itself
is not changed

## Usage

``` r
dropUnsupportedSnps(data, target)
```

## Arguments

- data:

  A frequency table, or a file path to one

- target:

  SNP labels as a data.frame, or a file path to a table, with a
  `position` column

## Value

The target table without unsupported SNP positions. The attribute
`n_dropped` is the number of removed labels

## Examples

``` r
sites <- data.frame(
    position = c("chr1:10", "chr1:20"),
    reference = c("A", "C"),
    A = c(10L, 0L),
    C = c(0L, 9L),
    G = c(0L, 3L),
    T = c(0L, 0L),
    stringsAsFactors = FALSE
)
labels <- data.frame(
    position = c("chr1:10", "chr1:20"),
    stringsAsFactors = FALSE
)
dropUnsupportedSnps(sites, labels)
#>   position
#> 1  chr1:20
```
