# Simulate a frequency table from a fitted generator

Simulate SNP and non-SNP nucleotide counts from a fitted generator.

## Usage

``` r
simulateSites(fit, nSnp, nNonSnp, seqname = "chr22", start = 1L, seed = NULL)
```

## Arguments

- fit:

  An `SNPSimFit` object from `fitSimulation`

- nSnp:

  Number of SNP sites to sample

- nNonSnp:

  Number of non-SNP sites to sample

- seqname:

  Chromosome name used in `position`. Default is `chr22`

- start:

  First genomic coordinate. Default is 1

- seed:

  An optional seed for the random number generator. `NULL` does not
  reset the generator

## Value

A list with `data`, the frequency table, and `target`, the SNP positions

## Details

SNP sites and non-SNP sites are sampled separately and then shuffled.
Positions are written as `seqname:coordinate` starting at `start`. The
returned `target` table lists the simulated SNP positions, and `data` is
the frequency table.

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
fit <- fitSimulation(
    sites, labels,
    method = "bootstrap", verbose = FALSE
)
simulateSites(fit, nSnp = 4, nNonSnp = 6, seed = 2)
#> $data
#>    position reference  A  C G T
#> 1   chr22:1         A 13 13 0 0
#> 2   chr22:2         A 22  9 0 0
#> 3   chr22:3         A 35  0 0 0
#> 4   chr22:4         A 21 14 0 0
#> 5   chr22:5         A 35  3 0 0
#> 6   chr22:6         A 27  0 0 0
#> 7   chr22:7         A 35  0 0 0
#> 8   chr22:8         A 32  1 0 0
#> 9   chr22:9         A 22  9 0 0
#> 10 chr22:10         A 28  1 0 0
#> 
#> $target
#>   position
#> 1  chr22:1
#> 2  chr22:2
#> 3  chr22:4
#> 4  chr22:9
#> 
```
