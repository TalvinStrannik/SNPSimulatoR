
<!-- README.md is generated from README.Rmd. Please edit that file -->

# SNPSimulatoR

<!-- badges: start -->

[![R build
status](https://github.com/TalvinStrannik/SNPSimulatoR/actions/workflows/check-bioc.yml/badge.svg)](https://github.com/TalvinStrannik/SNPSimulatoR/actions/workflows/check-bioc.yml)
[![GitHub
issues](https://img.shields.io/github/issues/TalvinStrannik/SNPSimulatoR)](https://github.com/TalvinStrannik/SNPSimulatoR/issues)
[![GitHub
pulls](https://img.shields.io/github/issues-pr/TalvinStrannik/SNPSimulatoR)](https://github.com/TalvinStrannik/SNPSimulatoR/pulls)
<!-- badges: end -->

The package SNPSimulatoR performs generative modelling and intelligent
identification of single nucleotide polymorphisms (SNPs) in the human
genome. The generative model simulates the site coverage of nucleotide
reads in the A, C, G and T channels, based on parametric and
nonparametric methods for determining the probability distributions of
SNP and non-SNP sites from the experimental sequencing data. It takes
into account the statistical correlations between the coverage of the A,
C, G and T channels, and adds predefined noise to the coverage for
testing, comparative analysis and selection of SNP callers. The package
counts the coverage of the nucleotides A, C, G and T from a BAM file,
simulates SNP and non-SNP read counts, trains classifiers on coverage
and the alternative-allele fraction, and returns the calls as a VCF
object.

## Installation instructions

Get the latest stable `R` release from
[CRAN](http://cran.r-project.org/). Then install `SNPSimulatoR` from
[Bioconductor](http://bioconductor.org/) using the following code:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("SNPSimulatoR")
```

And the development version from
[GitHub](https://github.com/TalvinStrannik/SNPSimulatoR) with:

``` r
BiocManager::install("TalvinStrannik/SNPSimulatoR")
```

## Example

This example builds a site table and summarises it. The package vignette
is the user’s manual.

``` r
library("SNPSimulatoR")
sites <- data.frame(
    position = c("chr1:10", "chr1:20", "chr1:30"),
    reference = c("A", "C", "G"),
    A = c(20L, 1L, 0L),
    C = c(0L, 19L, 0L),
    G = c(0L, 0L, 8L),
    T = c(0L, 2L, 8L),
    stringsAsFactors = FALSE
)
summarisePileup(asSiteTable(sites))
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1       chr1       3    NA        16       18           20       21        22
#>   alt_site_fraction
#> 1         0.6666667
```

## Citation

Below is the citation output from using `citation("SNPSimulatoR")` in R.
Please run this yourself to check for any updates on how to cite
**SNPSimulatoR**.

``` r
print(citation("SNPSimulatoR"), bibtex = TRUE)
#> To cite SNPSimulatoR in publications use:
#> 
#>   Yatskou, M. M., Sarnatski, D. D., Skakun, V. V., Grinev, V. V.
#>   (2025). Software complex for simulation modelling of single
#>   nucleotide genetic polymorphism sites. Informatika, 22(2), 81-94.
#>   https://doi.org/10.37661/1816-0301-2025-22-2-81-94
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {Software complex for simulation modelling of single nucleotide genetic polymorphism sites},
#>     author = {Mikalai M. Yatskou and Dzianis D. Sarnatski and Vasiliy V. Skakun and Vasiliy V. Grinev},
#>     journal = {Informatika},
#>     year = {2025},
#>     volume = {22},
#>     number = {2},
#>     pages = {81--94},
#>     doi = {10.37661/1816-0301-2025-22-2-81-94},
#>     url = {https://doi.org/10.37661/1816-0301-2025-22-2-81-94},
#>     note = {R package version 0.99.0},
#>   }
```

Please note that `SNPSimulatoR` was only made possible thanks to many
other R and bioinformatics software authors, which are cited either in
the vignettes and/or the paper(s) describing this package.

## Code of Conduct

Please note that the SNPSimulatoR project is released with a
[Contributor Code of
Conduct](http://bioconductor.org/about/code-of-conduct/). By
contributing to this project, you agree to abide by its terms.
