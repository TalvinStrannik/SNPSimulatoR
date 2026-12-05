# Write scored sites to a VCF object

Build a `CollapsedVCF` for sites that carry an alternative allele.

## Usage

``` r
writeVcf(
  calls,
  file = NULL,
  vcfDir = NULL,
  workDir = NULL,
  score = "ML_Prediction",
  phred = FALSE
)
```

## Arguments

- calls:

  A site table from `callSites`. The score is a column of the row data

- file:

  File name or path. `NULL`, the default, does not write a file

- vcfDir:

  Directory for a relative `file`. `NULL` uses `workDir`

- workDir:

  Working directory. `NULL` uses the current directory. A relative
  `vcfDir` is resolved inside it

- score:

  Name of the column copied into `QUAL`. Default is `ML_Prediction`

- phred:

  If `TRUE`, convert `score` to a Phred quality. If `FALSE`, copy the
  score as it is. Default is `FALSE`

## Value

A `CollapsedVCF`

## Details

Each site with at least one non-reference read becomes one record.
`QUAL` is the score column, rounded to four digits when it is numeric.
`phred = FALSE`, the default, copies that score, so a classifier
probability stays a probability. `phred = TRUE` writes the Phred quality
of the call, \\-10 \log\_{10}(1 - p)\\. A score of 1, and any score
whose complement is below `1e-10`, is written as 100. `INFO` carries
`DP`, `MMsum` and `MM`. Sites with no alternative reads are skipped,
because a VCF record needs an ALT allele.

`file = NULL` returns the object and does not write a file. A file name
is resolved in `vcfDir`, and `.vcf` is added when it is missing. An
absolute `file` is used as given.

## Examples

``` r
calls <- data.frame(
    position = c("chr1:100", "chr1:200"),
    reference = c("A", "C"),
    A = c(10L, 1L),
    C = c(0L, 12L),
    G = c(6L, 0L),
    T = c(0L, 0L),
    ML_Prediction = c(0.9, 0.2),
    stringsAsFactors = FALSE
)
writeVcf(siteTable(calls), "example", vcfDir = tempdir())
#> class: CollapsedVCF 
#> dim: 2 0 
#> rowRanges(vcf):
#>   GRanges with 4 metadata columns: REF, ALT, QUAL, FILTER
#> info(vcf):
#>   DataFrame with 3 columns: DP, MMsum, MM
#> info(header(vcf)):
#>          Number Type    Description                                           
#>    DP    1      Integer Read depth                                            
#>    MMsum 1      Integer Number of supporting reads for alternative alleles    
#>    MM    A      Integer Number of supporting reads for each alternative allele
#> geno(vcf):
#>   List of length 0: 
```
