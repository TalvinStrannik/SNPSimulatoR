# Convert scored sites to a VCF object

Convert sites that carry an alternative allele into a `CollapsedVCF`
object.

## Usage

``` r
convertCallsToVcf(
  calls,
  file = NULL,
  vcfDir = NULL,
  workDir = NULL,
  score = "ML_Prediction",
  phred = TRUE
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

  Name of the column copied into `QUAL`. Default value is
  `ML_Prediction`. With `phred = TRUE`, `ML_Probability` is used instead
  when that column is present

- phred:

  If `TRUE`, the default, convert the score to a Phred quality. If
  `FALSE`, copy the score as it is

## Value

A `CollapsedVCF` object

## Details

Each site with at least one non-reference read becomes one record.
`QUAL` is the score column, rounded to four digits when it is numeric.
The default writes a Phred quality, \\-10 \log\_{10}(1 - p)\\. A score
of 1, and any score whose complement is below `1e-10`, is written as
100. `phred = FALSE` copies `score` unchanged. `INFO` carries `DP`,
`MMsum` and `MM`. Sites with no alternative reads are skipped, because a
VCF record needs an ALT allele.

`file = NULL` returns the object and does not write a file. A file name
is resolved in `vcfDir`, and `.vcf` is added when it is missing. An
absolute `file` is used as given.

When `phred` is `TRUE` and `score` is `ML_Prediction`, an
`ML_Probability` column is the value converted to `QUAL`. A table that
only has `ML_Prediction` is converted from that column. `phred = FALSE`
copies `score` unchanged, including a class label.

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
convertCallsToVcf(asSiteTable(calls), "example", vcfDir = tempdir())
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
