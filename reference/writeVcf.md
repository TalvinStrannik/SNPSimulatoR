# Write scored sites to a VCF file

Write sites that carry an alternative allele to a VCFv4.0 file.

## Usage

``` r
writeVcf(
  calls,
  outputVCF,
  vcfDir = NULL,
  workDir = NULL,
  score = "ML_Prediction",
  phred = FALSE
)
```

## Arguments

- calls:

  A call table from `callSites`, or a file path to one

- outputVCF:

  File name. `.vcf` is added when it is missing

- vcfDir:

  Directory for the file. `NULL` uses `workDir`

- workDir:

  Working directory. `NULL` uses the current directory A relative
  `vcfDir` is resolved inside it

- score:

  Name of the column copied into `QUAL`. Default is `ML_Prediction`

- phred:

  If `TRUE`, convert `score` to a Phred quality. If `FALSE`, copy the
  score as it is. Default is `FALSE`

## Value

The file path of the written VCF file. The value is invisible, so assign
it or pass it to `print` to see the path

## Details

Each site with at least one non-reference read becomes one record.
`QUAL` is the score column, rounded to four digits when it is numeric.
`phred = FALSE`, the default, copies that score, so a classifier
probability stays a probability. `phred = TRUE` writes the Phred quality
of the call, \\-10 \log\_{10}(1 - p)\\. A score of 1, and any score
whose complement is below `1e-10`, is written as 100. `INFO` carries
`DP`, `MMsum` and `MM`. Sites with no alternative reads are skipped,
because a VCF record needs an ALT allele.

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
writeVcf(calls, "example", vcfDir = tempdir())
```
