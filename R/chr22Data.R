#' Chromosome 22 site table
#'
#' Provide the NA12878 GRCh37 chromosome 22 window used in the vignette.
#'
#' @details
#' The table keeps 20,000 sites with total coverage of at least 10, from
#' \code{chr22:20454899} onward. The single sample is \code{NA12878}.
#' Load it with \code{data(chr22Pileup)} and pass it to
#' \code{summarisePileup}, \code{fitSimulation} or \code{callSites}.
#' SNP positions for this window are \code{\link{chr22Snps}}.
#'
#' @name chr22Pileup
#' @docType data
#' @keywords datasets
#' @usage data(chr22Pileup)
#' @format A one-sample \code{RangedSummarizedExperiment}. Assays are
#'     \code{A}, \code{C}, \code{G} and \code{T}. \code{rowData$reference}
#'     is the reference base
#' @source NA12878 GRCh37 chromosome 22 pile-up
"chr22Pileup"

#' SNP positions on the chromosome 22 window
#'
#' Provide HG001 expert SNP positions that fall in \code{\link{chr22Pileup}}.
#'
#' @details
#' These are positions, not counts. Sites with no alternative read are still
#' present. \code{dropUnsupportedSnps} removes those labels.
#'
#' @name chr22Snps
#' @docType data
#' @keywords datasets
#' @usage data(chr22Snps)
#' @format A \code{GRanges} of width 1 on \code{chr22}
#' @source HG001 expert SNV catalogue on GRCh37, restricted to the chromosome
#'     22 window
"chr22Snps"

#' Extra labelled SNP sites on chromosome 22
#'
#' Provide 2,000 NA12878 chromosome 22 SNP sites outside
#' \code{\link{chr22Pileup}}.
#'
#' @details
#' Every site has at least one non-reference read, and none of the positions
#' fall inside \code{chr22Pileup}. The sample name is \code{NA12878}, so the
#' table can be row-bound to that window. The ranges are the SNP positions.
#'
#' @name chr22SnpSample
#' @docType data
#' @keywords datasets
#' @usage data(chr22SnpSample)
#' @format A one-sample \code{RangedSummarizedExperiment} with 2,000 rows.
#'     Assays are \code{A}, \code{C}, \code{G} and \code{T}
#' @source NA12878 GRCh37 chromosome 22 pile-up and the HG001 expert SNV
#'     catalogue
"chr22SnpSample"
