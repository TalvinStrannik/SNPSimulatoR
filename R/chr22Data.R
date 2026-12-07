#' Chromosome 22 site table
#'
#' Provide the NA12878 GRCh37 chromosome 22 window used in the vignette.
#'
#' @details
#' The table keeps 20,000 sites with total coverage of at least 10, from
#' \code{chr22:20454899} to \code{chr22:20634806}. Counts come from the
#' public 10x Genomics NA12878 phased BAM on GRCh37, with base quality 20
#' and mapping quality 20. The single sample is \code{NA12878}.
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
#' @source Public 10x Genomics NA12878 phased BAM,
#'     NA12878_phased_possorted_bam.bam, GRCh37 chromosome 22
"chr22Pileup"

#' SNP positions on the chromosome 22 window
#'
#' Provide the four HG001 GRCh37 v4.2.1 benchmark SNVs that fall in
#' \code{\link{chr22Pileup}}.
#'
#' @details
#' These are positions, not counts. One of the four has no non-reference
#' read. \code{dropUnsupportedSnps} removes that label.
#'
#' @name chr22Snps
#' @docType data
#' @keywords datasets
#' @usage data(chr22Snps)
#' @format A \code{GRanges} of width 1 on \code{chr22}
#' @source HG001 GRCh37 v4.2.1 benchmark, restricted to the chromosome 22
#'     window
"chr22Snps"

#' Extra labelled SNP sites on chromosome 22
#'
#' Provide 4,000 NA12878 chromosome 22 SNP sites outside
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
#' @format A one-sample \code{RangedSummarizedExperiment} with 4,000 rows.
#'     Assays are \code{A}, \code{C}, \code{G} and \code{T}
#' @source Public 10x Genomics NA12878 phased BAM and the HG001 GRCh37
#'     v4.2.1 benchmark
"chr22SnpSample"
