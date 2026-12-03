#' Reference-base index coded from 0 for the C++ workers
#'
#' @param reference Character vector of A, C, G, T
#' @return An integer vector
#' @keywords internal
#' @noRd
.refIndex <- function(reference) {
    match(reference, BASES) - 1L
}

#' Extract coverage and the alternative-allele fraction
#'
#' Extract the site coverage and the alternative-allele fraction used for
#' training and calling.
#'
#' @details
#' \code{total} is the sum of the A, C, G and T nucleotide counts.
#' \code{x_sum_norm} is the share of those counts that do not match the
#' reference base. A site with no reads has \code{NA} for the fraction.
#' Computation runs in parallel through RcppParallel.
#' Pass a frequency table or its file path. Build that table from a BAM
#' file with \code{collectBasesPileup}.
#'
#' @param data A frequency table, or a file path to one
#' @return A data.frame with columns \code{x_sum_norm} and \code{total}, in
#'     that order, and one row per input site
#' @examples
#' sites <- data.frame(
#'     position = c("chr1:1", "chr1:2"),
#'     reference = c("A", "C"),
#'     A = c(8L, 1L),
#'     C = c(1L, 9L),
#'     G = c(0L, 0L),
#'     T = c(0L, 0L),
#'     stringsAsFactors = FALSE
#' )
#' extractFeatures(sites)
#' @export
extractFeatures <- function(data) {
    data <- .readPileup(data)
    feat <- extract_features_cpp(
        data$A, data$C, data$G, data$T, .refIndex(data$reference)
    )
    as.data.frame(feat, stringsAsFactors = FALSE)
}

#' Reference count and the three other bases, largest first
#'
#' @param data A validated frequency table
#' @return A numeric matrix with columns x1, x2, x3 and x4
#' @keywords internal
#' @noRd
.extractChannels <- function(data) {
    extract_channels_cpp(
        data$A, data$C, data$G, data$T, .refIndex(data$reference)
    )
}
