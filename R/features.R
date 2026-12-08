#' Reference-base index coded from 0 for the C++ workers
#'
#' @param reference Character vector of A, C, G, T
#' @return An integer vector
#' @keywords internal
#' @noRd
.refIndex <- function(reference) {
    match(reference, BASES) - 1L
}

#' Keep a worker count inside the range parallelFor accepts
#'
#' @param threads Requested workers
#' @return An integer of at least 1
#' @keywords internal
#' @noRd
.checkThreads <- function(threads) {
    if (length(threads) != 1L || is.na(threads) || !is.numeric(threads) ||
        threads < 1) {
        stop("threads must be one positive number")
    }
    as.integer(threads)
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
#' Pass a site table from \code{asSiteTable}, \code{collectBasesPileup},
#' \code{simulateSites} or \code{callSites}. Build that table from a BAM
#' file with \code{collectBasesPileup}.
#' \code{threads} is the number of RcppParallel workers. The default is 1,
#' which keeps examples and the build system on a single core.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param threads Workers for the count. Default value is 1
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
#' extractFeatures(asSiteTable(sites))
#' @export
extractFeatures <- function(data, threads = 1L) {
    threads <- .checkThreads(threads)
    .featuresFromTable(.readPileup(data), threads)
}

#' Coverage and allele fraction for a validated count table
#'
#' @param data A validated count table
#' @param threads Worker count already checked by the caller
#' @return A data.frame with \code{x_sum_norm} and \code{total}
#' @keywords internal
#' @noRd
.featuresFromTable <- function(data, threads) {
    feat <- extract_features_cpp(
        data$A, data$C, data$G, data$T, .refIndex(data$reference), threads
    )
    as.data.frame(feat, stringsAsFactors = FALSE)
}

#' Reference count and the three other bases, largest first
#'
#' @param data A validated frequency table
#' @return A numeric matrix with columns x1, x2, x3 and x4
#' @keywords internal
#' @noRd
.extractChannels <- function(data, threads = 1L) {
    threads <- .checkThreads(threads)
    extract_channels_cpp(
        data$A, data$C, data$G, data$T, .refIndex(data$reference), threads
    )
}
