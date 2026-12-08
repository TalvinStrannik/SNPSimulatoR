#' Run an expression from a seed, then restore the generator
#'
#' @param seed \code{NULL} or a seed
#' @param expr Expression evaluated in the caller
#' @return The value of \code{expr}
#' @keywords internal
#' @noRd
.withOptionalSeed <- function(seed, expr) {
    expr <- substitute(expr)
    parent <- parent.frame()
    if (is.null(seed)) {
        eval(expr, parent)
    } else {
        withr::with_seed(seed, eval(expr, parent))
    }
}

#' Evaluate an expression without its warnings
#'
#' A failed law or a separated classifier already has a result. The warning
#' from the optimiser is not a second signal
#'
#' @param expr Expression to evaluate
#' @return The value of \code{expr}
#' @keywords internal
#' @noRd
.quietly <- function(expr) {
    withCallingHandlers(
        expr,
        warning = function(w) invokeRestart("muffleWarning")
    )
}

#' Add noise to nucleotide counts
#'
#' Add random noise to the A, C, G and T counts of a site table.
#'
#' @details
#' \code{sigma} is the noise parameter. Its meaning depends on the model.
#' Counts are then rounded to non-negative integers.
#'
#' \code{lognormal} is the default. Each positive count is multiplied by
#' \code{exp(sigma * Z)}. \code{Z} is a random number from the standard
#' normal distribution. A count of zero stays zero.
#'
#' \code{normal_right} adds one random number from the right half of a
#' normal distribution. The number is \code{abs(Z) * sigma}, where \code{Z}
#' is a standard normal random number. The count cannot decrease.
#'
#' \code{poisson} adds a random number from the Poisson distribution with
#' mean \code{sigma}.
#'
#' \code{gaussian} adds a random number from the normal distribution with
#' mean 0 and standard deviation \code{sigma}. A negative result is set to 0.
#'
#' \code{exponential} adds a random number from the exponential distribution
#' with mean \code{sigma}.
#'
#' The last four models can turn a zero into a positive count.
#' A \code{sigma} of length 1 is used for every nucleotide column.
#' A \code{sigma} of length 4 gives one value for the A, C, G and T
#' nucleotides, in that order. A \code{sigma} of 0 leaves that column
#' unchanged.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param sigma A numeric vector of length 1 or 4. It sets the non-negative
#'     noise level. Default value is 0.1
#' @param type The noise model. One name from \code{SUPPORTED_NOISE}.
#'     Default value is \code{lognormal}
#' @param seed An optional seed for the random number generator. \code{NULL}
#'     does not reset the generator
#' @return A site table with the same ranges and noisy nucleotide counts
#' @examples
#' sites <- data.frame(
#'     position = c("chr1:1", "chr1:2"),
#'     reference = c("A", "C"),
#'     A = c(10L, 0L),
#'     C = c(0L, 8L),
#'     G = c(0L, 0L),
#'     T = c(0L, 0L),
#'     stringsAsFactors = FALSE
#' )
#' addNoise(asSiteTable(sites), sigma = 0)
#' addNoise(asSiteTable(sites), sigma = 1, type = "poisson", seed = 1)
#' @export
addNoise <- function(data,
    sigma = 0.1,
    type = c(
        "lognormal", "normal_right", "poisson",
        "gaussian", "exponential"
    ),
    seed = NULL) {
    type <- match.arg(type)
    sample <- .sampleName(data)
    data <- .readPileup(data)
    sigma <- .noiseSigma(sigma)
    noisy <- .withOptionalSeed(seed, .drawNoise(data, sigma, type))
    .asSites(noisy, sample = sample)
}

#' Check the per-base noise level
#'
#' @param sigma A numeric vector of length 1 or 4
#' @return Four non-negative noise levels
#' @keywords internal
#' @noRd
.noiseSigma <- function(sigma) {
    if (!is.numeric(sigma) || any(!is.finite(sigma)) || any(sigma < 0)) {
        stop("sigma must contain non-negative finite numbers")
    }
    if (length(sigma) == 1L) {
        sigma <- rep(sigma, 4L)
    }
    if (length(sigma) != 4L) {
        stop("sigma must have length 1 or 4")
    }
    sigma
}

#' Add one noise draw to each base column
#'
#' @param data A frequency table
#' @param sigma Four noise levels
#' @param type Noise model name
#' @return The same table with noisy counts
#' @keywords internal
#' @noRd
.drawNoise <- function(data, sigma, type) {
    n <- nrow(data)
    for (i in seq_along(BASES)) {
        level <- sigma[[i]]
        if (level == 0 || n == 0L) {
            next
        }
        values <- as.numeric(data[[BASES[[i]]]])
        if (type == "lognormal") {
            positive <- values > 0
            if (!any(positive)) {
                next
            }
            draw <- stats::rnorm(sum(positive), mean = 0, sd = level)
            values[positive] <- values[positive] * exp(draw)
        } else if (type == "normal_right") {
            values <- values + abs(stats::rnorm(n, mean = 0, sd = level))
        } else if (type == "poisson") {
            values <- values + stats::rpois(n, lambda = level)
        } else if (type == "gaussian") {
            values <- values + stats::rnorm(n, mean = 0, sd = level)
        } else if (type == "exponential") {
            values <- values + stats::rexp(n, rate = 1 / level)
        }
        values[!is.finite(values)] <- 2147483646
        data[[BASES[[i]]]] <- as.integer(
            pmin(2147483646, pmax(0, round(values)))
        )
    }
    data
}
