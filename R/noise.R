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

#' Add noise to base counts
#'
#' Five models are available, and \code{sigma} means something different in
#' each of them. \code{lognormal}, the default, multiplies each positive
#' count by \code{exp(sigma * Z)} with \code{Z} standard normal, then rounds
#' Zeros stay zero. \code{normal_right} adds a draw from the right shoulder
#' of a normal distribution, \code{abs(Z) * sigma}. \code{poisson} adds a
#' Poisson draw with mean \code{sigma}. \code{gaussian} adds \code{sigma * Z}
#' and clamps the result at zero. \code{exponential} adds an exponential
#' draw with mean \code{sigma}. The last four models can turn a zero into a
#' positive count. \code{sigma} may be one shared value or one value for
#' A, C, G and T. A zero \code{sigma} leaves that column unchanged
#'
#' @param data A frequency table, or a path to one
#' @param sigma A non-negative noise level of length 1 or 4. Default is 0.1
#' @param type One of \code{SUPPORTED_NOISE}. Default is \code{lognormal}
#' @param seed Optional seed. \code{NULL} leaves the random generator as it is
#' @return The frequency table with noisy base counts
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
#' addNoise(sites, sigma = 0)
#' addNoise(sites, sigma = 1, type = "poisson", seed = 1)
#' @export
addNoise <- function(data,
    sigma = 0.1,
    type = c(
        "lognormal", "normal_right", "poisson",
        "gaussian", "exponential"
    ),
    seed = NULL) {
    type <- match.arg(type)
    data <- .readPileup(data)
    if (!is.numeric(sigma) || any(!is.finite(sigma)) || any(sigma < 0)) {
        stop("sigma must contain non-negative finite numbers")
    }
    if (length(sigma) == 1L) {
        sigma <- rep(sigma, 4L)
    }
    if (length(sigma) != 4L) {
        stop("sigma must have length 1 or 4")
    }
    .withOptionalSeed(seed, {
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
    })
}
