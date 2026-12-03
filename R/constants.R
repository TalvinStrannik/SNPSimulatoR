#' Classifiers available to \code{trainCallers}
#'
#' Give the classifier names accepted by the \code{models} argument of
#' \code{trainCallers}.
#'
#' @return Character vector of classifier names
#' @examples
#' stopifnot("rpart" %in% SUPPORTED_ML_MODELS)
#' @export
SUPPORTED_ML_MODELS <- c(
    "rpart", "SVM", "log_reg", "rand_forest", "xgboost", "nnet"
)

#' Generators available to \code{fitSimulation}
#'
#' Give the generator names accepted by the \code{method} argument of
#' \code{fitSimulation}.
#'
#' @return Character vector of generator names
#' @examples
#' stopifnot("parametric" %in% SUPPORTED_SIM_METHODS)
#' @export
SUPPORTED_SIM_METHODS <- c("parametric", "empirical", "bootstrap")

#' Noise models available to \code{addNoise}
#'
#' Give the noise-model names accepted by \code{addNoise} and
#' \code{plotNoise}.
#'
#' @details
#' \code{sigma} is the noise parameter. For \code{lognormal} it is the
#' standard deviation of the normal distribution on the log scale.
#' For \code{normal_right} it is the standard deviation of the right half of
#' a normal distribution. For \code{poisson} it is the Poisson mean. For
#' \code{gaussian} it is the normal standard deviation. For
#' \code{exponential} it is the exponential mean. \code{lognormal} is the
#' default.
#'
#' @return Character vector of noise-model names
#' @examples
#' stopifnot("lognormal" %in% SUPPORTED_NOISE)
#' @export
SUPPORTED_NOISE <- c(
    "lognormal", "normal_right", "poisson", "gaussian", "exponential"
)

#' Positive-count laws available to the parametric generator
#'
#' Give the positive-count law names accepted by the parametric generator.
#'
#' @details
#' \code{gamma} is the default of \code{fitSimulation}. Pass several names,
#' or \code{"all"}, to let the Akaike information criterion choose among
#' them. \code{compareLaws} and \code{plotLawFit} accept the same names.
#'
#' @return Character vector of positive-count law names
#' @examples
#' stopifnot("gamma" %in% SUPPORTED_SIM_LAWS)
#' @export
SUPPORTED_SIM_LAWS <- c(
    "gamma", "weibull", "normal", "lognormal",
    "exponential", "poisson", "nbinom"
)

#' Metrics reported by \code{evaluateCallers}
#'
#' Give the metric names accepted by the \code{metrics} argument of
#' \code{evaluateCallers}.
#'
#' @return Character vector of metric names
#' @examples
#' stopifnot("MCC" %in% SUPPORTED_ACCURACY_METRICS)
#' @export
SUPPORTED_ACCURACY_METRICS <- c(
    "Accuracy", "Precision", "Recall", "F1", "MCC"
)

PILEUP_COLUMNS <- c("position", "reference", "A", "C", "G", "T")

FEATURE_COLUMNS <- c("x_sum_norm", "total")

BASES <- c("A", "C", "G", "T")
