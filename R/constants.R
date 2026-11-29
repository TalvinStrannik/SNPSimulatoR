#' Classifiers trained by \code{trainCallers}
#'
#' @return Character vector of classifier names
#' @examples
#' stopifnot("rpart" %in% SUPPORTED_ML_MODELS)
#' @export
SUPPORTED_ML_MODELS <- c(
    "rpart", "SVM", "log_reg", "rand_forest", "xgboost", "nnet"
)

#' Generators fitted by \code{fitSimulation}
#'
#' @return Character vector of generator names
#' @examples
#' stopifnot("parametric" %in% SUPPORTED_SIM_METHODS)
#' @export
SUPPORTED_SIM_METHODS <- c("parametric", "empirical", "bootstrap")

#' Noise models applied by \code{addNoise}
#'
#' \code{lognormal} is the default. \code{sigma} is the log-scale standard
#' deviation for that model, the standard deviation of the right shoulder
#' for \code{normal_right}, the Poisson mean for \code{poisson}, the
#' standard deviation for \code{gaussian}, and the exponential mean for
#' \code{exponential}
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
#' \code{gamma} is the default. Pass several names to
#' \code{fitSimulation} to let AIC choose among them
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
