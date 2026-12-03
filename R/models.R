#' Save a caller or a training result
#'
#' Save an \code{SNPModel} or an \code{SNPTrainResult} as one RDS file.
#'
#' @details
#' The file stores the native model together with the feature order
#' \code{x_sum_norm}, \code{total} and the decision threshold.
#' Read the file back with \code{loadModel}.
#'
#' @param model An \code{SNPModel} or an \code{SNPTrainResult}
#' @param file File path of the RDS file
#' @return The file path of the written RDS file. The value is invisible, so
#'     assign it or pass it to \code{print} to see the path
#' @examples
#' set.seed(1)
#' sites <- data.frame(
#'     position = paste0("chr1:", 1:60),
#'     reference = "A",
#'     A = c(rep(20L, 20), rep(40L, 40)),
#'     C = c(rep(18L, 20), rep(1L, 40)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' labels <- data.frame(
#'     position = sites$position[1:20],
#'     stringsAsFactors = FALSE
#' )
#' trained <- trainCallers(
#'     sites, labels,
#'     models = "log_reg", tune = FALSE, verbose = FALSE
#' )
#' path <- saveModel(trained$models$log_reg, tempfile(fileext = ".rds"))
#' loadModel(path)
#' @export
saveModel <- function(model, file) {
    if (!inherits(model, "SNPModel") && !inherits(model, "SNPTrainResult")) {
        stop("model must be an SNPModel or an SNPTrainResult")
    }
    if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
        stop("file must be a path")
    }
    saveRDS(model, file)
    invisible(file)
}

#' Load a caller saved by \code{saveModel}
#'
#' Load an \code{SNPModel} or an \code{SNPTrainResult} written by
#' \code{saveModel}.
#'
#' @param file File path of an RDS file written by \code{saveModel}
#' @return The stored \code{SNPModel} or \code{SNPTrainResult}
#' @examples
#' set.seed(1)
#' sites <- data.frame(
#'     position = paste0("chr1:", 1:60),
#'     reference = "A",
#'     A = c(rep(20L, 20), rep(40L, 40)),
#'     C = c(rep(18L, 20), rep(1L, 40)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' labels <- data.frame(
#'     position = sites$position[1:20],
#'     stringsAsFactors = FALSE
#' )
#' trained <- trainCallers(
#'     sites, labels,
#'     models = "log_reg", tune = FALSE, verbose = FALSE
#' )
#' path <- saveModel(trained, tempfile(fileext = ".rds"))
#' loadModel(path)
#' @export
loadModel <- function(file) {
    if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
        stop("Model file not found: ", file)
    }
    model <- readRDS(file)
    if (!inherits(model, "SNPModel") && !inherits(model, "SNPTrainResult")) {
        stop("File does not contain an SNPModel or an SNPTrainResult")
    }
    model
}

#' Write one RDS file per trained caller
#'
#' Write each trained caller to its own RDS file.
#'
#' @details
#' Every caller, including \code{nnet} and \code{xgboost}, is written with
#' \code{saveRDS} as an \code{SNPModel}. The file names are \code{rpart.rds},
#' \code{SVM.rds}, \code{log_reg.rds}, \code{rand_forest.rds},
#' \code{xgboost.rds} and \code{nnet.rds}. Read a file back with
#' \code{loadModel}.
#'
#' @param trained An \code{SNPTrainResult}, one \code{SNPModel}, or a named
#'     list of \code{SNPModel} objects
#' @param dir Directory that receives the files. It is created when missing
#'     Default is the current directory
#' @return The file paths of the RDS files that were written. The value is
#'     invisible, so assign it or pass it to \code{print} to see the paths
#' @examples
#' set.seed(1)
#' sites <- data.frame(
#'     position = paste0("chr1:", 1:60),
#'     reference = "A",
#'     A = c(rep(20L, 20), rep(40L, 40)),
#'     C = c(rep(18L, 20), rep(1L, 40)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' labels <- data.frame(
#'     position = sites$position[1:20],
#'     stringsAsFactors = FALSE
#' )
#' trained <- trainCallers(
#'     sites, labels,
#'     models = "rpart", tune = FALSE, verbose = FALSE
#' )
#' exportModels(trained, dir = tempdir())
#' @export
exportModels <- function(trained, dir = ".") {
    if (inherits(trained, "SNPTrainResult")) {
        models <- trained$models
    } else if (inherits(trained, "SNPModel")) {
        models <- stats::setNames(list(trained), trained$model)
    } else if (is.list(trained)) {
        models <- trained
    } else {
        stop(
            "trained must be an SNPTrainResult, an SNPModel ",
            "or a named list of SNPModel objects"
        )
    }
    if (!dir.exists(dir)) {
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }
    written <- character()
    for (name in names(models)) {
        model <- models[[name]]
        if (is.null(model)) {
            next
        }
        if (!inherits(model, "SNPModel")) {
            stop(name, " is not an SNPModel")
        }
        fileName <- if (nzchar(model$model)) model$model else name
        path <- file.path(dir, paste0(fileName, ".rds"))
        saveRDS(model, path)
        written <- c(written, path)
    }
    if (length(written) == 0L) {
        warning("No caller files were exported")
    }
    invisible(written)
}
