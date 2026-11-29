utils::globalVariables(c("fpr", "tpr", "model"))

#' Counts of true and false calls
#'
#' @param y True labels
#' @param pred Predicted labels
#' @return A list with tp, tn, fp and fn
#' @keywords internal
#' @noRd
.confusion <- function(y, pred) {
    y <- as.integer(y)
    pred <- as.integer(pred)
    list(
        tp = sum(y == 1L & pred == 1L),
        tn = sum(y == 0L & pred == 0L),
        fp = sum(y == 0L & pred == 1L),
        fn = sum(y == 1L & pred == 0L)
    )
}

#' One row of accuracy metrics
#'
#' @param model Model name
#' @param y True labels
#' @param pred Predicted labels
#' @param metrics Character vector of metric names
#' @return A one-row data.frame
#' @keywords internal
#' @noRd
.metricRow <- function(model, y, pred, metrics) {
    counts <- .confusion(y, pred)
    total <- counts$tp + counts$tn + counts$fp + counts$fn
    accuracy <- (counts$tp + counts$tn) / max(total, 1)
    precision <- if (counts$tp + counts$fp == 0) {
        0
    } else {
        counts$tp / (counts$tp + counts$fp)
    }
    recall <- if (counts$tp + counts$fn == 0) {
        0
    } else {
        counts$tp / (counts$tp + counts$fn)
    }
    f1 <- if (precision + recall == 0) {
        0
    } else {
        2 * precision * recall / (precision + recall)
    }
    values <- c(
        Accuracy = accuracy,
        Precision = precision,
        Recall = recall,
        F1 = f1,
        MCC = .mcc(y, pred)
    )
    row <- data.frame(model = model, stringsAsFactors = FALSE)
    for (metric in metrics) {
        row[[metric]] <- unname(values[[metric]])
    }
    row
}

#' Accuracy on the held-out test set
#'
#' Metrics are computed once, from the probabilities stored by
#' \code{trainCallers}. They are not the cross-validation scores used to
#' pick parameters
#'
#' @param trained An \code{SNPTrainResult} from \code{trainCallers}
#' @param metrics Character vector. Any of \code{Accuracy}, \code{Precision},
#'     \code{Recall}, \code{F1} and \code{MCC}. Default is all of them
#' @return A data.frame with one row per model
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
#' evaluateCallers(trained)
#' @export
evaluateCallers <- function(trained, metrics = SUPPORTED_ACCURACY_METRICS) {
    if (!inherits(trained, "SNPTrainResult")) {
        stop("trained must be an SNPTrainResult from trainCallers")
    }
    unknown <- setdiff(metrics, SUPPORTED_ACCURACY_METRICS)
    if (length(unknown) > 0L) {
        stop(
            "Unknown metrics: ", paste(unknown, collapse = ", "),
            ". Available options: ",
            paste(SUPPORTED_ACCURACY_METRICS, collapse = ", ")
        )
    }
    if (length(metrics) == 0L) {
        stop("Choose at least one metric")
    }
    y <- trained$test$y
    rows <- lapply(trained$models, function(model) {
        prob <- trained$test[[model$model]]
        pred <- as.integer(prob >= model$threshold)
        .metricRow(model$model, y, pred, metrics)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

#' ROC curves for the held-out test set
#'
#' @param trained An \code{SNPTrainResult} from \code{trainCallers}
#' @return A ggplot object. Each model is one curve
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
#' plotRoc(trained)
#' @export
plotRoc <- function(trained) {
    if (!inherits(trained, "SNPTrainResult")) {
        stop("trained must be an SNPTrainResult from trainCallers")
    }
    curves <- lapply(names(trained$models), function(model) {
        prob <- trained$test[[model]]
        y <- trained$test$y
        if (length(unique(y)) < 2L || length(unique(prob)) < 2L) {
            return(NULL)
        }
        roc <- tryCatch(
            pROC::roc(
                response = y,
                predictor = prob,
                levels = c(0, 1),
                direction = "<",
                quiet = TRUE
            ),
            error = function(e) NULL
        )
        if (is.null(roc)) {
            return(NULL)
        }
        data.frame(
            model = model,
            fpr = 1 - roc$specificities,
            tpr = roc$sensitivities,
            stringsAsFactors = FALSE
        )
    })
    curves <- do.call(rbind, curves)
    if (is.null(curves) || nrow(curves) == 0L) {
        stop(
            "ROC curves need both classes and non-constant scores ",
            "on the test set"
        )
    }
    ggplot2::ggplot(curves, ggplot2::aes(x = fpr, y = tpr, colour = model)) +
        ggplot2::geom_line() +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
        ggplot2::theme_bw() +
        ggplot2::labs(
            x = "False positive rate",
            y = "True positive rate",
            colour = NULL
        )
}

#' Histogram of predicted SNP probabilities
#'
#' These scores are classifier probabilities, not hypothesis-test p-values
#'
#' @param trained An \code{SNPTrainResult} from \code{trainCallers}
#' @param model Name of one model stored in \code{trained}
#' @return A ggplot object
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
#' plotScores(trained, "log_reg")
#' @export
plotScores <- function(trained, model) {
    if (!inherits(trained, "SNPTrainResult")) {
        stop("trained must be an SNPTrainResult from trainCallers")
    }
    if (length(model) != 1L || !model %in% names(trained$models)) {
        stop(
            "model must be one of: ",
            paste(names(trained$models), collapse = ", ")
        )
    }
    scores <- data.frame(
        probability = trained$test[[model]],
        class = factor(
            trained$test$y,
            levels = c(0, 1),
            labels = c("non-SNP", "SNP")
        ),
        stringsAsFactors = FALSE
    )
    ggplot2::ggplot(scores, ggplot2::aes(x = probability, fill = class)) +
        ggplot2::geom_histogram(
            position = "identity", alpha = 0.55, bins = 30
        ) +
        ggplot2::theme_bw() +
        ggplot2::labs(
            x = "Predicted SNP probability",
            y = "Sites",
            fill = NULL
        )
}
