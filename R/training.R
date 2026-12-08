#' Labels and the two caller features
#'
#' @param data A site table
#' @param target A \code{GRanges} of SNP positions
#' @return A list with feature matrix, labels and the matching rows
#' @keywords internal
#' @noRd
.prepareLabeled <- function(data, target, threads = 1L) {
    threads <- .checkThreads(threads)
    data <- .readPileup(data)
    target <- .readTarget(target)
    features <- .featuresFromTable(data, threads)
    labels <- as.integer(data$position %in% target$position)
    ok <- is.finite(features$x_sum_norm) & is.finite(features$total)
    if (sum(ok) < 4L) {
        stop("Not enough sites with finite coverage and allele fraction")
    }
    list(
        x = features[ok, FEATURE_COLUMNS, drop = FALSE],
        y = labels[ok],
        data = data[ok, , drop = FALSE]
    )
}

#' Matthews correlation coefficient
#'
#' @param y True labels, 0 or 1
#' @param pred Predicted labels, 0 or 1
#' @return A single numeric value
#' @keywords internal
#' @noRd
.mcc <- function(y, pred) {
    y <- as.integer(y)
    pred <- as.integer(pred)
    tp <- sum(y == 1L & pred == 1L)
    tn <- sum(y == 0L & pred == 0L)
    fp <- sum(y == 0L & pred == 1L)
    fn <- sum(y == 1L & pred == 0L)
    denom <- sqrt(
        as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    )
    if (!is.finite(denom) || denom == 0) {
        return(0)
    }
    (as.numeric(tp) * tn - as.numeric(fp) * fn) / denom
}

#' Short parameter grid for one classifier
#'
#' @param model Model name
#' @return A data.frame with one row per candidate
#' @keywords internal
#' @noRd
.modelGrid <- function(model) {
    switch(model,
        rpart = expand.grid(
            cp = c(0.001, 0.01, 0.05),
            maxdepth = c(5L, 10L, 20L),
            minsplit = c(10L, 20L),
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        ),
        SVM = expand.grid(
            cost = c(0.1, 1, 10),
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        ),
        log_reg = data.frame(matrix(ncol = 0, nrow = 1)),
        rand_forest = expand.grid(
            ntree = c(100L, 200L),
            mtry = c(1L, 2L),
            nodesize = c(1L, 5L),
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        ),
        xgboost = expand.grid(
            max_depth = c(2L, 4L),
            eta = c(0.1, 0.3),
            nrounds = c(50L, 100L),
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        ),
        nnet = expand.grid(
            size = c(2L, 4L),
            decay = c(0.01, 0.1),
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        ),
        stop("Unknown model: ", model)
    )
}

#' Default parameters used when tuning is off
#'
#' @param model Model name
#' @return A named list
#' @keywords internal
#' @noRd
.defaultParams <- function(model) {
    switch(model,
        rpart = list(cp = 0.01, maxdepth = 10L, minsplit = 20L),
        SVM = list(cost = 1),
        log_reg = list(),
        rand_forest = list(ntree = 200L, mtry = 1L, nodesize = 1L),
        xgboost = list(max_depth = 3L, eta = 0.1, nrounds = 50L),
        nnet = list(size = 3L, decay = 0.1),
        stop("Unknown model: ", model)
    )
}

#' Collapse parameters for printing
#'
#' @param params A named list
#' @return A character string
#' @keywords internal
#' @noRd
.paramString <- function(params) {
    if (length(params) == 0L) {
        return("")
    }
    paste(names(params), unlist(params), sep = "=", collapse = ", ")
}

#' Factor labels with both classes present
#'
#' @param y Integer labels
#' @return A factor with levels 0 and 1
#' @keywords internal
#' @noRd
.labelFactor <- function(y) {
    factor(y, levels = c(0, 1))
}

#' Fit an rpart classifier
#'
#' @param params Named parameter list
#' @param x Feature data.frame
#' @param y Integer labels
#' @return The fitted rpart object
#' @keywords internal
#' @noRd
.fitRpart <- function(params, x, y) {
    frame <- data.frame(y = .labelFactor(y), x, stringsAsFactors = FALSE)
    rpart::rpart(
        y ~ .,
        data = frame,
        method = "class",
        parms = list(prior = c(0.5, 0.5)),
        control = rpart::rpart.control(
            cp = params$cp,
            maxdepth = params$maxdepth,
            minsplit = params$minsplit
        )
    )
}

.svmScale <- function(x, center = NULL, spread = NULL) {
    x <- as.matrix(x)
    if (is.null(center)) {
        center <- colMeans(x)
        spread <- apply(x, 2L, stats::sd)
        spread[!is.finite(spread) | spread < 1e-8] <- 1
    }
    list(
        x = scale(x, center = center, scale = spread),
        center = center,
        scale = spread
    )
}

# LiblineaR stores the binary decision in the first column
# A positive value favors the class named by that column
.svmPositiveScore <- function(model, scaled) {
    predicted <- stats::predict(model, newx = scaled, decisionValues = TRUE)
    values <- predicted$decisionValues
    score <- as.numeric(values[, 1L])
    if (identical(colnames(values)[[1L]], "0")) {
        score <- -score
    }
    score
}

# In-sample logistic map from the decision value to a probability
# A non-positive slope means the fit did not follow the class-1 score
.svmPlatt <- function(score, response) {
    calibration <- tryCatch(
        .quietly(stats::glm(response ~ score, family = stats::binomial())),
        error = function(e) NULL
    )
    coefs <- if (is.null(calibration)) c(0, 1) else stats::coef(calibration)
    if (length(coefs) != 2L || any(!is.finite(coefs)) || coefs[[2]] <= 0) {
        coefs <- c(0, 1)
    }
    stats::setNames(as.numeric(coefs), c("intercept", "slope"))
}

.fitSvm <- function(params, x, y) {
    scaled <- .svmScale(x)
    model <- LiblineaR::LiblineaR(
        data = scaled$x,
        target = .labelFactor(y),
        type = 2L,
        cost = params$cost,
        verbose = FALSE
    )
    score <- .svmPositiveScore(model, scaled$x)
    list(
        model = model,
        center = scaled$center,
        scale = scaled$scale,
        platt = .svmPlatt(score, as.integer(y == 1))
    )
}

.fitLogReg <- function(x, y) {
    frame <- data.frame(y = y, x, stringsAsFactors = FALSE)
    .quietly(stats::glm(y ~ ., data = frame, family = stats::binomial()))
}

.fitForest <- function(params, x, y) {
    randomForest::randomForest(
        x = x,
        y = .labelFactor(y),
        ntree = params$ntree,
        mtry = params$mtry,
        nodesize = params$nodesize
    )
}

.fitXgb <- function(params, x, y, threads = 1L) {
    weight <- sum(y == 0) / max(sum(y == 1), 1)
    .quietly(xgboost::xgb.train(
        params = list(
            max_depth = params$max_depth,
            eta = params$eta,
            objective = "binary:logistic",
            subsample = 0.8,
            scale_pos_weight = weight,
            nthread = threads
        ),
        data = xgboost::xgb.DMatrix(as.matrix(x), label = y),
        nrounds = params$nrounds,
        verbose = 0
    ))
}

.fitNnet <- function(params, x, y) {
    classWeight <- ifelse(
        y == 1,
        sum(y == 0) / max(sum(y == 1), 1),
        1
    )
    .quietly(nnet::nnet(
        as.matrix(x),
        y,
        size = params$size,
        decay = params$decay,
        maxit = 100,
        trace = FALSE,
        entropy = TRUE,
        weights = classWeight,
        MaxNWts = 10000
    ))
}

#' Dispatch one classifier fit
#'
#' @param model Model name
#' @param params Named parameter list
#' @param x Feature data.frame
#' @param y Integer labels
#' @return The fitted model object
#' @keywords internal
#' @noRd
.fitNative <- function(model, params, x, y, threads = 1L) {
    x <- as.data.frame(x)[, FEATURE_COLUMNS, drop = FALSE]
    if (model == "rpart") {
        return(.fitRpart(params, x, y))
    }
    if (model == "SVM") {
        return(.fitSvm(params, x, y))
    }
    if (model == "log_reg") {
        return(.fitLogReg(x, y))
    }
    if (model == "rand_forest") {
        return(.fitForest(params, x, y))
    }
    if (model == "xgboost") {
        return(.fitXgb(params, x, y, threads))
    }
    if (model == "nnet") {
        return(.fitNnet(params, x, y))
    }
    stop("Unknown model: ", model)
}

#' Probability of the positive class from a probability table
#'
#' @param prob A vector, matrix or data.frame of class probabilities
#' @return A numeric vector
#' @keywords internal
#' @noRd
.positiveProb <- function(prob) {
    if (is.null(dim(prob))) {
        return(as.numeric(prob))
    }
    prob <- as.matrix(prob)
    if ("1" %in% colnames(prob)) {
        return(as.numeric(prob[, "1"]))
    }
    if (ncol(prob) >= 2L) {
        return(as.numeric(prob[, 2L]))
    }
    as.numeric(prob[, 1L])
}

#' Predicted SNP probability
#'
#' @param model Model name
#' @param fit Native fitted object
#' @param x Feature data.frame
#' @return A numeric vector
#' @keywords internal
#' @noRd
.predictNative <- function(model, fit, x) {
    x <- as.data.frame(x)[, FEATURE_COLUMNS, drop = FALSE]
    if (model == "rpart") {
        return(.positiveProb(stats::predict(fit, newdata = x, type = "prob")))
    }
    if (model == "SVM") {
        scaled <- .svmScale(x, center = fit$center, spread = fit$scale)
        score <- .svmPositiveScore(fit$model, scaled$x)
        return(stats::plogis(
            fit$platt[["intercept"]] + fit$platt[["slope"]] * score
        ))
    }
    if (model == "log_reg") {
        return(as.numeric(stats::predict(
            fit,
            newdata = x, type = "response"
        )))
    }
    if (model == "rand_forest") {
        return(.positiveProb(stats::predict(fit, newdata = x, type = "prob")))
    }
    if (model == "xgboost") {
        return(as.numeric(stats::predict(fit, as.matrix(x))))
    }
    if (model == "nnet") {
        return(as.numeric(stats::predict(
            fit,
            newdata = as.matrix(x), type = "raw"
        )))
    }
    stop("Unknown model: ", model)
}

#' Hold out a stratified test set
#'
#' @param y Integer labels
#' @param testFraction Fraction of each class to hold out
#' @return A logical vector, TRUE for test rows
#' @keywords internal
#' @noRd
.stratifiedSplit <- function(y, testFraction) {
    test <- rep(FALSE, length(y))
    for (cls in c(0L, 1L)) {
        idx <- which(y == cls)
        if (length(idx) < 2L) {
            stop("Each class needs at least two sites for a train/test split")
        }
        nTest <- max(1L, as.integer(round(length(idx) * testFraction)))
        if (nTest >= length(idx)) {
            nTest <- length(idx) - 1L
        }
        test[sample(idx, nTest)] <- TRUE
    }
    test
}

#' Assign stratified fold ids
#'
#' @param y Integer labels
#' @param folds Requested number of folds
#' @return A list with integer ids and the number of folds actually used
#' @keywords internal
#' @noRd
.stratifiedFolds <- function(y, folds) {
    if (!is.numeric(folds) || length(folds) != 1L || folds < 2) {
        stop("folds must be at least 2")
    }
    classCounts <- vapply(c(0L, 1L), function(cls) sum(y == cls), integer(1))
    if (any(classCounts < 2L)) {
        stop(
            "Each class needs at least two training sites ",
            "for cross-validation"
        )
    }
    folds <- min(as.integer(folds), min(classCounts))
    foldId <- integer(length(y))
    for (cls in c(0L, 1L)) {
        idx <- which(y == cls)
        foldId[idx] <- sample(rep(seq_len(folds), length.out = length(idx)))
    }
    list(id = foldId, folds = folds)
}

#' Pick grid parameters by cross-validated MCC
#'
#' @param model Model name
#' @param x Training features
#' @param y Training labels
#' @param folds Number of folds
#' @param verbose Print the winning score
#' @return A list with \code{parameters} and \code{mcc}
#' @keywords internal
#' @noRd
.selectParams <- function(model, x, y, folds, verbose, threads = 1L) {
    grid <- .modelGrid(model)
    foldInfo <- .stratifiedFolds(y, folds)
    scores <- rep(NA_real_, nrow(grid))
    for (i in seq_len(nrow(grid))) {
        params <- as.list(grid[i, , drop = FALSE])
        foldScores <- rep(NA_real_, foldInfo$folds)
        for (k in seq_len(foldInfo$folds)) {
            train <- foldInfo$id != k
            hold <- foldInfo$id == k
            if (length(unique(y[train])) < 2L || !any(hold)) {
                next
            }
            fit <- .fitNative(
                model, params, x[train, , drop = FALSE], y[train], threads
            )
            prob <- .predictNative(model, fit, x[hold, , drop = FALSE])
            foldScores[[k]] <- .mcc(y[hold], as.integer(prob >= 0.5))
        }
        scores[[i]] <- mean(foldScores, na.rm = TRUE)
    }
    scores[!is.finite(scores)] <- -Inf
    best <- which.max(scores)
    if (verbose) {
        message(model, " cross-validated MCC ", round(scores[[best]], 3))
    }
    list(
        parameters = as.list(grid[best, , drop = FALSE]),
        mcc = unname(scores[[best]])
    )
}

#' Build the stored classifier object
#'
#' @param model Model name
#' @param fit Native fit
#' @param params Parameter list
#' @return An \code{SNPModel}
#' @keywords internal
#' @noRd
.newSNPModel <- function(model, fit, params) {
    structure(
        list(
            model = model,
            features = FEATURE_COLUMNS,
            threshold = 0.5,
            fit = fit,
            parameters = params
        ),
        class = "SNPModel"
    )
}

#' @export
print.SNPModel <- function(x, ...) {
    cat("SNP caller\n")
    cat("Model: ", x$model, "\n", sep = "")
    cat("Features: ", paste(x$features, collapse = ", "), "\n", sep = "")
    cat("Threshold: ", x$threshold, "\n", sep = "")
    if (length(x$parameters) > 0L) {
        cat("Parameters: ", .paramString(x$parameters), "\n", sep = "")
    }
    invisible(x)
}

#' @export
print.SNPTrainResult <- function(x, ...) {
    cat("Trained SNP callers\n")
    cat("Models: ", paste(names(x$models), collapse = ", "), "\n", sep = "")
    cat("Training sites: ", x$n_train, "\n", sep = "")
    cat("Test sites: ", x$n_test, "\n", sep = "")
    invisible(x)
}

#' Fit the chosen callers on one labelled table
#'
#' @param data A frequency table
#' @param target SNP labels
#' @param models Model names
#' @param tune Whether to search a small parameter grid
#' @param testFraction Held-out fraction
#' @param folds Number of cross-validation folds
#' @param verbose Whether to report each model
#' @return An \code{SNPTrainResult}
#' @keywords internal
#' @noRd
.trainOnSplit <- function(data, target, models, tune, testFraction, folds,
    verbose, threads) {
    prepared <- .prepareLabeled(data, target, threads)
    testRows <- .stratifiedSplit(prepared$y, testFraction)
    xTrain <- prepared$x[!testRows, , drop = FALSE]
    yTrain <- prepared$y[!testRows]
    xTest <- prepared$x[testRows, , drop = FALSE]
    yTest <- prepared$y[testRows]
    fitted <- vector("list", length(models))
    names(fitted) <- models
    cvRows <- vector("list", length(models))
    probabilities <- data.frame(y = yTest)
    for (i in seq_along(models)) {
        model <- models[[i]]
        if (verbose) {
            message("Training ", model)
        }
        if (tune) {
            chosen <- .selectParams(
                model, xTrain, yTrain, folds, verbose, threads
            )
            params <- chosen$parameters
            cvMcc <- chosen$mcc
        } else {
            params <- .defaultParams(model)
            cvMcc <- NA_real_
        }
        fit <- .fitNative(model, params, xTrain, yTrain, threads)
        fitted[[model]] <- .newSNPModel(model, fit, params)
        probabilities[[model]] <- .predictNative(model, fit, xTest)
        cvRows[[i]] <- data.frame(
            model = model,
            tuned = tune,
            mcc = cvMcc,
            parameters = .paramString(params),
            stringsAsFactors = FALSE
        )
    }
    structure(
        list(
            models = fitted,
            test = probabilities,
            cv = do.call(rbind, cvRows),
            n_train = length(yTrain),
            n_test = length(yTest)
        ),
        class = "SNPTrainResult"
    )
}

#' Train SNP callers and keep a stratified test set
#'
#' Train SNP classifiers on coverage and the alternative-allele fraction,
#' and hold out a stratified test set.
#'
#' @details
#' Features are the site coverage \code{total} and the alternative-allele
#' fraction \code{x_sum_norm}. The classifiers are one \code{rpart} tree, an
#' L2-loss linear SVC (\code{LiblineaR} type 2; both features are centered
#' and scaled, and the probability is a logistic calibration of the decision
#' value), logistic regression, \code{randomForest}, \code{xgboost} and a
#' one-hidden-layer \code{nnet}. When \code{tune} is \code{TRUE}, a short
#' grid is compared by stratified cross-validation on the training sites.
#' The selection criterion is the Matthews correlation coefficient.
#' \code{evaluateCallers} scores the sites held out by \code{testFraction}.
#' The cross-validation score is used only to pick parameters.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param target SNP positions as a \code{GRanges}
#' @param models Character vector of model names. Default value is every
#'     supported model
#' @param tune If \code{TRUE}, select parameters on the grid. If \code{FALSE},
#'     use one fixed parameter set
#' @param testFraction Fraction of each class held out for the final metrics
#'     Default value is 0.2
#' @param folds Number of cross-validation folds used while tuning
#'     Default value is 5. It is reduced when a class is smaller than that
#' @param seed Seed for the split and the parameter search. \code{NULL} does
#'     not reset the random number generator. Default value is 1
#' @param verbose If \code{TRUE}, print the model being trained and the
#'     cross-validated Matthews correlation
#' @param threads Workers for feature extraction and for \code{xgboost}.
#'     The other callers stay on one thread. Default value is 1
#' @return An object of class \code{SNPTrainResult}. \code{models} is a named
#'     list of \code{SNPModel} objects. \code{test} holds the held-out labels
#'     and predicted probabilities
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
#' sites <- asSiteTable(sites)
#' labels <- SummarizedExperiment::rowRanges(sites)[1:20]
#' trainCallers(sites, labels, models = "rpart", tune = FALSE, verbose = FALSE)
#' @export
trainCallers <- function(data, target,
    models = SUPPORTED_ML_MODELS,
    tune = TRUE,
    testFraction = 0.2,
    folds = 5L,
    seed = 1,
    verbose = TRUE,
    threads = 1L) {
    models <- unique(models)
    if (length(models) == 0L) {
        stop("Choose at least one model")
    }
    unknown <- setdiff(models, SUPPORTED_ML_MODELS)
    if (length(unknown) > 0L) {
        stop(
            "Unknown models: ", paste(unknown, collapse = ", "),
            ". Available options: ",
            paste(SUPPORTED_ML_MODELS, collapse = ", ")
        )
    }
    if (!is.numeric(testFraction) || length(testFraction) != 1L ||
        testFraction <= 0 || testFraction >= 1) {
        stop("testFraction must be a number strictly between 0 and 1")
    }
    threads <- .checkThreads(threads)
    .withOptionalSeed(seed, {
        .trainOnSplit(
            data, target, models, tune, testFraction, folds, verbose, threads
        )
    })
}
