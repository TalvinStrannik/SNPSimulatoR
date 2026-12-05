#' Force a correlation matrix to be positive definite
#'
#' @param corMatrix A 4 by 4 correlation matrix
#' @return A repaired correlation matrix
#' @keywords internal
#' @noRd
.repairCorrelation <- function(corMatrix) {
    corMatrix <- as.matrix(corMatrix)
    corMatrix[!is.finite(corMatrix)] <- 0
    diag(corMatrix) <- 1
    corMatrix <- (corMatrix + t(corMatrix)) / 2
    ev <- eigen(corMatrix, symmetric = TRUE)
    vals <- pmax(ev$values, 1e-8)
    repaired <- ev$vectors %*% (vals * t(ev$vectors))
    scale <- sqrt(diag(repaired))
    repaired <- repaired / (scale %o% scale)
    diag(repaired) <- 1
    (repaired + t(repaired)) / 2
}

#' Upper Cholesky factor of a repaired correlation matrix
#'
#' @param corMatrix A 4 by 4 correlation matrix
#' @return The upper triangular factor from \code{chol}
#' @keywords internal
#' @noRd
.cholesky <- function(corMatrix) {
    repaired <- .repairCorrelation(corMatrix)
    factor <- tryCatch(chol(repaired), error = function(e) NULL)
    if (is.null(factor)) {
        diag(repaired) <- diag(repaired) + 1e-5
        repaired <- .repairCorrelation(repaired)
        factor <- chol(repaired)
    }
    factor
}

#' Normal scores correlation of four count channels
#'
#' @param channels A numeric matrix with four columns
#' @return A 4 by 4 correlation matrix
#' @keywords internal
#' @noRd
.gaussianCopulaCor <- function(channels) {
    n <- nrow(channels)
    active <- rep(TRUE, 4L)
    scores <- matrix(0, n, 4L)
    for (j in seq_len(4L)) {
        column <- channels[, j]
        if (length(unique(column)) < 2L) {
            active[[j]] <- FALSE
            next
        }
        scores[, j] <- stats::qnorm(
            (rank(column, ties.method = "average") - 0.5) / n
        )
    }
    corMatrix <- diag(4)
    if (sum(active) >= 2L) {
        corMatrix[active, active] <- stats::cor(
            scores[, active, drop = FALSE]
        )
    }
    .repairCorrelation(corMatrix)
}

#' Gamma parameters from the mean and variance
#'
#' @param positive Positive counts
#' @return A margin list for a gamma law
#' @keywords internal
#' @noRd
.gammaMoments <- function(positive) {
    centre <- mean(positive)
    variance <- stats::var(positive)
    if (!is.finite(variance) || variance < 1e-8) {
        variance <- max(centre, 1)
    }
    shape <- centre^2 / variance
    rate <- centre / variance
    if (!is.finite(shape) || shape <= 0 || !is.finite(rate) || rate <= 0) {
        shape <- 1
        rate <- 1 / max(centre, 1)
    }
    logLik <- sum(stats::dgamma(
        positive,
        shape = shape, rate = rate, log = TRUE
    ))
    list(family = "gamma", p1 = shape, p2 = rate, aic = -2 * logLik + 4)
}

#' Fit a gamma law to positive counts
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryGamma <- function(positive) {
    fit <- tryCatch(
        .quietly(MASS::fitdistr(positive, "gamma")),
        error = function(e) NULL
    )
    if (is.null(fit) || any(!is.finite(fit$estimate)) ||
            any(fit$estimate <= 0)) {
        return(NULL)
    }
    list(
        family = "gamma",
        p1 = unname(fit$estimate[["shape"]]),
        p2 = unname(fit$estimate[["rate"]]),
        aic = stats::AIC(fit)
    )
}

#' Fit a Weibull law to positive counts
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryWeibull <- function(positive) {
    fit <- tryCatch(
        .quietly(MASS::fitdistr(positive, "weibull")),
        error = function(e) NULL
    )
    if (is.null(fit) || any(!is.finite(fit$estimate)) ||
            any(fit$estimate <= 0)) {
        return(NULL)
    }
    list(
        family = "weibull",
        p1 = unname(fit$estimate[["shape"]]),
        p2 = unname(fit$estimate[["scale"]]),
        aic = stats::AIC(fit)
    )
}

#' Fit a normal law truncated at zero
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryTruncNorm <- function(positive) {
    startSd <- stats::sd(positive)
    if (!is.finite(startSd) || startSd <= 0) {
        startSd <- 1
    }
    nll <- function(par) {
        mean <- par[[1L]]
        sigma <- par[[2L]]
        logSurv <- stats::pnorm(
            0, mean, sigma,
            lower.tail = FALSE, log.p = TRUE
        )
        -sum(stats::dnorm(positive, mean, sigma, log = TRUE) - logSurv)
    }
    opt <- tryCatch(
        .quietly(stats::optim(
            c(mean(positive), startSd),
            nll,
            method = "L-BFGS-B",
            lower = c(-1e6, 1e-3),
            upper = c(1e6, 1e6)
        )),
        error = function(e) NULL
    )
    if (is.null(opt) || opt$convergence != 0 || !is.finite(opt$value)) {
        return(NULL)
    }
    list(
        family = "normal",
        p1 = opt$par[[1L]],
        p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Fit a log-normal law to positive counts
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryLognormal <- function(positive) {
    fit <- tryCatch(
        .quietly(MASS::fitdistr(positive, "lognormal")),
        error = function(e) NULL
    )
    if (is.null(fit) || any(!is.finite(fit$estimate)) ||
        fit$estimate[["sdlog"]] <= 0) {
        return(NULL)
    }
    list(
        family = "lognormal",
        p1 = unname(fit$estimate[["meanlog"]]),
        p2 = unname(fit$estimate[["sdlog"]]),
        aic = stats::AIC(fit)
    )
}

#' Fit an exponential law to positive counts
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryExponential <- function(positive) {
    fit <- tryCatch(
        .quietly(MASS::fitdistr(positive, "exponential")),
        error = function(e) NULL
    )
    if (is.null(fit) || !is.finite(fit$estimate) || fit$estimate <= 0) {
        return(NULL)
    }
    list(
        family = "exponential",
        p1 = unname(fit$estimate[["rate"]]),
        p2 = 0,
        aic = stats::AIC(fit)
    )
}

#' Fit a zero-truncated Poisson law to positive counts
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryPoisson <- function(positive) {
    positive <- as.integer(round(positive))
    if (any(positive < 1L)) {
        return(NULL)
    }
    centre <- mean(positive)
    root <- tryCatch(
        stats::uniroot(
            function(lambda) lambda / (1 - exp(-lambda)) - centre,
            lower = 1e-6,
            upper = max(centre, 1),
            tol = 1e-8
        ),
        error = function(e) NULL
    )
    if (is.null(root)) {
        return(NULL)
    }
    lambda <- root$root
    f0 <- exp(-lambda)
    logLik <- sum(stats::dpois(positive, lambda, log = TRUE) - log(1 - f0))
    if (!is.finite(logLik)) {
        return(NULL)
    }
    list(family = "poisson", p1 = lambda, p2 = 0, aic = -2 * logLik + 2)
}

#' Negative log-likelihood of a zero-truncated negative binomial
#'
#' @param par Size and probability
#' @param positive Positive counts
#' @return The negative log-likelihood, or a large penalty
#' @keywords internal
#' @noRd
.nbinomNll <- function(par, positive) {
    size <- par[[1L]]
    prob <- par[[2L]]
    f0 <- exp(size * log(prob))
    if (!is.finite(f0) || f0 >= 1) {
        return(1e12)
    }
    logLik <- sum(
        stats::dnbinom(positive, size = size, prob = prob, log = TRUE) -
            log(1 - f0)
    )
    if (!is.finite(logLik)) {
        return(1e12)
    }
    -logLik
}

#' Fit a zero-truncated negative binomial law to positive counts
#'
#' @param positive Positive counts
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryNbinom <- function(positive) {
    positive <- as.integer(round(positive))
    if (any(positive < 1L)) {
        return(NULL)
    }
    centre <- mean(positive)
    variance <- stats::var(positive)
    if (!is.finite(variance) || variance <= centre) {
        variance <- centre + centre^2
    }
    size0 <- centre^2 / (variance - centre)
    if (!is.finite(size0) || size0 <= 0) {
        size0 <- 1
    }
    prob0 <- min(max(size0 / (size0 + centre), 0.05), 0.95)
    opt <- tryCatch(
        .quietly(stats::optim(
            c(size0, prob0),
            function(par) .nbinomNll(par, positive),
            method = "L-BFGS-B",
            lower = c(1e-3, 1e-4),
            upper = c(1e5, 1 - 1e-4)
        )),
        error = function(e) NULL
    )
    if (is.null(opt) || opt$convergence != 0 || !is.finite(opt$value) ||
        opt$value >= 1e11) {
        return(NULL)
    }
    list(
        family = "nbinom",
        p1 = opt$par[[1L]],
        p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Resolve the laws the parametric generator is allowed to use
#'
#' @param laws A character vector, or \code{"all"}
#' @return The laws in the requested order
#' @keywords internal
#' @noRd
.matchLaws <- function(laws) {
    if (!is.character(laws) || length(laws) == 0L || any(!nzchar(laws))) {
        stop(
            "laws must name one or more of: ",
            paste(SUPPORTED_SIM_LAWS, collapse = ", ")
        )
    }
    if (length(laws) == 1L && laws == "all") {
        return(SUPPORTED_SIM_LAWS)
    }
    unknown <- setdiff(laws, SUPPORTED_SIM_LAWS)
    if (length(unknown) > 0L) {
        stop(
            "Unknown law: ", paste(unknown, collapse = ", "),
            ". Choose from: ", paste(SUPPORTED_SIM_LAWS, collapse = ", ")
        )
    }
    unique(laws)
}

#' Keep the best bounded optim result
#'
#' @param starts List of numeric start vectors
#' @param nll Objective
#' @param lo Lower bounds
#' @param hi Upper bounds
#' @return The optim list, or NULL
#' @keywords internal
#' @noRd
.bestOptim <- function(starts, nll, lo, hi) {
    best <- NULL
    for (start in starts) {
        opt <- tryCatch(
            .quietly(stats::optim(
                start, nll,
                method = "L-BFGS-B", lower = lo, upper = hi
            )),
            error = function(e) NULL
        )
        if (is.null(opt) || !is.finite(opt$value) || opt$value >= 1e11) {
            next
        }
        if (is.null(best) || opt$value < best$value) {
            best <- opt
        }
    }
    best
}

#' Left-truncated gamma likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncGamma <- function(positive, lower, centre) {
    cut <- lower - 0.5
    nll <- function(par) {
        logS <- stats::pgamma(
            cut, par[[1L]], par[[2L]],
            lower.tail = FALSE, log.p = TRUE
        )
        ll <- sum(stats::dgamma(
            positive, par[[1L]], par[[2L]],
            log = TRUE
        ) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    rate0 <- 1 / centre
    opt <- .bestOptim(
        list(c(0.3, rate0), c(0.8, rate0), c(2, rate0), c(4, 0.2)),
        nll, c(1e-3, 1e-6), c(80, 50)
    )
    if (is.null(opt)) {
        return(NULL)
    }
    list(
        family = "gamma", p1 = opt$par[[1L]], p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Left-truncated Weibull likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncWeibull <- function(positive, lower, centre) {
    cut <- lower - 0.5
    nll <- function(par) {
        logS <- stats::pweibull(
            cut, par[[1L]], par[[2L]],
            lower.tail = FALSE, log.p = TRUE
        )
        ll <- sum(stats::dweibull(
            positive, par[[1L]], par[[2L]],
            log = TRUE
        ) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    opt <- .bestOptim(
        list(c(0.8, centre), c(1.2, centre), c(2, centre)),
        nll, c(0.05, 0.1), c(30, 1e4)
    )
    if (is.null(opt)) {
        return(NULL)
    }
    list(
        family = "weibull", p1 = opt$par[[1L]], p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Left-truncated normal likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncNormal <- function(positive, lower, centre) {
    cut <- lower - 0.5
    nll <- function(par) {
        logS <- stats::pnorm(
            cut, par[[1L]], par[[2L]],
            lower.tail = FALSE, log.p = TRUE
        )
        ll <- sum(stats::dnorm(
            positive, par[[1L]], par[[2L]],
            log = TRUE
        ) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    opt <- .bestOptim(
        list(c(centre, stats::sd(positive)), c(lower, stats::sd(positive))),
        nll, c(-1e6, 1e-3), c(1e6, 1e6)
    )
    if (is.null(opt)) {
        return(NULL)
    }
    list(
        family = "normal", p1 = opt$par[[1L]], p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Left-truncated log-normal likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncLognormal <- function(positive, lower, centre) {
    cut <- lower - 0.5
    nll <- function(par) {
        logS <- stats::plnorm(
            cut, par[[1L]], par[[2L]],
            lower.tail = FALSE, log.p = TRUE
        )
        ll <- sum(stats::dlnorm(
            positive, par[[1L]], par[[2L]],
            log = TRUE
        ) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    opt <- .bestOptim(
        list(c(log(centre), 0.4), c(log(centre), 0.8), c(log(lower), 0.5)),
        nll, c(-2, 0.05), c(10, 3)
    )
    if (is.null(opt)) {
        return(NULL)
    }
    list(
        family = "lognormal", p1 = opt$par[[1L]], p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Left-truncated exponential likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncExponential <- function(positive, lower, centre) {
    cut <- lower - 0.5
    nll <- function(rate) {
        logS <- stats::pexp(cut, rate, lower.tail = FALSE, log.p = TRUE)
        ll <- sum(stats::dexp(positive, rate, log = TRUE) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    opt <- tryCatch(
        .quietly(stats::optimize(
            nll, c(1e-4, max(1 / centre, 1e-3) * 20)
        )),
        error = function(e) NULL
    )
    if (is.null(opt) || !is.finite(opt$objective) || opt$objective >= 1e11) {
        return(NULL)
    }
    list(
        family = "exponential", p1 = opt$minimum, p2 = 0,
        aic = 2 * opt$objective + 2
    )
}

#' Left-truncated Poisson likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncPoisson <- function(positive, lower, centre) {
    counts <- as.integer(round(positive))
    nll <- function(lambda) {
        logS <- stats::ppois(
            lower - 1, lambda,
            lower.tail = FALSE, log.p = TRUE
        )
        ll <- sum(stats::dpois(counts, lambda, log = TRUE) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    opt <- tryCatch(
        .quietly(stats::optimize(
            nll, c(1e-4, max(centre * 4, lower))
        )),
        error = function(e) NULL
    )
    if (is.null(opt) || !is.finite(opt$objective) || opt$objective >= 1e11) {
        return(NULL)
    }
    list(
        family = "poisson", p1 = opt$minimum, p2 = 0,
        aic = 2 * opt$objective + 2
    )
}

#' Left-truncated negative binomial likelihood
#'
#' @param positive Counts at or above the floor
#' @param lower Coverage floor
#' @param centre Mean of those counts
#' @return A margin list, or NULL
#' @keywords internal
#' @noRd
.truncNbinom <- function(positive, lower, centre) {
    counts <- as.integer(round(positive))
    variance <- stats::var(counts)
    if (!is.finite(variance) || variance <= centre) {
        variance <- centre + centre^2
    }
    size0 <- centre^2 / (variance - centre)
    prob0 <- min(max(size0 / (size0 + centre), 0.05), 0.95)
    nll <- function(par) {
        logS <- stats::pnbinom(
            lower - 1,
            size = par[[1L]], prob = par[[2L]],
            lower.tail = FALSE, log.p = TRUE
        )
        ll <- sum(stats::dnbinom(
            counts,
            size = par[[1L]], prob = par[[2L]], log = TRUE
        ) - logS)
        if (!is.finite(ll)) 1e12 else -ll
    }
    opt <- .bestOptim(
        list(c(max(size0, 0.2), prob0), c(1, 0.2), c(5, 0.5)),
        nll, c(1e-3, 1e-4), c(1e5, 1 - 1e-4)
    )
    if (is.null(opt)) {
        return(NULL)
    }
    list(
        family = "nbinom", p1 = opt$par[[1L]], p2 = opt$par[[2L]],
        aic = 2 * opt$value + 4
    )
}

#' Fit one positive law left-truncated at a coverage floor
#'
#' @param positive Counts at or above \code{lower}
#' @param family One name from \code{SUPPORTED_SIM_LAWS}
#' @param lower Smallest count the law may return
#' @return A margin list, or NULL when the fit fails
#' @keywords internal
#' @noRd
.tryTruncated <- function(positive, family, lower) {
    positive <- as.numeric(positive)
    centre <- mean(positive)
    if (!is.finite(centre) || centre <= 0) {
        return(NULL)
    }
    switch(family,
        gamma = .truncGamma(positive, lower, centre),
        weibull = .truncWeibull(positive, lower, centre),
        normal = .truncNormal(positive, lower, centre),
        lognormal = .truncLognormal(positive, lower, centre),
        exponential = .truncExponential(positive, lower, centre),
        poisson = .truncPoisson(positive, lower, centre),
        nbinom = .truncNbinom(positive, lower, centre),
        NULL
    )
}

#' Fit every requested positive law, including the ones that fail
#'
#' @param positive Positive counts, already restricted to the floor
#' @param laws Character vector of family names
#' @param lower Smallest count a truncated law may return, or 0
#' @return A list with \code{status} and \code{fits}
#' @keywords internal
#' @noRd
.lawCandidates <- function(positive, laws, lower = 0) {
    if (length(positive) == 0L) {
        return(list(status = "empty", fits = list()))
    }
    if (length(unique(positive)) < 2L) {
        centre <- max(mean(positive), 1e-8)
        shape <- (centre / 0.25)^2
        return(list(
            status = "constant",
            fits = list(list(
                family = "gamma", p1 = shape, p2 = shape / centre, aic = Inf
            ))
        ))
    }
    if (lower > 1) {
        fits <- lapply(laws, function(law) .tryTruncated(positive, law, lower))
    } else {
        fitters <- list(
            gamma = .tryGamma,
            weibull = .tryWeibull,
            normal = .tryTruncNorm,
            lognormal = .tryLognormal,
            exponential = .tryExponential,
            poisson = .tryPoisson,
            nbinom = .tryNbinom
        )
        fits <- lapply(laws, function(law) fitters[[law]](positive))
    }
    names(fits) <- laws
    finite <- vapply(fits, function(fit) {
        !is.null(fit) && is.finite(fit$aic)
    }, logical(1))
    if (!any(finite)) {
        return(list(status = "moments", fits = list(.gammaMoments(positive))))
    }
    list(status = "fitted", fits = fits)
}

#' Choose a positive-count law by AIC
#'
#' A channel that takes only one positive value is stored as a narrow gamma
#' around that value. Otherwise only \code{laws} are fitted, and the lowest
#' AIC wins. Gamma moments are the fallback when every requested fit fails
#' \code{lower} above 1 fits each law left-truncated at that count
#'
#' @param positive Positive counts
#' @param laws Character vector of family names
#' @param lower Smallest count a truncated law may return, or 0
#' @return A margin list without the zero probability filled in
#' @keywords internal
#' @noRd
.fitPositiveLaw <- function(positive, laws, lower = 0) {
    if (lower > 1) {
        positive <- positive[positive >= lower]
    }
    stamp <- function(law) {
        if (is.null(law)) {
            return(NULL)
        }
        law$lower <- lower
        law
    }
    found <- .lawCandidates(positive, laws, lower)
    if (found$status == "empty") {
        return(stamp(list(family = "gamma", p1 = 1, p2 = 1, aic = Inf)))
    }
    if (found$status != "fitted") {
        return(stamp(found$fits[[1L]]))
    }
    candidates <- Filter(Negate(is.null), found$fits)
    finite <- vapply(candidates, function(x) is.finite(x$aic), logical(1))
    candidates <- candidates[finite]
    stamp(candidates[[which.min(vapply(
        candidates, function(x) x$aic, numeric(1)
    ))]])
}

#' Probability of the positive integers under a discrete law
#'
#' @param ks Integers
#' @param family poisson or nbinom
#' @param p1 First parameter
#' @param p2 Second parameter
#' @param lower Coverage floor, or 0
#' @return Positive-count probabilities, with zeros left at 0
#' @keywords internal
#' @noRd
.discreteLawPmf <- function(ks, family, p1, p2, lower) {
    pos <- rep(0, length(ks))
    dens <- if (family == "poisson") {
        stats::dpois(ks, lambda = p1)
    } else {
        stats::dnbinom(ks, size = p1, prob = p2)
    }
    surv <- if (family == "poisson") {
        if (lower > 1) {
            stats::ppois(lower - 1, p1, lower.tail = FALSE)
        } else {
            1 - exp(-p1)
        }
    } else if (lower > 1) {
        stats::pnbinom(
            lower - 1,
            size = p1, prob = p2, lower.tail = FALSE
        )
    } else {
        1 - exp(p1 * log(p2))
    }
    if (!is.finite(surv) || surv <= 0) {
        pos[] <- NA_real_
    } else {
        keep <- if (lower > 1) ks >= lower else ks >= 1
        pos[keep] <- dens[keep] / surv
    }
    pos
}

#' Round a continuous law onto the integers it can return
#'
#' @param ks Integers
#' @param cdf Distribution function
#' @param cut Left edge of the first kept integer
#' @param first Smallest integer with positive probability
#' @return Positive-count probabilities, with zeros left at 0
#' @keywords internal
#' @noRd
.roundedLaw <- function(ks, cdf, cut, first) {
    pos <- rep(0, length(ks))
    surv <- 1 - cdf(cut)
    if (!is.finite(surv) || surv <= 0) {
        pos[] <- NA_real_
        return(pos)
    }
    for (i in seq_along(ks)) {
        k <- ks[[i]]
        if (k < first) {
            next
        }
        left <- if (k == first) cut else k - 0.5
        pos[[i]] <- (cdf(k + 0.5) - cdf(left)) / surv
    }
    pos
}

#' Probability of the positive integers under a continuous law
#'
#' @param ks Integers
#' @param family Continuous family name
#' @param p1 First parameter
#' @param p2 Second parameter
#' @param lower Coverage floor, or 0
#' @return Positive-count probabilities, with zeros left at 0
#' @keywords internal
#' @noRd
.continuousLawPmf <- function(ks, family, p1, p2, lower) {
    cdf <- switch(family,
        gamma = function(x) stats::pgamma(x, shape = p1, rate = p2),
        weibull = function(x) stats::pweibull(x, shape = p1, scale = p2),
        normal = function(x) stats::pnorm(x, mean = p1, sd = p2),
        lognormal = function(x) stats::plnorm(x, meanlog = p1, sdlog = p2),
        exponential = function(x) stats::pexp(x, rate = p1),
        stop("Unknown margin family: ", family)
    )
    if (lower > 1) {
        .roundedLaw(ks, cdf, lower - 0.5, lower)
    } else {
        .roundedLaw(ks, cdf, 0, 1)
    }
}

#' Probability of each integer under a stored positive law
#'
#' The zero mass is separate. A continuous law is rounded with a half-count
#' continuity correction, and a floor enters as a left truncation
#'
#' @param ks Integers at which the probability is required
#' @param family Margin family name
#' @param p1 First parameter
#' @param p2 Second parameter
#' @param lower Coverage floor, or 0
#' @param zeroProb Probability of a zero count
#' @return A numeric vector of the same length as \code{ks}
#' @keywords internal
#' @noRd
.lawPmf <- function(ks, family, p1, p2, lower, zeroProb) {
    ks <- as.numeric(ks)
    if (family == "point") {
        return(ifelse(ks == 0, 1, 0))
    }
    pos <- if (family %in% c("poisson", "nbinom")) {
        .discreteLawPmf(ks, family, p1, p2, lower)
    } else {
        .continuousLawPmf(ks, family, p1, p2, lower)
    }
    ifelse(ks == 0, zeroProb, (1 - zeroProb) * pos)
}

#' Truncate a channel only when its positive counts sit on the floor
#'
#' @param positive Positive counts
#' @param floorCount Coverage floor for this class, or 0
#' @return The floor to use, or 0
#' @keywords internal
#' @noRd
.channelLower <- function(positive, floorCount) {
    if (floorCount <= 1 || length(positive) == 0L) {
        return(0)
    }
    if (stats::median(positive) >= floorCount) {
        return(floorCount)
    }
    0
}

#' Detect a coverage filter from a pile of sites on the minimum total
#'
#' @param data Rows of one class
#' @param lower \code{NULL} to detect, \code{0} to skip, or a forced floor
#' @return The floor, or 0 when the positive laws stay untruncated
#' @keywords internal
#' @noRd
.coverageFloor <- function(data, lower) {
    if (!is.null(lower)) {
        if (lower <= 1) {
            return(0)
        }
        return(as.numeric(lower))
    }
    totals <- data[["A"]] + data[["C"]] + data[["G"]] + data[["T"]]
    if (length(totals) == 0L) {
        return(0)
    }
    floorCount <- min(totals)
    if (!is.finite(floorCount) || floorCount <= 1) {
        return(0)
    }
    if (mean(totals == floorCount) < 0.05) {
        return(0)
    }
    as.numeric(floorCount)
}

#' Fit one channel margin
#'
#' @param x Observed counts for one channel
#' @param method \code{parametric} or \code{empirical}
#' @param minPositive Minimum number of positive counts required for a law
#' @param laws Laws the parametric fit is allowed to use
#' @param floorCount Coverage floor for this class, or 0
#' @return A margin list
#' @keywords internal
#' @noRd
.fitMargin <- function(x, method, minPositive, laws, floorCount = 0) {
    x <- as.numeric(x)
    positive <- x[x > 0]
    zeroProb <- 1 - length(positive) / length(x)
    empty <- list(
        family = "point", zeroProb = 1, p1 = 0, p2 = 0,
        values = numeric(), cdf = numeric(), lower = 0
    )
    if (length(positive) < minPositive) {
        return(empty)
    }
    if (method == "empirical") {
        tab <- table(positive)
        values <- as.numeric(names(tab))
        cdf <- cumsum(as.numeric(tab)) / sum(tab)
        return(list(
            family = "empirical",
            zeroProb = zeroProb,
            p1 = 0,
            p2 = 0,
            values = values,
            cdf = cdf,
            lower = 0
        ))
    }
    law <- .fitPositiveLaw(
        positive, laws, .channelLower(positive, floorCount)
    )
    law$zeroProb <- zeroProb
    law$values <- numeric()
    law$cdf <- numeric()
    law
}

#' Transition-biased substitution matrix used when a reference is unseen
#'
#' @return A 4 by 4 matrix, rows are the reference and columns the alternate
#' @keywords internal
#' @noRd
.transitionSubstitution <- function() {
    mat <- matrix(0, 4L, 4L, dimnames = list(BASES, BASES))
    transition <- c(A = "G", C = "T", G = "A", T = "C")
    for (ref in BASES) {
        mat[ref, setdiff(BASES, ref)] <- 1 / 6
        mat[ref, transition[[ref]]] <- 2 / 3
    }
    mat
}

#' Empirical base that carries the largest alternate count
#'
#' @param data Validated site rows
#' @return A 4 by 4 probability matrix
#' @keywords internal
#' @noRd
.substitutionMatrix <- function(data) {
    fallback <- .transitionSubstitution()
    if (nrow(data) == 0L) {
        return(fallback)
    }
    counts <- as.matrix(data[, BASES, drop = FALSE])
    refIndex <- match(data$reference, BASES)
    counts[cbind(seq_len(nrow(counts)), refIndex)] <- -1
    altIndex <- max.col(counts, ties.method = "first")
    hasAlt <- counts[cbind(seq_len(nrow(counts)), altIndex)] > 0
    if (!any(hasAlt)) {
        return(fallback)
    }
    observed <- table(
        factor(data$reference[hasAlt], levels = BASES),
        factor(BASES[altIndex[hasAlt]], levels = BASES)
    )
    for (ref in BASES) {
        total <- sum(observed[ref, ])
        if (total > 0) {
            fallback[ref, ] <- as.numeric(observed[ref, ]) / total
            fallback[ref, ref] <- 0
        }
    }
    fallback
}

#' Write channel counts back onto bases
#'
#' x1 stays on the reference. x2 is placed on an alternate base drawn from
#' the substitution matrix. x3 and x4 fill the remaining bases, the more
#' frequent substitute first
#'
#' @param counts Matrix with columns x1, x2, x3 and x4
#' @param reference Reference base of each row
#' @param substitution 4 by 4 probability matrix, or NULL
#' @return A data.frame with reference and integer base counts
#' @keywords internal
#' @noRd
.assignChannels <- function(counts, reference, substitution = NULL) {
    if (is.null(substitution)) {
        substitution <- .transitionSubstitution()
    }
    n <- nrow(counts)
    placed <- matrix(0, n, 4L, dimnames = list(NULL, BASES))
    primary <- character(n)
    for (ref in BASES) {
        rows <- which(reference == ref)
        if (length(rows) == 0L) {
            next
        }
        prob <- substitution[ref, ]
        prob[[ref]] <- 0
        if (!any(prob > 0)) {
            prob <- .transitionSubstitution()[ref, ]
        }
        primary[rows] <- sample(
            BASES, length(rows), replace = TRUE, prob = prob
        )
    }
    for (i in seq_len(n)) {
        ref <- reference[[i]]
        rest <- setdiff(BASES, c(ref, primary[[i]]))
        pref <- substitution[ref, rest]
        rest <- rest[order(-as.numeric(pref), match(rest, BASES))]
        placed[i, ref] <- counts[i, 1L]
        placed[i, primary[[i]]] <- counts[i, 2L]
        placed[i, rest[[1L]]] <- counts[i, 3L]
        placed[i, rest[[2L]]] <- counts[i, 4L]
    }
    data.frame(
        reference = reference,
        A = as.integer(round(placed[, "A"])),
        C = as.integer(round(placed[, "C"])),
        G = as.integer(round(placed[, "G"])),
        T = as.integer(round(placed[, "T"])),
        stringsAsFactors = FALSE
    )
}

#' Empirical frequency of the reference base
#'
#' @param reference Character vector of bases
#' @return A numeric vector of length 4 in A, C, G, T order
#' @keywords internal
#' @noRd
.referenceFreq <- function(reference) {
    props <- prop.table(table(factor(reference, levels = BASES)))
    as.numeric(props)
}

#' Fit margins and the copula for one class
#'
#' @param data Validated rows of one class
#' @param method \code{parametric} or \code{empirical}
#' @param minPositive Minimum number of positive counts
#' @param laws Laws the parametric fit is allowed to use
#' @param lower \code{NULL}, \code{0}, or a forced coverage floor
#' @return A list with margins, correlation and reference frequencies
#' @keywords internal
#' @noRd
.fitGroup <- function(data, method, minPositive, laws, lower = NULL,
    threads = 1L) {
    floorCount <- if (method == "parametric") {
        .coverageFloor(data, lower)
    } else {
        0
    }
    channels <- .extractChannels(data, threads)
    margins <- lapply(seq_len(4L), function(j) {
        .fitMargin(channels[, j], method, minPositive, laws, floorCount)
    })
    names(margins) <- c("x1", "x2", "x3", "x4")
    list(
        margins = margins,
        correlation = .gaussianCopulaCor(channels),
        referenceFreq = .referenceFreq(data$reference),
        substitution = .substitutionMatrix(data),
        n = nrow(data)
    )
}

#' Describe fitted margins
#'
#' @param title Class name
#' @param group Fitted group list
#' @return Invisible NULL
#' @keywords internal
#' @noRd
.printGroup <- function(title, group) {
    families <- vapply(group$margins, function(m) m$family, character(1))
    zeros <- vapply(group$margins, function(m) m$zeroProb, numeric(1))
    cat(title, " sites: ", group$n, "\n", sep = "")
    cat(
        "  laws: ",
        paste(names(group$margins), families, sep = "=", collapse = ", "),
        "\n",
        sep = ""
    )
    cat(
        "  zero mass: ",
        paste(round(zeros, 3), collapse = ", "),
        "\n",
        sep = ""
    )
    lows <- vapply(group$margins, function(m) {
        if (is.null(m$lower)) 0 else m$lower
    }, numeric(1))
    if (any(lows > 0)) {
        cat("  lower: ", paste(lows, collapse = ", "), "\n", sep = "")
    }
    invisible(NULL)
}

#' @export
print.SNPSimFit <- function(x, ...) {
    cat("SNP simulation fit\n")
    cat("Method: ", x$method, "\n", sep = "")
    if (!is.null(x$laws)) {
        cat("Laws: ", paste(x$laws, collapse = ", "), "\n", sep = "")
    }
    if (x$method == "bootstrap") {
        cat("SNP rows: ", nrow(x$snp), "\n", sep = "")
        cat("Non-SNP rows: ", nrow(x$non_snp), "\n", sep = "")
    } else {
        .printGroup("SNP", x$snp)
        .printGroup("Non-SNP", x$non_snp)
    }
    invisible(x)
}

#' Fit a generator for SNP and non-SNP read counts
#'
#' Fit a generator of nucleotide read counts separately for SNP and non-SNP
#' sites.
#'
#' @details
#' Three generators are available. \code{parametric} fits each channel as a
#' point mass at zero plus one positive law. The default law is gamma. Pass
#' several names in \code{laws}, or \code{"all"}, and the lowest Akaike
#' information criterion (AIC) among those candidates is kept. The candidates
#' are gamma, Weibull, a normal truncated at zero, log-normal, exponential,
#' zero-truncated Poisson and zero-truncated negative binomial.
#' \code{empirical} stores the quantile function of the positive counts.
#' Both link the four nucleotide channels with a Gaussian copula. Dependence
#' is estimated on the normal scores of the ranks.
#' The total coverage is the sum of the four channels.
#' \code{bootstrap} resamples the observed sites inside each class.
#'
#' Channels are the reference count and the three other base counts sorted
#' from largest to smallest. On the way back, the largest alternate count is
#' placed on a base drawn from the substitutions observed for that reference.
#' A channel with fewer than \code{minPositive}
#' non-zero observations stays at zero. A channel that takes only one
#' positive value is stored as a narrow gamma around that value.
#'
#' \code{lower} is the smallest total coverage that a sampled positive count
#' may take. \code{NULL} detects a floor when at least five percent of a
#' class has total coverage equal to the minimum. That shape is left by a
#' coverage filter. \code{0} leaves every law untruncated.
#' A channel is truncated only when the median of its positive counts is at
#' or above that floor, so a rare alternate allele that starts at one stays
#' untruncated.
#'
#' @param data A site table from \code{siteTable}, \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param target SNP positions as a \code{GRanges}
#' @param method \code{parametric}, \code{empirical} or \code{bootstrap}
#' @param laws Positive-count laws the parametric generator may use. Default
#'     is \code{"gamma"}. \code{"all"} uses \code{SUPPORTED_SIM_LAWS}. Ignored
#'     by the empirical and bootstrap generators
#' @param minPositive Minimum number of positive counts required before a
#'     continuous or empirical law is fitted. Default is 30
#' @param lower Smallest total coverage kept in the sample. \code{NULL}
#'     detects a floor, and \code{0} turns truncation off
#' @param verbose If \code{TRUE}, print the class sizes and chosen laws
#' @param threads Workers used while the four channels are extracted.
#'     Default is 1. The bootstrap generator does not use them
#' @return An object of class \code{SNPSimFit}
#' @examples
#' set.seed(1)
#' n <- 40
#' sites <- data.frame(
#'     position = paste0("chr1:", seq_len(n)),
#'     reference = "A",
#'     A = c(rpois(15, 20), rpois(25, 30)),
#'     C = c(rpois(15, 12), rpois(25, 1)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' sites <- siteTable(sites)
#' labels <- SummarizedExperiment::rowRanges(sites)[1:15]
#' fitSimulation(sites, labels, minPositive = 5, verbose = FALSE)
#' @export
fitSimulation <- function(data, target,
    method = c("parametric", "empirical", "bootstrap"),
    laws = "gamma",
    minPositive = 30L,
    lower = NULL,
    verbose = TRUE,
    threads = 1L) {
    method <- match.arg(method)
    laws <- .matchLaws(laws)
    minPositive <- .checkSimControls(lower, minPositive)
    threads <- .checkThreads(threads)
    data <- .readPileup(data)
    target <- .readTarget(target)
    isSnp <- data$position %in% target$position
    if (!any(isSnp)) {
        stop("None of the target positions are present in the frequency table")
    }
    if (all(isSnp)) {
        stop("The frequency table has no non-SNP sites")
    }
    if (method == "bootstrap") {
        fit <- list(
            method = method,
            laws = NULL,
            snp = data[isSnp, PILEUP_COLUMNS, drop = FALSE],
            non_snp = data[!isSnp, PILEUP_COLUMNS, drop = FALSE]
        )
    } else {
        fit <- list(
            method = method,
            laws = if (method == "parametric") laws else NULL,
            snp = .fitGroup(
                data[isSnp, , drop = FALSE], method, minPositive, laws, lower,
                threads
            ),
            non_snp = .fitGroup(
                data[!isSnp, , drop = FALSE], method, minPositive, laws, lower,
                threads
            )
        )
    }
    fit <- structure(fit, class = "SNPSimFit")
    if (verbose) {
        print(fit)
    }
    fit
}

#' One row of a law comparison
#'
#' @param className snp or non_snp
#' @param channel Channel name
#' @param law Family name
#' @param status fitted, failed, point, constant, empty or moments
#' @param aic AIC, or NA when the law was not scored
#' @param p1 First parameter
#' @param p2 Second parameter
#' @param zeroProb Zero mass of the channel
#' @param lower Channel floor
#' @param nPositive Number of positive counts
#' @param n Number of sites
#' @param selected Whether fitSimulation would keep this row
#' @param delta AIC minus the best finite AIC on the channel
#' @return A one-row data.frame
#' @keywords internal
#' @noRd
.lawRow <- function(className, channel, law, status, aic, p1, p2,
    zeroProb, lower, nPositive, n, selected, delta) {
    data.frame(
        class = className,
        channel = channel,
        law = law,
        status = status,
        aic = aic,
        delta = delta,
        selected = selected,
        p1 = p1,
        p2 = p2,
        zeroProb = zeroProb,
        lower = lower,
        n = n,
        nPositive = nPositive,
        stringsAsFactors = FALSE
    )
}

#' One AIC row when the channel is not a fitted law
#'
#' @param found Result of \code{.lawCandidates}
#' @param className snp or non_snp
#' @param channel Channel name
#' @param zeroProb Share of zeros
#' @param lower Coverage floor
#' @param nPositive Number of positive counts
#' @param n Number of sites
#' @return A one-row table, or NULL when the laws were fitted
#' @keywords internal
#' @noRd
.compareClosed <- function(found, className, channel, zeroProb, lower,
    nPositive, n) {
    if (found$status == "constant") {
        fit <- found$fits[[1L]]
        return(.lawRow(
            className, channel, "gamma", "constant", NA_real_, fit$p1, fit$p2,
            zeroProb, lower, nPositive, n, TRUE, NA_real_
        ))
    }
    if (found$status == "empty") {
        return(.lawRow(
            className, channel, "gamma", "empty", NA_real_, 1, 1,
            zeroProb, lower, nPositive, n, TRUE, NA_real_
        ))
    }
    if (found$status == "moments") {
        fit <- found$fits[[1L]]
        return(.lawRow(
            className, channel, "gamma", "moments", fit$aic, fit$p1, fit$p2,
            zeroProb, lower, nPositive, n, TRUE, 0
        ))
    }
    NULL
}

#' AIC rows for laws that were actually fitted
#'
#' @param found Result of \code{.lawCandidates}
#' @param laws Requested laws
#' @param className snp or non_snp
#' @param channel Channel name
#' @param zeroProb Share of zeros
#' @param lower Coverage floor
#' @param nPositive Number of positive counts
#' @param n Number of sites
#' @return A data.frame with one row per law
#' @keywords internal
#' @noRd
.compareFitted <- function(found, laws, className, channel, zeroProb, lower,
    nPositive, n) {
    rows <- lapply(laws, function(law) {
        fit <- found$fits[[law]]
        if (is.null(fit) || !is.finite(fit$aic)) {
            return(.lawRow(
                className, channel, law, "failed", NA_real_, NA_real_, NA_real_,
                zeroProb, lower, nPositive, n, FALSE, NA_real_
            ))
        }
        .lawRow(
            className, channel, law, "fitted", fit$aic, fit$p1, fit$p2,
            zeroProb, lower, nPositive, n, FALSE, NA_real_
        )
    })
    tab <- do.call(rbind, rows)
    ok <- tab$status == "fitted"
    best <- min(tab$aic[ok])
    winner <- which(ok & tab$aic == best)[1L]
    tab$selected[winner] <- TRUE
    tab$delta[ok] <- tab$aic[ok] - best
    tab
}

#' AIC table for one channel
#'
#' @param x Observed counts
#' @param channel Channel name
#' @param className snp or non_snp
#' @param laws Laws to fit
#' @param floorCount Class floor, or 0
#' @param minPositive Minimum number of positive counts
#' @return A data.frame
#' @keywords internal
#' @noRd
.compareChannel <- function(
    x, channel, className, laws, floorCount, minPositive
) {
    x <- as.numeric(x)
    positive <- x[x > 0]
    zeroProb <- 1 - length(positive) / max(length(x), 1L)
    n <- length(x)
    nPositive <- length(positive)
    if (nPositive < minPositive) {
        return(.lawRow(
            className, channel, "point", "point", NA_real_, NA_real_, NA_real_,
            zeroProb, 0, nPositive, n, TRUE, NA_real_
        ))
    }
    lower <- .channelLower(positive, floorCount)
    used <- if (lower > 1) positive[positive >= lower] else positive
    found <- .lawCandidates(used, laws, lower)
    closed <- .compareClosed(
        found, className, channel, zeroProb, lower, nPositive, n
    )
    if (!is.null(closed)) {
        return(closed)
    }
    .compareFitted(
        found, laws, className, channel, zeroProb, lower, nPositive, n
    )
}

#' Check the arguments shared by the parametric fitters
#'
#' @param lower NULL, 0, or a forced floor
#' @param minPositive Minimum number of positive counts
#' @return \code{minPositive} as an integer
#' @keywords internal
#' @noRd
.checkSimControls <- function(lower, minPositive) {
    if (!is.null(lower) && (!is.numeric(lower) || length(lower) != 1L ||
        !is.finite(lower) || lower < 0)) {
        stop("lower must be NULL or a single non-negative number")
    }
    if (!is.numeric(minPositive) || length(minPositive) != 1L ||
        minPositive < 1) {
        stop("minPositive must be a positive number")
    }
    as.integer(minPositive)
}

#' Compare positive-count laws by the Akaike information criterion
#'
#' Compare positive-count laws for each nucleotide channel by the Akaike
#' information criterion.
#'
#' @details
#' Each channel of each requested class is fitted with every law named in
#' \code{laws}. \code{delta} is that AIC minus the smallest finite AIC on
#' the same channel. The law that \code{fitSimulation} keeps has
#' \code{delta} 0 and \code{selected} equal to \code{TRUE}. A tie keeps the
#' name that appears first in \code{laws}.
#'
#' A channel with fewer than \code{minPositive} positive counts has
#' \code{status = "point"} and is not fitted. A channel whose positive counts
#' are all equal has \code{status = "constant"}: a narrow gamma is stored so
#' that sampling has a quantile function, and AIC is not used.
#' \code{status = "failed"} means that law did not converge.
#' \code{status = "moments"} means every requested fit failed and gamma
#' moments were used instead.
#'
#' The zero probability is the observed share of zeros. It is the same for
#' every law of a channel, and it is separate from the AIC.
#'
#' @param data A site table from \code{siteTable}, \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param target SNP positions as a \code{GRanges}
#' @param laws Positive-count laws to compare. Default is \code{"all"}
#' @param group \code{both}, \code{snp} or \code{non_snp}. Default is
#'     \code{both}
#' @param minPositive Minimum number of positive counts required before a law
#'     is fitted. Default is 30
#' @param lower Smallest total coverage kept in the sample. \code{NULL}
#'     detects a floor, and \code{0} turns truncation off
#' @param threads Workers used while the four channels are extracted.
#'     Default is 1
#' @return A data.frame of class \code{LawComparison}, one row per class,
#'     channel and law. Columns are \code{class}, \code{channel}, \code{law},
#'     \code{status}, \code{aic}, \code{delta}, \code{selected}, \code{p1},
#'     \code{p2}, \code{zeroProb}, \code{lower}, \code{n} and
#'     \code{nPositive}
#' @examples
#' set.seed(1)
#' n <- 40
#' sites <- data.frame(
#'     position = paste0("chr1:", seq_len(n)),
#'     reference = "A",
#'     A = c(rpois(15, 12), rpois(25, 30)),
#'     C = c(rpois(15, 8), rpois(25, 1)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' sites <- siteTable(sites)
#' labels <- SummarizedExperiment::rowRanges(sites)[1:15]
#' compareLaws(
#'     sites, labels,
#'     laws = c("gamma", "poisson"),
#'     minPositive = 5
#' )
#' @export
compareLaws <- function(data, target, laws = "all",
    group = c("both", "snp", "non_snp"),
    minPositive = 30L, lower = NULL, threads = 1L) {
    group <- match.arg(group)
    laws <- .matchLaws(laws)
    minPositive <- .checkSimControls(lower, minPositive)
    threads <- .checkThreads(threads)
    data <- .readPileup(data)
    target <- .readTarget(target)
    isSnp <- data$position %in% target$position
    if (!any(isSnp)) {
        stop("None of the target positions are present in the frequency table")
    }
    if (all(isSnp)) {
        stop("The frequency table has no non-SNP sites")
    }
    classes <- if (group == "both") c("snp", "non_snp") else group
    blocks <- lapply(classes, function(className) {
        block <- if (className == "snp") {
            data[isSnp, , drop = FALSE]
        } else {
            data[!isSnp, , drop = FALSE]
        }
        floorCount <- .coverageFloor(block, lower)
        channels <- .extractChannels(block, threads)
        rows <- lapply(seq_len(4L), function(j) {
            .compareChannel(
                channels[, j], paste0("x", j), className,
                laws, floorCount, minPositive
            )
        })
        do.call(rbind, rows)
    })
    out <- do.call(rbind, blocks)
    rownames(out) <- NULL
    class(out) <- c("LawComparison", "data.frame")
    out
}

#' Integer codes used by the C++ sampler
#'
#' @param family Character vector of margin names
#' @return An integer vector
#' @keywords internal
#' @noRd
.familyCode <- function(family) {
    codes <- c(
        point = 0L, gamma = 1L, weibull = 2L, normal = 3L, empirical = 4L,
        lognormal = 5L, exponential = 6L, poisson = 7L, nbinom = 8L
    )
    mapped <- unname(codes[family])
    if (anyNA(mapped)) {
        stop(
            "Unknown margin family: ",
            paste(family[is.na(mapped)], collapse = ", ")
        )
    }
    mapped
}

#' Check that a fitted law can be sampled
#'
#' @param margins List of four margins
#' @return Invisible NULL, or an error
#' @keywords internal
#' @noRd
.validateMargins <- function(margins) {
    for (margin in margins) {
        if (margin$family == "gamma" &&
            (margin$p1 <= 0 || margin$p2 <= 0)) {
            stop("Gamma margins need a positive shape and rate")
        }
        if (margin$family == "weibull" &&
            (margin$p1 <= 0 || margin$p2 <= 0)) {
            stop("Weibull margins need a positive shape and scale")
        }
        if (margin$family == "normal" && margin$p2 <= 0) {
            stop("A truncated normal margin needs a positive sd")
        }
        if (margin$family == "lognormal" && margin$p2 <= 0) {
            stop("A log-normal margin needs a positive sdlog")
        }
        if (margin$family == "exponential" && margin$p1 <= 0) {
            stop("An exponential margin needs a positive rate")
        }
        if (margin$family == "poisson" && margin$p1 <= 0) {
            stop("A Poisson margin needs a positive mean")
        }
        if (margin$family == "nbinom" &&
            (margin$p1 <= 0 || margin$p2 <= 0 || margin$p2 >= 1)) {
            stop(
                "A negative binomial margin needs a positive size ",
                "and a probability in (0, 1)"
            )
        }
    }
    invisible(NULL)
}

#' Draw one class from a fitted copula
#'
#' @param group Fitted group list
#' @param n Number of rows
#' @return A data.frame with reference and base counts
#' @keywords internal
#' @noRd
.simulateGroup <- function(group, n, threads = 1L) {
    empty <- data.frame(
        reference = character(),
        A = integer(), C = integer(), G = integer(), T = integer(),
        stringsAsFactors = FALSE
    )
    if (n == 0L) {
        return(empty)
    }
    .validateMargins(group$margins)
    family <- vapply(group$margins, function(m) m$family, character(1))
    zeroProb <- vapply(group$margins, function(m) m$zeroProb, numeric(1))
    param1 <- vapply(group$margins, function(m) m$p1, numeric(1))
    param2 <- vapply(group$margins, function(m) m$p2, numeric(1))
    lower <- vapply(group$margins, function(m) {
        value <- m$lower
        if (is.null(value) || length(value) != 1L || !is.finite(value)) {
            return(0)
        }
        value
    }, numeric(1))
    empValues <- lapply(group$margins, function(m) as.numeric(m$values))
    empCdf <- lapply(group$margins, function(m) as.numeric(m$cdf))
    seed <- sample.int(2147483647L, 1L)
    counts <- simulate_counts_cpp(
        n,
        .cholesky(group$correlation),
        zeroProb,
        .familyCode(family),
        param1,
        param2,
        lower,
        empValues,
        empCdf,
        seed,
        threads
    )
    reference <- sample(BASES, n, replace = TRUE, prob = group$referenceFreq)
    .assignChannels(counts, reference, group$substitution)
}

#' Resample observed rows
#'
#' @param block Observed frequency rows of one class
#' @param n Number of sites to sample
#' @return A data.frame with reference and base counts
#' @keywords internal
#' @noRd
.bootstrapRows <- function(block, n) {
    keep <- c("reference", BASES)
    if (n == 0L) {
        return(block[0, keep, drop = FALSE])
    }
    if (nrow(block) == 0L) {
        stop("There are no rows to resample")
    }
    idx <- sample.int(nrow(block), n, replace = TRUE)
    block[idx, keep, drop = FALSE]
}

#' Simulate a frequency table from a fitted generator
#'
#' Simulate SNP and non-SNP nucleotide counts from a fitted generator.
#'
#' @details
#' SNP sites and non-SNP sites are sampled separately and then shuffled.
#' Positions start at \code{start} on \code{seqname}. \code{data} is a site
#' table and \code{target} is a \code{GRanges} of the simulated SNP sites.
#'
#' @param fit An \code{SNPSimFit} object from \code{fitSimulation}
#' @param nSnp Number of SNP sites to sample
#' @param nNonSnp Number of non-SNP sites to sample
#' @param seqname Chromosome name of the simulated sites. Default is
#'     \code{chr22}
#' @param start First genomic coordinate. Default is 1
#' @param seed An optional seed for the random number generator. \code{NULL}
#'     does not reset the generator
#' @param threads Workers used by the copula sampler. Default is 1.
#'     The bootstrap generator does not use them. A fixed \code{seed}
#'     draws the same sites for every \code{threads} value
#' @return A list with \code{data}, a \code{RangedSummarizedExperiment}, and
#'     \code{target}, a \code{GRanges} of the SNP sites
#' @examples
#' set.seed(1)
#' n <- 40
#' sites <- data.frame(
#'     position = paste0("chr1:", seq_len(n)),
#'     reference = "A",
#'     A = c(rpois(15, 20), rpois(25, 30)),
#'     C = c(rpois(15, 12), rpois(25, 1)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' sites <- siteTable(sites)
#' labels <- SummarizedExperiment::rowRanges(sites)[1:15]
#' fit <- fitSimulation(
#'     sites, labels,
#'     method = "bootstrap", verbose = FALSE
#' )
#' simulateSites(fit, nSnp = 4, nNonSnp = 6, seed = 2)
#' @export
simulateSites <- function(fit, nSnp, nNonSnp, seqname = "chr22",
    start = 1L, seed = NULL, threads = 1L) {
    if (!inherits(fit, "SNPSimFit")) {
        stop("fit must be an SNPSimFit from fitSimulation")
    }
    if (!is.numeric(nSnp) || !is.numeric(nNonSnp) ||
        length(nSnp) != 1L || length(nNonSnp) != 1L ||
        nSnp < 0 || nNonSnp < 0 || !is.finite(nSnp) || !is.finite(nNonSnp)) {
        stop("nSnp and nNonSnp must be non-negative finite numbers")
    }
    if (!is.character(seqname) || length(seqname) != 1L ||
        !nzchar(seqname) || grepl(":", seqname, fixed = TRUE)) {
        stop("seqname must be one chromosome name without a colon")
    }
    nSnp <- as.integer(nSnp)
    nNonSnp <- as.integer(nNonSnp)
    threads <- .checkThreads(threads)
    .withOptionalSeed(seed, {
        if (fit$method == "bootstrap") {
            snp <- .bootstrapRows(fit$snp, nSnp)
            nonSnp <- .bootstrapRows(fit$non_snp, nNonSnp)
        } else {
            snp <- .simulateGroup(fit$snp, nSnp, threads)
            nonSnp <- .simulateGroup(fit$non_snp, nNonSnp, threads)
        }
        data <- rbind(snp, nonSnp)
        label <- c(rep(1L, nSnp), rep(0L, nNonSnp))
        if (nrow(data) > 1L) {
            ord <- sample.int(nrow(data))
            data <- data[ord, , drop = FALSE]
            label <- label[ord]
        }
        if (nrow(data) == 0L) {
            data$position <- character()
        } else {
            coord <- seq.int(from = as.integer(start), length.out = nrow(data))
            data$position <- paste0(seqname, ":", coord)
        }
        data <- data[, PILEUP_COLUMNS, drop = FALSE]
        rownames(data) <- NULL
        target <- .grangesFromPositions(data$position[label == 1L])
        list(data = .asSites(data, sample = "simulated"), target = target)
    })
}
