test_that("a gamma margin reproduces its mean", {
    margin <- function(family, zero, p1, p2) {
        list(
            family = family, zeroProb = zero, p1 = p1, p2 = p2,
            values = numeric(), cdf = numeric()
        )
    }
    group <- list(
        margins = list(
            x1 = margin("gamma", 0, 2, 0.5),
            x2 = margin("point", 1, 0, 0),
            x3 = margin("point", 1, 0, 0),
            x4 = margin("point", 1, 0, 0)
        ),
        correlation = diag(4),
        referenceFreq = c(1, 0, 0, 0),
        n = 10
    )
    fit <- structure(
        list(method = "parametric", snp = group, non_snp = group),
        class = "SNPSimFit"
    )
    drawn <- simulateSites(fit, nSnp = 3000, nNonSnp = 0, seed = 7)
    expect_gt(mean(site_base(drawn$data, "A")), 3)
    expect_lt(mean(site_base(drawn$data, "A")), 6)
    expect_true(all(site_base(drawn$data, "C") == 0))
    expect_equal(length(drawn$target), 3000)
})

test_that("a plotted gamma probability matches the sampler", {
    pmf <- SNPSimulatoR:::sampler_positive_pmf_cpp(
        0:40, 1L, 2, 0.5, 0, numeric(), numeric()
    )
    drawn <- SNPSimulatoR:::simulate_counts_cpp(
        8000L,
        diag(4),
        c(0, 1, 1, 1),
        c(1L, 0L, 0L, 0L),
        c(2, 0, 0, 0),
        c(0.5, 1, 1, 1),
        c(0, 0, 0, 0),
        list(numeric(), numeric(), numeric(), numeric()),
        list(numeric(), numeric(), numeric(), numeric()),
        11,
        1L
    )
    observed <- prop.table(table(factor(drawn[, 1L], levels = 0:40)))
    expect_lt(max(abs(as.numeric(observed) - pmf)), 0.03)
})

test_that("discrete laws keep every integer the analytic probability has", {
    ks <- 0:40
    poisson <- SNPSimulatoR:::sampler_positive_pmf_cpp(
        ks, 7L, 20, 0, 0, numeric(), numeric()
    )
    analytic <- dpois(ks, 20) / (1 - dpois(0, 20))
    analytic[1] <- 0
    expect_lt(max(abs(poisson - analytic)), 1e-3)
    nbinom <- SNPSimulatoR:::sampler_positive_pmf_cpp(
        ks, 8L, 1.5, 0.07, 0, numeric(), numeric()
    )
    raw <- dnbinom(ks, size = 1.5, prob = 0.07)
    raw <- raw / (1 - raw[1])
    raw[1] <- 0
    expect_lt(max(abs(nbinom - raw)), 1e-3)
    floored <- SNPSimulatoR:::sampler_positive_pmf_cpp(
        ks, 8L, 1.5, 0.07, 10, numeric(), numeric()
    )
    trunc <- dnbinom(ks, size = 1.5, prob = 0.07)
    trunc <- trunc / pnbinom(9, size = 1.5, prob = 0.07, lower.tail = FALSE)
    trunc[ks < 10] <- 0
    expect_lt(max(abs(floored - trunc)), 1e-3)
})

test_that("zero counts stay inside the copula zero mass", {
    margin <- list(
        family = "gamma", zeroProb = 0.8, p1 = 2, p2 = 0.5,
        lower = 0, values = numeric(), cdf = numeric()
    )
    uniform <- SNPSimulatoR:::.latentUniform(c(0, 0, 4, 10), margin)
    expect_true(all(uniform[1:2] < 0.8))
    expect_true(all(uniform[3:4] > 0.8))
})

test_that("the largest alternate count follows the observed substitution", {
    n <- 40
    sites <- data.frame(
        position = paste0("chr1:", seq_len(n * 3)),
        reference = rep(c("A", "C", "A"), each = n),
        A = c(rep(20L, n), rep(0L, n), rep(30L, n)),
        C = c(rep(0L, n), rep(20L, n), rep(0L, n)),
        G = c(rep(12L, n), rep(0L, n), rep(0L, n)),
        T = c(rep(0L, n), rep(12L, n), rep(0L, n)),
        stringsAsFactors = FALSE
    )
    labels <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(seq_len(n * 2), width = 1L)
    )
    fit <- fitSimulation(
        asSiteTable(sites), labels,
        method = "empirical", minPositive = 5, verbose = FALSE
    )
    drawn <- simulateSites(fit, nSnp = 400, nNonSnp = 0, seed = 5)
    ref <- as.character(SummarizedExperiment::rowData(drawn$data)$reference)
    aRows <- ref == "A"
    cRows <- ref == "C"
    expect_gt(sum(aRows), 50)
    expect_gt(sum(cRows), 50)
    expect_gt(mean(site_base(drawn$data, "G")[aRows]), mean(site_base(drawn$data, "C")[aRows]))
    expect_gt(mean(site_base(drawn$data, "G")[aRows]), mean(site_base(drawn$data, "T")[aRows]))
    expect_gt(mean(site_base(drawn$data, "T")[cRows]), mean(site_base(drawn$data, "A")[cRows]))
    expect_gt(mean(site_base(drawn$data, "T")[cRows]), mean(site_base(drawn$data, "G")[cRows]))
})

test_that("one worker repeats a seeded draw", {
    margin <- function(family, zero, p1, p2) {
        list(
            family = family, zeroProb = zero, p1 = p1, p2 = p2,
            values = numeric(), cdf = numeric()
        )
    }
    group <- list(
        margins = list(
            x1 = margin("gamma", 0, 2, 0.5),
            x2 = margin("point", 1, 0, 0),
            x3 = margin("point", 1, 0, 0),
            x4 = margin("point", 1, 0, 0)
        ),
        correlation = diag(4),
        referenceFreq = c(1, 0, 0, 0),
        n = 10
    )
    fit <- structure(
        list(method = "parametric", snp = group, non_snp = group),
        class = "SNPSimFit"
    )
    one <- simulateSites(fit, nSnp = 40, nNonSnp = 0, seed = 3, threads = 1)
    again <- simulateSites(fit, nSnp = 40, nNonSnp = 0, seed = 3, threads = 1)
    two <- simulateSites(fit, nSnp = 40, nNonSnp = 0, seed = 3, threads = 2)
    expect_equal(again$data, one$data)
    expect_equal(two$data, one$data)
    expect_error(
        simulateSites(fit, nSnp = 40, nNonSnp = 0, seed = 3, threads = 0),
        "threads"
    )
})

test_that("empirical sampling stays on the stored values", {
    margin <- function(family, zero, values, cdf) {
        list(
            family = family, zeroProb = zero, p1 = 0, p2 = 0,
            values = values, cdf = cdf
        )
    }
    point <- margin("point", 1, numeric(), numeric())
    group <- list(
        margins = list(
            x1 = margin("empirical", 0.2, c(5, 10), c(0.5, 1)),
            x2 = point, x3 = point, x4 = point
        ),
        correlation = diag(4),
        referenceFreq = c(1, 0, 0, 0),
        n = 10
    )
    fit <- structure(
        list(method = "empirical", snp = group, non_snp = group),
        class = "SNPSimFit"
    )
    drawn <- simulateSites(fit, nSnp = 400, nNonSnp = 0, seed = 8)
    expect_true(all(site_base(drawn$data, "A") %in% c(0, 5, 10)))
})

test_that("bootstrap keeps the requested class sizes", {
    sites <- toy_sites(12, 20)
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, 12)
    fit <- fitSimulation(sites, labels, method = "bootstrap", verbose = FALSE)
    drawn <- simulateSites(fit, nSnp = 7, nNonSnp = 9, seed = 3)
    expect_equal(nrow(drawn$data), 16)
    expect_equal(length(drawn$target), 7)
    expect_true(all(
        drawn$target %in% SummarizedExperiment::rowRanges(drawn$data)
    ))
})

test_that("an empty channel is a point mass", {
    set.seed(1)
    sites <- data.frame(
        position = paste0("chr1:", 1:40),
        reference = "A",
        A = c(rpois(15, 20), rpois(25, 30)),
        C = c(rpois(15, 12), rpois(25, 1)),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, 15)
    fit <- fitSimulation(
        sites, labels,
        method = "parametric",
        minPositive = 8, verbose = FALSE
    )
    expect_equal(fit$snp$margins$x3$family, "point")
    expect_equal(fit$snp$margins$x4$family, "point")
    drawn <- simulateSites(fit, 10, 10, seed = 2)
    counts <- sapply(c("A", "C", "G", "T"), function(base) {
        site_base(drawn$data, base)
    })
    expect_true(all(counts >= 0))
})

test_that("the default parametric law is gamma", {
    set.seed(1)
    sites <- data.frame(
        position = paste0("chr1:", 1:80),
        reference = "A",
        A = as.integer(round(c(rgamma(30, 4, 0.2), rgamma(50, 6, 0.3)))),
        C = as.integer(round(c(rgamma(30, 2, 0.4), rgamma(50, 1, 0.5)))),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
    sites$A <- pmax(1L, as.integer(round(sites$A)))
    sites$C <- pmax(1L, as.integer(round(sites$C)))
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, 30)
    fit <- fitSimulation(sites, labels, minPositive = 10, verbose = FALSE)
    expect_equal(fit$laws, "gamma")
    expect_equal(fit$snp$margins$x1$family, "gamma")
    forced <- fitSimulation(
        sites, labels,
        laws = "weibull", minPositive = 10, verbose = FALSE
    )
    expect_equal(forced$snp$margins$x1$family, "weibull")
    expect_error(fitSimulation(sites, labels, laws = "beta", verbose = FALSE))
    expect_equal(fit$snp$margins$x1$lower, 0)
})

test_that("a coverage floor is fitted as a left-truncated law", {
    set.seed(1)
    n <- 500
    shape <- 0.4
    rate <- 0.05
    bound <- 10
    cdf <- stats::pgamma(bound - 0.5, shape, rate)
    u <- stats::runif(n)
    x1 <- pmax(
        bound,
        as.integer(round(stats::qgamma(cdf + u * (1 - cdf), shape, rate)))
    )
    sites <- data.frame(
        position = paste0("chr1:", seq_len(n + 40)),
        reference = "A",
        A = c(rep(12L, 40), x1),
        C = c(stats::rpois(40, 8), rep(0L, n)),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, 40)
    fit <- fitSimulation(sites, labels, minPositive = 10, verbose = FALSE)
    expect_equal(fit$non_snp$margins$x1$family, "gamma")
    expect_equal(fit$non_snp$margins$x1$lower, bound)
    expect_equal(fit$non_snp$margins$x2$lower, 0)
    drawn <- simulateSites(fit, nSnp = 0, nNonSnp = 300, seed = 3)
    expect_gte(min(site_base(drawn$data, "A")), bound)
    plain <- fitSimulation(
        sites, labels,
        minPositive = 10, lower = 0, verbose = FALSE
    )
    expect_equal(plain$non_snp$margins$x1$lower, 0)
})

test_that("extra positive laws can be sampled", {
    margin <- function(family, p1, p2) {
        list(
            family = family, zeroProb = 0, p1 = p1, p2 = p2,
            values = numeric(), cdf = numeric()
        )
    }
    point <- margin("point", 0, 0)
    point$zeroProb <- 1
    one <- function(family, p1, p2) {
        group <- list(
            margins = list(
                x1 = margin(family, p1, p2),
                x2 = point, x3 = point, x4 = point
            ),
            correlation = diag(4),
            referenceFreq = c(1, 0, 0, 0),
            n = 10
        )
        structure(
            list(method = "parametric", snp = group, non_snp = group),
            class = "SNPSimFit"
        )
    }
    lognormal <- simulateSites(
        one("lognormal", 1.5, 0.2),
        nSnp = 2000, nNonSnp = 0, seed = 1
    )
    expect_gt(mean(site_base(lognormal$data, "A")), 3)
    expect_lt(mean(site_base(lognormal$data, "A")), 8)
    exponential <- simulateSites(
        one("exponential", 0.25, 0),
        nSnp = 2000, nNonSnp = 0, seed = 1
    )
    expect_gt(mean(site_base(exponential$data, "A")), 2)
    expect_lt(mean(site_base(exponential$data, "A")), 7)
    poisson <- simulateSites(
        one("poisson", 5, 0),
        nSnp = 2000, nNonSnp = 0, seed = 1
    )
    expect_gt(mean(site_base(poisson$data, "A")), 3)
    expect_lt(mean(site_base(poisson$data, "A")), 8)
    nbinom <- simulateSites(
        one("nbinom", 5, 0.4),
        nSnp = 2000, nNonSnp = 0, seed = 1
    )
    expect_true(all(site_base(nbinom$data, "A") >= 1))
    expect_gt(mean(site_base(nbinom$data, "A")), 3)
})

test_that("a channel histogram can be drawn from a fit", {
    set.seed(1)
    sites <- data.frame(
        position = paste0("chr1:", 1:40),
        reference = "A",
        A = c(rpois(15, 20), rpois(25, 30)),
        C = c(rpois(15, 12), rpois(25, 1)),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, 15)
    fit <- fitSimulation(
        sites, labels,
        minPositive = 8, verbose = FALSE
    )
    plotted <- plotChannelFit(sites, labels, fit, n = 30, seed = 2)
    expect_s3_class(plotted, "ggplot")
})

test_that("channel panels drop a deep tail and a minority zero bar", {
    set.seed(1)
    n <- 200
    sites <- data.frame(
        position = paste0("chr1:", seq_len(n)),
        reference = "A",
        A = c(500L, rep(0L, 80), rpois(118, 12), 15L),
        C = c(8L, rpois(80, 10), rpois(118, 6), 4L),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, n - 1L)
    fit <- fitSimulation(sites, labels, minPositive = 20, verbose = FALSE)
    body <- plotChannelFit(sites, labels, fit, n = 200, seed = 2)
    x1 <- body$data[body$data$channel == "x1", , drop = FALSE]
    expect_false(any(x1$value == 0))
    expect_lt(max(x1$value), 500)
    expect_true(any(vapply(
        body$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1)
    )))
    full <- plotChannelFit(
        sites, labels, fit,
        n = 200, seed = 2, xmax = Inf
    )
    fullX1 <- full$data[full$data$channel == "x1", , drop = FALSE]
    expect_gte(max(fullX1$value), 500)
    capped <- plotChannelFit(
        sites, labels, fit,
        n = 30, seed = 2, xmax = 20
    )
    expect_lte(max(capped$data$value), 20)
    expect_error(
        plotChannelFit(sites, labels, fit, n = 10, xmax = -1),
        "xmax"
    )
})

test_that("log-normal noise does not create negative counts", {
    sites <- toy_sites(4, 4)
    quiet <- addNoise(sites, sigma = 0)
    expect_equal(site_base(quiet, "A"), site_base(sites, "A"))
    noisy <- addNoise(sites, sigma = c(1, 1, 1, 1), seed = 1)
    expect_true(all(site_counts(noisy) >= 0))
    expect_true(all(site_base(noisy, "G") == 0))
    expect_true(all(site_base(noisy, "T") == 0))
})

test_that("every noise model stays non-negative and sigma 0 is a copy", {
    sites <- toy_sites(4, 4)
    for (kind in SUPPORTED_NOISE) {
        quiet <- addNoise(sites, sigma = 0, type = kind)
        expect_equal(site_counts(quiet), site_counts(sites))
        noisy <- addNoise(sites, sigma = 1, type = kind, seed = 1)
        expect_true(all(site_counts(noisy) >= 0))
    }
    expect_error(addNoise(sites, type = "beta"))
})

test_that("right-tailed noise does not shrink a count", {
    sites <- toy_sites(4, 4)
    for (kind in c("normal_right", "poisson", "exponential")) {
        noisy <- addNoise(sites, sigma = 1, type = kind, seed = 3)
        expect_true(all(site_base(noisy, "A") >= site_base(sites, "A")))
        expect_true(all(site_base(noisy, "G") >= site_base(sites, "G")))
    }
    plotted <- plotNoise(sites, sigma = 1, seed = 1)
    expect_s3_class(plotted, "ggplot")
})

test_that("compareLaws marks the same winner fitSimulation stores", {
    set.seed(1)
    nSnp <- 40
    nNon <- 60
    sites <- data.frame(
        position = paste0("chr1:", seq_len(nSnp + nNon)),
        reference = "A",
        A = c(rpois(nSnp, 12), rpois(nNon, 28)),
        C = c(rpois(nSnp, 9), rpois(nNon, 1)),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
    sites <- asSiteTable(sites)
    labels <- toy_labels(sites, nSnp)
    laws <- c("gamma", "poisson", "nbinom")
    fit <- fitSimulation(
        sites, labels,
        laws = laws, minPositive = 8, verbose = FALSE, lower = 0
    )
    comparison <- compareLaws(
        sites, labels,
        laws = laws, minPositive = 8, lower = 0
    )
    expect_s3_class(comparison, "LawComparison")
    for (className in c("snp", "non_snp")) {
        stored <- if (className == "snp") fit$snp$margins else fit$non_snp$margins
        for (channel in c("x1", "x2")) {
            rows <- comparison[
                comparison$class == className & comparison$channel == channel, ,
                drop = FALSE
            ]
            chosen <- rows$law[rows$selected]
            expect_equal(chosen, stored[[channel]]$family)
            expect_equal(sum(rows$selected), 1)
            expect_equal(rows$delta[rows$selected], 0)
            expect_true(all(rows$delta[rows$status == "fitted"] >= 0))
        }
        point <- comparison[
            comparison$class == className & comparison$channel == "x4", ,
            drop = FALSE
        ]
        expect_equal(point$status, "point")
        expect_equal(point$law, "point")
    }
    constant <- compareLaws(toy_sites(10, 20), toy_labels(toy_sites(10, 20), 10),
        laws = "gamma", group = "non_snp", minPositive = 5
    )
    x1 <- constant[constant$channel == "x1", , drop = FALSE]
    expect_equal(x1$status, "constant")
    expect_true(is.na(x1$aic))
    expect_true(x1$selected)
    plotted <- plotLawFit(
        sites, labels,
        comparison = comparison,
        laws = c("gamma", "poisson"), group = "non_snp", channels = "x1"
    )
    fittedPlot <- plotLawFit(
        sites, labels,
        laws = c("gamma", "poisson"),
        group = "non_snp", channels = "x1", minPositive = 8
    )
    expect_s3_class(plotted, "ggplot")
    expect_s3_class(fittedPlot, "ggplot")
    geoms <- vapply(plotted$layers, function(layer) class(layer$geom)[1L], character(1))
    expect_true("GeomCol" %in% geoms)
    expect_true("GeomLine" %in% geoms)
    expect_error(
        plotLawFit(sites, labels, channels = "x5", minPositive = 8),
        "channels"
    )
})
