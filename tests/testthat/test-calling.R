test_that("callers separate a simple contrast on the test set", {
    sites <- toy_sites(40, 80)
    labels <- toy_labels(sites, 40)
    trained <- trainCallers(
        sites, labels,
        models = SUPPORTED_ML_MODELS,
        tune = FALSE,
        seed = 1,
        verbose = FALSE
    )
    metrics <- evaluateCallers(trained, metrics = "MCC")
    expect_true(all(metrics$MCC > 0.8))
    expect_s3_class(plotRoc(trained), "gg")
    expect_s3_class(plotScores(trained, "log_reg"), "gg")
})

test_that("evaluateCallers stays low when both classes share the same counts", {
    sites <- asSiteTable(data.frame(
        position = paste0("chr1:", seq_len(40)),
        reference = "A",
        A = rep(c(30L, 18L), 20),
        C = rep(c(2L, 10L), 20),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    ))
    labels <- SummarizedExperiment::rowRanges(sites)[seq_len(20)]
    trained <- trainCallers(
        sites, labels,
        models = SUPPORTED_ML_MODELS,
        tune = FALSE,
        seed = 1,
        verbose = FALSE
    )
    metrics <- evaluateCallers(trained, metrics = "MCC")
    expect_equal(nrow(metrics), length(SUPPORTED_ML_MODELS))
    expect_true(all(is.finite(metrics$MCC)))
    expect_true(all(abs(metrics$MCC) < 0.8))
})

test_that("the SVM grid returns a finite cross-validated score", {
    sites <- toy_sites(30, 50)
    labels <- toy_labels(sites, 30)
    trained <- trainCallers(
        sites, labels,
        models = "SVM",
        tune = TRUE,
        folds = 3,
        seed = 1,
        verbose = FALSE
    )
    expect_gt(trained$cv$mcc, 0.8)
})

test_that("an SVM returns a probability for the positive class", {
    sites <- toy_sites(30, 50)
    labels <- toy_labels(sites, 30)
    trained <- trainCallers(
        sites, labels,
        models = "SVM", tune = FALSE, verbose = FALSE, seed = 1
    )
    expect_identical(trained$models$SVM$fit$model$Type, 2L)
    probs <- callSites(sites, trained$models$SVM, probability = TRUE)
    scores <- site_meta(probs, "ML_Prediction")
    expect_true(all(is.finite(scores)))
    expect_true(all(scores >= 0 & scores <= 1))
    expect_gt(mean(scores[1:30]), mean(scores[31:50]))
})

test_that("callSites can return a probability or a label", {
    sites <- toy_sites(30, 50)
    labels <- toy_labels(sites, 30)
    trained <- trainCallers(
        sites, labels,
        models = "rpart", tune = FALSE, verbose = FALSE, seed = 1
    )
    probs <- callSites(sites, trained$models$rpart, probability = TRUE)
    classes <- callSites(sites, trained$models$rpart, probability = FALSE)
    expect_true(all(site_meta(probs, "ML_Prediction")[1:30] > 0.5))
    expect_true(all(site_meta(classes, "ML_Prediction")[1:30] == 1L))
    expect_equal(
        site_meta(classes, "ML_Probability"),
        site_meta(probs, "ML_Prediction")
    )
    expect_equal(
        site_meta(probs, "ML_Probability"),
        site_meta(probs, "ML_Prediction")
    )
})

test_that("class labels are not converted as if they were probabilities", {
    calls <- data.frame(
        position = c("chr1:100", "chr1:200"),
        reference = c("A", "A"),
        A = c(10L, 10L),
        C = c(4L, 4L),
        G = 0L,
        T = 0L,
        ML_Prediction = c(1L, 0L),
        ML_Probability = c(0.9, 0.2),
        stringsAsFactors = FALSE
    )
    vcf <- convertCallsToVcf(asSiteTable(calls))
    expect_equal(
        VariantAnnotation::qual(vcf),
        round(c(-10 * log10(0.1), -10 * log10(0.8)), 4)
    )
    labels <- convertCallsToVcf(asSiteTable(calls), phred = FALSE)
    expect_equal(VariantAnnotation::qual(labels), c(1, 0))
    calls$ML_Probability <- NULL
    fromLabel <- convertCallsToVcf(asSiteTable(calls))
    expect_equal(VariantAnnotation::qual(fromLabel), c(100, 0))
})

test_that("convertCallsToVcf keeps alternative alleles and the score", {
    calls <- data.frame(
        position = c("chr2:50", "chr1:100", "chr1:200", "chr1:300"),
        reference = c("C", "A", "G", "A"),
        A = c(0L, 10L, 0L, 8L),
        C = c(10L, 0L, 0L, 2L),
        G = c(0L, 6L, 12L, 3L),
        T = c(4L, 0L, 0L, 0L),
        ML_Prediction = c(0.2, 0.9, 0.8, 0.7),
        stringsAsFactors = FALSE
    )
    dir <- tempfile("vcf")
    dir.create(dir)
    vcf <- convertCallsToVcf(asSiteTable(calls), "sites", vcfDir = dir)
    path <- file.path(dir, "sites.vcf")
    expect_s4_class(vcf, "CollapsedVCF")
    expect_true(file.exists(path))
    expect_equal(as.character(GenomicRanges::seqnames(vcf)), c("chr1", "chr1", "chr2"))
    expect_equal(GenomicRanges::start(vcf), c(100L, 300L, 50L))
    expect_equal(as.character(VariantAnnotation::ref(vcf)), c("A", "A", "C"))
    expect_equal(
        unname(as.character(unlist(VariantAnnotation::alt(vcf)))),
        c("G", "C", "G", "T")
    )
    expect_equal(
        VariantAnnotation::qual(vcf),
        round(c(-10 * log10(0.1), -10 * log10(0.3), -10 * log10(0.8)), 4)
    )
    expect_equal(VariantAnnotation::info(vcf)$MMsum, c(6L, 5L, 4L))
    body <- readLines(path)
    body <- body[!startsWith(body, "#")]
    expect_equal(length(body), 3L)
    expect_match(body[[1L]], "^chr1\t100\t")
    expect_true(any(grepl("MMsum=5", body)))
    bare <- convertCallsToVcf(asSiteTable(calls))
    expect_s4_class(bare, "CollapsedVCF")
    copied <- convertCallsToVcf(asSiteTable(calls), phred = FALSE)
    expect_equal(VariantAnnotation::qual(copied), c(0.9, 0.7, 0.2))
    unlink(dir, recursive = TRUE)
})

test_that("convertCallsToVcf can store a Phred quality", {
    calls <- data.frame(
        position = c("chr1:100", "chr1:200"),
        reference = c("A", "A"),
        A = c(10L, 10L),
        C = c(4L, 4L),
        G = 0L,
        T = 0L,
        ML_Prediction = c(0.9, 1),
        stringsAsFactors = FALSE
    )
    dir <- tempfile("phred")
    dir.create(dir)
    vcf <- convertCallsToVcf(asSiteTable(calls), "phred", vcfDir = dir, phred = TRUE)
    path <- file.path(dir, "phred.vcf")
    expect_equal(VariantAnnotation::qual(vcf), c(10, 100))
    body <- readLines(path)
    body <- body[!startsWith(body, "#")]
    expect_match(body[[1L]], "\t10\t")
    expect_match(body[[2L]], "\t100\t")
    expect_error(
        convertCallsToVcf(asSiteTable(calls), "bad", vcfDir = tempdir(), phred = "yes"),
        "phred"
    )
    calls$ML_Prediction <- c(0.9, 1.2)
    expect_error(
        convertCallsToVcf(asSiteTable(calls), "bad", vcfDir = tempdir(), phred = TRUE),
        "between 0 and 1"
    )
    unlink(path)
})

test_that("convertCallsToVcf stays available when VariantAnnotation is attached", {
    calls <- data.frame(
        position = c("chr1:100", "chr1:200"),
        reference = c("A", "C"),
        A = c(10L, 1L),
        C = c(0L, 12L),
        G = c(6L, 0L),
        T = c(0L, 0L),
        ML_Prediction = c(0.9, 0.2),
        stringsAsFactors = FALSE
    )
    calls <- asSiteTable(calls)
    library(VariantAnnotation)
    on.exit(detach("package:VariantAnnotation"), add = TRUE)
    expect_false("writeVcf" %in% getNamespaceExports("SNPSimulatoR"))
    expect_true(methods::isGeneric(
        "writeVcf",
        where = asNamespace("VariantAnnotation")
    ))
    vcf <- eval(bquote(convertCallsToVcf(.(calls))), envir = globalenv())
    expect_s4_class(vcf, "CollapsedVCF")
    expect_equal(length(vcf), 2L)
})

test_that("models reload and export one native file per caller", {
    sites <- toy_sites(30, 50)
    labels <- toy_labels(sites, 30)
    trained <- trainCallers(
        sites, labels,
        models = c("rpart", "xgboost", "nnet"),
        tune = FALSE,
        verbose = FALSE,
        seed = 1
    )
    dir <- tempfile("models")
    dir.create(dir)
    exportModels(trained, dir)
    expect_true(file.exists(file.path(dir, "rpart.rds")))
    expect_true(file.exists(file.path(dir, "xgboost.rds")))
    expect_true(file.exists(file.path(dir, "nnet.rds")))
    expect_false(file.exists(file.path(dir, "xgboost.json")))
    expect_s3_class(readRDS(file.path(dir, "rpart.rds")), "SNPModel")
    path <- file.path(dir, "nnet.rds")
    loaded <- loadModel(path)
    expect_s3_class(loaded, "SNPModel")
    original <- callSites(sites, trained$models$nnet)
    restored <- callSites(sites, loaded)
    expect_equal(
        site_meta(restored, "ML_Prediction"),
        site_meta(original, "ML_Prediction")
    )
    unlink(path)
    unlink(dir, recursive = TRUE)
})
