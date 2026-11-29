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

test_that("callSites can return a probability or a label", {
    sites <- toy_sites(30, 50)
    labels <- toy_labels(sites, 30)
    trained <- trainCallers(
        sites, labels,
        models = "rpart", tune = FALSE, verbose = FALSE, seed = 1
    )
    probs <- callSites(sites, trained$models$rpart, probability = TRUE)
    classes <- callSites(sites, trained$models$rpart, probability = FALSE)
    expect_true(all(probs$ML_Prediction[1:30] > 0.5))
    expect_true(all(classes$ML_Prediction[1:30] == 1L))
})

test_that("writeVcf keeps alternative alleles and the score", {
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
    path <- writeVcf(calls, "sites", vcfDir = tempdir())
    lines <- readLines(path)
    body <- lines[!startsWith(lines, "#")]
    expect_equal(lines[[1L]], "##fileformat=VCFv4.0")
    expect_equal(length(body), 3L)
    expect_match(body[[1L]], "^chr1\t100\t")
    expect_match(body[[1L]], "\t0.9\t")
    expect_true(any(grepl("chr1\t300\t.*\tA\tC,G\t", body)))
    expect_true(any(grepl("MMsum=5;MM=2,3", body)))
    unlink(path)
})

test_that("writeVcf can store a Phred quality", {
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
    path <- writeVcf(calls, "phred", vcfDir = tempdir(), phred = TRUE)
    body <- readLines(path)
    body <- body[!startsWith(body, "#")]
    expect_match(body[[1L]], "\t10\t")
    expect_match(body[[2L]], "\t100\t")
    expect_error(
        writeVcf(calls, "bad", vcfDir = tempdir(), phred = "yes"),
        "phred"
    )
    calls$ML_Prediction <- c(0.9, 1.2)
    expect_error(
        writeVcf(calls, "bad", vcfDir = tempdir(), phred = TRUE),
        "between 0 and 1"
    )
    unlink(path)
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
    expect_equal(restored$ML_Prediction, original$ML_Prediction)
    unlink(path)
    unlink(dir, recursive = TRUE)
})
