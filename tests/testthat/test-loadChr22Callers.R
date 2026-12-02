test_that("chromosome 22 callers score the bundled window", {
    models <- loadChr22Callers()
    expect_named(models, SUPPORTED_ML_MODELS)
    for (name in SUPPORTED_ML_MODELS) {
        expect_s3_class(models[[name]], "SNPModel")
        expect_equal(models[[name]]$model, name)
        expect_equal(
            models[[name]]$features,
            c("x_sum_norm", "total")
        )
        expect_equal(models[[name]]$threshold, 0.5)
    }
    expect_equal(loadChr22Callers("rand_forest")$parameters$nodesize, 300L)
    pileup <- system.file(
        "extdata", "chr22_pileup.txt",
        package = "SNPSimulatoR"
    )
    for (name in SUPPORTED_ML_MODELS) {
        scores <- callSites(pileup, models[[name]], probability = TRUE)
        expect_equal(nrow(scores), 20000L)
        expect_true(all(scores$ML_Prediction >= 0))
        expect_true(all(scores$ML_Prediction <= 1))
    }
    expect_error(loadChr22Callers("ctree"), "Unknown models")
})
