test_that("a reference index outside ACGT yields missing channels", {
    missing <- SNPSimulatoR:::extract_channels_cpp(
        1L, 2L, 3L, 4L, 9L, threads = 1L
    )
    expect_true(all(is.na(missing[1, ])))
    kept <- SNPSimulatoR:::extract_channels_cpp(
        1L, 2L, 3L, 4L, 0L, threads = 1L
    )
    expect_equal(as.numeric(kept[1, ]), c(1, 4, 3, 2))
})
