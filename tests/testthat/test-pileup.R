test_that("feature extraction matches coverage and the alt fraction", {
    sites <- data.frame(
        position = c("chr1:1", "chr1:2", "chr1:3"),
        reference = c("A", "C", "G"),
        A = c(8L, 1L, 0L),
        C = c(1L, 9L, 0L),
        G = c(0L, 0L, 0L),
        T = c(0L, 0L, 0L),
        stringsAsFactors = FALSE
    )
    features <- extractFeatures(sites)
    expect_equal(features$total, c(9, 10, 0))
    expect_equal(features$x_sum_norm, c(1 / 9, 0.1, NA_real_))
    expect_equal(extractFeatures(sites, threads = 1L), features)
    expect_error(extractFeatures(sites, threads = 0), "threads")
})

test_that("a BAM path is refused", {
    expect_error(
        summarisePileup("sample.bam"),
        "collectBasesPileup"
    )
})

test_that("unsupported SNP labels are removed", {
    sites <- data.frame(
        position = c("chr1:10", "chr1:20"),
        reference = c("A", "C"),
        A = c(10L, 0L),
        C = c(0L, 9L),
        G = c(0L, 3L),
        T = c(0L, 0L),
        stringsAsFactors = FALSE
    )
    labels <- data.frame(
        position = c("chr1:10", "chr1:20"),
        stringsAsFactors = FALSE
    )
    kept <- dropUnsupportedSnps(sites, labels)
    expect_equal(kept$position, "chr1:20")
    expect_equal(attr(kept, "n_dropped"), 1L)
})

test_that("the summary reports depth and labelled SNPs", {
    sites <- data.frame(
        position = c("chr1:10", "chr1:20", "chr2:5"),
        reference = c("A", "C", "G"),
        A = c(10L, 0L, 0L),
        C = c(0L, 8L, 0L),
        G = c(0L, 2L, 4L),
        T = c(0L, 0L, 0L),
        stringsAsFactors = FALSE
    )
    labels <- data.frame(position = "chr1:20", stringsAsFactors = FALSE)
    summary <- summarisePileup(sites, labels)
    expect_equal(summary$chromosome, c("chr1", "chr2"))
    expect_equal(summary$n_sites, c(2L, 1L))
    expect_equal(summary$n_snp, c(1L, 0L))
})

test_that("the density plot is a ggplot", {
    sites <- toy_sites(5, 5)
    plot <- plotSnpDensity(sites, toy_labels(sites, 5), maxBins = 4)
    expect_s3_class(plot, "gg")
})

test_that("the bundled chr22 window has labelled and unsupported SNPs", {
    pileup <- system.file(
        "extdata", "chr22_pileup.txt",
        package = "SNPSimulatoR"
    )
    snp <- system.file(
        "extdata", "chr22_snp.txt",
        package = "SNPSimulatoR"
    )
    skip_if(pileup == "", "example pileup is not installed")
    summary <- summarisePileup(pileup, snp)
    expect_equal(summary$n_sites, 20000L)
    expect_gt(summary$n_snp, 0)
    kept <- dropUnsupportedSnps(pileup, snp)
    expect_gt(attr(kept, "n_dropped"), 0)
})

test_that("the bundled SNP sample is outside the window and has an alt read", {
    samplePath <- system.file(
        "extdata", "chr22_snp_sample.txt",
        package = "SNPSimulatoR"
    )
    windowPath <- system.file(
        "extdata", "chr22_pileup.txt",
        package = "SNPSimulatoR"
    )
    skip_if(samplePath == "", "SNP sample is not installed")
    sample <- data.table::fread(samplePath, data.table = FALSE)
    window <- data.table::fread(windowPath, select = "position", data.table = FALSE)
    expect_equal(nrow(sample), 2000L)
    expect_equal(length(unique(sample$position)), 2000L)
    expect_true(all(startsWith(sample$position, "chr22:")))
    expect_length(intersect(sample$position, window$position), 0L)
    refCount <- ifelse(
        sample$reference == "A", sample$A,
        ifelse(sample$reference == "C", sample$C,
            ifelse(sample$reference == "G", sample$G, sample$T)
        )
    )
    alt <- sample$A + sample$C + sample$G + sample$T - refCount
    expect_true(all(alt > 0))
})
