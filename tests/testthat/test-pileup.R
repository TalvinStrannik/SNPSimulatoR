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
    features <- extractFeatures(asSiteTable(sites))
    expect_equal(features$total, c(9, 10, 0))
    expect_equal(features$x_sum_norm, c(1 / 9, 0.1, NA_real_))
    expect_equal(extractFeatures(asSiteTable(sites), threads = 1L), features)
    expect_error(extractFeatures(asSiteTable(sites), threads = 0), "threads")
    expect_error(extractFeatures(sites), "asSiteTable")
    ranged <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr1", "chr1"),
        ranges = IRanges::IRanges(c(1L, 2L, 3L), width = 1L)
    )
    expect_error(extractFeatures(ranged), "asSiteTable")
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
    sites <- asSiteTable(sites)
    labels <- GenomicRanges::GRanges(
        c("chr1", "chr1"),
        IRanges::IRanges(c(10L, 20L), width = 1L)
    )
    kept <- dropUnsupportedSnps(sites, labels)
    expect_equal(
        paste0(GenomicRanges::seqnames(kept), ":", GenomicRanges::start(kept)),
        "chr1:20"
    )
    expect_equal(S4Vectors::metadata(kept)$n_dropped, 1L)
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
    sites <- asSiteTable(sites)
    labels <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(20L, width = 1L)
    )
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

test_that("empty density bins stay open", {
    sites <- data.frame(
        position = c("chr1:1", "chr1:10001"),
        reference = c("A", "A"),
        A = c(20L, 30L),
        C = c(0L, 0L),
        G = c(0L, 0L),
        T = c(0L, 0L),
        stringsAsFactors = FALSE
    )
    plot <- plotSnpDensity(asSiteTable(sites), maxBins = 5)
    built <- ggplot2::ggplot_build(plot)
    rects <- Filter(
        function(layer) inherits(layer$geom, "GeomRect"),
        plot$layers
    )
    expect_length(rects, 1L)
    expect_true(anyNA(built$data[[2L]]$y))
})

test_that("the chromosome 22 window has labelled and unsupported SNPs", {
    data(chr22Pileup, package = "SNPSimulatoR")
    data(chr22Snps, package = "SNPSimulatoR")
    summary <- summarisePileup(chr22Pileup, chr22Snps)
    expect_equal(summary$n_sites, 20000L)
    expect_gt(summary$n_snp, 0)
    kept <- dropUnsupportedSnps(chr22Pileup, chr22Snps)
    expect_gt(S4Vectors::metadata(kept)$n_dropped, 0)
})

test_that("the chromosome 22 SNP sample is outside the window", {
    data(chr22SnpSample, package = "SNPSimulatoR")
    data(chr22Pileup, package = "SNPSimulatoR")
    sampleRanges <- SummarizedExperiment::rowRanges(chr22SnpSample)
    windowRanges <- SummarizedExperiment::rowRanges(chr22Pileup)
    sampleAt <- paste0(
        GenomicRanges::seqnames(sampleRanges), ":",
        GenomicRanges::start(sampleRanges)
    )
    windowAt <- paste0(
        GenomicRanges::seqnames(windowRanges), ":",
        GenomicRanges::start(windowRanges)
    )
    expect_equal(nrow(chr22SnpSample), 4000L)
    expect_equal(length(unique(sampleAt)), 4000L)
    expect_true(all(startsWith(sampleAt, "chr22:")))
    expect_length(intersect(sampleAt, windowAt), 0L)
    reference <- as.character(
        SummarizedExperiment::rowData(chr22SnpSample)$reference
    )
    refCount <- site_base(chr22SnpSample, "A")
    refCount[reference == "C"] <- site_base(chr22SnpSample, "C")[reference == "C"]
    refCount[reference == "G"] <- site_base(chr22SnpSample, "G")[reference == "G"]
    refCount[reference == "T"] <- site_base(chr22SnpSample, "T")[reference == "T"]
    alt <- site_base(chr22SnpSample, "A") + site_base(chr22SnpSample, "C") +
        site_base(chr22SnpSample, "G") + site_base(chr22SnpSample, "T") - refCount
    expect_true(all(alt > 0))
})
