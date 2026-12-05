test_that("chromosome style follows canonical names and the prefix is added", {
    expect_false(SNPSimulatoR:::.chrPrefixFromNames(
        c("chrEBV", "10", "11", "22")
    ))
    expect_true(SNPSimulatoR:::.chrPrefixFromNames(
        c("HLA-DRB1", "chr1", "chr2", "chrX")
    ))
    expect_equal(
        SNPSimulatoR:::.alignSeqnames(c("22", "chrX", "M"), TRUE),
        c("chr22", "chrX", "chrM")
    )
    expect_equal(
        SNPSimulatoR:::.alignSeqnames(c("chr22", "X"), FALSE),
        c("22", "X")
    )
})

test_that("collectBasesPileup returns base assays and can write a CSV", {
    bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
    skip_if(!nzchar(bam))
    workDir <- tempfile("pileup")
    dir.create(workDir)
    file.copy(
        c(bam, paste0(bam, ".bai")),
        file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
    )
    bamPath <- file.path(workDir, "ex1.bam")
    link <- Rsamtools::BamFile(bamPath)
    info <- Rsamtools::seqinfo(link)
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- as.character(Seqinfo::seqnames(info))
    regions <- GenomicRanges::GRanges(
        seqnames = Seqinfo::seqnames(info),
        ranges = IRanges::IRanges(1, Seqinfo::seqlengths(info))
    )
    sites <- collectBasesPileup(
        bamFile = link,
        gr = regions,
        canChr = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 1,
        workDir = workDir
    )
    expect_s4_class(sites, "RangedSummarizedExperiment")
    expect_equal(SummarizedExperiment::assayNames(sites), c("A", "C", "G", "T"))
    expect_equal(colnames(sites), "ex1")
    expect_gt(nrow(sites), 0)
    expect_true(all(as.character(SummarizedExperiment::rowData(sites)$reference) == "A"))
    expect_false(file.exists(sub("\\.bam$", ".PileupResults.csv", bamPath)))
    parallel <- collectBasesPileup(
        bamFile = link,
        gr = regions,
        canChr = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 2,
        workDir = workDir
    )
    expect_equal(nrow(parallel), nrow(sites))
    for (base in c("A", "C", "G", "T")) {
        expect_equal(
            SummarizedExperiment::assay(parallel, base),
            SummarizedExperiment::assay(sites, base)
        )
    }
    csv <- file.path(workDir, "counts.csv")
    written <- collectBasesPileup(
        bamFile = bamPath,
        gr = "SeqInfo",
        canChr = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 1,
        file = csv,
        workDir = workDir
    )
    expect_true(file.exists(csv))
    expect_equal(nrow(written), nrow(sites))
    summary <- summarisePileup(sites)
    expect_equal(sum(summary$n_sites), nrow(sites))
    expect_error(
        collectBasesPileup(
            bamFile = "ex1.bam",
            gr = "SeqInfo",
            canChr = TRUE,
            genome = ref,
            threads = 1,
            workDir = workDir
        ),
        "No genomic ranges"
    )
    unlink(workDir, recursive = TRUE)
})
