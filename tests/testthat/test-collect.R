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

test_that("pileup rows sort by chromosome and collapse when counts agree", {
    rows <- list(data.frame(
        position = c("seq2:5", "seq1:20", "seq1:10", "chr1:3", "seq1:10"),
        reference = c("C", "A", "G", "T", "G"),
        A = c(0L, 2L, 1L, 0L, 1L),
        C = c(4L, 0L, 0L, 0L, 0L),
        G = c(0L, 0L, 3L, 0L, 3L),
        T = c(0L, 1L, 0L, 5L, 0L),
        stringsAsFactors = FALSE
    ))
    merged <- SNPSimulatoR:::.mergePileupTables(rows)
    expect_equal(
        merged$position,
        c("chr1:3", "seq1:10", "seq1:20", "seq2:5")
    )
    expect_equal(
        SNPSimulatoR:::.contigRank(c("chr2", "seq1", "chrX", "1", "MT")),
        c(2L, 10000L, 23L, 1L, 25L)
    )
    expect_equal(
        SNPSimulatoR:::.contigRank(
            c("seqA", "seqB", "chr1"),
            header = c("seqB", "seqA")
        ),
        c(1002L, 1001L, 1L)
    )
    headerOrder <- SNPSimulatoR:::.mergePileupTables(
        list(data.frame(
            position = c("seqA:1", "seqB:2", "seqA:3"),
            reference = c("A", "C", "A"),
            A = c(1L, 0L, 2L),
            C = c(0L, 4L, 0L),
            G = c(0L, 0L, 0L),
            T = c(0L, 0L, 0L),
            stringsAsFactors = FALSE
        )),
        header = c("seqB", "seqA")
    )
    expect_equal(headerOrder$position, c("seqB:2", "seqA:1", "seqA:3"))
    clash <- rows[[1L]]
    first <- which(clash$position == "seq1:10")[[1L]]
    clash$A[[first]] <- 9L
    expect_error(
        SNPSimulatoR:::.oneRowPerPosition(clash),
        "disagree"
    )
})

test_that("overlapping windows match at one and several threads", {
    bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
    skip_if(!nzchar(bam))
    workDir <- tempfile("pileup-overlap")
    dir.create(workDir)
    file.copy(
        c(bam, paste0(bam, ".bai")),
        file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
    )
    link <- Rsamtools::BamFile(file.path(workDir, "ex1.bam"))
    info <- Rsamtools::seqinfo(link)
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- as.character(Seqinfo::seqnames(info))
    windows <- unlist(GenomicRanges::GRangesList(lapply(
        Seqinfo::seqnames(info),
        function(seq) {
            n <- Seqinfo::seqlengths(info)[[as.character(seq)]]
            starts <- seq.int(1L, n, by = 75L)
            GenomicRanges::GRanges(
                seq,
                IRanges::IRanges(starts, pmin(starts + 149L, n))
            )
        }
    )), use.names = FALSE)
    pile <- function(threads) {
        collectBasesPileup(
            bamFile = link,
            gr = windows,
            canChr = FALSE,
            baseq = 0,
            mapq = 0,
            genome = ref,
            threads = threads,
            workDir = workDir
        )
    }
    # R CMD check allows at most two BiocParallel workers
    several <- if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) {
        2L
    } else {
        4L
    }
    one <- pile(1L)
    parallel <- pile(several)
    locus <- function(sites) {
        gr <- SummarizedExperiment::rowRanges(sites)
        paste(
            as.character(GenomicRanges::seqnames(gr)),
            GenomicRanges::start(gr),
            sep = ":"
        )
    }
    expect_gt(length(windows), length(Seqinfo::seqnames(info)))
    expect_equal(anyDuplicated(locus(one)), 0L)
    expect_identical(locus(one), locus(parallel))
    for (base in c("A", "C", "G", "T")) {
        expect_identical(
            SummarizedExperiment::assay(parallel, base),
            SummarizedExperiment::assay(one, base)
        )
    }
    expect_identical(
        as.character(SummarizedExperiment::rowData(parallel)$reference),
        as.character(SummarizedExperiment::rowData(one)$reference)
    )
    unlink(workDir, recursive = TRUE)
})

test_that("tiled ranges follow one range per contig", {
    bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
    skip_if(!nzchar(bam))
    workDir <- tempfile("pileup-tiles")
    dir.create(workDir)
    file.copy(
        c(bam, paste0(bam, ".bai")),
        file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
    )
    link <- Rsamtools::BamFile(file.path(workDir, "ex1.bam"))
    info <- Rsamtools::seqinfo(link)
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- as.character(Seqinfo::seqnames(info))
    whole <- GenomicRanges::GRanges(
        seqnames = Seqinfo::seqnames(info),
        ranges = IRanges::IRanges(1, Seqinfo::seqlengths(info))
    )
    tiles <- unlist(GenomicRanges::GRangesList(lapply(
        Seqinfo::seqnames(info),
        function(seq) {
            n <- Seqinfo::seqlengths(info)[[as.character(seq)]]
            starts <- seq.int(1L, n, by = 100L)
            GenomicRanges::GRanges(
                seq,
                IRanges::IRanges(starts, pmin(starts + 99L, n))
            )
        }
    )), use.names = FALSE)
    pile <- function(gr) {
        collectBasesPileup(
            bamFile = link,
            gr = gr,
            canChr = FALSE,
            baseq = 0,
            mapq = 0,
            genome = ref,
            threads = 1,
            workDir = workDir
        )
    }
    locus <- function(sites) {
        gr <- SummarizedExperiment::rowRanges(sites)
        paste(
            as.character(GenomicRanges::seqnames(gr)),
            GenomicRanges::start(gr),
            sep = ":"
        )
    }
    full <- pile(whole)
    tiled <- pile(tiles)
    expect_identical(locus(tiled), locus(full))
    for (base in c("A", "C", "G", "T")) {
        expect_identical(
            SummarizedExperiment::assay(tiled, base),
            SummarizedExperiment::assay(full, base)
        )
    }
    unlink(workDir, recursive = TRUE)
})
