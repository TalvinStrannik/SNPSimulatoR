test_that("collectBasesPileup writes A C G T counts from a BAM file", {
    bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
    skip_if(!nzchar(bam))
    workDir <- tempfile("pileup")
    dir.create(workDir)
    file.copy(
        c(bam, paste0(bam, ".bai")),
        file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
    )
    bamPath <- file.path(workDir, "ex1.bam")
    info <- Rsamtools::seqinfo(Rsamtools::BamFile(bamPath))
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- as.character(Seqinfo::seqnames(info))
    csv <- collectBasesPileup(
        bamFile = "ex1.bam",
        gr = "SeqInfo",
        canChr = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 1,
        postfix = "example",
        workDir = workDir
    )
    expect_true(file.exists(csv))
    counts <- data.table::fread(csv, data.table = FALSE)
    expect_true(all(PILEUP_COLUMNS %in% colnames(counts)))
    expect_gt(nrow(counts), 0)
    expect_true(all(counts$reference == "A"))
    summary <- summarisePileup(csv)
    expect_equal(sum(summary$n_sites), nrow(counts))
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
