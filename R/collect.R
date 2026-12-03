#' Load a BSgenome package by name
#'
#' @param genome Package name, or a genome object that is returned unchanged
#' @return A genome object that \code{.referenceBases} can read
#' @keywords internal
#' @noRd
.loadReferenceGenome <- function(genome) {
    if (!is.character(genome)) {
        return(genome)
    }
    if (length(genome) != 1L || !nzchar(genome)) {
        stop("genome must be one BSgenome package name or a sequence object")
    }
    if (!requireNamespace(genome, quietly = TRUE)) {
        stop(
            "Package ", genome, " is not installed. ",
            "Install it with BiocManager::install(\"", genome, "\")"
        )
    }
    get(genome, envir = asNamespace(genome))
}

#' Reference base at each genomic position
#'
#' A BSgenome object is read with \code{getSeq}. A named \code{DNAStringSet}
#' or a named character vector is indexed by chromosome name, which lets a
#' caller supply any reference without installing a genome package
#'
#' @param genome A BSgenome object, a package name, or named sequences
#' @param seqnames Chromosome names
#' @param pos Integer positions
#' @return A character vector of single bases
#' @keywords internal
#' @noRd
.referenceBases <- function(genome, seqnames, pos) {
    genome <- .loadReferenceGenome(genome)
    seqnames <- as.character(seqnames)
    pos <- as.integer(pos)
    if (methods::is(genome, "BSgenome")) {
        ranges <- GenomicRanges::GRanges(
            seqnames = seqnames,
            ranges = IRanges::IRanges(start = pos, end = pos)
        )
        return(as.character(BSgenome::getSeq(genome, ranges)))
    }
    sequences <- as.character(genome)
    if (is.null(names(sequences))) {
        stop("Reference sequences must be named by chromosome")
    }
    missing <- setdiff(unique(seqnames), names(sequences))
    if (length(missing) > 0L) {
        stop(
            "Reference sequences have no entry for: ",
            paste(missing, collapse = ", ")
        )
    }
    vapply(seq_along(pos), function(i) {
        substr(sequences[[seqnames[[i]]]], pos[[i]], pos[[i]])
    }, character(1))
}

#' Chromosome rank used to sort temporary pileup files
#'
#' @param filename Temporary file name \code{temp_stat_<seq>_<pos>.csv}
#' @return A list with numeric \code{chr} and \code{pos}
#' @keywords internal
#' @noRd
.extractChrPos <- function(filename) {
    hit <- regexec("^temp_stat_(.+)_([0-9]+)\\.csv$", filename)
    parts <- regmatches(filename, hit)[[1L]]
    if (length(parts) != 3L) {
        return(list(chr = Inf, pos = Inf))
    }
    chrom <- sub("^chr", "", parts[[2L]])
    rank <- if (grepl("^[0-9]+$", chrom)) as.numeric(chrom) else NA_real_
    if (is.na(rank)) {
        rank <- switch(chrom,
            X = 23,
            Y = 24,
            M = 25,
            MT = 25,
            100
        )
    }
    list(chr = rank, pos = as.numeric(parts[[3L]]))
}

#' Whether the BAM sequence names use a chr prefix
#'
#' @param bam_link A BamFile
#' @return Logical
#' @keywords internal
#' @noRd
.bamHasChrPrefix <- function(bam_link) {
    grepl(
        "chr",
        as.character(Seqinfo::seqnames(Rsamtools::seqinfo(bam_link)))[[1L]]
    )
}

#' Canonical chromosome names for the prefix style of a BAM file
#'
#' @param has_chr Logical, whether names start with chr
#' @return Character vector of chromosome names
#' @keywords internal
#' @noRd
.canonicalSeqnames <- function(has_chr) {
    base <- c(as.character(seq_len(22)), "X", "Y", "M", "MT")
    if (isTRUE(has_chr)) paste0("chr", base) else base
}

#' Keep canonical chromosomes
#'
#' @param regions data.frame with a \code{seqnames} column
#' @param bam_link A BamFile
#' @return The filtered data.frame
#' @keywords internal
#' @noRd
.filterCanonicalChromosomes <- function(regions, bam_link) {
    keep <- .canonicalSeqnames(.bamHasChrPrefix(bam_link))
    regions[regions$seqnames %in% keep, , drop = FALSE]
}

#' Genomic ranges to scan
#'
#' @param gr \code{SeqInfo} or a path to a region table
#' @param canChr Drop non-canonical chromosomes when \code{TRUE}
#' @param bam_link A BamFile
#' @param workDir Directory used to resolve a relative region file
#' @return A GRanges object
#' @keywords internal
#' @noRd
.buildPileupRegions <- function(gr, canChr, bam_link, workDir) {
    if (identical(gr, "SeqInfo")) {
        info <- Rsamtools::seqinfo(bam_link)
        regions <- data.frame(
            seqnames = as.character(Seqinfo::seqnames(info)),
            start = 1,
            end = as.numeric(Seqinfo::seqlengths(info)),
            stringsAsFactors = FALSE
        )
        if (any(!is.finite(regions$end) | regions$end < 1)) {
            stop(
                "The BAM header has no sequence lengths. ",
                "Pass gr as a region file"
            )
        }
    } else {
        path <- if (file.exists(gr)) gr else file.path(workDir, gr)
        if (!file.exists(path)) {
            stop("Region file not found: ", gr)
        }
        regions <- utils::read.table(
            path,
            sep = "\t",
            header = TRUE,
            quote = "\"",
            as.is = TRUE
        )
        needed <- c("seqnames", "start", "end")
        missing <- setdiff(needed, colnames(regions))
        if (length(missing) > 0L) {
            stop(
                "The region file needs columns: ",
                paste(needed, collapse = ", ")
            )
        }
        if (!.bamHasChrPrefix(bam_link)) {
            regions$seqnames <- sub("^chr", "", regions$seqnames)
        }
    }
    if (isTRUE(canChr)) {
        regions <- .filterCanonicalChromosomes(regions, bam_link)
    }
    if (nrow(regions) == 0L) {
        stop("No genomic ranges remain after filtering")
    }
    rownames(regions) <- NULL
    GenomicRanges::makeGRangesFromDataFrame(regions)
}

#' Collapse pileup records to one row per position
#'
#' @param pileup_data data.frame returned by \code{Rsamtools::pileup}
#' @return A data.table with position, sequence, coordinate and base counts
#' @keywords internal
#' @noRd
.summarizePileupCounts <- function(pileup_data) {
    empty <- data.table::data.table(
        position = character(),
        seqnames = character(),
        pos = integer(),
        reference = character(),
        A = integer(),
        C = integer(),
        G = integer(),
        T = integer()
    )
    if (is.null(pileup_data) || nrow(pileup_data) == 0L) {
        return(empty)
    }
    dt <- data.table::as.data.table(pileup_data)
    dt <- dt[dt$nucleotide %in% BASES]
    if (nrow(dt) == 0L) {
        return(empty)
    }
    dt$position <- paste(dt$seqnames, dt$pos, sep = ":")
    wide <- data.table::dcast(
        dt,
        position + seqnames + pos ~ nucleotide,
        value.var = "count",
        fill = 0,
        fun.aggregate = sum
    )
    for (base in BASES) {
        if (!base %in% names(wide)) {
            wide[[base]] <- 0L
        }
    }
    wide$reference <- NA_character_
    wide[, c(
        "position", "seqnames", "pos", "reference", "A", "C", "G", "T"
    ), with = FALSE]
}

#' Fill the reference column and drop the helper coordinates
#'
#' @param temp_stat Table from \code{.summarizePileupCounts}
#' @param genome Genome object or package name
#' @return The table with a reference base and without \code{seqnames} or
#'     \code{pos}
#' @keywords internal
#' @noRd
.assignReferenceNucleotides <- function(temp_stat, genome) {
    if (nrow(temp_stat) == 0L) {
        return(temp_stat)
    }
    temp_stat$reference <- .referenceBases(
        genome, temp_stat$seqnames, temp_stat$pos
    )
    temp_stat$seqnames <- NULL
    temp_stat$pos <- NULL
    temp_stat
}

#' Write one chunk of pileup counts
#'
#' @param temp_stat Count table that still has a \code{position} column
#' @param tmpDir Directory for the chunk
#' @return Invisible NULL
#' @keywords internal
#' @noRd
.writePileupChunk <- function(temp_stat, tmpDir) {
    label <- gsub(":", "_", temp_stat$position[[1L]], fixed = TRUE)
    data.table::fwrite(
        temp_stat,
        file.path(tmpDir, paste0("temp_stat_", label, ".csv"))
    )
    invisible(NULL)
}

#' Pile up one genomic range and write a temporary table
#'
#' @param i Range index
#' @param GRs Genomic ranges
#' @param bam_link BamFile
#' @param depth Maximum pileup depth
#' @param baseq Minimum base quality
#' @param mapq Minimum mapping quality
#' @param coverage Minimum total count, or NULL
#' @param genome Genome object
#' @param tmpDir Temporary directory
#' @param summarize Function that aggregates pileup records
#' @param assign_reference Function that adds the reference base
#' @param write_chunk Function that writes the chunk
#' @return NULL
#' @keywords internal
#' @noRd
.computePileupChunk <- function(
    i, GRs, bam_link, depth, baseq, mapq, coverage, genome, tmpDir,
    summarize, assign_reference, write_chunk
) {
    chunk <- GRs[i]
    pileup_data <- Rsamtools::pileup(
        file = bam_link,
        scanBamParam = Rsamtools::ScanBamParam(which = chunk),
        pileupParam = Rsamtools::PileupParam(
            max_depth = depth,
            min_base_quality = baseq,
            min_mapq = mapq,
            distinguish_strands = FALSE,
            include_deletions = FALSE,
            include_insertions = FALSE
        )
    )
    temp_stat <- summarize(pileup_data)
    if (!is.null(coverage) && nrow(temp_stat) > 0L) {
        depth_ok <- rowSums(
            as.matrix(temp_stat[, BASES, with = FALSE])
        ) >= coverage
        temp_stat <- temp_stat[depth_ok]
    }
    temp_stat <- assign_reference(temp_stat, genome)
    if (nrow(temp_stat) > 0L) {
        temp_stat <- temp_stat[toupper(temp_stat$reference) %in% BASES]
        temp_stat$reference <- toupper(temp_stat$reference)
    }
    if (nrow(temp_stat) > 0L) {
        write_chunk(temp_stat, tmpDir)
    }
    NULL
}

#' Scan ranges on one process or on a PSOCK cluster
#'
#' @param threads Number of workers
#' @param ... Arguments passed to \code{bplapply}
#' @return The list returned by \code{bplapply}
#' @keywords internal
#' @noRd
.runPileupInParallel <- function(threads, ...) {
    bpparam <- if (threads <= 1L) {
        BiocParallel::SerialParam()
    } else {
        BiocParallel::SnowParam(
            workers = threads,
            exportglobals = FALSE,
            stop.on.error = TRUE
        )
    }
    BiocParallel::bplapply(..., BPPARAM = bpparam)
}

#' Merge chunk files into one CSV
#'
#' @param tmpDir Directory of \code{temp_stat_*.csv} files
#' @param bam Full path of the BAM file
#' @param postfix Optional name inserted before \code{.csv}
#' @return The CSV path
#' @keywords internal
#' @noRd
.consolidatePileupResults <- function(tmpDir, bam, postfix) {
    files <- list.files(tmpDir, pattern = "^temp_stat.*\\.csv$")
    if (length(files) == 0L) {
        stop("No pileup positions were written. Relax coverage, baseq or mapq")
    }
    info <- lapply(files, function(file) {
        parsed <- .extractChrPos(file)
        data.frame(
            file = file, chr = parsed$chr, pos = parsed$pos,
            stringsAsFactors = FALSE
        )
    })
    info <- do.call(rbind, info)
    info <- info[order(info$chr, info$pos), , drop = FALSE]
    if (is.null(postfix) || !nzchar(postfix)) {
        postfix <- "PileupResults"
    }
    csv_file <- paste0(
        sub("\\.bam$", "", bam, ignore.case = TRUE), ".", postfix, ".csv"
    )
    if (file.exists(csv_file)) {
        file.remove(csv_file)
    }
    for (file in info$file) {
        full_path <- file.path(tmpDir, file)
        chunk <- data.table::fread(full_path, data.table = FALSE)
        data.table::fwrite(
            chunk,
            csv_file,
            append = file.exists(csv_file),
            col.names = !file.exists(csv_file)
        )
        file.remove(full_path)
    }
    merged <- data.table::fread(csv_file)
    merged <- merged[!duplicated(merged)]
    data.table::fwrite(merged, csv_file)
    csv_file
}

#' Resolve the BAM path without changing the working directory
#'
#' @param bamFile File name or absolute path
#' @param bamDir Directory relative to \code{workDir}, or NULL
#' @param workDir Working directory
#' @return The absolute BAM path
#' @keywords internal
#' @noRd
.resolveBamPath <- function(bamFile, bamDir, workDir) {
    absolute <- grepl("^[A-Za-z]:[/\\\\]", bamFile) ||
        startsWith(bamFile, "/") ||
        startsWith(bamFile, "\\")
    if (absolute) {
        bam <- bamFile
    } else {
        root <- if (is.null(bamDir)) workDir else file.path(workDir, bamDir)
        bam <- file.path(root, bamFile)
    }
    if (!file.exists(bam)) {
        stop("BAM file not found: ", bam)
    }
    normalizePath(bam, winslash = "/", mustWork = TRUE)
}


#' Check the controls of a pileup collection
#'
#' @param bamFile BAM file name or path
#' @param threads Number of workers
#' @param depth Maximum pileup depth
#' @param baseq Minimum base quality
#' @param mapq Minimum mapping quality
#' @param coverage Minimum coverage, or NULL
#' @return \code{threads} as an integer
#' @keywords internal
#' @noRd
.checkPileupArgs <- function(bamFile, threads, depth, baseq, mapq, coverage) {
    if (!is.character(bamFile) || length(bamFile) != 1L || !nzchar(bamFile)) {
        stop("bamFile must be one BAM file name or path")
    }
    if (!is.numeric(threads) || length(threads) != 1L || threads < 1) {
        stop("threads must be a positive number")
    }
    if (!is.numeric(depth) || length(depth) != 1L || depth < 1) {
        stop("depth must be a positive number")
    }
    if (!is.numeric(baseq) || length(baseq) != 1L || baseq < 0) {
        stop("baseq must be a non-negative number")
    }
    if (!is.numeric(mapq) || length(mapq) != 1L || mapq < 0) {
        stop("mapq must be a non-negative number")
    }
    if (!is.null(coverage) && (
        !is.numeric(coverage) || length(coverage) != 1L || coverage < 0
    )) {
        stop("coverage must be a non-negative number or NULL")
    }
    as.integer(threads)
}

#' Count A, C, G and T coverage in a BAM file
#'
#' Count A, C, G and T read coverage at piled positions and write the counts
#' to a CSV file.
#'
#' @details
#' Alignments in \code{bamFile} are piled up.
#' \code{gr = "SeqInfo"} uses every contig in the BAM header.
#' Any other value of \code{gr} is a tab-separated region file with columns
#' \code{seqnames}, \code{start} and \code{end}.
#'
#' A position is kept when it passes the base-quality, mapping-quality and
#' coverage filters. Each kept position is one row of the table.
#' The columns are \code{position}, \code{reference}, \code{A}, \code{C},
#' \code{G} and \code{T}. The last four columns are nucleotide counts.
#'
#' The table is written as a CSV file in the same directory as the BAM file.
#' The function returns that file path. The value is invisible, so assign
#' the path or pass the call to \code{print}.
#' Pass the returned path to \code{summarisePileup}, \code{fitSimulation} or
#' \code{callSites}.
#'
#' \code{genome} is the name of a BSgenome package, a BSgenome object, or any
#' named set of sequences whose names match the BAM contigs.
#' Canonical chromosomes are 1-22, X, Y, M and MT, with or without a
#' \code{chr} prefix.
#' Set \code{canChr = FALSE} to keep every contig in the header.
#'
#' @param bamDir Directory of the BAM file, relative to \code{workDir}.
#'     The file is read from \code{file.path(workDir, bamDir, bamFile)}.
#'     \code{NULL} reads the file from \code{workDir}.
#'     This argument is not used when \code{bamFile} is an absolute path
#' @param bamFile File name of the BAM file.
#'     A file name is resolved from \code{workDir} and \code{bamDir}.
#'     An absolute path names the file directly, and then \code{workDir} and
#'     \code{bamDir} are not used to find it
#' @param gr \code{"SeqInfo"} uses every contig in the BAM header.
#'     Any other string is the file path of a region file.
#'     A relative path is resolved from \code{workDir}.
#'     An absolute path is used as given
#' @param canChr Drop contigs outside the canonical chromosome set when
#'     \code{TRUE}. Default is \code{TRUE}
#' @param depth Maximum overlapping alignments at one position. Default is
#'     \code{1e6}
#' @param baseq Minimum base quality. Default is 20
#' @param mapq Minimum mapping quality. Default is 20
#' @param coverage Minimum sum of the A, C, G and T nucleotide counts.
#'     \code{NULL} keeps every piled position
#' @param genome BSgenome package name, a BSgenome object, or named reference
#'     sequences. Default is \code{BSgenome.Hsapiens.UCSC.hg38}
#' @param tmpDir Directory for chunk files. Default is \code{tempdir}
#' @param postfix Text inserted before the \code{.csv} extension. \code{NULL}
#'     uses \code{PileupResults}
#' @param threads Workers for the pileup. Default is 1, which stays in the
#'     current process. A larger value uses a PSOCK cluster and needs this
#'     package to be installed
#' @param workDir Directory used to resolve a relative BAM file name and a
#'     relative region file. \code{NULL} uses the current directory
#' @return The file path of the written CSV. The value is invisible, so
#'     assign it or pass it to \code{print} to see the path
#' @examples
#' bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
#' if (nzchar(bam)) {
#'     workDir <- tempfile("pileup")
#'     dir.create(workDir)
#'     file.copy(
#'         c(bam, paste0(bam, ".bai")),
#'         file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
#'     )
#'     info <- Rsamtools::seqinfo(Rsamtools::BamFile(
#'         file.path(workDir, "ex1.bam")
#'     ))
#'     ref <- Biostrings::DNAStringSet(vapply(
#'         Seqinfo::seqlengths(info),
#'         function(n) paste(rep("A", n), collapse = ""),
#'         character(1)
#'     ))
#'     names(ref) <- Seqinfo::seqnames(info)
#'     collectBasesPileup(
#'         bamFile = "ex1.bam",
#'         gr = "SeqInfo",
#'         canChr = FALSE,
#'         baseq = 0,
#'         mapq = 0,
#'         genome = ref,
#'         threads = 1,
#'         postfix = "example",
#'         workDir = workDir
#'     )
#' }
#' @export
collectBasesPileup <- function(bamDir = NULL,
    bamFile,
    gr = "SeqInfo",
    canChr = TRUE,
    depth = 1e6,
    baseq = 20,
    mapq = 20,
    coverage = NULL,
    genome = "BSgenome.Hsapiens.UCSC.hg38",
    tmpDir = tempdir(),
    postfix = NULL,
    threads = 1L,
    workDir = NULL) {
    if (is.null(workDir)) {
        workDir <- getwd()
    }
    threads <- .checkPileupArgs(bamFile, threads, depth, baseq, mapq, coverage)
    bam <- .resolveBamPath(bamFile, bamDir, workDir)
    bam_link <- Rsamtools::BamFile(bam)
    regions <- .buildPileupRegions(gr, canChr, bam_link, workDir)
    genome_obj <- .loadReferenceGenome(genome)
    run_tmp <- tempfile(pattern = "SNPSimulatoR_pileup_", tmpdir = tmpDir)
    dir.create(run_tmp, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(run_tmp, recursive = TRUE), add = TRUE)
    .runPileupInParallel(
        threads = threads,
        X = seq_along(regions),
        FUN = .computePileupChunk,
        GRs = regions,
        bam_link = bam_link,
        depth = depth,
        baseq = baseq,
        mapq = mapq,
        coverage = coverage,
        genome = genome_obj,
        tmpDir = run_tmp,
        summarize = .summarizePileupCounts,
        assign_reference = .assignReferenceNucleotides,
        write_chunk = .writePileupChunk
    )
    invisible(.consolidatePileupResults(run_tmp, bam, postfix))
}
