#' Sample name stored on a one-column site table
#'
#' @param data Object passed by the user
#' @return A length-one character name
#' @keywords internal
#' @noRd
.sampleName <- function(data) {
    if (inherits(data, "SummarizedExperiment") && ncol(data) == 1L) {
        name <- colnames(data)
        if (length(name) == 1L && nzchar(name)) {
            return(name)
        }
    }
    "sample"
}

#' Build a position key from genomic coordinates
#'
#' @param seqnames Chromosome names
#' @param pos Positions
#' @return Character vector \code{seqname:pos}
#' @keywords internal
#' @noRd
.positionKey <- function(seqnames, pos) {
    paste(as.character(seqnames), as.integer(pos), sep = ":")
}

#' Add a position column when the table already has coordinates
#'
#' @param data A data.frame
#' @return The same table, with \code{position} when it can be derived
#' @keywords internal
#' @noRd
.withPosition <- function(data) {
    if (!"position" %in% colnames(data) &&
        all(c("seqnames", "start") %in% colnames(data))) {
        data$position <- .positionKey(data$seqnames, data$start)
    }
    data
}

#' Pull one base assay out of a site table
#'
#' Four assays named A, C, G and T are the stored form. A single
#' \code{counts} assay with those column names is accepted as well
#'
#' @param sites A SummarizedExperiment
#' @param base One of A, C, G, T
#' @return An integer vector
#' @keywords internal
#' @noRd
.assayBase <- function(sites, base) {
    names <- SummarizedExperiment::assayNames(sites)
    if (base %in% names) {
        column <- SummarizedExperiment::assay(sites, base)
        if (ncol(column) != 1L) {
            stop("Each base assay must have one sample column")
        }
        return(as.integer(column[, 1L]))
    }
    if ("counts" %in% names) {
        column <- SummarizedExperiment::assay(sites, "counts")
        if (base %in% colnames(column)) {
            return(as.integer(column[, base]))
        }
    }
    stop(
        "Site table needs assays A, C, G and T, ",
        "or a counts assay with those columns"
    )
}

#' Frequency table from a RangedSummarizedExperiment
#'
#' @param sites Site table
#' @return A data.frame with \code{position} and the base counts
#' @keywords internal
#' @noRd
.tableFromSites <- function(sites) {
    if (ncol(sites) != 1L) {
        stop("Site table must contain one sample")
    }
    ranges <- SummarizedExperiment::rowRanges(sites)
    reference <- SummarizedExperiment::rowData(sites)$reference
    if (is.null(reference)) {
        stop("Site table rowData needs a reference column")
    }
    extra <- as.data.frame(
        SummarizedExperiment::rowData(sites),
        stringsAsFactors = FALSE
    )
    extra$reference <- NULL
    data <- data.frame(
        position = .positionKey(
            GenomicRanges::seqnames(ranges),
            GenomicRanges::start(ranges)
        ),
        reference = as.character(reference),
        stringsAsFactors = FALSE
    )
    for (base in BASES) {
        data[[base]] <- .assayBase(sites, base)
    }
    if (ncol(extra) > 0L) {
        data <- cbind(data, extra, stringsAsFactors = FALSE)
    }
    rownames(data) <- NULL
    data
}

#' GRanges of SNP positions
#'
#' @param position Character positions \code{seqname:coordinate}
#' @return A GRanges of width 1
#' @keywords internal
#' @noRd
.grangesFromPositions <- function(position) {
    if (length(position) == 0L) {
        return(GenomicRanges::GRanges())
    }
    parts <- .splitPosition(position)
    GenomicRanges::GRanges(
        seqnames = parts$chrom,
        ranges = IRanges::IRanges(start = parts$pos, width = 1L)
    )
}

#' Build a site table from a table or a file
#'
#' \code{asSiteTable} is the entry point for a data.frame or a count file.
#' Every other function expects the \code{RangedSummarizedExperiment}
#' this constructor returns.
#'
#' @details
#' \code{data} is a data.frame or a path to a delimited table with columns
#' \code{position}, \code{reference}, \code{A}, \code{C}, \code{G} and
#' \code{T}. \code{position} has the form \code{chrZ:coordinate}. A table
#' may use \code{seqnames} and \code{start} instead of \code{position}.
#' An existing site table is returned in the same shape.
#' \code{collectBasesPileup}, \code{callSites} and \code{simulateSites}
#' already return this object, so they do not need \code{asSiteTable}.
#'
#' @param data A data.frame, a file path, or a site table
#' @param sample Sample name used as the single column name. Ignored when
#'     \code{data} is already a one-sample site table. Default is
#'     \code{sample}
#' @return A \code{RangedSummarizedExperiment} with assays \code{A},
#'     \code{C}, \code{G} and \code{T}
#' @examples
#' sites <- data.frame(
#'     position = c("chr1:1", "chr1:2"),
#'     reference = c("A", "C"),
#'     A = c(8L, 1L),
#'     C = c(1L, 9L),
#'     G = c(0L, 0L),
#'     T = c(0L, 0L),
#'     stringsAsFactors = FALSE
#' )
#' asSiteTable(sites)
#' @export
asSiteTable <- function(data, sample = "sample") {
    if (inherits(data, "VCF")) {
        stop("A VCF is not a site count table")
    }
    if (inherits(data, "SummarizedExperiment")) {
        return(.asSites(.tableFromSites(data), sample = .sampleName(data)))
    }
    if (is.character(data)) {
        if (length(data) != 1L || !file.exists(data)) {
            stop("Count file not found: ", data)
        }
        if (grepl("\\.bam$", data, ignore.case = TRUE)) {
            stop(
                "A BAM file is not a count table. ",
                "Build one with collectBasesPileup"
            )
        }
        data <- data.table::fread(data, data.table = FALSE)
    } else if (!is.data.frame(data)) {
        stop("asSiteTable accepts a data.frame, a file path, or a site table")
    }
    .asSites(.validatePileup(.withPosition(data)), sample = sample)
}

#' Wrap a frequency table as a one-sample site table
#'
#' @param data A validated frequency table
#' @param sample Column name
#' @return A RangedSummarizedExperiment
#' @keywords internal
#' @noRd
.asSites <- function(data, sample = "sample") {
    data <- .validatePileup(data)
    if (length(sample) != 1L || !nzchar(sample)) {
        stop("sample must be one non-empty name")
    }
    sample <- as.character(sample)
    parts <- .splitPosition(data$position)
    assays <- lapply(BASES, function(base) {
        matrix(
            data[[base]],
            ncol = 1L,
            dimnames = list(NULL, sample)
        )
    })
    names(assays) <- BASES
    extra <- setdiff(colnames(data), PILEUP_COLUMNS)
    rowData <- S4Vectors::DataFrame(
        reference = Biostrings::DNAStringSet(data$reference)
    )
    if (length(extra) > 0L) {
        rowData <- cbind(
            rowData,
            S4Vectors::DataFrame(data[, extra, drop = FALSE])
        )
    }
    ranges <- GenomicRanges::GRanges(
        seqnames = parts$chrom,
        ranges = IRanges::IRanges(start = parts$pos, width = 1L)
    )
    if (!anyDuplicated(data$position)) {
        names(ranges) <- data$position
    }
    sites <- SummarizedExperiment::SummarizedExperiment(
        assays = assays,
        rowRanges = ranges,
        colData = S4Vectors::DataFrame(row.names = sample)
    )
    SummarizedExperiment::rowData(sites) <- rowData
    sites
}
