#' Read a site table
#'
#' A data.frame or a file is accepted only by \code{asSiteTable}
#'
#' @param data A \code{RangedSummarizedExperiment} site table
#' @return A data.frame with the pileup columns coerced to the expected types
#' @keywords internal
#' @noRd
.readPileup <- function(data) {
    if (inherits(data, "BamFile") ||
        (is.character(data) && length(data) == 1L &&
            grepl("\\.bam$", data, ignore.case = TRUE))) {
        stop(
            "A BAM file is not a site table. ",
            "Build one with collectBasesPileup"
        )
    }
    if (inherits(data, "VCF")) {
        stop("A VCF is not a site count table")
    }
    if (!inherits(data, "SummarizedExperiment")) {
        stop(
            "Pass a site table from asSiteTable, collectBasesPileup, ",
            "simulateSites or callSites. ",
            "A data.frame or a file goes through asSiteTable"
        )
    }
    .validatePileup(.tableFromSites(data))
}

#' Check pileup columns and count values
#'
#' @param data A frequency table
#' @return The same table with reference and counts coerced
#' @keywords internal
#' @noRd
.validatePileup <- function(data) {
    if (!is.data.frame(data)) {
        stop("The frequency table must be a data.frame or a file path")
    }
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    missing <- setdiff(PILEUP_COLUMNS, colnames(data))
    if (length(missing) > 0L) {
        stop(
            "Frequency table must contain columns: ",
            paste(PILEUP_COLUMNS, collapse = ", ")
        )
    }
    data$position <- as.character(data$position)
    if (anyNA(data$position) || any(!nzchar(data$position))) {
        stop("position must be a non-empty string such as chr22:100")
    }
    data$reference <- toupper(as.character(data$reference))
    if (anyNA(data$reference) || any(!data$reference %in% BASES)) {
        stop("reference must be one of A, C, G, T")
    }
    for (col in BASES) {
        raw <- data[[col]]
        if (is.factor(raw)) {
            raw <- as.character(raw)
        }
        if (is.character(raw)) {
            if (anyNA(raw) || any(!grepl("^[0-9]+$", raw))) {
                stop(col, " must contain non-negative integer counts")
            }
            values <- as.numeric(raw)
        } else {
            values <- as.numeric(raw)
        }
        if (anyNA(values) || any(values < 0) || any(values != floor(values))) {
            stop(col, " must contain non-negative integer counts")
        }
        if (any(values > .Machine$integer.max)) {
            stop(col, " counts do not fit into an R integer")
        }
        data[[col]] <- as.integer(values)
    }
    rownames(data) <- NULL
    data
}

#' Read SNP positions
#'
#' @param target A GRanges of SNP sites
#' @return A data.frame with character positions
#' @keywords internal
#' @noRd
.readTarget <- function(target) {
    if (!inherits(target, "GRanges")) {
        stop("Target labels must be a GRanges of SNP positions")
    }
    data.frame(
        position = .positionKey(
            GenomicRanges::seqnames(target),
            GenomicRanges::start(target)
        ),
        stringsAsFactors = FALSE
    )
}

#' Split chr:coordinate labels
#'
#' @param position Character vector of genomic positions
#' @return A list with chromosome names and integer coordinates
#' @keywords internal
#' @noRd
.splitPosition <- function(position) {
    parts <- strsplit(position, ":", fixed = TRUE)
    chrom <- vapply(parts, function(p) p[[1L]], character(1))
    coord <- vapply(parts, function(p) {
        if (length(p) < 2L) NA_character_ else p[[2L]]
    }, character(1))
    ok <- !is.na(coord) & grepl("^[0-9]+$", coord)
    pos <- rep(NA_integer_, length(coord))
    pos[ok] <- as.integer(coord[ok])
    if (anyNA(pos)) {
        stop("position must look like chrZ:coordinate")
    }
    list(chrom = chrom, pos = pos)
}

#' Coverage and alternative-read counts
#'
#' @param data A validated frequency table
#' @return A list with total coverage, alternative counts and reference index
#' @keywords internal
#' @noRd
.depthAndAlt <- function(data) {
    counts <- as.matrix(data[, BASES])
    refIndex <- match(data$reference, BASES)
    refCount <- counts[cbind(seq_len(nrow(data)), refIndex)]
    total <- rowSums(counts)
    list(total = total, alt = total - refCount, refIndex = refIndex)
}

#' Summarise a read-count table
#'
#' Summarise site counts, depth and the share of sites with a non-reference
#' read on each chromosome.
#'
#' @details
#' The summary reports, for each chromosome, the number of sites, depth
#' quantiles and the fraction of sites that carry at least one non-reference
#' read. Pass \code{target} to also count labelled SNP positions.
#' \code{n_snp} is \code{NA} when \code{target} is missing.
#' Pass a site table from \code{asSiteTable}, \code{collectBasesPileup},
#' \code{simulateSites} or \code{callSites}. Build that table from a BAM
#' file with \code{collectBasesPileup}.
#'
#' @param data A site table from \code{asSiteTable}, \code{collectBasesPileup},
#'     \code{simulateSites} or \code{callSites}
#' @param target Optional SNP positions as a \code{GRanges}. \code{NULL}
#'     skips the SNP count
#' @return A data.frame with one row per chromosome. Columns are
#'     \code{chromosome}, \code{n_sites}, \code{n_snp}, \code{depth_min},
#'     \code{depth_q1}, \code{depth_median}, \code{depth_q3},
#'     \code{depth_max} and \code{alt_site_fraction}
#' @examples
#' sites <- data.frame(
#'     position = c("chr1:10", "chr1:20", "chr1:30"),
#'     reference = c("A", "C", "G"),
#'     A = c(20L, 1L, 0L),
#'     C = c(0L, 19L, 0L),
#'     G = c(0L, 0L, 8L),
#'     T = c(0L, 2L, 8L),
#'     stringsAsFactors = FALSE
#' )
#' summarisePileup(asSiteTable(sites))
#' @export
summarisePileup <- function(data, target = NULL) {
    data <- .readPileup(data)
    parts <- .splitPosition(data$position)
    depth <- .depthAndAlt(data)
    labelled <- NULL
    if (!is.null(target)) {
        labelled <- .readTarget(target)$position
    }
    second <- depth$alt > 0
    chroms <- unique(parts$chrom)
    rows <- lapply(chroms, function(chr) {
        idx <- parts$chrom == chr
        quant <- stats::quantile(
            depth$total[idx],
            probs = c(0, 0.25, 0.5, 0.75, 1),
            na.rm = TRUE,
            names = FALSE
        )
        nSnp <- NA_integer_
        if (!is.null(labelled)) {
            nSnp <- sum(data$position[idx] %in% labelled)
        }
        data.frame(
            chromosome = chr,
            n_sites = sum(idx),
            n_snp = nSnp,
            depth_min = quant[[1L]],
            depth_q1 = quant[[2L]],
            depth_median = quant[[3L]],
            depth_q3 = quant[[4L]],
            depth_max = quant[[5L]],
            alt_site_fraction = mean(second[idx]),
            stringsAsFactors = FALSE
        )
    })
    summary <- do.call(rbind, rows)
    rownames(summary) <- NULL
    summary
}

#' Drop SNP labels that have no alternative reads
#'
#' Drop labelled SNP positions whose non-reference count is zero.
#'
#' @details
#' A labelled site with no non-reference reads cannot support an alternative
#' allele, so those labels are removed. The site table itself is left
#' unchanged. \code{metadata(kept)$n_dropped} is the number of removed labels.
#'
#' @param data A site table from \code{asSiteTable}, \code{collectBasesPileup},
#'     \code{simulateSites} or \code{callSites}
#' @param target SNP positions as a \code{GRanges}
#' @return The \code{GRanges} of labels that still have an alternative read.
#'     \code{metadata(kept)$n_dropped} is the number of removed labels
#' @examples
#' sites <- asSiteTable(data.frame(
#'     position = c("chr1:10", "chr1:20"),
#'     reference = c("A", "C"),
#'     A = c(10L, 0L),
#'     C = c(0L, 9L),
#'     G = c(0L, 3L),
#'     T = c(0L, 0L),
#'     stringsAsFactors = FALSE
#' ))
#' labels <- GenomicRanges::GRanges(
#'     c("chr1", "chr1"),
#'     IRanges::IRanges(c(10L, 20L), width = 1L)
#' )
#' dropUnsupportedSnps(sites, labels)
#' @export
dropUnsupportedSnps <- function(data, target) {
    if (!inherits(target, "GRanges")) {
        stop("target must be a GRanges of SNP positions")
    }
    table <- .readPileup(data)
    labels <- .readTarget(target)$position
    depth <- .depthAndAlt(table)
    unsupported <- table$position[table$position %in% labels & depth$alt == 0]
    keys <- .positionKey(
        GenomicRanges::seqnames(target),
        GenomicRanges::start(target)
    )
    kept <- target[!keys %in% unique(unsupported)]
    S4Vectors::metadata(kept)$n_dropped <- length(unique(unsupported))
    kept
}
