#' Read a frequency table or reject a BAM path
#'
#' @param data A data.frame or a path to a delimited frequency table
#' @return A data.frame with the pileup columns coerced to the expected types
#' @keywords internal
#' @noRd
.readPileup <- function(data) {
    if (is.character(data)) {
        if (length(data) != 1L) {
            stop("Pass one file path or a frequency table")
        }
        if (grepl("\\.bam$", data, ignore.case = TRUE)) {
            stop(
                "A BAM path is not a frequency table. ",
                "Build one with collectBasesPileup and pass that table here"
            )
        }
        if (!file.exists(data)) {
            stop("File not found: ", data)
        }
        data <- data.table::fread(data, data.table = FALSE)
    }
    .validatePileup(data)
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

#' Read SNP position labels
#'
#' @param target A data.frame or a path with a position column
#' @return A data.frame with character positions
#' @keywords internal
#' @noRd
.readTarget <- function(target) {
    if (is.character(target)) {
        if (length(target) != 1L || !file.exists(target)) {
            stop("Target file not found: ", target)
        }
        target <- data.table::fread(target, data.table = FALSE)
    }
    if (!is.data.frame(target)) {
        stop("Target labels must be a data.frame or a file path")
    }
    target <- as.data.frame(target, stringsAsFactors = FALSE)
    if (!"position" %in% colnames(target)) {
        stop("Target table must contain a position column")
    }
    target$position <- as.character(target$position)
    if (anyNA(target$position) || any(!nzchar(target$position))) {
        stop("Target positions must be non-empty strings")
    }
    rownames(target) <- NULL
    target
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
#' Pass a frequency table or its file path. Build that table from a BAM
#' file with \code{collectBasesPileup}.
#'
#' @param data A frequency table, or a file path to one. Columns are
#'     \code{position}, \code{reference}, \code{A}, \code{C}, \code{G} and
#'     \code{T}. \code{position} has the form \code{chrZ:coordinate}
#' @param target Optional SNP labels as a data.frame, or a file path to a
#'     table, with a \code{position} column. \code{NULL} skips the SNP count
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
#' summarisePileup(sites)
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
#' allele, so those labels are removed. The frequency table itself is left
#' unchanged. The attribute \code{n_dropped} on the returned table is the
#' number of removed labels.
#'
#' @param data A frequency table, or a file path to one
#' @param target SNP labels as a data.frame, or a file path to a table, with
#'     a \code{position} column
#' @return The target table without unsupported SNP positions. The attribute
#'     \code{n_dropped} is the number of removed labels
#' @examples
#' sites <- data.frame(
#'     position = c("chr1:10", "chr1:20"),
#'     reference = c("A", "C"),
#'     A = c(10L, 0L),
#'     C = c(0L, 9L),
#'     G = c(0L, 3L),
#'     T = c(0L, 0L),
#'     stringsAsFactors = FALSE
#' )
#' labels <- data.frame(
#'     position = c("chr1:10", "chr1:20"),
#'     stringsAsFactors = FALSE
#' )
#' dropUnsupportedSnps(sites, labels)
#' @export
dropUnsupportedSnps <- function(data, target) {
    data <- .readPileup(data)
    target <- .readTarget(target)
    depth <- .depthAndAlt(data)
    unsupported <- data$position[data$position %in% target$position &
        depth$alt == 0]
    kept <- target[!target$position %in% unsupported, , drop = FALSE]
    rownames(kept) <- NULL
    attr(kept, "n_dropped") <- length(unique(unsupported))
    kept
}
