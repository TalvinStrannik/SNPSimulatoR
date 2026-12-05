utils::globalVariables(c(
    "reference", "DP", "score", "ALT", "MM", "position"
))

#' Rank chromosomes in VCF coordinate order
#'
#' @param chrom Character vector of chromosome names
#' @return An integer sort key
#' @keywords internal
#' @noRd
.vcfChromRank <- function(chrom) {
    bare <- sub("^chr", "", as.character(chrom))
    rank <- rep(NA_integer_, length(bare))
    numeric <- grepl("^[0-9]+$", bare)
    rank[numeric] <- as.integer(bare[numeric])
    rank[bare == "X"] <- 23L
    rank[bare == "Y"] <- 24L
    rank[bare %in% c("M", "MT")] <- 25L
    unknown <- is.na(rank)
    if (any(unknown)) {
        extra <- bare[unknown]
        rank[unknown] <- 100L + as.integer(
            factor(extra, levels = unique(extra))
        )
    }
    rank
}

#' Validate a scored call table
#'
#' @param calls A data.frame or a path
#' @param score Name of the score column
#' @return A validated data.frame
#' @keywords internal
#' @noRd
.asCallTable <- function(calls, score) {
    if (is.character(calls)) {
        if (length(calls) != 1L || !file.exists(calls)) {
            stop("Call table not found: ", calls)
        }
        calls <- data.table::fread(calls, data.table = FALSE)
    }
    calls <- .validatePileup(calls)
    if (length(score) != 1L || !score %in% colnames(calls)) {
        stop("Call table must contain a score column named ", score)
    }
    calls
}

#' Empty VCF body
#'
#' @return A zero-row data.frame with the VCF columns
#' @keywords internal
#' @noRd
.emptyVcf <- function() {
    data.frame(
        CHROM = character(),
        POS = integer(),
        ID = character(),
        REF = character(),
        ALT = character(),
        QUAL = numeric(),
        FILTER = character(),
        INFO = character(),
        stringsAsFactors = FALSE
    )
}

#' Collapse allele rows into one VCF record per site
#'
#' @param calls A validated call table
#' One VCF row for every non-reference base that was seen
#'
#' @param calls A frequency table with a score column and \code{DP}
#' @param score Score column name
#' @return A data.table collapsed by position, or NULL
#' @keywords internal
#' @noRd
.collapseAltRows <- function(calls, score) {
    pieces <- lapply(BASES, function(base) {
        keep <- calls[[base]] > 0L & calls$reference != base
        if (!any(keep)) {
            return(NULL)
        }
        data.frame(
            position = calls$position[keep],
            reference = calls$reference[keep],
            DP = calls$DP[keep],
            score = calls[[score]][keep],
            ALT = base,
            MM = calls[[base]][keep],
            stringsAsFactors = FALSE
        )
    })
    long <- do.call(rbind, pieces)
    if (is.null(long) || nrow(long) == 0L) {
        return(NULL)
    }
    dt <- data.table::as.data.table(long)
    dt[, .(
        reference = reference[1L],
        DP = DP[1L],
        score = score[1L],
        ALT = paste(ALT, collapse = ","),
        MMsum = sum(MM),
        MM = paste(format(MM, scientific = FALSE, trim = TRUE), collapse = ",")
    ), by = position]
}

#' QUAL, FILTER and INFO columns of a VCF table
#'
#' @param collapsed Collapsed alternate-allele rows
#' @param phred If TRUE, convert the score to a Phred quality
#' @return A data.frame with the eight VCF columns
#' @keywords internal
#' @noRd
.finishVcf <- function(collapsed, phred) {
    collapsed$CHROM <- sub(":.*$", "", collapsed$position)
    collapsed$POS <- as.integer(sub("^.*:", "", collapsed$position))
    if (anyNA(collapsed$POS)) {
        stop("position must look like chrZ:coordinate")
    }
    collapsed$ID <- paste(
        paste(collapsed$position, collapsed$reference, sep = "_"),
        collapsed$ALT,
        sep = "/"
    )
    qual <- collapsed$score
    if (phred) {
        # -10 log10 of one minus the score, the Phred quality of the call
        # A complement below 1e-10, including a score of 1, is written as 100
        if (!is.numeric(qual) || anyNA(qual) || any(qual < 0 | qual > 1)) {
            stop("phred = TRUE needs scores between 0 and 1")
        }
        qual <- -10 * log10(pmax(1 - qual, 1e-10))
    }
    collapsed$QUAL <- if (is.numeric(qual)) {
        round(qual, 4)
    } else {
        as.character(qual)
    }
    collapsed$FILTER <- "."
    collapsed$INFO <- paste(
        paste0("DP=", as.integer(round(collapsed$DP))),
        paste0("MMsum=", as.integer(round(collapsed$MMsum))),
        paste0("MM=", collapsed$MM),
        sep = ";"
    )
    collapsed$REF <- collapsed$reference
    ord <- order(.vcfChromRank(collapsed$CHROM), collapsed$POS)
    out <- as.data.frame(collapsed)
    out <- out[ord, c(
        "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"
    )]
    rownames(out) <- NULL
    out
}

#' @param score Score column name
#' @param phred If TRUE, convert the score to a Phred quality
#' @return A data.frame with the eight VCF columns
#' @keywords internal
#' @noRd
.prepareVcfTable <- function(calls, score, phred = FALSE) {
    calls$DP <- rowSums(calls[, BASES])
    collapsed <- .collapseAltRows(calls, score)
    if (is.null(collapsed)) {
        return(.emptyVcf())
    }
    .finishVcf(collapsed, phred)
}

#' VCF header lines
#'
#' @return A character vector
#' @keywords internal
#' @noRd
.vcfHeader <- function() {
    c(
        "##fileformat=VCFv4.0",
        paste0(
            "##INFO=<ID=DP,Number=1,Type=Integer,",
            "Description=\"Read Depth\">"
        ),
        paste0(
            "##INFO=<ID=MMsum,Number=1,Type=Integer,",
            "Description=\"Number of supporting reads",
            " for alternative allele(-s)\">"
        ),
        paste0(
            "##INFO=<ID=MM,Number=A,Type=Integer,",
            "Description=\"Number of supporting reads",
            " for each alternative allele\">"
        ),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    )
}

#' Compute a classifier score for each site
#'
#' Score each site that has reads and return the SNP probability or the
#' class label.
#'
#' @details
#' The function returns a frequency table. The score is stored in the column
#' \code{ML_Prediction}. Sites with no reads are omitted, because their
#' allele fraction is undefined.
#'
#' \code{probability = FALSE} stores a class label in \code{ML_Prediction}.
#' The label is 1 when the SNP probability is at least \code{threshold},
#' and 0 otherwise.
#'
#' \code{probability = TRUE} stores the SNP probability in
#' \code{ML_Prediction}. The probability is a number from 0 to 1.
#'
#' @param data A frequency table, or a file path to one
#' @param model An \code{SNPModel} from \code{trainCallers}
#' @param probability If \code{TRUE}, \code{ML_Prediction} is the SNP
#'     probability. If \code{FALSE}, \code{ML_Prediction} is the class label
#'     0 or 1. Default is \code{FALSE}
#' @param threshold Decision threshold used when \code{probability} is
#'     \code{FALSE}. \code{NULL} uses the threshold stored in \code{model}.
#'     \code{trainCallers} stores 0.5
#' @param threads Workers used while the two features are extracted.
#'     Default is 1
#' @return The frequency table of the sites that were scored. The column
#'     \code{ML_Prediction} holds the probability or the class label
#' @examples
#' set.seed(1)
#' sites <- data.frame(
#'     position = paste0("chr1:", 1:60),
#'     reference = "A",
#'     A = c(rep(20L, 20), rep(40L, 40)),
#'     C = c(rep(18L, 20), rep(1L, 40)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' labels <- data.frame(
#'     position = sites$position[1:20],
#'     stringsAsFactors = FALSE
#' )
#' trained <- trainCallers(
#'     sites, labels,
#'     models = "rpart", tune = FALSE, verbose = FALSE
#' )
#' head(callSites(sites, trained$models$rpart, probability = TRUE))
#' @export
callSites <- function(data, model, probability = FALSE, threshold = NULL,
    threads = 1L) {
    if (!inherits(model, "SNPModel")) {
        stop("model must be an SNPModel from trainCallers")
    }
    if (!is.logical(probability) || length(probability) != 1L ||
        is.na(probability)) {
        stop("probability must be TRUE or FALSE")
    }
    if (is.null(threshold)) {
        threshold <- model$threshold
    }
    if (!is.numeric(threshold) || length(threshold) != 1L ||
        !is.finite(threshold) || threshold < 0 || threshold > 1) {
        stop("threshold must be a single number between 0 and 1")
    }
    data <- .readPileup(data)
    features <- extractFeatures(data, threads = threads)
    ok <- is.finite(features$x_sum_norm) & is.finite(features$total)
    if (!any(ok)) {
        stop("No sites have a finite coverage and allele fraction")
    }
    prob <- .predictNative(
        model$model, model$fit, features[ok, , drop = FALSE]
    )
    out <- data[ok, PILEUP_COLUMNS, drop = FALSE]
    if (probability) {
        out$ML_Prediction <- as.numeric(prob)
    } else {
        out$ML_Prediction <- as.integer(prob >= threshold)
    }
    rownames(out) <- NULL
    out
}

#' Write scored sites to a VCF file
#'
#' Write sites that carry an alternative allele to a VCFv4.0 file.
#'
#' @details
#' Each site with at least one non-reference read becomes one record.
#' \code{QUAL} is the score column, rounded to four digits when it is
#' numeric. \code{phred = FALSE}, the default, copies that score, so a
#' classifier probability stays a probability. \code{phred = TRUE} writes
#' the Phred quality of the call, \eqn{-10 \log_{10}(1 - p)}. A score of 1,
#' and any score whose complement is below \code{1e-10}, is written as 100.
#' \code{INFO} carries \code{DP}, \code{MMsum} and \code{MM}. Sites with no
#' alternative reads are skipped, because a VCF record needs an ALT allele.
#'
#' @param calls A call table from \code{callSites}, or a file path to one
#' @param outputVCF File name. \code{.vcf} is added when it is missing
#' @param vcfDir Directory for the file. \code{NULL} uses \code{workDir}
#' @param workDir Working directory. \code{NULL} uses the current directory
#'     A relative \code{vcfDir} is resolved inside it
#' @param score Name of the column copied into \code{QUAL}. Default is
#'     \code{ML_Prediction}
#' @param phred If \code{TRUE}, convert \code{score} to a Phred quality.
#'     If \code{FALSE}, copy the score as it is. Default is \code{FALSE}
#' @return The file path of the written VCF file. The value is invisible, so
#'     assign it or pass it to \code{print} to see the path
#' @examples
#' calls <- data.frame(
#'     position = c("chr1:100", "chr1:200"),
#'     reference = c("A", "C"),
#'     A = c(10L, 1L),
#'     C = c(0L, 12L),
#'     G = c(6L, 0L),
#'     T = c(0L, 0L),
#'     ML_Prediction = c(0.9, 0.2),
#'     stringsAsFactors = FALSE
#' )
#' writeVcf(calls, "example", vcfDir = tempdir())
#' @export
writeVcf <- function(calls, outputVCF, vcfDir = NULL, workDir = NULL,
    score = "ML_Prediction", phred = FALSE) {
    if (!is.character(outputVCF) || length(outputVCF) != 1L ||
        !nzchar(outputVCF)) {
        stop("outputVCF must be a file name")
    }
    if (!is.logical(phred) || length(phred) != 1L || is.na(phred)) {
        stop("phred must be TRUE or FALSE")
    }
    calls <- .asCallTable(calls, score)
    if (is.null(workDir)) {
        workDir <- getwd()
    }
    if (is.null(vcfDir)) {
        vcfDir <- workDir
    } else if (!grepl("^([A-Za-z]:)?[/\\\\]", vcfDir)) {
        vcfDir <- file.path(workDir, vcfDir)
    }
    if (!dir.exists(vcfDir)) {
        dir.create(vcfDir, recursive = TRUE, showWarnings = FALSE)
    }
    vcf <- .prepareVcfTable(calls, score, phred)
    file <- file.path(vcfDir, outputVCF)
    if (!grepl("\\.vcf$", file, ignore.case = TRUE)) {
        file <- paste0(file, ".vcf")
    }
    connection <- file(file, open = "wt")
    writeLines(.vcfHeader(), connection)
    close(connection)
    if (nrow(vcf) > 0L) {
        utils::write.table(
            vcf[, c(
                "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"
            )],
            file = file,
            sep = "\t",
            quote = FALSE,
            col.names = FALSE,
            row.names = FALSE,
            append = TRUE
        )
    }
    invisible(file)
}
