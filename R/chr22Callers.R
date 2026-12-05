#' Callers fitted on chromosome 22
#'
#' Provide six \code{SNPModel} callers fitted on chromosome 22.
#'
#' @details
#' The callers use the features \code{total} and \code{x_sum_norm}.
#'
#' Five callers were fitted on the NA12878 GRCh37 pile-up of chromosome 22.
#' That table keeps sites with total coverage of at least 10, from
#' \code{chr22:16050343} to \code{chr22:51243203}. Labels are the 44,767
#' HG001 expert single-nucleotide variants that have at least one
#' non-reference read. The same number of non-SNP sites is sampled from the
#' other sites of that table.
#'
#' Five callers are tuned by cross-validated Matthews correlation on the
#' same grid as \code{trainCallers}. The random forest is stored with 100
#' trees, one candidate feature at each split and a terminal node of 300
#' sites. The decision threshold is 0.5. On the held-out fifth of that
#' chromosome-wide sample those five callers have a Matthews correlation of
#' about 0.97.
#'
#' The SVM is an L2-regularized L2-loss linear SVC (\code{LiblineaR} type
#' 2). \code{LiblineaR} returns probabilities only for its logistic types,
#' so this caller stores a logistic calibration of the decision value, and
#' both features are centered and scaled with the training moments. The
#' full chromosome is not shipped, so this SVM is fitted on the bundled
#' site tables: every labelled site in \code{chr22Pileup} and
#' \code{chr22SnpSample}, and an equal number of non-SNP sites drawn from
#' the window. On the held-out fifth of that sample its Matthews
#' correlation is 0.95.
#'
#' Load the callers with \code{loadChr22Callers}. Pass a loaded caller to
#' \code{callSites}.
#'
#' @name chr22Callers
#' @docType data
#' @keywords datasets
#' @usage data(chr22Callers)
#' @format A named list of six \code{SNPModel} objects. The names are
#'     \code{SUPPORTED_ML_MODELS}
#' @source NA12878 GRCh37 chromosome 22 pile-up and the HG001 expert SNV
#'     catalogue
"chr22Callers"

#' Load callers fitted on chromosome 22
#'
#' Load the SNP callers stored in \code{\link{chr22Callers}}.
#'
#' @details
#' \code{model = NULL} returns every caller, in the order of
#' \code{SUPPORTED_ML_MODELS}. One name returns that \code{SNPModel}.
#' Pass the result to \code{callSites}.
#'
#' @param model One or more names from \code{SUPPORTED_ML_MODELS}.
#'     \code{NULL} returns every caller. Default is \code{NULL}
#' @return One \code{SNPModel} when \code{model} has length 1, otherwise a
#'     named list of callers
#' @examples
#' model <- loadChr22Callers("log_reg")
#' data(chr22Pileup, package = "SNPSimulatoR")
#' head(callSites(chr22Pileup, model, probability = TRUE))
#' @importFrom utils data
#' @export
loadChr22Callers <- function(model = NULL) {
    if (is.null(model)) {
        model <- SUPPORTED_ML_MODELS
    }
    if (!is.character(model) || length(model) == 0L || any(!nzchar(model))) {
        stop("model must be one or more names from SUPPORTED_ML_MODELS")
    }
    unknown <- setdiff(model, SUPPORTED_ML_MODELS)
    if (length(unknown) > 0L) {
        stop(
            "Unknown models: ", paste(unknown, collapse = ", "),
            ". Available options: ",
            paste(SUPPORTED_ML_MODELS, collapse = ", ")
        )
    }
    holders <- new.env(parent = emptyenv())
    utils::data("chr22Callers", package = "SNPSimulatoR", envir = holders)
    callers <- get("chr22Callers", envir = holders, inherits = FALSE)
    loaded <- callers[model]
    if (any(vapply(loaded, is.null, logical(1)))) {
        stop("Chromosome 22 callers are not installed")
    }
    if (length(loaded) == 1L) {
        return(loaded[[1L]])
    }
    loaded
}
