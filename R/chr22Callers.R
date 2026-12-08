#' Callers fitted on chromosome 22
#'
#' Provide six \code{SNPModel} callers fitted on chromosome 22.
#'
#' @details
#' The callers use the features \code{total} and \code{x_sum_norm}.
#'
#' All six were fitted on the bundled NA12878 GRCh37 site tables. The SNP
#' class is every labelled site with coverage of at least 10: the three
#' window labels that have a non-reference read, and the
#' \code{chr22SnpSample} sites that also reach that coverage. That is
#' 3493 sites. The non-SNP class is the same number of sites drawn from
#' the HG001 v4.2.1 high-confidence regions on chromosome 22, at positions
#' with no benchmark SNV call. The window overlaps those regions in only
#' about 16 kb, so the non-SNP sites are taken from the rest of the
#' chromosome and counted at base quality 20 and mapping quality 20.
#'
#' Parameters come from five-fold cross-validated Matthews correlation on
#' the same grid as \code{trainCallers}. The random forest is stored with
#' 100 trees, one candidate feature at each split and a terminal node of
#' 5 sites. The decision threshold is 0.5. On the held-out fifth of this
#' sample every caller has a Matthews correlation of 0.996.
#'
#' The SVM is an L2-regularized L2-loss linear SVC (\code{LiblineaR} type
#' 2). \code{LiblineaR} returns probabilities only for its logistic types,
#' so this caller stores a logistic calibration of the decision value, and
#' both features are centered and scaled with the training moments.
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
#' @source Public 10x Genomics NA12878 phased BAM and the HG001 GRCh37
#'     v4.2.1 benchmark, restricted to the bundled chromosome 22 tables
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
#'     \code{NULL} returns every caller. Default value is \code{NULL}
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
