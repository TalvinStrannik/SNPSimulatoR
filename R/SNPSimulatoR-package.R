#' SNPSimulatoR: simulate SNP pileups and train SNP callers
#'
#' Simulate SNP and non-SNP read counts, train SNP callers and write the
#' calls to a VCF file.
#'
#' @details
#' SNPSimulatoR counts the coverage of the nucleotides A, C, G and T from a
#' BAM file, fits a generator of SNP and non-SNP read counts, trains
#' classifiers on coverage and the alternative-allele fraction, and writes
#' the calls to a VCF file.
#'
#' @name SNPSimulatoR-package
#' @aliases SNPSimulatoR
#' @useDynLib SNPSimulatoR, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom RcppParallel RcppParallelLibs
#' @import data.table
#' @importFrom rpart rpart rpart.control
#' @importFrom randomForest randomForest
#' @importFrom LiblineaR LiblineaR
#' @importFrom nnet nnet
#' @importFrom xgboost xgb.train xgb.save
#' @keywords internal
"_PACKAGE"
