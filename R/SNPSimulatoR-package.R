#' SNPSimulatoR: simulate SNP pileups and train SNP callers
#'
#' A package for generative modelling and intelligent identification of
#' single nucleotide polymorphisms (SNPs) in the human genome. It counts
#' the coverage of the nucleotides A, C, G and T from a BAM file, simulates
#' SNP and non-SNP read counts, trains classifiers on coverage and the
#' alternative-allele fraction, and saves the calls to a VCF file.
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
