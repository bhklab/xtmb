#' xTMB: Predict tumour mutational burden from RNA-seq
#'
#' Predicts xTMB scores from gene expression data using an ensemble of
#' 50 L1-regularized regression models trained on TCGA primary tumours.
#'
#' Main functions:
#' - [xtmb_predict()]: Predict xTMB scores.
#' - [xtmb_compare_dna()]: Compare xTMB with DNA-based TMB.
#' - [xtmb_check_install()]: Check package and model installation.
#' - [xtmb_example()]: Access bundled example data.
#'
#' @keywords internal
#' @importFrom stats sd median
#' @importFrom utils packageVersion
"_PACKAGE"