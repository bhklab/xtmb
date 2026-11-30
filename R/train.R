#' Retrain xTMB on a new cohort (planned)
#'
#' Not available in v0.1. Retraining (HVG selection, 50 LASSO repeats with nested
#' cross-validation, and export of a new model bundle) will be ported from the xTMB
#' training pipeline in a later version. The current model can be listed with
#' [xtmb_list_models()].
#'
#' @param ... Reserved.
#' @return Nothing; always stops in v0.1.
#' @export
xtmb_train <- function(...) {
  ui_abort("{.fn xtmb_train} is not available yet (planned for a later version).",
           hint = "The frozen model {.val xtmb_v1.0} is ready to use with {.fn xtmb_predict}.")
}
