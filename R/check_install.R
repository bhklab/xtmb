#' Check xTMB installation
#'
#' Checks model file integrity and compares predicted xTMB scores for
#' 20 example TCGA samples with reference scores from the original model.
#'
#' @param tolerance Maximum allowed absolute difference between scores.
#' @param quiet If TRUE, suppress messages.
#' @return A list with the check result, sample counts, maximum score
#'   difference, tolerance, package version, model version, R version,
#'   date, and error message (if any). Returned invisibly.
#' @examples
#' xtmb_check_install()
#' @export
xtmb_check_install <- function(tolerance = 1e-8, quiet = FALSE) {
  old <- options(xtmb.quiet = isTRUE(quiet) || ui_quiet())
  on.exit(options(old))

  out <- list(
    pass = FALSE,
    n_samples = NA_integer_,
    n_match = NA_integer_,
    max_abs_diff = NA_real_,
    tolerance = tolerance,
    package_version = as.character(utils::packageVersion("xtmb")),
    model_version = NA_character_,
    r_version = R.version.string,
    date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    error = NA_character_
  )

  # Check model files
  model <- tryCatch(xtmb_load_model(verify = TRUE), error = function(e) e)

  if (inherits(model, "error")) {
    out$error <- conditionMessage(model)
    ui_bad("Model file check failed: {out$error}")
    return(invisible(out))
  }

  out$model_version <- model$version
  ui_ok("Model files are complete and unchanged")

  # Predict xTMB on example data
  ref <- utils::read.csv(xtmb_example("reference"))

  res <- tryCatch(
    xtmb_predict(xtmb_example("expr"), values = "tpm",
                 model = model, quiet = TRUE),
    error = function(e) e
  )

  if (inherits(res, "error")) {
    out$error <- conditionMessage(res)
    ui_bad("Prediction failed: {out$error}")
    return(invisible(out))
  }

  # Compare predicted and reference scores
  predicted <- res$xtmb_score[match(ref$sample_id, res$sample_id)]
  diff <- abs(predicted - ref$xtmb_score)

  out$n_samples <- nrow(ref)
  out$n_match <- sum(is.finite(diff) & diff <= tolerance)
  out$max_abs_diff <- if (any(is.finite(diff))) {
    max(diff[is.finite(diff)])
  } else {
    NA_real_
  }

  out$pass <- out$n_samples > 0 && out$n_match == out$n_samples

  # Report results
  if (out$pass) {
    ui_ok("Installation check passed: {out$n_match}/{out$n_samples} samples match")
  } else {
    ui_bad("Installation check failed: {out$n_match}/{out$n_samples} samples match")
    ui_info("Run {.code pixi install} again. If the issue persists, contact the xTMB team.")
  }

  invisible(out)
}