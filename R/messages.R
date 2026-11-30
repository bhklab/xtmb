# Terminal messages and formatting for xTMB.
# Set options(xtmb.quiet = TRUE) to suppress progress messages.

# Check quiet mode
#' @noRd
ui_quiet <- function() {
  isTRUE(getOption("xtmb.quiet", FALSE))
}

# xTMB brand colour
#' @noRd
ui_brand <- function(x) {
  cli::make_ansi_style("#8B5CF6")(x)
}

# Print messages to stderr
#' @noRd
ui_emit <- function(lines) {
  if (!ui_quiet()) message(paste(lines, collapse = "\n"))
  invisible()
}

# Display package and model versions
#' @noRd
ui_banner <- function(model_version = "xtmb_v1.0") {
  if (ui_quiet()) return(invisible())

  version <- tryCatch(
    as.character(utils::packageVersion("xtmb")),
    error = function(e) "dev"
  )

  logo <- cli::style_bold(paste0(ui_brand("x"), "TMB"))

  body <- c(
    paste0(logo, cli::col_grey(paste0("  v", version, "  |  model ", model_version))),
    cli::col_grey("RNA-based tumour mutational burden")
  )

  box <- cli::boxx(
    body, padding = c(0, 2, 0, 2),
    border_style = "round", border_col = ui_brand, width = 50
  )

  ui_emit(c("", format(box)))
}

# Display numbered steps
#' @noRd
ui_step <- function(n, title) {
  if (ui_quiet()) return(invisible())

  header <- cli::rule(
    left = cli::style_bold(paste0(n, ". ", title)),
    line_col = ui_brand, width = 60
  )

  ui_emit(c("", format(header)))
}

# Status messages
#' @noRd
ui_ok <- function(text, .envir = parent.frame()) {
  if (!ui_quiet()) cli::cli_alert_success(text, .envir = .envir)
}

#' @noRd
ui_info <- function(text, .envir = parent.frame()) {
  if (!ui_quiet()) cli::cli_alert_info(text, .envir = .envir)
}

#' @noRd
ui_warn <- function(text, .envir = parent.frame()) {
  if (!ui_quiet()) cli::cli_alert_warning(text, .envir = .envir)
}

#' @noRd
ui_bad <- function(text, .envir = parent.frame()) {
  if (!ui_quiet()) cli::cli_alert_danger(text, .envir = .envir)
}

# PASS/FAIL badge
#' @noRd
ui_badge <- function(pass) {
  if (pass) {
    cli::bg_green(cli::col_black(cli::style_bold(" PASS ")))
  } else {
    cli::bg_red(cli::col_white(cli::style_bold(" FAIL ")))
  }
}

# Display formatted result tables
#' @noRd
ui_table <- function(df, highlight = character()) {
  if (ui_quiet() || !nrow(df) || !ncol(df)) return(invisible())

  cols <- lapply(names(df), function(name) {
    values <- df[[name]]

    if (is.numeric(values)) {
      if (all(values == round(values), na.rm = TRUE)) {
        values <- format(values, big.mark = ",")
      } else {
        values <- formatC(values, digits = 2, format = "f")
      }
    }

    values <- as.character(values)
    values[is.na(values)] <- "-"
    width <- max(nchar(c(name, values)))

    list(
      head = formatC(name, width = -width),
      body = formatC(values, width = -width),
      highlight = name %in% highlight
    )
  })

  header <- paste(vapply(cols, `[[`, "", "head"), collapse = "   ")

  rows <- vapply(seq_len(nrow(df)), function(i) {
    paste(vapply(cols, function(col) {
      value <- col$body[i]

      if (col$highlight) {
        cli::style_bold(ui_brand(value))
      } else {
        value
      }
    }, ""), collapse = "   ")
  }, "")

  ui_emit(paste0("  ", c(cli::col_grey(header), rows)))
}

# Display runtime and saved files
#' @noRd
ui_done <- function(start_time, out_dir, files) {
  if (ui_quiet()) return(invisible())

  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  header <- cli::rule(
    left = cli::style_bold(sprintf("Done in %.1f s", elapsed)),
    line_col = "green", width = 60
  )

  ui_emit(c("", format(header)))
  cli::cli_alert_success("Results written to {.path {out_dir}}")

  if (length(files)) {
    prefix <- c(rep("├─ ", length(files) - 1), "└─ ")
    ui_emit(c(paste0("    ", cli::col_grey(prefix), files), ""))
  }

  invisible()
}

# Display an error with an optional suggestion
#' @noRd
ui_abort <- function(msg, details = NULL, hint = NULL,
                     .envir = parent.frame()) {
  bullets <- c(
    msg,
    if (length(details)) stats::setNames(details, rep("x", length(details))),
    if (!is.null(hint)) c(">" = hint)
  )

  cli::cli_abort(bullets, call = NULL, .envir = .envir)
}

# Combine styled strings
#' @noRd
`%+%` <- function(a, b) {
  paste0(a, b)
}

# Preview terminal output using example results
# Run xtmb:::ui_demo()
#' @noRd
ui_demo <- function() {
  start_time <- Sys.time()

  ui_banner()

  # Input
  ui_step(1, "Reading input")
  ui_info("File: {.file myStudy_expr.csv} (CSV table)")
  ui_ok("{.strong 18,432} genes x {.strong 96} samples")
  ui_ok("Gene IDs: HGNC symbols")
  ui_ok("Expression: TPM -> log2(TPM+1)")
  ui_ok("Sample sheet: {.strong 96/96} samples matched")

  # Prediction
  ui_step(2, "Scoring")

  if (!ui_quiet()) {
    cli::cli_progress_bar(
      "Scoring 96 samples with 50 models",
      total = 50, clear = FALSE
    )

    for (i in seq_len(50)) {
      Sys.sleep(0.01)
      cli::cli_progress_update()
    }

    cli::cli_progress_done()
  }

  ui_ok("Median gene coverage: {.strong 98.7%}")
  ui_warn("2 samples have low gene coverage: {.strong S12}, {.strong S40}")

  # DNA TMB comparison
  ui_step(3, "Comparison with DNA TMB")
  ui_ok("DNA TMB available for 96 samples across 2 cancer types")

  results <- data.frame(
    cancer_type = c("Melanoma", "Bladder", "Pooled"),
    n = c(61, 35, 96),
    spearman_rho = c(0.62, 0.55, 0.58)
  )

  ui_table(results, highlight = "spearman_rho")
  ui_ok("TMB-high (top 20% within cancer type) AUC = {.strong 0.81}")

  # Output files
  ui_done(
    start_time, "results/myStudy/",
    c(
      "myStudy_xTMB_score.csv",
      "myStudy_missing_genes.csv",
      "myStudy_validation_summary.csv",
      "myStudy_xTMB_vs_DNA_TMB.pdf",
      "run_info.json"
    )
  )

  # Example error
  if (!ui_quiet()) {
    cli::cli_text(cli::col_grey("Example error message:"))

    tryCatch(
      ui_abort(
        "Sample IDs do not match the sample sheet.",
        details = "Missing sample IDs: S12, S14, S20.",
        hint = "Check that expression column names match {.field sample_id}."
      ),
      error = function(e) message(conditionMessage(e))
    )
  }

  invisible()
}