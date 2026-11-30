#!/usr/bin/env Rscript
# xTMB command-line runner (called by the pixi tasks).
#
#   pixi run predict --input <expression file> [--clin <sample sheet>] [options]
#   pixi run check-install
#   pixi run example
#
# predict: installation check -> read + check input -> score -> (if the sample sheet
# has dna_tmb) compare with DNA TMB -> write everything to <out>/<study_id>/<date-time>/,
# so a new run never overwrites an earlier one.
# The method lives in the xtmb package; this script only runs it and writes files.

suppressPackageStartupMessages({ library(optparse); library(xtmb) })
ui <- function(f) getFromNamespace(f, "xtmb")   # the package's styling helpers
ui_banner <- ui("ui_banner"); ui_step <- ui("ui_step"); ui_ok <- ui("ui_ok")
ui_info <- ui("ui_info"); ui_warn <- ui("ui_warn"); ui_done <- ui("ui_done")

usage_examples <- "
Examples:
  # CSV / TSV table, with a sample sheet (dna_tmb -> comparison with DNA TMB)
  pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv

  # SummarizedExperiment (.rds / .rda); clinical data from colData
  pixi run predict --input ICB_myStudy.rds

  # MultiAssayExperiment (name the experiment if it holds more than one)
  pixi run predict --input myStudy_MAE.rds --experiment gene_expression

Results go to <out>/<study_id>/<date-time>/ (default out: data/results). Docs: docs/usage.md"

options_list <- list(
  make_option("--input", type = "character", help = "Expression file: .csv/.tsv(.gz), or SE/MAE as .rds/.rda [required]"),
  make_option("--clin", type = "character", help = "Sample sheet (.csv/.tsv) with sample_id [+ cancer_type, dna_tmb, tmb_assay]"),
  make_option("--assay", type = "character", help = "SE/MAE: which assay to use [detected]"),
  make_option("--experiment", type = "character", help = "MAE: which experiment holds the RNA-seq [detected]"),
  make_option("--values", type = "character", default = "auto",
              help = "auto, tpm, counts, log2tpm, log2tpm_pseudo0.001, ln_tpm [default: %default]"),
  make_option("--study_id", type = "character", help = "Name for the output folder and files [input file name]"),
  make_option("--out", type = "character", default = "data/results", help = "Output folder [default: %default]"),
  make_option("--model", type = "character", default = "xtmb_v1.0", help = "Model version [default: %default]"),
  make_option("--quiet", action = "store_true", default = FALSE, help = "Print nothing except errors")
)

study_name <- function(path) {
  b <- basename(path)
  b <- sub("\\.gz$", "", b, ignore.case = TRUE)
  b <- sub("\\.(csv|tsv|txt|rds|rda|rdata)$", "", b, ignore.case = TRUE)
  sub("_(expr|expression|tpm|counts|se|mae)$", "", b, ignore.case = TRUE)
}

# ---- one run -------------------------------------------------------------------
run_predict <- function(o, show_banner = TRUE) {
  t0 <- Sys.time()
  if (is.null(o$input)) stop("--input is required (see --help)", call. = FALSE)
  study <- if (!is.null(o$study_id)) o$study_id else study_name(o$input)
  # one folder per run (date-time), unless dated = FALSE (the reference examples)
  out_dir <- file.path(o$out, study)
  if (!isFALSE(o$dated)) out_dir <- file.path(out_dir, format(t0, "%Y-%m-%d_%H-%M-%S"))
  model <- xtmb_load_model(o$model)
  if (show_banner) ui_banner(model$version)

  step <- 0
  ui_step(step <- step + 1, "Reading input")
  x <- xtmb_read(o$input, clin = o$clin, assay = o$assay, experiment = o$experiment)
  what <- switch(x$source$format,
                 table = "CSV/TSV table",
                 SummarizedExperiment = paste0("SummarizedExperiment, assay ", x$source$assay),
                 MultiAssayExperiment = paste0("MultiAssayExperiment, experiment ",
                                               x$source$experiment, ", assay ", x$source$assay),
                 x$source$format)
  ui_info("File: {.file {o$input}} ({what})")
  ui_ok("{.strong {format(nrow(x$expr), big.mark = ',')}} genes {cli::symbol$times} {.strong {ncol(x$expr)}} samples")
  if (!is.null(x$clin)) {
    src <- if (!is.null(o$clin)) basename(o$clin) else "colData"
    ui_ok("Sample sheet ({src}): {.strong {ncol(x$expr)}}/{ncol(x$expr)} samples matched, {ncol(x$clin) - 1} column{?s}")
  } else {
    ui_info("No sample sheet: scores only (add {.arg --clin} with {.field dna_tmb} to compare with DNA TMB)")
  }

  ui_step(step <- step + 1, "Scoring")
  res <- xtmb_predict(x, values = o$values, model = model)

  val <- NULL
  has_dna <- !is.null(x$clin) && "dna_tmb" %in% names(x$clin) &&
             any(is.finite(suppressWarnings(as.numeric(x$clin$dna_tmb))))
  if (has_dna) {
    ui_step(step <- step + 1, "Comparison with DNA TMB")
    val <- xtmb_compare_dna(res)
  }

  # ---- write results ----------------------------------------------------------
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  files <- character()
  wr <- function(df, name) {
    data.table::fwrite(df, file.path(out_dir, name)); files <<- c(files, name)
  }
  wr(res, paste0(study, "_xTMB_score.csv"))
  wr(attr(res, "missing_genes"), paste0(study, "_missing_genes.csv"))
  if (!is.null(val)) {
    wr(val$summary, paste0(study, "_validation_summary.csv"))
    pdf_name <- paste0(study, "_xTMB_vs_DNA_TMB.pdf")
    plot_validation(val, file.path(out_dir, pdf_name)); files <- c(files, pdf_name)
  }
  info <- c(attr(res, "input_info"),
            list(study_id = study, clin_file = o$clin %||% NA, date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                 r_version = R.version.string,
                 command = paste(commandArgs(trailingOnly = TRUE), collapse = " ")))
  jsonlite::write_json(info, file.path(out_dir, "run_info.json"), auto_unbox = TRUE, pretty = TRUE,
                       na = "null")
  files <- c(files, "run_info.json")

  ui_done(t0, paste0(out_dir, "/"), files)
  invisible(list(scores = res, validation = val, out_dir = out_dir))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Scatter of xTMB vs DNA TMB, one panel per cancer type (and assay), rho in the title.
plot_validation <- function(val, path) {
  # One panel per cancer type plus all samples. x = DNA TMB ranked 0-1 within the
  # cancer type (the training target), so every panel has the same 0-1 axes and the
  # diagonal is perfect agreement. Purple = TMB-high (top 20% of DNA TMB within the
  # cancer type).
  d <- val$data
  multi <- length(unique(d$tmb_assay)) > 1
  d$group <- if (multi) paste(d$cancer_type, d$tmb_assay, sep = " | ") else d$cancer_type
  groups <- c(sort(unique(d$group)), "All samples")
  n  <- length(groups); nc <- min(3, n); nr <- ceiling(n / nc)
  grDevices::pdf(path, width = 3.6 * nc, height = 3.6 * nr)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(nr, nc), mar = c(4.2, 4.2, 2.6, 1), las = 1)
  s <- val$summary
  s$group <- if (multi) paste(s$cancer_type, s$tmb_assay, sep = " | ") else s$cancer_type
  col_hi <- "#8B5CF6"; col_lo <- "grey55"
  for (g in groups) {
    pooled <- g == "All samples"
    dd  <- if (pooled) d else d[d$group == g, ]
    row <- if (pooled) s[s$cancer_type == "ALL (pooled)", ][1, ] else s[s$group == g, ][1, ]
    rho <- row$spearman_rho; p <- row$p_value
    p_txt <- if (!is.finite(p)) "-" else if (p < 0.001) "< 0.001" else paste("=", formatC(p, digits = 2, format = "g"))
    graphics::plot(dd$dna_tmb_rank, dd$xtmb_score, xlim = c(0, 1), ylim = c(0, 1),
                   pch = 19, col = ifelse(dd$high_top20, col_hi, col_lo), cex = 0.9,
                   xlab = "DNA TMB rank within cancer type (0-1)", ylab = "xTMB score",
                   main = sprintf("%s  (n = %d, rho = %s, p %s)", g, nrow(dd),
                                  if (is.finite(rho)) sprintf("%.2f", rho) else "-", p_txt),
                   cex.main = 0.9, font.main = 1)
    graphics::abline(0, 1, lty = 3, col = "grey60")
    if (g == groups[1]) {
      graphics::legend("topleft", c("top 20% DNA TMB", "other"), pch = 19,
                       col = c(col_hi, col_lo), bty = "n", cex = 0.8)
    }
  }
}

# ---- subcommands ----------------------------------------------------------------
main <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  cmd  <- if (length(argv)) argv[1] else "help"
  rest <- argv[-1]

  if (cmd == "predict") {
    p <- OptionParser(usage = "pixi run predict --input <file> [options]",
                      option_list = options_list, epilogue = usage_examples)
    o <- parse_args(p, args = rest)
    options(xtmb.quiet = o$quiet)
    run_predict(o)
  } else if (cmd == "check-install") {
    ui_banner()
    ui_step(1, "Installation check")
    v <- xtmb_check_install()
    if (!isTRUE(v$pass)) quit(status = 1)
  } else if (cmd == "example") {
    base <- list(clin = NULL, assay = NULL, experiment = NULL, values = "auto",
                 out = "data/results/examples", model = "xtmb_v1.0",
                 quiet = FALSE, dated = FALSE)
    runs <- list(
      list(label = "CSV table + sample sheet", input = xtmb_example("expr"),
           clin = xtmb_example("clin"), study_id = "example_csv"),
      list(label = "SummarizedExperiment", input = xtmb_example("se"), study_id = "example_se"),
      list(label = "MultiAssayExperiment", input = xtmb_example("mae"),
           study_id = "example_mae"))
    ui_banner()
    for (r in runs) {
      cli::cli_h1(paste("Example:", r$label))
      o <- utils::modifyList(base, r[setdiff(names(r), "label")])
      run_predict(o, show_banner = FALSE)
    }
  } else {
    cat("xTMB: predict tumour mutational burden from RNA-seq\n\n",
        "  pixi run predict --input <file> [--clin <file>]   score your data\n",
        "  pixi run predict --help                           all options + examples\n",
        "  pixi run check-install                            installation check\n",
        "  pixi run example                                  run on the bundled example data\n", sep = "")
  }
}

tryCatch(main(), error = function(e) {
  msg <- conditionMessage(e)
  if (!inherits(e, "rlang_error")) msg <- paste0(cli::col_red(cli::symbol$cross), " ", msg)
  message("\n", msg)
  quit(status = 1)
})
