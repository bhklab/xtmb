#!/usr/bin/env Rscript
# xTMB command-line runner (called by the pixi tasks).
#
#   pixi run predict --input <expression file> [--clin <sample sheet>] [options]
#   pixi run check-install
#   pixi run example
#
# predict: read + check input -> 1. score -> 2. (if the sample sheet has dna_tmb)
# compare with DNA TMB -> 3. (if it has response / OS / PFS) association with
# immunotherapy outcomes, optionally next to PredictIO signatures (--sig_dir)
# -> write the results, in a new date-stamped folder each run so nothing is
# overwritten:
#   <out>/xtmb_score/<cohort>/<date-time>/               Step 1, per cohort
#   <out>/io_analysis/<cohort>__<cancer>__<treatment>/<date-time>/   Steps 2-3, per study
#   <out>/io_analysis/pooled/<date-time>/                 compare-io, across studies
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
  pixi run predict --input myStudy_MAE.rds --experiment expr

  # with response / OS / PFS in the sample sheet: also IO association,
  # next to PredictioR signatures (github.com/bhklab/PredictioR)
  pixi run predict --input ICB_myStudy.rda --sig_dir signatures/ \
    --sig_info signature_information.csv

Results go to <out>/xtmb_score/<study_id>/<date-time>/ and, for IO, to
<out>/io_analysis/<study_id>__<cancer>__<treatment>/<date-time>/ (default out: data/results).
Docs: docs/usage.md"

options_list <- list(
  make_option("--input", type = "character", help = "Expression file: .csv/.tsv(.gz), or SE/MAE as .rds/.rda [required]"),
  make_option("--clin", type = "character", help = "Sample sheet (.csv/.tsv) with sampleid [+ cancer_type, dna_tmb, tmb_assay]"),
  make_option("--assay", type = "character", help = "SE/MAE: which assay to use [detected]"),
  make_option("--experiment", type = "character", help = "MAE: which experiment holds the RNA-seq [detected]"),
  make_option("--values", type = "character", default = "auto",
              help = "auto, tpm, counts, log2tpm, log2tpm_pseudo0.001, ln_tpm [default: %default]"),
  make_option("--study_id", type = "character", help = "Name for the output folder and files [input file name]"),
  make_option("--out", type = "character", default = "data/results", help = "Output folder [default: %default]"),
  make_option("--model", type = "character", default = "xtmb_v1.0", help = "Model version [default: %default]"),
  make_option("--sig_dir", type = "character", help = "IO: folder of signature .rda files (PredictioR format) to test next to xTMB [none]"),
  make_option("--sig_info", type = "character", help = "IO: table of signature scoring methods (columns signature, method) [required with --sig_dir]"),
  make_option("--sigs", type = "character", help = "IO: comma-separated signature names [all in --sig_dir]"),
  make_option("--quiet", action = "store_true", default = FALSE, help = "Print nothing except errors")
)

study_name <- function(path) {
  b <- basename(path)
  b <- sub("\\.gz$", "", b, ignore.case = TRUE)
  b <- sub("\\.(csv|tsv|txt|rds|rda|rdata)$", "", b, ignore.case = TRUE)
  sub("_(expr|expression|tpm|counts|se|mae)$", "", b, ignore.case = TRUE)
}

# One run
run_predict <- function(o, show_banner = TRUE) {
  t0 <- Sys.time()
  if (is.null(o$input)) stop("--input is required (see --help)", call. = FALSE)
  study <- if (!is.null(o$study_id)) o$study_id else study_name(o$input)
  # One folder per run (date-time), unless dated = FALSE (the reference examples)
  stamp <- if (isFALSE(o$dated)) NULL else format(t0, "%Y-%m-%d_%H-%M-%S")
  run_dir <- function(...) do.call(file.path, as.list(c(o$out, ..., stamp)))
  model <- xtmb_load_model(o$model)
  if (show_banner) ui_banner(model$version)

  ui_step("", "Input")
  x <- xtmb_read_input(o$input, clin = o$clin, assay = o$assay, experiment = o$experiment)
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

  ui_step("Step 1a", "xTMB score")
  res <- xtmb_predict(x, values = o$values, model = model)

  val <- NULL
  has_dna <- !is.null(x$clin) && "dna_tmb" %in% names(x$clin) &&
             any(is.finite(suppressWarnings(as.numeric(x$clin$dna_tmb))))
  if (has_dna) {
    ui_step("Step 1b", "xTMB vs DNA TMB")
    val <- xtmb_vs_dna_tmb(res)
  }

  io <- NULL; sig <- NULL
  io_cols <- c("response", "recist", "event_occurred_os", "event_occurred_pfs")
  has_io <- !is.null(x$clin) && any(io_cols %in% names(x$clin))
  if (has_io) {
    ui_step("Step 2", "Immunotherapy outcomes (response, OS, PFS)")
    io <- xtmb_io_association(res, study = study)
    if (!is.null(o$sig_dir)) {
      ui_step("Step 3", "Signatures")
      if (is.null(o$sig_info)) stop("--sig_info is required with --sig_dir", call. = FALSE)
      sig_info <- o$sig_info
      sigs <- if (!is.null(o$sigs)) trimws(strsplit(o$sigs, ",")[[1]]) else NULL
      # Signatures are gene symbols: convert Ensembl input the same way scoring did
      x_sig <- x
      if (identical(attr(res, "input_info")$gene_id_type, "ensembl")) {
        linear <- attr(res, "input_info")$values %in% c("tpm", "counts")
        x_sig$expr <- as.matrix(xtmb:::map_gene_ids(x$expr, xtmb_load_model(o$model), linear = linear)$mat)
      }
      sig <- xtmb_signature_scores(x_sig, o$sig_dir, sig_info, sigs = sigs, study = study)
      io <- xtmb_io_association(res, study = study, sig_scores = sig, quiet = TRUE)
      report_rank(io)
    }
  } else if (!is.null(o$sig_dir)) {
    ui_warn("{.arg --sig_dir} given, but the sample sheet has no response / OS / PFS columns: signatures skipped.")
  }

  info <- c(attr(res, "input_info"),
            list(study_id = study, clin_file = o$clin %||% NA, date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                 r_version = R.version.string,
                 command = paste(commandArgs(trailingOnly = TRUE), collapse = " ")))
  written <- character()
  wr <- function(df, dir, name) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(df, file.path(dir, name))
    written <<- c(written, file.path(dir, name))
  }
  wr_info <- function(dir, extra = list()) {
    jsonlite::write_json(c(info, extra), file.path(dir, "run_info.json"), auto_unbox = TRUE,
                         pretty = TRUE, na = "null")
    written <<- c(written, file.path(dir, "run_info.json"))
  }

  # Step 1, per cohort: xtmb_score/<cohort>/<date-time>/
  score_dir <- run_dir("xtmb_score", study)
  wr(res, score_dir, paste0(study, "_xTMB_score.csv"))
  wr(attr(res, "missing_genes"), score_dir, paste0(study, "_missing_genes.csv"))
  if (!is.null(val)) {
    wr(val$summary, score_dir, paste0(study, "_vs_DNA_TMB.csv"))
    pdf_path <- file.path(score_dir, paste0(study, "_vs_DNA_TMB.pdf"))
    plot_validation(val, pdf_path); written <- c(written, pdf_path)
  }
  wr_info(score_dir)

  # Steps 2-3, per study: io_analysis/<cohort>__<cancer>__<treatment>/<date-time>/
  io_dirs <- character()
  if (!is.null(io)) {
    for (st in unique(io$features$Study)) {
      io_dir <- run_dir("io_analysis", study_folder(st))
      for (o_name in c("os", "pfs", "response")) {
        r <- io[[o_name]]
        if (!is.null(r) && any(r$Study == st)) {
          lab <- c(os = "OS", pfs = "PFS", response = "Response")[[o_name]]
          wr(r[r$Study == st, , drop = FALSE], io_dir, paste0(lab, "_association.csv"))
        }
      }
      fv <- io$features[io$features$Study == st, , drop = FALSE]
      wr(fv, io_dir, "IO_features.csv")
      if (!is.null(sig)) {
        cols <- intersect(fv$sampleid, colnames(sig))
        wr(data.frame(signature = rownames(sig), sig[, cols, drop = FALSE], check.names = FALSE),
           io_dir, "signature_scores.csv")
      }
      wr_info(io_dir, list(study = st, n_patients = nrow(fv)))
      io_dirs <- c(io_dirs, io_dir)
    }
  }

  ui_done(t0, paste0(o$out, "/"), sub(paste0("^", o$out, "/"), "", written))
  invisible(list(scores = res, validation = val, io = io, score_dir = score_dir, io_dirs = io_dirs))
}

# Folder name for a study: keep letters, digits and . _ + -; anything else becomes -
study_folder <- function(x) gsub("[^A-Za-z0-9._+-]+", "-", x)

`%||%` <- function(a, b) if (is.null(a)) b else a

# Where xTMB ranks among all tested features (by p-value), per outcome
report_rank <- function(io) {
  for (o in c("os", "pfs", "response")) {
    r <- io[[o]]
    if (is.null(r)) next
    r <- r[!is.na(r$Pval), , drop = FALSE]
    if (!"xTMB" %in% r$Gene) next
    for (s in unique(r$Study)) {
      rs <- r[r$Study == s, , drop = FALSE]
      rk <- rank(rs$Pval, ties.method = "min")[rs$Gene == "xTMB"]
      lab <- c(os = "OS", pfs = "PFS", response = "Response")[[o]]
      ui_ok("{lab}: xTMB ranks {rk} of {nrow(rs)} features by p-value (with DNA TMB and signatures)")
    }
  }
}

# Combine the IO results of several studies: ranking, head-to-head, correlation.
# By default it reads data/results/io_analysis/ and uses the latest run of each study.
run_compare <- function(o) {
  t0 <- Sys.time()
  if (!is.null(o$features)) {
    files <- Sys.glob(strsplit(o$features, ",")[[1]])
    if (!length(files)) stop("No files match --features: ", o$features, call. = FALSE)
  } else {
    files <- Sys.glob(file.path(o$results, "io_analysis", "*", "*", "IO_features.csv"))
    files <- files[basename(dirname(dirname(files))) != "pooled"]
    if (!length(files)) {
      stop("No study results in ", file.path(o$results, "io_analysis"),
           "/. Run pixi run predict on an ICB cohort first.", call. = FALSE)
    }
    # Latest run of each study (run folders are named by date-time, so they sort)
    by_study <- split(files, dirname(dirname(files)))
    files <- unname(vapply(by_study, function(f) sort(f, decreasing = TRUE)[1], ""))
  }
  ui_banner()
  ui_step("", "Comparing features across studies")
  ui_info("{length(files)} stud{?y/ies}: {.file {basename(dirname(dirname(files)))}}")
  cmp <- xtmb_compare_studies(files, reference = o$reference)
  ui_ok("{length(unique(cmp$per_study$Study))} stud{?y/ies}, {length(unique(cmp$per_study$Feature))} features")
  for (oc in unique(cmp$ranking$Outcome)) {
    r <- cmp$ranking[cmp$ranking$Outcome == oc, ]
    x <- r[r$Feature == o$reference, ]
    if (nrow(x) && !is.na(x$Rank)) {
      ui_ok("{oc}: {o$reference} ranks {x$Rank} of {sum(!is.na(r$Rank))}; pooled Coef per SD = {round(x$Coef, 2)} (p = {signif(x$Pval, 2)})")
    }
  }

  out_dir <- file.path(o$out %||% file.path(o$results, "io_analysis", "pooled"),
                       format(t0, "%Y-%m-%d_%H-%M-%S"))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  written <- character()
  wr <- function(df, f) {
    data.table::fwrite(df, file.path(out_dir, f)); written <<- c(written, f)
  }

  # Every per-study association row in one table (input for forest plots)
  assoc <- unlist(lapply(dirname(files), function(d) Sys.glob(file.path(d, "*_association.csv"))))
  if (length(assoc)) {
    wr(data.table::rbindlist(lapply(assoc, data.table::fread), fill = TRUE), "all_associations.csv")
  }
  wr(cmp$ranking, "ranking.csv")
  wr(cmp$head_to_head, "head_to_head.csv")
  wr(cmp$correlation, "correlation.csv")
  wr(cmp$per_study, "per_study_standardized.csv")
  writeLines(files, file.path(out_dir, "studies_used.txt"))
  written <- c(written, "studies_used.txt")

  ui_done(t0, paste0(out_dir, "/"), written)
  invisible(cmp)
}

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

# Subcommands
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
  } else if (cmd == "compare-io") {
    p <- OptionParser(usage = "pixi run compare-io [options]", option_list = list(
      make_option("--results", type = "character", default = "data/results",
                  help = "Results folder; the latest run of each study in <results>/io_analysis/ is used [default: %default]"),
      make_option("--features", type = "character",
                  help = "Instead of --results: IO_features.csv files to use (glob, or comma-separated)"),
      make_option("--reference", type = "character", default = "xTMB",
                  help = "Feature compared with all others [default: %default]"),
      make_option("--out", type = "character",
                  help = "Output folder [<results>/io_analysis/pooled]")))
    run_compare(parse_args(p, args = rest))
  } else if (cmd == "check-install") {
    ui_banner()
    ui_step(1, "Installation check")
    v <- xtmb_check_install()
    if (!isTRUE(v$pass)) quit(status = 1)
  } else if (cmd == "example") {
    base <- list(clin = NULL, assay = NULL, experiment = NULL, values = "auto",
                 sig_dir = NULL, sig_info = NULL, sigs = NULL,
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
        "  pixi run example                                  run on the bundled example data\n",
        "  pixi run compare-io                               compare xTMB with DNA TMB + signatures across studies\n", sep = "")
  }
}

tryCatch(main(), error = function(e) {
  msg <- conditionMessage(e)
  if (!inherits(e, "rlang_error")) msg <- paste0(cli::col_red(cli::symbol$cross), " ", msg)
  message("\n", msg)
  quit(status = 1)
})
