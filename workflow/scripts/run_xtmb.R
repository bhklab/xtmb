#!/usr/bin/env Rscript
# xTMB command-line runner (called by the pixi tasks).
#
#   pixi run predict --input <expression file> [--clin <sample sheet>] [options]
#   pixi run predict --input <folder of cohorts> [options]   every cohort, then pooled
#   pixi run xtmb_analysis                                   the same on data/icb/
#   pixi run check-install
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
  # next to the PredictIO signatures, scored with PredictioR
  # (github.com/bhklab/PredictioR; download once: pixi run get-signatures)
  pixi run predict --input ICB_myStudy.rda --sig_dir data/procdata/signatures \
    --sig_info data/procdata/signature_information.csv

  # a folder: every cohort in it, then all studies pooled
  pixi run predict --input icb_cohorts/ --sig_dir data/procdata/signatures \
    --sig_info data/procdata/signature_information.csv

Results go to <out>/xtmb_score/<study_id>/<date-time>/ and, for IO, to
<out>/io_analysis/<study_id>__<cancer>__<treatment>/<date-time>/ (default out: data/results).
Docs: docs/usage.md"

options_list <- list(
  make_option("--input", type = "character", help = "Expression file: .csv/.tsv(.gz), or SE/MAE as .rds/.rda; or a folder of them [required]"),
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
  make_option("--cohorts", type = "character", help = "Folder input: comma-separated cohort names to run [all in the folder]"),
  make_option("--quiet", action = "store_true", default = FALSE, help = "Print nothing except errors")
)

study_name <- function(path) {
  b <- basename(path)
  b <- sub("\\.gz$", "", b, ignore.case = TRUE)
  b <- sub("\\.(csv|tsv|txt|rds|rda|rdata)$", "", b, ignore.case = TRUE)
  sub("_(expr|expression|tpm|counts|se|mae)$", "", b, ignore.case = TRUE)
}

# One run
run_predict <- function(o, show_banner = TRUE, show_done = TRUE) {
  t0 <- Sys.time()
  if (is.null(o$input)) stop("--input is required (see --help)", call. = FALSE)
  study <- if (!is.null(o$study_id)) o$study_id else study_name(o$input)
  # One folder per run, named by date and time
  stamp <- format(t0, "%Y-%m-%d_%H-%M-%S")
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

  if (show_done) ui_done(t0, paste0(o$out, "/"), sub(paste0("^", o$out, "/"), "", written))
  invisible(list(study = study, scores = res, validation = val, io = io,
                 score_dir = score_dir, io_dirs = io_dirs))
}

# The cohort files in a folder: .rds / .rda (SE or MAE) and CSV/TSV expression
# tables. A table <name>_expr.csv uses <name>_clin.csv as its sample sheet.
cohort_files <- function(dir) {
  f <- list.files(dir, pattern = "\\.(rds|rda|rdata|csv|tsv|txt)(\\.gz)?$",
                  full.names = TRUE, ignore.case = TRUE)
  f[!grepl("_clin\\.(csv|tsv|txt)(\\.gz)?$", f, ignore.case = TRUE)]
}

clin_for <- function(file) {
  if (!grepl("\\.(csv|tsv|txt)(\\.gz)?$", file, ignore.case = TRUE)) return(NULL)
  base <- sub("_(expr|expression|tpm|counts)?\\.(csv|tsv|txt)(\\.gz)?$", "", file, ignore.case = TRUE)
  cand <- Sys.glob(paste0(base, "_clin.", c("csv", "tsv", "txt")))
  if (length(cand)) cand[1] else NULL
}

# Every cohort in a folder, then all studies pooled, then one summary table
run_all <- function(o) {
  t0 <- Sys.time()
  files <- cohort_files(o$input)
  names(files) <- vapply(files, study_name, "")
  if (!is.null(o$cohorts)) {
    want <- trimws(strsplit(o$cohorts, ",")[[1]])
    miss <- setdiff(want, names(files))
    if (length(miss)) stop("Not in ", o$input, ": ", paste(miss, collapse = ", "), call. = FALSE)
    files <- files[want]
  }
  if (!length(files)) stop("No cohort files (.rds, .rda, .csv, .tsv) in ", o$input, call. = FALSE)

  if (!is.null(o$sig_dir) && !dir.exists(o$sig_dir)) {
    o$sig_dir <- NULL
  }

  suppressPackageStartupMessages(requireNamespace("MultiAssayExperiment", quietly = TRUE))
  ui_banner(o$model)
  ui_step("", "Analysis plan")
  ui_info("{length(files)} cohort{?s} in {.file {o$input}}: {paste(names(files), collapse = ', ')}")
  if (is.null(o$sig_dir)) {
    ui_info("No signature folder: Step 3 is skipped.")
  } else {
    ui_info("Signatures: {.file {o$sig_dir}}")
  }

  rows <- list()
  for (i in seq_along(files)) {
    nm <- names(files)[i]
    ui_section(sprintf("Cohort %d of %d: %s", i, length(files), nm))
    oi <- utils::modifyList(o, list(input = unname(files[i]), study_id = nm,
                                    clin = clin_for(files[i])))
    r <- tryCatch(run_predict(oi, show_banner = FALSE, show_done = FALSE),
                  error = function(e) e)
    rows[[nm]] <- cohort_summary(nm, r)
    if (inherits(r, "error")) ui_warn("{nm} failed: {conditionMessage(r)}")
  }

  tab <- do.call(rbind, rows)
  pooled <- NULL
  if (any(tab$Studies > 0, na.rm = TRUE)) {
    ui_section("All studies pooled")
    pooled <- tryCatch(run_compare(list(results = o$out, reference = "xTMB",
                                        sig_info = if (!is.null(o$sig_dir)) o$sig_info),
                                   show_banner = FALSE, show_done = FALSE),
                       error = function(e) { ui_warn("Pooling failed: {conditionMessage(e)}"); NULL })
  }

  ui_section("Summary")
  ui_table <- getFromNamespace("ui_table", "xtmb")
  ui_table(tab)
  n_ok <- sum(tab$Status == "done")
  if (n_ok == nrow(tab)) {
    ui_ok("All {nrow(tab)} cohort{?s} done in {format_secs(t0)}.")
  } else {
    ui_warn("{n_ok} of {nrow(tab)} cohorts done; see the messages above for the others.")
  }
  ui_info("Scores per cohort:   {.file {file.path(o$out, 'xtmb_score')}/<cohort>/}")
  ui_info("Outcomes per study:  {.file {file.path(o$out, 'io_analysis')}/<cohort>__<cancer>__<treatment>/}")
  if (!is.null(pooled)) {
    ui_info("All studies pooled:  {.file {file.path(o$out, 'io_analysis', 'pooled')}/} (meta_analysis_ranking.csv, xtmb_vs_feature.csv, xtmb_feature_correlation.csv, xtmb_plus_signature.csv)")
  }
  if (n_ok < nrow(tab)) quit(status = 1)
}

# A heading above the numbered steps: a double line, the same width as the steps
ui_section <- function(title) {
  if (isTRUE(getOption("xtmb.quiet"))) return(invisible())
  cat("\n", format(cli::rule(left = cli::style_bold(title), line = 2,
                              line_col = "cyan", width = 60)), "\n", sep = "")
}

format_secs <- function(t0) {
  s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (s < 60) sprintf("%.0f s", s) else sprintf("%.1f min", s / 60)
}

# One summary row per cohort
cohort_summary <- function(nm, r) {
  if (inherits(r, "error")) {
    return(data.frame(Cohort = nm, Samples = NA, Coverage = "-", `DNA TMB rho` = "-",
                      Studies = NA, Status = "failed", check.names = FALSE))
  }
  fl <- table(factor(r$scores$coverage_flag, c("OK", "WARN", "FAIL")))
  cov <- if (fl[["OK"]] == nrow(r$scores)) "all OK" else
    paste(paste(fl[fl > 0], names(fl)[fl > 0]), collapse = ", ")
  rho <- "-"
  if (!is.null(r$validation)) {
    pr <- r$validation$summary[r$validation$summary$cancer_type == "ALL (pooled)", ][1, ]
    if (is.finite(pr$spearman_rho)) rho <- sprintf("%.2f (n=%d)", pr$spearman_rho, pr$n)
  }
  data.frame(Cohort = nm, Samples = nrow(r$scores), Coverage = cov,
             `DNA TMB rho` = rho, Studies = length(r$io_dirs), Status = "done",
             check.names = FALSE)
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
      where <- if (length(unique(r$Study)) > 1) paste0(" (", s, ")") else ""
      ui_ok("{lab}{where}: xTMB ranks {rk} of {nrow(rs)} features by p-value (with DNA TMB and signatures)")
    }
  }
}

# Combine the IO results of several studies: ranking, head-to-head, correlation,
# and signature + xTMB combination.
# By default it reads data/results/io_analysis/ and uses the latest run of each study.
run_compare <- function(o, show_banner = TRUE, show_done = TRUE) {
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
  if (show_banner) {
    ui_banner()
    ui_step("", "Comparing features across studies")
  }
  ui_info("{length(files)} stud{?y/ies}: {.file {basename(dirname(dirname(files)))}}")
  sig_info <- o$sig_info
  if (!is.null(sig_info) && !file.exists(sig_info)) sig_info <- NULL
  cmp <- xtmb_compare_studies(files, reference = o$reference, sig_info = sig_info)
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
    wr(data.table::rbindlist(lapply(assoc, data.table::fread), fill = TRUE), "per_study_associations.csv")
  }
  wr(cmp$ranking, "meta_analysis_ranking.csv")
  wr(cmp$head_to_head, "xtmb_vs_feature.csv")
  wr(cmp$correlation, "xtmb_feature_correlation.csv")
  wr(cmp$per_study, "per_study_associations_per_sd.csv")

  # Signature alone vs signature + xTMB (response)
  if (!is.null(cmp$combination)) {
    cb <- cmp$combination
    ui_ok(paste0(
      "Combination: adding {o$reference} raised the AUC for {sum(cb$AUC_gain > 0, na.rm = TRUE)} of ",
      "{nrow(cb)} signature-study pairs ({sum(cb$AUC_gain > 0 & cb$DeLong_Pval < 0.05, na.rm = TRUE)} ",
      "significant, paired DeLong p < 0.05); median AUC gain {round(stats::median(cb$AUC_gain, na.rm = TRUE), 3)}"
    ))
    wr(cb, "xtmb_plus_signature.csv")
    wr(cmp$combination_by_study, "xtmb_plus_signature_by_study.csv")
    wr(cmp$combination_by_signature, "xtmb_plus_signature_by_signature.csv")
  } else if (is.null(sig_info)) {
    ui_info("No signature information: combination tables skipped (give --sig_info).")
  }
  writeLines(files, file.path(out_dir, "studies_used.txt"))
  written <- c(written, "studies_used.txt")

  if (show_done) ui_done(t0, paste0(out_dir, "/"), written)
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
    if (!is.null(o$input) && dir.exists(o$input)) run_all(o) else run_predict(o)
  } else if (cmd == "compare-io") {
    p <- OptionParser(usage = "pixi run compare-io [options]", option_list = list(
      make_option("--results", type = "character", default = "data/results",
                  help = "Results folder; the latest run of each study in <results>/io_analysis/ is used [default: %default]"),
      make_option("--features", type = "character",
                  help = "Instead of --results: IO_features.csv files to use (glob, or comma-separated)"),
      make_option("--reference", type = "character", default = "xTMB",
                  help = "Feature compared with all others [default: %default]"),
      make_option("--sig_info", type = "character",
                  default = "data/procdata/signature_information.csv",
                  help = "Signature directions, for the xTMB + signature combination [default: %default]"),
      make_option("--out", type = "character",
                  help = "Output folder [<results>/io_analysis/pooled]")))
    run_compare(parse_args(p, args = rest))
  } else if (cmd == "check-install") {
    ui_banner()
    ui_step(1, "Installation check")
    v <- xtmb_check_install()
    if (!isTRUE(v$pass)) quit(status = 1)
  } else {
    cat("xTMB: predict tumour mutational burden from RNA-seq\n\n",
        "  pixi run predict --input <file> [--clin <file>]   score your data\n",
        "  pixi run predict --help                           all options + examples\n",
        "  pixi run check-install                            installation check\n",
        "  pixi run xtmb_analysis                            score + IO analysis on every cohort in data/icb/\n",
        "  pixi run compare-io                               compare xTMB with DNA TMB + signatures across studies\n", sep = "")
  }
}

tryCatch(main(), error = function(e) {
  msg <- conditionMessage(e)
  if (!inherits(e, "rlang_error")) msg <- paste0(cli::col_red(cli::symbol$cross), " ", msg)
  message("\n", msg)
  quit(status = 1)
})
