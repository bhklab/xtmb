# Predict xTMB scores from RNA-seq data.

VALUE_TYPES <- c(
  "auto", "tpm", "counts", "log2tpm",
  "log2tpm_pseudo0.001", "ln_tpm"
)

#' Predict xTMB scores from RNA-seq
#'
#' Predicts xTMB using a pretrained model. Gene mapping, normalization,
#' and log transformation are handled automatically.
#'
#' @inheritParams xtmb_read_input
#' @param input Expression data as a file path, matrix, SummarizedExperiment,
#'   MultiAssayExperiment, or output from xtmb_read_input().
#' @param values Expression scale:
#'   - "auto": Automatically detect the expression scale (default).
#'   - "tpm": TPM values.
#'   - "counts": Raw counts.
#'   - "log2tpm": log2(TPM + 1).
#'   - "log2tpm_pseudo0.001": log2(TPM + 0.001).
#'   - "ln_tpm": ln(TPM + 1).
#' @param model Model from xtmb_load_model(). Uses the default model if NULL.
#' @param quiet If TRUE, suppress progress messages.
#' @return A data frame with one row per sample:
#'   - sampleid: Sample identifier.
#'   - xtmb_score: Predicted within-cancer TMB rank (approximately 0-1).
#'   - xtmb_sd: Standard deviation of predictions across the models.
#'   - gene_coverage_pct: Percentage of model genes available.
#'   - weight_coverage_pct: Percentage of model weight covered.
#'   - coverage_flag: OK (>=90%), WARN (40-90%), or FAIL (<40%).
#'   - model_version: Model version used for prediction.
#'   - Sample sheet columns, if provided.
#'
#'   Missing genes and input information are stored as attributes.
#' @examples
#' res <- xtmb_predict(xtmb_example("expr"), clin = xtmb_example("clin"))
#' head(res)
#' @export
xtmb_predict <- function(input, clin = NULL, assay = NULL, experiment = NULL,
                         values = "auto", model = NULL, quiet = FALSE) {

  old <- options(xtmb.quiet = isTRUE(quiet) || ui_quiet())
  on.exit(options(old))

  values <- match.arg(values, VALUE_TYPES)

  if (is.null(model)) {
    model <- xtmb_load_model()
  }

  # Read expression data
  if (inherits(input, "xtmb_input")) {
    x <- input

    if (!is.null(clin)) {
      x$clin <- match_clin(read_clin(clin), colnames(x$expr))
    }
  } else {
    x <- xtmb_read_input(input, clin = clin, assay = assay, experiment = experiment)
  }

  expr <- x$expr

  # Detect expression scale
  detected <- detect_value_scale(expr)

  labels <- c(
    tpm = "TPM",
    counts = "raw counts",
    log2tpm = "log2(TPM + 1)",
    log2tpm_pseudo0.001 = "log2(TPM + 0.001)",
    ln_tpm = "ln(TPM + 1)"
  )

  if (values == "auto") {
    values <- detected
    label <- labels[[values]]

    ui_ok("Values: {label} (detected) {cli::symbol$arrow_right} log2(TPM + 1)")

  } else {
    ui_ok("Values: {values} (provided) {cli::symbol$arrow_right} log2(TPM + 1)")

    if (values %in% c("tpm", "counts") &&
        detected %in% c("log2tpm", "log2tpm_pseudo0.001")) {
      ui_warn("Values appear log-transformed, but {.arg values} is set to {.val {values}}. Check the input.")
    }
  }

  # Map gene IDs to model gene symbols
  linear <- values %in% c("tpm", "counts")
  mapped <- map_gene_ids(expr, model, linear = linear)

  n_model <- sum(rownames(model$W) %in% rownames(mapped$mat))
  n_total <- nrow(model$W)
  n_found <- format(n_model, big.mark = ",")
  n_all <- format(n_total, big.mark = ",")

  # xTMB works on gene symbols; Ensembl IDs are converted and the run says so
  if (mapped$id_type == "ensembl") {
    ui_ok("Gene IDs: Ensembl, converted to gene symbols (GENCODE v26); {.strong {n_found}}/{n_all} model genes found")
    if (mapped$n_unmapped > 0) {
      ui_info("{format(mapped$n_unmapped, big.mark = ',')} Ensembl IDs have no gene symbol in GENCODE v26 and were ignored.")
    }
  } else {
    ui_ok("Gene IDs: gene symbols; {.strong {n_found}}/{n_all} model genes found")
  }

  if (n_model < 0.5 * n_total) {
    ui_warn("Fewer than half of the model genes were found. Check the gene IDs.")
  }

  # Check gene coverage before converting counts to TPM
  if (values == "counts" && n_model > 0) {
    n_genes <- sum(rownames(mapped$mat) %in% model$genes$gene_name)

    if (n_genes < 10000) {
      ui_warn("Counts are converted to TPM using {format(n_genes, big.mark = ',')} genes. Provide all genes for accurate TPM calculation.")
    }
  }

  # Convert expression to log2(TPM + 1)
  log_expr <- suppressWarnings(
    scale_converters()[[values]](mapped$mat, model)
  )

  # Predict xTMB scores
  res <- score_xtmb(log_expr, model)
  res$xtmb_score_clamped <- NULL

  # Summarize model coverage
  n_flag <- table(factor(res$coverage_flag, levels = c("OK", "WARN", "FAIL")))
  median_coverage <- round(stats::median(res$weight_coverage_pct), 1)
  n_models <- length(model$intercept)

  ui_ok("Scored {.strong {nrow(res)}} sample{?s} using {n_models} models.")
  ui_ok("Median weight coverage: {.strong {median_coverage}%} (OK {n_flag[['OK']]} | WARN {n_flag[['WARN']]} | FAIL {n_flag[['FAIL']]})")

  low <- res$sampleid[res$coverage_flag != "OK"]

  if (length(low)) {
    ui_warn("{length(low)} sample{?s} flagged WARN/FAIL: {.val {utils::head(low, 5)}}. See the missing-genes report.")
  }

  # Add sample metadata
  if (!is.null(x$clin)) {
    extra <- x$clin[, setdiff(names(x$clin), names(res)), drop = FALSE]
    idx <- match(res$sampleid, x$clin$sampleid)

    res <- cbind(res, extra[idx, , drop = FALSE])
    rownames(res) <- NULL
  }

  # Store missing genes and input information
  attr(res, "missing_genes") <- xtmb_missing_genes(log_expr, model)

  attr(res, "input_info") <- list(
    format = switch(x$source$format, table = "CSV/TSV", x$source$format),
    file = x$source$file,
    assay = x$source$assay %||% NA,
    experiment = x$source$experiment %||% NA,
    values = values,
    values_detected = detected,
    input_scale = unname(labels[values]),
    scored_on = "log2(TPM + 1)",
    input_range = value_range(expr),
    scored_range = value_range(log_expr[rownames(log_expr) %in% rownames(model$W), , drop = FALSE]),
    gene_id_type = mapped$id_type,
    gene_ids_input = if (mapped$id_type == "ensembl") "Ensembl IDs" else "gene symbols",
    gene_ids_scored_on = "gene symbols",
    gene_ids_converted = if (mapped$id_type == "ensembl") "Ensembl to gene symbol (GENCODE v26)" else "none",
    gene_id_examples = gene_id_examples(rownames(expr), model, mapped$id_type),
    n_gene_ids_unmapped = mapped$n_unmapped,
    n_genes_input = nrow(expr),
    n_samples = ncol(expr),
    n_model_genes_found = n_model,
    n_model_genes = n_total,
    model_version = model$version,
    package_version = as.character(utils::packageVersion("xtmb"))
  )

  res
}


# Minimum, median and maximum of the finite values, for run_info.json
#' @noRd
value_range <- function(mat) {
  v <- as.numeric(as.matrix(mat))
  v <- v[is.finite(v)]
  if (!length(v)) return(list(min = NA, median = NA, max = NA))
  q <- stats::quantile(v, c(0, 0.5, 1), names = FALSE)
  list(min = signif(q[1], 4), median = signif(q[2], 4), max = signif(q[3], 4))
}


# A few input gene IDs and the gene symbol each was scored as, for run_info.json
#' @noRd
gene_id_examples <- function(ids, model, id_type, n = 3) {
  if (id_type == "ensembl") {
    ref <- sub("\\..*$", "", model$genes$gene_id)
    sym <- model$genes$gene_name[match(sub("\\..*$", "", ids), ref)]
  } else {
    sym <- ids
  }
  ok <- which(!is.na(sym) & sym %in% rownames(model$W))
  ok <- utils::head(ok, n)
  paste(ids[ok], "->", sym[ok])
}
