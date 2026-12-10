# Calculate xTMB scores by averaging predictions across the model ensemble.

# Score expression data on the log2(TPM + 1) scale
#' @noRd
score_xtmb <- function(expr, model) {
  if (!inherits(model, "xtmb_model")) {
    stop("Model must come from xtmb_load_model().", call. = FALSE)
  }

  # Match expression data to model genes
  model_genes <- rownames(model$W)
  X <- matrix(
    0,
    nrow = length(model_genes),
    ncol = ncol(expr),
    dimnames = list(model_genes, colnames(expr))
  )

  available <- intersect(model_genes, rownames(expr))
  X[available, ] <- as.matrix(expr[available, , drop = FALSE])

  # Track available genes and replace missing values with zero
  present <- matrix(
    FALSE,
    nrow = length(model_genes),
    ncol = ncol(expr),
    dimnames = dimnames(X)
  )

  present[available, ] <- !is.na(X[available, , drop = FALSE])
  X[is.na(X)] <- 0

  # Calculate predictions for each model
  per_repeat <- t(crossprod(X, model$W)) + model$intercept
  score <- colMeans(per_repeat)

  # Calculate gene and weight coverage per sample
  abs_weights <- abs(model$W)
  gene_cov <- 100 * colMeans(present)

  weight_frac <- sweep(
    crossprod(present * 1, abs_weights),
    2, colSums(abs_weights), "/"
  )

  weight_cov <- 100 * rowMeans(weight_frac)

  # Return sample-level predictions
  data.frame(
    sampleid = colnames(expr),
    xtmb_score = unname(score),
    xtmb_score_clamped = unname(pmin(pmax(score, 0), 1)),
    xtmb_sd = unname(apply(per_repeat, 2, stats::sd)),
    gene_coverage_pct = unname(round(gene_cov, 2)),
    weight_coverage_pct = unname(round(weight_cov, 2)),
    coverage_flag = coverage_flag(weight_cov),
    model_version = model$version,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}


# Assign coverage flags based on model weight coverage.
# Cut-offs from a gene-removal test on TCGA.
#' @noRd
coverage_flag <- function(pct, warn = 90, fail = 40) {
  unname(ifelse(pct < fail, "FAIL", ifelse(pct < warn, "WARN", "OK")))
}


#' Identify missing model genes
#'
#' Identifies model genes that are missing from the input data.
#' Genes are ranked by selection frequency and coefficient magnitude.
#'
#' @param expr Genes-by-samples matrix with gene symbols as row names.
#' @param model Model from xtmb_load_model().
#' @param min_frac Minimum fraction of models selecting a gene.
#'   Default is 0 (report all missing model genes).
#' @return A data frame containing:
#'   - gene: Missing gene symbol.
#'   - pct_repeats: Percentage of models selecting the gene.
#'   - mean_abs_coef: Mean absolute non-zero coefficient.
#' @export
xtmb_missing_genes <- function(expr, model, min_frac = 0) {

  # Identify model genes selected in at least min_frac of models
  stable_genes <- model$sel_frac[model$sel_frac >= min_frac]
  missing <- setdiff(names(stable_genes), rownames(expr))

  if (!length(missing)) {
    return(data.frame(
      gene = character(),
      pct_repeats = numeric(),
      mean_abs_coef = numeric()
    ))
  }

  # Calculate importance of missing genes
  weights <- model$W[missing, , drop = FALSE]

  out <- data.frame(
    gene = missing,
    pct_repeats = round(100 * stable_genes[missing], 1),
    mean_abs_coef = signif(
      rowSums(abs(weights)) / rowSums(weights != 0), 4
    ),
    row.names = NULL
  )

  # Sort by gene importance
  out[order(-out$pct_repeats * out$mean_abs_coef), ]
}