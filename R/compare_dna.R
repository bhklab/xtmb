#' Compare xTMB with DNA-based TMB
#'
#' Evaluates xTMB predictions using Spearman correlation, AUROC, and AUPR.
#' DNA TMB is ranked within each cancer type and TMB assay.
#'
#' @param scores Output from xtmb_predict().
#' @param clin Optional sample sheet with sample_id, cancer_type, dna_tmb
#'   (mut/Mb), and tmb_assay (if available).
#' @param min_n Minimum number of samples for correlation. Default is 10.
#' @param quiet If TRUE, suppress messages.
#' @return A list with summary statistics and sample-level data.
#' @examples
#' res <- xtmb_predict(xtmb_example("expr"), clin = xtmb_example("clin"))
#' val <- xtmb_compare_dna(res)
#' val$summary
#' @export
xtmb_compare_dna <- function(scores, clin = NULL, min_n = 10, quiet = FALSE) {
  old <- options(xtmb.quiet = isTRUE(quiet) || ui_quiet())
  on.exit(options(old))

  # Check input scores
  if (!all(c("sample_id", "xtmb_score") %in% names(scores))) {
    ui_abort("{.arg scores} must be the output of {.fn xtmb_predict}.")
  }

  d <- scores

  # Add clinical data if provided
  if (!is.null(clin)) {
    cl <- read_clin(clin)
    d <- d[, setdiff(names(d), setdiff(names(cl), "sample_id")), drop = FALSE]
    d <- merge(d, cl, by = "sample_id", all.x = TRUE, sort = FALSE)
  }

  required <- c("cancer_type", "dna_tmb")
  missing <- setdiff(required, names(d))

  if (length(missing)) {
    ui_abort(
      "The sample sheet must include {.field {missing}}.",
      hint = "See the template: {.file {xtmb_example('template')}}"
    )
  }

  # Clean clinical data
  d$dna_tmb <- suppressWarnings(as.numeric(as.character(d$dna_tmb)))
  d$cancer_type <- as.character(d$cancer_type)

  if (!"tmb_assay" %in% names(d)) {
    d$tmb_assay <- "unspecified"
  }

  d$tmb_assay <- as.character(d$tmb_assay)
  d$tmb_assay[is.na(d$tmb_assay) | d$tmb_assay == ""] <- "unspecified"

  d <- d[
    is.finite(d$dna_tmb) & is.finite(d$xtmb_score) &
      !is.na(d$cancer_type),
    , drop = FALSE
  ]

  if (!nrow(d)) {
    ui_abort("No samples have both xTMB scores and valid DNA TMB values.")
  }

  n_assay <- length(unique(d$tmb_assay))
  ui_ok("Found DNA TMB for {nrow(d)} samples across {n_assay} assay(s).")

  # Rank DNA TMB within each cancer type and assay
  # Define TMB-high using the 80th percentile
  d$dna_tmb_rank <- NA_real_
  d$high_top20 <- FALSE

  groups <- split(
    seq_len(nrow(d)),
    list(d$cancer_type, d$tmb_assay),
    drop = TRUE
  )

  for (g in groups) {
    x <- d$dna_tmb[g]
    threshold <- stats::quantile(x, 0.8, names = FALSE)

    d$high_top20[g] <- x >= threshold

    if (length(x) > 1) {
      d$dna_tmb_rank[g] <- (rank(x) - 1) / (length(x) - 1)
    }
  }

  # Calculate AUROC and AUPR
  discrimination <- function(score, high) {
    valid <- sum(high) >= 2 && sum(!high) >= 2

    list(
      n_high_top20 = sum(high),
      auc_top20 = if (valid) auc_mw(score, high) else NA_real_,
      aupr_top20 = if (valid) aupr_trapezoid(score, high) else NA_real_,
      aupr_baseline_top20 = if (valid) mean(high) else NA_real_
    )
  }

  # Calculate metrics for one group
  calculate_metrics <- function(sub, level, label = sub$cancer_type[1]) {
    n <- nrow(sub)
    rho <- p <- NA_real_

    valid <- is.finite(sub$dna_tmb_rank)
    x <- sub$xtmb_score[valid]
    y <- sub$dna_tmb_rank[valid]

    if (length(x) >= min_n &&
        length(unique(x)) > 1 &&
        length(unique(y)) > 1) {

      test <- suppressWarnings(
        stats::cor.test(x, y, method = "spearman", exact = FALSE)
      )

      rho <- unname(test$estimate)
      p <- test$p.value
    }

    data.frame(
      level = level,
      cancer_type = label,
      tmb_assay = sub$tmb_assay[1],
      n = n,
      n_cancer_types = length(unique(sub$cancer_type)),
      spearman_rho = rho,
      p_value = p,
      discrimination(sub$xtmb_score, sub$high_top20),
      stringsAsFactors = FALSE
    )
  }

  # Calculate median across cancer types
  median_metric <- function(x) {
    if (sum(is.finite(x)) > 1) {
      stats::median(x, na.rm = TRUE)
    } else {
      NA_real_
    }
  }

  # Evaluate each TMB assay separately
  rows <- list()

  for (assay in sort(unique(d$tmb_assay))) {
    da <- d[d$tmb_assay == assay, , drop = FALSE]

    # Cancer-specific results
    per <- do.call(
      rbind,
      lapply(
        split(da, da$cancer_type),
        calculate_metrics,
        level = "cancer type"
      )
    )

    rows[[length(rows) + 1]] <- per

    # Pooled results
    rows[[length(rows) + 1]] <- calculate_metrics(
      da, "pooled", "ALL (pooled)"
    )

    # Median performance across cancer types
    if (sum(is.finite(per$spearman_rho)) > 1) {
      m <- per[1, , drop = FALSE]

      m$level <- "median of cancer types"
      m$cancer_type <- "ALL (median of cancer types)"
      m$n <- sum(per$n)
      m$n_cancer_types <- nrow(per)
      m$p_value <- NA_real_
      m$n_high_top20 <- sum(per$n_high_top20)

      metrics <- c(
        "spearman_rho", "auc_top20",
        "aupr_top20", "aupr_baseline_top20"
      )

      for (metric in metrics) {
        m[[metric]] <- median_metric(per[[metric]])
      }

      rows[[length(rows) + 1]] <- m
    }
  }

  summary <- do.call(rbind, rows)
  rownames(summary) <- NULL

  # Report small groups
  small <- summary$level == "cancer type" & summary$n < min_n

  if (any(small)) {
    ui_info("{sum(small)} cancer type(s) have fewer than {min_n} samples.")
  }

  # Display results
  show <- summary

  for (metric in c("spearman_rho", "auc_top20", "aupr_top20")) {
    show[[metric]] <- ifelse(
      is.finite(show[[metric]]),
      sprintf("%.2f", show[[metric]]),
      "-"
    )
  }

  cols <- c(
    "cancer_type",
    if (n_assay > 1) "tmb_assay",
    "n", "spearman_rho", "auc_top20", "aupr_top20"
  )

  ui_table(show[, cols, drop = FALSE], highlight = "spearman_rho")
  ui_info("TMB-high is defined using the 80th percentile of DNA TMB within each cancer type and assay.")

  list(summary = summary, data = d)
}


# Calculate AUROC using the Mann-Whitney U statistic
#' @noRd
auc_mw <- function(score, positive) {
  r <- rank(score)
  n1 <- sum(positive)
  n0 <- sum(!positive)

  (sum(r[positive]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}


# Calculate AUPR using trapezoidal integration
#' @noRd
aupr_trapezoid <- function(score, positive) {
  lab <- as.integer(positive)
  ord <- order(score, decreasing = TRUE)

  tp <- cumsum(lab[ord] == 1L)
  fp <- cumsum(lab[ord] == 0L)

  recall <- c(0, tp / sum(lab))
  precision <- c(tp[1] / (tp[1] + fp[1]), tp / (tp + fp))

  sum(diff(recall) *
        (utils::head(precision, -1) + utils::tail(precision, -1)) / 2)
}