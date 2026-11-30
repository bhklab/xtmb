# Optional: compare with the original glmnet fits on TCGA samples. Needs local data, so
# it only runs when XTMB_TCGA_RDS (an expression SE with assay expr_log2tpm) and
# XTMB_FIT_RDS (lasso_results_prcoding.rds) are set.
test_that("package scores match glmnet on TCGA data", {
  se_rds <- Sys.getenv("XTMB_TCGA_RDS"); fit_rds <- Sys.getenv("XTMB_FIT_RDS")
  skip_if(!nzchar(se_rds) || !nzchar(fit_rds), "XTMB_TCGA_RDS / XTMB_FIT_RDS not set")
  skip_if_not_installed("glmnet"); skip_if_not_installed("SummarizedExperiment")
  se <- readRDS(se_rds)
  x  <- as.matrix(SummarizedExperiment::assay(se, "expr_log2tpm"))[, seq_len(min(100, ncol(se)))]
  reps <- Filter(function(m) !is.null(m$fit), readRDS(fit_rds)$metadata)
  ref <- rowMeans(sapply(reps, function(m) {
    g <- m$selected_hvgs; X <- matrix(0, ncol(x), length(g), dimnames = list(colnames(x), g))
    cm <- intersect(g, rownames(x)); X[, cm] <- t(x[cm, ])
    as.numeric(stats::predict(m$fit, newx = X, s = "lambda.min")[, 1])
  }))
  res <- xtmb_predict(x, values = "log2tpm", quiet = TRUE)
  expect_equal(res$xtmb_score, unname(ref), tolerance = 1e-12)
})
