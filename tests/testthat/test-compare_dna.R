options(xtmb.quiet = TRUE)

test_that("validation reports Spearman rho per cancer type and pooled", {
  res <- xtmb_predict(xtmb_example("expr"), clin = xtmb_example("clin"))
  val <- xtmb_compare_dna(res)
  s <- val$summary
  expect_setequal(s$cancer_type[s$level == "cancer type"], c("Melanoma", "Bladder"))
  sk <- res[res$cancer_type == "Melanoma", ]
  expect_equal(s$spearman_rho[s$cancer_type == "Melanoma"],
               unname(cor(sk$xtmb_score, sk$dna_tmb, method = "spearman")))
  expect_true(s$auc_top20[s$cancer_type == "ALL (pooled)"] > 0.5)
  # median row = median of the cancer-type rows, no p-value
  per <- s[s$level == "cancer type", ]
  md  <- s[s$level == "median of cancer types", ]
  expect_equal(md$spearman_rho, median(per$spearman_rho))
  expect_equal(md$auc_top20, median(per$auc_top20))
  expect_equal(md$n_cancer_types, 2)
  expect_true(is.na(md$p_value))
})

test_that("top-20% TMB-high is set within each cancer type, as in training", {
  res <- xtmb_predict(xtmb_example("expr"), clin = xtmb_example("clin"))
  val <- xtmb_compare_dna(res)
  for (ct in c("Melanoma", "Bladder")) {
    dd  <- val$data[val$data$cancer_type == ct, ]
    thr <- quantile(dd$dna_tmb, 0.8, type = 7)
    expect_equal(dd$high_top20, dd$dna_tmb >= thr)
  }
  # pooled rho uses DNA TMB ranked 0-1 within cancer type, (rank - 1) / (n - 1)
  rk <- ave(val$data$dna_tmb, val$data$cancer_type,
            FUN = function(x) (rank(x) - 1) / (length(x) - 1))
  expect_equal(val$data$dna_tmb_rank, rk)
  s <- val$summary
  expect_equal(s$spearman_rho[s$cancer_type == "ALL (pooled)"],
               unname(cor(val$data$xtmb_score, rk, method = "spearman")))
  expect_equal(s$aupr_baseline_top20[s$cancer_type == "Melanoma"],
               mean(val$data$high_top20[val$data$cancer_type == "Melanoma"]))
})

test_that("validation needs dna_tmb and handles small groups", {
  res <- xtmb_predict(xtmb_example("expr"))
  expect_error(xtmb_compare_dna(res), "dna_tmb")
  clin <- read.csv(xtmb_example("clin")); clin$cancer_type[1:3] <- "RARE"
  val <- xtmb_compare_dna(res, clin = clin)
  expect_true(is.na(val$summary$spearman_rho[val$summary$cancer_type == "RARE"]))
})

test_that("the AUC and AUPR helpers match hand calculations", {
  s <- c(0.1, 0.4, 0.35, 0.8); y <- c(FALSE, FALSE, TRUE, TRUE)
  expect_equal(xtmb:::auc_mw(s, y), 0.75)
  # PR points (recall, precision): (0,1) (.5,1) (.5,.5) (1,2/3) (1,.5)
  expect_equal(xtmb:::aupr_trapezoid(s, y), 0.5 + 0.5 * (0.5 + 2/3) / 2)
})
