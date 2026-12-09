options(xtmb.quiet = TRUE)
m   <- xtmb_load_model()
ref <- read.csv(xtmb_example("reference"))
tpm <- {
  d <- data.table::fread(xtmb_example("expr"), data.table = FALSE)
  x <- as.matrix(d[, -1]); rownames(x) <- d[[1]]; x
}

test_that("scores equal the mean of intercept + W'x over the 50 repeats", {
  res <- xtmb_predict(tpm, values = "tpm", model = m)
  l2  <- log2(tpm[rownames(m$W), ] + 1)
  manual <- colMeans(t(crossprod(l2, m$W)) + m$intercept)
  expect_equal(res$xtmb_score, unname(manual), tolerance = 1e-12)
})

test_that("scores reproduce the original glmnet reference", {
  res <- xtmb_predict(xtmb_example("expr"), model = m)
  expect_equal(res$xtmb_score, ref$xtmb_score, tolerance = 1e-8)
})

test_that("CSV, SummarizedExperiment and MultiAssayExperiment give the same scores", {
  skip_if_not_installed("MultiAssayExperiment")
  a <- xtmb_predict(xtmb_example("expr"), model = m)
  b <- xtmb_predict(xtmb_example("se"), model = m)
  c <- xtmb_predict(xtmb_example("mae"), model = m)   # one experiment: picked automatically
  expect_equal(a$xtmb_score, b$xtmb_score, tolerance = 1e-8)   # SE holds log2(TPM + 1)
  expect_equal(a$xtmb_score, c$xtmb_score, tolerance = 1e-8)
  expect_true(all(c("cancer_type", "dna_tmb") %in% names(b)))   # colData joined
})

test_that("TPM, log2(TPM + 1) and Ensembl IDs give the same scores", {
  a <- xtmb_predict(tpm, values = "tpm", model = m)
  b <- xtmb_predict(log2(tpm + 1), values = "log2tpm", model = m)
  expect_equal(a$xtmb_score, b$xtmb_score, tolerance = 1e-10)
  ens <- tpm
  rownames(ens) <- m$genes$gene_id[match(rownames(tpm), m$genes$gene_name)]
  ens <- ens[!is.na(rownames(ens)), ]
  e <- xtmb_predict(ens, values = "tpm", model = m)
  expect_equal(a$xtmb_score, e$xtmb_score, tolerance = 1e-10)
})

test_that("auto-detection recognises TPM, counts and log values", {
  expect_equal(xtmb:::detect_value_scale(tpm), "tpm")
  expect_equal(xtmb:::detect_value_scale(log2(tpm + 1)), "log2tpm")
  expect_equal(xtmb:::detect_value_scale(round(tpm * 50)), "counts")
})

test_that("missing genes lower coverage and are flagged", {
  drop <- names(sort(-rowSums(abs(m$W))))[1:800]       # the most important genes
  res  <- xtmb_predict(tpm[setdiff(rownames(tpm), drop), ], values = "tpm", model = m)
  expect_true(all(res$weight_coverage_pct < 90))
  expect_true(all(res$coverage_flag %in% c("WARN", "FAIL")))
  expect_gt(nrow(attr(res, "missing_genes")), 0)
})

test_that("coverage flags use the 90% / 40% cut-offs", {
  expect_equal(xtmb:::coverage_flag(c(95, 90, 89.9, 50, 40, 39.9)),
               c("OK", "OK", "WARN", "WARN", "WARN", "FAIL"))
})
