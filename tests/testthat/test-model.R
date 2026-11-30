test_that("the bundled model loads and passes its checksums", {
  expect_true("xtmb_v1.0" %in% xtmb_list_models())
  m <- xtmb_load_model()
  expect_s3_class(m, "xtmb_model")
  expect_equal(nrow(m$W), 4051)
  expect_equal(length(m$intercept), 50)
})

test_that("a corrupted model file is caught", {
  src <- system.file("model", "xtmb_v1.0", package = "xtmb")
  tmp <- file.path(tempdir(), "xtmb_corrupt"); dir.create(tmp, showWarnings = FALSE)
  file.copy(list.files(src, full.names = TRUE), tmp, overwrite = TRUE)
  cat("x", file = file.path(tmp, "genes.tsv.gz"), append = TRUE)
  expect_error(xtmb_load_model(path = tmp), "checksum")
})
