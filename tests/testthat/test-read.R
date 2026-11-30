options(xtmb.quiet = TRUE)

test_that("the sample sheet must match the expression samples", {
  clin <- read.csv(xtmb_example("clin"))
  expect_error(xtmb_read(xtmb_example("expr"), clin = clin[-1, ]), "don't match")
  bad <- clin; bad$sample_id <- paste0("X", bad$sample_id)
  expect_error(xtmb_read(xtmb_example("expr"), clin = bad), "No sample ID matches")
  names(clin)[1] <- "Sample"
  expect_error(xtmb_read(xtmb_example("expr"), clin = clin), "sample_id")
})

test_that("bad inputs give clear errors", {
  expect_error(xtmb_read("no_such_file.csv"), "not found")
  f <- tempfile(fileext = ".xlsx"); file.create(f)
  expect_error(xtmb_read(f), "Unrecognised file type")
  m <- matrix(1, 2, 2, dimnames = list(c("A", "B"), c("S1", "S1")))
  expect_error(xtmb_read(m), "unique")
})

test_that("SE assays are chosen by name or detected", {
  skip_if_not_installed("SummarizedExperiment")
  x <- xtmb_read(xtmb_example("se"))
  expect_equal(x$source$assay, "gene_expression")
  expect_error(xtmb_read(xtmb_example("se"), assay = "nope"), "No assay")
})
