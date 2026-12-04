options(xtmb.quiet = TRUE)

test_that("the sample sheet must match the expression samples", {
  clin <- read.csv(xtmb_example("clin"))
  expect_error(xtmb_read_input(xtmb_example("expr"), clin = clin[-1, ]), "don't match")
  bad <- clin; bad$sampleid <- paste0("X", bad$sampleid)
  expect_error(xtmb_read_input(xtmb_example("expr"), clin = bad), "No sample ID matches")
  names(clin)[1] <- "Sample"
  expect_error(xtmb_read_input(xtmb_example("expr"), clin = clin), "sampleid")
})

test_that("bad inputs give clear errors", {
  expect_error(xtmb_read_input("no_such_file.csv"), "not found")
  f <- tempfile(fileext = ".xlsx"); file.create(f)
  expect_error(xtmb_read_input(f), "Unrecognised file type")
  m <- matrix(1, 2, 2, dimnames = list(c("A", "B"), c("S1", "S1")))
  expect_error(xtmb_read_input(m), "unique")
})

test_that("SE assays are chosen by name or detected", {
  skip_if_not_installed("SummarizedExperiment")
  x <- xtmb_read_input(xtmb_example("se"))
  expect_equal(x$source$assay, "expr")
  expect_error(xtmb_read_input(xtmb_example("se"), assay = "nope"), "No assay")
})

test_that("expr is picked first and old sample_id is accepted", {
  expect_equal(pick_assay(c("snv", "expr", "cna"), NULL, "experiment"), "expr")
  expect_equal(pick_assay(c("counts", "expr", "tpm"), NULL), "expr")
  expect_equal(pick_assay(c("counts", "log2tpm"), NULL), "log2tpm")

  clin <- read.csv(xtmb_example("clin"))
  names(clin)[names(clin) == "sampleid"] <- "sample_id"
  x <- xtmb_read_input(xtmb_example("expr"), clin = clin)
  expect_true("sampleid" %in% names(x$clin))
})
