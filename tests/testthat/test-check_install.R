test_that("the installation check passes", {
  v <- xtmb_check_install(quiet = TRUE)
  expect_true(v$pass)
  expect_equal(v$n_match, 20)
  expect_lt(v$max_abs_diff, 1e-8)
})
