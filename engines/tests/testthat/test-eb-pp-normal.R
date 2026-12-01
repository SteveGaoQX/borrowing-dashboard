test_that("continuous EB_PP passes the reviewed 81-point grid through the dispatcher", {
  repo <- normalizePath(file.path(engines_root(), ".."))
  checker <- file.path(repo, "codebase/methods/A3a_eb_pp/runs/continuous_closed_form/check.R")
  saved_output <- Sys.getenv("A3A_ACCEPTANCE_OUTPUT", "")
  output <- if (nzchar(saved_output)) saved_output else tempfile("eb-normal-")
  if (!nzchar(saved_output)) on.exit(unlink(output, recursive = TRUE), add = TRUE)
  log <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(checker), shQuote(repo), shQuote(output)), stdout = TRUE, stderr = TRUE)
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(file.exists(file.path(output, "grid_results.csv")))
})


test_that("continuous EB_PP has the full-pooling anchor and weak-borrowing limit", {
  agreement <- eb_pp_normal_closed_form(.4, .4, sqrt(.1), sqrt(.02))
  expect_equal(agreement$delta, 1)
  expect_equal(agreement$mean, .4, tolerance = 1e-12)
  expect_equal(agreement$variance, 1/60, tolerance = 1e-12)
  conflict <- eb_pp_normal_closed_form(.4, 1e6, sqrt(.1), sqrt(.02))
  expect_lt(conflict$delta, 1e-12)
  expect_equal(conflict$mean, 1e6, tolerance = 1e-12)
  expect_equal(conflict$variance, .02, tolerance = 1e-12)
})
