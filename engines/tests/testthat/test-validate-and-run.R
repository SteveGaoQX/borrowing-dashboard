test_that("validation catches x > n, duplicate ids, wrong arm", {
  d <- example_dataset(xc = 31, nc = 30)
  expect_false(validate_dataset(d)$ok)
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 10, x = 1), list(study_id = "H1", arm = "control", n = 10, x = 1)))
  expect_false(validate_dataset(d)$ok)
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "treatment", n = 10, x = 1)))
  expect_false(validate_dataset(d)$ok)
  expect_true(validate_dataset(example_dataset())$ok)
})

test_that("run_configuration returns a schema-shaped result and fails safely", {
  d <- example_dataset()
  env <- list(config = list(config_id = "c1", method_id = "PP_FIXED", role = "primary", params = list(a0 = 0.5, engine = "analytic"), label = "PP 0.5"),
              estimand = example_estimand(), execution = example_execution(), decision_rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "2.0")
  r <- run_configuration(env, d)
  expect_equal(r$status, "ok")
  expect_equal(r$decision_probabilities[[1]]$name, "sup")
  expect_true(all(c("estimates", "borrowing", "provenance", "engine") %in% names(r)))
  env$config$method_id <- "NOT_A_METHOD"
  r <- run_configuration(env, d)
  expect_equal(r$status, "failed")
  expect_match(r$error, "no executable engine")
  tmp <- tempfile(fileext = ".json"); write_result_json(r, tmp)
  back <- read_json_file(tmp)
  expect_equal(back$status, "failed")
})
