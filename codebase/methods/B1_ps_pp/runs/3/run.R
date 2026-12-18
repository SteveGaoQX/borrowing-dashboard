# B1 runs/3: beastt's own tests for the binary, normal and time-to-event (Weibull) routes, which compare beastt with
# reference code written separately in the package's tests: closed forms, optim() fits and Stan models
# (tests/testthat/code_for_normal_tests_Stan.R, code_for_tte_tests_Stan.R), compiled here with rstan.
#   cd codebase/methods/B1_ps_pp/runs/3 && Rscript run.R      (about 15 min: three Stan models are compiled)
# Tests: codebase/packages/beastt/tests/testthat/test-binary.R, test-normal.R, test-tte.R (snapshot d265759), run with
# testthat against the installed beastt. Each test (a test_that block) is a check and passes when all its expectations
# pass; the tolerances are the package's own.
source("../common.R"); suppressPackageStartupMessages({ library(testthat); library(beastt); library(dplyr); library(distributional) })
Sys.setenv(NOT_CRAN = "true")                            # the normal and TTE files start with skip_on_cran()
TESTS <- normalizePath("../../../../packages/beastt/tests/testthat")
res <- list()
for (f in c("test-binary.R", "test-normal.R", "test-tte.R")) {
  set.seed(20261203)
  r <- as.data.frame(test_file(file.path(TESTS, f), reporter = "silent", package = "beastt", load_package = "installed", stop_on_failure = FALSE))
  for (i in seq_len(nrow(r))) {
    n <- r$nb[i]; bad <- r$failed[i] + as.integer(r$error[i])
    .cmps[[length(.cmps) + 1]] <- list(check = paste0(f, ": ", r$test[i]), expectations = n, failed = bad, skipped = r$skipped[i],
                                       pass = bad == 0 && !r$skipped[i])
  }
  res[[f]] <- list(tests = nrow(r), expectations = sum(r$nb), failed = sum(r$failed), errors = sum(r$error), skipped = sum(r$skipped))
}
np <- sum(vapply(.cmps, `[[`, TRUE, "pass")); n <- length(.cmps)
write_json(list(versions = versions(), n_checks = n, n_passed = np, verdict = if (np == n) "passed" else if (np) "partly passed" else "not passed",
                pass = np == n, by_file = res, checks = .cmps), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat(sprintf("%d tests, %d passed\n", n, np)); for (x in .cmps) if (!x$pass) cat("  NOT", x$check, "\n")
