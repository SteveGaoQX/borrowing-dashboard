# B8 input checks in front of borrowr::pate() (engines/R/32_mem_bart_wrapper.R): the three inputs that break borrowr
# 0.2.0 are refused with a clear message, and every other input reaches pate() unchanged.
skip_if_not_installed("borrowr")
mk <- function(n, src, trt, x2const = FALSE) data.frame(y = rnorm(n), trt = trt, x1 = rnorm(n), x2 = if (x2const) 1 else rnorm(n), src = src)
small <- list(ndpost = 20, ntree = 10, nskip = 10, nprior = 3)
run_pkg <- function(f, d, est) suppressWarnings(suppressMessages(do.call(borrowr::pate, c(list(f, estimator = est, data = d,
  src_var = "src", primary_source = "p", trt_var = "trt"), small))))
run_wrap <- function(f, d, est) suppressWarnings(suppressMessages(do.call(mem_bart_pate, c(list(f, data = d, src_var = "src",
  primary_source = "p", trt_var = "trt", estimator = est), small))))
set.seed(3)
ctl_only <- rbind(mk(40, "p", rep(0:1, 20)), mk(40, "e", 0))
trt_only <- rbind(mk(40, "p", rep(0:1, 20)), mk(40, "e", 1))
ctl_only_x2const <- rbind(mk(40, "p", rep(0:1, 20)), mk(40, "e", 0, TRUE))
two_arm <- rbind(mk(40, "p", rep(0:1, 20)), mk(40, "e", rep(0:1, 20)))
two_arm_x2const <- rbind(mk(40, "p", rep(0:1, 20)), mk(40, "e", rep(0:1, 20), TRUE))
three <- rbind(mk(40, "p", rep(0:1, 20)), mk(40, "e", rep(0:1, 20)), mk(40, "f", 0))

test_that("bayesian_lm: a source with a column that does not vary is refused (borrowr stops with '0 (non-NA) cases')", {
  for (cs in list(list(ctl_only, y ~ trt + x1), list(trt_only, y ~ trt + x1), list(two_arm_x2const, y ~ trt + x1 + x2))) {
    expect_error(run_pkg(cs[[2]], cs[[1]], "bayesian_lm"), "0 \\(non-NA\\) cases")
    expect_error(run_wrap(cs[[2]], cs[[1]], "bayesian_lm"), "cannot use source 'e'.*does not vary")
  }
})

test_that("BART: a source with a constant predictor and at most one varying predictor is refused", {
  for (cs in list(list(ctl_only, y ~ trt + x1), list(ctl_only_x2const, y ~ trt + x1 + x2), list(ctl_only, y ~ trt * x1))) {
    expect_error(run_pkg(cs[[2]], cs[[1]], "BART"), "'dimnames' applied to non-array")
    expect_error(run_wrap(cs[[2]], cs[[1]], "BART"), "cannot use source 'e'.*only one predictor is left")
  }
  # treatment-only formula with a controls-only source: borrowr's compiled sampler aborts R, so it is not called here
  expect_error(run_wrap(y ~ trt, ctl_only, "BART"), "cannot use source 'e'.*no predictor is left")
  expect_match(mem_bart_input_problem(y ~ trt, ctl_only, "src", "trt", "BART"), "no predictor is left")
})

test_that("inputs that borrowr handles reach pate() unchanged (same seed, same output)", {
  for (cs in list(list(ctl_only, y ~ trt + x1 + x2, "BART"), list(two_arm_x2const, y ~ trt + x1 + x2, "BART"),
                  list(two_arm, y ~ trt + x1, "BART"), list(two_arm, y ~ trt, "BART"), list(three, y ~ trt + x1 + x2, "BART"),
                  list(trt_only, y ~ trt + x1 + x2, "BART"), list(two_arm, y ~ trt + x1, "bayesian_lm"))) {
    expect_null(mem_bart_input_problem(cs[[2]], cs[[1]], "src", "trt", cs[[3]]))
    set.seed(9); a <- run_pkg(cs[[2]], cs[[1]], cs[[3]])
    set.seed(9); b <- run_wrap(cs[[2]], cs[[1]], cs[[3]])
    expect_identical(a$pate_post, b$pate_post); expect_identical(a$post_probs, b$post_probs)
  }
})

test_that("missing columns are reported before borrowr is called", {
  expect_error(mem_bart_pate(y ~ trt + z, data = two_arm, src_var = "src", primary_source = "p", trt_var = "trt"), "not in the data: z")
})
