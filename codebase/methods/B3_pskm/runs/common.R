# Shared by B3 runs. Run each script from its own folder: cd runs/<k> && Rscript run.R
suppressPackageStartupMessages({ library(psrwe); library(survival); library(jsonlite) })
.cmps <- list()
# cmp(name, ours, reference, tolerance): passes when every |ours - reference| <= tolerance; a miss records its gap
cmp <- function(name, ours, ref, tol) {
  d <- max(abs(as.numeric(unlist(ours)) - as.numeric(unlist(ref))))
  x <- list(check = name, max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol)
  if (!x$pass) x$gap <- d - tol
  .cmps[[length(.cmps) + 1]] <<- x
  invisible(d)
}
versions <- function() list(R = R.version.string, psrwe = format(packageVersion("psrwe")), survival = format(packageVersion("survival")))
# finish(): actual.json with n_checks, n_passed, verdict and pass over every check
finish <- function(extra = list()) {
  np <- sum(vapply(.cmps, `[[`, TRUE, "pass")); ok <- np == length(.cmps)
  verdict <- if (ok) "passed" else if (np > 0) "partly passed" else "not passed"
  write_json(c(list(versions = versions(), n_checks = length(.cmps), n_passed = np, verdict = verdict, pass = ok), extra,
               list(checks = .cmps)), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(sprintf("%d checks, %d passed -> %s\n", length(.cmps), np, verdict))
  for (c in .cmps) cat(sprintf("  %s %s: %.3g (limit %.0e)\n", if (c$pass) "ok " else "NOT", c$check, c$max_abs_diff, c$tolerance))
}
# the smoke-test data (smoke_test.R): current trial 75 treated + 75 control, 200 external controls; exponential event
# times with hazard 0.05 exp(0.3 x1 + 0.4 x2 + 0.2 x3 - 0.4 trt); external covariates shifted; censoring U(18, 30)
sim_smoke <- function(n_t = 75, n_c = 75, n_e = 200) {
  one <- function(n, trt, ext) {
    x1 <- rnorm(n, if (ext) 0.5 else 0); x2 <- rbinom(n, 1, if (ext) 0.55 else 0.4); x3 <- rnorm(n)
    haz <- 0.05 * exp(0.3 * x1 + 0.4 * x2 + 0.2 * x3 - 0.4 * trt)
    t_ev <- rexp(n, haz); cens <- runif(n, 18, 30)
    data.frame(x1, x2, x3, time = pmin(t_ev, cens), event = as.integer(t_ev <= cens),
               grp = as.integer(!ext), arm = ifelse(trt == 1, "treatment", "control"))
  }
  rbind(one(n_t, 1, FALSE), one(n_c, 0, FALSE), one(n_e, 0, TRUE))
}
at <- function(df, t) df[abs(df$T - t) < 1e-9, , drop = FALSE]
