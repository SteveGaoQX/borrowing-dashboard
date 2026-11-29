# Shared by B8 runs/1, 3, 4, 5. Run each run.R from its own folder: cd runs/<k> && Rscript run.R
suppressPackageStartupMessages({ library(borrowr); library(jsonlite) })
.cmps <- list()
# cmp(name, ours, reference, tolerance): passes when every |ours - reference| <= tolerance
cmp <- function(name, ours, ref, tol) {
  d <- max(abs(as.numeric(unlist(ours)) - as.numeric(unlist(ref))))
  .cmps[[length(.cmps) + 1]] <<- list(check = name, ours = unname(as.numeric(unlist(ours))), reference = unname(as.numeric(unlist(ref))),
                                     max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol)
  invisible(d)
}
# zcmp(name, ours, reference, se, zmax): Monte Carlo comparison, passes when every |ours - reference| / se <= zmax
zcmp <- function(name, ours, ref, se, zmax = 4) {
  z <- (as.numeric(unlist(ours)) - as.numeric(unlist(ref))) / as.numeric(unlist(se))
  .cmps[[length(.cmps) + 1]] <<- list(check = name, ours = unname(as.numeric(unlist(ours))), reference = unname(as.numeric(unlist(ref))),
                                     mc_se = unname(as.numeric(unlist(se))), max_abs_z = max(abs(z)), z_limit = zmax, pass = all(is.finite(z)) && max(abs(z)) <= zmax)
  invisible(z)
}
flag <- function(name, ok, detail = NULL) { .cmps[[length(.cmps) + 1]] <<- c(list(check = name, pass = isTRUE(ok)), if (!is.null(detail)) list(detail = detail)); invisible(ok) }
versions <- function() list(R = R.version.string, borrowr = as.character(packageVersion("borrowr")), BART = as.character(packageVersion("BART")))
finish <- function(extra = list()) {
  ok <- all(vapply(.cmps, `[[`, TRUE, "pass"))
  write_json(c(list(versions = versions(), n_checks = length(.cmps), n_pass = sum(vapply(.cmps, `[[`, TRUE, "pass")), pass = ok), extra,
               list(checks = .cmps)), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(sprintf("%d checks, %d passed -> %s\n", length(.cmps), sum(vapply(.cmps, `[[`, TRUE, "pass")), if (ok) "PASS" else "FAIL"))
  for (c in .cmps) if (!c$pass) cat("  FAIL:", c$check, "\n")
  if (!ok) quit(status = 1)
}
# the smoke-test data-generating process (smoke_test.R): primary randomized source + external sources, three covariates
gen_source <- function(n, src, trt, mu1, p2, shift) {
  x1 <- rnorm(n, mu1); x2 <- rbinom(n, 1, p2); x3 <- rnorm(n)
  y <- 1 + x1 + 0.5 * x1^2 + 0.5 * x2 - 0.5 * x3 + 1.0 * trt + shift + rnorm(n)
  data.frame(y = y, trt = trt, x1 = x1, x2 = x2, x3 = x3, src = src, stringsAsFactors = FALSE)
}
