# Shared by B5 runs. Run each script from its own folder: cd runs/<k> && Rscript run.R
suppressPackageStartupMessages({ library(jsonlite); library(pracma) })
CODE <- normalizePath("../../code")
SUPP <- file.path(CODE, "supplement_2023-12-31")
source(file.path(CODE, "cwpp.R"))        # the chosen code: cwpp()

# The authors' simulation for design cell k (1-2268, their 01A grid): 01A and 01B set up an environment, 02A-data-gen.R
# draws one data set in it (sim.data: 200 treated, 100 concurrent controls, h_n external controls)
cell_env <- function(k) {
  E <- new.env(parent = globalenv()); owd <- setwd(SUPP); on.exit(setwd(owd))
  sys.source("01A-config-design-matrix.R", envir = E); sys.source("01B-config-output-containers.R", envir = E)
  E$idx_scale <- k; E
}
gen_data <- function(E) {
  sys.source(file.path(SUPP, "02A-data-gen.R"), envir = E)
  list(d = E$sim.data, true_HR = unname(exp(E$mu2["treat"])))
}
COVS <- c("age", "sex2")

.cmps <- list()
# cmp(name, ours, reference, tolerance): passes when every |ours - reference| <= tolerance; a miss records its gap
cmp <- function(name, ours, ref, tol) {
  d <- max(abs(as.numeric(unlist(ours)) - as.numeric(unlist(ref))))
  x <- list(check = name, max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol)
  if (!x$pass) x$gap <- d - tol
  .cmps[[length(.cmps) + 1]] <<- x
  invisible(d)
}
# yes(name, condition): a check that is true or false
yes <- function(name, ok) {
  .cmps[[length(.cmps) + 1]] <<- list(check = name, pass = isTRUE(ok))
  invisible(ok)
}
versions <- function() list(R = R.version.string, ks = format(packageVersion("ks")), hesim = format(packageVersion("hesim")),
                            survival = format(packageVersion("survival")), MASS = format(packageVersion("MASS")))
# finish(): actual.json with n_checks, n_passed, verdict and pass over every check
finish <- function(extra = list()) {
  np <- sum(vapply(.cmps, `[[`, TRUE, "pass")); ok <- np == length(.cmps)
  verdict <- if (ok) "passed" else if (np > 0) "partly passed" else "not passed"
  write_json(c(list(versions = versions(), n_checks = length(.cmps), n_passed = np, verdict = verdict, pass = ok), extra,
               list(checks = .cmps)), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(sprintf("%d checks, %d passed -> %s\n", length(.cmps), np, verdict))
  for (c in .cmps) cat(sprintf("  %s %s%s\n", if (c$pass) "ok " else "NOT", c$check,
                               if (is.null(c$max_abs_diff)) "" else sprintf(": %.3g (limit %.0e)", c$max_abs_diff, c$tolerance)))
}
