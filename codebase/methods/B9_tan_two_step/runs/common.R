# Shared by B9 runs. Run each script from its own folder: cd runs/<k> && Rscript run.R
suppressPackageStartupMessages({ library(survival); library(jsonlite) })
CODE <- normalizePath("../../code")
# the chosen code: tan_exp_twostep() and its helpers from code/run_M6_TAN.R, without the MDS-1 driver (as in smoke_test.R).
# The function checks the arm sizes against N_TRT, N_CTL and N_EXT; tan() sets them from the data at hand.
TAN <- local({
  env <- new.env(parent = globalenv())
  keep <- c("C_ADJ_TAN", "ALPHA_ONE_SIDED", "RMST_TAU", "Z_CRIT", "Z_CI", "TAN_COLS", "tan_empty", "rmst_exp", "tan_input", "tan_exp_twostep")
  for (e in parse(file.path(CODE, "run_M6_TAN.R"), keep.source = FALSE))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% keep) eval(e, env)
  stopifnot(all(keep %in% ls(env))); env
})
tan <- function(d, c_adj, alpha = 0.025, tau = 24) {     # d: time, event, Z, E
  TAN$N_TRT <- sum(d$Z == 1); TAN$N_CTL <- sum(d$Z == 0 & d$E == 0); TAN$N_EXT <- sum(d$E == 1)
  TAN$tan_exp_twostep(d, c_adj = c_adj, alpha = alpha, tau = tau)
}
# the second candidate: TAN_method() from code/TAN_method.R (Cox in both steps)
COX <- new.env(parent = globalenv()); suppressPackageStartupMessages(sys.source(file.path(CODE, "TAN_method.R"), envir = COX))

.cmps <- list()
# cmp(name, ours, reference, tolerance): passes when every |ours - reference| <= tolerance; a miss records its gap
cmp <- function(name, ours, ref, tol) {
  d <- max(abs(as.numeric(unlist(ours)) - as.numeric(unlist(ref))))
  x <- list(check = name, max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol)
  if (!x$pass) x$gap <- d - tol
  .cmps[[length(.cmps) + 1]] <<- x
  invisible(d)
}
versions <- function() list(R = R.version.string, survival = format(packageVersion("survival")))
# finish(): actual.json with n_checks, n_passed, verdict and pass over every check
finish <- function(extra = list()) {
  np <- sum(vapply(.cmps, `[[`, TRUE, "pass")); ok <- np == length(.cmps)
  verdict <- if (ok) "passed" else if (np > 0) "partly passed" else "not passed"
  write_json(c(list(versions = versions(), n_checks = length(.cmps), n_passed = np, verdict = verdict, pass = ok), extra,
               list(checks = .cmps)), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(sprintf("%d checks, %d passed -> %s\n", length(.cmps), np, verdict))
  for (c in .cmps) cat(sprintf("  %s %s: %.3g (limit %.0e)\n", if (c$pass) "ok " else "NOT", c$check, c$max_abs_diff, c$tolerance))
}
# the smoke-test data (smoke_test.R): 150 treated, 75 concurrent controls, 150 external controls; exponential event times
# with rate 0.05 exp(0.3 X1 - 0.4 X2 + 0.2 X3 + log(0.7) Z + log(drift) E), external X1 mean 0.3; follow-up U(24, 48)
sim_smoke <- function(drift = 1.10, n_trt = 150, n_ctl = 75, n_ext = 150) {
  arm <- function(n, Z, E, x1, dr) {
    X1 <- rnorm(n, x1); X2 <- rbinom(n, 1, 0.5); X3 <- rnorm(n)
    rate <- 0.05 * exp(0.3 * X1 - 0.4 * X2 + 0.2 * X3 + log(0.70) * Z + log(dr) * E)
    te <- rexp(n, rate); fu <- runif(n, 24, 48)
    data.frame(time = pmin(te, fu), event = as.integer(te <= fu), Z = Z, E = E)
  }
  rbind(arm(n_trt, 1L, 0L, 0, 1), arm(n_ctl, 0L, 0L, 0, 1), arm(n_ext, 0L, 1L, 0.3, drift))
}
