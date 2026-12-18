# Shared by B1 runs. Run each script from its own folder: cd runs/<k> && Rscript run.R
suppressPackageStartupMessages({ library(jsonlite) })
DATA <- normalizePath("../../../../../examples/datasets")
read_ds <- function(name) { d <- read.csv(file.path(DATA, paste0(name, ".participants.csv"))); d$grp <- as.integer(d$source == "current"); d }
.cmps <- list()
# cmp(name, ours, reference, tolerance): passes when every |ours - reference| <= tolerance; a miss records its gap
cmp <- function(name, ours, ref, tol) {
  d <- max(abs(as.numeric(unlist(ours)) - as.numeric(unlist(ref))))
  x <- list(check = name, max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol)
  if (!x$pass) x$gap <- d - tol
  .cmps[[length(.cmps) + 1]] <<- x
  invisible(d)
}
# zchk(name, z, limit): passes when every |z| <= limit (z = difference / Monte Carlo SE)
zchk <- function(name, z, lim = 4) {
  d <- max(abs(unlist(z)))
  x <- list(check = name, max_abs_z = d, limit = lim, pass = is.finite(d) && d <= lim)
  if (!x$pass) x$gap <- d - lim
  .cmps[[length(.cmps) + 1]] <<- x
  invisible(d)
}
pkgv <- function(p) tryCatch(format(packageVersion(p)), error = function(e) NA)
versions <- function() list(R = R.version.string, psrwe = pkgv("psrwe"), beastt = pkgv("beastt"), rstan = pkgv("rstan"))
# finish(): actual.json with n_checks, n_passed, verdict and pass over every check
finish <- function(extra = list()) {
  np <- sum(vapply(.cmps, `[[`, TRUE, "pass")); ok <- np == length(.cmps)
  verdict <- if (ok) "passed" else if (np > 0) "partly passed" else "not passed"
  write_json(c(list(versions = versions(), n_checks = length(.cmps), n_passed = np, verdict = verdict, pass = ok), extra,
               list(checks = .cmps)), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(sprintf("%d checks, %d passed -> %s\n", length(.cmps), np, verdict))
  for (c in .cmps) cat(sprintf("  %s %s: %.3g (limit %g)\n", if (c$pass) "ok " else "NOT", c$check,
                               if (is.null(c$max_abs_z)) c$max_abs_diff else c$max_abs_z, if (is.null(c$limit)) c$tolerance else c$limit))
}
# posterior of one stratum's mean theta in psrwe's continuous model (powerps.stan), by one-dimensional integration over
# the SD tau: y_i ~ N(theta, tau^2), tau ~ half-Cauchy(0, 2.5), and either the power prior ybar0 ~ N(theta, sd0^2 / (a n0))
# (A > 0) or theta ~ N(0, 1000^2) (A = 0). Given tau, theta is normal; tau's marginal posterior is
# p(tau | y) ∝ hC(tau) tau^(1 - n) exp(-SSw / (2 tau^2)) N(m0 | ybar, v0 + tau^2 / n).
post_cont <- function(y, m0, v0) {
  n <- length(y); yb <- mean(y); ssw <- sum((y - yb)^2)
  lp <- function(t) dcauchy(t, 0, 2.5, log = TRUE) + (1 - n) * log(t) - ssw / (2 * t^2) + dnorm(m0, yb, sqrt(v0 + t^2 / n), log = TRUE)
  grid <- exp(seq(log(1e-3), log(1e4), length.out = 4001)); lg <- lp(grid); top <- max(lg)
  r <- range(grid[lg - top > -60]); f <- function(t) exp(lp(t) - top)
  mom <- function(g) integrate(function(t) f(t) * g(t), r[1], r[2], rel.tol = 1e-12, subdivisions = 2000L)$value
  P <- function(t) 1 / v0 + n / t^2; m <- function(t) (m0 / v0 + n * yb / t^2) / P(t)
  z <- mom(function(t) 1); e1 <- mom(m) / z; e2 <- mom(function(t) m(t)^2 + 1 / P(t)) / z
  c(mean = e1, sd = sqrt(e2 - e1^2))
}
