## Test for srec_eq4.R. Run from the repository root:
##   Rscript codebase/methods/B10_srec/eq4_se/test_srec_eq4.R
## Regenerates three data sets of runs/5 (rep 1 of each scenario, the seeds of paper_variants.R) and checks that
## srec_eq4() gives the "denom" rows of runs/5/paper_variants.csv, and that srEC() itself still gives the "pkg" rows
## (so the package was not changed). Skipped, naming what is missing, where the packages are not installed.
me <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(me))
source(file.path(here, "..", "..", "..", "smoke_env.R"))                     # library paths, as B10's smoke_test.R
need <- c("SelectiveIntegrative", "caret", "glmnet", "nleqslv")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { cat("test_srec_eq4 skipped: missing", paste(miss, collapse = ", "), "\n"); quit(status = 0) }
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret) })
source(file.path(here, "srec_eq4.R"))

ref <- read.csv(file.path(here, "..", "runs", "5", "paper_variants.csv"))
scen <- data.frame(name = c("none", "bias2", "bias05"), share = c(0, 0.3, 0.3), size = c(0, 2, 0.5))
sim <- function(k, r) {                                                    # as paper_variants.R one()
  s <- scen[k, ]; set.seed(20261202 + 10000 * k + r)
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  Xr <- mkX(300, 0); Xe <- mkX(300, 0.3); A <- rbinom(300, 1, 2 / 3); bad <- rbinom(300, 1, s$share)
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  Yr <- mu(Xr) + A + rnorm(300); Ye <- mu(Xe) + s$size * bad + rnorm(300)
  list(rt = list(X = cbind(1, Xr), A = A, Y = Yr), ec = list(list(X = cbind(1, Xe), A = 0, Y = Ye)))
}
row <- function(p) {
  fin <- if (is.null(p$est$ACW.final)) p$est$ACW.lasso else p$est$ACW.final
  sdf <- if (is.null(p$sd$ACW.final)) p$sd$ACW.lasso else p$sd$ACW.final
  c(kept = length(p$subset.idx), final = c(fin)[1], sd_final = c(sdf)[1],
    lasso = c(p$est$ACW.lasso)[1], sd_lasso = c(p$sd$ACW.lasso)[1])
}
tol <- 1e-6; worst <- 0
for (k in 1:3) {
  d <- sim(k, 1)
  for (v in c("denom", "pkg")) {
    p <- if (v == "denom") srec_eq4(d$rt, d$ec, method = "glm") else srEC(data_rt = d$rt, data_ec = d$ec, method = "glm")
    got <- row(p); want <- ref[ref$scenario == scen$name[k] & ref$rep == 1 & ref$variant == v, names(got)]
    stopifnot(nrow(want) == 1L)
    diff <- max(abs(got - unlist(want))); worst <- max(worst, diff)
    cat(sprintf("%-6s %-5s kept %d  ACW.final %.6f  SE %.6f  (runs/5: SE %.6f)  max diff %.1e\n",
                scen$name[k], v, as.integer(got[["kept"]]), got[["final"]], got[["sd_final"]], want$sd_final, diff))
    if (diff > tol) stop(v, " row of scenario ", scen$name[k], " differs from runs/5 by ", diff)
  }
}
## the package's own estimate_hc is untouched
stopifnot(!identical(deparse(environment(srEC)$estimate_hc), deparse(get("estimate_hc", environment(srec_eq4_build())))))
cat(sprintf("test_srec_eq4: ok (largest difference from runs/5 %.1e)\n", worst))
