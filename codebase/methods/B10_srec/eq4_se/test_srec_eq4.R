## Test for srec_eq4.R. Run from the repository root:
##   Rscript codebase/methods/B10_srec/eq4_se/test_srec_eq4.R
## Regenerates three data sets of runs/5 (rep 1 of each scenario, the seeds of paper_variants.R) and checks that
## srec_eq4() gives the "denom" rows of runs/5/paper_variants.csv, and that srEC() itself still gives the "pkg" rows
## (so the package was not changed). Skipped, naming what is missing, where the packages are not installed.
me <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(me))
## ---- part 1: the no-borrowing fallback, on srEC 2.0's return shapes (no package needed) ----------------------
source(file.path(here, "srec_eq4.R"))
none_kept <- list(n_c = 300, est = list(AIPW = 0.9, ACW = list(), ACW.lasso = 0.9),         # srEC.R, none selected
                  sd = list(AIPW = 0.12, ACW = 0.05, ACW.lasso = 0.12), subset.idx = integer(0))
f <- srec_eq4_finish(none_kept)
stopifnot(identical(f$borrowed, FALSE), f$n_borrowed == 0L,
          identical(f$est$ACW.final, 0.9), identical(f$sd$ACW.final, 0.12))
some_kept <- list(n_c = 300, est = list(AIPW = 0.9, ACW = 0.8, ACW.lasso = 0.85, ACW.final = 0.87),
                  sd = list(AIPW = 0.12, ACW = 0.05, ACW.lasso = 0.11, ACW.final = 0.1), subset.idx = c(4L, 9L))
g <- srec_eq4_finish(some_kept)
stopifnot(identical(g$borrowed, TRUE), g$n_borrowed == 2L, identical(g$est$ACW.final, 0.87), identical(g$sd$ACW.final, 0.1))
stopifnot(inherits(tryCatch(srec_eq4_finish(list(est = list(), sd = list())), error = identity), "error"))
cat("part 1 (fallback): ok\n")

## ---- part 2: against runs/5 --------------------------------------------------------------------------------
source(file.path(here, "..", "..", "..", "smoke_env.R"))                     # library paths, as B10's smoke_test.R
need <- c("SelectiveIntegrative", "caret", "glmnet", "nleqslv")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (!length(miss) && !("data_rt" %in% names(formals(SelectiveIntegrative::srEC)))) miss <- "SelectiveIntegrative 2.0 (installed version is not 2.0)"
if (length(miss)) { cat("test_srec_eq4 skipped: missing", paste(miss, collapse = ", "), "\n"); quit(status = 0) }
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret) })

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
row <- function(p) c(kept = length(p$subset.idx), final = c(p$est$ACW.final)[1], sd_final = c(p$sd$ACW.final)[1],
                     lasso = c(p$est$ACW.lasso)[1], sd_lasso = c(p$sd$ACW.lasso)[1])
tol <- 1e-6; worst <- 0
for (k in 1:3) {
  d <- sim(k, 1)
  for (v in c("denom", "pkg")) {
    p <- if (v == "denom") srec_eq4(d$rt, d$ec, method = "glm") else srEC(data_rt = d$rt, data_ec = d$ec, method = "glm")
    if (v == "denom") stopifnot(!is.null(p$est$ACW.final), !is.null(p$sd$ACW.final),
                                identical(p$borrowed, length(p$subset.idx) > 0L))
    got <- row(p); want <- ref[ref$scenario == scen$name[k] & ref$rep == 1 & ref$variant == v, names(got)]
    stopifnot(nrow(want) == 1L)
    diff <- max(abs(got - unlist(want))); worst <- max(worst, diff)
    cat(sprintf("%-6s %-5s kept %d  ACW.final %.6f  SE %.6f  (runs/5: SE %.6f)  max diff %.1e\n",
                scen$name[k], v, as.integer(got[["kept"]]), got[["final"]], got[["sd_final"]], want$sd_final, diff))
    if (diff > tol) stop(v, " row of scenario ", scen$name[k], " differs from runs/5 by ", diff)
  }
}
## a real fit that keeps no external control: every EC shifted by +20, so none should be kept
set.seed(7)
Xr <- cbind(X1 = rnorm(200), X2 = rnorm(200)); Xe <- cbind(X1 = rnorm(200), X2 = rnorm(200)); A <- rbinom(200, 1, 2 / 3)
p0 <- srec_eq4(list(X = cbind(1, Xr), A = A, Y = Xr[, 1] + A + rnorm(200)),
               list(list(X = cbind(1, Xe), A = 0, Y = Xe[, 1] + 20 + rnorm(200))), method = "glm")
cat(sprintf("all ECs shifted by +20: kept %d, borrowed %s, ACW.final %.4f (AIPW %.4f), SE %.4f (AIPW %.4f)\n",
            p0$n_borrowed, p0$borrowed, p0$est$ACW.final, p0$est$AIPW, p0$sd$ACW.final, p0$sd$AIPW))
stopifnot(identical(p0$borrowed, FALSE), p0$n_borrowed == 0L,
          identical(p0$est$ACW.final, p0$est$AIPW), identical(p0$sd$ACW.final, p0$sd$AIPW))

## the package's own estimate_hc is untouched
stopifnot(!identical(deparse(environment(srEC)$estimate_hc), deparse(get("estimate_hc", environment(srec_eq4_build())))))
cat(sprintf("test_srec_eq4: ok (largest difference from runs/5 %.1e)\n", worst))
