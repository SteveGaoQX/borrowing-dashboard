## Test for srec_bc_boot.R. Run from the repository root:
##   Rscript codebase/methods/B10_srec/bootstrap_bc/test_srec_bc_boot.R
## Part 1 uses a stub fit (no package needed): group sizes are kept, resampling stays within groups, the no-kept
## fallback, failed fits are dropped, SE = SD of the resampled estimates. Part 2 runs the real srEC() once on small
## continuous and binary data with B = 10 (skipped if SelectiveIntegrative is not installed).
args <- commandArgs(FALSE); me <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
here <- dirname(normalizePath(me)); source(file.path(here, "srec_bc_boot.R"))

set.seed(1)
n_t <- 20; n_c <- 10; n_e <- 15
X_rt <- cbind(1, x = rnorm(n_t + n_c)); A_rt <- c(rep(1, n_t), rep(0, n_c)); Y_rt <- c(rep(5, n_t), rep(1, n_c))
X_ec <- cbind(1, x = rnorm(n_e)); Y_ec <- rep(-7, n_e)
rt <- list(X = X_rt, A = A_rt, Y = Y_rt); ec <- list(X = X_ec, Y = Y_ec)

## ---- part 1: stub ------------------------------------------------------------------------------
calls <- list()
stub <- function(data_rt, data_ec, method, ...) {
  calls[[length(calls) + 1L]] <<- list(nt = sum(data_rt$A == 1), nc = sum(data_rt$A == 0), ne = length(data_ec$Y),
                                       yt = unique(data_rt$Y[data_rt$A == 1]), yc = unique(data_rt$Y[data_rt$A == 0]),
                                       ye = unique(data_ec$Y))
  if (length(calls) == 3L) stop("simulated failure")
  m <- mean(data_rt$X[, "x"])
  list(est = c(AIPW = m, ACW = m + 1, ACW.lasso = m, ACW.final = m), n_kept = 0L)
}
r <- srec_bc_boot(rt, ec, B = 12, seed = 2, fit_fun = stub)
stopifnot(length(calls) == 13L)                                             # original + 12 resamples
for (cl in calls) stopifnot(cl$nt == n_t, cl$nc == n_c, cl$ne == n_e,       # sizes kept per group
                            identical(cl$yt, 5), identical(cl$yc, 1), identical(cl$ye, -7))  # no mixing of groups
stopifnot(r$B_ok == 11L, length(r$errors) == 1L,                            # the failed resample is dropped
          isTRUE(all.equal(unname(r$se["AIPW"]), sd(r$boot[complete.cases(r$boot), "AIPW"]))),
          isTRUE(all.equal(unname(r$se["ACW"]), unname(r$se["AIPW"]))))
## srEC 2.0 shapes, through srec_bc_fit(): with selective = TRUE and none kept, ACW is empty and there is no
## ACW.final; with selective = FALSE, AIPW and ACW come back. Every stub call resets the RNG, as a fit may.
ncall <- 0L; seen <- list()
stub_srec <- function(data_rt, data_ec, method, selective = TRUE, ...) {
  set.seed(99)                                                              # a fit that resets the RNG
  ncall <<- ncall + 1L
  if (selective) seen[[length(seen) + 1L]] <<- data_rt
  m <- mean(data_rt$X[, "x"]); acw <- m + mean(data_ec[[1]]$X[, "x"])
  if (!selective) return(list(est = list(AIPW = m, ACW = acw)))
  if (length(seen) %% 2L == 0L)
    list(est = list(AIPW = m, ACW = acw, ACW.lasso = m + 2, ACW.final = m + 3), subset.idx = 1:3)
  else list(est = list(AIPW = m, ACW = list(), ACW.lasso = m), subset.idx = integer(0))
}
fit_stub <- function(data_rt, data_ec, method = "glm", ...) srec_bc_fit(data_rt, data_ec, method, ..., srec_fun = stub_srec)
rt_p <- c(rt, list(prob_A = 2 / 3, w = seq_len(n_t + n_c)))                 # scalar and per-patient extras
r2 <- srec_bc_boot(rt_p, ec, B = 10, seed = 5, fit_fun = fit_stub)
stopifnot(r2$B_ok == 10L, all(r2$B_by_estimator == 10L),                    # ACW is there for every resample
          is.finite(r2$est[["ACW"]]), r2$est[["ACW.final"]] == r2$est[["AIPW"]],
          all(r2$boot[r2$boot_n_kept == 0L, "ACW.final"] == r2$boot[r2$boot_n_kept == 0L, "AIPW"]),
          ncall == 11L + 6L,                                                # one extra selective = FALSE call per none-kept fit
          length(unique(lapply(r2$idx, `[[`, "ir"))) == 10L,                # the RNG reset inside fits did not repeat draws
          all(r2$se > 0))
for (cl in seen) stopifnot(identical(cl$prob_A, 2 / 3), length(cl$w) == n_t + n_c,
                           all(cl$w[cl$A == 1] <= n_t), all(cl$w[cl$A == 0] > n_t))   # w follows its rows
## refused arguments
e1 <- tryCatch(srec_bc_boot(rt, ec, B = 3, fit_fun = stub, selective = FALSE), error = function(e) conditionMessage(e))
e2 <- tryCatch(srec_bc_boot(rt, ec, B = 3, fit_fun = stub, weights = rep(1, n_t + n_c)), error = function(e) conditionMessage(e))
e3 <- tryCatch(srec_bc_boot(rt, ec, B = 3, fit_fun = stub, foo = rnorm(n_e)), error = function(e) conditionMessage(e))
e4 <- tryCatch(srec_bc_boot(rt, ec, B = 3, fit_fun = stub, subset = 1:5), error = function(e) conditionMessage(e))
stopifnot(grepl("selective", e1), grepl("weights.*not supported", e2), grepl("per patient", e3), grepl("subset", e4))
## a failed selective = FALSE refit leaves only ACW as NA
stub_fail <- function(data_rt, data_ec, method, selective = TRUE, ...) {
  if (!selective) stop("refit failed")
  list(est = list(AIPW = 1, ACW = list(), ACW.lasso = 1), subset.idx = integer(0))
}
f <- srec_bc_fit(rt, ec, srec_fun = stub_fail)
stopifnot(is.na(f$est[["ACW"]]), f$est[["AIPW"]] == 1, f$est[["ACW.lasso"]] == 1, f$est[["ACW.final"]] == 1)
## a non-glm method warns
w <- NULL; invisible(withCallingHandlers(srec_bc_boot(rt, ec, B = 3, method = "gbm", fit_fun = stub),
                               warning = function(x) { w <<- conditionMessage(x); invokeRestart("muffleWarning") }))
stopifnot(!is.null(w), grepl("deterministic", w))
cat("part 1 (stub): ok\n")

## ---- part 2: real srEC() ------------------------------------------------------------------------
source(file.path(here, "..", "..", "..", "smoke_env.R"))                     # library paths, as B10's smoke_test.R
need <- c("SelectiveIntegrative", "caret", "glmnet", "nleqslv")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (!length(miss) && !("data_rt" %in% names(formals(SelectiveIntegrative::srEC)))) miss <- "SelectiveIntegrative 2.0 (installed version is not 2.0)"
if (!length(miss)) {
  suppressPackageStartupMessages({ library(SelectiveIntegrative); library(glmnet); library(caret) })
  set.seed(20261219)
  n_rt <- 150; n_ec <- 150
  mkX <- function(n, m) cbind(1, X1 = rnorm(n, m), X2 = rbinom(n, 1, 0.5))
  Xr <- mkX(n_rt, 0); Xe <- mkX(n_ec, 0.3); A <- rbinom(n_rt, 1, 2 / 3); bad <- rbinom(n_ec, 1, 0.3)
  ## continuous: ATE 1, 30% of externals biased by +2
  Yr <- 1 + Xr[, "X1"] + 0.5 * Xr[, "X2"] + A + rnorm(n_rt); Ye <- 1 + Xe[, "X1"] + 0.5 * Xe[, "X2"] + 2 * bad + rnorm(n_ec)
  rc <- srec_bc_boot(list(X = Xr, A = A, Y = Yr), list(X = Xe, Y = Ye), B = 10, seed = 3)
  ## binary: logit model, 30% of externals biased by +1.5 on the logit scale
  pl <- function(X, a, e) plogis(-0.5 + 0.5 * X[, "X1"] + 0.3 * X[, "X2"] + a + e)
  Ybr <- rbinom(n_rt, 1, pl(Xr, A, 0)); Ybe <- rbinom(n_ec, 1, pl(Xe, 0, 1.5 * bad))
  rb <- srec_bc_boot(list(X = Xr, A = A, Y = Ybr), list(X = Xe, Y = Ybe), B = 10, seed = 4)
  for (r2 in list(rc, rb)) stopifnot(r2$B_ok >= 8, all(is.finite(r2$est)), all(is.finite(r2$se)), all(r2$se > 0))
  stopifnot(abs(rb$est["AIPW"]) < 1)                                         # a risk difference
  cat(sprintf("part 2 (srEC): continuous ACW.final %.3f (boot se %.3f, kept %d); binary ACW.final %.3f (boot se %.3f, kept %d)\n",
              rc$est["ACW.final"], rc$se["ACW.final"], rc$n_kept, rb$est["ACW.final"], rb$se["ACW.final"], rb$n_kept))
} else cat("part 2 skipped: missing", paste(miss, collapse = ", "), "\n")
cat("test_srec_bc_boot: ok\n")
