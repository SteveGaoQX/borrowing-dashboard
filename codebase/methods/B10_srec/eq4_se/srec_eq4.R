## srEC for a continuous outcome with the SE term of the paper's Eq. (4) put back.
##
## SelectiveIntegrative 2.0 (snapshot in codebase/packages/SelectiveIntegrative_Gaochenyin) divides the residual
## weights by q(1 - pi) + r_b * 1 where Gao et al. (2025, arXiv 2306.16642v2) Eq. (4) has r_b * pr(b = 0 | X, R = 0):
## estimate_hc() uses 1 for trial rows (b_c.idx <- 0) and 1(b = 0) for external rows. The estimate of pr(b = 0) is in
## the package but commented out (prob_b_zero_c <- prob_b_zero_h <- sum(bias_b==0)/n_h). With 1 there the SE is too
## small (runs/5: ACW.final coverage 0.76-0.81). srec_eq4() puts the share of external controls kept in that place for
## trial and external rows alike, exactly the "denom" variant of runs/5/paper_variants.R (coverage 0.918, 0.948,
## 0.926). Nothing else changes: the lasso response stays the residual, and the full-borrowing call is unchanged
## (no external control dropped, so the share is 1).
##
## Steve 2026-12-20: continuous SE from Eq. (4), not the bootstrap (bootstrap is slow).
##
## The package itself is not modified: estimate_hc() is rebuilt from the snapshot's source with the edits below,
## checked against the installed function first, and srEC() is called through a copy whose enclosing environment holds
## the rebuilt estimate_hc() (srEC() calls it directly, srEC.R line 107).
##
## Usage (from the repository root; SelectiveIntegrative 2.0, caret, glmnet, nleqslv installed):
##   source("codebase/methods/B10_srec/eq4_se/srec_eq4.R")
##   fit <- srec_eq4(data_rt = list(X = cbind(1, X_rt), A = A_rt, Y = Y_rt),
##                   data_ec = list(list(X = cbind(1, X_ec), A = 0, Y = Y_ec)), method = "glm")
##   fit$est$ACW.final; fit$sd$ACW.final     # srEC()'s return value, plus `borrowed` and `n_borrowed`
##
## When the lasso keeps no external control, srEC() returns only ACW.lasso (= the trial-only AIPW) and no ACW.final.
## srec_eq4() then sets ACW.final (estimate and SE) to the trial-only AIPW, and marks the fit with borrowed = FALSE.
## In that branch srEC() also returns an empty full-borrowing ACW estimate (it reads a list element that does not
## exist); srec_eq4() leaves that as it is.

srec_eq4_dir <- local({
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  p <- if (!is.null(of)) of else if (length(arg)) sub("^--file=", "", arg[1]) else "."
  dirname(normalizePath(p, mustWork = FALSE))
})

## Text edits to estimate_hc() in utils_ACW.R: (old, new, how many times old must occur)
SREC_EQ4_EDITS <- list(
  c("b_c.idx <- 0", "b_c.idx <- 0; pb <- mean(bias_b == 0)", 1),
  c("(b_c.idx == 0)", "pb", 3),
  c("(q_hat * (b_h.idx == 0) * r_X**2)", "(q_hat * pb * r_X**2)", 1),
  c("(r_X * (b_h.idx == 0) + (1-prob_A.h)*q_hat)", "(r_X * pb + (1-prob_A.h)*q_hat)", 1),
  c("((b_h.idx == 0) * r_X + (1-prob_A.h)*q_hat)", "(pb * r_X + (1-prob_A.h)*q_hat)", 1))

srec_eq4_build <- function(pkg_src = NULL) {
  if (is.null(pkg_src)) {
    root <- srec_eq4_dir
    while (!file.exists(file.path(root, "codebase", "README.md")) && dirname(root) != root) root <- dirname(root)
    pkg_src <- file.path(root, "codebase", "packages", "SelectiveIntegrative_Gaochenyin", "R")
  }
  ns <- asNamespace("SelectiveIntegrative")
  if (!("data_rt" %in% names(formals(ns$srEC)))) stop("SelectiveIntegrative 2.0 is needed (srEC(data_rt, data_ec, ...))")
  txt <- readLines(file.path(pkg_src, "utils_ACW.R"))
  load_hc <- function(lines) {
    env <- new.env(parent = ns); eval(parse(text = lines), envir = env)
    f <- get("estimate_hc", env); environment(f) <- ns; f
  }
  ## the snapshot must be the code that is installed
  if (!identical(deparse(load_hc(txt)), deparse(ns$estimate_hc)))
    stop("installed SelectiveIntegrative::estimate_hc differs from the snapshot in ", pkg_src)
  for (e in SREC_EQ4_EDITS) {
    k <- sum(lengths(regmatches(txt, gregexpr(e[1], txt, fixed = TRUE))))
    if (k != as.integer(e[3])) stop("estimate_hc edit '", e[1], "': found ", k, " times, expected ", e[3])
    txt <- gsub(e[1], e[2], txt, fixed = TRUE)
  }
  env <- new.env(parent = ns)
  assign("estimate_hc", load_hc(txt), envir = env)
  f <- ns$srEC; environment(f) <- env
  f
}

## Complete one srEC() return value: ACW.final = trial-only AIPW when no external control was kept; borrowed flag.
srec_eq4_finish <- function(p) {
  if (is.null(p$subset.idx)) stop("srEC() returned no subset.idx (srec_eq4() needs selective = TRUE)")
  p$n_borrowed <- length(p$subset.idx)
  p$borrowed <- p$n_borrowed > 0L
  if (!p$borrowed) {
    p$est$ACW.final <- p$est$AIPW
    p$sd$ACW.final <- p$sd$AIPW
  }
  if (is.null(p$est$ACW.final) || is.null(p$sd$ACW.final)) stop("srEC() kept external controls but returned no ACW.final")
  p
}

srec_eq4 <- local({
  fun <- NULL
  function(data_rt, data_ec, method = "glm", ...) {
    if ("selective" %in% names(list(...))) stop("srec_eq4() always fits the selective estimator; do not pass 'selective'")
    if (is.null(fun)) fun <<- srec_eq4_build()
    srec_eq4_finish(fun(data_rt = data_rt, data_ec = data_ec, method = method, ...))
  }
})
