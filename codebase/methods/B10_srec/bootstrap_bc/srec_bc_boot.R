## srEC (binary / continuous) with a bootstrap SE.
##
## Steve decided on 2026-12-19 that the srEC SE for binary and continuous outcomes is a bootstrap SE, following
## Lang Lang's RWD_lang wrapper (codebase/own_projects/RWD_lang/R/func/methods/SelectiveIntegrative_corrected_func.R):
##   - resample the treated arm, the trial controls and the external controls separately, with replacement, keeping
##     each group's size;
##   - rerun the whole srEC fit on every resample, including the selection of external controls;
##   - SE = SD of the B resampled estimates (B = 100 in RWD_lang);
##   - when no external control is kept, the selective estimates equal the trial-only AIPW.
## Point estimates are srEC's on the original data. The package's own influence-function SE is too small
## (Sijia, runs/5 in her PR 28) and is not used.
##
## Fit: SelectiveIntegrative 2.0 (Gaochenyin/SelectiveIntegrative), srEC(), the package this row uses. RWD_lang called
## the other package version (IntegrativeStats/SelectiveIntegrative 0.5, srEC(data.rct, data.ec)); only the
## resampling scheme is taken from it. A binary outcome is passed to srEC() as 0/1 numeric, so with method = "glm"
## the outcome models are linear probability models and the estimand is the risk difference.
##
## Usage:
##   source("codebase/methods/B10_srec/bootstrap_bc/srec_bc_boot.R")
##   r <- srec_bc_boot(data_rt = list(X = cbind(1, X_rt), A = A_rt, Y = Y_rt),
##                     data_ec = list(X = cbind(1, X_ec), Y = Y_ec), B = 100, seed = 1)
##   r$est; r$se

SREC_BC_ESTIMATORS <- c("AIPW", "ACW", "ACW.lasso", "ACW.final")

## One srEC fit; returns the four estimates and the number of external controls kept.
srec_bc_fit <- function(data_rt, data_ec, method = "glm", ...) {
  out <- SelectiveIntegrative::srEC(
    data_rt = data_rt,
    data_ec = list(list(X = data_ec$X, A = 0, Y = data_ec$Y)),
    method = method, ...)
  est <- lapply(out$est, function(v) unname(as.numeric(v))[1])
  n_kept <- length(out$subset.idx)
  if (n_kept == 0L) {                       # none kept: selective estimates = trial-only AIPW
    est$ACW.lasso <- est$AIPW
    est$ACW.final <- est$AIPW
  }
  list(est = unlist(est[SREC_BC_ESTIMATORS]), n_kept = n_kept)
}

srec_bc_boot <- function(data_rt, data_ec, B = 100L, seed = NULL, method = "glm",
                         fit_fun = srec_bc_fit, ...) {
  stopifnot(is.list(data_rt), all(c("X", "A", "Y") %in% names(data_rt)),
            is.list(data_ec), all(c("X", "Y") %in% names(data_ec)),
            B >= 2, all(data_rt$A %in% c(0, 1)))
  if (!is.null(seed)) set.seed(seed)
  idx_t <- which(data_rt$A == 1); idx_c <- which(data_rt$A == 0); n_e <- length(data_ec$Y)
  stopifnot(length(idx_t) > 0, length(idx_c) > 0, n_e > 0)

  fit0 <- fit_fun(data_rt, data_ec, method = method, ...)

  draw <- function(i) if (length(i) == 1L) i else sample(i, length(i), replace = TRUE)
  boot <- matrix(NA_real_, nrow = B, ncol = length(SREC_BC_ESTIMATORS),
                 dimnames = list(NULL, SREC_BC_ESTIMATORS))
  kept <- rep(NA_integer_, B); err <- character(0)
  for (b in seq_len(B)) {
    ir <- c(draw(idx_t), draw(idx_c))
    ie <- sample.int(n_e, n_e, replace = TRUE)
    rt_b <- list(X = data_rt$X[ir, , drop = FALSE], A = data_rt$A[ir], Y = data_rt$Y[ir])
    ec_b <- list(X = data_ec$X[ie, , drop = FALSE], Y = data_ec$Y[ie])
    fb <- tryCatch(fit_fun(rt_b, ec_b, method = method, ...), error = function(e) e)
    if (inherits(fb, "error")) { err <- c(err, conditionMessage(fb)); next }
    boot[b, ] <- fb$est[SREC_BC_ESTIMATORS]; kept[b] <- fb$n_kept
  }
  ok <- stats::complete.cases(boot)
  if (sum(ok) < 2L) stop("fewer than 2 bootstrap fits succeeded: ", paste(unique(err), collapse = "; "))
  se <- apply(boot[ok, , drop = FALSE], 2, stats::sd)
  list(est = fit0$est, se = se, n_kept = fit0$n_kept,
       B = B, B_ok = sum(ok), boot_n_kept = kept, boot = boot, errors = unique(err))
}
