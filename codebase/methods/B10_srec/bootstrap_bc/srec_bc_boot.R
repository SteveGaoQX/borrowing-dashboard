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

## Turn one srEC() return value into the four estimates and the number of external controls kept.
## When none is kept, srEC 2.0 (srEC.R, the "no external controls are selected" branch) reads a list element that does
## not exist (EST.ACW.res$tau_hc_i), so its ACW comes back empty and there is no ACW.final. The selective estimates are
## then the AIPW, and the full-borrowing ACW is NA for that fit only; it does not drop the other columns.
srec_bc_parse <- function(out) {
  if (is.null(out$subset.idx)) stop("srEC() returned no subset.idx (was selective = FALSE?)")
  one <- function(v) { v <- unname(as.numeric(unlist(v))); if (length(v) >= 1L && is.finite(v[1])) v[1] else NA_real_ }
  est <- vapply(SREC_BC_ESTIMATORS, function(k) one(out$est[[k]]), numeric(1))
  n_kept <- length(out$subset.idx)
  if (n_kept == 0L) est[c("ACW.lasso", "ACW.final")] <- est[["AIPW"]]
  list(est = est, n_kept = n_kept)
}

## One srEC fit.
srec_bc_fit <- function(data_rt, data_ec, method = "glm", ...) {
  out <- SelectiveIntegrative::srEC(
    data_rt = data_rt,
    data_ec = list(list(X = data_ec$X, A = 0, Y = data_ec$Y)),
    method = method, ...)
  srec_bc_parse(out)
}

## Resample one trial list by row index: X, A, Y and any per-patient element (length n) follow the rows; scalars such
## as a known randomisation probability prob_A are kept as they are.
srec_bc_take_rt <- function(data_rt, ir) {
  n <- length(data_rt$Y)
  lapply(data_rt, function(v) {
    if (is.matrix(v) || is.data.frame(v)) v[ir, , drop = FALSE]
    else if (is.null(v) || length(v) == 1L) v
    else if (length(v) == n) v[ir]
    else stop("data_rt element of length ", length(v), " is neither a scalar nor one value per patient")
  })
}

srec_bc_boot <- function(data_rt, data_ec, B = 100L, seed = NULL, method = "glm",
                         fit_fun = srec_bc_fit, ...) {
  if ("selective" %in% names(list(...)))
    stop("srec_bc_boot() always fits the selective estimator; do not pass 'selective' (with selective = FALSE ",
         "srEC() returns no subset.idx and every fit would look as if no external control were kept)")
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
    rt_b <- srec_bc_take_rt(data_rt, ir)
    ec_b <- list(X = data_ec$X[ie, , drop = FALSE], Y = data_ec$Y[ie])
    fb <- tryCatch(fit_fun(rt_b, ec_b, method = method, ...), error = function(e) e)
    if (inherits(fb, "error")) { err <- c(err, conditionMessage(fb)); next }
    boot[b, ] <- fb$est[SREC_BC_ESTIMATORS]; kept[b] <- fb$n_kept
  }
  ok <- !is.na(kept)                                   # resamples whose fit ran (an NA ACW alone does not drop one)
  if (sum(ok) < 2L) stop("fewer than 2 bootstrap fits succeeded: ", paste(unique(err), collapse = "; "))
  se <- apply(boot[ok, , drop = FALSE], 2, function(v) { v <- v[!is.na(v)]; if (length(v) >= 2L) stats::sd(v) else NA_real_ })
  list(est = fit0$est, se = se, n_kept = fit0$n_kept,
       B = B, B_ok = sum(ok), B_by_estimator = colSums(!is.na(boot[ok, , drop = FALSE])),
       boot_n_kept = kept, boot = boot, errors = unique(err))
}
