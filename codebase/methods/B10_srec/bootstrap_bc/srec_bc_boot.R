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
## Full-borrowing ACW when no external control is kept: srEC 2.0 returns none, so it is fetched with a second
## srEC(selective = FALSE) fit. That refit gives the same ACW as the first fit only for a deterministic `method`
## (the default "glm"); with a random one (e.g. "gbm", "rf") it may differ, and srec_bc_boot() warns.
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
## then the AIPW; the full-borrowing ACW is left NA here and srec_bc_fit() fetches it with selective = FALSE.
srec_bc_parse <- function(out) {
  if (is.null(out$subset.idx)) stop("srEC() returned no subset.idx (was selective = FALSE?)")
  one <- function(v) { v <- unname(as.numeric(unlist(v))); if (length(v) >= 1L && is.finite(v[1])) v[1] else NA_real_ }
  est <- vapply(SREC_BC_ESTIMATORS, function(k) one(out$est[[k]]), numeric(1))
  n_kept <- length(out$subset.idx)
  if (n_kept == 0L) est[c("ACW.lasso", "ACW.final")] <- est[["AIPW"]]
  list(est = est, n_kept = n_kept)
}

## One srEC fit. If the selective fit returns no ACW (none kept), the full-borrowing ACW is computed by a second call
## with selective = FALSE: srEC 2.0 computes ACW before any selection (srEC.R, the `if(!selective)` return), so it is
## the same ACW the selective fit would have used.
srec_bc_fit <- function(data_rt, data_ec, method = "glm", ..., srec_fun = SelectiveIntegrative::srEC) {
  ec <- list(list(X = data_ec$X, A = 0, Y = data_ec$Y))
  r <- srec_bc_parse(srec_fun(data_rt = data_rt, data_ec = ec, method = method, selective = TRUE, ...))
  if (is.na(r$est[["ACW"]])) {
    full <- tryCatch(srec_fun(data_rt = data_rt, data_ec = ec, method = method, selective = FALSE, ...),
                     error = function(e) NULL)          # a failed refit leaves only ACW as NA
    v <- if (is.null(full)) numeric(0) else unname(as.numeric(unlist(full$est$ACW)))
    if (length(v) >= 1L && is.finite(v[1])) r$est[["ACW"]] <- v[1]
  }
  r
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

## Arguments in `...` go to srEC() unchanged in every resample, so one value per patient cannot follow the resampled
## rows. Refuse them (and `weights` by name).
srec_bc_check_dots <- function(dots, n_rt, n_e) {
  if ("selective" %in% names(dots))
    stop("srec_bc_boot() always fits the selective estimator; do not pass 'selective' (with selective = FALSE ",
         "srEC() returns no subset.idx and every fit would look as if no external control were kept)")
  if ("subset" %in% names(dots))
    stop("argument 'subset' is not supported: it picks trial rows by position, which no longer match after resampling")
  if ("weights" %in% names(dots))
    stop("argument 'weights' is not supported by this wrapper")
  sizes <- c(n_rt, n_e, n_rt + n_e)
  for (k in seq_along(dots)) {
    v <- dots[[k]]; nm <- if (is.null(names(dots))) "" else names(dots)[k]
    len <- if (is.matrix(v) || is.data.frame(v)) nrow(v) else if (is.atomic(v)) length(v) else NA_integer_
    if (!is.na(len) && len > 1L && len %in% sizes)
      stop("argument '", nm, "' in ... looks like one value per patient (length ", len, "); it cannot follow the ",
           "bootstrap rows and is not supported by this wrapper")
  }
  invisible(TRUE)
}

srec_bc_boot <- function(data_rt, data_ec, B = 100L, seed = NULL, method = "glm",
                         fit_fun = srec_bc_fit, ...) {
  stopifnot(is.list(data_rt), all(c("X", "A", "Y") %in% names(data_rt)),
            is.list(data_ec), all(c("X", "Y") %in% names(data_ec)),
            B >= 2, all(data_rt$A %in% c(0, 1)))
  idx_t <- which(data_rt$A == 1); idx_c <- which(data_rt$A == 0); n_e <- length(data_ec$Y)
  stopifnot(length(idx_t) > 0, length(idx_c) > 0, n_e > 0)
  srec_bc_check_dots(list(...), length(data_rt$Y), n_e)
  if (!identical(method, "glm"))
    warning("method = '", method, "': when no external control is kept, the full-borrowing ACW is refitted with ",
            "selective = FALSE; this matches the first fit only for a deterministic method such as the default 'glm'")

  ## All resampling indices are drawn before any fit, so a set.seed() inside a fit (or caret's seeds) cannot make
  ## the resamples repeat.
  if (!is.null(seed)) set.seed(seed)
  draw <- function(i) if (length(i) == 1L) i else sample(i, length(i), replace = TRUE)
  idx <- lapply(seq_len(B), function(b) list(ir = c(draw(idx_t), draw(idx_c)),
                                             ie = sample.int(n_e, n_e, replace = TRUE)))

  fit0 <- fit_fun(data_rt, data_ec, method = method, ...)

  boot <- matrix(NA_real_, nrow = B, ncol = length(SREC_BC_ESTIMATORS),
                 dimnames = list(NULL, SREC_BC_ESTIMATORS))
  kept <- rep(NA_integer_, B); err <- character(0)
  for (b in seq_len(B)) {
    rt_b <- srec_bc_take_rt(data_rt, idx[[b]]$ir)
    ie <- idx[[b]]$ie
    ec_b <- list(X = data_ec$X[ie, , drop = FALSE], Y = data_ec$Y[ie])
    fb <- tryCatch(fit_fun(rt_b, ec_b, method = method, ...), error = function(e) e)
    if (inherits(fb, "error")) { err <- c(err, conditionMessage(fb)); next }
    boot[b, ] <- fb$est[SREC_BC_ESTIMATORS]; kept[b] <- fb$n_kept
  }
  ok <- !is.na(kept)                                   # resamples whose fit ran
  if (sum(ok) < 2L) stop("fewer than 2 bootstrap fits succeeded: ", paste(unique(err), collapse = "; "))
  se <- apply(boot[ok, , drop = FALSE], 2, function(v) { v <- v[!is.na(v)]; if (length(v) >= 2L) stats::sd(v) else NA_real_ })
  list(est = fit0$est, se = se, n_kept = fit0$n_kept,
       B = B, B_ok = sum(ok), B_by_estimator = colSums(!is.na(boot[ok, , drop = FALSE])),
       boot_n_kept = kept, boot = boot, idx = idx, errors = unique(err))
}
