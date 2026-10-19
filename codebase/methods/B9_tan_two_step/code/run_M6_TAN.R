## =====================================================================================
## MDS-1 reference implementation -- M6_TAN
## TAN two-step frequentist dynamic borrowing, EXPONENTIAL working model in BOTH steps.
## Tan et al. 2022, Contemp Clin Trials Commun 30:101000, sections 2.2.1-2.2.2.
##
## Spec: master_dataset/adapters/M6_TAN.md
## View B (IPD survival). Uses ONLY the columns time, event, A, E.
## No covariates, no `study`, no aggregate counts, no MAP prior.
##
## PINNED HYPERPARAMETERS (adapters/M6_TAN.md -- do not re-tune, no grid):
##   c_adj_TAN        = 10        decay constant in w = exp(-c * |beta_ext|)
##   alpha_one_sided  = 0.025     reject iff z = beta_h/se_h < qnorm(0.025) = -1.959964
##   rmst_tau         = 24        months; RMST horizon, exponential closed form
##   model family     = exponential (constant hazard) closed-form MLE in steps 1 AND 2
##   covariate adj.   = NONE in either step (literal paper model)
##   weight grain     = ONE common w for all 250 pooled external patients (H1..H4)
##   continuity corr. = 0 (none). Do NOT add the eps = 0.5 of the RDB_006 reproduction.
##   step-2 SE        = model-based weighted-exponential SE sqrt(1/D1w + 1/D0w).
##                      NOT robust/sandwich (coxph would silently switch to sandwich with
##                      non-integer weights), NOT bootstrap.
##
## DETERMINISM: this method contains NO randomness whatsoever. Every output is a closed-form
## function of (D_ext, T_ext, D_ctl, T_ctl, D_trt, T_trt) read off the shipped data, so no seed
## is set and the RNG stream is never touched. Two runs are bit-identical by construction, and
## the script ASSERTS that at the end (`rng hygiene`) so a future edit cannot silently break it.
##
## Usage:  Rscript reference/run_M6_TAN.R [n_rep=25] [outdir=<master_dataset>]
## Writes: <outdir>/reference/answers/M6_TAN.csv   (one row per rep x setting)
## =====================================================================================

## ---- pin the printing environment ---------------------------------------------------------------
## write.csv emits 15 significant digits, but WHICH bytes it emits depends on session options that a
## user's ~/.Rprofile can change: `scipen` flips fixed vs scientific notation and `OutDec` would
## replace the decimal point with a comma and corrupt the CSV outright. Pin both so the output file
## is byte-identical across environments, not merely across two runs in the same shell.
options(scipen = 0, OutDec = ".", stringsAsFactors = FALSE)

## RNG fingerprint taken BEFORE anything else runs. This method must consume no randomness at all;
## the assertion at the bottom compares against this and fails loudly if that ever stops being true.
.rng_fingerprint <- function()
  list(kind = RNGkind(),
       seed = if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL)
.RNG_BEFORE <- .rng_fingerprint()

## ---- locate the master_dataset directory (this file lives in <master>/reference/) ---------------
.this_file <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(f[1], mustWork = FALSE) else NA_character_
})
MASTER_DIR <- if (!is.na(.this_file)) dirname(dirname(.this_file)) else
  "/Users/stevegao/Documents/Codex/stat_ai/master_dataset"
if (!file.exists(file.path(MASTER_DIR, "mds1_generate.R")))
  MASTER_DIR <- "/Users/stevegao/Documents/Codex/stat_ai/master_dataset"

## Rule 1: derived columns come from the shipped generator, never re-derived here.
source(file.path(MASTER_DIR, "mds1_generate.R"))

## ---- CLI ---------------------------------------------------------------------------------------
args   <- commandArgs(trailingOnly = TRUE)
N_REP  <- if (length(args) >= 1L && nzchar(args[1])) as.integer(args[1]) else 25L
OUTDIR <- if (length(args) >= 2L && nzchar(args[2])) args[2] else MASTER_DIR
stopifnot(is.finite(N_REP), N_REP >= 1L)

## ---- pinned hyperparameters ---------------------------------------------------------------------
C_ADJ_TAN       <- 10
ALPHA_ONE_SIDED <- 0.025
RMST_TAU        <- 24
Z_CRIT          <- qnorm(ALPHA_ONE_SIDED)        # -1.959963984540054
Z_CI            <- qnorm(1 - ALPHA_ONE_SIDED)    # +1.959963984540054

SETTINGS <- c("null", "alt", "congruent")

## shipped MDS-1 cohort sizes (NOT the adapter file's stale 200/100/100/120/130/150)
COHORTS  <- c("conc_trt", "conc_ctl", "H1", "H2", "H3", "H4")
COH_N    <- c(250L, 125L, 50L, 60L, 65L, 75L)
N_PER_REP <- sum(COH_N)                                    # 625
N_TRT    <- COH_N[1]                                       # 250 concurrent experimental
N_CTL    <- COH_N[2]                                       # 125 concurrent control
N_EXT    <- sum(COH_N[3:6])                                # 250 pooled external (H1..H4)

## ---- truth anchors, READ FROM truth/mds1_truth.csv, never hard-coded ----------------------------
## Every stale number that has bitten this benchmark was a ground-truth value copied inline into a
## script or a spec. The console summary below quotes truth, so it must read truth. Base R only, and
## it degrades to NA rather than failing if the truth file is absent.
truth_anchor <- local({
  f <- file.path(MASTER_DIR, "truth", "mds1_truth.csv")
  tt <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  function(setting, quantity) {
    if (is.null(tt)) return(NA_real_)
    v <- tt$value[tt$setting == setting & tt$quantity == quantity]
    if (length(v) == 1L) as.numeric(v) else NA_real_
  }
})

## ---- the method ---------------------------------------------------------------------------------
## d must carry: time (>0), event (0/1), Z (=A, experimental indicator), E (external indicator).

tan_input <- function(d0) {
  out <- data.frame(
    time  = as.numeric(d0$time),
    event = as.integer(d0$event),
    Z     = as.integer(d0$A),
    E     = as.integer(d0$E)
  )
  stopifnot(all(out$time > 0), all(out$event %in% 0:1),
            all(out$Z %in% 0:1), all(out$E %in% 0:1),
            all(out$Z[out$E == 1] == 0))   # external data must be control-only
  out
}

## Column template so the failure branch and the success branch are rbind-compatible and
## identically ordered (the adapter's draft driver crashed here; see its verification notes).
TAN_COLS <- c("D_ext", "T_ext", "D_ctl", "T_ctl",
              "beta_ext", "se_beta_ext", "HR_RWD", "w_TAN",
              "D1w", "T1w", "D0w", "T0w", "lambda_trt", "lambda_hyb_ctl",
              "beta_h", "se_h", "z_score", "ci_lower", "ci_upper", "reject",
              "eff_ext_events", "eff_ext_n", "rmst_diff", "status")

tan_empty <- function(status) {
  x <- as.list(rep(NA_real_, length(TAN_COLS))); names(x) <- TAN_COLS
  x$status <- status
  x
}

rmst_exp <- function(lambda, tau) (1 - exp(-lambda * tau)) / lambda

tan_exp_twostep <- function(d, c_adj = C_ADJ_TAN, alpha = ALPHA_ONE_SIDED, tau = RMST_TAU) {

  ## ---- STEP 1 -- exponential model on CONTROLS ONLY (Z == 0): external vs concurrent ----
  ##      lambda(t; z_ext) = lambda0 * exp(beta_ext * z_ext). Unadjusted, unweighted.
  i_ext <- d$Z == 0 & d$E == 1
  i_ctl <- d$Z == 0 & d$E == 0
  ## per-replicate subset guard: step 1 must see exactly the pooled external cohort and the
  ## concurrent control arm, and step 2 exactly the treated arm. Catches a mis-subset (e.g. an
  ## `E == 0` typo that folds the concurrent controls into the external pool) that no aggregate
  ## summary would reveal, because the estimate stays plausible.
  stopifnot(sum(i_ext) == N_EXT, sum(i_ctl) == N_CTL, sum(d$Z == 1) == N_TRT)
  D_ext <- sum(d$event[i_ext]); T_ext <- sum(d$time[i_ext])
  D_ctl <- sum(d$event[i_ctl]); T_ctl <- sum(d$time[i_ctl])
  if (D_ext == 0 || D_ctl == 0 || T_ext <= 0 || T_ctl <= 0)
    return(tan_empty("undefined_step1"))

  beta_ext <- log((D_ext / T_ext) / (D_ctl / T_ctl))   # exponential MLE log hazard ratio
  se_ext   <- sqrt(1 / D_ext + 1 / D_ctl)              # model-based (observed information)
  w        <- exp(-c_adj * abs(beta_ext))              # the paper's weight function

  ## ---- STEP 2 -- SAME exponential model on ALL patients, outcome ~ Z ----
  ##      weight = w for every external patient, 1 for every concurrent-trial patient.
  wt <- ifelse(d$E == 1, w, 1)
  i1 <- d$Z == 1; i0 <- d$Z == 0
  D1 <- sum(wt[i1] * d$event[i1]); T1 <- sum(wt[i1] * d$time[i1])
  D0 <- sum(wt[i0] * d$event[i0]); T0 <- sum(wt[i0] * d$time[i0])
  if (D1 == 0 || D0 == 0 || T1 <= 0 || T0 <= 0) return(tan_empty("undefined_step2"))

  lam1 <- D1 / T1; lam0 <- D0 / T0
  beta_h <- log(lam1 / lam0)
  se_h   <- sqrt(1 / D1 + 1 / D0)   # model-based weighted-exponential SE. Not a sandwich.
  z      <- beta_h / se_h

  list(D_ext = D_ext, T_ext = T_ext, D_ctl = D_ctl, T_ctl = T_ctl,
       beta_ext = beta_ext, se_beta_ext = se_ext, HR_RWD = exp(beta_ext), w_TAN = w,
       D1w = D1, T1w = T1, D0w = D0, T0w = T0,
       lambda_trt = lam1, lambda_hyb_ctl = lam0,
       beta_h = beta_h, se_h = se_h, z_score = z,
       ci_lower = beta_h - Z_CI * se_h,
       ci_upper = beta_h + Z_CI * se_h,
       reject = as.integer(z < qnorm(alpha)),           # alpha = 0.025 one-sided, superiority
       eff_ext_events = w * D_ext,
       eff_ext_n = w * sum(i_ext),
       rmst_diff = rmst_exp(lam1, tau) - rmst_exp(lam0, tau),
       status = "ok")
}

## ---- driver -------------------------------------------------------------------------------------
cfg <- mds1_config()
rows <- vector("list", 0L)

cat(sprintf("M6_TAN reference: n_rep = %d, settings = %s, c = %g, alpha = %g, tau = %g\n",
            N_REP, paste(SETTINGS, collapse = "/"), C_ADJ_TAN, ALPHA_ONE_SIDED, RMST_TAU))

t_start <- Sys.time()
for (s in SETTINGS) {
  f <- file.path(MASTER_DIR, "data", sprintf("mds1_ipd_%s.rds", s))
  if (!file.exists(f)) stop("missing IPD file: ", f)
  ipd <- readRDS(f)                                   # read ONCE per setting, never in the loop
  ipd <- ipd[ipd$rep <= N_REP, , drop = FALSE]
  ipd <- mds1_derive(ipd, cfg)                        # Rule 1: fu_admin etc. from the generator
  reps_have <- sort(unique(ipd$rep))
  ## `rep <= N_REP` silently assumes the shipped replicate ids are 1..N. Assert it rather than
  ## assume it: a file numbered from 0, or with a gap, would otherwise be short by one row per
  ## setting and the CSV would still look well-formed.
  if (!identical(as.integer(reps_have), seq_len(N_REP)))
    stop(sprintf("setting %s: replicate ids are not exactly 1..%d (have %d ids, range %s-%s)",
                 s, N_REP, length(reps_have), min(reps_have), max(reps_have)))

  ## dataset-level QC over EVERY loaded replicate, not just the first (a truncated or partially
  ## regenerated file has a correct first replicate and a wrong tail).
  stopifnot(nrow(ipd) == N_REP * N_PER_REP)
  stopifnot(identical(as.integer(table(as.character(ipd$cohort))[COHORTS]),
                      as.integer(N_REP * COH_N)))
  stopifnot(all(ipd$A[ipd$E == 1L] == 0L),            # external cohort is control-only
            all(ipd$time > 0), all(ipd$event %in% 0:1),
            min(ipd$fu_admin) >= 24)                  # tau = 24 needs no extrapolation

  spl <- split(seq_len(nrow(ipd)), ipd$rep)
  for (r in reps_have) {
    d  <- tan_input(ipd[spl[[as.character(r)]], , drop = FALSE])
    res <- tan_exp_twostep(d)
    rows[[length(rows) + 1L]] <-
      cbind(data.frame(rep = as.integer(r), setting = s, stringsAsFactors = FALSE),
            as.data.frame(res[TAN_COLS], stringsAsFactors = FALSE))
  }
  rm(ipd); invisible(gc(verbose = FALSE))
}

ans <- do.call(rbind, rows)
ans <- ans[order(ans$rep, match(ans$setting, SETTINGS)), ]
rownames(ans) <- NULL
stopifnot(names(ans)[1:2] == c("rep", "setting"))

## ---- integrity checks that the DGP guarantees ---------------------------------------------------
## Common random numbers (README section 2): within a replicate the concurrent-control arm and --
## for null vs alt -- the external cohorts are bit-identical across settings, and step 1 never
## touches treated patients. So EVERY column that is a function of the external cohort and/or the
## concurrent control arm alone must agree EXACTLY (zero tolerance) between null and alt.
## Conversely every column that involves the treated arm MUST differ, otherwise `alt` is a copy of
## `null` -- a bug that a same-direction tolerance check would happily pass.
COUPLED <- c("D_ext", "T_ext", "D_ctl", "T_ctl", "beta_ext", "se_beta_ext", "HR_RWD", "w_TAN",
             "D0w", "T0w", "lambda_hyb_ctl", "eff_ext_events", "eff_ext_n")
DECOUPLED <- c("D1w", "T1w", "lambda_trt", "beta_h", "se_h", "z_score",
               "ci_lower", "ci_upper", "rmst_diff")

nn <- ans[ans$setting == "null", ]; aa <- ans[ans$setting == "alt", ]
nn <- nn[order(nn$rep), ]; aa <- aa[order(aa$rep), ]     # align on rep, never on row position
stopifnot(identical(nn$rep, aa$rep))
dev_coupled <- vapply(COUPLED, function(cl) max(abs(nn[[cl]] - aa[[cl]])), numeric(1))
cat(sprintf("integrity: max|null - alt| over %d common-random-number columns = %.3e  (must be 0)\n",
            length(COUPLED), max(dev_coupled)))
if (any(dev_coupled != 0))
  stop("common-random-number violation in: ",
       paste(names(dev_coupled)[dev_coupled != 0], collapse = ", "))
same_anyway <- vapply(DECOUPLED, function(cl) all(nn[[cl]] == aa[[cl]]), logical(1))
if (N_REP > 1L && any(same_anyway))
  stop("null and alt are identical in treated-arm column(s): ",
       paste(names(same_anyway)[same_anyway], collapse = ", "))

## Write the answer file BEFORE judging the statuses. The whole point of the `status` column is that
## a bad replicate degrades to NA instead of killing the run; aborting here would make the failure
## branch unemittable, which is exactly the defect the adapter's verification flagged in its draft.
outfile <- file.path(OUTDIR, "reference", "answers", "M6_TAN.csv")
dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)
write.csv(ans, outfile, row.names = FALSE)
if (!all(ans$status == "ok"))
  warning(sprintf("%d of %d replicate-settings did not return status 'ok': %s",
                  sum(ans$status != "ok"), nrow(ans),
                  paste(unique(ans$status[ans$status != "ok"]), collapse = ", ")),
          call. = FALSE, immediate. = TRUE)

el <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
cat(sprintf("wrote %s  (%d rows, %d cols) in %.2f s\n", outfile, nrow(ans), ncol(ans), el))

## ---- console summary (NOT the graded artifact; the CSV is) --------------------------------------
for (s in SETTINGS) {
  x <- ans[ans$setting == s, ]
  cat(sprintf("[%-9s] mean beta_ext %+.6f | mean w %.4f median w %.4f | mean beta_h %+.6f sd %.4f | mean se_h %.4f | reject %d/%d | mean rmst_diff %+.4f\n",
              s, mean(x$beta_ext), mean(x$w_TAN), median(x$w_TAN),
              mean(x$beta_h), sd(x$beta_h), mean(x$se_h), sum(x$reject), nrow(x),
              mean(x$rmst_diff)))
}
## Truth anchors, read live from truth/mds1_truth.csv (never hard-coded). `beta_ext` converges to
## tan_step1_limit; `beta_h` is graded against loghr_exponential_unadj -- NOT the conditional
## log(0.70) = -0.356675 and NOT the unadjusted Cox limit -0.328393.
cat("truth anchors (from truth/mds1_truth.csv):\n")
for (s in SETTINGS) {
  x <- ans[ans$setting == s, ]
  a1 <- truth_anchor(s, "tan_step1_limit"); a2 <- truth_anchor(s, "loghr_exponential_unadj")
  mc1 <- sd(x$beta_ext) / sqrt(nrow(x)); mc2 <- sd(x$beta_h) / sqrt(nrow(x))
  cat(sprintf("  [%-9s] tan_step1_limit %+.9f  (mean beta_ext %+.6f, %+.2f mcse) | loghr_exponential_unadj %+.9f  (mean beta_h %+.6f, %+.2f mcse vs the w=0 limit)\n",
              s, a1, mean(x$beta_ext), (mean(x$beta_ext) - a1) / mc1,
              a2, mean(x$beta_h), (mean(x$beta_h) - a2) / mc2))
}
cat("  NOTE: under `null`/`alt` the estimator's limit is beta_dagger_h(w), which sits BETWEEN the\n",
    "        w=0 and w=1 brackets, so a nonzero gap from loghr_exponential_unadj is the borrowing\n",
    "        bias, not an implementation error. Under `congruent` the bracket collapses to a point\n",
    "        and mean(beta_h) MUST converge to loghr_exponential_unadj -- that is the sharp check.\n",
    sep = "")

## ---- determinism guard --------------------------------------------------------------------------
## This method is closed-form and must consume no randomness. If a future edit introduces an
## unseeded draw, the RNG fingerprint changes and this fails rather than silently producing a
## non-reproducible answer file.
if (!identical(.rng_fingerprint(), .RNG_BEFORE))
  stop("RNG state changed during the run: this method must be deterministic and RNG-free")
cat(sprintf("rng hygiene: RNG stream untouched (kind = %s, .Random.seed %s) -> output is bit-reproducible\n",
            RNGkind()[1],
            if (is.null(.RNG_BEFORE$seed)) "never created" else "unchanged"))
