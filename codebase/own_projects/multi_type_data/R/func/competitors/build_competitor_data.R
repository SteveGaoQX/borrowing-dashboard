# R/func/competitors/build_competitor_data.R
#
# Adapts sim_mixed_data() output (R/func/exp_sim_data/2/sim_data.R) into the
# individual-patient-data (IPD) long format expected by the 4 legacy
# borrowing competitors (SrEC, TAN, freq_ppp, CWPP).
#
# Why this file exists
# ---------------------
# Our Bayesian method borrows BOTH Type I historical IPD and Type II
# historical aggregate (reconstructed-KM summary: t_report / y_logit /
# V_logit) data. The 4 competitors can only ever borrow historical CONTROL
# individual-patient-data - none of them has a mechanism to ingest an
# aggregate summary at a reporting time. Excluding Type II here is not an
# oversight, it is the whole point of the comparison: Type II data is
# exactly the extra information our method can use and the competitors
# structurally cannot, so this adapter enforces that information ceiling by
# construction. Every `data_type == "II"` historical entry is dropped.
#
# Null covariate X
# -----------------
# The 4 competitors come from a covariate-adjustment world (propensity
# scores, covariate-adjusted borrowing, etc.) and their implementations
# expect a per-subject covariate `X` to be present. `sim_mixed_data()` is a
# covariate-free "recover-data" generator, so there is no real X to hand
# them. We attach X ~ iid N(0, cov_sd^2), with the SAME distribution in
# every arm (concurrent control / concurrent treatment / external Type I
# controls) and no relationship to the outcome. Because X carries no signal
# and no between-arm imbalance, any PS-matching / covariate-adjustment step
# inside the competitor code collapses (up to Monte Carlo noise) to
# unadjusted borrowing - so the competitors are evaluated on their core
# borrowing logic rather than on how well they happen to model a covariate
# that does not exist in our data-generating process.

# -- internal: draw the null covariate without disturbing the ambient RNG --
.draw_null_covariate <- function(n, cov_sd, cov_seed) {
  if (is.null(cov_seed)) {
    return(stats::rnorm(n, mean = 0, sd = cov_sd))
  }

  if (requireNamespace("withr", quietly = TRUE)) {
    return(withr::with_seed(cov_seed, stats::rnorm(n, mean = 0, sd = cov_sd)))
  }

  # Manual save/restore of .Random.seed, guarding the not-yet-initialized case
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }

  set.seed(cov_seed)
  x <- stats::rnorm(n, mean = 0, sd = cov_sd)

  if (had_seed) {
    assign(".Random.seed", old_seed, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    # set.seed() created .Random.seed where none existed before; remove it
    # to restore the true "not yet initialized" ambient state.
    rm(".Random.seed", envir = .GlobalEnv)
  }

  x
}

#' Build IPD data.frame for covariate-adjustment competitor methods
#'
#' Assembles a single long-format IPD data.frame from the output of
#' `sim_mixed_data()`, restricted to data the 4 competitor methods (SrEC,
#' TAN, freq_ppp, CWPP) can actually use: concurrent current-trial IPD
#' (control + treatment) plus pooled Type I historical control IPD. All
#' Type II (aggregate) historical entries are dropped - see file header for
#' why.
#'
#' @param sim_lst  Output of `sim_mixed_data()`:
#'   `list(current, historical, truth, cfg_echo)`. `sim_lst$current` must
#'   have columns `time, event, Z`. `sim_lst$historical` must be a list of
#'   entries with `data_type` and, for `data_type == "I"` entries, `data`
#'   containing columns `time, event`.
#' @param cov_sd   SD of the iid N(0, cov_sd^2) null covariate X attached to
#'   every row. Default 0.5.
#' @param cov_seed Optional integer seed. If supplied, X is drawn
#'   reproducibly on a private RNG stream that does NOT disturb the caller's
#'   ambient `.Random.seed` (uses `withr::with_seed()` when the `withr`
#'   package is installed; otherwise manually saves and restores
#'   `.Random.seed`, including the not-yet-initialized case). If `NULL`
#'   (default), X is drawn from the ambient RNG stream and is not
#'   reproducible across calls.
#'
#' @return A data.frame (`stringsAsFactors = FALSE`, fresh row names) with
#'   columns, in order, `time, event, Z, E, C, X, w`:
#'   - `time, event`: survival time and event indicator (as generated).
#'   - `Z`: treatment indicator. 1 = current-trial treatment arm, 0 =
#'     control (both concurrent current-trial control and pooled external
#'     Type I historical control rows, since historical studies here are
#'     controls-only).
#'   - `E`: external-data indicator. 1 = row came from a Type I historical
#'     study, 0 = row came from the concurrent current trial.
#'   - `C`: concurrent-control indicator, `as.integer(E == 0L & Z == 0L)`.
#'     Some competitor implementations key off this flag directly rather
#'     than recomputing it from E/Z.
#'   - `X`: null covariate, N(0, cov_sd^2), identical distribution in every
#'     arm (see file header).
#'   - `w`: fixed at 1 for every row. The competitors manage their own
#'     internal borrowing weights and do not consume our simulation's IPD
#'     weights.
#'
#' Row provenance:
#'   - Concurrent control rows: `sim_lst$current[Z == 0, ]` -> E = 0, Z = 0.
#'   - Concurrent treatment rows: `sim_lst$current[Z == 1, ]` -> E = 0, Z = 1.
#'   - External rows: EVERY entry of `sim_lst$historical` with
#'     `data_type == "I"` contributes its `$data` (time, event) -> E = 1,
#'     Z = 0. If there is more than one Type I study, all of them are pooled
#'     together (the competitors do not distinguish between historical
#'     studies). If there are zero Type I studies, the external block is
#'     empty (0 rows) and the returned data.frame contains only concurrent
#'     rows.
#'   - Every `data_type == "II"` entry is skipped entirely.
build_competitor_data <- function(sim_lst, cov_sd = 0.5, cov_seed = NULL) {
  stopifnot(is.list(sim_lst))
  if (is.null(sim_lst$current) || is.null(sim_lst$historical)) {
    stop("sim_lst must contain both '$current' and '$historical' (output of sim_mixed_data()).")
  }

  cur <- sim_lst$current
  req_cols <- c("time", "event", "Z")
  missing_cols <- setdiff(req_cols, names(cur))
  if (length(missing_cols) > 0L) {
    stop("sim_lst$current is missing required column(s): ",
         paste(missing_cols, collapse = ", "))
  }

  cur_ctrl <- data.frame(
    time  = cur$time[cur$Z == 0L],
    event = cur$event[cur$Z == 0L],
    Z     = 0L,
    E     = 0L,
    stringsAsFactors = FALSE
  )
  cur_trt <- data.frame(
    time  = cur$time[cur$Z == 1L],
    event = cur$event[cur$Z == 1L],
    Z     = 1L,
    E     = 0L,
    stringsAsFactors = FALSE
  )

  # Pool every Type I historical entry as external IPD controls; drop
  # every Type II (aggregate) entry entirely.
  typeI_dfs <- list()
  for (h in sim_lst$historical) {
    if (!identical(h$data_type, "I")) next
    hd <- h$data
    if (is.null(hd) || !all(c("time", "event") %in% names(hd))) {
      stop("Type I historical entry '", h$study_id,
           "' is missing required columns 'time'/'event' in $data.")
    }
    typeI_dfs[[length(typeI_dfs) + 1L]] <- data.frame(
      time  = hd$time,
      event = hd$event,
      Z     = 0L,
      E     = 1L,
      stringsAsFactors = FALSE
    )
  }

  if (length(typeI_dfs) > 0L) {
    ext_df <- do.call(rbind, typeI_dfs)
  } else {
    ext_df <- data.frame(
      time = numeric(0), event = integer(0), Z = integer(0), E = integer(0),
      stringsAsFactors = FALSE
    )
  }

  d <- rbind(cur_ctrl, cur_trt, ext_df)

  d$C <- as.integer(d$E == 0L & d$Z == 0L)
  d$X <- .draw_null_covariate(nrow(d), cov_sd = cov_sd, cov_seed = cov_seed)
  d$w <- 1

  d <- d[, c("time", "event", "Z", "E", "C", "X", "w")]
  rownames(d) <- NULL
  d
}
