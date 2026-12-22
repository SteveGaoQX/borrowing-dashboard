# Test fixtures only: participant-level records that reproduce a dataset's summaries exactly, so the engines fitted to
# records (hdbayes, psborrow2) can be checked against the closed forms on the same data. The engines never rebuild rows
# from summaries (data with summaries only are computed directly from them, route_engine() in 05_wrapper_helpers.R).

# n values with exactly this mean and sd (sample sd, n - 1)
fixture_values <- function(n, mean, sd) {
  z <- stats::qnorm(stats::ppoints(n))
  mean + sd * (z - mean(z)) / stats::sd(z)
}

# Whole patients (time, event) with exactly the events r_k and exposure E_k in every interval (b_k, b_k+1]: worked back
# from the last interval, the patients still followed later spend the whole interval in it; the rest of its exposure is
# shared by the patients who stop in it (the events among them).
fixture_pwe_records <- function(r, E, b) {
  K <- length(b) - 1L; len <- diff(b)
  n <- numeric(K); x <- numeric(K); S <- 0
  for (k in K:1) {
    R <- max(E[k] - len[k] * S, 0)
    tol <- 1e-9 * max(E[k], len[k] * S, len[k])
    n[k] <- if (R > tol) max(r[k], ceiling(R / len[k] - 1e-9)) else r[k]
    x[k] <- if (n[k] > 0) min(R / n[k], len[k]) else 0
    S <- S + n[k]
  }
  ks <- which(n > 0)
  data.frame(time = rep(pmin(b[ks] + x[ks], b[ks + 1]), n[ks]),
             event = unlist(lapply(ks, function(k) rep(c(1L, 0L), c(r[k], n[k] - r[k])))))
}

# The dataset with participant-level records for the current trial and every historical study that agree with its
# summaries (survival: every historical study becomes format participant_level, and each arm's n and events follow the
# records). A study column is included.
as_records <- function(ds) {
  ep <- endpoint_type(ds)
  b <- as.numeric(unlist(ds$endpoint$time_breaks))
  rows <- list()
  grp <- function(g, src, arm, study) {
    df <- switch(ep,
      binary = data.frame(outcome = rep(c(1L, 0L), c(g$x, g$n - g$x))),
      continuous = data.frame(outcome = fixture_values(g$n, g$mean, g$sd)),
      survival = fixture_pwe_records(as.numeric(unlist(g$interval_events)), as.numeric(unlist(g$interval_exposure)), b))
    rows[[length(rows) + 1L]] <<- data.frame(source = rep(src, nrow(df)), arm = rep(arm, nrow(df)), study = rep(study, nrow(df)), df)
    nrow(df)
  }
  n_t <- grp(ds$current$treatment, "current", "treatment", "CURRENT")
  n_c <- grp(ds$current$control, "current", "control", "CURRENT")
  n_h <- vapply(ds$historical %||% list(), function(h) grp(h, "historical", "control", as.character(h$study_id)), numeric(1))
  d <- do.call(rbind, rows); d$id <- sprintf("P%05d", seq_len(nrow(d)))
  dir <- tempfile("records"); dir.create(dir)
  utils::write.csv(d, file.path(dir, "records.csv"), row.names = FALSE)
  cols <- list(id = "id", source = "source", arm = "arm", study = "study")
  if (ep == "survival") {
    cols$time <- "time"; cols$event <- "event"
    ds$current$treatment$n <- n_t; ds$current$control$n <- n_c
    ds$current$treatment$events <- sum(unlist(ds$current$treatment$interval_events))
    ds$current$control$events <- sum(unlist(ds$current$control$interval_events))
    ds$historical <- lapply(seq_along(ds$historical), function(i) {
      h <- ds$historical[[i]]; h$format <- "participant_level"; h$n <- n_h[i]; h
    })
  } else cols$outcome <- "outcome"
  ds$participant_level <- list(path = "records.csv", format = "csv", columns = cols)
  attr(ds, "base_dir") <- dir
  ds
}
