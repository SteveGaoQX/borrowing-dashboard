# Deterministic dataset validation. Mirrors src/dynborrow/schemas (Python); the R side re-checks
# everything it relies on so that an engine can never run on malformed input.
validate_dataset <- function(d) {
  errors <- character(); warnings <- character()
  req <- c("schema_version", "dataset_id", "endpoint", "design", "current", "historical")
  miss <- setdiff(req, names(d))
  if (length(miss)) return(list(ok = FALSE, errors = paste("missing field(s):", paste(miss, collapse = ", ")), warnings = warnings))
  ep <- d$endpoint$type
  if (!(ep %in% c("binary", "continuous", "survival"))) errors <- c(errors, "endpoint.type must be 'binary', 'continuous' or 'survival'")
  if (!identical(as.numeric(d$design$arms), 2)) errors <- c(errors, "design.arms must be 2")
  # continuous arms: n >= 2 (integer), finite mean, finite sd > 0 (the sd is treated as the known sampling SD)
  chk_normal <- function(obj, label) {
    if (is.null(obj$n) || is.null(obj$mean) || is.null(obj$sd)) { errors <<- c(errors, sprintf("%s: n, mean and sd required", label)); return() }
    n <- as.numeric(obj$n); m <- as.numeric(obj$mean); s <- as.numeric(obj$sd)
    if (!is.finite(n) || n != round(n) || n < 2) errors <<- c(errors, sprintf("%s: n must be an integer >= 2", label))
    if (!is.finite(m)) errors <<- c(errors, sprintf("%s: mean must be a finite number", label))
    if (!is.finite(s) || s <= 0) errors <<- c(errors, sprintf("%s: sd must be a finite number > 0", label))
  }
  chk_count <- function(obj, label) {
    if (is.null(obj$n) || is.null(obj$x)) { errors <<- c(errors, sprintf("%s: n and x required", label)); return() }
    n <- obj$n; x <- obj$x
    if (n != round(n) || x != round(x)) errors <<- c(errors, sprintf("%s: n and x must be integers", label))
    if (n < 1) errors <<- c(errors, sprintf("%s: n must be >= 1", label))
    if (x < 0 || x > n) errors <<- c(errors, sprintf("%s: x must satisfy 0 <= x <= n (got x=%s, n=%s)", label, x, n))
  }
  # survival arms (docs/design/SURVIVAL_ENDPOINT.md): events and exposure per interval of endpoint.time_breaks; current
  # arms also n, total events and max_followup (the participant-level records they come from are checked in Python)
  b <- as.numeric(unlist(d$endpoint$time_breaks))
  K <- length(b) - 1L
  if (identical(ep, "survival") && (length(b) < 2 || any(!is.finite(b)) || b[1] != 0 || any(diff(b) <= 0)))
    errors <- c(errors, "endpoint.time_breaks must start at 0 and increase strictly (at least one interval)")
  chk_surv <- function(obj, label, current = FALSE) {
    r <- as.numeric(unlist(obj$interval_events)); E <- as.numeric(unlist(obj$interval_exposure))
    if (length(r) != K || length(E) != K) { errors <<- c(errors, sprintf("%s: interval_events and interval_exposure need one value per interval (%d)", label, K)); return() }
    if (any(!is.finite(r)) || any(r < 0) || any(r != round(r))) errors <<- c(errors, sprintf("%s: interval_events must be integers >= 0", label))
    if (any(!is.finite(E)) || any(E < 0)) errors <<- c(errors, sprintf("%s: interval_exposure must be finite and >= 0", label))
    else if (any(r > 0 & E == 0)) errors <<- c(errors, sprintf("%s: an interval with events needs exposure > 0", label))
    if (current) {
      n <- as.numeric(obj$n %||% NA); ev <- as.numeric(obj$events %||% NA); mf <- as.numeric(obj$max_followup %||% NA)
      if (!is.finite(n) || n != round(n) || n < 1) errors <<- c(errors, sprintf("%s: n must be an integer >= 1", label))
      if (!is.finite(ev) || ev != sum(r)) errors <<- c(errors, sprintf("%s: events must equal the sum of interval_events", label))
      else if (is.finite(n) && ev > n) errors <<- c(errors, sprintf("%s: more events than patients", label))
      if (!is.finite(mf) || mf <= 0) errors <<- c(errors, sprintf("%s: max_followup must be > 0", label))
    }
  }
  chk_arm <- if (identical(ep, "continuous")) chk_normal else if (identical(ep, "survival")) function(obj, label) chk_surv(obj, label, current = grepl("^current", label)) else chk_count
  chk_arm(d$current$treatment, "current.treatment")
  chk_arm(d$current$control, "current.control")
  h <- d$historical
  if (length(h)) {
    ids <- vapply(h, function(s) as.character(s$study_id %||% ""), character(1))
    if (any(ids == "")) errors <- c(errors, "every historical study needs a study_id")
    if (anyDuplicated(ids)) errors <- c(errors, "historical study_id values must be unique")
    for (i in seq_along(h)) {
      if (!identical(h[[i]]$arm, "control")) errors <- c(errors, sprintf("historical[%d]: only control-arm borrowing is supported", i))
      chk_arm(h[[i]], sprintf("historical[%d]", i))
      m <- h[[i]]$endpoint_definition_matches
      if (!is.null(m) && isFALSE(m)) errors <- c(errors, sprintf("historical[%d]: endpoint definition flagged as not matching", i))
      if (is.null(m)) warnings <- c(warnings, sprintf("historical[%d]: endpoint definition match not checked", i))
    }
  } else {
    warnings <- c(warnings, "no historical studies: only NO_BORROW is applicable")
  }
  if (is.null(d$participant_level)) {
    if (identical(ep, "survival")) errors <- c(errors, "a survival dataset needs participant-level records of the current trial (participant_level)")
    else warnings <- c(warnings, "no participant-level data: covariate-aware routes unavailable")
  }
  list(ok = length(errors) == 0, errors = errors, warnings = warnings)
}
