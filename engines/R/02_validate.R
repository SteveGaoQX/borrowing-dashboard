# Deterministic dataset validation. Mirrors src/dynborrow/schemas (Python); the R side re-checks
# everything it relies on so that an engine can never run on malformed input.
validate_dataset <- function(d) {
  errors <- character(); warnings <- character()
  req <- c("schema_version", "dataset_id", "endpoint", "design", "current", "historical")
  miss <- setdiff(req, names(d))
  if (length(miss)) return(list(ok = FALSE, errors = paste("missing field(s):", paste(miss, collapse = ", ")), warnings = warnings))
  if (!identical(d$endpoint$type, "binary")) errors <- c(errors, "endpoint.type must be 'binary'")
  if (!identical(as.numeric(d$design$arms), 2)) errors <- c(errors, "design.arms must be 2")
  chk_count <- function(obj, label) {
    if (is.null(obj$n) || is.null(obj$x)) { errors <<- c(errors, sprintf("%s: n and x required", label)); return() }
    n <- obj$n; x <- obj$x
    if (n != round(n) || x != round(x)) errors <<- c(errors, sprintf("%s: n and x must be integers", label))
    if (n < 1) errors <<- c(errors, sprintf("%s: n must be >= 1", label))
    if (x < 0 || x > n) errors <<- c(errors, sprintf("%s: x must satisfy 0 <= x <= n (got x=%s, n=%s)", label, x, n))
  }
  chk_count(d$current$treatment, "current.treatment")
  chk_count(d$current$control, "current.control")
  h <- d$historical
  if (length(h)) {
    ids <- vapply(h, function(s) as.character(s$study_id %||% ""), character(1))
    if (any(ids == "")) errors <- c(errors, "every historical study needs a study_id")
    if (anyDuplicated(ids)) errors <- c(errors, "historical study_id values must be unique")
    for (i in seq_along(h)) {
      if (!identical(h[[i]]$arm, "control")) errors <- c(errors, sprintf("historical[%d]: only control-arm borrowing is supported", i))
      chk_count(h[[i]], sprintf("historical[%d]", i))
      m <- h[[i]]$endpoint_definition_matches
      if (!is.null(m) && isFALSE(m)) errors <- c(errors, sprintf("historical[%d]: endpoint definition flagged as not matching", i))
      if (is.null(m)) warnings <- c(warnings, sprintf("historical[%d]: endpoint definition match not checked", i))
    }
  } else {
    warnings <- c(warnings, "no historical studies: only NO_BORROW is applicable")
  }
  if (is.null(d$participant_level)) warnings <- c(warnings, "no participant-level data: covariate-aware routes unavailable")
  list(ok = length(errors) == 0, errors = errors, warnings = warnings)
}
