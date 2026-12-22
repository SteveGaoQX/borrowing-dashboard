# Participant-level records for covariate-aware routes. Mirrors participant_level_issues() in
# src/dynborrow/schemas (Python); the engine re-checks so it can never run on records that disagree
# with the aggregate view of the same dataset.

# A relative path is resolved against the directory of the dataset.json (attribute set by exec/run.R).
participant_level_file <- function(dataset) {
  p <- dataset$participant_level$path
  base <- attr(dataset, "base_dir")
  if (!is.null(base) && !grepl("^(/|[A-Za-z]:)", p)) p <- file.path(base, p)
  p
}

# A CSV of participant records with the label columns read as text and never converted: a study "02" stays "02" and
# matches the dataset's study_id "02", ids "1" and "01" stay two patients, "NA" stays "NA". Every other column is
# converted as read.csv converts it (a column of numbers becomes numeric, with NA and empty entries missing; a column with
# words stays text), so pl_issues() tells a missing covariate from a non-numeric one. Also used for the simulation
# replicates of exec/simulate_participant_level.R and exec/simulate_pscl.R.
read_records_csv <- function(f, labels = c("id", "study", "source", "arm")) {
  df <- utils::read.csv(f, colClasses = "character", na.strings = character(0), check.names = FALSE)
  for (j in which(!names(df) %in% labels)) df[[j]] <- utils::type.convert(df[[j]], as.is = TRUE, na.strings = "NA")
  df
}

# The dataset's records, with its id, study, source and arm columns as text. Mirrors read_participant_level() in
# src/dynborrow/schemas (Python).
read_participant_level <- function(dataset) {
  pl <- dataset$participant_level
  if (is.null(pl)) stop("this route requires participant-level records (dataset.participant_level)")
  f <- participant_level_file(dataset)
  if (!file.exists(f)) stop(sprintf("participant_level: file not found: %s", f))
  read_records_csv(f, unlist(pl$columns[intersect(c("id", "study", "source", "arm"), names(pl$columns))]))
}

pl_issues <- function(dataset, df) {
  cols <- dataset$participant_level$columns
  covs <- unlist(cols$covariates)
  need <- c(cols$id, cols$source, cols$arm, cols$outcome, covs, cols$study)
  miss <- setdiff(need, names(df))
  if (length(miss)) return(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")))
  err <- character()
  clash <- intersect(covs, c(cols$id, cols$source, cols$arm, cols$outcome, cols$study))
  if (length(clash))   # the outcome (or a label) as a predictor would fit the outcome on itself
    err <- c(err, sprintf("participant_level: covariate %s is also a record column (outcome, arm, source, study or id); list only baseline covariates", paste(clash, collapse = ", ")))
  src <- df[[cols$source]]; arm <- df[[cols$arm]]; y <- df[[cols$outcome]]
  if (anyDuplicated(df[[cols$id]])) err <- c(err, "participant_level: duplicated participant ids")
  if (!all(src %in% c("current", "historical"))) err <- c(err, "participant_level: source must be 'current' or 'historical'")
  if (!all(arm %in% c("treatment", "control"))) err <- c(err, "participant_level: arm must be 'treatment' or 'control'")
  cont <- is_continuous(dataset)
  if (!cont && (anyNA(y) || !all(y %in% c(0, 1)))) err <- c(err, "participant_level: outcome must be 0/1 with no missing values")
  if (cont && (anyNA(y) || !is.numeric(y))) err <- c(err, "participant_level: outcome must be numeric with no missing values (continuous endpoint)")
  for (v in covs) {
    if (anyNA(df[[v]])) err <- c(err, sprintf("participant_level: covariate '%s' has %d missing value(s)", v, sum(is.na(df[[v]]))))
    else if (!is.numeric(df[[v]])) err <- c(err, sprintf("participant_level: covariate '%s' must be numeric (code categories as 0/1 indicators)", v))
  }
  if (any(src == "historical" & arm != "control")) err <- c(err, "participant_level: historical rows must be control arm (only control borrowing is supported)")
  if (length(err)) return(err)
  # binary: counts must match exactly; continuous: n exactly, mean and sd (n - 1 denominator) to 1e-6 relative
  agree <- function(mask, agg, label) {
    n <- sum(mask)
    if (!cont) {
      x <- sum(y[mask])
      if (n != agg$n || x != agg$x) err <<- c(err, sprintf("participant_level: %s has n=%d, x=%d but the aggregate view says n=%d, x=%d", label, n, x, agg$n, agg$x))
      return(invisible())
    }
    m <- if (n > 0) mean(y[mask]) else NA_real_; s <- if (n > 1) stats::sd(y[mask]) else NA_real_
    close <- function(a, b) is.finite(a) && abs(a - b) <= 1e-6 * max(1, abs(b))
    if (n != agg$n || !close(m, as.numeric(agg$mean)) || !close(s, as.numeric(agg$sd)))
      err <<- c(err, sprintf("participant_level: %s has n=%d, mean=%.6g, sd=%.6g but the aggregate view says n=%d, mean=%s, sd=%s",
                             label, n, m, s, as.integer(agg$n), format(agg$mean), format(agg$sd)))
  }
  agree(src == "current" & arm == "treatment", dataset$current$treatment, "current treatment")
  agree(src == "current" & arm == "control", dataset$current$control, "current control")
  hist <- dataset$historical %||% list()
  ids <- vapply(hist, function(h) as.character(h$study_id), character(1))
  if (!is.null(cols$study)) {
    st <- as.character(df[[cols$study]])
    extra <- setdiff(unique(st[src == "historical"]), ids)
    if (length(extra)) err <- c(err, sprintf("participant_level: historical study id(s) not in the aggregate view: %s", paste(sort(extra), collapse = ", ")))
    for (i in seq_along(hist)) agree(src == "historical" & st == ids[i], hist[[i]], sprintf("historical study %s", ids[i]))
  } else if (!cont) {
    hc <- hist_counts(dataset)
    agree(src == "historical", list(n = sum(hc$n), x = sum(hc$x)), "historical (all studies)")
  } else if (length(hist) == 1) {
    agree(src == "historical", hist[[1]], sprintf("historical study %s", ids[1]))
  } else {
    err <- c(err, "participant_level: with a continuous endpoint and several historical studies the records need a study column")
  }
  err
}

# Analysis frame with fixed internal names: grp (1 = current trial), arm (control/treatment), y (0/1, or numeric for a
# continuous endpoint) and
# covariates cov_1..cov_k (so any user column name is safe inside a model formula); `labels` maps them back.
pl_analysis_frame <- function(dataset, df) {
  cols <- dataset$participant_level$columns
  labels <- as.character(unlist(cols$covariates))   # character(0) for records without covariates
  y <- if (is_continuous(dataset)) as.numeric(df[[cols$outcome]]) else as.integer(df[[cols$outcome]])
  out <- data.frame(grp = as.integer(df[[cols$source]] == "current"), arm = df[[cols$arm]], y = y)
  covs <- sprintf("cov_%d", seq_along(labels))
  for (i in seq_along(labels)) out[[covs[i]]] <- as.numeric(df[[labels[i]]])
  list(frame = out, covariates = covs, labels = setNames(labels, covs))
}
