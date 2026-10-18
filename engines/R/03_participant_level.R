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

read_participant_level <- function(dataset) {
  pl <- dataset$participant_level
  if (is.null(pl)) stop("this route requires participant-level records (dataset.participant_level)")
  f <- participant_level_file(dataset)
  if (!file.exists(f)) stop(sprintf("participant_level: file not found: %s", f))
  utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

pl_issues <- function(dataset, df) {
  cols <- dataset$participant_level$columns
  covs <- unlist(cols$covariates)
  need <- c(cols$id, cols$source, cols$arm, cols$outcome, covs, cols$study)
  miss <- setdiff(need, names(df))
  if (length(miss)) return(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")))
  err <- character()
  src <- df[[cols$source]]; arm <- df[[cols$arm]]; y <- df[[cols$outcome]]
  if (anyDuplicated(df[[cols$id]])) err <- c(err, "participant_level: duplicated participant ids")
  if (!all(src %in% c("current", "historical"))) err <- c(err, "participant_level: source must be 'current' or 'historical'")
  if (!all(arm %in% c("treatment", "control"))) err <- c(err, "participant_level: arm must be 'treatment' or 'control'")
  if (anyNA(y) || !all(y %in% c(0, 1))) err <- c(err, "participant_level: outcome must be 0/1 with no missing values")
  for (v in covs) {
    if (anyNA(df[[v]])) err <- c(err, sprintf("participant_level: covariate '%s' has %d missing value(s)", v, sum(is.na(df[[v]]))))
    else if (!is.numeric(df[[v]])) err <- c(err, sprintf("participant_level: covariate '%s' must be numeric (code categories as 0/1 indicators)", v))
  }
  if (any(src == "historical" & arm != "control")) err <- c(err, "participant_level: historical rows must be control arm (only control borrowing is supported)")
  if (length(err)) return(err)
  agree <- function(mask, agg, label) {
    n <- sum(mask); x <- sum(y[mask])
    if (n != agg$n || x != agg$x) err <<- c(err, sprintf("participant_level: %s has n=%d, x=%d but the aggregate view says n=%d, x=%d", label, n, x, agg$n, agg$x))
  }
  agree(src == "current" & arm == "treatment", dataset$current$treatment, "current treatment")
  agree(src == "current" & arm == "control", dataset$current$control, "current control")
  hc <- hist_counts(dataset)
  if (!is.null(cols$study)) {
    st <- as.character(df[[cols$study]])
    extra <- setdiff(unique(st[src == "historical"]), hc$id)
    if (length(extra)) err <- c(err, sprintf("participant_level: historical study id(s) not in the aggregate view: %s", paste(sort(extra), collapse = ", ")))
    for (i in seq_len(hc$H)) agree(src == "historical" & st == hc$id[i], list(n = hc$n[i], x = hc$x[i]), sprintf("historical study %s", hc$id[i]))
  } else {
    agree(src == "historical", list(n = sum(hc$n), x = sum(hc$x)), "historical (all studies)")
  }
  err
}

# Analysis frame with fixed internal names: grp (1 = current trial), arm (control/treatment), y (0/1) and
# covariates cov_1..cov_k (so any user column name is safe inside a model formula); `labels` maps them back.
pl_analysis_frame <- function(dataset, df) {
  cols <- dataset$participant_level$columns
  labels <- unlist(cols$covariates)
  out <- data.frame(grp = as.integer(df[[cols$source]] == "current"), arm = df[[cols$arm]], y = as.integer(df[[cols$outcome]]))
  covs <- paste0("cov_", seq_along(labels))
  for (i in seq_along(labels)) out[[covs[i]]] <- as.numeric(df[[labels[i]]])
  list(frame = out, covariates = covs, labels = setNames(labels, covs))
}
