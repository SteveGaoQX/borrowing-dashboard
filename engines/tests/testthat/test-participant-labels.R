# Participant records whose ids and study labels look like numbers (studies 01, 02 and 03; ids 001, 002, ... next to 1
# and 01): read_participant_level() keeps the id, study, source and arm columns as text, so pl_issues() matches the study
# 02 to the dataset's study_id "02", the ids 1, 01 and 001 stay three patients, and PSCL, PS-SAM and ADJ_REG give exactly
# the results of the same records labelled with letters. Every other column is converted as read.csv converts it.
skip_if_not_installed("psrwe")
skip_if_not_installed("SAMprior")
skip_if_not_installed("MatchIt")

examples_dir <- normalizePath(file.path(root, "..", "examples", "datasets"))

# An example's records with the current trial as study 01, its external controls split into studies 02 and 03 (each with
# its own aggregate view) and ids 001, 002, ... except the second and third patients, 1 and 01; letters: S01 / P001 ...
# quote = FALSE writes the labels as the upload does (pandas quotes nothing here); TRUE as write.csv does ("02").
relabelled <- function(name, letters = FALSE, quote = FALSE) {
  p <- file.path(examples_dir, paste0(name, ".json")); ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p)
  df <- read_participant_level(ds)
  ext <- which(df$source == "historical")
  df$study <- "01"; df$study[ext] <- "03"; df$study[ext[seq_len(length(ext) %/% 2)]] <- "02"
  df$id <- sprintf("%03d", seq_len(nrow(df))); df$id[2:3] <- c("1", "01")
  if (letters) { df$study <- paste0("S", df$study); df$id <- paste0("P", df$id) }
  cont <- is_continuous(ds)
  summ <- function(m) { y <- df$outcome[m]; if (cont) list(n = length(y), mean = mean(y), sd = stats::sd(y)) else list(n = length(y), x = sum(y)) }
  h <- ds$historical[[1]]
  ds$historical <- lapply(unique(df$study[ext]), function(s) utils::modifyList(h, c(list(study_id = s), summ(df$source == "historical" & df$study == s))))
  dir <- tempfile("labels"); dir.create(dir)
  utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE, quote = quote)
  ds$participant_level$path <- "p.csv"; attr(ds, "base_dir") <- dir
  ds
}
label_env <- function(method_id, params, cont) {
  q <- if (cont) "mean_difference" else "risk_difference"
  list(config = list(config_id = tolower(method_id), method_id = method_id, role = "primary", label = method_id, params = params),
       estimand = if (cont) cont_estimand() else example_estimand(), execution = example_execution(seed = 7),
       decision_rules = list(list(name = "sup", quantity = q, direction = "greater", threshold = 0, probability = 0.975)),
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")
}
binary_and_continuous <- c("synthetic_pscl_imbalanced_v1", "synthetic_pscl_continuous_imbalanced_v1")

test_that("ids and study labels that look like numbers are read as text, every other column as read.csv reads it", {
  for (name in binary_and_continuous) for (q in c(FALSE, TRUE)) {
    ds <- relabelled(name, quote = q); df <- read_participant_level(ds)
    info <- paste(name, "quote =", q)
    expect_identical(df$id[1:4], c("001", "1", "01", "004"), info = info)
    expect_identical(sort(unique(df$study)), c("01", "02", "03"), info = info)
    expect_identical(pl_issues(ds, df), character(), info = info)
    # read.csv alone guesses the types: the study 02 becomes 2 and the ids 1, 01 and 001 one number
    guessed <- utils::read.csv(participant_level_file(ds), stringsAsFactors = FALSE, check.names = FALSE)
    expect_true(is.numeric(guessed$study) && is.numeric(guessed$id) && anyDuplicated(guessed$id) > 0, info = info)
    other <- setdiff(names(df), c("id", "study"))
    expect_identical(df[other], guessed[other], info = info)
  }
})

test_that("simulation replicates (exec/simulate_participant_level.R, exec/simulate_pscl.R) keep their labels as text too", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("rep,id,study,source,arm,outcome,x1", "1,001,1,current,treatment,1,0.5", "1,1,1,current,control,0,NA",
               "1,01,2,historical,control,1,"), f)
  r <- read_records_csv(f)                                    # the default label columns: id, study, source, arm
  expect_identical(r$id, c("001", "1", "01")); expect_identical(r$study, c("1", "1", "2"))
  expect_identical(r$rep, c(1L, 1L, 1L)); expect_identical(r$x1, c(0.5, NA, NA))
  other <- c("rep", "source", "arm", "outcome", "x1")
  expect_identical(r[other], utils::read.csv(f, stringsAsFactors = FALSE)[other])
})

test_that("a label NA stays NA, while NA, empty and non-numeric covariates are still refused as before", {
  ds <- relabelled("synthetic_pscl_imbalanced_v1"); f <- participant_level_file(ds); df <- read_participant_level(ds)
  named_na <- ds; named_na$historical[[1]]$study_id <- "NA"
  utils::write.csv(transform(df, study = ifelse(study == "02", "NA", study)), f, row.names = FALSE)
  expect_identical(pl_issues(named_na, read_participant_level(named_na)), character())
  for (case in list(list(NA, "NA", "covariate 'x2' has 1 missing value(s)"), list(NA, "", "covariate 'x2' has 1 missing value(s)"),
                    list("high", "NA", "covariate 'x2' must be numeric"))) {
    bad <- df; bad$x2[5] <- case[[1]]
    utils::write.csv(bad, f, row.names = FALSE, na = case[[2]])
    expect_true(any(grepl(case[[3]], pl_issues(ds, read_participant_level(ds)), fixed = TRUE)), info = case[[3]])
  }
})

test_that("PSCL, PS-SAM and ADJ_REG give the same results with numeric-looking labels as with letter labels", {
  for (name in binary_and_continuous) {
    cont <- grepl("continuous", name)
    envs <- list(PSCL = label_env("PSCL", list(total_borrow = 40, n_strata = 5, allocation = "distance", stderr_method = "jk"), cont),
                 PS_SAM = label_env("PS_SAM", list(delta = if (cont) 1.5 else 0.15), cont),   # delta required on both (PS_SAM 1.2)
                 ADJ_REG = label_env("ADJ_REG", list(external_weight = 0.5, ps_weight = "odds"), cont))
    numbers <- relabelled(name); letters <- relabelled(name, letters = TRUE)
    for (m in names(envs)) {
      a <- run_configuration(envs[[m]], numbers); b <- run_configuration(envs[[m]], letters)
      info <- paste(name, m)
      expect_equal(a$status, "ok", info = paste(info, a$error))
      expect_equal(b$status, "ok", info = paste(info, b$error))
      expect_identical(a$estimates, b$estimates, info = info)
      expect_identical(a$decision_probabilities, b$decision_probabilities, info = info)
      expect_identical(a$borrowing$weight, b$borrowing$weight, info = info)
    }
  }
})
