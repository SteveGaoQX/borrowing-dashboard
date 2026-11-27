# Shared by B4 runs/1, 2, 3, 6: load the platform's engine files and the example datasets, plus an independent
# recomputation of SAMprior's PS_prior (Weighting). Run each run.R from its own folder: cd runs/<k> && Rscript run.R
repo <- normalizePath(file.path("..", "..", "..", "..", ".."))
Sys.setenv(BORROWENGINES_ROOT = file.path(repo, "engines"))
for (f in sort(list.files(file.path(repo, "engines", "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
suppressPackageStartupMessages({ library(SAMprior); library(RBesT); library(MatchIt); library(jsonlite) })
examples_dir <- file.path(repo, "examples", "datasets")
fixtures_dir <- file.path(repo, "engines", "tests", "testthat", "fixtures")

load_ds <- function(name, dir = examples_dir) { p <- file.path(dir, paste0(name, ".json")); ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds }
binary_estimand <- function() list(quantities = list("p_control", "p_treatment", "risk_difference"),
                                   treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1))
normal_estimand <- function(mean = 0, sd = 1000) list(quantities = list("mean_control", "mean_treatment", "mean_difference"),
  treatment_prior = list(dist = "normal", mean = mean, sd = sd), control_vague_prior = list(dist = "normal", mean = mean, sd = sd))
env <- function(params = list(), estimand = binary_estimand(), rules = list(), seed = 7, n_draws = 20000, method_id = "PS_SAM")
  list(config = list(config_id = tolower(method_id), method_id = method_id, role = "primary", label = method_id, params = params),
       estimand = estimand, execution = list(seed = seed, n_draws = n_draws, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:runs", config_hash = "sha256:runs", method_version = "1.1")
beta_matrix <- function(cpm) rbind(vapply(cpm, `[[`, 0, "weight"), vapply(cpm, `[[`, 0, "a"), vapply(cpm, `[[`, 0, "b"))
normal_matrix <- function(cpm) rbind(vapply(cpm, `[[`, 0, "weight"), vapply(cpm, `[[`, 0, "mean"), vapply(cpm, `[[`, 0, "sd"))

# Independent recomputation of PS_prior (Weighting) from the control rows: base-R glm on a covariate matrix (no MatchIt,
# no formula text), trimming, odds weights e / (1 - e), Kish n* = (sum w)^2 / sum w^2, weights rescaled to sum to n*.
recompute_ps_prior <- function(ds, trim = c(0.1, 0.9)) {
  df <- read_participant_level(ds); cols <- ds$participant_level$columns
  ctl <- df[df[[cols$arm]] == "control", ]
  G <- as.integer(ctl[[cols$source]] == "current"); y <- ctl[[cols$outcome]]
  X <- as.matrix(ctl[unlist(cols$covariates)])
  e <- unname(stats::glm(G ~ X, family = stats::binomial())$fitted.values)
  keep <- G == 0 & e >= trim[1] & e <= trim[2]
  w <- e[keep] / (1 - e[keep]); nstar <- sum(w)^2 / sum(w^2); wc <- w / sum(w) * nstar; yk <- y[keep]
  m <- sum(wc * yk) / sum(wc); v <- sum(wc * (yk - m)^2) / (nstar - 1)
  list(n_external = sum(G == 0), n_retained = sum(keep), nstar = nstar, beta = c(sum(wc * yk), nstar - sum(wc * yk)),
       normal = c(m, sqrt(v / nstar)), sigma = sqrt(v), yc = y[G == 1], ctl = ctl, G = G)
}
modified_dataset <- function(ds, edit_records = identity, edit_dataset = function(d, df) d) {
  df <- edit_records(read_participant_level(ds)); dir <- tempfile("pssam"); dir.create(dir)
  utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"; ds <- edit_dataset(ds, df); attr(ds, "base_dir") <- dir; ds
}
# a list of comparisons: cmp(name, ours, reference, tolerance); the run passes when every |ours - reference| <= tolerance
.cmps <- list()
cmp <- function(name, ours, ref, tol) {
  d <- max(abs(as.numeric(unlist(ours)) - as.numeric(unlist(ref))))
  .cmps[[length(.cmps) + 1]] <<- list(check = name, ours = unname(as.numeric(unlist(ours))), reference = unname(as.numeric(unlist(ref))),
                                     max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol)
  invisible(d)
}
flag <- function(name, ok) { .cmps[[length(.cmps) + 1]] <<- list(check = name, pass = isTRUE(ok)); invisible(ok) }
versions <- function() list(R = R.version.string, SAMprior = as.character(packageVersion("SAMprior")), RBesT = as.character(packageVersion("RBesT")),
                            MatchIt = as.character(packageVersion("MatchIt")))
finish <- function(extra = list()) {
  ok <- all(vapply(.cmps, `[[`, TRUE, "pass"))
  worst <- max(c(0, unlist(lapply(.cmps, function(c) c$max_abs_diff))))
  write_json(c(list(versions = versions(), n_checks = length(.cmps), n_pass = sum(vapply(.cmps, `[[`, TRUE, "pass")), pass = ok), extra,
               list(checks = .cmps)), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(sprintf("%d checks, %d passed; largest difference %.2e -> %s\n", length(.cmps), sum(vapply(.cmps, `[[`, TRUE, "pass")), worst, if (ok) "PASS" else "FAIL"))
  for (c in .cmps) if (!c$pass) cat("  FAIL:", c$check, "\n")
  if (!ok) quit(status = 1)
}
