# Continuous-endpoint helpers shared by the test-continuous*.R files (moved out of test-continuous.R in stage 3).
# `root` (helper-load.R) is read when a helper is called, so the order in which helper files are sourced does not matter.

example_json <- function(name) {
  p <- file.path(normalizePath(file.path(root, "..", "examples", "datasets")), paste0(name, ".json"))
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}

cont_dataset <- function(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 4),
                                     list(study_id = "H2", arm = "control", n = 80, mean = 11, sd = 5)),
                         trt = list(n = 60, mean = 12.5, sd = 4.5), ctl = list(n = 30, mean = 10.4, sd = 4.2)) {
  list(schema_version = "0.1", dataset_id = "test_continuous", endpoint = list(type = "continuous", name = "score", direction = "higher_is_better"),
       design = list(arms = 2, randomized = TRUE), current = list(treatment = trt, control = ctl), historical = hist,
       provenance = list(source = "synthetic", created_at = "2026-10-26"))
}
cont_estimand <- function(t_mean = 0, t_sd = 1000, c_mean = 0, c_sd = 1000)
  list(quantities = list("mean_control", "mean_treatment", "mean_difference"),
       treatment_prior = list(dist = "normal", mean = t_mean, sd = t_sd), control_vague_prior = list(dist = "normal", mean = c_mean, sd = c_sd))
cont_env <- function(method_id, params = list(), rules = list(), estimand = cont_estimand(), seed = 11, n_draws = 40000)
  list(config = list(config_id = tolower(method_id), method_id = method_id, role = "primary", label = method_id, params = closed_form_anchor(method_id, params)),
       estimand = estimand, execution = list(seed = seed, n_draws = n_draws, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")
mix_matrix <- function(cpm) rbind(vapply(cpm, `[[`, 0, "weight"), vapply(cpm, `[[`, 0, "mean"), vapply(cpm, `[[`, 0, "sd"))
mc_tol <- function(p, n) 4 * sqrt(max(p * (1 - p), 1e-4) / n)

# Crohn data and the RBesT normal-endpoint article's settings (vignettes/articles/introduction_normal.Rmd)
CROHN_SIGMA <- 88
crohn_estimand <- function() cont_estimand(t_mean = -50, t_sd = CROHN_SIGMA, c_mean = 0, c_sd = 100 * CROHN_SIGMA)
crohn_rules <- list(list(name = "active_better", quantity = "mean_difference", direction = "less", threshold = 0),
                    list(name = "active_better_by_50", quantity = "mean_difference", direction = "less", threshold = -50))
