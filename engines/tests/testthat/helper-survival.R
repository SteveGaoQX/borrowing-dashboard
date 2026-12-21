# Survival-endpoint helpers shared by test-survival*.R (docs/design/SURVIVAL_ENDPOINT.md).

surv_estimand <- function(t_star = NULL, log_hr = TRUE, shape = 0.001, rate = 0.001) {
  q <- list("rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment")
  e <- list(quantities = if (log_hr) c(q, list("log_hr")) else q,
            treatment_prior = list(dist = "gamma", shape = shape, rate = rate), control_vague_prior = list(dist = "gamma", shape = shape, rate = rate),
            log_hr_prior = list(dist = "normal", mean = 0, sd = 10))
  if (!is.null(t_star)) e$t_star <- t_star
  e
}
surv_env <- function(method_id, params = list(), rules = list(), estimand = surv_estimand(), seed = 11, n_draws = 40000)
  list(config = list(config_id = tolower(method_id), method_id = method_id, role = "primary", label = method_id, params = closed_form_anchor(method_id, params)),
       estimand = estimand, execution = list(seed = seed, n_draws = n_draws, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")

# A survival dataset from per-interval summaries (the R engines read only these; the records file is checked in Python).
surv_arm <- function(r, E, n = max(sum(r), 1) + 20, max_followup = NULL, breaks)
  list(n = n, events = sum(r), max_followup = max_followup %||% tail(breaks, 1), interval_events = as.list(r), interval_exposure = as.list(E))
surv_dataset <- function(breaks = c(0, 3, 6, 12), ctl = list(r = c(8, 6, 5), E = c(150, 130, 200)), trt = list(r = c(6, 4, 3), E = c(160, 150, 240)),
                         hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520)), list(r = c(15, 12, 9), E = c(300, 260, 380))),
                         max_followup = c(treatment = NA, control = NA)) {
  mf <- function(a) if (is.na(max_followup[[a]])) NULL else max_followup[[a]]
  list(schema_version = "0.1", dataset_id = "test_survival",
       endpoint = list(type = "survival", name = "OS", direction = "higher_is_better", time_unit = "months", time_breaks = as.list(breaks)),
       design = list(arms = 2, randomized = TRUE),
       current = list(treatment = surv_arm(trt$r, trt$E, max_followup = mf("treatment"), breaks = breaks),
                      control = surv_arm(ctl$r, ctl$E, max_followup = mf("control"), breaks = breaks)),
       historical = lapply(seq_along(hist), function(i) list(study_id = sprintf("H%d", i), arm = "control", format = "interval_summary",
                                                             interval_events = as.list(hist[[i]]$r), interval_exposure = as.list(hist[[i]]$E),
                                                             endpoint_definition_matches = TRUE)),
       participant_level = list(path = "unused.csv", columns = list(id = "id", source = "source", arm = "arm", time = "time", event = "event")),
       provenance = list(source = "synthetic", created_at = "2026-10-27"))
}

# Exact posterior mean of S(t) and RMST(t) when the hazards are independent Gamma(shape_k, rate_k):
# E[exp(-lambda d)] = (rate / (rate + d))^shape, and E[RMST(t)] = int_0^t E[S(u)] du.
gamma_mean_survival <- function(t, shape, rate, b) prod((rate / (rate + interval_overlap(t, b)))^shape)
gamma_mean_rmst <- function(t, shape, rate, b)
  stats::integrate(Vectorize(function(u) gamma_mean_survival(u, shape, rate, b)), 0, t, rel.tol = 1e-10)$value

fiocco_fixture <- function() read_json_file(file.path(testthat::test_path("fixtures"), "fiocco_rn2020.json"))

# The Fiocco target (study 10) as the current control of a dataset; the treatment arm repeats it (unused by these checks).
fiocco_dataset <- function(fx = fiocco_fixture()) {
  b <- as.numeric(unlist(fx$time_breaks))
  ev <- lapply(fx$events, function(x) as.numeric(unlist(x))); ex <- lapply(fx$exposure, function(x) as.numeric(unlist(x)))
  tgt <- fx$target_study
  # RN2020's Fiocco analysis has no treatment arm: an arm without exposure leaves SURV_EXNEX's proportional-hazards fit
  # equal to the paper's control-only EXNEX (the treatment likelihood is constant); its treatment estimates mean nothing
  ds <- surv_dataset(breaks = b, ctl = list(r = ev[[tgt]], E = ex[[tgt]]), trt = list(r = 0 * ev[[tgt]], E = 0 * ex[[tgt]]),
                     hist = lapply(setdiff(seq_along(ev), tgt), function(j) list(r = ev[[j]], E = ex[[j]])))
  ds$endpoint$time_unit <- "years"
  ds
}
