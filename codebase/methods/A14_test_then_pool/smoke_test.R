source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A14 test-then-pool — smoke test of the in-house engine engines/R/18_engine_test_then_pool.R (package borrowengines,
# sourced the way engines/tests/testthat/helper-load.R does, without installing the package), plus a probe of the
# second candidate, ElasticIntegrative::elasticHTE, on the same data.
# Data: historical controls 20/80, current control 13/30, treatment 18/30.
row <- "A14"; chosen <- "borrowengines::engine_test_then_pool (in-house)"; pkg <- "borrowengines"
res <- tryCatch({
  eng_root <- file.path(SMOKE_ROOT, "engines")
  Sys.setenv(BORROWENGINES_ROOT = eng_root)
  for (f in sort(list.files(file.path(eng_root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
  eng_version <- engine_version()
  set.seed(20261019)  # nothing below draws random numbers except the ElasticIntegrative probe
  mk <- function(xh, nh, xc, nc, xt = 18, nt = 30)
    list(schema_version = "0.1", dataset_id = "smoke_A14", endpoint = list(type = "binary", name = "response"),
         design = list(arms = 2, randomized = TRUE),
         current = list(treatment = list(n = nt, x = xt), control = list(n = nc, x = xc)),
         historical = list(list(study_id = "H1", arm = "control", n = nh, x = xh)),
         provenance = list(source = "synthetic", created_at = "2026-10-19"))
  est <- list(quantities = list("p_control", "p_treatment", "risk_difference"),
              treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1))
  ex <- list(seed = 20261019, n_draws = 20000, credible_level = 0.95)
  d <- mk(20, 80, 13, 30)
  r_chi <- engine_test_then_pool(d, list(alpha_test = 0.05, test = "chisq"), est, ex)
  r_fis <- engine_test_then_pool(d, list(alpha_test = 0.05, test = "fisher"), est, ex)
  r_a10 <- engine_test_then_pool(d, list(alpha_test = 0.10, test = "chisq"), est, ex)
  cd <- r_chi$borrowing$conflict_diagnostics
  # closed-form checks: p-value equals prop.test; pooled / separate estimate equals the ML proportion
  p_ref <- suppressWarnings(prop.test(c(20, 13), c(80, 30), correct = FALSE)$p.value)
  pc_expect <- if (p_ref > 0.05) (13 + 20) / (30 + 80) else 13 / 30
  stopifnot(abs(cd$p_value - p_ref) < 1e-12, abs(r_chi$estimates$p_control$estimate - pc_expect) < 1e-12)
  # Viele et al. (2014) Section 2.3 anchor: historical 65/100, current control n = 200, equality test of size 0.10 pools
  # for 109..149 current responses. Region produced by the engine with each test:
  region <- function(test) {
    pooled <- vapply(0:200, function(x) engine_test_then_pool(mk(65, 100, x, 200, xt = 100, nt = 200),
                                                              list(alpha_test = 0.10, test = test), est, ex)$borrowing$conflict_diagnostics$pooled, logical(1))
    range((0:200)[pooled])
  }
  reg_chi <- region("chisq"); reg_fis <- region("fisher")
  # second candidate: ElasticIntegrative (test-based elastic integration of an RCT and an RWE study, for the HTE psi).
  # Historical controls have no treated patients, so the RWE study is control-only; record what the package does with that.
  ei <- tryCatch({
    suppressPackageStartupMessages(library(ElasticIntegrative))
    rct <- data.frame(Y = c(rep(1, 13), rep(0, 17), rep(1, 18), rep(0, 12)), A = c(rep(0, 30), rep(1, 30)))
    rwe <- data.frame(Y = c(rep(1, 20), rep(0, 60)), A = 0)
    msgs <- character()
    fit <- withCallingHandlers(
      elasticHTE(data.rct = dataInput(rct, outcome.model = Y ~ A, ps.model = A ~ 1),
                 data.rwe = dataInput(rwe, outcome.model = Y ~ A, ps.model = A ~ 1),
                 outcome.type = "bin", n.pert = 20L, n.gamma = 50L, n.boot = 20L),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
      warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
    list(ran = TRUE, psi = setNames(as.list(as.numeric(fit$psi)), rownames(fit$psi)), Tstat = as.numeric(fit$Tstat),
         n_messages = length(msgs), distinct_messages = unique(trimws(msgs)),
         version = as.character(packageVersion("ElasticIntegrative")),
         verdict = "API does not fit test-then-pool with external controls: data.rwe must contain both arms (here A = 0 only, so the RWE propensity is set to 1 and the RWE treated-arm outcome model to 0), and the target is the HTE coefficient psi of a semiparametric model, not a pooled control rate or a risk difference")
  }, error = function(e) list(ran = FALSE, error = conditionMessage(e)))
  list(status = "ok",
       summary = sprintf("engine_test_then_pool: chi-square p = %.4f -> %s, p_c = %.4f, RD = %.4f (Newcombe %.3f to %.3f); Viele 65/100 region at size 0.10: chisq %d-%d, fisher %d-%d (paper 109-149)",
                         cd$p_value, if (cd$pooled) "pooled" else "not pooled", r_chi$estimates$p_control$estimate,
                         r_chi$estimates$risk_difference$estimate, r_chi$estimates$risk_difference$interval$lower,
                         r_chi$estimates$risk_difference$interval$upper, reg_chi[1], reg_chi[2], reg_fis[1], reg_fis[2]),
       numbers = list(borrowengines_version = eng_version,
                      chisq_p_value = cd$p_value, chisq_p_value_prop_test = p_ref, chisq_statistic = cd$statistic, pooled_chisq_alpha05 = cd$pooled,
                      fisher_p_value = r_fis$borrowing$conflict_diagnostics$p_value, pooled_fisher_alpha05 = r_fis$borrowing$conflict_diagnostics$pooled,
                      pooled_chisq_alpha10 = r_a10$borrowing$conflict_diagnostics$pooled,
                      historical_rate = cd$historical_rate, current_control_rate = cd$current_control_rate,
                      p_control = r_chi$estimates$p_control$estimate,
                      p_control_wilson = c(r_chi$estimates$p_control$interval$lower, r_chi$estimates$p_control$interval$upper),
                      p_treatment = r_chi$estimates$p_treatment$estimate,
                      risk_difference = r_chi$estimates$risk_difference$estimate,
                      risk_difference_newcombe = c(r_chi$estimates$risk_difference$interval$lower, r_chi$estimates$risk_difference$interval$upper),
                      historical_n_pooled = r_chi$borrowing$prior_ess[[1]]$value,
                      viele2014_region_size010_chisq = reg_chi, viele2014_region_size010_fisher = reg_fis,
                      viele2014_region_paper = c(109, 149),
                      elastic_integrative_probe = ei,
                      settings = "alpha_test 0.05 (also 0.10), test chisq (no continuity correction) and fisher; Wilson / Newcombe 95% intervals; seed 20261019"))
}, error = function(e) list(status = "failed", summary = "test-then-pool smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
