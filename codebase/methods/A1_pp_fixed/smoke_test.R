source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A1 — power prior with fixed a0, binary endpoint, one historical study.
# Chosen code: the platform's in-house closed-form engine engines/R/10_engine_pp_fixed.R (engine_pp_fixed_analytic).
# Cross-checks run here: BayesPPD::two.grp.fixed.a0 (through engines/R/12_engine_bayesppd.R) and
# StudyPrior::binom.PP.FIX (Gravestock's package). hdbayes::glm.pp runs only where hdbayes + CmdStan exist (Rockfish);
# on this Mac that block is skipped and recorded, it does not change the status.
#
# Example: historical control 20/80, current control 13/30, current treatment 18/30, a0 = 0.5, Beta(1, 1) initial
# priors on both arms. Closed form: control posterior Beta(1 + 0.5*20 + 13, 1 + 0.5*60 + 17) = Beta(24, 48).

row_id <- "A1"; chosen <- "engines/R/10_engine_pp_fixed.R::engine_pp_fixed_analytic"
set.seed(20261019)
res <- tryCatch({
  eng <- file.path(SMOKE_ROOT, "engines")
  Sys.setenv(BORROWENGINES_ROOT = eng)
  for (f in sort(list.files(file.path(eng, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

  xh <- 20; nh <- 80; xc <- 13; nc <- 30; xt <- 18; nt <- 30; a0 <- 0.5
  ds <- list(schema_version = "0.1", dataset_id = "smoke_A1", endpoint = list(type = "binary", name = "response"),
             design = list(arms = 2, randomized = TRUE),
             current = list(treatment = list(n = nt, x = xt), control = list(n = nc, x = xc)),
             historical = list(list(study_id = "H1", arm = "control", n = nh, x = xh)),
             provenance = list(source = "synthetic", created_at = "2026-10-19"))
  est <- list(quantities = list("p_control", "p_treatment", "risk_difference"),
              treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1))
  ex <- list(seed = 20261019, n_draws = 20000, credible_level = 0.95)

  # 1. closed form written out here (independent of the engine)
  a_cf <- 1 + a0 * xh + xc; b_cf <- 1 + a0 * (nh - xh) + (nc - xc)
  # 2. chosen engine
  r_eng <- engine_pp_fixed_analytic(ds, list(a0 = a0), est, ex)
  # 3. BayesPPD cross-check (closed form inside BayesPPD)
  r_bp <- engine_pp_fixed_bayesppd(ds, list(a0 = a0), est, ex)
  # 4. StudyPrior cross-check: binom.PP.FIX returns the power PRIOR density; compare it with Beta(1 + a0 xh, 1 + a0 (nh - xh))
  #    (skipped, recorded as NA, where StudyPrior is not installed — it is GitHub-only; see ../A3a_eb_pp/README.md)
  sp_maxdiff <- NA_real_
  if (requireNamespace("StudyPrior", quietly = TRUE)) {
    sp_prior <- StudyPrior::binom.PP.FIX(x = xh, n = nh, d = a0, mix = FALSE)
    pg <- seq(0.01, 0.99, by = 0.01)
    sp_maxdiff <- max(abs(sp_prior(pg) - dbeta(pg, 1 + a0 * xh, 1 + a0 * (nh - xh))))
  }
  # exact P(p_t > p_c) under the closed form, by 1-D integration
  pr_sup <- integrate(function(p) dbeta(p, a_cf, b_cf) * pbeta(p, 1 + xt, 1 + nt - xt, lower.tail = FALSE), 0, 1)$value

  # 5. hdbayes (needs CmdStan: Rockfish or any computer with CmdStan). Logistic intercept-only model; hdbayes puts N(0, 10^2) on the intercept, not Beta(1,1),
  #    so agreement is approximate by design (trap 1 in platform_todo_detail.md section 5.1).
  hd <- list(status = "skipped", reason = "hdbayes / cmdstanr not installed here (CmdStan); run on Rockfish")
  if (requireNamespace("hdbayes", quietly = TRUE) && requireNamespace("cmdstanr", quietly = TRUE)) {
    cur <- data.frame(y = c(rep(1, xc), rep(0, nc - xc)))
    hist <- data.frame(y = c(rep(1, xh), rep(0, nh - xh)))
    fit <- hdbayes::glm.pp(formula = y ~ 1, family = binomial("logit"), data.list = list(cur, hist), a0.vals = a0,
                           iter_warmup = 500, iter_sampling = 500, chains = 1, refresh = 0, seed = 20261019)
    pc_hd <- plogis(as.numeric(fit[["(Intercept)"]]))
    hd <- list(status = "ran", version = as.character(packageVersion("hdbayes")), p_control_mean = mean(pc_hd),
               diff_vs_closed_form = mean(pc_hd) - a_cf / (a_cf + b_cf))
  }

  chk <- c(engine_vs_closed_form = abs(r_eng$estimates$p_control$mean - a_cf / (a_cf + b_cf)),
           engine_vs_bayesppd = abs(r_eng$estimates$p_control$mean - r_bp$estimates$p_control$mean),
           studyprior_prior_density_maxdiff = sp_maxdiff)
  list(ok = all(chk < 1e-10, na.rm = TRUE), chk = chk, a_cf = a_cf, b_cf = b_cf, r_eng = r_eng, r_bp = r_bp, pr_sup = pr_sup, hd = hd)
}, error = function(e) list(ok = NA, err = conditionMessage(e)))

if (is.na(res$ok)) {
  smoke_write(row_id, chosen, "BayesPPD", "failed", "smoke test errored", error = res$err)
} else {
  nums <- list(
    input = list(hist = "20/80", control = "13/30", treatment = "18/30", a0 = 0.5, initial_prior = "Beta(1,1)"),
    closed_form_control_posterior = c(a = res$a_cf, b = res$b_cf),
    p_control_mean_engine = res$r_eng$estimates$p_control$mean,
    p_control_ci95_engine = c(lower = res$r_eng$estimates$p_control$interval$lower, upper = res$r_eng$estimates$p_control$interval$upper),
    p_control_mean_bayesppd = res$r_bp$estimates$p_control$mean,
    prior_ess_engine = res$r_eng$borrowing$prior_ess[[1]]$value,
    risk_difference_mean_mc = res$r_eng$estimates$risk_difference$mean,
    prob_p_t_gt_p_c_exact = res$pr_sup,
    abs_differences = as.list(res$chk), tolerance = 1e-10,
    versions = list(BayesPPD = as.character(packageVersion("BayesPPD")), StudyPrior = tryCatch(as.character(packageVersion("StudyPrior")), error = function(e) "not installed"),
                    borrowengines = engine_version()),
    hdbayes = res$hd)
  smoke_write(row_id, chosen, "BayesPPD", if (res$ok) "ok" else "failed",
              sprintf("closed-form engine p_c mean %.6f = Beta(%g,%g); BayesPPD and StudyPrior agree to %.1e; P(p_t>p_c) = %.4f; hdbayes %s",
                      res$r_eng$estimates$p_control$mean, res$a_cf, res$b_cf, max(res$chk, na.rm = TRUE), res$pr_sup, res$hd$status),
              numbers = nums, error = if (res$ok) NULL else "a cross-check exceeded 1e-10")
}
