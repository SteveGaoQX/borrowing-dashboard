source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A2 — normalized power prior (a0 random, a0 ~ Beta(1, 1)), binary endpoint, one historical study.
# Chosen code: the platform's in-house quadrature engine engines/R/11_engine_npp.R (engine_npp_quadrature).
# Cross-checks run here: an independent integrate() of the analytic a0 posterior (written below, not the engine),
# NPP::BerNPP_MCMC and BayesPPD::two.grp.random.a0 through engines/R/13_engine_npp_pkg.R and 12_engine_bayesppd.R
# with short chains (2000 draws after 500 burn-in). hdbayes::glm.npp needs CmdStan: run only where installed (Rockfish).
#
# Example: historical control 20/80, current control 13/30, treatment 18/30, initial Beta(1, 1), a0 ~ Beta(1, 1).
# a0 posterior: p(a0 | D) ∝ Beta(a0; 1, 1) * B(1 + 20 a0 + 13, 1 + 60 a0 + 17) / B(1 + 20 a0, 1 + 60 a0).

row_id <- "A2"; chosen <- "engines/R/11_engine_npp.R::engine_npp_quadrature"
set.seed(20261019)
res <- tryCatch({
  eng <- file.path(SMOKE_ROOT, "engines")
  Sys.setenv(BORROWENGINES_ROOT = eng)
  for (f in sort(list.files(file.path(eng, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

  xh <- 20; nh <- 80; xc <- 13; nc <- 30; xt <- 18; nt <- 30
  ds <- list(schema_version = "0.1", dataset_id = "smoke_A2", endpoint = list(type = "binary", name = "response"),
             design = list(arms = 2, randomized = TRUE),
             current = list(treatment = list(n = nt, x = xt), control = list(n = nc, x = xc)),
             historical = list(list(study_id = "H1", arm = "control", n = nh, x = xh)),
             provenance = list(source = "synthetic", created_at = "2026-10-19"))
  est <- list(quantities = list("p_control", "p_treatment", "risk_difference"),
              treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1))
  ex <- list(seed = 20261019, n_draws = 2000, credible_level = 0.95)
  par_mc <- list(a0_prior = list(dist = "beta", a = 1, b = 1), mcmc = list(n_iter = 2000, burnin = 500))

  # 1. independent reference: adaptive integration of the analytic a0 posterior and of E[p_c | D]
  lpost <- function(a) lbeta(1 + a * xh + xc, 1 + a * (nh - xh) + nc - xc) - lbeta(1 + a * xh, 1 + a * (nh - xh))
  k <- integrate(function(a) exp(lpost(a)), 0, 1, rel.tol = 1e-10)$value
  a0_mean_ref <- integrate(function(a) a * exp(lpost(a)), 0, 1, rel.tol = 1e-10)$value / k
  pc_mean_ref <- integrate(function(a) exp(lpost(a)) * (1 + a * xh + xc) / (2 + a * nh + nc), 0, 1, rel.tol = 1e-10)$value / k
  # 2. chosen engine
  r_q <- engine_npp_quadrature(ds, list(a0_prior = list(dist = "beta", a = 1, b = 1), grid_size = 2001), est, ex)
  # 3. package cross-checks (short MCMC)
  r_npp <- engine_npp_npp(ds, par_mc, est, ex)
  r_bp <- engine_npp_bayesppd(ds, par_mc, est, ex)

  # 4. hdbayes (needs CmdStan: Rockfish or any computer with CmdStan): log C(a0) on a grid by bridge sampling, then glm.npp. Logistic intercept with N(0, 10^2)
  #    initial prior, so the numbers are close to but not equal to the Beta(1,1) reference by construction.
  hd <- list(status = "skipped", reason = "hdbayes / cmdstanr not installed here (CmdStan); run on Rockfish")
  if (requireNamespace("hdbayes", quietly = TRUE) && requireNamespace("cmdstanr", quietly = TRUE)) {
    cur <- data.frame(y = c(rep(1, xc), rep(0, nc - xc)))
    hist <- data.frame(y = c(rep(1, xh), rep(0, nh - xh)))
    a0g <- seq(0, 1, length.out = 21)
    lnc <- t(vapply(a0g, function(a) hdbayes::glm.npp.lognc(formula = y ~ 1, family = binomial("logit"), histdata = hist, a0 = a,
                                                              iter_warmup = 500, iter_sampling = 500, chains = 1, refresh = 0)[1:2],
                    numeric(2)))
    fit <- hdbayes::glm.npp(formula = y ~ 1, family = binomial("logit"), data.list = list(cur, hist),
                            a0.lognc = lnc[, 1], lognc = matrix(lnc[, 2], ncol = 1),
                            iter_warmup = 500, iter_sampling = 1000, chains = 1, refresh = 0, seed = 20261019)
    hd <- list(status = "ran", version = as.character(packageVersion("hdbayes")),
               p_control_mean = mean(plogis(as.numeric(fit[["(Intercept)"]]))), a0_mean = mean(as.numeric(fit[["a0_hist_1"]])))
  }

  chk_exact <- c(quadrature_vs_integrate_pc = abs(r_q$estimates$p_control$mean - pc_mean_ref),
                 quadrature_vs_integrate_a0 = abs(r_q$borrowing$weight$value - a0_mean_ref))
  chk_mc <- c(npp_pc = abs(r_npp$estimates$p_control$mean - pc_mean_ref), bayesppd_pc = abs(r_bp$estimates$p_control$mean - pc_mean_ref),
              npp_a0 = abs(r_npp$borrowing$weight$value - a0_mean_ref), bayesppd_a0 = abs(r_bp$borrowing$weight$value - a0_mean_ref))
  # prespecified smoke tolerances: 1e-5 for the deterministic pair (two-pass logit grid, 2001 points per pass since 2026-10-27); for 2000 MCMC draws
  # 0.02 on p_c (posterior sd about 0.07) and 0.06 on a0 (posterior sd about 0.29). These are smoke bounds, not validation.
  ok <- all(chk_exact < 1e-5) && all(chk_mc[c("npp_pc", "bayesppd_pc")] < 0.02) && all(chk_mc[c("npp_a0", "bayesppd_a0")] < 0.06)
  list(ok = ok, chk_exact = chk_exact, chk_mc = chk_mc, a0_mean_ref = a0_mean_ref, pc_mean_ref = pc_mean_ref,
       r_q = r_q, r_npp = r_npp, r_bp = r_bp, hd = hd)
}, error = function(e) list(ok = NA, err = conditionMessage(e)))

if (is.na(res$ok)) {
  smoke_write(row_id, chosen, "NPP", "failed", "smoke test errored", error = res$err)
} else {
  nums <- list(
    input = list(hist = "20/80", control = "13/30", treatment = "18/30", initial_prior = "Beta(1,1)", a0_prior = "Beta(1,1)",
                 grid_size = 2001, mcmc = "2000 draws after 500 burn-in, seed 20261019"),
    reference_integrate = list(a0_posterior_mean = res$a0_mean_ref, p_control_mean = res$pc_mean_ref),
    quadrature_engine = list(a0_posterior_mean = res$r_q$borrowing$weight$value, a0_posterior_median = res$r_q$borrowing$conflict_diagnostics$a0_posterior_median,
                             p_control_mean = res$r_q$estimates$p_control$mean,
                             p_control_ci95 = c(lower = res$r_q$estimates$p_control$interval$lower, upper = res$r_q$estimates$p_control$interval$upper)),
    NPP_BerNPP_MCMC = list(a0_posterior_mean = res$r_npp$borrowing$weight$value, p_control_mean = res$r_npp$estimates$p_control$mean),
    BayesPPD_two_grp_random_a0 = list(a0_posterior_mean = res$r_bp$borrowing$weight$value, p_control_mean = res$r_bp$estimates$p_control$mean),
    abs_differences_exact = as.list(res$chk_exact), abs_differences_mcmc = as.list(res$chk_mc),
    tolerances = list(exact = 1e-5, mcmc_pc = 0.02, mcmc_a0 = 0.06),
    versions = list(NPP = as.character(packageVersion("NPP")), BayesPPD = as.character(packageVersion("BayesPPD")), borrowengines = engine_version()),
    hdbayes = res$hd)
  smoke_write(row_id, chosen, "NPP", if (res$ok) "ok" else "failed",
              sprintf("quadrature engine: E[a0|D] = %.4f, E[p_c|D] = %.4f (integrate() reference agrees to %.1e); NPP and BayesPPD short chains within smoke bounds: %s; hdbayes %s",
                      res$r_q$borrowing$weight$value, res$r_q$estimates$p_control$mean, max(res$chk_exact), res$ok, res$hd$status),
              numbers = nums, error = if (res$ok) NULL else "a cross-check exceeded its smoke tolerance")
}
