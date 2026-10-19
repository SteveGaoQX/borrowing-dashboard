source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A7 BHM / EXNEX — smoke test.
#  (a) Plain BHM is a configuration of the MAP machinery: RBesT::gMAP on all four strata (three historical studies +
#      the current control) is the meta-analytic-combined (MAC) BHM; its current-stratum posterior should match the
#      two-step MAP prior (gMAP on the historical studies only) updated with the current data.
#  (b) EXNEX candidate: OncoBayes2::blrm_exnex (Novartis), stratum-specific prior EX probabilities. OncoBayes2 requires an
#      intercept + log-slope design (dose-toxicity BLRM); we pass log(dose / 1) = 0 so the slope never touches the
#      likelihood and only the intercept (the control log-odds) is modelled. Run in three configurations:
#      p_EX = (1,1,1,1) = BHM; (1,1,1,0.5) = robust MAP; (0.5,0.5,0.5,0.5) = full EXNEX (historical strata may defect).
#  (c) Cross-check of the full-EXNEX configuration with bhmbasket (JAGS model of Neuenschwander et al. 2016 appendix;
#      one EX weight shared by all strata, so it cannot express the robust-MAP configuration).
# Matched priors everywhere: mu ~ N(0, 2), tau ~ HalfNormal(0.5), NEX ~ N(logit 0.3, 2).
row <- "A7"; chosen <- "OncoBayes2::blrm_exnex (EXNEX candidate) + RBesT::gMAP (plain BHM)"; pkg <- "OncoBayes2"
res <- tryCatch({
  suppressPackageStartupMessages({ library(RBesT); library(OncoBayes2); library(bhmbasket); library(posterior) })
  hist <- data.frame(study = factor(c("H1", "H2", "H3")), r = c(20, 15, 25), n = c(80, 60, 90))
  rc <- 13; nc <- 30
  all4 <- rbind(hist, data.frame(study = "C", r = rc, n = nc)); all4$study <- factor(all4$study, levels = c("H1", "H2", "H3", "C"))
  mcmc <- list(chains = 2, iter = 2000, warmup = 500)
  # (a) BHM via gMAP, one step (MAC) and two step (MAP prior -> conjugate update)
  set.seed(20261019)
  mac <- gMAP(cbind(r, n - r) ~ 1 | study, data = all4, family = binomial, tau.dist = "HalfNormal", tau.prior = 0.5,
              beta.prior = cbind(0, 2), chains = mcmc$chains, iter = mcmc$iter, warmup = mcmc$warmup)
  th <- fitted(mac)                     # study-specific posterior response rates (RBesT 1.12: summary()$theta is the population mean)
  p_c_mac <- unname(th["C", "mean"])
  set.seed(20261019)
  map <- gMAP(cbind(r, n - r) ~ 1 | study, data = hist, family = binomial, tau.dist = "HalfNormal", tau.prior = 0.5,
              beta.prior = cbind(0, 2), chains = mcmc$chains, iter = mcmc$iter, warmup = mcmc$warmup)
  p_c_map2step <- unname(summary(postmix(automixfit(map), r = rc, n = nc))[["mean"]])
  # (b) OncoBayes2 EXNEX
  d <- data.frame(group_id = all4$study, r = all4$r, n = all4$n, dose = 1)
  fit_ob <- function(p_ex) {
    set.seed(20261019)
    f <- suppressWarnings(blrm_exnex(cbind(r, n - r) ~ 1 + I(log(dose)) | 0 | group_id, data = d,
      prior_EX_mu_comp = list(mixmvnorm(c(1, 0, 0, diag(c(2^2, 1^2))))),
      prior_EX_tau_comp = list(mixmvnorm(c(1, 0, 0, diag(c(0.5^2, 0.25^2))))),
      prior_EX_prob_comp = matrix(p_ex, ncol = 1),
      prior_NEX_mu_comp = list(mixmvnorm(c(1, qlogis(0.3), 0, diag(c(2^2, 1^2))))),
      prior_is_EXNEX_comp = TRUE, prior_tau_dist = 2,          # 2 = truncated normal, i.e. half-normal at mean 0
      iter = mcmc$iter, warmup = mcmc$warmup, chains = mcmc$chains, init = 0.5))
    s <- summary(f, newdata = d)
    dr <- as_draws_df(f$draws)
    exw <- colMeans(as.data.frame(dr)[, grep("^beta_EX_prob\\[", names(dr)), drop = FALSE])
    rh <- max(summarise_draws(subset_draws(f$draws, variable = c("mu_log_beta", "tau_log_beta")), "rhat")$rhat, na.rm = TRUE)
    list(p = unname(s[, "mean"]), ex_post = unname(exw), rhat = rh)
  }
  ob_bhm <- fit_ob(c(1, 1, 1, 1)); ob_rmap <- fit_ob(c(1, 1, 1, 0.5)); ob_exnex <- fit_ob(rep(0.5, 4))
  # (c) bhmbasket full EXNEX (JAGS via rjags)
  set.seed(20261019)
  tr <- createTrial(n_subjects = all4$n, n_responders = all4$r)
  pp <- setPriorParametersExNex(mu_mean = 0, mu_sd = 2, tau_scale = 0.5, mu_j = rep(qlogis(0.3), 4), tau_j = rep(2, 4), w_j = 0.5)
  an <- suppressWarnings(performAnalyses(scenario_list = tr, method_names = "exnex", prior_parameters_list = pp,
                                         n_mcmc_iterations = 4000, verbose = FALSE))
  eb <- getEstimates(an, add_parameters = c("w_1", "w_2", "w_3", "w_4"))$exnex$scenario_1
  list(status = "ok",
       summary = sprintf("current-control posterior mean: BHM gMAP-MAC %.3f / MAP 2-step %.3f / OncoBayes2 p_EX=1 %.3f; robust-MAP config %.3f; full EXNEX OncoBayes2 %.3f vs bhmbasket %.3f",
                         p_c_mac, p_c_map2step, ob_bhm$p[4], ob_rmap$p[4], ob_exnex$p[4], eb["p_4", "Mean"]),
       numbers = list(p_c_bhm_gmap_mac = p_c_mac, p_c_bhm_map_two_step = p_c_map2step, p_c_bhm_oncobayes2 = ob_bhm$p[4],
                      p_hist_bhm_gmap_mac = unname(th[c("H1", "H2", "H3"), "mean"]), p_hist_bhm_oncobayes2 = ob_bhm$p[1:3],
                      p_c_rmap_config_oncobayes2 = ob_rmap$p[4], ex_post_current_rmap_config = ob_rmap$ex_post[4],
                      p_all_exnex_oncobayes2 = ob_exnex$p, ex_post_exnex_oncobayes2 = ob_exnex$ex_post,
                      p_all_exnex_bhmbasket = unname(eb[c("p_1", "p_2", "p_3", "p_4"), "Mean"]),
                      ex_post_exnex_bhmbasket = unname(eb[c("w_1", "w_2", "w_3", "w_4"), "Mean"]),
                      gmap_rhat_max = c(mac = unname(mac$Rhat.max), map = unname(map$Rhat.max)),
                      oncobayes2_rhat_max = c(bhm = ob_bhm$rhat, rmap = ob_rmap$rhat, exnex = ob_exnex$rhat),
                      versions = list(RBesT = as.character(packageVersion("RBesT")), bhmbasket = as.character(packageVersion("bhmbasket")),
                                      rjags = as.character(packageVersion("rjags"))),
                      settings = "mu ~ N(0,2), tau ~ HalfNormal(0.5), NEX ~ N(logit 0.3, 2); RBesT/OncoBayes2 2 chains x 2000 iter (500 warmup), bhmbasket 4000 JAGS iterations; set.seed(20261019) before each fit"))
}, error = function(e) list(status = "failed", summary = "A7 smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
