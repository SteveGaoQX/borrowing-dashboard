# B4 runs/6: RWD_lang's PS_SAM block reproduced.   cd codebase/methods/B4_ps_sam/runs/6 && Rscript run.R    (about 20 s)
# One dataset from RWD_lang's own sim_data (experiment 26, seed 1; Steve and Lang Lang's study on Rockfish), stored as an
# engines test fixture (engines/tests/testthat/fixtures/rwd_lang_exp26_seed1*). The expected values are the outputs of
# RWD_lang's PS_SAM block run verbatim with SAMprior 2.0.0 (rwd_lang_exp26_seed1.expected.json). Settings as in RWD_lang:
# delta 0.1, vague component and treatment prior N(0, 5^2), trim (0.1, 0.9). Compared: the PS prior (mean, sd, sigma),
# retained count, SAM weight, mixture, posterior control mean / SD, treatment posterior: 1e-10; P(mean difference > 0) within
# Monte Carlo error 4 sqrt(p(1-p)/N) of RWD_lang's (N = 400,000 draws), and the decision.
source(file.path("..", "common.R"))
ds <- load_ds("rwd_lang_exp26_seed1", fixtures_dir)
ex <- read_json_file(file.path(fixtures_dir, "rwd_lang_exp26_seed1.expected.json"))
est <- normal_estimand(0, 5)
rules <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0))
nd <- 400000
r <- run_configuration(env(list(delta = ex$settings$delta, nf_prior = list(mean = 0, sd = 5)), est, rules, n_draws = nd), ds)
flag("status ok", r$status == "ok")
inf <- r$borrowing$control_prior_mixture[[1]]
cmp("PS prior mean, sd", c(inf$mean, inf$sd), c(ex$hist_prior$mean, ex$hist_prior$sd), 1e-10)
cmp("PS-weighted sigma", r$borrowing$ps_diagnostics$informative_prior$sigma, ex$hist_prior$sigma, 1e-10)
cmp("retained external controls", r$borrowing$ps_diagnostics$trimming$n_retained, ex$n_retained, 0)
cmp("SAM weight", r$borrowing$weight$value, ex$sam_weight, 1e-10)
pm <- function(l) rbind(vapply(l, `[[`, 0, "weight"), vapply(l, `[[`, 0, "mean"), vapply(l, `[[`, 0, "sd"))
cmp("SAM mixture", normal_matrix(r$borrowing$control_prior_mixture), pm(ex$sam_prior), 1e-10)
pc <- pm(ex$post_control); mu <- sum(pc[1, ] * pc[2, ])
cmp("posterior control mean, sd", c(r$estimates$mean_control$mean, r$estimates$mean_control$sd), c(mu, sqrt(sum(pc[1, ] * (pc[3, ]^2 + pc[2, ]^2)) - mu^2)), 1e-10)
cmp("posterior treatment mean, sd", c(r$estimates$mean_treatment$mean, r$estimates$mean_treatment$sd), c(ex$post_treatment$mean, ex$post_treatment$sd), 1e-10)
p <- r$decision_probabilities[[1]]$posterior_probability; pe <- ex$p_mean_difference_gt_0
cmp("P(mean difference > 0) (exact mixture here, RBesT::pmixdiff in RWD_lang)", p, pe, 4 * sqrt(max(pe * (1 - pe), 1e-4) / nd))
cmp("decision P > 0.95", as.numeric(p > 0.95), ex$decision, 0)
finish(list(rwd_lang_expected = ex))
