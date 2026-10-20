# R/func/competitors/test_adapters.R
# Smoke test: all 4 competitor adapters + registry on a truncated-Type-I +
# long-Type-II dataset. Writes each result to a logfile immediately.
# SrEC + TAN use bootstrap; freq_ppp + CWPP use delta-method GLM SE (fast).
LOG <- Sys.getenv("ADAPTER_SMOKE_LOG", "/home/qgao13/adapter_smoke.log")
wr <- function(...) cat(sprintf(...), file = LOG, append = TRUE)
wr("START %s\n", format(Sys.time()))
suppressPackageStartupMessages({
  library(here); library(dplyr); library(survival); library(glmnet)
  library(SelectiveIntegrative); library(MASS); library(ks)
})
source(here("R","func","exp_sim_data","1","sim_data.R"))
source(here("R","func","exp_sim_data","2","sim_data.R"))
source(here("R","func","competitors","build_competitor_data.R"))
source(here("R","func","Selective_integrate.R"))
source(here("R","func","TAN_method.R"))
source(here("R","func","ppp_method","freq_ppp.R"))            # calc_marginal_rmst
source(here("R","func","ppp_method","commensurate_ppp.R"))
source(here("R","func","competitors","competitor_decision.R"))
source(here("R","func","competitors","competitor_rmst_glm.R"))  # delta-method helpers
source(here("R","func","competitors","adapt_srec.R"))
source(here("R","func","competitors","adapt_tan.R"))
source(here("R","func","competitors","adapt_freq_ppp.R"))
source(here("R","func","competitors","adapt_cwpp.R"))
source(here("R","func","competitors","competitors_registry.R"))
wr("sourced %s\n", format(Sys.time()))

cutpts <- c(0,3,10); base <- c(-1.5,-1.5)
sim <- sim_mixed_data(seed = 7, nc = 150, nt = 150, cutpts = cutpts,
  current_log_hazards = base, treatment_log_hazards = base + log(0.8), current_followup = 10,
  typeI_studies  = list(list(study_id="hist_typeI_1", nh=200L, followup_max=4, y_shift_mag=0)),
  typeII_studies = list(list(study_id="hist_typeII_1", nh=200L, report_times=c(3,10), y_shift_mag=0)),
  typeI_baseline_log_hazards = base, typeII_baseline_log_hazards = base,
  truth_tau = 10, calc_truth = TRUE)
comp <- build_competitor_data(sim, cov_seed = 1)
km <- survfit(Surv(time, event) ~ Z, data = comp[comp$E == 0, ])
tb <- summary(km, rmean = 10)$table
wr("truth diff=%.4f | KM-concurrent diff=%.4f | nrow=%d (E1=%d)\n",
   sim$truth$true_diff, tb["Z=1","rmean"] - tb["Z=0","rmean"], nrow(comp), sum(comp$E==1))

one <- function(lab, fn) {
  t0 <- Sys.time()
  r <- tryCatch(fn(), error = function(e) { wr("[%s] ERR %s\n", lab, conditionMessage(e)); NULL })
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!is.null(r)) wr("[%-9s] dec=%s diff=%.4f se=%.4f p=%.3f se_method=%s  %.1fs\n",
                      lab, as.character(r$decision), r$rmst_diff, r$se, r$prob_positive,
                      ifelse(is.null(r$extra$se_method), "boot", r$extra$se_method), el)
  r
}
r_srec <- one("srec",     function() run_srec(comp, cutpts, rmst_tau = 10, B = 10, seed = 1))
r_tan  <- one("tan",      function() run_tan(comp, cutpts, rmst_tau = 10, B = 15, seed = 1))
r_fppp <- one("freq_ppp", function() run_freq_ppp(comp, cutpts, rmst_tau = 10, seed = 1))
r_cwpp <- one("cwpp",     function() run_cwpp(comp, cutpts, rmst_tau = 10, seed = 1))

# cross-check: our helper RMST-diff from freq_ppp's fit should match its native $rmst$diff
ff <- tryCatch(fit_adaptive_ph(comp, cutpts=cutpts, cov.names="X", treat.flag=TRUE,
        nsamp_param=10, nrep=1000, c_star=0.5, p_star=1, q=20, rmst_tau=10, power_eta=0.975),
        error=function(e) NULL)
if (!is.null(ff)) {
  hdiff <- tryCatch(marginal_rmst_diff_from_glm(ff$fit, comp, "X", cutpts, 10), error=function(e) NA)
  wr("XCHECK freq_ppp: native diff=%.4f helper diff=%.4f (should match)\n", ff$rmst$diff, hdiff)
}

wr("=== registry ===\n")
res <- tryCatch(run_all_competitors(comp, cutpts, rmst_tau = 10, B = 10, seed = 1),
                error = function(e) { wr("registry ERR %s\n", conditionMessage(e)); NULL })
if (!is.null(res)) for (i in seq_len(nrow(res)))
  wr("  %-9s dec=%s diff=%.4f se=%.4f p=%.3f\n", res$method[i],
     as.character(res$decision[i]), res$rmst_diff[i], res$se[i], res$prob_positive[i])

ok <- TRUE
for (r in list(r_srec, r_tan, r_fppp, r_cwpp)) {
  if (is.null(r) || !is.finite(r$rmst_diff) || is.na(r$se) || r$se <= 0) ok <- FALSE
  if (!is.null(r) && !is.na(r$decision) && !(r$decision %in% c(0L,1L))) ok <- FALSE
}
wr(if (ok) "ALL ADAPTER SMOKE CHECKS PASSED\n" else "SMOKE FAILED (see above)\n")
wr("DONE %s\n", format(Sys.time()))
