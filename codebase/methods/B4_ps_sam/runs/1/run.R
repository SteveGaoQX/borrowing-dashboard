# B4 runs/1: the PS step. The engine's PS-weighted informative prior against an independent recomputation and against
# SAMprior's own PS_prior.   cd codebase/methods/B4_ps_sam/runs/1 && Rscript run.R      (about 10 s)
# 4 datasets (balanced, imbalanced, poor overlap: binary; continuous imbalanced) x trim (0.1, 0.9) and (0.01, 0.99).
# Reference: recompute_ps_prior() (common.R): base-R glm of current-control membership on the covariates (control rows
# only), trimming, odds weights e/(1-e), Kish n*, weights rescaled to n*, Beta(sum w y, n* - sum w y) or
# N(weighted mean, weighted var / n*). Compared: the informative prior's parameters, Kish n*, the external / retained /
# trimmed counts, the PS-weighted SD (continuous); and SAMprior::PS_prior (the documented generic) gives the same prior.
# Tolerance 1e-10.
source(file.path("..", "common.R"))
cases <- list(list("synthetic_pscl_balanced_v1", 0.15), list("synthetic_pscl_imbalanced_v1", 0.15),
              list("synthetic_pscl_poor_overlap_v1", 0.15), list("synthetic_pscl_continuous_imbalanced_v1", 1.5))
for (cs in cases) for (tr in list(c(0.1, 0.9), c(0.01, 0.99))) {
  ds <- load_ds(cs[[1]]); cont <- is_continuous(ds); ref <- recompute_ps_prior(ds, tr)
  est <- if (cont) normal_estimand(0, 100 * ds$current$control$sd) else binary_estimand()
  r <- run_configuration(env(list(delta = cs[[2]], trim = as.list(tr)), est), ds)
  tag <- sprintf("%s trim %s", gsub("synthetic_pscl_|_v1", "", cs[[1]]), paste(tr, collapse = "-"))
  flag(paste(tag, "status ok"), r$status == "ok")
  inf <- r$borrowing$control_prior_mixture[[1]]; dg <- r$borrowing$ps_diagnostics
  cmp(paste(tag, if (cont) "informative prior N(mean, sd)" else "informative prior Beta(a, b)"),
      if (cont) c(inf$mean, inf$sd) else c(inf$a, inf$b), if (cont) ref$normal else ref$beta, 1e-10)
  cmp(paste(tag, "Kish n*"), dg$weighting$kish_ess, ref$nstar, 1e-10)
  cmp(paste(tag, "external / retained / trimmed"), c(dg$trimming$n_external, dg$trimming$n_retained, dg$trimming$n_trimmed),
      c(ref$n_external, ref$n_retained, ref$n_external - ref$n_retained), 0)
  if (cont) cmp(paste(tag, "PS-weighted SD"), dg$informative_prior$sigma, ref$sigma, 1e-10)
  covs <- unlist(ds$participant_level$columns$covariates)
  dat <- data.frame(G = ref$G, A = 0L, Y = ref$ctl[[ds$participant_level$columns$outcome]], ref$ctl[covs])
  pkg <- suppressMessages(SAMprior::PS_prior(formula = paste("G ~", paste(covs, collapse = " + ")), data = dat, outcome = "Y",
                                             study = "G", treat = "A", ps.method = "Weighting", trim = tr))
  cmp(paste(tag, "SAMprior::PS_prior vs recomputation"), pkg[2:3, 1], if (cont) ref$normal else ref$beta, 1e-10)
}
finish()
