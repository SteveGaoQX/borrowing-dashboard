# code/ — B6 engine prototype (in-house, 2026-11-25/26, Sijia with Claude)

- `ps_commensurate_logit.stan`: written by us. Same model as psborrow2's `inst/stan/bin/logit_hcp.stan` (psborrow2
  0.0.5.1) with its covariate and weight template slots filled in, and as A4's `engines/inst/stan/commensurate_logit.stan`
  plus covariates and per-patient weights. One change of parametrisation: the commensurability precision tau is
  integrated out analytically (the baseline gap gets its exact marginal Student-t prior, tau is drawn from its exact
  conditional in generated quantities), so the posterior is the same model's but the sampler has no tau-gap funnel.
  Adds covariate-standardised control / treatment rates and their difference over the current trial's patients.
  2026-12-02: `tau_fixed` added (0 estimates tau, > 0 fixes it, as A4's survival engine); checked in runs/7.
- `prototype.R`: fits it on the runs/6 data (PS weights) and the runs/1 cohort (matched, weights 1) and compares with the
  psborrow2 results stored in `../runs/6/actual.json` and `../runs/1/actual.json`. Run from this folder:
  `Rscript prototype.R .` (about 5 minutes; rstan; writes `prototype_result.json`).
- Not wired into the platform; see `../ENGINE_PROPOSAL.md`.
