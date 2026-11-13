# A7 — Bayesian hierarchical model (BHM) / EXNEX

A BHM treats the control parameters of all studies (historical and current) as exchangeable draws from one
population, logit(p_j) ~ N(μ, τ²), so each study borrows from the others in proportion to how similar they look.
EXNEX (Neuenschwander, Wandel, Roychoudhury & Bailey 2016) makes exchangeability itself uncertain: with prior
probability p_j stratum j is exchangeable (EX), otherwise it follows its own weakly informative prior (NEX), so a
single outlying study can "defect" instead of distorting the whole hierarchy.

**Plain BHM is a configuration of the MAP machinery (A5).** Fitting the BHM to historical and current data at once
(meta-analytic-combined, MAC) gives the same current-trial posterior as building the MAP prior from the historical
studies and updating it with the current data; the smoke test reproduces this (0.330 vs 0.331). EXNEX also contains
robust MAP as a configuration: p_EX = 1 for the historical studies and p_EX = w < 1 for the current one. True EXNEX
lets historical studies defect too (all p_EX < 1). Under survival, all of these are configurations of the PWE code of
Roychoudhury & Neuenschwander 2020 (A5 TODO T5-5), not a separate item.

## Candidate code (EXNEX)

| name | kind | version | URL (checked with `curl -sI`, 2026-10-19) | endpoints covered | snapshot |
|---|---|---|---|---|---|
| **OncoBayes2** `blrm_exnex` (Novartis) | cran | installed 0.10.0 = snapshot 0.10-0 | https://github.com/Novartis/OncoBayes2 (200), https://cran.r-project.org/package=OncoBayes2 (200) | binary (logistic dose–toxicity model; intercept + log-slope required) | `codebase/packages/OncoBayes2` |
| bhmbasket | cran | installed 1.1.0 = snapshot | https://cran.r-project.org/package=bhmbasket (200), mirror https://github.com/cran/bhmbasket | binary (JAGS: `exnex`, `exnex_adj`, mixture-NEX variants, Berry BHM, pooled, stratified) | `codebase/packages/bhmbasket` |
| exnexstan | github package | 0.1.0 (commit 7b3e1d2, 2023-08-14) | https://github.com/maxdrohde/exnexstan (200) | binary, Poisson with exposure (`exnex_varying_time.stan`) | `codebase/packages/exnexstan` |

Plain-BHM code: RBesT `gMAP` (A5; runs here), hdbayes `glm.bhm` / `pwe.bhm` / `aft.bhm` / `curepwe.bhm` (CmdStan;
Rockfish), historicalborrow (continuous, JAGS; installed and loadable here), historicalborrowlong (longitudinal,
compiled Stan — needs compilation, not available on this Mac; https://github.com/wlandau/historicalborrowlong (200)).

## Which one we use, and why

- **Plain BHM: RBesT `gMAP`** — the same engine as A5 (precompiled, runs here, already validated for MAP).
- **EXNEX candidate: OncoBayes2 `blrm_exnex`.** It is from the method authors' group (Novartis), ships a
  precompiled Stan model (runs here without compilation, ~2.4 s per fit), and — unlike bhmbasket — takes a
  **stratum-specific** prior EX probability (`prior_EX_prob_comp`, one row per group), so BHM (all 1), robust MAP
  (1, …, 1, w) and full EXNEX are all expressible. Its cost: the model is a dose–toxicity BLRM that requires an
  intercept + log-slope design; we pass `log(dose / 1) = 0`, so the slope never enters the likelihood (its prior
  integrates to one under both EX and NEX, so the EX/NEX marginal likelihoods and the intercept posterior are
  unaffected). `prior_EX_prob_comp` is bounded to [1e-6, 1] (`inst/stan/blrm_exnex.stan:288`): p = 1 is allowed,
  p = 0 (stratified) must be approximated by 1e-6.
- **Cross-check: bhmbasket** — a JAGS transcription of the 2016 paper's appendix model with a vignette that
  reproduces the paper's sarcoma example; but its EX weight `w_j` is **shared by all strata**
  (`R/AnalysisFunctions.R:1376-1380`, "shared pMix"), so it cannot express the robust-MAP configuration.
- **exnexstan is not chosen**: needs cmdstanr (not installable here), and its generated quantity `p_mix` (posterior
  EX probability) uses `bernoulli_lpmf(0 | p_exch)` = log(1 − p_exch) for the EX term
  (`inst/stan/exnex.stan:42`, same in `exnex_varying_time.stan:44`), i.e. the prior weights are swapped — the
  reported EX probabilities are wrong unless p_exch = 0.5, while the model block (`log_mix(p_exch, EX, NEX)`) and
  hence the posterior rates are correct. Found by reading the code; not confirmed by running (no cmdstanr here).
  Note the 2016 paper's own examples use 0.5, so reproducing them would not reveal it.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A7_bhm_exnex/smoke_test.R      # ~17 s; writes smoke_result.json
```

Strata: historical 20/80, 15/60, 25/90 and current control 13/30. Matched priors: μ ~ N(0, 2), τ ~ HalfNormal(0.5),
NEX ~ N(logit 0.3, 2). RBesT and OncoBayes2: 2 chains × 2000 iterations (500 warmup); bhmbasket 4000 JAGS iterations;
`set.seed(20261019)` before each fit. Results (StevedeMBP, 2026-10-19; OncoBayes2 0.10.0, RBesT 1.12.0, bhmbasket 1.1.0,
rjags 4.17 — JAGS is installed here):

| configuration | implementation | p_H1 | p_H2 | p_H3 | p_current | posterior P(EX) current |
|---|---|---|---|---|---|---|
| BHM, one step (MAC) | RBesT gMAP on 4 strata | 0.270 | 0.274 | 0.283 | **0.330** | — |
| BHM, two step (MAP prior → update) | RBesT gMAP on 3 + automixfit + postmix | — | — | — | **0.331** | — |
| BHM (p_EX = 1, 1, 1, 1) | OncoBayes2 | 0.271 | 0.272 | 0.282 | **0.328** | 1 |
| robust MAP (1, 1, 1, 0.5) | OncoBayes2 | — | — | — | 0.379 | 0.508 |
| full EXNEX (0.5 each) | OncoBayes2 | 0.260 | 0.262 | 0.279 | **0.383** | 0.536 (H: 0.753, 0.772, 0.773) |
| full EXNEX (0.5 shared) | bhmbasket | 0.262 | 0.262 | 0.278 | **0.385** | 0.537 (H: 0.776, 0.756, 0.784) |

Max R-hat ≤ 1.006 for every Stan fit. Implementations of the same configuration differ by ≤ 0.003 in the current-
stratum posterior mean (for scale: the A5 robust-MAP posterior SD of p_c
on the same data is 0.086) and by ≤ 0.025 in the EX probabilities; MCSEs were not computed
and no tolerance was set — this is a smoke check, not a validation.

Other findings: OncoBayes2 0.10.0 deprecates the `prior_EX_mu_mean_comp` / `_sd_comp` style arguments (since 0.9.0)
and needs `prior_EX_mu_comp`, `prior_EX_tau_comp` and `prior_NEX_mu_comp` as **lists** of `mixmvnorm` (a bare
`mixmvnorm` for the NEX prior fails with "invalid 'type' (list) of argument"); bhmbasket's `seed` argument is
deprecated (use `set.seed`, doRNG); RBesT 1.12.0's `summary(gMAP)$theta` is the population mean, study-level
estimates come from `fitted()`.

## Endpoint gaps

| endpoint | BHM | EXNEX | gap |
|---|---|---|---|
| binary | RBesT, hdbayes, OncoBayes2 (p = 1) | OncoBayes2, bhmbasket, exnexstan | not validated against the 2016 paper |
| continuous | RBesT (gaussian), hdbayes, historicalborrow | none of the three candidates (EXNEX-normal paper only on arXiv per review table) | EXNEX continuous code |
| count | RBesT (poisson), hdbayes | exnexstan (Poisson with exposure; cmdstanr) | needs CmdStan; p_mix bug |
| survival | hdbayes `pwe/aft/curepwe.bhm` (PWE BHM leaves interval hazards independent) | Roychoudhury & Neuenschwander 2020 BUGS code (per-interval EXNEX) | = A5 T5-5 port |
| survival (2026-10-27) | — | **in the dashboard as SURV_EXNEX** (ready): Jiayue's survborrowpaper 0.1.1 JAGS core, vendored in `engines/R/26_survborrowpaper_core.R` with an optional treatment arm; RN2020 Table 2 EXNEX reproduced through the engine (yearly survival 0.743 / 0.528 / 0.447 / 0.425, median 2.51 y; prior ENE 27.8, posterior ENE 78.6, borrowed events 8.9 against STRAT) | `docs/design/SURVIVAL_ENDPOINT.md` |
| covariates | hdbayes, historicalborrow, RBesT (study-level) | none (OncoBayes2 covariate = dose) | EXNEX with covariates (review: real gap) |

## TODO

- [ ] Reproduce the 2016 sarcoma example (Chugh 2009 data and Appendix 5.3 priors are in
      `codebase/packages/bhmbasket/vignettes/reproduceExNex.Rmd`) with bhmbasket and OncoBayes2; compare with the
      paper's appendix table (paper paywalled — obtain PDF).
- [ ] Degenerate checks: p_EX = 1 vs RBesT MAC (BHM), p_EX = 1e-6 vs independent per-stratum fits (stratified).
- [ ] Report the exnexstan `p_mix` issue upstream (or record it) and confirm numerically on Rockfish with p_exch ≠ 0.5.
- [ ] Register `BHM_EXNEX` is "deferred": decide whether the platform exposes EXNEX for the Family-B
      (single contaminated study) scenarios only, as planned in review §T4.
- [ ] hdbayes `glm.bhm` vs RBesT vs historicalborrow three-way BHM agreement (review T3, Rockfish for hdbayes).
