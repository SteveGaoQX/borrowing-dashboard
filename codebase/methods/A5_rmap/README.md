# A5 — MAP / robust MAP prior

The meta-analytic-predictive (MAP) prior is the predictive distribution of a new study's control parameter from a
random-effects meta-analysis of the historical studies (Neuenschwander et al. 2010). The robust MAP mixes it with a
vague component of prespecified weight (Schmidli et al. 2014), so that under prior-data conflict the posterior shifts
weight to the vague component and borrowing falls. RBesT approximates the MAP prior by a conjugate mixture, which
makes the posterior update, ESS and operating characteristics analytic; "Mix50" (MDS-1 M3) is robust MAP with vague
weight 0.5.

## Candidate code

| name | kind | version | URL (checked with `curl -sI`, 2026-10-19) | endpoints covered | snapshot |
|---|---|---|---|---|---|
| **RBesT** (Novartis) | cran | **installed 1.12.0** (engines renv, renv.lock 1.12-0); **snapshot 1.11-0** — versions differ | https://github.com/Novartis/RBesT (200), https://cran.r-project.org/package=RBesT (200) | binary, continuous (normal), count (Poisson); survival only via approximations (normal on log-HR, exponential as Poisson with exposure) | `codebase/packages/RBesT` |
| hdbayes `glm.rmap` | cran | 0.2.0 (snapshot; not installable here — CmdStan) | https://github.com/ethan-alt/hdbayes (200) | binary, continuous, count (GLM, covariates); **no survival rMAP** (BHM only for PWE/AFT/cure) | `codebase/packages/hdbayes` |
| historicalborrow (Eli Lilly) | cran | installed 1.1.1 (CRAN binary); snapshot 1.1.1.9000 | https://github.com/wlandau/historicalborrow (200) | continuous only (BHM + mixture "MAP-like", JAGS) | `codebase/packages/historicalborrow` |

Related code, not in the top three: tipmap 1.0.1 (Boehringer; tipping-point analysis on the rMAP weight, continuous
summaries; installed, `codebase/packages/tipmap`, https://github.com/Boehringer-Ingelheim/tipmap (200)); NAPrior 0.2.0
(network MAP and "elastic NAP" on log-HR summaries; installed; `codebase/packages/NAPrior`); StudyPrior
`binom.MAP.FB` (GitHub igrave/StudyPrior; not installable here — `optimr` has no binary, LIBRARY_LOG);
Roychoudhury & Neuenschwander 2020 Appendix B WinBUGS/JAGS code for the PWE robust MAP (paper / arXiv 1908.07265
(200); **not saved**); Novartis bamdd book, brms-based MAP incl. a TTE chapter (https://opensource.nibr.com/bamdd/
(200); **not saved**).

### Classification of the unclassified snapshot `RE_MA_AD_Roever` → belongs to A5 (not A7, not parked)

`codebase/packages/RE_MA_AD_Roever` (https://github.com/wuqiongruby/RE_MA_AD (200), commit 498277d, 2025-01-17) is the
code for Röver, Wu, Loos & Friede 2026 (review ref [25]). It is **robust MAP borrowing for aggregate event data**:
`diabetes/re_hist_borrow_*_refined.stan` puts a two-part mixture on the hyperparameters — weight `mw` ("weight given to
MAP prior") on a mixture fitted to the historical-trial posterior, 1 − `mw` on a vague prior — and
`main_re_hist_with_borrowing_with_missing.R` runs `mw` = 1, 0.8, 0.5. The likelihood is a trial-level competing-risk
model with constant hazards on counts (n, events y, fatal events m, discontinuations z, planned duration τ) with
trial random effects and a trial-specific log-HR, so the review table's short description ("log-HR random effects") is
incomplete. It belongs to A5's time-to-event / event-rate cell. It does **not** close the A5 survival gap (no
patient-level censored likelihood) and is **not runnable as-is**: hard-coded Windows paths (`C:/Users/wuqio/...`), its
input files (`oncology_data.xlsx`, `results/*.RData`) are not in the repository, and it compiles Stan via rstan. Also
note SOURCE.md calls it an "R package"; it is a set of scripts.

## Which one we use, and why

**RBesT.** It is the reference implementation from the method authors' group (Neuenschwander, Schmidli, Weber —
JSS 2021), on CRAN with a precompiled gMAP Stan model (runs on this Mac without compilation), covers binary /
continuous / count, gives analytic mixture posteriors, ESS (elir, moment, morita) and OCs, and is already the platform
engine (register `RMAP`, status ready; `engines/R/14_engine_rmap.R`: gMAP → automixfit → robustify/mixcombine →
postmix).

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A5_rmap/smoke_test.R      # ~1.5 s; writes smoke_result.json
```

Historical 20/80, 15/60, 25/90; current control 13/30, treatment 18/30 (Beta(1,1), not borrowed); τ ~ HalfNormal(0.5),
intercept prior N(0, 2), 2 chains × 2000 iterations (500 warmup), seed 20261019; robust weight 0.2 on Beta(1,1).
Result (StevedeMBP, 2026-10-19, RBesT 1.12.0): τ posterior mean 0.212; MAP = 2-component Beta mixture, mean 0.264,
sd 0.066, ESS(elir) 77.6 → robust MAP ESS(elir) 56.1; posterior robust weight 0.216 (closed-form beta-binomial
reweighting gives 0.216 to 1e-8); posterior p_c mean 0.354 (closed form identical), 95% CrI 0.232–0.549;
P(p_t > p_c) = 0.968; gMAP max R-hat 1.003.

**Finding (engines/, not fixed here — outside this folder):** in RBesT the gMAP object stores `fit = NULL`
(`codebase/packages/RBesT/R/gMAP.R:977` in the 1.11-0 snapshot; also NULL in installed 1.12.0) and keeps
`max(rstan::summary(map_mcmc$fit)$summary[, "Rhat"])` inside `tryCatch(..., NA)`, so `max_rhat` is always NA and the
"Rhat > 1.05" warning at line 63 can never fire. Suggested fix: `map_mcmc$Rhat.max`. Also: in RBesT 1.12.0
`summary(gMAP)$theta` is the population mean (one row); study-level estimates come from `fitted()`.

## Endpoint gaps

| endpoint | RBesT | gap |
|---|---|---|
| binary | ✓ (platform engine, validated vs vignette) | none |
| continuous | ✓ (`family = gaussian`, known sigma) | none since 2026-10-26: `engine_rmap_rbest_normal` (engines/R/22_engines_continuous.R) runs the RBesT normal-endpoint article (Crohn) equal to the direct RBesT calls (test-continuous.R) |
| count | ✓ (`family = poisson`); review flags A5 count paper side as unverified ([21], [22] paywalled) | engine binary only |
| survival | ◐ approximations only | **no package has a censored-likelihood rMAP**. Three separate gaps (review §3): (a) PWE rMAP — port Roychoudhury & Neuenschwander 2020 Appendix B to JAGS and reproduce journal Table 2 (median 2.01 y EX, 2.51 y EXNEX; do not use the arXiv "2.59 months" misprint); (b) hdbayes-recipe AFT rMAP (port `glm_rmap.R` to `aft.bhm`, ~90 lines); (c) an AFT rMAP in the published sense has no paper |
| survival (2026-10-27) | ◐ MAP part in the dashboard | (a) done for the exchangeable MAP: Jiayue's survborrowpaper 0.1.1 (PWE, JAGS) is the dashboard's SURV_EXNEX; `ex_probability = 1` is the EX / MAC analysis and reproduces journal Table 2 through the engine (yearly survival 0.725 / 0.503 / 0.426 / 0.407, median 2.02 y; `engines/tests/testthat/test-survival-exnex.R`). No global survival rMAP (Steve, 2026-10-27: keep the per-interval EXNEX only, A7). (b) AFT rMAP still open. `docs/design/SURVIVAL_ENDPOINT.md` |

## TODO

- [ ] T3-2 on Rockfish: RBesT gMAP + robustify vs hdbayes `glm.rmap` (binary / continuous / count), matched mixture
      weight — note the conventions differ: RBesT `robustify(weight=)` is the **vague** weight, hdbayes `w` is the
      weight on the **MAP (historical)** part (`R/glm_rmap.R` @param w).
- [ ] T5-5 (student): PWE robust MAP from Roychoudhury & Neuenschwander 2020 Appendix B (also covers A7 EXNEX-TTE).
- [ ] T3-10: hdbayes-recipe AFT rMAP port.
- [ ] Continuous-endpoint smoke check of historicalborrow (JAGS loads here: `rjags` 4.17 present).
- [ ] Re-vendor RBesT so the snapshot matches the installed 1.12-0.
- [ ] Optional: obtain the RE_MA_AD input data from the authors if the aggregate-event rMAP is wanted as a reference.
