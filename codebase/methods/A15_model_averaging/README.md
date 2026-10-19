# A15 — Model averaging / stacking over borrowing priors

Instead of committing to one borrowing prior, fit several (no borrowing, power priors, BHM, commensurate, …) and
combine their posteriors with weights: Bayesian model averaging (weights ∝ prior × marginal likelihood), pseudo-BMA
(weights ∝ exp(elpd_LOO)), pseudo-BMA+ (Bayesian-bootstrap version) or stacking (weights that maximise the
leave-one-out predictive density of the mixture; Yao et al. 2018). hdbayes 0.2.0 implements this for its fitted
models.

**This review row bundles two different methods and should be split** (review table A15; platform_todo_detail.md
item 3): (a) the hdbayes ensemble — LOO-based stacking / pseudo-BMA (and bridge-sampling BMA) over fitted borrowing
models, software only, no paper (added in hdbayes 0.2.0, after the R Journal paper, which has no ensemble material);
(b) Schwartz, Ji & Wang 2026 "synthetic prior" (SPx) — a categorical BMA over three prior components for a binary rate
with covariates, code as a journal supplement. This folder covers (a); (b) is listed below and not saved.

## Candidate code

| name | kind | version | URL (checked 2026-10-19) | endpoints covered | snapshot |
|---|---|---|---|---|---|
| **hdbayes** `compute.ensemble.weights`, `sample.ensemble` | cran | 0.2.0 (snapshot; **not installable here** — CmdStan) | https://github.com/ethan-alt/hdbayes (200), https://cran.r-project.org/package=hdbayes (200) | any hdbayes fit with `get.loglik = TRUE`: GLM (binary, continuous, count), PWE, AFT, cure-PWE | `codebase/packages/hdbayes` |
| loo (the routines hdbayes delegates to: `loo::loo`, `loo::loo_model_weights`, `loo::stacking_weights`) | cran | installed 2.10.1 (engines renv) | https://cran.r-project.org/package=loo (200) | any pointwise log-likelihood | not saved (CRAN; in engines renv) |
| Schwartz, Ji & Wang 2026 SPx supplement (method (b)) | journal supplement | — | https://doi.org/10.1002/sim.70567 (doi.org 302 → publisher 403 to curl) | binary | **not saved** |

Not relevant here: `codebase/packages/psioda_BMA_basket` (Psioda et al., "Bayesian adaptive basket trial design using
model averaging") averages over partitions of baskets into exchangeable groups — closer to MEM (A12, parked) than to
averaging over borrowing priors.

## Which one we use, and why

**hdbayes** — the only implementation of averaging over borrowing-prior fits; it fits the component models itself
(PP, NPP, BHM, commensurate, LEAP, …) with pointwise log-likelihoods of the **current** data
(`src/stan/glm_*.stan`, `log_lik[i]` for i = 1…n current subjects) and passes them to loo. Notes from the source
(`R/compute_ensemble_weights.R`): `loo::loo()` is called on the log-likelihood matrix without `r_eff`; BMA needs a
`<prefix>.logml.<prior>` function per model (bridge sampling); `glm.rmap` has no `get.loglik` argument, so robust MAP
fits cannot enter stacking / pseudo-BMA; `lm.npp` is explicitly unsupported.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A15_model_averaging/smoke_test.R      # here: < 1 s, status "not_run"
```

Part 2 (Rockfish): five hdbayes fits of `y ~ treat` on the current trial (control 13/30, treated 18/30) — `glm.post`,
`glm.pp` (a0 = 0.5 and 1, pooled historical 60/230), `glm.bhm` (three historical studies), `glm.commensurate`
(defaults) — with `get.loglik = TRUE`, 2 chains × (500 + 1000), seed 20261019; then
`compute.ensemble.weights(type = "stacking")`, `"pseudobma+"` and `sample.ensemble` on the treatment coefficient.
On this Mac hdbayes is absent, so the script records `not_run`.

Part 1 (runs everywhere; tests the loo layer, **not** hdbayes): three conjugate Beta–Bernoulli models of the current
control arm (no borrowing Beta(1,1); power prior a0 = 0.5 on the pooled historical controls; full pooling) have exact
LOO predictive densities, which give reference weights for the PSIS-LOO route hdbayes takes. Result (StevedeMBP,
2026-10-19, loo 2.10.1, 4000 posterior draws per model, seed 20261019):

| quantity | exact LOO | PSIS-LOO | difference |
|---|---|---|---|
| elpd (no borrowing / PP 0.5 / pooled) | −21.511 / −21.988 / −22.231 | −21.495 / −22.006 / −22.216 | ≤ 0.02 |
| pseudo-BMA weights | 0.475 / 0.294 / 0.231 | 0.479 / 0.288 / 0.233 | max 0.007 |
| stacking weights | 0.687 / 0.240 / 0.074 | 0.715 / 0.0001 / 0.285 | max 0.24 |
| stacking objective at those weights (exact LOO) | −21.38335 | −21.38337 | 1.3e-5 |

**Finding:** in this single-arm binary setting the stacking objective is almost flat along a line in the weight
simplex (the mixture's LOO predictive depends on the weights essentially through one number, the averaged P(y = 1)),
so two weight vectors that differ by 0.24 are equally optimal to 1e-5. Stacking weights for borrowing priors on a
binary arm are therefore **not identified**; report and validate the stacked predictive / posterior, not the weights.
Pseudo-BMA weights are well defined and the PSIS route reproduces them.

## Endpoint gaps

| endpoint | hdbayes ensemble | gap |
|---|---|---|
| binary | ✓ (GLM fits) | weights weakly identified (finding above); not validated |
| continuous | ✓ | not validated |
| count | ✓ | not validated |
| survival | ✓ PWE, AFT, cure-PWE | not validated; robust MAP cannot enter (no survival rMAP, and `glm.rmap` has no log-lik) |

## TODO

- [ ] Split the row: A15a hdbayes ensemble (this folder) and A15b Schwartz SPx (obtain the supplement; snapshot
      via `scripts/vendor_packages.py`; decide whether it is v1).
- [ ] Run Part 2 on Rockfish and commit its `smoke_result.json`.
- [ ] Validation run comparing hdbayes `compute.ensemble.weights` with the exact-LOO reference for conjugate models
      (runs/README.md run 1).
- [ ] Decide what the platform reports for an ensemble (weights are unstable; the stacked posterior is the object).
- [ ] No register entry (`method_id` null): add one to `src/dynborrow/register/methods.yaml` if the platform adopts it
      (not edited here).
