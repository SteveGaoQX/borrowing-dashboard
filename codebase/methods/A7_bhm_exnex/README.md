# A7 — BHM / EXNEX: local validation evidence

**Submitted for maintainer review on 2026-11-13.** Overall status: **partially validated**.

BHM models study parameters as exchangeable draws from a population. EXNEX mixes exchangeable and nonexchangeable components, allowing a stratum to avoid borrowing when inconsistent with the others. The selected binary EXNEX package is OncoBayes2; ordinary BHM uses RBesT gMAP/MAC machinery. Continuous validation here concerns ordinary BHM, not a new normal EXNEX implementation.

## Run and inspect

From the repository root, audit saved evidence:

```bash
Rscript codebase/methods/A7_bhm_exnex/code/jiayue_validation/run_all.R
```

This checks stored files and comparison records, not new MCMC samples. To regenerate fits with installed dependencies and an empty work directory:

```bash
Rscript codebase/methods/A7_bhm_exnex/code/jiayue_validation/run_all.R --refit
```

See code/jiayue_validation/REPRODUCE.md for requirements, selected-chain replay and output locations. Numerical chains are intentionally kept in the separate full evidence archive rather than this GitHub submission.

## Requirements and completed work

| Requirement | Evidence | Status |
|---|---|---|
| Reproduce Neuenschwander et al. 2016 Table I/III with original/nugget sarcoma data using OncoBayes2 and bhmbasket | runs/1 | Fits complete; 155/164 comparison records within the documented tolerance, nine unresolved |
| Check EXNEX reduces to BHM at p_EX=1 and separate NEX at p_EX=1e-6 | runs/2 | 8/8 pass against RBesT MAC and independent logit-normal integration |
| Confirm or exclude the exnexstan p_mix weight reversal at p=.2 | runs/3 | Confirmed algebraically and numerically; corrected/native Onco comparison 8/8 pass, but original Stan fits retain 17/4 divergences |
| Continuous three-implementation ordinary BHM check and model mapping | runs/4 | All implementations/workarounds run; 64/64 matched-reference checks pass; models have different variance assumptions |
| Survival OC | runs/5 | Deferred under Steve's 2026-11-10 decision; existing SURV_EXNEX platform evidence not rerun here |
| Cross-implementation comparisons and diagnostics | runs/6 | 60/60 binary comparisons pass; original/superseded warnings retained |

Paper: Neuenschwander et al. (2016), DOI10.1002/pst.1730. Table I reports posterior medians; Table III reports tau summaries and posterior EX probabilities. Paper table values came from Wiley full HTML; priors from the archived bhmbasket vignette. The 164 records are paper cells compared against implementations, not 164 independent published cells. Strict rounding and MCSE-adjusted assessments are retained separately; EX probabilities use absolute tolerance .02. See each CHECK.md for actual values, differences and tolerances.

Onco's absent beta_EX_prob fields were handled by reconstructing the marginal intercept-mixture EX probability from the same chain, not substituting prior weights. A separate native Onco run was used for the exnexstan cross-check. bhmbasket's JAGS model is unchanged, with tau lower bound .001 versus Onco's zero. See code/SOURCE.md and runs/4/MODEL_MAPPING.md for exact adaptations.

## Outstanding limitations

Nine paper comparisons remain unresolved; two agreeing implementations do not erase those differences. Original centered exnexstan runs retain divergent transitions, so confirming the generated-quantity defect is not a clean sampling certificate. Continuous ordinary BHM validation does not fill the normal EXNEX implementation gap or establish identical priors across packages.

Existing survival validation belongs to SURV_EXNEX, not the deferred binary BHM_EXNEX register entry. The older survival 'not run' description is superseded by later repository evidence. Survival OC remains deferred. Decisions about Family B, ranking and register readiness are left to maintainers. No upstream author was contacted, no package snapshot/shared checklist/platform register was edited, and neither Rockfish nor the complete repository test suite was run.

Local versions and diagnostics are in runs/6. Original repository baseline descriptions and package provenance are archived under code/jiayue_validation/reference/.
