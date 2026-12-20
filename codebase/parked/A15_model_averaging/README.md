Parked 2026-12-20: Steve decided not to do this row (neither the hdbayes ensemble nor Schwartz et al.'s SPx), in his words "这个不要做了，直接扔掉". The folder is kept here as it was in `codebase/methods/`; see `codebase/parked/README.md`.

# A15 — hdbayes ensemble: binary, continuous and PWE validation

Completed locally 2026-11-18; **submitted for maintainer review on 2026-11-19**. Overall scope is **partially validated**: the required binary execution/reference checks and the new Gaussian/PWE checks below are complete; this is not validation of every supported model or the separate SPx method.

## Completed work

| Requirement | Evidence | Result |
|---|---|---|
| Original binary smoke Part 2: five native hdbayes models, stacking, pseudo-BMA+, treatment ensemble | smoke_result.json; code/jiayue_validation/fits.csv | Original script status ok; required data/settings unchanged; short BHM fit retains one divergence |
| Binary exact LOO versus native ensemble path | code/jiayue_validation/{exact_loo,comparisons}.csv | 7/7 numerical checks pass at original tolerances |
| Gaussian continuous extension | same tables, endpoint continuous | 7/7 numerical checks pass; independent normal-coefficient/log-variance integration |
| PWE survival extension | same tables, endpoint pwe | 7/7 numerical checks pass; independent log-hazard integration; one log-likelihood column per current subject |
| Mixture sampling correctness | code/jiayue_validation/{ensembles,ensemble_cdf_checks}.csv | 18/18 mean checks and 27/27 empirical-mixture CDF checks pass |
| Sampler, PSIS and likelihood diagnostics | fits.csv, comparisons.csv, loglik_checks.csv | Nine main fits have R-hat<1.01, bulk ESS>=400, no divergences/depth hits; 9/9 Pareto-k and 9/9 likelihood checks pass |
| Portable rerun | fits.csv replay rows | All nine main fits rerun; native draws match exactly in this environment |
| Separate SPx source finding | code/journal_supplement/SOURCE.md | Official author ZIP obtained and inspected; unmodified core excerpt saved; SPx inference results excluded from this submission |

## Original binary task

The unchanged repository `smoke_test.R` uses current control 13/30, treatment 18/30 and historical studies 20/80, 15/60 and 25/90. Five fits: glm.post, glm.pp(a0=0.5), glm.pp(a0=1), glm.bhm and default glm.commensurate, formula y~treat, get.loglik=TRUE, seed 20261019, two chains with 500 warmup plus 1000 draws. Stacking and pseudo-BMA+ ran, followed by sample.ensemble for the treatment log-odds ratio. The root result is the actual unedited smoke output. Its loo-layer Part 1 is not misrepresented as hdbayes validation. Individual smoke-fit elapsed times were not captured and are blank, rather than invented.

All five short-smoke maximum R-hats are below 1.01, but BHM has **one divergence**. The short smoke certifies execution, not fully qualified BHM inference. The separate exact-reference models below have clean recorded diagnostics. The original smoke settings/results were not retuned or overwritten to remove the warning.

For the required numerical check, fit intercept-only glm.post and glm.pp(a0=0.5,1), current 13/30 and pooled history 60/230, seed 20261019, **four chains x 5000 post-warmup draws** (1000 warmup), adapt_delta=.99, max_treedepth=12. Use the actual coefficient prior N(0,10^2), not a substituted Beta prior. Exact LOO predictions are ratios of one-dimensional likelihood/prior integrals. The three criteria are unchanged: per-model elpd difference<=0.05, pseudo-BMA weight difference<=0.01, and stacking objective difference<=0.001. Compare stacking objectives on the EXACT LOO matrix, not equality of weight vectors.

## Continuous extension

A fixed small dataset has 12 current and 16 historical continuous responses (stored once in continuous_input.csv). Fit intercept-only Gaussian glm.post and glm.pp(a0=0.5,1), coefficient N(0,10^2), dispersion phi~half-Normal(0,10). In this package phi is **variance**, not SD. The independent calculation integrates the normal coefficient analytically conditional on phi, then integrates log(phi) numerically including its Jacobian. Ratios of normalizing integrals give exact leave-one-current-subject-out predictive densities. Independent moments are also retained. This validates the declared native priors, not a different paper's variance convention.

## PWE extension

Twelve current and twelve historical event/right-censoring records are stored once in pwe_input.csv. Breaks are [0,2,4,8], with no regression covariates. Fit pwe.post and pwe.pp(a0=0.5,1), independent half-Normal(0,10) priors on the three baseline hazards. These priors are **not Gamma conjugate**: the reference integrates each log hazard independently under its real half-normal prior. Each subject contributes event log hazard minus cumulative exposure hazard; current likelihood columns are independently reconstructed and checked. Removing one subject means removing all that subject's exposure/event contributions.

The common ensemble quantity is survival at time 5, exp(-2*lambda1-2*lambda2-lambda3), not an AFT coefficient mixed with a log hazard ratio. Its independent moments are products of interval normalizing-integral ratios.

The continuous/PWE extensions use the same 4x5000 sampling plan and numerical criteria as the binary reference check, specified before examining their results. Independent reference log predictions agree across quadrature tolerances 1e-10 and 1e-8 to better than 1e-8. Domain limits and likelihood/normalization terms are explicit in reference.R.

## What the ensemble checks establish

Each endpoint uses stacking, pseudo-BMA and pseudo-BMA+ and native sample.ensemble. The sampled quantities are response probability (binary), response mean (continuous), and survival at 5 (PWE). Check the ensemble sample mean against the weighted finite-draw means, and those means against independent posterior-moment integration with the SAME recorded weights. This conditions on the computed weights; it is not an independent validation of all Bayesian-bootstrap theory.

Check empirical mixture CDFs at the 10th, 50th and 90th mixture quantiles. Monte Carlo bounds account conservatively for sample.ensemble's shared permutation, without-replacement component selection and multinomial component counts. Weighted component-MCMC mean comparisons use a conservative sum of weighted MCSEs, allowing dependence from shared seeds. Pseudo-BMA+ bootstrap randomness is fixed by seed 20261019. The short-smoke treatment-mean check is supplementary and uses its reported ensemble SD as an approximate MCSE scale.

The native compute.ensemble.weights path omits r_eff when calling loo; that behavior is retained and disclosed. PSIS checks use maximum Pareto-k<0.7; all pass here. Stacking optimization for the independent exact LOO matrix uses loo itself, so the comparison checks the hdbayes/PSIS path, not a second independently implemented optimizer. BMA/bridge sampling is not part of this requested validation. Prediction-based weights are not interpreted as posterior probabilities that models are true, or as guarantees of clinical error-rate control.

## Compatibility and retained attempts

The first intercept-only GLM failed before sampling: a length-one Stan prior vector was serialized as a scalar. A temporary wrapper trace sets a one-dimensional array attribute on mean_beta and sd_beta only. It changes no numerical values, likelihoods, priors or Stan code. The completed checks therefore include this disclosed serialization workaround; they do not claim unmodified intercept-only wrapper compatibility in this environment.

fits.csv has **24 execution rows**: five original smoke fits, one failed initialization, nine completed reference fits and nine portable-run replays. Identical replay posterior/diagnostic summaries reference the original fit row rather than duplicate them. Raw local draws were compared exactly for replay verification. No additional MCMC fit was hidden or discarded from this count.

## Inspect or reproduce

Audit saved evidence, without new sampling:

```sh
python3 codebase/methods/A15_model_averaging/code/jiayue_validation/verify.py
```

With installed hdbayes 0.2.0, loo 2.10.1, posterior, jsonlite, survival and CmdStan 2.40.0 available to R, run the nine reference fits and all numerical/ensemble checks into an empty directory outside the checkout:

```sh
Rscript codebase/methods/A15_model_averaging/code/jiayue_validation/run.R /absolute/path/to/new-output
```

The package model cache and compiler must be usable/writable. Use environment variables/library configuration appropriate to the execution machine; no packages are installed by the runner. Raw draws and chain folders produced in the external output directory are for local auditing and are not submission files. Recompute saved-reference checks on those local fits with reference.R and the same output directory if needed.

The original five-model smoke is existing repository code and is referenced rather than recopied:

```sh
Rscript codebase/methods/A15_model_averaging/smoke_test.R
```

Exact replay depends on environment; new runs should be assessed with the declared numerical and sampler criteria. The saved Python audit checks file integrity, table identities and comparison arithmetic; it does not regenerate independent quadrature or MCMC diagnostics from raw draws. Those are provided by the fresh runner.

## Remaining boundaries

Not this method: `codebase/packages/psioda_BMA_basket` (Psioda et al., "Bayesian adaptive basket trial design using model
averaging") averages over partitions of baskets into exchangeable groups, which is closer to MEM (A12, parked) than to
averaging over borrowing priors; `codebase/packages/INDEX.csv` still files it under A15.

AFT and cure-PWE interfaces and generated quantities were inspected, not numerically validated. AFT outputs event records then censoring records; cross-family stacking requires explicit alignment of subject columns. PWE and AFT coefficients must not be treated as interchangeable treatment effects. Cure-PWE adds a cure-fraction parameter and needs its own reference. PWE was selected for this extension; no all-survival-family claim is made.

The proposed E1684/E1690 vignette-weight replay in the existing runs index has not been performed here; no printed-vignette or paper-table reproduction is claimed. SPx source is now obtained; SPx fitting and paper-table reproduction are outside this submission. Decisions on A15a/A15b, platform adoption, and a methods.yaml entry belong to the maintainer. The platform registry is unchanged; this evidence is submitted on a separate review branch.

All submitted evidence is under A15, uses consolidated tables, references existing sources by commit/version and excludes chain files, workspaces, caches, intermediate versions, logs and installed-package documentation. The hash manifest excludes every README.md and status.json, plus itself, and verify.py also leaves out the folder's older
HYPERPARAMS.md, METADATA.md and smoke_test.R, so explanatory metadata can be edited independently.
