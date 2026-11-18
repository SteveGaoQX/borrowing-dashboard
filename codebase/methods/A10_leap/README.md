# A10 — LEAP: binary/continuous validation and survival source finding

Submitted 2026-11-16; reviewed and merged 2026-11-18 (PR 4). Overall status: **partially validated**.

LEAP models historical subjects using latent classes; the exchangeable class shares regression parameters with the current trial. This submission uses the authors’ `hdbayes::glm.leap` 0.2.0, with covariates. No-covariate i.i.d. Bernoulli configurations remain outside the supported boundary.

## Requested checks

| Request | Evidence | Result |
|---|---|---|
| Run unchanged native binary smoke | smoke_result.json | Completed; status `ok` |
| Near-one LEAP versus full pooling; near-zero versus no borrowing | code/jiayue_validation/fits.csv and comparisons.csv | All six coefficient checks pass within three combined MCSE |
| Run and validate continuous Gaussian LEAP | code/jiayue_validation/continuous_*.csv | Five fits; eight limit checks and eight independent-reference checks pass |
| Obtain executable 2025 sLEAP code and compare with pwe.leap if runnable | code/jiayue_validation/survival_sources.csv | Executable source **not found in checked public sources**; comparison **not run**; further search deferred by user on 2026-11-16 |

The publisher supplement was obtained; it contains PDF/TEX material only. This finding does not establish that author code does not exist. No formula-based replacement is presented as the authors’ code. Survival is not validated. Count, broader recovery simulations, paper-table reproduction, AFT/cure-PWE and platform integration are outside this submission.

## Review at merge (2026-11-18)

Both runners were rerun unchanged on Rockfish (Slurm job 33212764, R 4.4.1, hdbayes 0.2.0, CmdStan 2.40.0, 9 min 39 s): binary 6/6 and continuous 16/16 checks pass, and the 45 posterior means agree with the saved tables within 1.02 Monte Carlo standard errors (`code/review_2026-11-18/rockfish_rerun_vs_saved.csv`). `code/review_2026-11-18/independent_checks.R` recomputes, in base R without hdbayes or Stan, the two reference models (full pooling, no borrowing) and the unrestricted LEAP posterior (adaptive Metropolis on the posterior written from Alt et al. 2024); 23 quantities agree within 2.04 standard errors (`independent_checks.csv`). Survival (`pwe.leap`) has not been run and is an open to-do in `status.json`, as are repeated simulations.

## What the binary checks establish

The data reproduce the repository smoke DGP and random-number order: seed 20261019, current 30 control plus 30 treated, historical 230 controls, continuous covariate x, and an intercept shift of +1.5 for a simulated subset of historical subjects. K=2, Dirichlet concentrations (1,1), coefficients N(0,10²). These are smoke/relationship checks, not parameter-recovery certification.

The original short smoke uses two chains with 500 warmup and 500 sampling iterations per chain. Its R-hat warning is retained in the result; an extended run uses the same data/model/prior with four chains, 2000 warmup and 8000 sampling iterations, adapt_delta=.99 and depth limit 12. Extended diagnostics pass. Posterior gamma is not expected to equal the realized latent fraction exactly in one small sample; the observed treatment estimate is retained without tuning it toward its generating value.

The limit fits use four chains, 2000 warmup and 4000 sampling iterations per chain, adapt_delta=.99 and depth limit 12. LEAP gamma bounds are [.999,1] and [0,.001]; reference models are `glm.pp(a0.vals=1)` and `glm.post`, with matching coefficient priors. Equal bounds at one are unsuitable for this package’s logit/truncated-Beta parameterization, so the requested bounded alternative is used. Tolerance is `3 * sqrt(MCSE_LEAP² + MCSE_reference²)` for intercept, treat and x, with selected-parameter R-hat <1.01 and bulk ESS >=400. These are relations between native models in the same package, not an independent implementation proof.

## Continuous validation added 2026-11-16

A separate Gaussian example uses seed 20261116, current 50 control plus 50 treated, 200 historical controls, x~N(0,1), mean -1+.8*x+.5*treat, response SD 1, and a simulated 30% historical intercept shift of +2. The realized data and class indicators are saved once in `continuous_input.csv`. These are local validation data, not a paper-table reproduction or a 200-replicate recovery experiment.

Five native fits are each recorded in one row of `continuous_fits.csv`: unrestricted LEAP, near-one LEAP, near-zero LEAP, full pooling and no borrowing. All use Gaussian identity link, beta~N(0,10²), variance phi~half-Normal(0,10), four chains, 2000 warmup and 4000 sampling iterations per chain, adapt_delta=.99, and depth limit 12. The package's dispersion parameter is **variance**, not residual SD. Bounds and seeds are in the table. All five final native fits pass convergence and sampler criteria. The unrestricted posterior gamma and treatment estimate are reported as obtained; a single fitted example does not certify parameter recovery.

Eight limit checks compare intercept, treatment, x and variance using three combined MCSE. An independent reference integrates beta analytically under its proper normal prior, then integrates log(phi) by deterministic one-dimensional quadrature with the half-normal prior on phi and the change-of-variable Jacobian. Eight additional checks compare native full-pooling/no-borrowing posterior means against this reference, using three native MCSE plus a numerical-integration allowance. `continuous_quadrature.csv` records reference means and stability under two integration tolerances; `continuous_comparisons.csv` records all 16 checks. The reference independently checks the regression models anchoring the LEAP limits; it is not a second unrestricted-mixture implementation.

Four transient zero-scale candidate rejections were reported across the unrestricted, near-zero and full-pooling fits; the counts are recorded per fit and final diagnostics pass. These messages are documented rather than submitted as logs. Raw chains and logs remain local. Exact numbers and durations are retained in the table rather than duplicated here.

Fresh continuous sampling and reference calculation, with the pinned installed dependencies and an empty output directory:

```sh
Rscript codebase/methods/A10_leap/code/jiayue_validation/run_continuous.R /absolute/path/to/new-continuous-output
```

## Inspect or reproduce

From the repository root, audit the saved evidence without new sampling:

```sh
python3 codebase/methods/A10_leap/code/jiayue_validation/verify.py
```

For fresh sampling, make the already installed hdbayes 0.2.0 and CmdStan 2.40.0 available to Rscript. Set `CMDSTAN` if necessary. Run the following with an empty output directory outside the checkout:

```sh
Rscript codebase/methods/A10_leap/code/jiayue_validation/run.R /absolute/path/to/new-output
```

The runner calls native package functions and captures diagnostics at the draw-renaming boundary without changing likelihoods or priors. It does not install packages. hdbayes’s model cache and CmdStan must be writable. Exact numerical replay can depend on compiler/platform; assess fresh runs with the stated MCSE and diagnostic criteria. The repository smoke can also be run using its existing `smoke_test.R`; it is referenced rather than copied or modified.

## Compact evidence layout

`input.csv` stores data once. `fits.csv` records each execution/repetition in one row: five initial fits, their five diagnostic replays, one extended fit and the unchanged repository smoke. Identical posterior summaries in diagnostic replays reference the initial fit ID; the original repository smoke row references the required `smoke_result.json`. `comparisons.csv` references fit IDs instead of duplicating posterior means. Missing diagnostics on initial executions are explicit; captured replay diagnostics and exact-draw agreement are recorded separately. All reported elapsed times are wall times in seconds.

The continuous tables use the same row-per-fit convention and have no per-fit output folders. All newly submitted numerical evidence uses tables, with no per-fit folders. Existing repository files and installed package sources are referenced by path and commit/version in `code/SOURCE.md`. Raw chains, redundant formats, intermediate versions, caches and logs remain local and are excluded from GitHub. Accordingly, the saved audit verifies retained summaries and arithmetic; it does not independently recompute posterior diagnostics from raw chains. Fresh sampling is provided for that purpose.

`MANIFEST_SHA256.json` covers immutable evidence and the audit/runner only. It excludes **every README.md and status.json**, including future metadata edits, and itself. Audit output is printed, not committed as another result file. All changes are under A10; the src maintainer owns the separate platform boundary/registration task.
