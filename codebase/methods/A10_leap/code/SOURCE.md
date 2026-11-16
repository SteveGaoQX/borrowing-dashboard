# A10 source references and local changes

Repository baseline: `SteveGaoQX/borrowing-dashboard` commit `d21ccd60615657a3fed73bf8c6086b6ca0add054`.

Existing files are used by reference and are not copied into the validation directory:

- `codebase/methods/A10_leap/smoke_test.R` (blob `bbdbdacd249edcce78941829ddc7e3d82f6edf84`) and `codebase/smoke_env.R` (blob `6671d2c86cd52dbe33ab1aefa57a561d18c374b3`), at the baseline commit. The unchanged smoke generated the submitted root `smoke_result.json`.
- `codebase/packages/hdbayes/`, version 0.2.0. Existing `SOURCE.json` pins upstream `ethan-alt/hdbayes` commit `c2454d671eb6b9c44c854312687933e61e8fc6dd`. This is the repository snapshot reference; the actual installed package is recorded by version, not asserted to have a verified Git commit.
- Existing package model paths: `codebase/packages/hdbayes/src/stan/glm_leap.stan`, `glm_pp.stan`, `glm_post.stan`; existing method guidance: `codebase/methods/A10_leap/HYPERPARAMS.md`. No package source or installed DESCRIPTION/LICENSE/NAMESPACE is recopied.

New local work by Jiayue: a native-package validation runner, compact CSV evidence tables, source-acquisition record and saved-evidence audit. The seed and simulated-data generation order match the existing smoke. Native functions are called without patching priors, likelihoods or sampler settings; diagnostics are captured by observing `hdbayes:::rename.params`. Five diagnostic replays reproduced the initial saved draws exactly. This is an empirical same-environment replay record, not proof of cross-platform bit identity.

Execution versions and the SDK workaround are in `jiayue_validation/environment.json`; this is a compact execution record, not a copy of installed-package documentation. The new compact runner implements the final equivalent calls in a single output directory; it was syntax-checked during packaging, without another MCMC run. The submitted numbers come from the completed 2026-11-15 executions, not from an unexecuted claim of fresh sampling.

Survival acquisition provenance is stored once in `jiayue_validation/survival_sources.csv`. No publisher PDF/TEX, alternative power-prior model or reconstructed sLEAP implementation is committed. Existing platform and generated checklist files are unchanged.

Continuous extension (2026-11-16): native Gaussian `glm.leap`, `glm.pp` and `glm.post` fits with matching proper priors. The independent reference in `jiayue_validation/run_continuous.R` analytically integrates normal regression coefficients conditional on variance and numerically integrates variance on the log scale. This calculation uses the Gaussian likelihood and priors, not hdbayes draw summaries. It accounts for the model's `normal(y | X beta, sqrt(phi))` convention. The packaged runner changes only library/output setup and retention compared with the executed local wrapper; final MCMC and quadrature results were actually run before submission. Local setup paths, raw chains and logs are excluded.

The continuous variance prior follows native hdbayes 0.2.0: half-normal on variance phi. The 2024 paper normal example uses a half-normal prior on residual SD; this validation does not claim reproduction of that paper prior or its clinical table.
