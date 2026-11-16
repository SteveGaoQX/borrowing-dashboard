# Project Protocol

> Generated automatically by the global `project-protocol-checker` on 2026-10-26T06:03:20+00:00.
> Review the purpose analysis and fill in `Execution rules` with the rules you
> want Codex to apply to this project.

## Protocol status

- Project root: `C:\Users\User\Dropbox\borrowing-dashboard-main`
- Project name: `borrowing-dashboard-main`
- Status: initial evidence-based draft; user review is required
- Safety: generated without copying free-form repository text into instructions

## Project purpose and overall goals

### Inferred purpose

`borrowing-dashboard-main` is an existing project whose detected technical ecosystem is Python. Structural inspection found 3715 project files, including 1528 recognizable source or notebook files. The precise product purpose must be confirmed from project documentation, behavior, and the user's current intent; file structure alone is evidence, not a license to invent requirements.

### Overall goals

1. Keep work aligned with the confirmed problem, users, and intended deliverables.
2. Preserve established behavior and interfaces unless the requested change
   explicitly requires otherwise.
3. Make assumptions and unresolved product questions visible before they drive
   costly or difficult-to-reverse decisions.
4. Maintain or improve the project's verification story through appropriate
   tests, checks, documentation, and review.
5. Update this purpose analysis when reliable project evidence or user direction
   materially changes the project's scope.

### Questions requiring confirmation

- What problem is this project intended to solve?
- Who are its primary users or downstream consumers?
- What outputs or behaviors define success?
- Which constraints, compatibility promises, or non-goals are essential?

## Evidence reviewed

- Files inspected: 3715

### Manifests and build definitions

- `pyproject.toml`
- `codebase/packages/OncoBayes2/Makefile`
- `codebase/packages/RBesT/Makefile`
- `codebase/packages/psborrow2/vignettes/Makefile`

### Documentation and guidance files

- `README.md`
- `benchmark/README.md`
- `codebase/README.md`
- `codebase/methods/A10_leap/README.md`
- `codebase/methods/A11_discount_prior/README.md`
- `codebase/methods/A14_test_then_pool/README.md`
- `codebase/methods/A15_model_averaging/README.md`
- `codebase/methods/A1_pp_fixed/README.md`
- `codebase/methods/A2_npp/README.md`
- `codebase/methods/A3a_eb_pp/README.md`
- `codebase/methods/A3a_eb_pp/code/journal_supplement/Code/README.txt`
- `codebase/methods/A3b_ppp_pp/README.md`
- `codebase/methods/A4_commensurate/README.md`
- `codebase/methods/A5_rmap/README.md`
- `codebase/methods/A6_eb_rmap/README.md`
- `codebase/methods/A7_bhm_exnex/README.md`
- `codebase/methods/A8_elastic_prior/README.md`
- `codebase/methods/A8b_calibrated_pp/README.md`
- `codebase/methods/A8c_sam/README.md`
- `codebase/methods/B10_srec/README.md`
- `codebase/methods/B10_srec/code/Gaochenyin_SelectiveIntegrative-main/README.md`
- `codebase/methods/B12_pip/README.md`
- `codebase/methods/B1_ps_pp/README.md`
- `codebase/methods/B2_pscl/README.md`
- `codebase/methods/B3_pskm/README.md`
- `codebase/methods/B4_ps_sam/README.md`
- `codebase/methods/B5_case_weighted_pp/README.md`
- `codebase/methods/B5_case_weighted_pp/code/supplement_2023-12-31/README.md`
- `codebase/methods/B6_ps_commensurate/README.md`
- `codebase/methods/B8_mem_bart/README.md`
- `codebase/methods/B9_tan_two_step/README.md`
- `codebase/own_projects/README.md`
- `codebase/packages/BayesCTDesign/README.md`
- `codebase/packages/BayesFBHborrow/README.md`
- `codebase/packages/EB_rMAP_scripts/README.md`
- `codebase/packages/EBrmap/README.md`
- `codebase/packages/ElasticIntegrative/README.md`
- `codebase/packages/MEM_Koopmeiners/README.md`
- `codebase/packages/MEM_platform_Kaizer/README.md`
- `codebase/packages/NAPrior/README.md`

### Entrypoints

- `src/dynborrow/app/app.py`

### Tests

- `codebase/own_projects/multi_type_data/R/func/competitors/test_adapters.R`
- `codebase/own_projects/multi_type_data/R/func/competitors/test_build_competitor_data.R`
- `codebase/packages/BayesPPD/tests/testthat.R`
- `codebase/packages/BayesPPD/tests/testthat/df_glm_bern.csv`
- `codebase/packages/BayesPPD/tests/testthat/test_glm_mcmc.R`
- `codebase/packages/BayesPPD/tests/testthat/test_tg_power.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_bias.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_bootFunc.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_cGamma.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_dataInput.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_elasticHTE.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_outcome.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_perturbationEst.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_propensityScore.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_psiEst.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_s3_methods.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_scores.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_sieveEstimator.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_sigma_matrices.R`
- `codebase/packages/ElasticIntegrative/tests/testthat/testthat_utils.R`
- `codebase/packages/OncoBayes2/tests/testthat.R`
- `codebase/packages/OncoBayes2/tests/testthat/helper-fixtures.R`
- `codebase/packages/OncoBayes2/tests/testthat/helper-load_gold.R`
- `codebase/packages/OncoBayes2/tests/testthat/helper-plots.R`
- `codebase/packages/OncoBayes2/tests/testthat/helper-sampling.R`
- `codebase/packages/OncoBayes2/tests/testthat/helper-trial_examples.R`
- `codebase/packages/OncoBayes2/tests/testthat/setup-gold.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-blrm_exnex.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-blrm_trial.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-critical_quantile.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-examples.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-numeric_utils.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-plot_toxicity_curve.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-plot_toxicity_intervals.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-plot_toxicity_intervals_stacked.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-posterior.R`
- `codebase/packages/OncoBayes2/tests/testthat/test-sbc.R`
- `codebase/packages/OncoBayes2/tests/testthat/_snaps/plot_toxicity_intervals_stacked/jagged-edges.svg`
- `codebase/packages/RBesT/tests/testthat.R`
- `codebase/packages/RBesT/tests/testthat/helper-compressed-fixtures.R`

### Automation and operational files

- `.github/workflows/ci.yml`
- `scripts/bootstrap_cloud.sh`
- `scripts/build_checklist.py`
- `scripts/collect_oc.py`
- `scripts/demo_run.py`
- `scripts/make_examples.py`
- `scripts/make_oc_grid.py`
- `scripts/oc_figure.py`
- `scripts/oc_pscl_figure.py`
- `scripts/rescore_benchmark.py`
- `scripts/run_benchmark.py`
- `scripts/run_oc_demo.py`
- `scripts/run_oc_pscl.py`
- `scripts/smoke_agent.py`
- `scripts/smoke_explain.py`
- `scripts/smoke_remote.py`
- `scripts/vendor_cran_tarballs.py`
- `scripts/vendor_packages.py`

## Architecture and working map

### Detected ecosystems

- Primary ecosystem: Python

### Language distribution

- R: 1330 files
- Python: 53 files
- Shell: 53 files
- C++: 45 files
- C/C++ headers: 32 files
- HTML: 14 files
- JavaScript: 1 file

### Top-level directories

- `.claude`
- `.github`
- `benchmark`
- `codebase`
- `docs`
- `engines`
- `examples`
- `local_data`
- `memory`
- `rockfish`
- `scripts`
- `src`
- `tests`

## Goal-alignment checkpoint

Before substantive work, confirm that the requested task:

1. supports the documented purpose or is explicitly authorized as a scope change;
2. respects user-authored execution rules below;
3. preserves important interfaces and data unless change is intentional; and
4. includes verification proportional to the risk of the work.

## Execution rules

<!-- Intentionally left blank for the user. -->
