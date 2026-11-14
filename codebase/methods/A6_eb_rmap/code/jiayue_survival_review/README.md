# A6 — EB-rMAP: survival validation evidence

Prepared for maintainer review on 2026-11-14. **The requested survival validation (T3-5) is complete for the specified exponential TTE example and simulation.** Overall A6 status remains partially validated; this submission updates survival only.

EB-rMAP chooses the vague-component weight from current data using a prior-predictive p-value and a 0.01 weight grid. Reference: Zhang et al. (2023), Pharmaceutical Statistics 22:846–860, DOI 10.1002/pst.2315.

## Requested scope and completed work

The original survival task requests the authors' vignettes/TTE.Rmd and 03-Sim_TTE.R, the script's fixed seeds, and comparison with Table 4 at gamma=.75, assessed at Monte Carlo precision.

| Requirement | Evidence | Result |
|---|---|---|
| Run authors' TTE vignette | code/survival_validation/runs/example; results; CHECK.md | Completed: nine historical studies, current 32 events / 117.6 exposure-years. Recomputed vague weight .49 at gamma=.9 versus vignette text/fixed posterior weight .50; both analyses retained and distinguished |
| Run authors' specified simulation with fixed seeds | runs/4; code/survival_validation/runs and results | Completed: seed=s+712, 1000 historical fits, five current hazards, 1000 cases per hazard, four methods: 5000 current cases / 20000 method cases |
| Compare with paper Table 4, gamma=.75 | code/survival_validation/paper_comparison | Completed: 60/60 cells within documented descriptive MCSE/rounding tolerances. Maximum absolute differences: PoS .003; absolute Bias×1000 .3; MSE×1000 .1 |

## Run and inspect

From the repository root:

    Rscript codebase/methods/A6_eb_rmap/runs/4/run.R

A Python-only entry point for the same saved-evidence audit is also provided:

    python3 codebase/methods/A6_eb_rmap/code/jiayue_survival_review/run_all.py

These extract frozen caches, verify file/source hashes and saved checks, and rebuild Table 4 comparisons. They do not regenerate the full simulation or historical MCMC. For independent mathematical replay with installed R dependencies, use the R entry with --replay. Full refit instructions, versions, seeds and recorded diagnostics are in code/survival_validation/README.md and results/sessionInfo.txt. Large historical MCMC draws and full EM candidate trajectories remain outside this lightweight package.

## Evidence and interpretation

The shared Gamma-Poisson implementation was checked against independent base-R negative-binomial prediction and conjugate posterior formulas. Saved evidence includes 514 original grid checks, 514 corrected-wrapper checks, 108 posterior checks, 27 unit-conversion checks, 5000 simulation weight checks, 20000 posterior-sampling checks and 20 conditional-decision checks. These support the requested survival validation; they do not add a separate count deliverable.

Table 4 assessment uses 3×MCSE plus two rounding half-units because local paper-style results are rounded. It was performed after reading the paper table and is descriptive, not preregistered or a proof of exact numerical identity. Paper transcription and access provenance are retained in the supplied module; this packaging audit did not independently re-access the publisher table or rerun all simulations.

The original package's vague-Gamma rate≠1 defect is explicitly retained. The requested example and paper simulation use rate=1 and do not trigger it; a separate local corrected wrapper is documented, without modifying upstream code. The example .49/.50 discrepancy is disclosed rather than forced to agree. Original warnings and the selected refinement of historical fit 691 are preserved; final saved divergence indicators total zero, but thinned diagnostics cannot certify unsaved transitions.

## Scope boundary

Table 6, new PWE/Weibull models, platform integration and Rockfish execution were not requested in the original survival task and are not prerequisites for this submission. They are not added as survival TODOs. This submission makes no completion claim for those activities or for the other A6 endpoints.

## Submission scope

Changes are limited to A6 survival evidence and metadata. Existing binary/continuous assessments and method documentation are retained. Original validation logs and source snapshots retain their original language; this reviewer guide, status updates and PR are in English. No shared checklist, package snapshot, engine or register is edited.
