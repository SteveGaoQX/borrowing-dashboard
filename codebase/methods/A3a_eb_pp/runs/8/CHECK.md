# A3a: survival operating characteristics

Generated: 2026-11-07 23:56:01 UTC

Reproduce from the repository root:

    Rscript codebase/methods/A3a_eb_pp/run_validation.R --reps 5000 --draws 2048

Reference tests must pass before outputs are saved. OC results describe performance; they do not certify nominal type I error control.

See input.json, params.json, expected.json and actual.json for scope, versions, tolerances and numerical evidence.

## Recorded outcome

8 scenarios, 5000 replicates each, with EB, no borrowing and full pooling. All saved estimates and discounts were checked to be finite, with no missing decisions.

The recorded run used the original combined normal and survival validation script; the current reproduction command runs the survival portion only. Source fingerprints in the historical integration record describe the original run.

Scope: one time interval (exponential hazards), the Combined discount only, at most 2 historical studies, 60 patients per
current arm and 120 per historical study, initial prior Gamma(1, 10) (its mean equals the true control hazard 0.1).
`replicates.rds` (the per-replicate rows, 1.1 MB) is not kept in the repository: `Rscript codebase/methods/A3a_eb_pp/run_validation.R`
writes it again in about 5 minutes; `summary.csv` and `actual.json` hold the results.
