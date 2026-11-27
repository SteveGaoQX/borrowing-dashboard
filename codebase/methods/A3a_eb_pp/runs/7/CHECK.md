# A3a: survival reference validation

Generated: 2026-11-07 23:57:51 UTC

Reproduce from the repository root:

    Rscript codebase/methods/A3a_eb_pp/run_validation.R --reps 5000 --draws 2048

Reference tests must pass before outputs are saved. OC results describe performance; they do not certify nominal type I error control.

See input.json, params.json, expected.json and actual.json for scope, versions, tolerances and numerical evidence.

## Recorded outcome

Passed reference assertions: 33.

Focused R regression checks: 544 assertions passed, no failures/errors/skips. Python integration: 3 tests passed. See [integration and regression record](integration_checks.json) for commands, versions, source fingerprints and broader-suite limitations.

The recorded run used the original combined normal and survival validation script; the current reproduction command runs the survival portion only. Source fingerprints in the historical integration record describe the original run.

The engine file was renamed to `engines/R/30_engine_eb_pp_survival.R` when PR 11 was merged (2026-11-27; number 29 is the PIP
engine's). Its content is unchanged: the sha256 recorded in `integration_checks.json` under the old name still matches.
