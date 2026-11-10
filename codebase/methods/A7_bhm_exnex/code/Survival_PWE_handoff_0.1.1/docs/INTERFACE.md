# Local survival-engine handoff

## What to send

Send the delivery ZIP. The main software artifact is survborrowpaper_0.1.1.tar.gz;
source, usage instructions, CSV/envelope/dataset examples, standalone schemas,
validation records and output examples are included for review.

## Input

- IPD CSV: study/time/status, optional id and entry, optional explicitly selected
  arm. One record per subject within study; no silent missing-data deletion.
- dataset.json: version, endpoint and units, target study, CSV reference, column
  mappings, event/censor codes. Relative CSV paths resolve against dataset.json.
- envelope.json: config/config_id/method_id/params, estimand, execution and empty
  decision_rules. Params include time_breaks and hyperpriors. EXNEX requires
  explicit NEX settings. Method IDs are SURV_MAP, SURV_RMAP, SURV_STRAT.

## R interface

    engine_survival_map(dataset, params, estimand, execution, rules=list())
    engine_survival_rmap(dataset, params, estimand, execution, rules=list())
    engine_survival_strat(dataset, params, estimand, execution, rules=list())

This matches the teacher's engine signature. The statistical input/output schema
is deliberately survival-specific. Empty rules are required: this version does
not fit a treatment arm or produce treatment decisions.

## Output

estimates.control_survival and control_event_risk contain rows indexed by time,
with mean, median, sd, credible interval and basis=mcmc. Data selection, actual
settings, target/historical diagnostics, warnings, executed model calls, package
versions, seed, actual retained draw count, hashes and runtime are retained.
Successful envelope runs also write aggregated.csv and optional fit.rds sidecars.

borrowed fraction, prior ELIR information and Box tails are NOT invented. The
borrowing comparison is null; prior_ess is an empty list. EXNEX weight has an
explicit interval-specific definition. MCMC ESS stays in diagnostics and is not
reported as historical prior ESS.

Hashes use documented R serialization plus the CSV SHA256; these are not claimed
to match the dashboard's canonical Python hashing. Runner provenance denotes
local execution, not cluster execution.

## Integration status

Reference read: teacher repository commit
558f009cb89ff85c6b187481eb71a8635034933c. No teacher repository was edited.
The current teacher schemas require binary/two-arm data and reject new survival
fields. Integrating this module will require an explicitly reviewed schema,
register, runner and display extension on the teacher's side. This handoff does
not alter those files. Independent survival schemas are supplied, not patches.

## Statistical boundaries

The supplied core is inherited from the previous reproduction/generalization
work; unchanged code is not proof that every paper detail is correct. STRAT
initial hierarchy and the previous Combined reporting interpretation still need
review. Combined endpoints are excluded from the public result default. The
historical_mean NEX strategy and explicit means are distinguished in settings.
The previous simulations demonstrated efficiency under alignment and incomplete
robustness under conflict; they do not establish universal validity.
