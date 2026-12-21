# How to add a method

A method enters the dashboard in five steps. Nothing is shown to analysts before step 5 is complete, and the register
status moves to `ready` only with the evidence from step 4 written down. `TEST_THEN_POOL` (one file, ~90 lines) is the
simplest worked example; `PSCL` (participant-level data, diagnostics, independent oracle) is the most complete one.

## 0. Decide what you are adding

- **One register entry = one formulation.** A different weighting rule, a different parameterisation, a different
  package with a different likelihood is a separate entry (the register already keeps BayesPPD's independent-a0 NPP
  apart from the common-a0 reference). Name the row of the method × endpoint × code review table (`review_row`).
- Check the brief's scope: binary endpoint, two arms, control-arm borrowing, estimands `p_control` and `risk_difference`.
- Decide the engine: a package (which version, which function), a reference implementation of your own, or both. If a
  package has no tests, you will need an independent oracle (see PSCL's `17_reference_pscl.R`).

## 1. Write the adapter (R)

File: `engines/R/NN_engine_<id>.R`. Signature, always:

```r
engine_<id> <- function(dataset, params, estimand, execution, rules = list())
```

- `dataset` is the validated dataset (`hist_counts(dataset)` gives historical x, n, ids; participant-level records via
  `read_participant_level(dataset)` as in PSCL). `params` are the plan's parameters *after* register defaults.
  `estimand$treatment_prior` and `estimand$control_vague_prior` are Beta(a, b) lists; `execution$seed`, `n_draws`,
  `credible_level`. `rules` are the plan's decision rules.
- Return a list with `estimates`, `decision_probabilities` (or `frequentist_decisions`), `borrowing`, `warnings`, `engine`:
  - Bayesian with a Beta-mixture control posterior: call `assemble_from_control_mixture(w, a, b, dataset, estimand,
    execution, rules)`; its `decision_probabilities` are exact (`decision_probs_beta()`: Beta CDFs and one integral for
    the risk difference, `basis = "exact"`). With posterior draws of the control rate: `assemble_from_control_draws(draws,
    ..., basis = "mcmc", chains = k)` for Markov chains stacked chain by chain, or `basis = "monte_carlo"` for independent
    draws; those probabilities are shares of draws and carry their Monte Carlo SE (`mc_se`). Both fill `estimates` and seed
    the risk-difference draws of the estimate summary from `execution$seed`. Compute a decision probability exactly
    whenever the posterior allows it (Steve, 2026-11-30); keep draws only where it does not.
  - Frequentist: build `frequentist_summary` objects (`estimate`, `se`, `interval{type, level, lower, upper}`, `basis`)
    and put one-sided tests in `frequentist_decisions`; leave `decision_probabilities` empty (see `18_engine_test_then_pool.R`).
  - `borrowing$weight` = `{value, definition, note}` with a `definition` from the result schema's enum. If none fits,
    **extend the enum** (`src/dynborrow/schemas/result.schema.json`) rather than reuse a wrong label. Same for
    `prior_ess[].definition` (report every ESS definition you compute, never one average) and interval `type`.
  - `borrowing$control_prior_mixture` = the **effective control prior** as Beta-mixture components `{weight, a, b,
    component}`: the prior the method applies to the current control data once any data-dependent weight or exponent is
    set (plug-in at the posterior mean for random-a0 engines; pooled-or-not for test-then-pool). The dispatcher derives
    the cross-method comparison block from it (`21_comparison_metrics.R`: ELIR ESS, borrowed fraction on the
    no-borrowing → full-pooling scale, Box's prior-predictive tail). An engine without it is reported as "not comparable"
    on those metrics (the binary commensurate engine today), so provide it whenever a Beta mixture exists (for a continuous
    endpoint a normal mixture `{weight, mean, sd}`, docs/design/CONTINUOUS_ENDPOINT.md).
  - `engine = engine_meta("<name>", "<package>", "<function>")` so the package version lands in provenance.
  - Use `need_package("pkg")` for optional packages; use `set.seed(execution$seed)` before anything stochastic.
- Register the method id in the dispatcher `engines/R/90_run.R` (`switch(cfg$method_id, ...)`; for a continuous engine
  also `CONTINUOUS_METHODS`). The simulation runner (`engines/R/80_simulate.R`, CLI `engines/exec/simulate.R`) sends
  every replicate through `run_configuration()`, so operating characteristics can include the method as soon as the
  dispatcher runs it: add a configuration to the grid generator (`scripts/make_oc_grid.py`, `scripts/make_oc_grid_continuous.py`).

## 2. Describe it in the register (Python reads this; the agent reads this)

`src/dynborrow/register/methods.yaml`: `method_id`, `name`, `family`, `review_row`, `version`, `status`, `endpoints`,
`references`, `model` (what is computed, in one paragraph), `weight_definition`, `ess_definition`, `data_requirements`
(`historical_studies`, `participant_level`), `params_schema` (JSON Schema with defaults — the orchestrator applies them
and the agent reads them), `engines`, `assumptions`, `validation_evidence` (filled in step 4), `support_boundaries`
(what it cannot do, stated plainly), optional `diagnostics_required`. Add a changelog line at the top.

A reference estimator used only by the benchmark drivers (not offered to analysts, such as `ADJ_REG`, docs/design/BENCHMARK_TRACK_P.md)
gets `audience: benchmark`: `MethodRegister()` then skips it, so the dashboard, the agent tools and the gates are unchanged, and
`MethodRegister(include_benchmark=True)` loads it.

Start with `status: validation_pending`. The gates refuse to execute anything that is not `ready` (development runs
can pass `allow_pending=True`, which is recorded in the run record).

## 3. Tell the agent (one line)

`src/dynborrow/agent/prompts/planning_system.md`, section *Method parameters*: the parameters, their defaults, and
anything the agent must not assume. Bump `PROMPT_VERSION` in `src/dynborrow/agent/tools.py` if the behaviour changes.

## 4. Validate, then write the evidence

Tests live in `engines/tests/testthat/test-<id>.R` and `tests/test_<id>.py`. The suite must contain, as applicable:

1. **Reference check**: closed form, quadrature, a published example reproduced with its own seed, or an independent
   re-implementation (prespecified tolerances; Monte Carlo tolerances for samplers).
2. **Degenerate cases**: the parameter value that must reproduce no borrowing, the one that must reproduce full
   pooling, and invalid inputs that must be rejected with a clear message.
3. **Round trip through the Python gates** (`run_plan` → R → result schema validation).
4. For data-dependent weights: a behavioural check (weight falls under conflict, rises under agreement).

Then paste the outcomes into `validation_evidence` (what was compared with what, tolerance, file, date), set
`status: ready`, and add the method to the executable set assertion in `tests/test_schemas_register.py`.

## 5. Run everything before you push

```bash
.venv/bin/pytest -q tests
( cd engines && Rscript -e 'testthat::test_dir("tests/testthat")' )
.venv/bin/python scripts/demo_run.py          # if the example plan should include the method, add it in src/dynborrow/plans.py
```

CI (`.github/workflows/ci.yml`) runs the same two suites on every push to main; pull requests are not run there, so run the full suites on the Mac mini before asking for a merge. Keep `renv.lock` in sync when you add an R package
(`renv::install()` then `renv::snapshot(type = "all")`) and `pyproject.toml` for Python packages.

## Checklist

- [ ] one formulation per entry; `review_row` named
- [ ] adapter returns the common blocks with labelled definitions; dispatcher and simulator wired
- [ ] register entry with `params_schema` defaults and support boundaries
- [ ] prompt line
- [ ] reference check, degenerate cases, round trip, behavioural check
- [ ] `validation_evidence` written; `status: ready`; executable-set test updated
- [ ] both suites green locally and in CI
