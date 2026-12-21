# Parameter guide: what each parameter accepts and does

2026-11-18. The Plan page shows, for every method of a plan, each parameter with the value this plan uses, the range the
register accepts, the default, and one or two sentences on what the parameter does. The program builds it from the
method register; no model is involved and no plan is changed.

## Why

A plan that leaves a required value open (the SAM margin, a fixed a0) only asked the analyst for "the value". The
analyst could not see from the plan which values are allowed or what a larger or smaller one would do. The guide puts
that next to the question, and next to every other parameter the plan sets or leaves at its default.

## Where the pieces are

| Piece | Place |
|---|---|
| The sentences | `param_guide:` in each ready method of `src/dynborrow/register/methods.yaml` (`Method.param_guide`) |
| Ranges and defaults | the method's parameter schema for the dataset's endpoint (`params_schema`, `params_schema_by_endpoint`) |
| The rows of a plan | `dynborrow.param_guide.parameter_guide(plan, dataset, register)` |
| The card | Plan page, between the plan preview and the lists (`param_guide_card` in `app/app.py`) |
| The engine runs behind the sentences | `scripts/param_guide_checks.py` |

- A row's source is one of: set in the plan, register default, engine default (neither the plan nor the register sets
  it; the value reads "not set" or names the engine's rule, such as 0.2 x the current-control sd for continuous
  PS-SAM), or needs your value.
- A method that the planning agent held back because a required value is missing is not among the plan's
  configurations. The guide finds it through the missing specification (the method id in its field or question) and
  lists it as "not in the plan yet", with the missing parameter marked "needs your value".
- The parameters a plan touches (set, asked for, or in a sensitivity grid) come first; a grid's added values are shown
  with the parameter. A parameter that is "used only when" another setting holds is listed only then.
- Parameters without a sentence are MCMC and numerical-accuracy settings (`mcmc`, `grid_size`, `p_hat_method`,
  `number_mcmc`, `stderr_method`), listed by name only. A test keeps that list to those five: anything that changes the
  model or the borrowing has a sentence, the engine choice included (for NPP with several historical studies the
  BayesPPD engine, with one a0 per study, is a different model from the reference).
- Every value a missing specification asks for is marked, also several for one method, and also a parameter that is
  otherwise listed only under another setting.
- The guide is not part of `Method.doc()`, so `get_method_doc`, the planning prompt and the benchmark rounds are
  unchanged. Whether the agent should read it too is open.

## The sentences are checked against the engines

Every sentence that says which way a parameter moves the borrowing was checked with engine runs: one parameter varied at
a time, on an example where the external controls agree with the current ones and on one where they do not
(`python scripts/param_guide_checks.py --out <dir> --set binary covariate survival`, run on Rockfish on 2026-11-18,
98 of 99 runs ok). Each cell gives the method's own weight and, in brackets, the borrowed fraction on the
scale that is common to all methods (prior ELIR ESS relative to full pooling).

Binary examples (`synthetic_concordant_v1`: current control 10/30 against 90/300 historical; `synthetic_conflict_v1`: 8/30 against 143/300):

| Method | Parameter | Values | data agree: weight (borrowed fraction) | data conflict: weight (borrowed fraction) |
|---|---|---|---|---|
| PP_FIXED | `a0` | 0.25, 0.5, 0.75 | 0.250 (0.25), 0.500 (0.50), 0.750 (0.75) | 0.250 (0.25), 0.500 (0.50), 0.750 (0.75) |
| NPP | `a0_prior` | Beta(1, 5), Beta(1, 1), Beta(5, 1) | 0.191 (0.20), 0.528 (0.53), 0.835 (0.84) | 0.126 (0.13), 0.409 (0.41), 0.827 (0.83) |
| RMAP | `robust_weight` | 0.1, 0.2, 0.5 | 0.900 (0.24), 0.800 (0.20), 0.500 (0.11) | 0.900 (0.20), 0.800 (0.17), 0.500 (0.08) |
| RMAP | `tau_prior` | HalfNormal(0.25), HalfNormal(0.5), HalfNormal(1) | 0.800 (0.27), 0.800 (0.20), 0.800 (0.17) | 0.800 (0.26), 0.800 (0.17), 0.800 (0.15) |
| RMAP | `beta_prior_sd` | 1, 2, 4 | 0.800 (0.21), 0.800 (0.20), 0.800 (0.21) | 0.800 (0.18), 0.800 (0.17), 0.800 (0.17) |
| SAM | `delta` | 0.075, 0.15, 0.225 | 0.512 (0.38), 0.689 (0.58), 0.900 (0.84) | 0.171 (0.07), 0.074 (0.02), 0.059 (0.01) |
| SAM | `prior_odds` | 0.1, 1, 10 | 0.181 (0.08), 0.689 (0.58), 0.957 (0.93) | 0.008 (0.00), 0.074 (0.02), 0.445 (0.31) |
| SAM | `informative_prior` | pooled_beta, map | 0.689 (0.58), 0.701 (0.17) | 0.074 (0.02), 0.071 (0.00) |
| DISCOUNT_PRIOR | `weibull_scale` | 0.07, 0.135, 0.27 | 1.000 (1.00), 1.000 (1.00), 1.000 (1.00) | 0.065 (0.07), 0.009 (0.02), 0.001 (0.01) |
| DISCOUNT_PRIOR | `weibull_shape` | 1.5, 3, 6 | 1.000 (1.00), 1.000 (1.00), 1.000 (1.00) | 0.092 (0.10), 0.009 (0.02), 0.000 (0.03) |
| DISCOUNT_PRIOR | `alpha_max` | 0.5, 1 | 0.500 (0.50), 1.000 (1.00) | 0.005 (0.01), 0.009 (0.02) |
| TEST_THEN_POOL | `alpha_test` | 0.01, 0.05, 0.3 | 1.000 (1.00), 1.000 (1.00), 1.000 (1.00) | 1.000 (1.00), 0.000 (0.00), 0.000 (0.00) |

Participant-level examples (PSCL and PS-SAM, binary; raw control counts `synthetic_pscl_balanced_v1` 17/50 against 123/300 external, `synthetic_pscl_imbalanced_drift_neg_v1` 23/50 against 90/300):

| Method | Parameter | Values | balanced example: weight (borrowed fraction) | imbalance and outcome drift: weight (borrowed fraction) |
|---|---|---|---|---|
| PSCL | `total_borrow` | 20, 40, 60 | 20.000 (–), 40.000 (–), 60.000 (–) | 20.000 (–), 40.000 (–), 60.000 (–) |
| PS_SAM | `delta` | 0.075, 0.15, 0.225 | 0.649 (0.26), 0.917 (0.44), 0.995 (0.51) | 0.133 (0.01), 0.079 (0.01), 0.131 (0.01) |
| PS_SAM | `prior_odds` | 0.1, 1, 10 | 0.525 (0.19), 0.917 (0.44), 0.991 (0.51) | 0.009 (0.00), 0.079 (0.01), 0.462 (0.09) |
| PS_SAM | `trim` | [0.3, 0.7], [0.1, 0.9], [0, 1] | refused, 0.917 (0.44), 0.850 (0.62) | 0.149 (0.00), 0.079 (0.01), 0.079 (0.01) |

Survival example (SURV_EXNEX; the weight is the prior exchangeability probability, the bracket the borrowed fraction):

| Method | Parameter | Values | survival example: weight (borrowed fraction) |
|---|---|---|---|
| SURV_EXNEX | `ex_probability` | 0.2, 0.5, 0.8, 1 | 0.200 (0.04), 0.500 (0.09), 0.800 (0.17), 1.000 (0.24) |
| SURV_EXNEX | `nex_sd` | 0.5, 1, 2 | 0.500 (0.14), 0.500 (0.09), 0.500 (0.09) |

What the runs show, and what the sentences therefore say:

- **PP_FIXED `a0`, NPP `a0_prior`, SAM `prior_odds`, PSCL `total_borrow`**: more borrowing as the value (or the prior
  mass near 1) grows, on both kinds of data. With Beta(5, 1) the NPP keeps borrowing about as much under conflict as
  under agreement: a prior concentrated near 1 outweighs the data.
- **RMAP `robust_weight` and `tau_prior`**: less borrowing as either grows. `beta_prior_sd` changes little and not in
  one direction.
- **SAM and PS-SAM `delta`** is the one parameter that is not monotone. When the data agree a larger delta borrows more.
  When they conflict, the weight is lowest for a delta near the observed difference: the binary SAM example differs by
  0.21, more than every delta tried, so its weight falls as delta grows; the PS-SAM drift example has its lowest weight
  at 0.15 and a higher one at 0.075 and at 0.225. A larger delta makes the likelihood-ratio weight more decisive in
  both directions, and a very small delta pulls the weight towards prior_odds / (1 + prior_odds), which is 1/2 at unit
  odds (checked separately: delta 0.005 gives 0.469 at unit odds and 0.081 at odds 0.1, limit 0.091).
- **SAM `informative_prior`**: at about the same weight the MAP prior borrows much less than the pooled data, because
  it allows heterogeneity between studies. The map values in the table were computed with SAM 1.4's MAP settings
  (tau ~ HalfNormal(0.5), at most 3 components); since SAM 1.5 the MAP prior is the default with two or more historical
  studies and uses tau ~ HalfNormal(1) and at most 4 components, as RMAP.
- **DISCOUNT_PRIOR**: under agreement the weight is 1 whatever the curve; under conflict a larger `weibull_scale` and a
  larger `weibull_shape` both give less weight; `alpha_max` caps it.
- **TEST_THEN_POOL `alpha_test`**: a larger level pools less often; the conflict example pools at 0.01 and not at 0.05.
- **PS-SAM `trim`**: a wider range keeps more external patients and more information (ELIR ESS 133 at [0.1, 0.9], 187 at
  [0, 1] on the balanced example). The one run that is not ok is the engine's refusal of [0.3, 0.7] on that example,
  where no external control has a propensity score inside the range.
- **PSCL `total_borrow`** is its own weight (the common borrowed fraction is not defined for PSCL): the control estimate
  moves towards the external controls as it grows.
- **SURV_EXNEX `ex_probability`**: more borrowing as it grows; 1 is the exchangeable (MAP) analysis. A smaller `nex_sd`
  makes the non-exchangeable component informative around its centre (the MAP mean by default), so the borrowed
  fraction rises at 0.5.
- **COMMENSURATE_SURV `tau_prior`**: on the survival example, Gamma(1, 0.001) (prior mean of tau 1000) gives a control
  RMST posterior sd of 0.36 against 0.96 under Gamma(1, 10) (prior mean 0.1): more weight on a large tau borrows more.

Not checked by a run, stated from the model's definition: COMMENSURATE (`tau_prior`, `tau_fixed`, `drop_external`, the
two vague priors), DISCOUNT_PRIOR `fix_alpha` and `discount_function`, SURV_EXNEX `nex_mean` and `hyperpriors`, RMAP's
continuous-only `robust_mean` and `robust_n`, PSCL `n_strata` and `allocation`. `tests/test_param_guide.py::test_the_stated_directions_hold_on_the_engines` repeats the analytic checks
(PP_FIXED, SAM, TEST_THEN_POOL, DISCOUNT_PRIOR) in the test suite, so a sentence and its engine cannot drift apart
unnoticed.

## Tests

`tests/test_param_guide.py`: every sentence belongs to a real parameter and every required parameter has one; only the
five numerical settings are without one; the guide is not in `doc()`; the wording of values and ranges; the rows of a
gridded compare-all plan, of a plan with a held-back method (three ways the agent writes the field), of the continuous
and survival endpoints; the directions on the engines.
