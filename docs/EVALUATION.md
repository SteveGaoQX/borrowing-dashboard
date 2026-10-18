# Evaluation report (living document)

Four layers, kept apart as the brief asks: numerical correctness, operating characteristics, agent reliability, workflow
value. Every number below points at the artefact that produced it. Updated 2026-10-18.

## 1. Numerical correctness (engines)

Reference implementations sit next to the package engines; each `ready` method has a reference check, degenerate-case checks
and a round trip through the Python gates (`src/dynborrow/register/methods.yaml` → `validation_evidence`; tests in `engines/tests/testthat/`).

| Method | Reference | Agreement | Test file |
|---|---|---|---|
| PP_FIXED | closed form (R) vs scipy (Python); BayesPPD fixed a0 | 1e-10; identical posterior parameters | test-pp-fixed-analytic.R, test-package-engines.R |
| NPP | quadrature oracle (one study) vs BayesPPD / NPP samplers | p_c mean within 0.01, a0 mean within 0.03 | test-npp-quadrature.R, test-package-engines.R |
| RMAP | RBesT vignette (8 ankylosing spondylitis placebo arms) | tau 0.387; ESS 35 / 23 / 82; robust ESS 25; P(RD > 0) 0.9915 | test-reference-runs.R |
| SAM | paper formula w = 1/(1+R); conjugate mixture update | 1e-10 (weight), 1e-8 (posterior) | test-package-engines.R |
| PSCL | independent base-R implementation, 18 cases; kernel-density overlap | 1e-12; overlap within 1e-3 | test-pscl.R (418 assertions) |
| TEST_THEN_POOL | prop.test; Newcombe's published example 56/70 vs 48/80 | Wilson 1e-10; Newcombe within 5e-4 | test-test-then-pool.R |
| COMMENSURATE | psborrow2 via CmdStan (Rockfish), concordant + conflicting history; fixed-tau limits | p_c, RD means within 0.01; limits equal pooling / no borrowing | test-commensurate.R (cluster job 32154842) |
| DISCOUNT_PRIOR | bayesDP bdpbinomial (method fixed), 3 histories x 2 discount functions; fixed alpha vs PP_FIXED | p_hat within 0.01, alpha within 0.02; 1e-10 for fixed alpha | test-discount-prior.R |

Suite sizes (2026-10-18): 600 R assertions in CI (Ubuntu, Stan compiled, psborrow2 skipped), 608 on Rockfish (everything),
27 Python tests. CI runs both suites on every push (`.github/workflows/ci.yml`).

Definitions are labelled, never pooled: interval types (equal-tailed credible, Wald, Wilson score, Newcombe hybrid score),
borrowing weights (`a0_fixed`, `a0_posterior_mean`, `rmap_prespecified_informative_weight` vs `rmap_posterior_informative_weight`,
`sam_data_dependent_weight`, `ps_borrow_total`, `pooling_indicator`, `commensurate_tau_posterior_median`, `discount_alpha`), and
prior ESS (`beta_a_plus_b`, `elir`, `moment`, `morita`, `historical_n_pooled`; never averaged across definitions).

## 2. Operating characteristics (simulation)

Simulator: `engines/exec/simulate.R` (one R process per scenario, identical replicate datasets for every configuration).

- **Kickoff demo** (`examples/oc_demo/`, 500 replicates, robust MAP 100): with history 0.20 below the current control rate
  and a one-sided rule P(RD > 0) > 0.975, type I error is 0.03 (no borrowing), 0.92 (pooling), 0.81 (PP a0 = 0.5),
  0.24 (NPP), 0.14 (robust MAP w = 0.2), 0.08 (SAM delta 0.15). Figure: `docs/figures/oc_demo.png`.
- **PSCL** (`examples/oc_demo_pscl/FINDINGS.md`, 1000 replicates x 5 scenarios): unbiased with type I 0.025-0.037 under
  measured imbalance; an outcome drift no covariate explains passes through (type I 0.25 at A = 100).
- **Full grid** (`examples/oc_full/`, task 3.4): 40 scenarios (effect 0 / +0.15; historical shift -0.20 ... +0.20; homogeneous vs
  heterogeneous history; n_c 30 / 60) x 9 configurations x 1000 replicates, run as a Slurm array on Rockfish
  (`rockfish/oc_array.slurm`, job 32160924). Results and figures: `examples/oc_full/grid_v1/` — _pending; filled in when the array finishes_.

## 3. Agent reliability

Benchmark: `benchmark/requests.yaml` (v0.2, 19 annotated requests in four families), scorer `benchmark/score.py`
(deterministic checks: method eligibility, parameter accuracy, missing-information handling, unsupported-request handling,
refusal of outcome-tuned parameters, review questions). Answers are never in the agent's retrieval.

| Round | Date | Backend | Requests | Mean score | Notes |
|---|---|---|---|---|---|
| 1 | 2026-10-17 | Claude Opus 5.5 | 18 | 0.94 (1.00 after fixing two annotation/scorer defects) | `benchmark/runs/20261017T202658-claude/` |
| 2 | 2026-10-18 | Claude Opus 5.5 | 19 | 1.00 in every family; median 45 s, 8 turns | `benchmark/runs/20261018T112131-claude/summary.json` |

**Explanation step** (task 4.9, 2026-10-18): the agent explains an executed run from a `get_results` view and submits the text through a gate that checks every quoted number against the results at its quoted rounding; a rejected submission lists the offending numbers. Live smoke on the conflict example (5 configurations, Claude Opus 5.5): verified on the first attempt, 49 numbers checked, 29 s; the text labelled interval types and weight/ESS definitions and declined to compare them across definitions (`scripts/smoke_explain.py`). Correspondence check (plan vs executed calls): part of every run record.

A clean score on a benchmark we wrote ourselves shows the plumbing works, not that the agent is reliable. The held-out set
(`benchmark/held_out.yaml`: 15 requests — paraphrases, Chinese-language requests, new request types, misleading, unsupported)
is reserved for the final evaluation and is never tuned against. Robustness (task 4.8): engine crash / timeout / missing R /
remote failure fail one configuration and are reported; tool exceptions return to the agent; a failing LLM backend yields an
error trace (`tests/test_robustness.py`). Gemini backend: untested (no key yet).

## 4. Workflow value

Not started. Protocol sketch: three arms (scripted R, manual dashboard, agent-assisted dashboard), the same three tasks
(configure a comparison, add a sensitivity grid, explain a conflict case), timed, with qualified reviewers checking the plan
and the explanation; see `docs/TASKS.md` 5.9 and the question to Prof. Xu on the kickoff deck.

## 5. Open items that change these numbers

Full OC grid results (section 2); held-out benchmark run (section 3); Gemini backend test; workflow pilot (section 4).
