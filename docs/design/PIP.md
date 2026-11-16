# PIP: mixture prior against prior-data conflict (register PIP 1.0, review row B12)

2026-11-15 · Sijia Zhu (with Claude) · engine `engines/R/29_engine_pip.R` · tests `engines/tests/testthat/test-pip.R`,
`tests/test_pip.py` · method folder `codebase/methods/B12_pip/`

## Model

Egidi, Pauli & Torelli (2022, Can J Stat 50:491–510) put a two-component mixture prior on a parameter,

    pi(theta) = (1 - psi) p(theta) + psi q(theta),

with p informative and q weak, and choose psi from the data: psi is the smallest value whose prior-predictive conflict
p-value reaches a threshold alpha (their Eq. 6). The WOW project used it as a borrowing comparator for a control arm, and
the platform follows that use:

| | binary | continuous (arm sd known) |
|---|---|---|
| informative p | pooled historical posterior Beta(a + Σx_h, b + Σ(n_h − x_h)) under the plan's control vague prior Beta(a, b) | pooled historical posterior under the control vague prior (the FULL_POOL control prior, `pp_fixed_normal_prior` with a0 = 1) |
| weak q | the control vague prior | the control vague prior |
| statistic | current control count x_c | current control mean, se = sd / √n |
| prior predictive m | (1 − psi) BetaBin(n_c; p) + psi BetaBin(n_c; q) | (1 − psi) N(m_p, s_p² + se²) + psi N(m_q, s_q² + se²) |
| p-value | Σ m(k) over k with m(k) ≤ m(x_c), exact | P(m(Y) ≤ m(ȳ_c)), exact by root finding + mixture CDF |
| grid | psi = 0, 0.02, …, 1 (WOW binary) | 0, 0.01, …, 1 (WOW normal) |

The posterior is the conjugate update of the mixture. psi = 0 is full pooling and psi = 1 is no borrowing; if no grid
value reaches alpha, psi = 1 with a warning. The reported weight is 1 − psi (`pip_informative_weight`), the prior weight
of the informative component, which is chosen from the current data; the posterior weight of that component is in
`conflict_diagnostics.posterior_informative_weight`.

## Defaults and why

- `alpha` 0.05: the paper's Section 4 and the WOW code.
- `psi_step` 0.02 (binary) / 0.01 (continuous): the WOW code. With step 0.02, 24/30 against 20/80 gives psi = 0.24,
  the exact-rule value in `codebase/methods/B12_pip/runs/2`.
- Weak component = the plan's control vague prior, not a separate parameter: the WOW binary code uses Beta(1, 1), which is
  the platform default. A more diffuse vague prior borrows less at the same psi; the prompt asks the agent to say so.
- Selection rule = the paper's Eq. 6 (smallest psi with p ≥ alpha). The authors' supplement code instead takes, among the
  passing psi, the one with the smallest p; the two agree whenever p(psi) is non-decreasing, which the tests check for
  every binary outcome on 0..30 (and which the WOW code relies on).

## What is checked

- Binary: runs/1–2 values (psi 0 and 0.24); the p-value against an independent numerical-integration prior predictive
  (1e-8); monotonicity of p(psi); psi = 0 / 1 equal PP_FIXED a0 = 1 / a0 = 0 to 1e-10; several historical studies are
  pooled; bad parameters are refused; the dispatcher produces the comparison block and decision probabilities (P(p_t > p_c)
  within Monte Carlo error of the exact 0.7461).
- Continuous: the p-value equals the authors' closed form (priorconflictcheck.R) to 1e-10 when both components share a
  centre; the runs/3 setting gives psi 0.05; psi = 0 / 1 equal the normal power prior with a0 = 1 / 0 to 1e-10.
- Python: register defaults and refusals; both endpoints through `run_plan` with result-schema validation.
- Paper: `codebase/methods/B12_pip/runs/5–8` reproduce Sections 3.8 and 4.1–4.3 with the authors' code; the bioassay psi
  values are not reproducible even with that code (runs/6/CHECK.md).

## Not done

- The paper's regression setting (mixture prior on one regression coefficient): the platform has no regression endpoint.
- Survival: not defined in the paper.
- Operating characteristics: psi depends on the current data, so type I error and power need the simulator; PIP runs
  through `run_configuration`, so a configuration can be added to `scripts/make_oc_grid.py`.
- The agent benchmark was not re-run with planning-v0.9 (it needs a Claude login).
