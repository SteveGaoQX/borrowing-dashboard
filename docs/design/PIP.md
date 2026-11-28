# PIP: mixture prior against prior-data conflict (register PIP 1.1, review row B12)

2026-11-15 · Sijia Zhu (with Claude); 1.1 on 2026-11-27 after Steve's review of PR 3 (Numerical accuracy, below) · engine `engines/R/29_engine_pip.R` · tests `engines/tests/testthat/test-pip.R`,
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
| p-value | Σ m(k) over k with m(k) ≤ m(x_c), exact (the comparison is made without forming m, see Numerical accuracy) | P(m(Y) ≤ m(ȳ_c)), exact by root finding + mixture CDF; 0 when m(ȳ_c) underflows |
| grid | psi = 0, 0.02, …, 1 (WOW binary) | 0, 0.01, …, 1 (WOW normal) |

The posterior is the conjugate update of the mixture. psi = 0 is full pooling and psi = 1 is no borrowing; if no grid
value reaches alpha, psi = 1 with a warning. The reported weight is 1 − psi (`pip_informative_weight`), the prior weight
of the informative component, which is chosen from the current data; the posterior weight of that component is in
`conflict_diagnostics.posterior_informative_weight`.

## Defaults and why

- `alpha` 0.05: the paper's Section 4 and the WOW code.
- `psi_step` 0.02 (binary) / 0.01 (continuous): the WOW code. With step 0.02, 24/30 against 20/80 gives psi = 0.24,
  the exact-rule value in `codebase/methods/B12_pip/runs/2`. The step is the numerical resolution of psi, not a borrowing
  control: grids of different steps are not nested, so a coarser step does not guarantee less borrowing (same data,
  alpha 0.05: step 0.07 gives psi 0.28, step 0.08 gives 0.24).
- Weak component = the plan's control vague prior, not a separate parameter: the WOW binary code uses Beta(1, 1), which is
  the platform default. The vague prior enters twice: through the conflict check that picks psi, and at a given psi
  through the posterior weights of the two components, which are proportional to (1 − psi) m_p(y) and psi m_q(y).
  Continuous: m_q(ȳ) = N(ȳ; μ_q, τ_q² + se²) falls as τ_q grows only once τ_q² + se² > (ȳ − μ_q)² (the derivative of
  log m_q in the variance has the sign of (ȳ − μ_q)² − variance). A weak component that is already wide relative to
  that distance therefore gives the informative component more posterior weight at the same psi when it is widened
  (Steve's example: history n 100, mean 0, SD 3; current mean 1, SE 0.4; psi 0.5: weak SD 1 → 0.300, SD 10 → 0.731,
  SD 100 → 0.964). A narrower one can do the opposite: history n 300, mean 0, SD 1; current mean −1, SE 0.4; weak
  centre 2: weak SD 1 → 3 → 10 selects psi 0.05 each time and the informative posterior weight is 0.991 → 0.916 →
  0.958. psi itself also moves with the vague prior through the conflict check. Binary: no fixed direction either
  (psi 0.5, weak Beta(2, 2) → Beta(1, 1) → Beta(0.5, 0.5): 15/30 against 20/80 gives 0.121 → 0.167 → 0.236, 2/30
  against 4/80 gives 0.936 → 0.879 → 0.855). The prompt asks the agent to say that the vague prior shapes the
  borrowing, without a single direction. (Before 2026-11-27 this note and the register said that a more diffuse vague
  prior borrows less: wrong.)
- Selection rule = the paper's Eq. 6 (smallest psi with p ≥ alpha). The authors' supplement code instead takes, among the
  passing psi, the one with the smallest p; the two agree whenever p(psi) is non-decreasing, which the tests check for
  every binary outcome on 0..30 (and which the WOW code relies on). p(psi) is non-decreasing in every case checked with
  the uniform weak component, but not in general: with weak Beta(2, 2), (5, 5), (1, 3) or (3, 1), 1,233 of 3,115 binary
  configurations are not monotone (exact arithmetic), and so are 135 of 400 random continuous settings
  (`codebase/methods/B12_pip/runs/10`). The platform keeps Eq. 6 there; a larger alpha still never gives a smaller psi,
  because the values that pass a larger alpha are a subset of those that pass a smaller one.

## Numerical accuracy (1.1, 2026-11-27)

Steve's review of PR 3 found two errors in 1.0, both fixed in the engine and in the exact reference
(`codebase/methods/B12_pip/code/exact/pip_exact.R`, `smoke_test.R`):

- Binary. m(k) = (1 − psi) I(k) + psi W(k), I and W the beta-binomial pmfs of the two components. 1.0 compared the
  mixture values m(k) ≤ m(x) (1 + 1e-12). Under a large conflict I(x) is so small that (1 − psi) I(k) disappears next to
  psi W(k), in double precision or inside the tolerance, so outcomes more probable than x were counted as ties: p too
  large, psi too small, too much borrowing. Current 100/100 against 20/80, psi 0.28: p 0.0527 instead of 0.0028, psi
  0.28 instead of 1, prior ESS 46.7 instead of 0; 28/30 against 4/80: psi 0.24 instead of 0.52. 1.1 compares I(k) ≤ I(x)
  on the log scale where W(k) = W(x) (every k for the uniform weak component, k and n − k for a symmetric one), and the
  sign of psi (W(k) − W(x)) + (1 − psi)(I(k) − I(x)) elsewhere; the uniform W is 1 / (n + 1) exactly. Against exact
  rational arithmetic 1.0 was wrong in 7,385 of 77,875 cases (runs/10; Steve: 2,685 of 8,960), always too large, with
  the uniform and with symmetric weak components, and 1.1 in none (largest relative difference 1.4e-13).
- Continuous. When the mixture density at the observed mean underflows to 0, every y counted as "above" it and p = 1:
  vague N(0, 2²), history n 3, mean 0, SD 2, current n 100, mean 40, SD 1 gave psi = 0 (full pooling, 39.604); 1.1
  returns p = 0 there and gives psi = 1 (39.900).
- Both: the posterior component weights are computed on the log scale; with both marginal likelihoods below the
  smallest double they were 0 / 0.

The posterior given psi is unchanged (difference ≤ 2.6e-14, Steve). Results change only where 1.0 was wrong.

## What is checked

- Binary: runs/1–2 values (psi 0 and 0.24); the p-value against an independent numerical-integration prior predictive
  (1e-8) and, for large conflicts, against exact rational arithmetic (Steve's two examples and a symmetric weak component,
  1e-10; psi 1 and 0.52; prior ESS 0 for the first); a uniform weak component keeps its exact ties at n = 1e5;
  monotonicity of p(psi) (weak Beta(1, 1)); psi = 0 / 1 equal PP_FIXED a0 = 1 / a0 = 0 to 1e-10; several historical studies are
  pooled; bad parameters are refused; the dispatcher produces the comparison block and decision probabilities (P(p_t > p_c)
  within Monte Carlo error of the exact 0.7461).
- Continuous: the p-value equals the authors' closed form (priorconflictcheck.R) to 1e-10 when both components share a
  centre; the runs/3 setting gives psi 0.05; psi = 0 / 1 equal the normal power prior with a0 = 1 / 0 to 1e-10; Steve's
  far-away mean (40) gives p = 0, psi = 1 and the NO_BORROW mean, and a mean of 100, where both marginal likelihoods
  underflow, still gives finite estimates.
- The register and prompt sentences: step 0.07 / 0.08 gives psi 0.28 / 0.24; a larger alpha never gives a smaller psi;
  the continuous (both directions) and binary vague-prior examples above (test-pip.R).
- Python: register defaults and refusals; both endpoints through `run_plan` with result-schema validation.
- Paper: `codebase/methods/B12_pip/runs/5–8` reproduce Sections 3.8 and 4.1–4.3 with the authors' code; the bioassay psi
  values are not reproducible even with that code (runs/6/CHECK.md).

## Not done

- The paper's regression setting (mixture prior on one regression coefficient): the platform has no regression endpoint.
- Survival: not defined in the paper.
- Operating characteristics: on grid_v1 only (`codebase/methods/B12_pip/runs/9`, alpha 0.05, step 0.02, configuration
  `pip_a0.05` in `scripts/make_oc_grid.py`); other designs and the continuous endpoint are not simulated.
- The agent benchmark was not re-run with planning-v0.13 (it needs a Claude login).
