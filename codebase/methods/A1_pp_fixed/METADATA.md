# A1 — Power prior with fixed a0: method metadata

**DRAFT — not yet reviewed**

## What it does

The power prior (Ibrahim & Chen 2000) turns historical data D0 into a prior for the current-trial parameter θ by
raising the historical likelihood to a power a0 ∈ [0, 1]:

π(θ | D0, a0) ∝ L(θ | D0)^a0 · π0(θ).

With a0 fixed, the posterior is π(θ | D, D0, a0) ∝ L(θ | D) · L(θ | D0)^a0 · π0(θ). a0 acts as a discount on the
historical sample size: in conjugate models the prior carries a0·n0 "patients" (plus whatever π0 carries). In the
platform's binary two-arm setting only the control rate borrows: control prior Beta(a + a0·x0, b + a0·(n0 − x0)),
treatment arm Beta(1, 1) with no borrowing.

## When to use it

- When the amount of borrowing is a pre-specified design decision (regulatory negotiation, sensitivity analysis over a
  grid of a0), not something to learn from the data.
- As the building block and benchmark for the adaptive members of the family (A2 NPP, A3a EB, A3b PDCCPP, A8b CPP):
  every one of them reduces to A1 once its a0 is fixed.
- For sensitivity analysis: report results over a0 ∈ {0, 0.25, 0.5, 0.75, 1}; a0 = 0 is no borrowing, a0 = 1 is pooling.

## Edge cases and failure modes

- **No adaptation to prior-data conflict.** If the historical control rate differs from the current one, a fixed a0
  keeps borrowing at the same strength: bias and type I error inflation grow without bound with the size of the
  conflict (Nikolakopoulos et al. 2018 Fig. 5 show uncontrolled MSE for fixed γ; Viele et al. 2014). Any a0 > 0 trades
  power under agreement for inflation under conflict; choose a0 by simulating operating characteristics.
- **a0 is not a probability or a weight on studies.** With several historical studies a common a0 treats them as
  exchangeable with each other and pools them; per-study a0 vectors are allowed (engine accepts one value per study)
  but then each must be justified separately.
- **Initial prior matters when a0·n0 is small.** π0 = Beta(1, 1) adds 2 to the prior effective sample size; the engine
  reports ESS = a + b + a0·Σn_h.
- **Identifiability**: none of concern for fixed a0 — the posterior is proper whenever π0 is proper or the current
  likelihood identifies θ. (Treating a0 as unknown *without* the normalizing constant is a different and ill-posed
  model — see A2.)
- **Implementation traps across packages** (platform_todo_detail.md §5.1): initial priors differ (hdbayes N(0, 10²) on
  coefficients, BayesPPD flat for fixed a0, psborrow2 user-supplied, BayesPPDSurv sd = 1000); continuous outcomes:
  BayesPPD gives each historical dataset its own variance; BayesPPDSurv cannot switch off borrowing on the treatment
  effect; psborrow2 accepts only a scalar a0; BayesCTDesign returns a penalized-likelihood mode, not a posterior.
- **Endpoints.** Defined for any likelihood. Platform engine: binary only. Code exists for continuous, count and
  survival (PWE, AFT, cure) — see README.

## References

- Ibrahim JG, Chen MH (2000). Power prior distributions for regression models. *Stat Sci* 15:46–60.
- Ibrahim JG, Chen MH, Gwon Y, Chen F (2015). The power prior: theory and applications. *Stat Med* 34:3724–3749.
- Viele K et al. (2014). Use of historical control data for assessing treatment effects in clinical trials. *Pharm Stat* 13:41–54.
- Shen Y, Psioda MA, Ibrahim JG (2023). BayesPPD: an R package … *R Journal* 14(4):335–351.
- Alt EM et al. (2026). hdbayes. *R Journal* (doi:10.32614/RJ-2026-010).
- Nikolakopoulos S, van der Tweel I, Roes KCB (2018). *Biometrics* 74:874–880 (fixed-γ MSE behaviour, section 6).
