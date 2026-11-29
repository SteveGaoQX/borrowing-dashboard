# A8c SAM prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## Exponential survival implementation and validation (2026-11-29)

The executable engine is the original [SAM_survival.R](../../own_projects/RWD_survival/R/func/SAM_survival.R);
[source provenance](code/SOURCE.md) and [run 1](runs/1/CHECK.md) document repairs
and independent mathematical checks. Each arm has one constant hazard and
independent right censoring. Historical events/exposure define `Gamma(D_h,T_h)`;
the historical component therefore requires `D_h > 0`. A control LRT selects the
SAM weight, the resulting Gamma mixture is updated by the current-control
likelihood, and treatment has a separate Gamma posterior.

The vague control component remains fixed at Gamma(0.001,0.001).
Inference conditions on the selected weight. Treatment data do not select it.
The sampler compares log hazards to avoid underflow-induced ties for tiny Gamma
shapes. Independent likelihoods, conjugacy, raw integration and the exact Beta-CDF
hazard-comparison identity validate these calculations (413 passing assertions,
including all 384 numerical comparisons). Only the three numerical corrections
are merged into the original script; the broader refactor was removed.
The standalone exponential engine is mathematically validated; PWE/Weibull,
dashboard registration, SI Table S4 and OC calibration remain pending.

## What it does

The SAM (self-adapting mixture) prior borrows historical control information through a two-component mixture
π_SAM(θ) = w·π₁(θ) + (1 − w)·π₀(θ), where π₁ is an informative prior built from the historical controls (pooled
conjugate posterior, or a MAP prior from several studies) and π₀ is vague. Unlike the robust MAP prior, the weight w is
**computed from the current control data**: with θ̂_h the mean of π₁ and δ a clinically significant difference, a
likelihood-ratio statistic compares H0: θ = θ̂_h with H1: θ = θ̂_h ± δ, R = L(θ̂_h)/max{L(θ̂_h + δ), L(θ̂_h − δ)},
and w = R/(1 + R) (Yang et al. 2023, eq. 3). If the current data sit near θ̂_h, w is near 1; if they sit about δ away,
w falls toward 0. A variant (PPR) multiplies R by prior odds p(H0)/p(H1). Given w, the posterior is the exact conjugate
mixture update (Beta, normal or gamma components), so there is no MCMC once π₁ exists.

## When to use it

- One or more historical control cohorts for a binary or continuous endpoint (exponential survival with care), two-arm
  trial, borrowing on the control arm only.
- A clinically meaningful δ can be agreed in advance (it is the same kind of quantity used in sample-size calculations).
- You want borrowing that switches off quickly under a conflict of about δ without calibrating a weight function by
  simulation (contrast: elastic prior A8, calibrated power prior A8b).

## Behaviour under prior-data conflict

- Conflict of size ≥ δ drives w toward 0, so the prior becomes essentially π₀; in the smoke test (historical 0.256,
  current 0.433, δ = 0.15) w = 0.10.
- Small conflicts (< δ) are partly borrowed through: the paper's Table 1 shows type I error up to 0.16 at a 0.10 drift with
  δ = 0.10 (Case 1, scenario 1.5) versus 0.22 for Mix50 and 0.27 for the power prior — better, not zero.
- The test has little power when n_c is small, so w can stay high under real conflict in small trials.

## Edge cases and failure modes

- **The weight is data-dependent.** Frequentist operating characteristics (type I error, power, bias) are not readable
  from w and must be simulated over the true control rate; SAMprior's `get_OC` / `eval_oc_*_2arm` do this for binary and
  continuous only. The decision cutoff C is calibrated per method by simulation in the paper.
- **θ̂_h ± δ outside (0, 1):** SAMprior clamps the alternatives to 0.99 and 0.01 (`SAM_weight.betaMix`); results near the
  boundary depend on that clamp.
- **Choice of π₁:** pooled Beta treats the historical studies as one cohort; a MAP prior adds between-study heterogeneity
  and itself needs MCMC (RBesT `gMAP`) and a mixture approximation (`automixfit`) — the SAM weight then uses the MAP mean.
- **δ too large** → w ≈ 1 almost always (static borrowing); **δ too small** → w ≈ 0 even under congruence.
- **Survival:** only the constant-hazard (exponential) case is implemented and defined; PWE/AFT versions do not exist.
  The package's default vague gamma component and the SI's differ (Gamma(0.001,0.001) vs Gamma(0.1,0.1)).
- **Count:** not defined in the paper; the gamma route fails on the default `nf.prior` path.
- ESS of the mixture depends on the definition (ELIR, moment, Morita); report the definition with the number. In the
  smoke test the ELIR ESS of the SAM prior is 2.1 while the informative component alone has 82.

## References

- Yang P, Zhao Y, Nie L, Vallejo J, Yuan Y (2023). SAM: Self-adapting mixture prior to dynamically borrow information from
  historical data in clinical trials. *Biometrics* 79(4):2857–2868 (Supporting Information Web Appendix D: exponential survival).
- Schmidli H et al. (2014). Robust meta-analytic-predictive priors. *Biometrics* 70(4):1023–1032 (π₁ as MAP; Mix50 comparator).
- Zhao Y, Yang P, Laird G, Chen J, Yuan Y (2025). PS-SAM. *J Biopharm Stat* 35(6):1067–1082 (row B4).
- Weber S et al. (2021). RBesT. *J Stat Softw* 100(19) (mixture machinery used by SAMprior).
