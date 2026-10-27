# A2 — Normalized power prior: method metadata

**DRAFT — not yet reviewed**

## What it does

The normalized power prior (NPP; Duan, Ye & Smith 2006) treats the discount a0 as unknown, gives it a prior π(a0)
(typically Beta(c, d)), and normalizes the conditional power prior:

π(θ, a0 | D0) = L(θ | D0)^a0 π0(θ) / C(a0) · π(a0),   C(a0) = ∫ L(θ | D0)^a0 π0(θ) dθ.

The posterior of a0 is then p(a0 | D, D0) ∝ π(a0) · ∫ L(θ | D) L(θ | D0)^a0 π0(θ) dθ / C(a0): a0 is pulled up when the
current data are compatible with the history and down when they conflict. Without C(a0) (the "joint power prior" of
Ibrahim & Chen 2000 with a prior on a0) the prior is not a proper conditional and a0 drifts towards 0 regardless of
the data (Duan 2006; Neuenschwander, Branson & Spiegelhalter 2009). For a binomial control rate with Beta(a, b)
initial prior, C(a0) = B(a + a0·x0, b + a0·(n0 − x0)) / B(a, b), so everything reduces to a one-dimensional integral.

## When to use it

- When the amount of borrowing should be learned from the data in a fully Bayesian way, with the uncertainty in a0
  propagated into the posterior (unlike A3a/A3b, which plug in a point estimate of a0).
- When a single prior on a0 is acceptable to regulators and type I error can be checked by simulation.
- As the base for calibrated variants (A8b CPP is built on the NPP).

## Edge cases and failure modes

- **Weak adaptivity with small samples.** a0's posterior moves only as far as the current data can distinguish
  agreement from conflict; with n_c ≈ 30 the a0 posterior stays wide (smoke example: a0 posterior mean 0.435, sd 0.286), so borrowing
  under conflict is reduced but not eliminated (Neuenschwander 2009; Carvalho & Ibrahim 2021). Type I error under
  conflict is lower than for a fixed a0 of the same mean but still inflated; calibrate the a0 prior by simulation.
- **Dependence on the a0 prior.** Beta(1, 1) is the common default; it is informative on the ESS scale (prior mean
  ESS = n0/2). Report sensitivity to Beta(0.5, 0.5) or a prior with lower mean.
- **Normalizing constant computation.** Analytic for Bernoulli, Poisson, normal (with conjugate/reference priors) and
  linear models; otherwise estimated (hdbayes bridge sampling on an a0 grid, BayesPPD PWK in `glm.random.a0`,
  npowerPrioR adaptive grids). Errors in log C(a0) bias the a0 posterior directly; never compared across packages (T2 C5).
- **Improper initial priors.** With an improper π0 (NPP package's normal reference prior), C(a0) is finite only above a
  lower bound of a0 — restrict a0 ∈ [0.05, 1] in comparisons (review trap list).
- **Multiple historical studies.** A common a0 (platform engine) and independent a0 per study (BayesPPD, NPP multi-study
  functions) are different models; with several studies results differ and the engines say so.
- **Identifiability.** a0 is weakly identified: the likelihood for a0 is flat-ish when the historical and current
  estimates agree, so the posterior of a0 under agreement stays close to its prior shape rather than going to 1.
- **Approximations sold as NPP.** BayesPPDSurv `phm.random.a0` is a two-stage multivariate-normal mixture approximation,
  not the NPP posterior; hdbayes `glm.napp` is the normalized *asymptotic* power prior (Gaussian approximation).
- **Endpoints.** Defined for any likelihood; platform engines binary and continuous (arm sds known, 2026-10-27); code exists for count and survival.

## References

- Duan Y, Ye K, Smith EP (2006). *Environmetrics* 17:95–106.
- Neuenschwander B, Branson M, Spiegelhalter DJ (2009). A note on the power prior. *Stat Med* 28:3562–3566.
- Carvalho LM, Ibrahim JG (2021). On the normalized power prior. *Stat Med* 40:5251–5275.
- Ye K, Han Z, Duan Y, Bai T (2022). Normalized power prior Bayesian analysis. *J Stat Plan Inference* (NPP package).
- Ibrahim JG, Chen MH, Gwon Y, Chen F (2015). *Stat Med* 34:3724–3749.
- Shen Y, Psioda MA, Ibrahim JG (2023, 2026). BayesPPD / BayesPPDSurv. *R Journal*.
