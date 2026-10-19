# A3b — Prior-data-conflict calibrated power prior (PDCCPP): method metadata

**DRAFT — not yet reviewed**

## What it does

Nikolakopoulos, van der Tweel & Roes (2018) estimate the power-prior discount γ from the agreement between the
historical and current data, but parameterize the rule so that the frequentist type I error can be set. For a
statistic T(D1) (here the current mean x̄, minimal sufficient), the two-sided prior predictive p-value under the power
prior with discount γ is ppp(D0, γ) = 2 min{P(T ≥ T_obs | D0, γ), P(T ≤ T_obs | D0, γ)}. The estimate is

γ̂ = min( max{γ : ppp(D0, γ) ≥ c}, 1 )      (eq. 4)

— borrow as much as possible while the observed current mean remains inside the 100(1 − c)% prior predictive interval.
For a normal mean with known variance σ² and a flat initial prior, the predictive of x̄ is N(μ0, σ²/(γn0) + σ²/n1) and

γ̂ = (σ²/n0) / ( ((x̄ − μ0)/z)² − σ²/n1 ) if x̄ is outside μ0 ± z·sqrt(σ²/n0 + σ²/n1), else 1,  z = z_{1−c/2}   (eq. 9)

The posterior is N((γ̂n0μ0 + n1x̄)/(γ̂n0 + n1), σ²/(γ̂n0 + n1)) (eq. 6); the effective sample size of the prior is γ̂n0.
z_{1−c/2} is chosen (by computation/simulation) so that the type I error of the decision rule P(μ > 0 | D) > η equals
the desired α_d. z = 1 gives the Gravestock & Held empirical-Bayes estimate (A3a); z → 0 gives no borrowing whenever
x̄ ≠ μ0. The paper also defines a predictive test-then-pool (PTtP, eq. 10: γ ∈ {0, 1}).

## When to use it

- When type I error control is the explicit design objective and one historical study informs a normal endpoint
  (e.g. small populations, paediatric extrapolation — the paper's example is an anaesthesia trial in adolescents).
- When a single, interpretable number of borrowed patients (γ̂n0) is preferred to a posterior over γ (NPP).

## Edge cases and failure modes

- **Calibration is design-specific.** z_{1−c/2} depends on n0, n1, μ0 (the historical effect), σ² and η (paper Figs.
  2–3); a z calibrated for one design does not transfer. If μ0 is close to the null, the maximum type I error is low but
  a more stringent z is needed; above the threshold z^m the rule behaves like full borrowing for type I error.
- **Assumptions behind the analytic type I error:** μ0 > 0 and μ0 > CV_B (the trial has ≥ 50% power at the historical
  effect without borrowing) — "realistic … but not fundamental".
- **Plug-in γ̂**: uncertainty in γ is ignored; MSE is slightly worse than no borrowing in a band of μ_T close to μ0
  (paper §6, Fig. 5), and coverage dips there.
- **Discontinuities**: γ̂ is continuous in x̄ (unlike PTtP), but has a kink at the interval boundary where it reaches 1.
- **Known variance only**; unknown variance is described as tractable but not worked out.
- **One historical study only**: "not directly generalizable" to several (a desired type I error could be met by many
  combinations of weights).
- **Endpoints**: continuous only in the paper. Binary would need a two-sided ppp on a discrete beta-binomial
  predictive — not defined; count and survival not defined.
- **Paper Table 1 caveats** (found while reproducing it, see README): reproducible only with n1 = 42 although the text
  says 41 per group, and its credible intervals use variance 1/(γ̂n0 + n1) while eq. (12) states 2/(γ̂n0 + n1).

## References

- Nikolakopoulos S, van der Tweel I, Roes KCB (2018). Dynamic borrowing through empirical power priors that control
  type I error. *Biometrics* 74:874–880. doi:10.1111/biom.12835
- Gravestock I, Held L (2017). *Pharm Stat* 16:349–360 (EB power prior; z = 1 special case).
- Box GEP (1980). *JRSS A* 143:383–430; Evans M, Moshonov H (2006). *Bayesian Anal* 1:893–914 (prior predictive checks).
- Viele K et al. (2014). *Pharm Stat* 13:41–54 (test-then-pool).
- Morita S, Thall PF, Müller P (2008). *Biometrics* 64:595–602 (effective sample size).
