# A5 MAP / robust MAP — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

1. Fit a random-effects meta-analysis to the historical control data: logit(p_h) ~ N(μ, τ²), h = 1…H, with priors on
   μ and the between-study SD τ (RBesT `gMAP`).
2. The MAP prior is the predictive distribution of the control parameter of a new study, logit(p_new) ~ N(μ, τ²)
   integrated over the posterior of (μ, τ). It accounts for between-study heterogeneity, so it is less informative
   than pooling (Neuenschwander et al. 2010). RBesT approximates it by a mixture of conjugate (Beta) components
   (`automixfit`).
3. Robust MAP: (1 − w) · MAP + w · vague (Schmidli et al. 2014). The posterior after the current data is again a
   mixture whose weights are updated by each component's marginal likelihood — exact and closed form for conjugate
   components (`postmix`). The prespecified weight w and the posterior weight are different quantities and are
   reported separately (register `weight_definition`).

MAP and the meta-analytic-combined (MAC) analysis — one BHM over historical and current data — give the same
posterior for the current parameter (up to the mixture approximation); the A7 smoke test shows this numerically
(0.331 two-step vs 0.330 one-step on the shared example).

## When to use it

- Several (ideally ≥ 3) historical studies of the control arm, summary-level data, no covariates.
- When the amount of borrowing must be prespecified and auditable (ESS of the prior is reported), e.g. regulatory
  settings; robust MAP adds protection against conflict that the plain MAP lacks.

## Edge cases and failure modes

- **Few studies → τ is driven by its prior.** With H = 1–2 (and often 3), the posterior of τ is close to its prior,
  so the MAP's informativeness is essentially chosen by the τ prior (e.g. HalfNormal(0.5) vs HalfNormal(1.0); size
  of the effect on ESS to be quantified in a sensitivity run, not yet done). The engine warns when H < 3.
- **Prior-data conflict.** Plain MAP has no mechanism to discount; the posterior is pulled towards the historical
  mean. Robust MAP discounts through the posterior mixture weight, but only partly: with w = 0.2 and a 13/30 vs ~0.26
  conflict in the smoke example the posterior vague weight barely moved (0.20 → 0.22) because n = 30 gives little
  evidence. Small current trials cannot detect conflict.
- **ESS is definition-dependent** (elir, moment, morita disagree; morita is unstable for multi-modal mixtures, as
  recorded in the MDS-1 M3 tolerances). Never average them.
- **Mixture approximation.** `automixfit` picks the number of components by AIC; different runs can return a
  different number of components (MDS-1 pins the prior to remove this). Check the fit (`plot(map_hat)$mix`).
- **Choice of the vague component** (mean, n): a unit-information Beta(1,1) for binary; for normal / Poisson the
  location must be set explicitly (RBesT warns), usually at the null.
- **Survival:** no censored-likelihood rMAP exists in any package (see README endpoint gaps).
- **Summary data only** in our engine: no covariate adjustment. RBesT `gMAP` can take study-level covariates; hdbayes `glm.rmap` takes patient-level covariates.

## Endpoints

Binary, continuous (known sampling SD), count (Poisson; overdispersed via Gsteiger 2013); survival only by
approximation (normal on log-HR, exponential as Poisson with exposure), or by the PWE model of Roychoudhury &
Neuenschwander 2020 (code to be ported).

## References

Neuenschwander B, Capkun-Niggli G, Branson M, Spiegelhalter DJ (2010) Clinical Trials 7:5–18 · Schmidli H et al.
(2014) Biometrics 70:1023–1032 · Weber S et al. (2021) RBesT, J Stat Softw 100(19) · Gsteiger S et al. (2013) Stat Med
32:3609–3622 · Roychoudhury S, Neuenschwander B (2020) Stat Med 39:984–995 · Röver C, Wu Q, Loos A, Friede T (2026)
Stat Med 45:e70508 · Alt EM et al. (2026) hdbayes, R Journal 18(1).
