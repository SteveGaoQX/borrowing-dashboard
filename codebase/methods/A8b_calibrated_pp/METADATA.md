# A8b Calibrated power prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). No implementation exists; this describes the method as specified
in Pan, Yuan & Xia (2017).

## What it does

A power prior L(θ | D0)^δ·π0(θ) in which the power δ is neither fixed by the analyst nor estimated as a random parameter.
Instead δ = g(S) is a prespecified decreasing function of a congruence measure S between the historical data D0 and the
current data D — the Kolmogorov–Smirnov statistic scaled by max(m, n)^(1/4). The two parameters of the reciprocal-exponential
(logistic-in-log S) calibration function are solved before the trial from two elicited differences: at a "practically
negligible" difference γ_c the median S should give δ ≈ 1, at a "clearly different" γ̄_c it should give δ ≈ 0. Because
the calibration uses only D0 and simulated data, (a, b) can be written into the protocol. The scaling makes the method
consistent: δ → 1 under congruence and → 0 under incongruence as m, n → ∞ (Theorem 1), unlike a power prior with δ
estimated from two datasets (Neuenschwander et al. 2009).

## When to use it

- One historical dataset with patient-level (or, for binary data, count-level) information on the reference/control arm;
  normal or binary endpoint.
- Settings with a natural similarity margin, e.g. biosimilar trials with the 0.80/1.25 rule (γ̄_c = log 1.25 = 0.223), where
  γ_c and γ̄_c are easy to elicit.
- When the sponsor wants the elastic-prior behaviour but with a power-prior parameterization (it is the "elastic power
  prior" of Jiang et al. 2023, Appendix K1).

## Behaviour under prior-data conflict

- Pan et al. Table 3 (binary, μ_R = 0.5): with μ0 = 0.2 (strong conflict) the CPP design keeps type I error at 0.046–0.050
  while the random-δ power prior reaches 0.152–0.175; under congruence (μ0 = 0.5) the CPP gains power over no borrowing
  (e.g. 0.711 vs 0.615 at μ_T = 0.45, m = 600).
- Under conflict between γ_c and γ̄_c the borrowing falls smoothly along g.

## Edge cases and failure modes

- **KS on binary data** reduces to |p̂0 − p̂|, so the congruence measure ignores everything except the rate difference — fine
  for Bernoulli data but it has low resolution with small n.
- S = 0 (identical empirical distributions) gives log S = −∞ and δ = 1.
- (a, b) depend on D0 (through μ̂0, σ̂0²) and on n; they must be recalibrated if the planned sample size changes, and it is
  not stated which n (final, per arm, interim) the paper used.
- Only the median S at two γ values is matched; the variability of S under each γ is ignored by the calibration, so
  operating characteristics still need simulation.
- The binary calibration's γ scale (ratio, odds, or log ratio) is ambiguous in the paper.
- No survival or count version.

## References

- Pan H, Yuan Y, Xia J (2017). A calibrated power prior approach to borrow information from historical data with
  application to biosimilar clinical trials. *J R Stat Soc C* 66(5):979–996.
- Ibrahim JG, Chen MH (2000). Power prior distributions for regression models. *Stat Sci* 15(1):46–60.
- Neuenschwander B, Branson M, Spiegelhalter DJ (2009). A note on the power prior. *Stat Med* 28(28):3562–3566.
- Duan Y, Ye K, Smith EP (2006). Evaluating water quality using power priors … *Environmetrics* 17(1):95–106.
- Jiang L, Nie L, Yuan Y (2023). Elastic priors … *Biometrics* 79(1):49–60 (arXiv 2009.06083, Appendix K1).
