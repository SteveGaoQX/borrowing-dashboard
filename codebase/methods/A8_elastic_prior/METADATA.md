# A8 Elastic prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). No implementation exists; this describes the method as specified
in Jiang, Nie & Yuan (2023) and its Supporting Information.

## What it does

Start from π(θ | D_h), the posterior of the control parameter given the historical controls under a vague prior — using
it as the prior is full pooling. The elastic prior inflates its variance by 1/g(T): Beta parameters, the normal precision,
or the gamma shape and rate (per piecewise-exponential interval) are multiplied by g(T) ∈ (0, 1). T is a congruence
statistic between D_h and D_c (scaled chi-square, scaled t, scaled log-rank); g is a monotone decreasing **elastic
function** of T (logistic with parameters a, b > 0, or a step function) fixed before the trial by simulation. The prior
effective sample size is g(T)·n_h. The scaling of T by max(n_c, n_h)^(−1/4) makes the method *information-borrowing
consistent*: as both sample sizes grow it borrows fully when θ_h = θ_c and not at all otherwise, so type I error is
asymptotically nominal (Theorem 1, Corollary 1).

## When to use it

- One historical control dataset (or several, via study-specific elastic priors or the elastic MAP prior) with
  patient-level data, two-arm superiority trial, binary / continuous / survival endpoint.
- A clinically significant difference δ can be agreed, and the sponsor accepts a simulation-based calibration step done
  before the trial (the elastic function and its expected behaviour can go in the protocol).
- When a method with explicit, prespecified control over type I error inflation under incongruence is preferred to
  borrowing parameters estimated from two data points (the paper's argument against PP / CP / rMAP).

## Behaviour under prior-data conflict

- At |θ_h − θ_c| ≈ δ the calibration targets g ≈ C2 = 0.01, i.e. essentially no borrowing; at agreement g ≈ C1 = 0.99.
- In between, borrowing falls smoothly (logistic) or jumps (step). The utility trades power under congruence against type I
  error at θ_h = θ_c − δ, with a steeper penalty above η = 0.1.
- Paper Table 2 (binary): at θ_h = 0.16 vs θ_c = 0.4 type I error is 10.3% (logistic) and 6.5% (step) against 23.7%
  (commensurate, uniform) and 30.1% (power prior); under congruence power gains are similar to CP/PP.
- Finite samples: type I error can never be held at nominal under incongruence while still borrowing under congruence
  (paper §2.1.2); the method chooses how much inflation to accept.

## Edge cases and failure modes

- **δ too small relative to n:** T cannot separate congruence from incongruence, so the calibration refrains from borrowing
  even when the data agree.
- **g = 0 (step function):** eq. (1) becomes Beta(0, 0) (improper), not the vague π0 the text describes; the posterior is
  improper when x_c = 0 or n_c. An implementation must define this case.
- **T = 0** (identical observed rates): log T = −∞, g = 1 (logistic).
- The calibration depends on the observed D_h (it simulates from ȳ_h) and on n_c — redo it if either changes.
- Survival: one g(T) for all intervals, so a conflict confined to one interval discounts every interval.
- Posterior-predictive-p-value congruence (elastic MAP with several datasets) is not information-borrowing consistent.
- Data-dependent prior: operating characteristics come only from simulation; the probability cutoff C is calibrated
  separately per method.

## References

- Jiang L, Nie L, Yuan Y (2023). Elastic priors to dynamically borrow information from historical data in clinical trials.
  *Biometrics* 79(1):49–60. Supporting Information Web Appendices A–J; arXiv 2009.06083 Appendix K.
- Zhang W, Pan Z, Yuan Y (2021). Elastic meta-analytic-predictive prior … biosimilar clinical trials. *Contemp Clin Trials* 110:106559.
- Huang J et al. (2025). The elastic commensurate prior approach. *Stat Med* 44(13–14):e70129.
- Pan H, Yuan Y, Xia J (2017). A calibrated power prior approach … *J R Stat Soc C* 66(5):979–996 (row A8b).
