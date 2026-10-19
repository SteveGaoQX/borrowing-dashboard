# A8b — Calibrated power prior (Pan, Yuan & Xia 2017)

Pan H, Yuan Y, Xia J (2017). A calibrated power prior approach to borrow information from historical data with application
to biosimilar clinical trials. *J R Stat Soc C* 66(5):979–996 (PMC author manuscript, PMID 29249839). Review row A8b (was
A3c), register id `CALIBRATED_PP` (`implementation_needed`). A power prior π(θ | D0) ∝ L(θ | D0)^δ·π0(θ) whose power δ is a
deterministic function of a congruence measure between the historical data D0 and the current data D: the scaled
Kolmogorov–Smirnov statistic S = max(m, n)^(1/4)·S_KS passed through the calibration function
δ = g(S; a, b) = 1/(1 + exp{a + b·log S}), b > 0, with (a, b) fixed before the trial by simulation from two elicited
differences (one regarded as congruent, one as clearly not). Jiang et al. 2023 (arXiv Appendix K1) state that their
"elastic power prior" is identical to this method, which is why it sits in the elastic family.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| — | **none** — no implementation exists | — | — | — | — | — |

The paper says the software would be posted on Yuan's MD Anderson page; the review (explainer §A8b) found six items there
and no CPP. Re-checked 2026-10-19: https://odin.mdacc.tmc.edu/~yyuan/index_code.html resolves (HTTP 200) and the only entry
matching "calibrated" is CBHM (calibrated Bayesian hierarchical model for basket trials — a different method). No CRAN
package (CRAN package list, 2026-10-19). In-house grep of `~/Documents/Codex` for `calibrated power|calibrated_pp|ks.test`
(R/Python/Rmd/notebooks, excluding packages, renv, .venv) found nothing relevant: the hits are
`codebase/methods/A3b_ppp_pp/reference_impl.R` (a *prior-data-conflict calibrated* power prior, Nikolakopoulos 2018 — row
A3b, a different method) and psrwe's covariate KS distance in a StatsBench packet.

**We use: nothing (no code).** `local_status = not saved`, `confirm_status = not checked`.

## Where the method is fully specified (for the student who implements it)

Local copy: `/Users/stevegao/Documents/Codex/stat_ai/borrowing_review/papers/10_Pan2017_CalibratedPP.pdf` (PMC author
manuscript; the equations are images, read the PDF, not a text extraction).

- **Power prior and why δ cannot be estimated** — §2.1, eqs. (1)–(2).
- **Congruence measure** — §2.2: two-sample KS statistic S_KS = max_t |F_m(t) − G_n(t)| over the pooled order statistics;
  scaled S = max(m, n)^(1/4)·S_KS (p. 5). For 0/1 data the two ECDFs differ only on [0, 1), so S_KS = |x̄ − ȳ| and
  S = max(m, n)^(1/4)·|p̂0 − p̂| (follows from the definition).
- **Calibration function** — eq. (3)–(4), δ = g(S; φ) = 1/(1 + exp{a + b log S}); the CPP π(θ | D0, a, b) =
  L(θ | D0)^{[1 + exp{a + b log S}]^(−1)}·π0(θ) (p. 6).
- **Large-sample property** — Theorem 1 (δ → 1 under congruence, → 0 otherwise); proof in the Appendix §1.
- **Calibration of (a, b), normal endpoint** — §2.2 steps (a)–(e), eqs. (5)–(8): estimate μ̂0, σ̂0² from D0; elicit γ_c
  (largest negligible mean difference) and γ̄_c (smallest clearly different); simulate R datasets D ~ N(μ̂0 + γ, σ̂0²) for
  γ = γ_c and γ̄_c; take the **median** KS statistics S*(γ_c), S*(γ̄_c); solve δ_c = g(S*(γ_c)) and δ̄_c = g(S*(γ̄_c)):
  b = log[(1 − δ_c)·δ̄_c / ((1 − δ̄_c)·δ_c)] / log[S*(γ_c)/S*(γ̄_c)], a = log[(1 − δ_c)/δ_c] − b·log S*(γ_c)
  (eqs. 7–8; the printed eq. 7 writes S*(r_c) for S*(γ_c)). More than two (γ, δ) pairs → least squares (p. 8).
- **Binary endpoint** — Appendix §2 "Calibration procedure for binary endpoints": D0 ~ Ber(μ0), D ~ Ber(γ·μ0) with γ "the
  ratio or odds"; same steps (a)–(e) with Ber(γ_c·μ̂0) and Ber(γ̄_c·μ̂0).
- **Design it is embedded in** — §3: two-arm group-sequential biosimilar design (Bayesian biosimilarity index, cutoffs C_f,
  C_s; BBI evaluation in Appendix §3), CPP on the reference arm.
- **Simulation settings** — §4.1: normal: max n 240, interims at 80 and 160, N(μ_R, 0.5²), μ_R = 0, μ_T ∈ {−0.223, −0.115, 0,
  0.115, 0.223}, D0 ~ N(μ0, 0.5²), μ0 ∈ {0, −0.5, −0.3, 0.3, 0.5}, N0 ∈ {300, 500}, γ_c = 0, γ̄_c = 0.223, δ_c = 0.99,
  δ̄_c = 0.001, C_f = 0.4, C_s = 0.955; binary: max n 1800, interims at 600 and 1200, μ_R = 0.5, μ_T ∈ {0.4, 0.45, 0.5, 0.565,
  0.625}, μ0 ∈ {0.5, 0.2, 0.8, 0.1, 0.9}, m ∈ {600, 1000}, γ_c = 0, γ̄_c = 0.223, δ_c = 0.99, δ̄_c = 0.001, C_f = 0.8, C_s = 0.96.
- **Results tables** — Table 1 (a, b for five normal scenarios: a = 15.78, 13.83, 15.92, 15.92, 15.92; b = 6.18, 5.59, 6.22,
  6.22, 6.22), Table 2 (normal, 10,000 trials), Table 3 (binary), Table 4 (sensitivity, unequal variance), Table 5 (Humira
  application).

## What an implementation needs

1. KS statistic and its scaled version (binary: closed form above). 2. g(S; a, b). 3. Calibration routine (simulate R
datasets at γ_c and γ̄_c, medians, eqs. 7–8), with an optional least-squares version. 4. Conjugate power-prior posterior given
δ (binary: Beta(a0 + δ·x0 + x, b0 + δ·(m − x0) + n − x); normal: N with precision δ·m/σ0² added). 5. For validation against
the paper: the biosimilar group-sequential design of §3 (BBI, C_f, C_s, two interims). 6. Degenerate checks: δ = 1 is full
pooling, δ = 0 is no borrowing.

### Ambiguities a student must resolve (and record)

- **Binary γ scale.** The appendix defines D ~ Ber(γ·μ0) with γ a ratio (or odds), but §4.1 sets γ_c = 0 and γ̄_c = 0.223
  for the binary endpoint; a ratio of 0 is impossible, and 0.223 = log(1.25), so γ is probably on the log-ratio scale
  (D ~ Ber(e^γ·μ0)), but "ratio or odds" is not resolved in the text.
- Which current sample size n enters the calibration (final 1800 / 240, per-arm, or each interim) is not stated; it changes
  S = max(m, n)^(1/4)·S_KS. Table 1 does not say which N0 its a, b belong to.
- **Table 1 could not be reproduced by a back-of-envelope calibration.** A scratch calculation (2026-10-19; D0 ~ N(0, 0.5²),
  m = 300, current n ∈ {40, 80, 120, 240}, γ_c = 0, γ̄_c = 0.223, δ_c = 0.99, δ̄_c = 0.001, 2000 replicates, S with factor
  max(m, n)^(1/4), 1, or max(m, n)^(−1/4)) gave b between 9.3 and 17.4, never the b ≈ 6.2 of Table 1 (b depends only on the
  ratio of the two median KS statistics, so the scale factor cannot explain it). The setting behind Table 1 must be pinned
  down before Table 1 is used as a target.
- δ_c, δ̄_c = 0.98, 0.01 in §2.2 ("e.g.") vs 0.99, 0.001 in the simulations; R (number of simulated datasets) not given.
- The review table says CPP is "built on the normalized power prior". In the paper the C(δ) discussion (§2.1) concerns the
  random-δ power prior used as the comparator; in the CPP δ is a fixed function of the data, π(θ | D0, a, b) ∝ L^δ·π0 is a
  fixed-exponent power prior, and C(δ) does not enter the posterior of θ. Worth stating precisely in the implementation.

## Endpoint gaps

No code for any endpoint. Continuous (main development) and binary (appendix) are specified; count and survival are not
defined (review table A8b).

## TODOs

1. Implement binary CPP (posterior + calibration) and run the closed-form and calibration checks in `runs/README.md`.
2. Implement the §3 biosimilar design to reproduce Table 3 (binary) and Table 2 (normal).
3. Resolve the γ-scale ambiguity (try both; the one that reproduces Table 3 scenario 1 is the paper's).
4. Once A8 exists: check that the A8 code with T = scaled KS and the power-prior form equals this implementation (Jiang K1).
5. Register / engine work by the owners of `engines/` and `src/` after validation.
