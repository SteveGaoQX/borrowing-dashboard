# A3b — proposed validated reproducible runs

Trusted references are the paper's own numbers (Nikolakopoulos et al. 2018) and, once retrieved, the authors' R code.

| # | Input | Fixed settings | Trusted reference | Tolerance | State |
|---|---|---|---|---|---|
| 1 | §7 / Table 1: two-group, n0 = 21 per group, δ0 = 0.76, δ̂ = 0.58, σ = 1 | η = 0.975; z ∈ {0.385, 0.475}; n1 = 42 (see README on 41 vs 42) | paper Table 1 (γ̂, δ1, α_d) and text (z^m = 1.63, α(γ=1) = 0.255) | 0.0005 (3 dp), 0.005 for z^m | TODO (passes in `smoke_test.R`) |
| 2 | §6 calibration: one-sample, n0 = 5, n1 = 50, μ0 = 0.4, σ² = 1 | η = 0.95; PDCCPP z = 0.326, PTtP z* = 0.397, fixed γ = 0.647 | paper §6 (all three α = 0.065) + closed form eq. (7) for fixed γ | 0.001 | TODO (passes in `smoke_test.R`) |
| 3 | Figure 2a/3 curves: n0 ∈ {5, 10}, n1 = 50, μ0 ∈ [0, 1], z ∈ {0.5, 1} | η = 0.95, σ² = 1 | paper figures (read-off values) and the authors' supplement code | read-off precision (~0.005) | TODO (needs the supplement or digitized figures) |
| 4 | z = 1 vs EB: grid of x̄ and n0 | σ² = 1 | second implementation `StudyPrior::normal.PP.EB` (A3a author's code) | 1e-4 | TODO (one case passes in `smoke_test.R`: 4.9e-7) |
| 5 | authors' supplement R code on runs 1–2 inputs | as published | the supplement itself (second implementation) | 1e-6 | TODO (supplement not retrieved) |

MDS-1: does not apply. M4_PIP (Egidi, Pauli & Torelli 2022) also uses a prior-predictive p-value threshold, but to
choose the weight of a *mixture* of informative and vague priors on a binary rate, not a power-prior discount on a
normal mean; it is a conceptual sibling, not a reference for this row.
