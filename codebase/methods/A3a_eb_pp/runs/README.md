# A3a — proposed validated reproducible runs

| # | Input | Fixed settings | Trusted reference | Tolerance | State |
|---|---|---|---|---|---|
| 1 | Gravestock & Held 2017 §3: Rubinstein 2001 vancomycin arm as history, Wunderink 2003 as current — mortality 49/193 → 61/302; cure 62/91 → 111/171 | Beta(1,1); `binom.PP.EB(mix = TRUE)` | paper text (δ̂ = 0.44, 85 patients; δ̂ = 1, 91 patients) + independent `optimize()` of the beta-binomial marginal | 0.005 (2 dp) / 1e-3 | TODO (already passes in `smoke_test.R`) |
| 2 | Gravestock & Held 2019 Table 1: Ramirez 2013 current 18/34 (cure) and 7/34 (mortality); Kollef, Freire, Shorr histories | Beta(1,1); Combined, Separate, Pooled | paper Table 1 + multistart optimizer | 0.005 | TODO (cure passes; mortality matches with the two study rows swapped — resolve against the journal version first) |
| 3 | Gravestock & Held 2017 Figure 1: x0/n0 = 65/100, n* = 200, x* = 130…200 | Beta(1,1) | closed-form marginal maximized by `optimize()` (second implementation) for every x*; figure shape (EB curve vs guide value) | 1e-3 | TODO |
| 4 | Gravestock & Held 2019 simulation study (operating characteristics of Combined / Separate / Pooled) | as in the paper's simulation section; fixed seed | paper figures/tables | Monte Carlo error of the paper's replicate count | TODO — this is the validation the register requires for `EB_PP` |
| 5 | continuous: `normal.PP.EB` vs Gravestock 2017 Appendix A closed form (= PDCCPP with z = 1) | known SE | closed form | 1e-4 | Defect found (2026-11-28): original 3/3 pass, but conflict grid has 27 correct / 46 NA / 8 silently wrong; convergence code 0 is insufficient. See ../code/jiayue_continuous_validation/README.md |

MDS-1: no A3a reference run. M4_PIP (Egidi et al. 2022) chooses a *mixture* weight by a prior-predictive p-value — a
different prior family; it does not apply to this row.

Item 5 uses compact consolidated tables (one function execution per row), following the current submission requirements. Other proposed runs and binary OC work are unchanged.

## Survival validation

[Run 7](7/CHECK.md) checks direct Gamma integration, optimization, survival/RMST moments, and log HR. [Run 8](8/CHECK.md) records censored survival operating characteristics for 5,000 replicates per scenario. Reproduce with `Rscript codebase/methods/A3a_eb_pp/run_validation.R --reps 5000 --draws 2048`. This in-house extension is pending review.
