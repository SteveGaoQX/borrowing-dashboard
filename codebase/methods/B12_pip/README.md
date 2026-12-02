# B12 — PIP: mixture prior against prior–data conflict (Egidi, Pauli & Torelli 2022)

The prior is ψ · weak + (1 − ψ) · informative. ψ is the smallest value on a grid at which the prior-predictive p-value
of the current data reaches α (Egidi et al. 2022, Can J Stat 50(2):491–510, doi:10.1002/cjs.11637). In Steve's WOW
paper the informative component is the historical posterior and the weak one is Beta(1, 1) or N(0, 100²). The row was
reopened on 2026-10-19 because the WOW paper uses PIP as a borrowing competitor.

## Code

| # | Name | Kind | Version | Where | Endpoints | Saved here |
|---|---|---|---|---|---|---|
| 1 | `PIP_functions.R` (WOW: `PIP_method_binary`, `PIP_method_normal`) | in-house | WAIC_gated `dd676e87` | rockfish `~/research_project/WAIC_gated/func/` | binary, continuous | `code/steve_waic_gated/` |
| 2 | Authors' supplement (`priorconflictcheck.R`, `separation_function.R`, Stan models) | journal supplement | 2020 | `papers/63_Egidi2022_supplement_RStanCode.zip` | regression | `code/authors_supplement/` |
| 3 | Platform engine `engines/R/29_engine_pip.R` and `code/exact/pip_exact.R` | in-house | PIP 1.1 | this repo | binary, continuous | — |

No package implements PIP. The platform uses the exact p-value (3). The WOW Monte Carlo version stays as a comparison
only: under conflict it picks ψ too small (24/30 against 20/80: median 0.16, exact 0.24).

## Validation

- Exact algorithm (runs/1–4): ψ = 0, 0.24 (binary) and 0.05 (normal) as expected; equal to the authors' closed form to
  1.07e-14.
- PIP 1.1 (runs/10): after Steve's review of PR 3 the binary p-value is exact under large conflicts too (77,875 cases
  against rational arithmetic, 0 wrong; 1.0 had 7,385 wrong, all too large). A continuous mean far from both
  components now gives p = 0 and ψ = 1 instead of full pooling.
- Paper (runs/5–8): sections 3.8 and 4.3 reproduced; 4.1 (6 of 11 criteria) and 4.2 (2 of 6) partially reproduced.
  Details in `runs/README.md`.
- Operating characteristics on grid_v1 (runs/9): with α = 0.05 PIP barely reacts to a historical shift; type I error
  0.275 / 0.330 at shift −0.10.
- Default α and weak component (runs/11, exact OC on grid_v1): the peak is set by α, the weak component changes it
  little. Proposed default α = 0.5 with Beta(1, 1): worst type I error 0.135 / 0.132, power 0.531 / 0.753, on the same
  trade-off as SAM; α = 0.7 brings the peak to about 0.10.
- Continuous (runs/12, exact OC with known SD): use the exact engine (WOW's Monte Carlo ψ matches it in 64 % of cases).
  With the weak component N(0, 1000²) PIP almost fully pools (worst type I error 0.71 at α 0.05, 0.40 at α 0.7).
  Proposed: weak N(pooled historical mean, σ²) and α 0.5: worst type I error 0.148 / 0.149, power 0.582 / 0.880.

The selection rule is the paper's Eq. 6 (the smallest passing ψ). The authors' code takes the passing ψ with the
smallest p. The two agree when p(ψ) is monotone, which holds for the Beta(1, 1) weak component in every case checked but
not for other weak components or for continuous data (runs/10).

## Open

- Steve: accept or change the proposed defaults (binary α 0.5 with Beta(1, 1), runs/11; continuous α 0.5 with weak
  N(pooled historical mean, σ²) and the exact engine, runs/12), and the agent benchmark with planning-v0.13.
- survival / count: not defined in the paper.
