# B12 — PIP: mixture prior against prior–data conflict (Egidi, Pauli & Torelli 2022)

Reopened 2026-10-19 (Steve): the review table had parked this row as a regression prior, but Steve's WOW paper uses it as
a borrowing competitor ("PIP"), and it was one of the eight rows of the old shared table. The prior is a two-component
mixture psi * weak + (1 - psi) * informative; psi is the smallest value on a grid whose prior-predictive p-value of the
current data reaches a threshold alpha (Egidi et al. 2022, Can J Stat 50(2):491–510, doi:10.1002/cjs.11637). In the WOW
adaptation the informative component is the historical posterior and the weak one is Beta(1, 1) or N(0, 100^2).

## Candidate code

| # | Name | Kind | Version | Where | Endpoints | Saved here |
|---|---|---|---|---|---|---|
| 1 | `PIP_functions.R` (WOW competitor: `PIP_method_binary`, `PIP_method_normal`) | in-house | WAIC_gated `dd676e87` (2026-03-08) | rockfish `~/research_project/WAIC_gated/func/` | binary, continuous | `code/steve_waic_gated/` |
| 2 | Authors' supplement code (`priorconflictcheck.R`: normal closed form; `separation_function.R::prior_pred_mix`: Monte Carlo for logistic regression; Stan models) | journal supplement | 2020 | `stat_ai/borrowing_review/papers/63_Egidi2022_supplement_RStanCode.zip` | regression (normal, logistic) | `code/authors_supplement/` |

No package implements PIP. **Chosen:** `PIP_functions.R`, the version that produced the WOW results, checked below.

## What the smoke test checks (`Rscript codebase/methods/B12_pip/smoke_test.R`)

1. Binary: `get_psi_binomial` (Monte Carlo, S = 2000) against the exact p-value of the beta-binomial prior-predictive
   mixture. No conflict (13/30 vs history 20/80): exact psi = 0, Monte Carlo 0 in 20 of 20 seeds. Conflict (24/30): exact
   psi = 0.24, Monte Carlo median 0.16 (range 0.10–0.24). The Monte Carlo p-value is noisy and on average about 0.01 too
   high near the threshold, and taking the first grid value that passes picks a smaller psi, i.e. **more borrowing than the
   rule intends under conflict**. The exact computation is a few lines (`exact_p_binomial` in the smoke test).
2. Normal: `get_psi_normal` (Monte Carlo + kernel density) against the exact HPD-type p-value (mixture CDF and root
   finding). No conflict: exact 0, Monte Carlo 0. Conflict (ybar = 2.0, history 0.5 ± 0.3, sigma 3, n 50): exact 0.05,
   Monte Carlo 0.04–0.05. Agrees.
3. The exact normal reference equals the authors' closed form in `priorconflictcheck.R` (common prior mean) to 1e-14.
4. `PIP_method_binary`'s posterior equals the conjugate update of the selected mixture exactly.

Selection rule: psi is the weight of the weak component in both the authors' code and the WOW code; the WOW code takes
the smallest passing psi, the authors' Monte Carlo routine takes the passing psi with the smallest p-value. With the
uniform weak component Beta(1, 1) the exact p-value is non-decreasing in psi in every case checked, so the two choices
coincide; with other weak components, and for continuous data, it need not be monotone (runs/10), and the platform keeps
the paper's Eq. 6 (the smallest passing psi).

## Platform engine and the 2026-11-27 fix

`engines/R/29_engine_pip.R` (register PIP, ready, binary + continuous; design note `docs/design/PIP.md`). Steve's review
of PR 3 (2026-11-27) found that 1.0 computed the binary p-value wrongly under a large conflict: it compared the mixture
values m(k) = (1 − psi) I(k) + psi W(k) themselves, and when I(k) is tiny next to psi W(k) the comparison is lost in
double precision or in the 1e-12 tolerance, so p came out too large and psi too small (current 100/100 against 20/80:
psi 0.28 instead of 1). The same code was in `code/exact/pip_exact.R` and in this folder's `smoke_test.R`. All three now
compare I(k) directly where W(k) = W(x) and the sign of the difference elsewhere (Steve's function); against exact
rational arithmetic they are right in all 77,875 cases of runs/10, where 1.0 was wrong in 7,385 (always too large). The
continuous p-value is 0 when the mixture density at the observed mean underflows (it was 1, i.e. full pooling), and the
posterior weights are computed on the log scale. Register 1.0 → 1.1.

## Endpoint gaps

- binary: the WOW Monte Carlo p-value biases psi downwards under conflict (finding above); the platform engine uses the
  exact computation (fixed for large conflicts on 2026-11-27, above).
- continuous: the WOW code agrees with the exact rule in the smoke-test settings; the platform engine uses the exact
  computation. Which code and which weak component the platform should use for continuous data is Steve's decision
  (review of PR 3, 2026-11-27), not made here.
- survival / count: not defined in the paper.

## TODO

- Done: exact binary p-value in the platform engine (2026-11-16; fixed 2026-11-27); the smoke-test checks saved as
  runs/1–4; the paper (runs/5–8: sections 3.8 and 4.3 reproduced, 4.1 and 4.2 partially reproduced, see runs/README.md); operating characteristics on grid_v1 (runs/9); the exact check after
  Steve's review (runs/10).
- Steve: which code and weak component for continuous data; the agent benchmark with planning-v0.13 (needs a Claude login).
