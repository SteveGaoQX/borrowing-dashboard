# B8 — MEM + BART causal borrowing (Boatman, Vock, Koopmeiners 2021)

**Method.** Estimates the population average treatment effect (PATE) in a primary data source while borrowing from
supplemental sources. Each supplemental source is either exchangeable with the primary source (same conditional mean
model) or not; every combination is a multisource exchangeability model (MEM). Each MEM's outcome model
E[Y | treatment, covariates] is fitted with BART (or a Bayesian linear model), its marginal likelihood weighs the MEMs,
and the PATE posterior is the MEM-weighted mixture of the per-MEM g-computation posteriors. Bayesian output (PATE
draws, posterior probability of each MEM). Continuous outcomes only.

Paper: Boatman JA, Vock DM, Koopmeiners JS (2021). Borrowing from supplemental sources to estimate causal effects from
a primary data source. *Stat Med* 40(24):5115–5130, doi:10.1002/sim.9114 (arXiv 2003.09680). Review row B8.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | borrowr | cran | 0.2.0 (2020-12; CRAN = snapshot = loaded) | https://cran.r-project.org/package=borrowr · mirror https://github.com/cran/borrowr (commit 810befe2) | continuous (PATE); `estimator = "BART"` or `"bayesian_lm"` | `codebase/packages/borrowr/` |
| 2 | jeffrey-boatman/asymmetric-borrowing-simulation | authors' scripts | last push 2021-01-02 | https://github.com/jeffrey-boatman/asymmetric-borrowing-simulation | continuous (paper's simulations, per the arXiv text "Simulation code is available at …") | not saved — not cloned; content not inspected |
| 3 | journal supplement | journal supplement | 2021 | `stat_ai/borrowing_review/papers/39_Boatman2021_supplement.pdf` | — | figures only (ACIC simulation results), no code |

URLs: CRAN, GitHub mirror and the simulation repository return 200 (`curl -sI`, 2026-10-19); doi.org → 302 to Wiley.

## Which one we use and why

borrowr — the authors' own package and the only implementation of MEM with covariates in the outcome model
(`borrowing_methods_table.md` §2, `platform_todo_detail.md` T6-5). It installs as a CRAN binary (its BART sampler is
compiled C++ inside the binary — a modified copy of `BART::wbart`; it imports only `bartModelMatrix` from BART 2.9.10), so it runs here.

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B8_mem_bart/smoke_test.R      # ~10 s; writes smoke_result.json
```

Simulates a randomized primary source (n = 120) and two external-control-only sources (n = 150 each), one exchangeable
and one with an outcome shift of +1.5 that the covariates cannot explain; three covariates with a nonlinear term;
true PATE 1.0. Runs `pate(estimator = "BART")` with reduced BART settings. Result on this Mac 2026-10-19: **ok** —
PATE 0.924 [0.640, 1.203]; P(exchangeable) 1.00 for the good source and ~0 for the shifted one; primary-only OLS 0.907
(se 0.199) vs BART-MEM posterior sd 0.148.

Findings while writing it (not fixed — package behaviour):
- `estimator = "bayesian_lm"` **errors** ("0 (non-NA) cases") when a supplemental source contains only untreated
  patients, i.e. the hybrid-control design: `bayes_lm()` fits each source separately, the treatment column is
  constant there, and the standardisation fallback divides by sd = 0. The smoke test records the error.
- `estimator = "BART"` with **one** covariate and a controls-only source errors in `bartModelMatrix`
  ("'dimnames' applied to non-array"); with ≥ 2 covariates, or with both arms in every source, it runs (checked in
  scratch runs).
- Every BART fit emits warnings "subscript out of bounds (index 0 >= vector size 0)" from compiled code (seen with
  both controls-only and two-arm sources). Origin not investigated.

## Endpoint gaps

| endpoint | status |
|---|---|
| continuous | covered (PATE, BART or Bayesian LM) |
| binary | none: `pate()` has no binary option (paper ✗, code ✗) |
| count, survival | none |

## TODOs

- Clone and snapshot github.com/jeffrey-boatman/asymmetric-borrowing-simulation via `scripts/vendor_packages.py`
  (add it to `fetch_sources.sh` first); then reproduce one ACIC-scenario cell of the paper.
- Report the bayesian_lm controls-only failure and the one-covariate BART failure upstream (package last released
  2020-12) or guard them in an engine wrapper.
- Decide whether B8 belongs in version one given continuous-only scope (MEM row A12 is parked as `deferred`).
