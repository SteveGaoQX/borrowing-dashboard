# B8 — MEM + BART causal borrowing (Boatman, Vock, Koopmeiners 2021)

Estimates the population average treatment effect (PATE) in a primary data source while borrowing from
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
| 2 | jeffrey-boatman/asymmetric-borrowing-simulation | authors' scripts | commit f17300f (2020-02-27) | https://github.com/jeffrey-boatman/asymmetric-borrowing-simulation | continuous (the paper's two simulations: `main_sim()`, `acic_sim()`) | `code/authors_sim/` (unedited; SOURCE.md) |
| 3 | journal supplement | journal supplement | 2021 | `stat_ai/borrowing_review/papers/39_Boatman2021_supplement.pdf` | — | figures only (ACIC simulation results), no code |

URLs: CRAN, GitHub mirror and the simulation repository return 200 (`curl -sI`, 2026-10-19); doi.org → 302 to Wiley.

## Which one we use and why

borrowr: the authors' own package and the only implementation of MEM with covariates in the outcome model. It installs
as a CRAN binary (its BART sampler is a modified copy of `BART::wbart`, compiled inside), so it runs on the Mac.

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B8_mem_bart/smoke_test.R      # ~10 s; writes smoke_result.json
```

Simulates a randomized primary source (n = 120) and two external-control-only sources (n = 150 each), one exchangeable
and one with an outcome shift of +1.5 that the covariates cannot explain; three covariates with a nonlinear term;
true PATE 1.0. Runs `pate(estimator = "BART")` with reduced BART settings. Result on the Mac 2026-10-19: ok,
PATE 0.924 [0.640, 1.203]; P(exchangeable) 1.00 for the good source and ~0 for the shifted one; primary-only OLS 0.907
(se 0.199) vs BART-MEM posterior sd 0.148.

## Code facts (borrowr 0.2.0)

- `estimator = "bayesian_lm"` stops with "0 (non-NA) cases" when a column of the design matrix other than the intercept
  is constant within a source, e.g. a supplemental source of external controls only (the hybrid-control design).
- `estimator = "BART"` stops with "'dimnames' applied to non-array" when, in some source, a predictor is constant and
  only one varies (a controls-only source with one covariate). With none varying (treatment-only formula and a
  controls-only source) R aborts with a segmentation fault.
- The platform wrapper `engines/R/32_mem_bart_wrapper.R` (`mem_bart_pate()`) refuses these three inputs with a message
  before borrowr is called and passes every other input through unchanged (`engines/tests/testthat/test-mem-bart.R`).
- Every BART fit warns "subscript out of bounds (index 0 >= vector size 0)": `src/cwbart.cpp` line 82 takes the address
  of element 0 of the empty test-set vector; the pointer is never used without test rows, and the results are
  bit-identical with a test row added (runs/5).
- The Bayesian linear model's prior on σ² is an inverse gamma with mean s² and SD √2 s⁴ (`R/bayes_lm.R`), not the
  manual's IG(0.1, 0.1); it depends on the units of y (runs/1 reproduces the code's version exactly).
  The paper uses a = 2.5, b = 1.5 s² (SD √2 s², free of the units of y); the two agree only at s² = 1 (at s² = 0.25 the
  prior SD is 0.09 against the paper's 0.35, at s² = 4 it is 22.6 against 5.7). The platform keeps the package's code
  and does not wrap this line (Steve, 2026-12-20); a BLM analysis should state this difference.
- The BART marginal likelihoods are Monte Carlo averages over `nprior` prior ensembles; for a source between clear
  borrowing and none, P(exchangeable) varies between seeds by an SD of 0.18 at the default nprior = 100 (runs/3).

## Validation (runs/README.md)

runs/1, 2, 4, 5, 6 passed: the paper's Figure 1 (176/176 read points) and Figure 2 (50/50 box statistics) reproduced
with the authors' own simulation code; the Bayesian-linear-model MEM equals a closed form; the BART MEM step is rebuilt
exactly. runs/3 not passed: P(exchangeable) varies between seeds by SD 0.18 at nprior 100 (criterion 0.05).

## Endpoint gaps

| endpoint | status |
|---|---|
| continuous | covered (PATE, BART or Bayesian LM) |
| binary | none: `pate()` has no binary option (paper ✗, code ✗) |
| count, survival | none |

## TODOs

- Steve decides whether B8 stays in version one (continuous only; the MEM row A12 is parked as `deferred`).
