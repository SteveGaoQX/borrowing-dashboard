# A14 — Test-then-pool (frequentist dynamic pooling)

Viele et al. (2014), *Pharm Stat* 13:41–54, §2.1 item 4 and §2.3; continuous case in Li, Liu & Snavely (2020), *Pharm Stat*
19(5):498–517 (paywalled, unread). Review row A14, register id `TEST_THEN_POOL`. First test H0: p_current-control =
p_historical at a chosen size α_test; if H0 is not rejected, pool the historical controls into the current control arm,
otherwise ignore them. The treatment comparison is then an ordinary frequentist analysis — an all-or-nothing, data-dependent
borrowing rule and the cheap frequentist baseline that every Bayesian method is compared with.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| 1 | **`engine_test_then_pool`** (Pearson chi-square without continuity correction or Fisher exact; ML proportions; Wilson and Newcombe hybrid-score intervals) | in-house | borrowengines 0.1.0 | `engines/R/18_engine_test_then_pool.R` (this repository); continuous `engine_test_then_pool_normal` in `engines/R/23_engines_continuous_stage3.R` | binary, continuous | in-house file in `engines/` |
| 2 | ElasticIntegrative (`elasticHTE`, `dataInput`): test-based elastic integration of an RCT and a real-world study (Yang, Gao, Zeng & Wang 2023, JRSS-B, doi:10.1093/jrsssb/qkad017) | github package | 1.0 (snapshot DESCRIPTION 2024-06-08; installed pure-R in `codebase/.library`) | https://github.com/IntegrativeStats/ElasticIntegrative | continuous, binary — **for the heterogeneous treatment effect ψ, with both arms in the external study** | `codebase/packages/ElasticIntegrative` (commit 940d07b, 2024-10-05) |

No R package implements test-then-pool (review table A14). Seen but not evaluated: CRAN `fdb` 0.2.2 (published 2026-10-10,
https://github.com/yamagubed/fdb), "frequentist dynamic borrowing for hybrid-control survival trials" by penalized Cox
likelihood — a different method (penalized, survival), not test-then-pool.

**We use the in-house engine.** It is a few dozen lines of base R (`prop.test` / `fisher.test` plus closed-form
intervals), it is already registered as `ready` with reference checks, and there is nothing else to choose from.

**ElasticIntegrative does not fit.** The smoke test runs `elasticHTE(outcome.type = "bin")` with the historical controls as
the "RWE" study. It runs, but the RWE study has no treated patients, so the package prints "All treatments are the same,
propensity set as 1" and "no A = 1 cases; fitted outcome set to 0.0" (82 messages), the comparability statistic is
Tstat = 5.5e-25 (so it always integrates), and the estimand is the HTE coefficient ψ of a semiparametric model (0.336 for
every estimator), not a pooled control rate or a risk difference. It is the right code for row B10-type hybrid designs
where the external study has both arms, not for historical-control test-then-pool.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A14_test_then_pool/smoke_test.R      # ~1 s; writes smoke_result.json
```

The script sources `engines/R/*.R` the way `engines/tests/testthat/helper-load.R` does (sets `BORROWENGINES_ROOT`, sources
every file in sorted order) — no package install. Historical 20/80, control 13/30, treatment 18/30, α_test = 0.05: chi-square
p = 0.0617 → pooled, p_c = 0.300 (Wilson 0.222–0.391), RD = 0.300 (Newcombe 0.101–0.473); at α_test = 0.10 the same data are
**not** pooled (the cliff). p-value and pooled estimate equal `prop.test` / the ML proportion to 1e-12. Status **ok**.
`smoke_result.json` shows `package_version: null` because borrowengines is sourced, not installed; the engine version
(0.1.0, `engines/DESCRIPTION`) is in `numbers.borrowengines_version`.

**Finding — Viele et al. 2014 §2.3 anchor.** With historical 65/100, n_c = 200 and an equality test of size 0.10, the paper
pools for 109–149 current control responses. The engine reproduces 109–149 with `test = "fisher"`, but gives 111–148 with
its default `test = "chisq"` (no continuity correction); a Yates-corrected chi-square also gives 109–149 (checked by hand in
R, not an engine option). So the paper's region is consistent with Fisher's exact test, and the engine default is not the
test Viele used.

## Endpoint gaps

- **Continuous:** implemented 2026-10-27 (`engine_test_then_pool_normal`): Viele's equality test applied to the mean, as a
  z-test with the arm sds known, and the precision-weighted pooled mean; equal to the closed form (1e-12) and to the WOW
  project's `TestAndPool_normal` (1e-10). Li et al. 2020 (paywalled, unread) is cited elsewhere as using an equivalence
  test instead; that variant is not implemented.
- **Survival:** only an arXiv two-step on log-HR (◐); see also row B9 (Tan two-step), which is implemented in-house.
- **Count:** not defined.

## TODOs

1. Decide whether the engine default should be `test = "fisher"` (reproduces Viele) — needs an edit in `engines/` by its owner.
2. Save runs under `runs/` (see `runs/README.md`), including the Viele region check.
3. Optional: read Li et al. 2020 and decide on an equivalence-test variant (continuous and binary).
4. Optional: equivalence-test variant (Viele §2.3 mentions it).
