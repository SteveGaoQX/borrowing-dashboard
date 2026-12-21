# A3a — Empirical-Bayes power prior

Register id: `EB_PP` (status `validation_pending`, binary and survival) in `src/dynborrow/register/methods.yaml`.
Review row A3a of `stat_ai/borrowing_review/borrowing_methods_table.md` (refs [9] Gravestock & Held 2017 single study,
[9b] Gravestock & Held 2019 multiple studies).

**Method.** A power prior whose discount δ is not fixed and not given a prior, but estimated: δ̂ = argmax over [0, 1]
of the marginal likelihood of the current data under the (normalized) power prior, i.e. the weight whose prior
predictive puts the highest probability on the observed current control data. The posterior is then the ordinary
power-prior posterior at δ̂. With several historical studies, δ can be one per study estimated jointly ("Combined"),
per study separately ("Separate"), or common ("Pooled").

## Candidate code

| # | Name | Kind | Version (snapshot / loaded here) | URL (checked 2026-10-19) | Endpoints | Snapshot |
|---|---|---|---|---|---|---|
| 1 | StudyPrior (`binom.PP.EB`, `binom.PP.EB.Sep`, `get_eb_powers`, `normal.PP.EB`) | github package (method author Isaac Gravestock; never on CRAN — https://cran.r-project.org/package=StudyPrior returns 404) | 0.0.16 (commit b300f7d, 2022-07-26) / 0.0.16 | https://github.com/igrave/StudyPrior (200); the 2019 paper cites the older home https://r-forge.r-project.org/projects/studyprior/ (200; contents not compared) | binary (EB power prior, H ≥ 1), continuous (`normal.PP.EB`, known SE) | `codebase/packages/StudyPrior` (package in `StudyPrior/StudyPrior/`) |
| Biometrical Journal supplement: StudyPrior 0.0.15 source + the paper's example and simulation scripts | journal supplement | 2018-09 (retrieved 2026-10-19) | https://doi.org/10.1002/bimj.201700246 | binary | `code/journal_supplement/` (copy; zip in stat_ai/borrowing_review/papers/) |  |

No second implementation exists (review §1 row A3a; `borrowing_methods_explained.md` §1.9). Wang, Zhang & Tiwari
(2024, *Stat Biopharm Res*; ref [67]) combine IPW with an EB power prior and print R code in an appendix, but that is
a covariate-aware method (Group B), not this row.

**Correction to the review table (with evidence).** The 2026-10-10 revision says StudyPrior *exports* four binary EB
functions (`binom.PP.EB`, `binom.PP.EB.Sep`, `binom.Beta.EB`, `binom.MAP.EB`) plus `get_eb_powers`. In the snapshot's
`StudyPrior/NAMESPACE`, `binom.Beta.EB` (line 8) and `binom.MAP.EB` (line 10) are commented out (`#export(...)`); they
are exported only in `NAMESPACE.old`. So the exported binary EB functions are `binom.PP.EB` and `binom.PP.EB.Sep`
(+ `get_eb_powers`); `binom.Beta.EB` and `binom.MAP.EB` are not power priors anyway. `binom.PP.EB.Sep` is defined in
`R/binom.PP.EB.Sep.Mix.R` (the file `R/binom.PP.EB.Sep.R` is entirely commented out).

## What we use and why

**StudyPrior::binom.PP.EB** — the method author's own implementation, the only one. δ̂ maximizes the beta-binomial
marginal `VGAM::dbetabinom.ab(X, N, a + Σδx, b + Σδ(n − x))` with `BB::spg` (projected gradient, start 0.005, box [0, 1]).

**Install note (fixed 2026-10-19).** StudyPrior `Imports: optimr`, archived on CRAN with its own archived dependencies.
Installed into `codebase/.library` as pure-R sources from the CRAN archive (no `src/` directory in any of them,
checked before install): optextras 2019-12.4 (archived 2026-07-22; the CRAN binary index still lists it but the
binary URL returns 404), Rvmmin 2018-4.17.1, Rcgmin 2022-4.30, optimr 2019-12.16; setRNG 2024.2-1 as a CRAN binary;
then StudyPrior from a scratch copy of the snapshot (`repos = NULL, type = "source"`, no `src/`). `optimr::optimr` is
used only by non-default code paths (`binom.PP.EB.Beta`, `binom.Beta.EB`, `approx.3`); the chosen function uses
`BB::spg`, and `normal.PP.EB` uses `optimx::optimx`.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard && Rscript codebase/methods/A3a_eb_pp/smoke_test.R
```

Last result (2026-10-19, this Mac): status `ok`, under 1 s.
- Tiny example (historical 20/80 → current control 13/30, treatment 18/30, Beta(1, 1)): δ̂ = 0.0803 (independent
  `optimize()` of the closed-form marginal: 0.0803, |diff| 1.5e-6); `binom.PP.EB.Sep` gives the same for H = 1;
  control posterior Beta(15.61, 22.82), mean 0.406; prior ESS δ̂·n0 = 6.4; P(p_t > p_c) = 0.944.
- Gravestock & Held 2017 §3: mortality 49/193 → 61/302 gives δ̂ = 0.4409 (paper 0.44; δ̂·n0 = 85, paper "85
  additional patients"); clinical cure 62/91 → 111/171 gives δ̂ = 1 (paper 1).
- Gravestock & Held 2019 (arXiv 1708.08239) Table 1, current Ramirez 2013 control arm: cure (18/34; Kollef, Freire,
  Shorr) Separate (1.00, 0.12, 0.51), Combined (1, 0, 0), Pooled 0.251 — all match the table to 2 decimals.
  Mortality (7/34; Kollef 13/88, Freire 15/122): we get Separate (Kollef 1.00, Freire 0.22), Combined (1, 0), Pooled
  0.214. The table prints Kollef (0.22, 0.00) and Freire (1.00, 1.00) — the same numbers with the two study rows
  swapped. StudyPrior and an independent multistart L-BFGS-B agree with each other, and the paper's text ("the Combined
  approach only gives weight to the trial with the nearest result") points to Kollef (14.8%, nearer to Ramirez's
  20.6% than Freire's 12.3%), so the table rows look mislabelled — unconfirmed; the journal version has not been checked.

## Known defects in the package (seen while testing; not fixed — snapshot is read-only)

- `binom.PP.EB(..., X = <single value>, mix = FALSE)` returns a density function that indexes `ds[[X + 1]]`, which is
  out of bounds unless `X = 0:N` (error "subscript out of bounds", reproduced). Use `mix = TRUE` (as the smoke test
  does) or leave `X` missing.
- `binom.PP.EB.Sep` hard-codes the Beta(1, 1) initial prior in the marginal (`1 + d*xh`), ignoring `p.prior.a/b`, and
  with `mix = TRUE` returns a list without the `powers` attribute.
- `binom.PP.EB` prints and continues when `BB::spg` does not converge (`if(opd$convergence!=0) print(opd)`), and starts
  every optimization at δ = 0.005 (single start) — a multimodal joint marginal could be missed with H > 1.
- No `tests/` directory; the only file under `Test/` is a script (`FixEffect.R`).

## Endpoint gaps

| Endpoint | Paper | Code | Gap |
|---|---|---|---|
| binary | ✓ [9, 9b] | ✓ StudyPrior | validation against the papers' operating characteristics (only worked examples checked so far) |
| continuous | ✓ [9 Appendix A, closed form] | ◐ `normal.PP.EB` (known-SE normal, numerical optimizer; equals PDCCPP with z = 1 — confirmed in the A3b smoke test to 5e-7) | platform engine `engines/R/32_engine_eb_pp_normal.R` (closed form; known SEs, flat initial prior; several historical studies pooled into one precision-weighted mean and SE with one common delta, Gravestock & Held 2019 Pooled; development mode) is validated; StudyPrior's normal.PP.EB optimizer has a defect and is not used (see below) |
| count | ✗ | ✗ | research extension (Poisson-Gamma marginal is analytic, but no paper) |
| survival | ✗ | ◐ in-house Gamma-PWE engine `engines/R/30_engine_eb_pp_survival.R` (development mode; Combined or Pooled discounts) | OC only for one interval, Combined, at most 2 historical studies (runs/8) |

## TODOs

- Reproduce the operating characteristics of Gravestock & Held 2017 (§4) and 2019 (simulation section) — the
  validation the register asks for before `EB_PP` can move to `ready`.
- Write a platform engine `engine_eb_pp` (binary): δ̂ by `optimize()` on the closed-form marginal (H = 1) or multistart
  for H > 1, then the A1 closed form at δ̂; cross-check against StudyPrior (smoke test already shows agreement).
- Check the published Biometrical Journal version of Table 1 (mortality rows) against the arXiv version.
- Decide whether the dashboard exposes Combined, Separate or Pooled for H > 1.

## Survival extension (pending review)

The in-house [Gamma-PWE survival engine](../../../engines/R/30_engine_eb_pp_survival.R) estimates Combined or Pooled historical discounts by maximizing the current control marginal likelihood. It assumes independent censoring and prespecified shared intervals; posterior inference conditions on the fitted discounts. Log HR uses a separately labelled proportional-hazards working model. It is available in development mode while EB_PP remains validation_pending.

Reference tests compare direct likelihood integration and independent optimization with the engine; see [run 7](runs/7/CHECK.md). Censored survival operating characteristics are in [run 8](runs/8/CHECK.md). Reproduce with `Rscript codebase/methods/A3a_eb_pp/run_validation.R --reps 5000 --draws 2048`.

## Continuous validation — StudyPrior defect found (2026-11-28); closed-form platform engine validated (2026-12-01)

Defect found in StudyPrior 0.0.16 normal.PP.EB: only the three original inputs were checked successfully against the closed form. On the 81-point conflict grid (current mean -1.6 to 2.4 by 0.05; historical mean 0.4, historical SE sqrt(0.1), current SE sqrt(0.02)), 27 estimates agree within 1e-4, 46 return NA, and 8 silently return approximately 0.8. Current means 0.9 and 1.5 give reference deltas 0.4347826 and 0.08403361 but return NA (convcode 9999); current mean 2.4 gives reference 0.02512563 but returns 0.7999946 (convcode 0, no warning). Convergence code 0 does not establish numerical correctness.

The independently derived closed form remains correct. The original three comparisons pass (maximum absolute difference 1.25633287312299e-6), but they do not establish that the package works across conflict inputs. The native optimizer and package source were not changed. See [continuous evidence and reproduction](code/jiayue_continuous_validation/README.md) for the original checks and the reproduced failure grid. StudyPrior's continuous route must not be recorded as validated (check).

The platform does not call StudyPrior for the continuous endpoint. Its engine `engine_eb_pp_normal` evaluates equation (4) of the 2017 supplement directly ([run](runs/continuous_closed_form/CHECK.md)). Review of 2026-12-01: the discount equals an independent numerical maximisation of the current control's marginal likelihood on 2,000 random inputs (largest relative error 3.8e-7, the optimizer's precision), and the posterior mean and variance equal numerical integration to 1e-15. When the discount is below 1 the prior-predictive p-value of the effective prior is 0.3173 by construction: the discount is set so that the current mean sits one predictive SD from the historical mean.
