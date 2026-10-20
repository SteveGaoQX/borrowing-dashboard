# A10 — Latent exchangeability prior (LEAP)

LEAP (Alt et al. 2024) borrows at the level of individual historical subjects: the historical data are modelled as a
finite mixture of K latent classes, one of which shares its regression parameters with the current trial; the
probability γ that a historical subject belongs to that exchangeable class is estimated, and only subjects that look
exchangeable contribute. It is equivalent to the prior induced by the posterior of a finite mixture model fitted to
the historical data (hdbayes documentation).

## Candidate code

| name | kind | version | URL (checked 2026-10-19) | endpoints covered | snapshot |
|---|---|---|---|---|---|
| **hdbayes** `glm.leap`, `pwe.leap`, `aft.leap`, `curepwe.leap` (Alt et al.) | cran | 0.2.0 (snapshot; **not installable here** — CmdStan via `instantiate`, cmdstanr not on CRAN) | https://github.com/ethan-alt/hdbayes (200), https://cran.r-project.org/package=hdbayes (200) | binary (GLM; needs covariates — see below), continuous, count, survival PWE, AFT, cure-PWE | `codebase/packages/hdbayes` |
| Alt et al. 2025 supplementary code (stratified LEAP for survival) | journal supplement | — | https://doi.org/10.1093/biostatistics/kxaf021 (doi.org 302 → publisher 403 to curl; Crossref record confirms the article) | survival (PWE) | **not saved** |

Only one implementation exists (review table row A10: "hdbayes only"); the LEAP paper itself is arXiv 2303.05223
(200).

## Which one we use, and why

**hdbayes** — the authors' own package and the only implementation. Register entry `LEAP` is `research_extension`
("not identifiable for i.i.d. Bernoulli outcomes without covariates; requires CmdStan via hdbayes").

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A10_leap/smoke_test.R      # here: writes status "not_run" immediately
```

On this Mac the script records `not_run` ("hdbayes not installed here (CmdStan); run on Rockfish"). On Rockfish (or any
computer with CmdStan) it simulates a current trial (30 control + 30 treated) and 230 historical controls with a continuous covariate x
(logit p = −1 + 0.8 x + 0.5 treat; 30% of historical subjects shifted by +1.5 on the intercept) and fits
`glm.leap(y ~ treat + x, binomial, K = 2)` with 2 chains × (500 warmup + 500 draws), seed 20261019; it reports the
posterior of γ = `probs[1]` against the simulated exchangeable fraction (≈ 0.7) and the treatment coefficient.
**The shared 20/80, 15/60, 25/90 / 13/30, 18/30 count example is deliberately not used**: with an intercept only,
the historical likelihood depends on γ and the non-exchangeable class rate p₂ only through γ p₁ + (1 − γ) p₂, so γ
is not identified (Alt et al. 2024) — a platform design constraint (review platform_todo_detail.md item 4).

## Endpoint gaps

| endpoint | hdbayes | gap |
|---|---|---|
| binary | ✓ with covariates (logistic regression) | **i.i.d. Bernoulli without covariates is not identifiable** — the platform must not offer it |
| continuous | ✓ | not validated |
| count | ✓ (Poisson GLM; paper has only an illustrative Poisson example) | not validated |
| survival | ✓ PWE (paper: Alt 2025), AFT and cure-PWE (software only, no paper) | not validated; AFT/cure have no published definition |

Nothing runs on this Mac; all checks need CmdStan (Rockfish or any computer with CmdStan).

## TODO

- [ ] Run `smoke_test.R` on Rockfish (`rockfish/env.sh`) and commit the `smoke_result.json` from there.
- [ ] Degenerate checks on Rockfish: γ fixed at 1 (`gamma.lower = gamma.upper = 1`, if hdbayes accepts equal bounds)
      vs `glm.pp(a0 = 1)` (pooling); γ near 0 vs `glm.post` (no borrowing).
- [ ] Record the identifiability constraint in the register `support_boundaries` (owner of `src/` — not edited here).
- [ ] Obtain the Alt 2025 supplement and check whether the sLEAP survival code is runnable (review §9 item).
