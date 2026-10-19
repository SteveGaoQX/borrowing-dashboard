# A6 — Empirical-Bayes robust MAP (EB-rMAP)

EB-rMAP (Zhang, Shen, Li, Ye & Chiang 2023) is a robust MAP prior (A5) whose vague-component weight is not fixed in
advance but chosen from the current data: on a grid w = 0, 0.01, …, 1 it takes the smallest vague weight for which the
two-sided prior-predictive p-value of the observed current control data is at least γ (`ppp_cut`). Data that look
typical under the MAP prior keep near-full borrowing; data in the tails of the prior predictive push the weight
towards the vague component. The posterior is then the conjugate update of `robustify(MAP, weight = w_EB)`.

## Candidate code

| name | kind | version | URL (checked with `curl -sI`, 2026-10-19) | endpoints covered | snapshot |
|---|---|---|---|---|---|
| **EBrmap** (authors' package) | github package (not on CRAN) | 1.0 (installed from snapshot, pure R; commit 1092266, 2023-05-08) | https://github.com/squallteo/EBrmap (200), docs https://squallteo.github.io/EBrmap/ (200) | binary (betaMix), continuous (normMix, known SD, y grid), count and exponential TTE (gammaMix, Poisson–gamma with exposure) | `codebase/packages/EBrmap` |
| EB_rMAP scripts (authors' paper code) | authors' scripts | commit ff85dfc (2023-05-04) | https://github.com/squallteo/EB_rMAP (200) | binary (`01-Sim_Bin.R`), normal (`02-Sim_Normal.R`), TTE (`03-Sim_TTE.R`, `03-Analysis_TTE.R`) | `codebase/packages/EB_rMAP_scripts` |
| MDS-1 M2 reference script | in-house | 2026-07 (stat_ai) | `stat_ai/master_dataset/reference/run_M2_EBrMAP.R` (local) | binary only (beta branch, pinned MAP prior, deterministic) | not in codebase/packages (lives in stat_ai/master_dataset) |

Both external candidates sit on RBesT (gMAP / automixfit / robustify / preddist / pmix). Installed RBesT is 1.12.0;
the RBesT snapshot is 1.11-0; the MDS-1 adapter was written against RBesT 1.8.2.

## Which one we use, and why

**EBrmap 1.0** — the authors' own implementation, covers all four endpoints of the paper's Table 1, pure R (installs
from the snapshot without compilation) and runs here. The paper scripts are the reproduction target for the paper's
tables; the MDS-1 script is our deterministic binary reference.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A6_eb_rmap/smoke_test.R      # ~2.5 s; writes smoke_result.json
```

MAP from historical 20/80, 15/60, 25/90 (gMAP τ ~ HalfNormal(0.5), N(0, 2) intercept, 2 chains × 2000 iter,
seed 20261019) → `EB_rMAP(map_hat, Beta(1,1), ppp_cut = 0.80, n = 30)` → `wEB(obj, 13)`.
Result (StevedeMBP, 2026-10-19, EBrmap 1.0, RBesT 1.12.0): MAP mean 0.264; at y = 13/30 the vague weight is
**0.71** (w_EB on the informative scale 0.29; independent re-computation of the grid search in the script also 0.71;
ppp at that weight 0.806); vague weight 1 at y = 0 and y = 20, 0.02 at y = 8; only 1 of the 31 possible y values gets
full borrowing (w = 0); EB-rMAP prior ESS(elir) 12.9; posterior p_c mean 0.409 (sd 0.095); P(p_t > p_c) = 0.922.

Findings from running it:
- **EBrmap's NAMESPACE imports nothing** (only `export(EB_rMAP)`, `export(wEB)`, `S3method(plot, EBrMAP)`), although
  DESCRIPTION lists dplyr, tibble, magrittr. `EB_rMAP()` therefore fails with `could not find function "%>%"` unless
  dplyr and tibble are attached first (the vignettes attach tidyverse). The smoke test attaches them.
- **Gamma branch (count / TTE) builds the wrong vague component unless its rate is 1.** `R/EB_rMAP.R` takes
  `m <- c(vague_prior)[2]` and `s <- c(vague_prior)[3]` — the Gamma *shape* and *rate* — and calls
  `robustify(map_obj, weight = w, mean = m, n = s)`, which RBesT reads as mean and sample size
  (shape = m·s, rate = s). Verified here: a vague Gamma(shape 1, rate 2) (mean 0.5) becomes Gamma(2, 2) (mean 1)
  in the grid. The TTE vignette uses Gamma(0.38, 1), where rate = 1 makes the two coincide, so the vignette is not
  affected. The beta branch (`mean = a/(a+b), n = a+b−1`) and the normal branch are consistent.
- If no grid weight reaches γ, `w_eb` is set to 1 and `ppp_eb` becomes NA (empty-tibble fallback); the MDS-1 adapter
  records this as `w_fallback` (fires on 1 of 75 MDS-1 rows).

## Endpoint gaps

| endpoint | EBrmap | gap |
|---|---|---|
| binary | ✓ (smoke-tested) | not validated against the paper; register `EB_RMAP` is validation_pending |
| continuous | ✓ normal with known SD, `y_range` grid with `nbreak` points (weight of the nearest grid point) | grid approximation; not validated |
| count | ✓ Poisson–gamma (roxygen, man page; no vignette) | gamma-branch vague-component bug when rate ≠ 1 |
| survival | ◐ exponential only (events / exposure as Poisson–gamma; constant hazard) | no PWE / Weibull / censored patient-level version |

## TODO

- [ ] Reproduce the paper's TTE results with `vignettes/TTE.Rmd` / `03-Sim_TTE.R` (review T3-5; register reason says
      Table 4 — check the table number against the paper).
- [ ] Count path against the Poisson–gamma closed form, including a vague prior with rate ≠ 1 to document the
      gamma-branch bug; decide whether the platform wraps EB_rMAP with a corrected gamma branch (in-house copy in
      `engines/`, not an edit of the snapshot).
- [ ] Wire MDS-1 M2 (replicates 1–5) as `runs/1/`; note γ = 0.80 (paper, binary) vs 0.75 in the user's
      WAIC_gated/func/EB_rMAP_func.R — the platform must pin one value.
- [ ] Write a platform adapter (`engines/`) for EB_RMAP; until then the register entry stays validation_pending.
- [ ] Ask the authors (or record) why NAMESPACE has no imports; a package rebuilt with roxygen imports would remove
      the need to attach dplyr.
