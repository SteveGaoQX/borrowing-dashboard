# Parked methods — dropped from version one, kept where they can be found

Decision 2026-10-19 (Prof. Xu: drop what is not popular; Steve: keep the material somewhere findable). B12 (PIP) was reopened on 2026-10-19 (used in Steve's WOW paper; now `codebase/methods/B12_pip/`). These rows of
`borrowing_methods_table.md` are not in `codebase/methods/` and not in the platform's executable set. Their code
snapshots are still in `codebase/packages/` with `scope = parked` in `INDEX.csv`; the review evidence stays in
`stat_ai/borrowing_review/`. Reopen a row by creating `codebase/methods/<row>_<slug>/` per `codebase/README.md`.

| Row | Method | Why parked | Code we hold | Reopen when |
|---|---|---|---|---|
| A3d | Equivalence-probability weighted power prior (Bennett et al. 2021) | One historical study, binary only; an application of the power prior rather than a weighting rule worth benchmarking. Code only on request from the author | none | a design question needs an equivalence-margin weight |
| A12 | Multisource exchangeability models, MEM (Kaizer et al. 2018; Koopmeiners) | Basket-trial oriented; four code locations from three groups, none interoperable; the continuous one needs OpenBUGS (archived). Decision pending on whether basket trials belong in this platform | `packages/basket` (GitHub dev 0.12.2; CRAN binary installed is 0.10.11), `packages/MEM_Koopmeiners` (continuous), `packages/MEM_platform_Kaizer`, `packages/groupseqMEM` | basket trials enter the scope |
| A13 | Unit-information prior, UIP (Yin's group) | Summary-statistic method; no implementation located anywhere | none | someone wants a summary-level borrowing baseline |
| A16 | Adaptive Bayesian borrowing, ABB (Mukhopadhyay et al. 2026, AbbVie) | Working private R package `abb` exists but is not public ("available on request"); no email will be sent (Steve, 2026-10-19). Not a code gap, an access gap | none public; paper and supplement on disk: `stat_ai/borrowing_review/papers/45_Mukhopadhyay2026_ABB_PharmStat.pdf`, `45_Mukhopadhyay2026_ABB_supplement.pdf` (reproduction inputs for Figures 1–7) | the package appears on CRAN (then: validation work) — otherwise stays parked |
| A15 | Model averaging / stacking over borrowing priors (hdbayes ensemble; Schwartz et al. SPx) | Steve, 2026-12-20: "这个不要做了，直接扔掉". The hdbayes ensemble is a software feature without a method paper; SPx has only the journal supplement code, which our checks did not cover | the former method folder `parked/A15_model_averaging/` (README, smoke test, Jiayue's binary / continuous / PWE checks, SPx supplement excerpt); `packages/hdbayes`, `packages/psioda_BMA_basket` | a design question needs averaging over borrowing priors |
| B7 | PS-weighted MEM, PW-MEM | Covariates only through the propensity score; source paper paywalled; author scripts only | `packages/PW-MEM` (R scripts) | A12 is reopened |
| B11 | Doubly robust / semiparametric-efficient estimators with external controls (rdborrow, InfluenceBorrowing, supplement code) | Four unrelated estimators bundled in one row; must be split before anything is assigned; not borrowing priors but estimators | `packages/rdborrow` (Genentech, longitudinal continuous EC-AIPW / DID), `packages/InfluenceBorrowing` (influence-score subset selection + AIPW) | the row is split and one estimator is chosen as a frequentist comparator |

Evidence for every cell: `stat_ai/borrowing_review/borrowing_methods_table.md` (rows above), `platform_todo_draft.md`
(assignment rationale), `platform_todo_detail.md`.
