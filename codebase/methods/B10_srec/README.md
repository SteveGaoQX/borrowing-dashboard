# B10 — srEC selective borrowing / conformal selective borrowing

**Method.** Frequentist, patient-level *selective* borrowing of external controls (ECs) for a randomized trial.
srEC (Gao et al. 2025) starts from the trial-only doubly robust (AIPW) estimator, estimates for every EC a bias term
(how far its outcome is from what the trial's outcome model predicts), and uses an adaptive lasso to set the bias of
comparable ECs exactly to zero; only those ECs enter the efficient augmented calibration-weighting (ACW) estimator.
The survival version estimates survival curves / RMST differences without assuming proportional hazards. Conformal
selective borrowing (Zhu et al. 2025, intFRT) selects ECs by conformal p-values and adds Fisher randomization tests.

Papers: Gao C, Yang S, Shan M, Ye W, Lipkovich I, Faries D (2025) *Biometrika* 112(2):asae069 (arXiv 2306.16642,
continuous); same authors, ICML 2025 (arXiv 2410.18409, survival); Zhu K, Yang S, Wang X (2025) ICML (arXiv 2410.11713,
conformal + FRT). Review row B10.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | Gaochenyin/SelectiveIntegrative (`srEC`, `srEC_Surv`) | github package | 2.0, HEAD c126485d (2025-05-14) | https://github.com/Gaochenyin/SelectiveIntegrative | continuous (ATE), survival (RMST / survival curves, no PH) | `codebase/packages/SelectiveIntegrative_Gaochenyin/` (snapshot of c126485; the StatsBench copy in `code/` was removed 2026-12-02, same R code) |
| 2 | IntegrativeStats/SelectiveIntegrative (`dataInput`, `srEC`) | github package | 0.5, commit 9aa23352 (2024-12-15) | https://github.com/IntegrativeStats/SelectiveIntegrative | continuous only (`outcome.type` hard-coded "cont") | `codebase/packages/SelectiveIntegrative/` |
| 3 | IntegrativeStats/intFRT (`ec_borrow`, conformal selective borrowing + FRT) | github package | 0.3, commit 036dc9d6 (2025-10-03) | https://github.com/IntegrativeStats/intFRT (older: https://github.com/ke-zhu/intFRT) | continuous, binary (RD / RR / OR); no survival | `codebase/packages/intFRT/` |

All URLs in this table return 200 (`curl -sI`, 2026-10-19). **Two different SelectiveIntegrative repositories** (as the review
table says): `sources.md` line 55 still calls them the same — that line is wrong.

**Where SelectiveIntegrative 2.0 came from** (the brief asked): `packageDescription("SelectiveIntegrative")` gives
`RemoteType github`, `RemoteUsername Gaochenyin`, `RemoteRepo SelectiveIntegrative`, `RemoteSha c126485dda959982198b3deb93487e1a0a24350f`,
`Packaged 2025-07-21 18:08:56 UTC; stevegao`. It is installed in the **system** R library
(`/Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/library`), not in `codebase/.library` as LIBRARY_LOG.md
states. c126485 is the current HEAD of Gaochenyin/SelectiveIntegrative. The higher version number (2.0) belongs to the
original authors' repository; 0.5 is the IntegrativeStats refactor (Holloway as maintainer) — a different code base.

## Which one we use and why

Candidate 1: it is the repository the survival paper cites, it is the only one with survival code (`srEC_Surv`), it
is what MDS-1 M8 uses, and it is installed here. Candidate 2 is run on the same continuous data as a second code base
(it agreed with candidate 1 to 1.2e-15 on all four estimators and the final SE, with the identical selected EC set — see smoke result);
candidate 3 covers the binary endpoint with a different (conformal) selection rule.

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B10_srec/smoke_test.R      # ~13 s; writes smoke_result.json
```

Step 0 checks the installed 2.0 functions are identical to the snapshot in `codebase/packages/SelectiveIntegrative_Gaochenyin`; step 1 `srEC()` on continuous data (trial n = 300,
2:1; 300 ECs, 30 % with an unexplained +2 shift; truth ATE 1); step 2 `srEC_Surv()` on exponential survival data with
administrative censoring (RMST at τ = 4); step 3 the v0.5 code base on the step-1 data (separate R process via
`callr` + `pkgload::load_all`, because both packages are named SelectiveIntegrative; needs nleqslv, installed
2026-10-19 as a CRAN binary); step 4 intFRT `ec_borrow()` binary (no borrowing vs conformal selective borrowing).
Result on this Mac 2026-10-19: **ok**. Rerun 2026-12-02 after the switch to the snapshot (Linux, R 4.3.3): ok, every
number the same as the stored smoke_result.json to 2.2e-16 (that file is still the Mac run).

What the single smoke data set showed (one draw — not a property): continuous srEC kept 6/300 ECs, final 0.807
(sd 0.074) vs trial-only AIPW 0.801 (sd 0.126) and naive ACW-with-all-ECs 0.464 (biased); the share of biased ECs among
kept and rejected ECs was similar (33 % vs 33 %). Survival: 261/300 ECs kept, RMST(4) difference 0.236 vs trial-only
0.279 vs truth 0.253. intFRT: RD 0.215 (133 ECs kept) vs no-borrow 0.176, truth 0.180.

## Endpoint gaps

| endpoint | status |
|---|---|
| continuous | covered (candidates 1, 2, 3). SE: candidate 1's `estimate_hc` puts 1 where the paper's Eq. (4) has pr(b = 0 \| X), so its SE is too small (runs/5, coverage 0.76–0.81); `eq4_se/srec_eq4.R` calls `srEC()` with that term put back as the share of ECs kept, the "denom" variant of runs/5 (coverage 0.918, 0.948, 0.926); test `eq4_se/test_srec_eq4.R`. The package snapshot is not changed. |
| survival | code exists in candidate 1 (`srEC_Surv`; RMST / survival curve, no PH). **No standard error is returned** — the paper uses a bootstrap (B = 50); `boot/srec_surv_boot.R` does it (test: `boot/test_boot.R`, equal to runs/4 to 9.2e-16). Known quirk: the lasso response gets a +h/2 offset from `RMST.surv` prepending S(0) = 1 (run_M8_srEC.R header). Nuisance models are hard-coded `glm` / `coxph` (paper uses SuperLearner). |
| binary | intFRT has code (RD/RR/OR); neither paper defines the binary estimand for srEC (review table B10) |
| count | none |

## TODOs

- Done 2026-12-02: snapshot (codebase/packages/SelectiveIntegrative_Gaochenyin), bootstrap wrapper (`boot/`), selection
  quality in repeated simulation (runs/5: about 5 of 300 ECs kept; ACW.final unbiased, SE too small).
- Done 2026-12-20: continuous SE from Eq. (4) (`eq4_se/`), Steve's choice over a bootstrap.
- Note the doc/code swap in `srEC_Surv` (roxygen says `X.pred.c` = event model; the code uses `X.pred.f` for events).
