# own_projects/ — borrowing methods already implemented in Steve's research code

Added 2026-10-19 (extended 2026-10-20 with RWD_lang, RWD_two_steps and MDS-1, and a search of Posit Cloud and the MacBook research folders for power-prior runs) after Steve pointed out that his own projects on Rockfish (`~/research_project/`) already run many of
the checklist's methods. Three read-only audits (one per project) mapped every borrowing method in that code to a
checklist row and graded the correctness evidence; this folder keeps a copy of each competitor / baseline
implementation and the evidence files, so the checklist's `own_project_use` column points at something in the
repository. Steve's own methods (the WOW / WAIC gate, the T-RECS Bayesian two-step, the multi-type PWE model) are not
copied: they are not checklist rows.

| Folder | Project on Rockfish | Paper | Methods copied (checklist row) |
|---|---|---|---|
| `WAIC_gated/` | `~/research_project/WAIC_gated` (branch codex/codex) | WOW, Biometrics R1 (BIOM2025648M) | Mix50 = robust MAP (A5, inline RBesT calls in `Simulation/{7,9}/main_script.R`), EB-rMAP (A6, `func/EB_rMAP_func.R`, also the supplement copy), SAM (A8c, inline SAMprior calls), test-then-pool "TTP" (A14, `func/TAP_function.R`), PIP (B12, `func/PIP_functions.R`) |
| `RWD_survival/` | `~/research_project/RWD_survival` (main) | T-RECS survival hybrid-control paper | case-weighted power prior "casew_ppp" (B5, `R/func/ppp_method/freq_ppp.R`), Tan two-step (B9, `R/func/TAN_method.R`), PSKM (B3, `R/func/PSKM.R`), SrEC (B10, `R/func/Selective_integrate.R`, `SrEC_orginal_func.R`), exponential SAM (A8c, `R/func/SAM_survival.R`), case-weighted commensurate (B5 variant, `commensurate_ppp.R`, unused), the paper's driver and data generator (exp 25) |
| `multi_type_data/` | `~/research_project/multi_type_data` (codex/type1-only-bayes-multi-type) | Type I / II survival borrowing (in progress) | competitor adapters for TAN, SrEC, freq_ppp, CWPP (`R/func/competitors/`) and the method files they call |
| `RWD_lang/` | `~/research_project/RWD_lang` (main; shared with Lang Lang, `thepianistalex`) | continuous hybrid-control study, 2025 | PS-SAM (B4, inline SAMprior calls in `R/experiment/{26,27}/parallel_comparison.R`), PS composite likelihood (B2, `pslik_func.R`), two-group BHM (A7, `map.stan`), continuous case-weighted power prior (B5 variant, `bayes_ppp_func.R`), continuous srEC (B10, `SelectiveIntegrative_corrected_func.R`), Golchi covariate-similarity weights (`golchi_func.R`, no checklist row) |
| `RWD_two_steps/` | `~/research_project/RWD_two_steps/4_8_TypeIE` (not a git repository) | 2024 survival type I study | piecewise-exponential power prior with a data-derived weight (A1, `Powerprior_Exp.stan`) |

`MANIFEST.tsv` in each folder lists every copied file with the last commit touching it, its md5 and the branch. In
`RWD_survival` nearly all method files were last touched by the bulk commit `8842fa3` (2026-03-08, "sync rockfish
state"); their earlier history is not in git. `evidence/` holds result summaries: T-RECS exp 25–27 per-scenario
`summary_metrics.csv` (the paper's experiments) and the fixed-weight casew_ppp diagnostic (`tmp_plots/`, outside the
repository on Rockfish); multi_type_data exp/7 and exp/10 competitor summaries; WAIC_gated competitors run on MDS-1
(`mds1_validation/waic_gated_on_mds1.csv`, 200 replicates per setting).

Do not edit these copies. Fixes belong in the project repositories on Rockfish (each has its own rules: ask Steve
before changing anything there), then re-copy.

## Correctness evidence, in short (details in each method's status.json, field `own_project_use`)

| Row | Implementation | Evidence | Grade |
|---|---|---|---|
| A5 | RBesT 1.8-2 `robustify(weight = 0.5)` on a single-source conjugate prior, binary + continuous (WOW) | official package, standard call; in the paper; MDS-1 congruent bias +0.0003 | MODERATE (package) |
| A8c | SAMprior 2.0.0 `SAM_weight` (LRT) + `SAM_prior`, binary + continuous (WOW) | official package, standard call; in the paper | MODERATE (package) |
| A8c | `SAM_survival.R` exponential SAM (RWD) | follows SAMprior's documented `gammaMix` route; never run at scale | WEAK |
| A14 | `TAP_function.R` test-then-pool, Fisher / z-test at 0.05 (WOW) | closed form, low risk; no test | WEAK |
| A6 | `EB_rMAP_func.R` = the authors' `EBrmap::EB_rMAP` with two edits (WOW) | checked 2026-10-20 (`methods/A6_eb_rmap/compare_steve_vs_authors.R`): binary weights identical to the authors' (max difference 0); **continuous: the prior-predictive check uses the vague prior's SD instead of `sigma(rmap)`** — identical when the vague SD equals the data sigma, weights differ by up to 0.64 with vague SD 10 and sigma 3 | binary STRONG, continuous differs from the authors |
| B12 | `PIP_functions.R`, in-house, ~190 lines (WOW) | checked 2026-10-20 (`methods/B12_pip/smoke_test.R`, `compare_wow_vs_mds1_reference.py`): normal agrees with the exact rule and the authors' closed form; binary Monte Carlo rule picks a smaller psi under strong conflict (median 0.16 vs exact 0.24), equals the exact MDS-1 reference in 70 / 75 replicates (all within one grid step) where conflict is small | continuous MODERATE, binary flagged |
| B9 | `TAN_method.R`, Cox in both steps (same md5 in RWD and multi_type) | weight formula matches Tan et al. 2022; null type I 0.044–0.066 (T-RECS, c = 5), clean null size 3.2–4.4 % (multi_type exp/7, c = 10); no independent implementation of the Cox version (the MDS-1 22-column match is for the exponential version `tan_exp_twostep`, the checklist's chosen code) | MODERATE |
| B3 | `PSKM.R`: psrwe 3.2 strata and weights + in-house RMST combination and bootstrap (RWD) | checked 2026-10-20 (`methods/B3_pskm/compare_pskm_vs_psrwe.R`): point estimate equals `psrwe_survrmst` to 5.6e-16 on 18 data sets; standard errors differ by design (stratified bootstrap); null type I 0.042–0.058 | STRONG (point estimate) |
| B10 | patched copy of SelectiveIntegrative 2.0 (only `drop = FALSE` changes vs the package) | in the paper; **unexplained bias in exp 26 no-shift cells (+0.087 PH, +0.176 non-PH), even for the trial-only variant**; size about 2× nominal under truncated Type I (multi_type) | MODERATE, flagged |
| B5 | `freq_ppp.R`, in-house rewrite of Kwiatkowski et al. 2024 (RWD) | model and shrinkage match the authors; deviates from the authors' code in five places (no residual-time imputation for external survivors, censoring model, global-discount steepness, p* = 1 vs 3, fixed cutpoints); null bias −0.128 with type I 0.008–0.010; fixed-weight check: GLM unbiased, Box weights +0.029 | MODERATE, deviations |
| B5 | `freq_ppp.R` copy in multi_type | **RMST interval lookup predates the RWD fix of 2026-03-19** (first segment uses the second interval's hazard; exp/7 has equal baselines so the effect is small, decisions use log-HR); clean-data RMST bias −0.23 to −0.53 unexplained | BUGGY |
| B5 | `commensurate_ppp.R` (case-weighted commensurate; RWD, multi_type) | interval dummies off by one, second covariate unidentified with one covariate; never used (`run_stan = FALSE`) | BUGGY, unused |
| B4 | SAMprior 2.0.0 `PS_prior.norm` + SAM, continuous (RWD_lang exp 26 / 27, 1000 seeds x 8 cells) | official package, standard calls; results processed | MODERATE (package) |
| B2 | psrwe `psrwe_compl` continuous (RWD_lang exp 16–27) | official package, standard route | MODERATE (package) |
| A7 | `map.stan`, two-group BHM, continuous (RWD_lang) | in-house Stan, no check | WEAK |
| A1 | `Powerprior_Exp.stan`, PWE power prior with data-derived weight (RWD_two_steps, 2024) | in-house rstan, no check | WEAK |
| A5 | multi-study `gMAP` (MDS-1 prefit, stat_ai/master_dataset) | Mix50 answers re-derived independently, 8.3e-16 | STRONG |
| A1 / A2 | BayesPPD / NPP | never called anywhere: Incorp_His on Rockfish and its Posit Cloud copy ("Power table follow SAM binary", opened 2026-10-20) have only commented-out `two.grp.random.a0` calls and no power-prior results; the MacBook research folders (`~/Documents/Study/JHU/Research`) load BayesPPD in three scripts without calling it; the April 2024 Posit project "theta_ctr VS power(...) Calibrate differently" (opened 2026-10-20) has six commented-out calls, and its December 2023 workspaces hold an empty `power_matrix_PPD`; the November-December 2023 Posit projects were not opened | — |
