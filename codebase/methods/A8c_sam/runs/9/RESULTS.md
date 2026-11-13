# A8c SAM validation report

Date: 2026-11-13. This work covers binary and continuous simulation validation. Survival OC remains deferred, and counts are outside the first-release scope. No platform register, shared checklist, or upstream package snapshot was modified.

## Results

| Task | Local result | Run |
|---|---|---|
| Binary LRT weight formula | 8/8 passed; absolute tolerance 1e-10 | 1 |
| Binary conjugate posterior | 32/32 passed; absolute tolerance 1e-8 | 2 |
| MDS-1 M1_SAM | Not rerun: external fixed data, MAP prior, and answers unavailable | 3 |
| Table 1 Case 1, SAM column | 8/8 scenarios within three paper MCSEs | 4 |
| Table 2, SAM column | 24/24 scenarios within three paper MCSEs | 5–7 |
| Continuous adapter | 11/11 passed, including Crohn, raw/summary agreement, and independent conjugate updates | 8 |
| Independent numerical references | 36/36 passed: 32 analytic OCs and four maximum per-trial posterior-probability error checks | 9 |
| Fixed-seed simulations | 32 scenarios × 2,000 = 64,000 simulated trials; all scenario rates agree with analytic OC within three simulation MCSEs | 4–7 |

The 51 platform checks are targeted SAM checks, not the complete repository test suite. The 36 independent checks include aggregate maximum-error checks, not 36 individual simulated trials.

## What was checked

SAM mixes an informative historical prior with a vague prior and computes a data-dependent weight. The first validation layer runs the saved, unchanged platform functions against independently coded likelihood ratios and Beta/normal conjugate updates.

The second layer reconstructs the paper's scenarios. Each method's success cutoff is calibrated to 5% type I error under congruence and no treatment effect, then evaluated under the remaining scenarios. SAMprior 3.0.0's OC functions are analytic; a separate fixed-seed simulation generates 2,000 trials per scenario and calls the official posterior-summary functions. All trial inputs and posterior probabilities are retained. Analytic calculations are not labeled as simulated trials.

## Settings and limits

**Binary:** n_h=300, x_h=120, n=150, n_t=300, delta=0.10; informative Beta(121,181), vague/treatment Beta(1,1). The official OC route uses the informative prior mean, 121/302, as theta_h; it is not exactly 0.4.

**Continuous:** historical mean zero; known sigma=3. The three (n_h,n,n_t) settings are (350,175,350), (60,30,60), and (30,12,24); delta=0.6, 1.5, and 2.4. Informative prior N(0,9/n_h); vague/treatment priors N(0,9). This uses the official analytic engine's known-sigma route, without per-trial variance estimation.

The authors' original historical records, seed, and SI cutoffs were unavailable. Cutoffs are recalibrated using the main-text rule and saved in each run's `calibrations.json`. They were not tuned using conflict scenarios. This is a documented reconstruction, not an exact replay of the original environment.

## Paper comparisons and tolerances

Reference cells were transcribed from the paper's public PMC manuscript, Tables 1 and 2. Analytic OC is compared with the paper using absolute tolerance `3*sqrt(p_paper*(1-p_paper)/2000)`. All 32 SAM comparisons pass.

New simulations are compared separately with analytic OC using three simulation MCSEs based on the analytic rate. Comparisons with the paper use three combined MCSEs for the two independent simulations. All 32 scenarios pass both rules. The two criteria are stored separately.

NP and Mix50 are auxiliary comparisons; PP/CP were not rerun. Both auxiliary binary columns pass 8/8. Continuous NP passes 19/24 and Mix50 passes 21/24 under the same paper criterion. The eight auxiliary discrepancies remain in `paper_comparison_unresolved_auxiliary.csv`. This report does not claim that every method in the paper's tables was reproduced successfully.

## Outstanding work

- MDS-1 requires the fixed data, MAP prior, adapter, reference script, answers, and tolerances from `stat_ai/master_dataset`. Earlier repository claims are retained as historical evidence, not this run's recertification.
- Survival Table S4 and other survival OC remain deferred under the agreed schedule.
- Platform integration decisions, Rockfish validation, and the complete repository test suite are outside this submission.

The binary/continuous evidence can be submitted for review. The overall A8c status remains **partially validated**.

## Files

`paper_comparisons.csv` contains paper values, analytic results, differences, tolerances, and pass flags. `seeded_simulation_comparisons.csv` contains the separate simulation comparisons. `engine_checks.csv` and `independent_checks.csv` cover computational checks. `SAM_paper_comparison.png` compares the SAM paper values, analytic calculations, and new simulations. Numbered runs retain inputs, parameters, seed, expected/actual records, and CHECK tables. Source provenance and reproduction instructions are in `code/SOURCE.md` and `code/jiayue_validation/REPRODUCE.md`.
