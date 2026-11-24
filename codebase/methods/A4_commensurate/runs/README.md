# A4 Commensurate prior — proposed validated reproducible runs (task 4)

Each run: saved input, fixed seed and hyperparameters, a trusted reference and a tolerance. Status as of 2026-10-19.

**Survival prototype, in progress:** `engines/tests/testthat/test-survival-commensurate.R` includes a one-interval fixed-tau adaptive-integration reference and a numerical pooled-limit check. On Windows with R 4.5.2 and process-local C++17 and big-object compiler flags, the one-interval fixed-tau Stan check passed: E[log hazard] -2.354960 versus adaptive integration -2.365779, and E[S(5)] 0.610895 versus 0.614119. Four chains, 2500 iterations, 1000 warmup, seed 12; max R-hat 1.000394, min effective sample size 4279, zero divergences. Both differences were below six Monte Carlo standard errors using the minimum effective sample size. This is one numerical case, not general validation. The psborrow2 cross-check below has been run. Five numbered survival records are saved as runs/6-10; none reproduces a published paper example. Run where Stan compilation is supported with `DYNBORROW_LOCAL_STAN=1` and `testthat::test_dir("tests/testthat", filter="survival-commensurate")` from `engines/`.

1. **exists:** `engines/tests/testthat/test-commensurate.R` — "psborrow2 (CmdStan) agrees with the rstan engine on the
   same model". Input: external 30% vs current 30% (concordant) and external 70% vs current 30% (conflict);
   4 chains × 5000 draws. Reference: psborrow2 0.0.5.1 (second implementation, CmdStan 2.40.0). Tolerance: p_c mean
   within 0.01, RD mean within 0.012, sd of p_c within 0.01, log posterior-median τ within 0.5. Ran on Rockfish
   (job 32154842, 2026-10-18, 27/27 assertions). To promote into `runs/1/`: copy input/params/seed and the Rockfish
   output into input.json / params.json / expected.json / actual.json.
2. **exists:** same file — fixed-τ limits. τ = 1e6 reproduces the pooled fit and τ = 1e-6 the current-only fit of
   the same Stan program within 0.01 / 0.015 on the p_c mean (Rockfish and CI run 39139331784, 2026-10-18).
   Reference: degenerate limits (pooling / no borrowing).
3. **TODO (Rockfish):** review T3-1, the one alignable configuration across definitions. Binary, a single historical
   data set, intercept-only; hdbayes `glm.commensurate(p.spike = 0, slab.mean = 0, slab.sd = s)` vs psborrow2
   `borrowing_hierarchical_commensurate("ext", prior_half_normal(0, s))`; compare hdbayes β[1] with psborrow2 α[1].
   Data: historical 60/230, current control 13/30 (no treatment arm, or treatment fixed). Seed 20261019,
   4 × 5000 draws. Tolerance: MCSE-based (|Δ mean| < 3 × combined MCSE).
4. **TODO (runs here):** psBayesborrow limits against closed form. A flat prior on the log-odds is the Haldane
   Beta(0, 0) on p, so with `noborrow` the control posterior is exactly Beta(13, 17) and with `fullborrow`
   Beta(73, 187). Input = smoke-test data, seed 20261019, 4 chains × 10000 iterations, balanced dummy covariate.
   Tolerance: |posterior mean p_c − closed form| < 3 × MCSE (smoke values 0.4355 vs 0.4333 and 0.2804 vs 0.2808).
   This validates psBayesborrow's plumbing, not the commensurate step.
5. **TODO (Rockfish):** MDS-1 View A (`stat_ai/master_dataset/data/mds1_counts.csv`, four external studies pooled,
   replicates 1–5, three settings) through the platform engine and psborrow2. Reference: psborrow2 (second
   implementation) for the posterior; `truth/mds1_truth.json` for the risk-difference estimand (bias, not agreement).
   MDS-1 has no commensurate reference script, so a tolerance file must be written (suggest the run-1 tolerances).

On this Windows setup, the local RStan 2.32.7 build used C++14 despite StanHeaders requiring newer code, and compiling with C++17 then hit the Windows object section limit. The test passed after setting `R_MAKEVARS_USER` for the process to a temporary file containing `CXX17FLAGS=-O0 -w -std=gnu++17 -Wa,-mbig-obj` (and the equivalent `CXX14FLAGS` and `CXXFLAGS`) and disabling the renv autoloader. This does not modify the user-wide R configuration. CmdStanR and the repository snapshot of psborrow2 were installed in a separate local library for the check below.

### A4 survival: matched psborrow2 PWE comparison (2026-11-23)

Local Windows, R 4.5.2, psborrow2 0.0.5.1, CmdStan 2.40.0 and rstan 2.32.7. Seed 731 generates 80 historical controls, 65 current controls and 65 treated subjects with exponential event times and administrative censoring at 12; common breaks 0, 4, 8, 12. The historical/current/treatment hazards used for generation are 0.11, 0.085 and 0.07; time is in arbitrary consistent units. Both fits use Normal(log(0.1), 0.7?) historical log-hazard priors, Normal(0, 0.5?) treatment log-HR prior and Gamma(2, 2) shared tau (shape/rate). Four chains, 2500 iterations, 1000 warmup; seeds 917 (rstan) and 918 (CmdStan); adapt_delta 0.99.

The psborrow2 0.0.5.1 PWE data preparation assigns Z0 to `ext` but the informative baseline prior to alpha1/Z1. For a like-for-like comparison only, the test passes an inverted `ext` indicator (historical 0, current control and treatment 1), and independently asserts event/exposure totals match every fitted interval. This is a documented test workaround, not a recommended use of the package's indicator or a change to its source.

| Posterior mean | Local engine | psborrow2 | Absolute difference | Six combined MCSE threshold |
|---|---:|---:|---:|---:|
| Control log hazard, interval 1 | -2.364882 | -2.363113 | 0.001769 | 0.021209 |
| Control log hazard, interval 2 | -2.601813 | -2.598591 | 0.003222 | 0.025347 |
| Control log hazard, interval 3 | -2.312426 | -2.307855 | 0.004572 | 0.025565 |
| Treatment log HR | -0.169061 | -0.170551 | 0.001489 | 0.025394 |
| Shared precision tau | 1.534057 | 1.538328 | 0.004271 | 0.098362 |
| Control survival at 8 | 0.506264 | 0.505308 | 0.000956 | 0.006579 |

RStan maximum R-hat 1.00046 and minimum parameter ESS 3899; CmdStan maximum R-hat 1.00088 and minimum bulk ESS 4398; both reported zero divergences. Both implementations use quantity-specific chain-based Monte Carlo standard errors; the local engine uses coda effective sample size and psborrow2 uses posterior MCSE. The thresholds are numerical checks, not evidence of operating characteristics.

Reproduce from `engines/` using R with `rstan`, `testthat`, `posterior`, the saved psborrow2 0.0.5.1 and CmdStanR available, `CMDSTAN` pointing to CmdStan 2.40.0, `DYNBORROW_LOCAL_STAN=1`, and `A4_REPORT_COMPARISON=1`; run `Rscript -e 'testthat::test_dir("tests/testthat", filter="survival-commensurate", reporter="summary", stop_on_failure=TRUE)'`. On this Windows machine, `R_MAKEVARS_USER` additionally pointed to the temporary flags described above.

### Numbered survival validation records

- [Run 6](6/CHECK.md): agreement, one interval, treatment and control data, fixed tau; 3D Gaussian quadrature.
- [Run 7](7/CHECK.md): historical/current conflict, fixed tau; 3D Gaussian quadrature.
- [Run 8](8/CHECK.md): zero current-control events, fixed tau; 3D Gaussian quadrature.
- [Run 9](9/CHECK.md): three-interval random-tau comparison with the psborrow2 snapshot.
- [Run 10](10/CHECK.md): engine at high fixed tau versus finite-tau and exact pooled-hazard quadrature.

Runs 6-8 use 100- versus 160-node convergence checks on independently computed quadrature and quantity-specific chain MCSE. These are synthetic numerical cases, not operating-characteristic studies. Run 9 uses quantity-specific chain MCSE for both fits; its result files preserve those thresholds. All remain subject to independent review.

To rerun the full A4 survival validation suite without silently skipping either Stan reference check, configure the R library and CmdStan installation, then run from the repository root: `Rscript codebase/methods/A4_commensurate/code/survival_validation/run.R`. Set `A4_R_LIBRARY` and `CMDSTAN` when using separate installations. The runner configures the needed Windows flags for its process, checks required packages and CmdStan version, and fails if a required test is skipped. Independently verify the Gaussian-quadrature references with `python codebase/methods/A4_commensurate/code/survival_validation/reference.py 160`.
