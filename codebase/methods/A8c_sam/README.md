# A8c — SAM prior (self-adapting mixture prior)

Yang, Zhao, Nie, Vallejo & Yuan (2023), *Biometrics* 79(4):2857–2868 (review row A8c, was A9; register id `SAM`).
The control-arm prior is a two-component mixture of an informative prior built from the historical controls (pooled
Beta or a MAP prior) and a vague prior. The mixing weight is not prespecified: it is computed from the current control
data by a likelihood-ratio test of H0: θ = θ̂_h against H1: θ = θ̂_h ± δ, where δ is a clinically significant difference,
w = R/(1+R) with R = L(θ̂_h) / max{L(θ̂_h+δ), L(θ̂_h−δ)} (paper eq. 3; SAMprior computes the reciprocal and w = 1/(1+R')).
The posterior is the conjugate mixture update, so everything is closed form.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| 1 | **SAMprior** (`SAM_weight`, `SAM_prior`, `get_OC`, `calibrate_cutoff_*`, `post_summary_*`, `PS_prior`) | cran (GitHub source by the first author) | 3.0.0 (CRAN 2026-04-27; loaded 3.0.0) | https://github.com/pengyang0411/SAMprior · https://cran.r-project.org/package=SAMprior | binary (`betaMix`), continuous (`normMix`), exponential survival (`gammaMix`, `likelihood = "exp"`; no OC functions) | `codebase/packages/SAMprior` (commit 903e2e3, 2026-04-27) |
| 2 | Yang et al. 2023 journal supplement `code/code.R` (calls SAMprior 1.0.0: `SAM_weight`, `SAM_prior`, `get_OC` on the ASAS20 MAP example) | journal supplement | written for SAMprior 1.0.0 (2023-08) | https://doi.org/10.1111/biom.13927 (supplementary material) | binary, continuous (examples only) | not saved in `codebase/packages`; local copy `stat_ai/borrowing_review/papers/31_Yang2023_SAM_code_biom13927.zip` |
| 3 | `engine_sam_samprior` (platform adapter: pooled Beta or MAP informative prior → SAMprior → `RBesT::postmix`) | in-house | borrowengines 0.1.0 | `engines/R/15_engine_sam.R` (this repository) | binary | in-house file in `engines/` |

Also seen, not evaluated: the SAM Shiny app at https://trialdesign.org (web tool, no code); CRAN `BDIB` 0.1.1 (published
2026-10-18) implements a self-adapting mixture prior for *longitudinal* data with informative dropout — a different
model, not reviewed.

**We use SAMprior 3.0.0.** It is the authors' own package, it is on CRAN, it is already in the engines renv library
(RBesT 1.12.0 backend, no compilation), and the platform engine `engines/R/15_engine_sam.R` wraps exactly this call chain.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A8c_sam/smoke_test.R      # ~1 s; writes smoke_result.json
```

Historical controls 20/80, current control 13/30, treatment 18/30, δ = 0.15, informative prior Beta(21, 61) (pooled
history on Beta(1,1)), vague Beta(1,1), LRT weight. Result on this Mac (2026-10-19, R 4.5.1, SAMprior 3.0.0, RBesT 1.12.0):
w = 0.1029 (current rate 0.433 vs historical 0.256 is a conflict), equal to the paper's formula to 1e-10; posterior mean of
p_c = 0.4268, equal to the hand-coded conjugate mixture update to 1e-10; P(p_t > p_c) = 0.906. Status **ok**.

## Versions

Loaded SAMprior 3.0.0 = review table = snapshot = engines renv.lock. RBesT loaded 1.12.0; the review table (2026-09) cites
RBesT 1.11-0. Both binaries were built under R 4.5.2 and load in R 4.5.1 with a warning only. The explainer's remark
"version 2.0.0 installed locally" refers to an older install (MDS-1 time); it no longer applies to this library.

## Jiayue validation update (2026-11-13; awaiting maintainer review)

From the repository root, in an R environment with SAMprior 3.0.0 and RBesT 1.12.0, run:

```bash
Rscript codebase/methods/A8c_sam/code/jiayue_validation/run_all.R --fresh
```

This command recalibrates the cutoffs, evaluates analytic operating characteristics (OC), simulates 2,000 trials per scenario, runs independent checks, and rebuilds the run records. Dependencies are not installed automatically. Set `SAM_VALIDATION_LIB` to an existing R library if needed. To audit the saved files without recomputing:

```bash
python3 codebase/methods/A8c_sam/code/jiayue_validation/verify.py
```

| Run | Purpose | Local result |
|---|---|---|
| 1 | Binary LRT weight formula | 8/8 checks passed |
| 2 | Binary conjugate mixture posterior | 32/32 checks passed |
| 3 | MDS-1 reference archive | Not run: external fixed inputs and answers unavailable |
| 4 | Table 1, Case 1, SAM column | 8/8 scenarios within three paper MCSEs |
| 5, 6, 7 | Table 2, three effect-size cases, SAM column | 24/24 scenarios within three paper MCSEs |
| 8 | Continuous adapter and raw-data/summary-data agreement | 11/11 checks passed |
| 9 | Independent checks and combined comparisons | 36/36 independent checks; 32 scenarios with 2,000 simulated trials each |

Reference: Yang et al. (2023), DOI [10.1111/biom.13927](https://doi.org/10.1111/biom.13927), equations (3), (5), and (6). SAMprior 3.0.0 evaluates OC analytically; the separate fixed-seed simulations and their inputs are saved explicitly. Analytic evaluation must not be described as 2,000 simulated trials. Each run's `CHECK.md` reports differences, tolerances, and outcomes.

### Reconstruction assumptions and limitations

For binary outcomes, the informative prior is Beta(121,181), and `theta_h` is its mean, 121/302. For continuous outcomes, sigma=3 is treated as known, the historical mean is zero, the informative prior is N(0,9/n_h), and the vague and treatment priors are N(0,9). Cutoffs are recalibrated to 5% type I error under congruence, following the main-text rule. The authors' original SI cutoffs, historical records, and seed were unavailable; this is not an exact replay of their original environment.

Eight auxiliary continuous NP/Mix50 comparisons remain outside the paper-based tolerance. PP and CP were not rerun. See [the result report](runs/9/RESULTS.md) and [source notes](code/SOURCE.md).

The repository records 16 earlier independent MDS-1 confirmations. This run did not obtain the original `stat_ai/master_dataset` archive and does not recertify that historical result. Survival OC, including Table S4, remains deferred under Steve's 2026-11-10 decision. Counts are outside the first release; PWE, Weibull, and AFT extensions were not developed.

The overall status remains **partially validated**, pending maintainer review. This submission does not change the platform register, shared checklist, or upstream package snapshots. Neither Rockfish validation nor the complete repository test suite was run.
