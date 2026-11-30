# B4 runs/4: reproduction of the Zhao et al. (2025) simulation study

Result: partially reproduced, `pass: false`. The 38 internal checks pass. Of the 14 groups of paper numbers, 3 agree
in full (every number within 3 combined SE): the normal cutoffs of Table A1, type I error / power with Table A1's
cutoffs and bias, both for the six methods other than PS-CP. EPSS (81/96) and MSE (48/96) only partly agree, the binary
cutoffs of the paper are all lower than ours, and PS-CP is not reproduced under either reading of its prior.

Paper: Zhao, Yang, Laird, Chen & Yuan (2025), J Biopharm Stat 35(6):1066-1082, section 3: Table A1 (cutoffs), Figures
1-4 (type I error / power, bias, MSE, EPSS) and Figure A1 (mixture weight). Values in `expected.json`: Table A1 typed
from the PDF, bars read from the vector drawing (`extract_bars.py`; reading error ≤ 0.02 for EPSS, 1e-4 elsewhere).

| group | within 3 SE | max \|z\| |
|---|---|---|
| Table A1 cutoffs, normal | 10/10 | 2.84 |
| type I error / power with Table A1's cutoffs, six methods | 96/96 | 2.30 |
| bias (the paper plots −bias), six methods | 96/96 | 1.35 |
| Table A1 cutoffs, binary | 6/10 ✗ | 8.04 |
| type I error / power with our own cutoffs, six methods | 94/96 ✗ | 3.29 |
| EPSS, six methods | 81/96 ✗ | 21.49 |
| MSE, six methods | 48/96 ✗ | 8.22 |
| Figure A1, posterior / prior weight | 21/48, 17/48 ✗ | 129.6, 109.3 |
| PS-CP, both readings: type I / power (our C, Table A1 C), bias, MSE, EPSS | 30/64, 32/64, 25/64, 1/64, 0/64 ✗ | up to 412.6 |

What explains the misses:
- MSE: the paper's No-borrow MSE (0.0046 binary, 0.35 normal) matches 100 treated patients, 16 of 16 bars; with the
  200 in the text we get 0.0032-0.0036 and 0.26-0.28. Its power bars do match 200 (No-borrow 0.61-0.65; with 100,
  0.50-0.52; paper 0.63-0.68).
- Figure A1 draws the same values in all four panels, and they match our scenario S3 in 24 of 24 bars.
- Bias: the paper's bars have the opposite sign to θ_t − θ_c in all 111 bars clearly away from 0.
- EPSS: PS matching keeps 0.1 to 4.6 more historical controls than the paper.
- PS-CP: the prior is printed as "log(τ) ~ InverseGamma(0.01, 0.01)", run as written and as 1/τ ~ IG(0.01, 0.01).
  Neither gives the paper's combination for PS-CP_M at φ = 1 (type I error 0.369, bias −0.070, EPSS 104).

Cutoffs (ours: 10,000 null runs, bootstrap SE; z with the paper's SE for 2,000 runs):

| method | binary ours | paper | z | normal ours | paper | z |
|---|---|---|---|---|---|---|
| No-borrow | 0.9503 | 0.941 | 2.1 | 0.9482 | 0.948 | 0.0 |
| SAM prior | 0.9561 | 0.948 | 1.7 | 0.9530 | 0.957 | −0.7 |
| PS Matching | 0.9705 | 0.963 | 2.1 | 0.9615 | 0.965 | −0.7 |
| PS-SAM_M | 0.9683 | 0.957 | 3.1 | 0.9616 | 0.962 | −0.1 |
| IPTW | 0.9742 | 0.972 | 0.6 | 0.9696 | 0.972 | −0.6 |
| PS-SAM_W | 0.9723 | 0.970 | 0.6 | 0.9676 | 0.968 | −0.1 |
| PS-CP_M printed / variance_ig | 0.9687 / 0.9524 | 0.937 | 8.0 / 3.4 | 0.9599 / 0.9458 | 0.961 | −0.2 / −2.4 |
| PS-CP_W printed / variance_ig | 0.9729 / 0.9545 | 0.943 | 7.9 / 2.6 | 0.9669 / 0.9492 | 0.964 | 0.7 / −2.8 |

Bars within 3 SE, of 16 per method (4 scenarios × 2 φ × with / without confounder):

| method | type I / power (our C) | (Table A1 C) | bias | EPSS | MSE |
|---|---|---|---|---|---|
| No-borrow | 16 | 16 | 16 | 16 | 0 |
| SAM prior | 16 | 16 | 16 | 16 | 8 |
| PS Matching | 14 | 16 | 16 | 6 | 13 |
| PS-SAM_M | 16 | 16 | 16 | 14 | 9 |
| IPTW | 16 | 16 | 16 | 13 | 7 |
| PS-SAM_W | 16 | 16 | 16 | 16 | 11 |
| PS-CP_M printed / variance_ig | 6 / 8 | 4 / 9 | 5 / 7 | 0 / 0 | 1 / 0 |
| PS-CP_W printed / variance_ig | 6 / 10 | 6 / 13 | 4 / 9 | 0 / 0 | 0 / 0 |

Design (all settings in `params.json`): 200 treated, 100 current controls, 300 historical controls, three covariates;
φ ∈ {0.25, 1} and historical covariate shifts S1-S4; logit (binary) and linear (normal) outcomes with the paper's
coefficients; X3 is the unmeasured confounder, left out of the PS model; PS matching 2:1 with caliper 0.2 SD; IPTW with
Kish n*; SAM with CSD 0.15 (binary) and 1 (normal); decision P(θ_t − θ_c > 0) > C, C calibrated to 5 % at φ = 0.
10,000 null runs per endpoint for the cutoffs, 2,000 runs per scenario.

Internal checks (38): IPTW prior = SAMprior::PS_prior; matched set = MatchIt; SAM weight = closed-form LRT; binary
P(θ_t > θ_c) = RBesT::pmixdiff; normal No-borrow ESS; grid ELIR = RBesT; PS-CP posteriors = grid integration; true risk
difference = Monte Carlo; replicates 1-2 of every raw file rerun: identical.

With the historical data fixed (`conditional_cutoff.R`, SAMprior::calibrate_cutoff_bin_2arm, 20 data sets at φ = 0)
the cutoffs are SAM 0.9362-0.9394 and PS-SAM_W 0.9357-0.9395, against 0.9561 and 0.9723 when the history is redrawn.

Rerun:
```
cd codebase/methods/B4_ps_sam/runs/4
Rscript run.R calib binary 10000; Rscript run.R calib normal 10000          # about 15 + 20 min on 2 cores
for S in S1 S2 S3 S4; do Rscript run.R scen $S 2000; done                   # about 3-9 min each
Rscript run.R cpcalib binary 10000; Rscript run.R cpcalib normal 10000      # about 12 + 14 min
for S in S1 S2 S3 S4; do Rscript run.R cpscen $S 2000; done                 # about 9-12 min each
Rscript compare.R                                                           # 1 min -> actual.json
Rscript conditional_cutoff.R                                                # 3 min -> conditional_cutoff.json
```
`raw/` (16 MB) is not committed; `seed.txt` regenerates it. SAMprior 3.0.0, RBesT 1.12.0, MatchIt 4.8.1.
