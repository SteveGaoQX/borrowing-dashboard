# B4 runs/4: reproduction of the Zhao et al. (2025) simulation study

Zhao, Yang, Laird, Chen & Yuan (2025), J Biopharm Stat 35(6):1066-1082, section 3: Table A1 (cutoffs), Figures 1-4
(type I error / power, bias, MSE, EPSS) and Figure A1 (average mixture weight).

Verdict (actual.json `verdict`, `pass`; every number of expected.json counted, a group passes when every number in it
is within 3 combined SE): **partially reproduced, `pass: false`.** The 38 internal checks pass. Of the 14 groups of
paper numbers (`paper_checks`), 3 pass:

| group | within 3 SE | max \|z\| | |
|---|---|---|---|
| Table A1 cutoffs, normal (10 rows, incl. PS-CP and No-borrow with 100 treated) | 10/10 | 2.84 | ✓ |
| type I error / power with Table A1's cutoffs, six methods other than PS-CP | 96/96 | 2.30 | ✓ |
| bias (the paper plots −bias), six methods | 96/96 | 1.35 | ✓ |
| Table A1 cutoffs, binary | 6/10 | 8.04 | ✗ (binary cutoffs of the six methods: 5/6; the paper's are lower by 0.002-0.011) |
| type I error / power with our own cutoffs, six methods | 94/96 | 3.29 | ✗ |
| EPSS, six methods | 81/96 | 21.49 | ✗ |
| MSE, six methods | 48/96 | 8.22 | ✗ (the paper's No-borrow MSE matches 100 treated patients, not 200) |
| Figure A1 posterior weight / prior weight, SAM prior, PS-SAM_M, PS-SAM_W, every scenario | 21/48, 17/48 | 129.6, 109.3 | ✗ (Figure A1 draws scenario S3 in all four panels; against S3: 24/24) |
| PS-CP_M and PS-CP_W, both readings of the τ prior: type I error / power (our cutoffs, Table A1's), bias, MSE, EPSS | 30/64, 32/64, 25/64, 1/64, 0/64 | up to 412.6 | ✗ (not reproduced under either reading) |

## Design

Every setting printed in section 3.1, listed in `params.json`:
- trial: 200 treated, 100 current controls, 300 historical controls; three covariates;
- φ ∈ {0.25, 1}, with the four historical covariate shifts S1-S4;
- outcomes: logit model (binary) and linear model (normal) with the paper's coefficients;
- the unmeasured confounder is X3, left out of the PS model;
- PS matching: 2:1, caliper 0.2 SD of the logit PS; IPTW: Kish n*;
- SAM: likelihood-ratio weight with CSD 0.15 (binary) and 1 (normal);
- decision P(θ_t − θ_c > 0) > C, with C calibrated per method to 5% type I error at φ = 0.

Where the paper is silent, the choices are listed in `params.json` (for example: IPTW trimming [0.1, 0.9], the normal
vague component = SAMprior's unit-information prior, ESS by ELIR).

PS-CP's prior is printed as "log(τ) ~ InverseGamma(0.01, 0.01)". It is run in two readings:
- printed: as written;
- variance_ig: 1/τ ~ IG(0.01, 0.01).

Runs:
- calibration: 10,000 null runs per endpoint at φ = 0;
- scenarios: 2,000 runs per scenario × φ; the with- and without-confounder analyses use the same data.

The paper's numbers are in `expected.json`. Table A1 comes from the PDF text. The bar heights are read from the
vector drawing of the figures (`extract_bars.py`); the reading error is at most 0.02 for EPSS and 1e-4 elsewhere.

## Result (actual.json)

**Cutoffs (Table A1).** Ours: 10,000 runs, with a bootstrap SE. z uses our SE and the paper's SE (assuming 2,000
runs).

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

All eight binary cutoffs of the paper lie below ours.

**Figures 1-4.** Each count is the number of bars, out of 16 (4 scenarios × 2 φ × with / without confounder), within
3 combined SEs of the paper:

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

- **Bias sign.** The paper's bias bars have the opposite sign to the bias of θ_t − θ_c in all 111 bars where both are
  more than 3 SE from zero; the bias column compares −bias. Largest difference for the six methods: 0.016.
- **Type I error / power.** Largest difference for the six methods: 0.048 with our C, 0.035 with the paper's C.
- **EPSS.** PS matching keeps 0.1 to 4.6 more historical controls than the paper (mean 2.5).
- **MSE.**
  - No-borrow: the paper's MSE (0.0046 binary, 0.35 normal) matches our No-borrow with only 100 of the treated
    patients, 16 of 16 bars (|z| ≤ 1.7). With 200 treated patients (the paper's text) we get 0.0032-0.0036 and
    0.26-0.28.
  - The power bars match 200 treated patients: No-borrow power 0.61-0.65 with 200, 0.50-0.52 with 100; paper
    0.63-0.68.
  - IPTW and PS matching at φ = 0.25: the paper's MSE is below ours (binary 0.0019 vs 0.0025). It is also below what
    the treatment arm alone contributes with 100 patients (0.0024).
- **Figure A1.** All four panels (S1-S4) carry the same values. They match our scenario S3 in 24 of 24 bars. Each
  position holds two bars: the visible one is the posterior mixture weight and the one drawn underneath is the prior
  weight w. Against S1, S2 and S4: 3, 2 and 10 of 24 bars agree.
- **PS-CP.**
  - variance_ig gives EPSS 96-158, close to the paper's 88-142 but outside MC error in every bar. printed gives
    115-360.
  - The paper's PS-CP_M at φ = 1 without the confounder (S1) has type I error 0.369 and bias −0.070 next to an EPSS
    of 104. Neither reading gives that combination (0.185 / −0.050 / 191 printed; 0.075 / −0.015 / 109 variance_ig).

**Fixed-history cutoff (platform convention).** `conditional_cutoff.R` runs SAMprior::calibrate_cutoff_bin_2arm. The
historical data are fixed, and the type I error is exact at θ_t = θ_c = mean of the informative prior. Over 20
historical data sets at φ = 0 the cutoff is:
- SAM 0.9362-0.9394 (median 0.9381), against 0.9561 when the historical data are redrawn;
- PS-SAM_W 0.9357-0.9395 (median 0.9379), against 0.9723.

**Internal checks (38).** The simulation code against independent references:
- IPTW prior = SAMprior::PS_prior with the paper's Beta(1, 1) added (binary), and the same prior (normal);
- matched set = MatchIt with the logit PS given as the distance;
- SAM weight = closed-form LRT;
- binary P(θ_t > θ_c) = RBesT::pmixdiff;
- normal No-borrow ESS = 100 + s_c²/s_h²;
- grid ELIR = RBesT ELIR;
- PS-CP posteriors = brute-force grid integration;
- PS-CP merged V points = every V point (≤ 2e-7);
- true risk difference (0.125740) = Monte Carlo;
- replicates 1-2 of every raw file rerun with the committed code: identical.

## Rerun

```
cd codebase/methods/B4_ps_sam/runs/4
Rscript run.R calib binary 10000; Rscript run.R calib normal 10000          # about 15 + 20 min on 2 cores
for S in S1 S2 S3 S4; do Rscript run.R scen $S 2000; done                   # about 3-9 min each
Rscript run.R cpcalib binary 10000; Rscript run.R cpcalib normal 10000      # about 12 + 14 min
for S in S1 S2 S3 S4; do Rscript run.R cpscen $S 2000; done                 # about 9-12 min each
Rscript compare.R                                                           # 1 min -> actual.json (verdict, pass, paper_checks)
Rscript conditional_cutoff.R                                                # 3 min -> conditional_cutoff.json
```

The per-replicate files in `raw/` (16 MB) are not committed. `seed.txt` gives the seeds that regenerate them.
Package versions: SAMprior 3.0.0, RBesT 1.12.0, MatchIt 4.8.1.
