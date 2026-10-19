# A8 — Elastic prior (Jiang, Nie & Yuan 2023)

Jiang L, Nie L, Yuan Y (2023). Elastic priors to dynamically borrow information from historical data in clinical trials.
*Biometrics* 79(1):49–60 (arXiv 2009.06083; PMC11840877). Review row A8, register id `ELASTIC_PRIOR`
(`implementation_needed`). The elastic prior takes the posterior of the control parameter given the historical data under a
vague prior, π(θ | D_h), and inflates its variance by 1/g(T), where T is a congruence statistic between the historical and
current control data and g is a monotone **elastic function** (logistic or step) mapping T to (0, 1). g is fixed before the
trial by simulation, from a clinically significant difference δ and a power–type-I utility, so borrowing is strong when the
data agree and switches off when they differ by about δ; the prior effective sample size is simply g(T)·n_h.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| — | **none** — no implementation of the patient-level elastic prior exists | — | — | — | — | — |

Related code that is **not** an implementation of A8 (listed so nobody mistakes it for one; not counted in `codebase_links`):

| name | kind | version | URL | what it is | snapshot |
|---|---|---|---|---|---|
| the-code-of-ECP | authors' scripts (README only) | commit 4250b71 (2024-07-08) | https://github.com/xiaoxiao647/the-code-of-ECP | repository cited by Huang et al. 2025 (*elastic commensurate prior*, normal + binary); the eight R scripts its README describes were never pushed — the repository contains only README.md | `codebase/packages/the-code-of-ECP` (README only) |
| NAPrior | cran | 0.2.0 (binary in `codebase/.library`) | https://cran.r-project.org/package=NAPrior | network MAP with an "elastic NAP" mixing weight and a two-anchor calibrator (`tune_param_eNAP`, `post_w`) on **summary-level log-HR** — a different method (review table A8 note) | `codebase/packages/NAPrior` |

Searches: review table §3/§5/§7 (2026-09-15: CRAN, GitHub, MD Anderson software page, trialdesign.org — none). Re-checked
2026-10-19: CRAN package list (no elastic-prior package), Yuan's code page https://odin.mdacc.tmc.edu/~yyuan/index_code.html
(only CBHM matches "calibrated"; nothing elastic), and the in-house search requested in the meeting:

```
cd /Users/stevegao/Documents/Codex
grep -rlI 'congruence\|elastic prior\|elastic_prior\|elasticprior' --include='*.R' --include='*.py' --include='*.Rmd' \
     --include='*.ipynb' --exclude-dir=packages --exclude-dir=renv --exclude-dir=.venv --exclude-dir=node_modules . | grep -v borrowing_review/src/
```

Only hit: `stat_ai/borrowing_review/build_detailed_sheet.py`, which builds the review spreadsheet and contains the method
name as a table string (no implementation). A case-insensitive grep for "elastic" in `*.R`, `*.py`, `*.Rmd`, `*.ipynb`,
`*.qmd` found only `codebase/setup_library.R` and `scripts/vendor_packages.py` (package names and role strings for
ElasticIntegrative, NAPrior and the-code-of-ECP). **No in-house implementation was found on this machine (StevedeMBP, the MacBook).** The preliminary
Claude-written version Steve remembers may live elsewhere (Mac mini, Rockfish, or only in a chat transcript); until it is
located it does not exist for the codebase.

**We use: nothing (no code).** `local_status = not saved`, `confirm_status = not checked`.

## Where the method is fully specified (for the student who implements it)

Local copies in `/Users/stevegao/Documents/Codex/stat_ai/borrowing_review/papers/`:
`28_Jiang2023_ElasticPrior_PMC11840877_manuscript.pdf` (author manuscript = journal text, Tables 1–3),
`28_Jiang2023_ElasticPrior_SupportingInformation.pdf` (Web Appendices A–J, survival Table 1),
`28_Jiang2023_ElasticPrior_arXiv2009.06083.pdf` (preprint; only source of Appendix K, the elastic power prior = A8b).

| endpoint | prior | congruence statistic T | elastic function calibration | acceptance table |
|---|---|---|---|---|
| binary | main text §2.1.1 eq. (1): Beta((α0 + n_h ȳ_h)·g(T), (β0 + n_h − n_h ȳ_h)·g(T)) from π0 = Beta(α0, β0), "e.g. α0 = β0 = 0.1" | §2.1.1: Pearson chi-square of the 2×2 table (historical vs current control), scaled by max(n_c, n_h)^(−1/4) in the journal/PMC text (the arXiv §2.1 uses the unscaled statistic; calibration is percentile-based, so at fixed n the scale only shifts a) | §2.1.2 four steps + eq. (3) closed form for (a, b); logistic eq. (2), generalized logistic with exponent c (Fig. 1a), step function eq. (5); utility eq. (4); grid search SI Appendix A; proofs SI Appendix B | main text **Table 2** (n_h = 100, n_c = 40, n_t = 80, θ_c = 0.4, δ = 0.24) |
| continuous | §2.2 eq. (6): N(ȳ_h, σ̂_h²/(n_h·g(T))) from π0 ∝ 1, σ̂_h² = ML estimate; joint (θ, σ²) elastic prior in SI Appendix D | §2.2: scaled two-sample t, max(n_c, n_h)^(−1/4)·(ȳ_c − ȳ_h)/(s·√(1/n_h + 1/n_c)), pooled s | SI Appendix C, six steps (the main text calls this "Appendix D" and the joint prior "Appendix C"; the SI's own labels are C = calibration, D = joint prior) | main text **Table 1** (n_h = 50, n_c = 25, n_t = 50, σ = 1, θ_c = 1, δ = 1) |
| survival | SI Appendix E: PH model, piecewise-exponential control hazard on J intervals, Ga(κ_j, υ_j) with κ = υ = 0.1, elastic prior Ga((κ_j + d_hj)·g(T), (υ_j + e_hj)·g(T)) with **one common g(T) for all intervals** | SI Appendix E: log-rank statistic divided by max(n_c, n_h)^(1/4) | SI Appendix F, six steps; δ on the hazard-ratio scale, incongruent hazards θ̂_h·δ and θ̂_h/δ | SI **Table 1**; settings SI Appendix I: n_h = 50, n_c = 25, n_t = 50, J = 3, cutpoints 16 and 28, control hazards (0.01, 0.03, 0.02), φ_t ∈ {1, 1.65}, δ = exp(1) |
| count | not defined; SI Appendix E's gamma construction carries over (gamma–Poisson), but a count congruence statistic must be chosen (`platform_todo_detail.md` T5-4) | — | — | none |

Extensions: several historical datasets and the elastic MAP prior (main text §2.3, SI Appendix G, **Table 3**); covariates
(SI Appendices H, J); elastic power prior and elastic commensurate prior (arXiv Appendix K; K1 states that the elastic power
prior is identical to Pan et al. 2017's calibrated power prior, row A8b).

## What an implementation needs

1. **Prior constructors** for each endpoint (above) taking g ∈ [0, 1]; prior ESS = g·n_h.
2. **Congruence statistics** T ≥ 0 (scaled chi-square, scaled |t|, scaled log-rank), each a pure function of (D_h, D_c).
3. **Elastic functions**: logistic g(T) = 1/(1 + exp(a + b·log T)), b > 0; optional exponent c on log T; step
   g(T) = 1{T ≤ T_q0}.
4. **Calibration** (binary, §2.1.2): (i) elicit δ; (ii) simulate R current-control datasets from Bernoulli(ȳ_h) → T_0;
   (iii) simulate R from Bernoulli(ȳ_h ± δ) → T_1+ and T_1−; (iv) T_q0 = q0-th percentile of T_0, T_q1 = min of the q1-th
   percentiles of T_1+ and T_1−; solve g(T_q0) = C1, g(T_q1) = C2:
   b = log[(1 − C1)·C2 / ((1 − C2)·C1)] / (log T_q0 − log T_q1), a = log[(1 − C1)/C1] − b·log T_q0 (C1 = 0.99, C2 = 0.01).
5. **Utility-based choice of (q0, q1)** (SI Appendix A): for each (q0, q1) on {0.3, …, 0.9}² (step 0.1): build g,
   calibrate the posterior cutoff C to 5% type I error under congruence, compute power ρ under congruence and type I error
   ψ under θ_h = θ_c − δ, maximize U = ρ − w1·ψ − w2·(ψ − η)·1{ψ > η} with w1 = 1, w2 = 2, η = 0.1. Step function: 1-D
   grid over q0 only.
6. **Analysis**: control posterior from the elastic prior and D_c; treatment arm under a vague prior; reject H0 if
   P(θ_t − θ_c > 0 | data) > C, C calibrated to 5% type I under the null scenario with 10,000 simulated trials; 1000
   simulations for every other scenario; D_h generated once per scenario with ȳ_h ≈ θ_h.
7. **Degenerate checks**: g = 1 reproduces full pooling (posterior from the pooled data); g → 0 removes the historical data.

### Ambiguities a student must resolve (and record)

- α0, β0 actually used in the binary simulation (the text says only "e.g. 0.1"); R for the calibration simulations
  (unstated; R = 10,000 is stated only for the posterior-predictive statistic of §2.3).
- Eq. (1) with g → 0 gives Beta(0, 0), not π0 = Beta(α0, β0) as the text says; with the step function (g exactly 0) the prior
  is improper and the posterior is improper if x_c = 0 or x_c = n_c. Decide (e.g. use π0 when g = 0) and document.
- T must be positive: take |t| for the normal statistic and the chi-square form of the log-rank statistic (or |Z|); the
  paper writes the signed formulas. T = 0 (identical rates) gives log T = −∞, i.e. g = 1 for the logistic function.
- Survival simulation: the censoring / follow-up mechanism is not given in SI Appendix I.
- Survival T: one common g for all intervals (as written) vs per-interval g_j (future extension, T6-6).

## Endpoint gaps

All four endpoints lack code. Binary, continuous and survival are fully specified (tier ii); count is not defined.

## TODOs

1. T5-1: implement the binary elastic prior (logistic EP1 and step EP2) and reproduce main-text Table 2.
2. T5-2: continuous, reproduce Table 1. 3. T5-3: survival (J = 3, cutpoints 16, 28), reproduce SI Table 1.
4. T5-4: define a count version (choose the congruence statistic first).
5. Locate Steve's preliminary implementation (if it exists) and record its path here as "in-house, unvalidated".
6. When an implementation passes `runs/`, put it in `engines/` and change the register status (owners of those folders).
