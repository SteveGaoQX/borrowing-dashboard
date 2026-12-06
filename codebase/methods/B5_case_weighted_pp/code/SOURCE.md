# B5 code — where these files come from

`supplement_2023-12-31/` holds the authors' code **as published with the journal article** (Biometrics 80(2):ujae019,
supporting information), extracted unmodified on 2026-10-19 by the round-1 agent from

`/Users/stevegao/Documents/Codex/stat_ai/borrowing_review/papers/_unpacked/52_Kwiatkowski2024_supplement_PMC10968526/2023-12-31-Code.zip`
(sha256 `ba50b5145e119a452e2883a5a731a6c27b846728eccb89a8f891ef9edf84ef42`), which is inside the PMC supplement archive
`borrowing_review/papers/52_Kwiatkowski2024_supplement_PMC10968526.zip` (sha256 `4d86c3ab…`; PMC10968526).
The same files are byte-identical to `/Users/stevegao/Documents/Codex/RWD_survival/case_weighted_code/` (checked with `cmp`).

Left out: `__MACOSX/` resource forks and the two precompiled Stan executables `com_a0` (1.4 MB) and `com_cauchy`
(2.4 MB) — Linux binaries built by the authors' cmdstanr; they cannot run on macOS and are rebuilt from the `.stan`
files by `cmdstan_model()` on Rockfish.

| file | sha256 | role |
|---|---|---|
| `01A-config-design-matrix.R` | `8727e5bf…` | design grid (2268 scenarios: drift scale × T1E × X3 pattern × censoring × treatment-delay × h_n); idx_samp = 500, idx_n = 1, idx_a0_n = 1, run_com = TRUE |
| `01B-config-output-containers.R` | `4dcbcc1f…` | loads `args_model-2022.RData`, output names, `rotate3()` shrinkage and `g()` discount |
| `02-full-sims.R` | `3d5579e6…` | main driver: case weights (Box's p-value via `ks::kde`), weighted Poisson GLM fits, Cox reference |
| `02A-data-gen.R` | `1b1c02ed…` | data generation (`hesim::rpwexp`) |
| `02A1-fit-initial-models.R` | `edef7659…` | survSplit at the median event time; Poisson GLMs for events (RCT, external) and censoring (external) |
| `02B-commensurate-prior.R` | `c5651026…` | Stan comparators via cmdstanr (com_cauchy fitted; com_a0 commented out in this version) |
| `com_a0.stan`, `com_cauchy.stan` | `7367bdb3…`, `0d2aea5f…` | case-weighted commensurate prior (old Stan array syntax, needs migration); commensurate prior (current array syntax) |
| `args_model-2022.RData` | `ab496cd1…` | `X.all` (1397 rows: treat, age, sex2, ecog, external), fitted `mu2` (log-hazard coefficients) and `theta2` (censoring); per the authors' README these are covariates and fitted values derived from Flatiron data |
| `README.md`, `batch.sh` | `cd158b21…`, `7a07a674…` | authors' instructions; SLURM array 1–2400 |

The GitHub repository (github.com/kwiatkowski-evan/case-weighted-power-priors, HEAD 7570e7dd, 2022-06-30) is vendored
separately in `codebase/packages/case-weighted-power-priors/` (code/ only). It is an **older** version: single
`02-full-sims.R`, `01-config.R` with idx_n = 10, an older `rotate3(x, p, q) = ((2(x − 0.5))^p + 1)/2`, discount
thresholds t ∈ {0.950 … 0.999, 0}, no separate censoring partition, no `a0 == 0` guard. The MDS-1 M5 reference
(`stat_ai/master_dataset/reference/run_M5_CWPP.R`) follows the GitHub version (t = 0.95, M = 10) and replaces `ks::kde`
by a closed-form Box p-value.

TODO: vendor the supplement properly into `codebase/packages/` via `scripts/vendor_packages.py` (it currently only
handles cloned repositories), then point this folder at it.

`cwpp.R` (2026-12-05, Sijia) is not from the authors: it is `02A1-fit-initial-models.R` and the case-weight and fit part
of `02-full-sims.R` written as one function `cwpp()`, with the censoring count as an option (`"last_row"` default,
`"authors"`), a guard for empty censoring intervals, and covariates and cut points as arguments. runs/1 checks that
`censoring = "authors"` gives the authors' output exactly.
