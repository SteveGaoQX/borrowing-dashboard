# A3b — Prior-predictive-p-value power prior (PDCCPP)

Register id: none (no `methods.yaml` entry for this row). Review row A3b of
`stat_ai/borrowing_review/borrowing_methods_table.md` (ref [12] Nikolakopoulos, van der Tweel & Roes 2018).
Paper PDF: `stat_ai/borrowing_review/papers/12_Nikolakopoulos2018_EmpiricalPP_TypeIError_Biometrics.pdf`.

**Method.** A power prior whose discount γ is the largest value for which the current data are still not "extreme"
under the prior predictive distribution: γ̂ = min(max{γ : ppp(D0, γ) ≥ c}, 1), with ppp the two-sided Box prior
predictive p-value of the current mean. The threshold c (equivalently z_{1−c/2}) is the design parameter, calibrated so
that the type I error stays at a chosen level — that calibration is the point of the method. Same prior predictive as
A3a, different rule; with z_{1−c/2} = 1 it coincides with the A3a EB estimate.

## Candidate code

| # | Name | Kind | Version | URL (checked 2026-10-19) | Endpoints | Snapshot |
|---|---|---|---|---|---|---|
| 1 | Authors' R code ("An algorithm for finding z_{1−c/2}, programmed in R, can be found in the Supplementary material", paper p. 876; §9) | journal supplement | — | https://doi.org/10.1111/biom.12835 → https://academic.oup.com/biometrics/article/74/3/874-880/7526091 (curl HEAD returns 403 = publisher bot protection, the redirect resolves; the Wiley URL in the paper, https://onlinelibrary.wiley.com/doi/10.1111/biom.12835, also returns 403) | continuous (normal, known variance; one- and two-group) | saved (retrieved 2026-10-19, `code/journal_supplement/`) |
| 2 | `reference_impl.R` in this folder | in-house (written 2026-10-19 from the paper; **unvalidated** in the register sense) | — | `codebase/methods/A3b_ppp_pp/reference_impl.R` | continuous (normal, known variance) | in this folder, not in `engines/` |

No package implements PDCCPP (review §1 row A3b; §2 package matrix). The supplement is described in the paper as an
algorithm for *finding z_{1−c/2}* (the calibration), not the rule itself; the rule is closed form (eq. 9).

## What we use and why

The rule is fully specified for the setting the paper covers: eq. (4) (general), eq. (8)/(9) (normal mean, known
variance, flat initial prior — closed form), eq. (6) posterior, eq. (7) type I error for fixed γ, eq. (12) two-group
posterior. So the smoke test runs the **in-house** `reference_impl.R`, clearly labelled as such. It does not replace the
authors' code: the supplement was retrieved on 2026-10-19 (code/journal_supplement/); comparing reference_impl.R against it is the next step, and the calibration search for z_{1−c/2} is ours (numerical
integration of the rejection region over the sampling distribution, instead of the truncated-normal decomposition of
eq. 11).

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard && Rscript codebase/methods/A3b_ppp_pp/smoke_test.R
```

Binary is **not** run: the paper does not define PDCCPP for binary data (its discussion only mentions that a
beta-binomial predictive "provides a framework"). Last result (2026-10-19, this Mac): status `ok`, 5.5 s.

1. Closed form eq. (9) equals the numerical solution of eq. (4)/(8) on 201 observed means: max |diff| 2.6e-15.
2. z_{1−c/2} = 1 reproduces the Gravestock & Held EB estimate, as the paper states: γ̂ = 0.714286 (in-house) vs
   0.714286 (`StudyPrior::normal.PP.EB`), |diff| 4.9e-7 (x̄ = 0, μ0 = 0.4, n0 = 10, n1 = 50, σ² = 1).
3. Paper §7 / Table 1 (two-group, σ = 1, n0 = 21, δ0 = 0.76, δ̂ = 0.58, η = 0.975): γ̂ = 0.5571 / 0.9922 at
   z = 0.385 / 0.475 (paper 0.557 / 0.992); posterior means 0.6192 / 0.6397 (paper 0.619 / 0.640); z^m = 1.630
   (paper 1.63); α(γ = 1) = 0.2549 (paper 0.255); α_d by numerical integration 0.0345 / 0.0397 (paper 0.035 / 0.040).
4. Paper §6 (one-sample, n0 = 5, n1 = 50, μ0 = 0.4, η = 0.95): type I error 0.0652 (PDCCPP z = 0.326), 0.0653
   (PTtP z* = 0.397), 0.0650 (fixed γ = 0.647); paper: all three calibrated to 0.065.

**Two inconsistencies in the paper's Table 1 found while reproducing it (reported, not gated):**
- The text says 41 patients per group in the current study ("82 patients were enrolled, 41 per group"), but γ̂,
  z^m = 1.63 and α(γ = 1) = 0.255 are reproduced only with n1 = 42 (the text elsewhere writes "n0 = 21, n1 = 42").
  With n1 = 41 the second γ̂ would be capped at 1 instead of 0.992, and α(γ = 1) = 0.259.
- Eq. (12) gives posterior variance 2/(γ̂n0 + n1). The P(δ > 0) column (0.999, 0.996 for no borrowing) matches that
  variance, but the 95% CrI column — e.g. (0.35, 0.88) at z = 0.385, (0.28, 0.88) for no borrowing, (0.39, 0.89) for
  full borrowing — matches variance 1/(γ̂n0 + n1) instead; with eq. (12) the intervals would be (0.24, 1.00), (0.15,
  1.01), (0.29, 0.99). Which one the authors intended is unknown until the supplement is read.

## Endpoint gaps

| Endpoint | Paper | Code | Gap |
|---|---|---|---|
| continuous | ✓ normal, known variance, one- and two-group, single historical study | supplement (retrieved 2026-10-19, not yet compared); in-house reference | compare reference_impl.R with the supplement; unknown variance not covered (paper says the extension is tractable but does not give it) |
| binary | ✗ (beta-binomial mentioned in discussion only) | ✗ | research extension: a two-sided ppp on a discrete predictive needs a definition (mid-p? randomization?) |
| count | ✗ | ✗ | research extension |
| survival | ✗ | ✗ | research extension |

Multiple historical studies: the paper says the approach is "not directly generalizable" to several studies.

## TODOs

- (Done 2026-10-19: the supplement is in `code/journal_supplement/`.) Retrieve the Biometrics Supplementary Material (R code + Figures S1, S2) via the Johns Hopkins library and snapshot
  it into `codebase/packages/` through `scripts/vendor_packages.py` (or a SOURCE.md-documented manual drop if the
  script only handles repositories); compare its z_{1−c/2} search with ours.
- Decide whether PDCCPP gets a `methods.yaml` entry (proposed id `PDCCPP_PP`) and an engine for the continuous endpoint
  (the platform's endpoint scope is binary today).
- Resolve the two Table 1 inconsistencies against the supplement.
- Shared harness with A3a (same prior predictive; z = 1 ⇔ EB) — platform_todo_draft.md row A3b.
- Formalize `runs/` (the paper-table reproduction in the smoke test is the seed of runs/1–2).
