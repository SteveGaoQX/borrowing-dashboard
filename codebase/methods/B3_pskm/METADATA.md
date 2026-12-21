# B3 PSKM — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

Borrows participant-level external controls into a time-to-event analysis without assuming proportional hazards.
A logistic propensity score for "being in the current study" is fitted; the current study's PS is cut into S strata
(default 5; in the RCT paper on the whole current trial, both arms); external patients outside the current PS range are
trimmed. A total borrowing amount A (external patients' worth) is split across strata by PS overlap. Within each stratum
a weighted Kaplan–Meier curve is computed for the control arm with weight 1 for current controls and a_s = A_s / n_ext,s
for each external control; the stratum curves are averaged with current-trial weights. Reported quantities:

- **survival-probability difference at a landmark τ** (RCT) or survival at τ (single arm), Wald test and interval
  (log-log or plain transformation for single curves);
- **PS-integrated log-rank statistic** (cumulative weighted O − E with its variance up to τ);
- **RMST difference up to τ.**

Standard errors: "naive" (survfit's: Greenwood without borrowing, infinitesimal jackknife with fractional weights) or jackknife (within stratum `jk`, simple `sjk` — the paper's Appendix A.1 —
or complex `cjk` refitting the PS), or bootstrap.

## When to use it

- Time-to-event endpoint, participant-level covariates in both sources, measured covariate imbalance, and doubt about
  proportional hazards or a parametric baseline (the alternative Bayesian routes — B1 beastt Weibull, psborrow2 — assume
  a parametric model).
- A fixed, pre-specified amount of borrowing is acceptable (frequentist; no adaptation to conflict).

## Assumptions, edge cases and failure modes

- **No unmeasured confounding of study membership** — an outcome difference not explained by the covariates is
  borrowed unchanged. MDS-1 was built to show this: 63% of its external-vs-concurrent 12-month survival gap is not
  explained by covariates, so a correct PSKM is biased there (predicted probability-limit bias ≈ [A/(n_c + A)] ×
  residual gap; measured 0.0385 vs predicted 0.0375 at K = 5, A = 100; adapter M7).
- **A does not react to conflict** — run a grid of A.
- **Censoring.** External and current follow-up must cover τ; heavier or informative censoring in the external data is
  not adjusted for (covariates enter only the PS). Choose τ inside the follow-up of both sources.
- **PS overlap and trimming** as in B2: strata with fewer than 10 external patients borrow nothing, the realised A can
  fall below the requested A, and `metric_ovl` (the overlap integral) can fail and return NA (MDS-1 adapter risk #5) —
  report such fits as failed, do not impute.
- **Input types.** `Group` / `Arm` should be factors or 0/1; the MDS-1 adapter reports that a character group vector
  breaks the PS glm (adapter risk #7).
- **Strata cut on controls only vs the whole trial** (`stra_ctl_only`) change the stratum weights; the RCT paper uses the
  whole trial (adapter M7: paper §2.2 and Table 8), psrwe's default is controls only.
- **Weights of the summaries differ.** The overall effect averages strata by all current patients; psrwe 3.2's
  arm-specific overall curves use arm counts, so S_T − S_C from the arm curves need not equal the effect (adapter M7;
  confirmed in runs/2).
- **Variance.** The paper's 'conventional' column is psrwe's naive SE; with borrowing the KM one is survfit's
  infinitesimal jackknife, not Appendix A's weighted Greenwood (runs/3). The jackknife SEs hold the PS model fixed except
  `cjk`. The naive RMST SE integrates to the first event time after τ, so it is about 0.8 % too large (runs/1).
- Single external source only; multiple external studies must be pooled first.

## References

- Chen WC, Lu N, Wang C, Li H, Song C, Tiwari R, Xu Y, Yue LQ (2022). PS-integrated approach to survival analysis, single-arm. J Biopharm Stat 32(3):400–413.
- Chen WC, Lu N, Wang C, Li H, Song C, Tiwari R, Xu Y, Yue LQ (2024). PS-integrated approach for an RCT with time-to-event endpoints. Pharm Stat 23(5):645–661.
- Kaplan EL, Meier P (1958); Greenwood M (1926); Royston P, Parmar MKB (2013) for RMST.
