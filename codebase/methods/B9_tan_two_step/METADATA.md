# B9 — Tan two-step hybrid control arm: method metadata

DRAFT — not yet reviewed

## What it does

Tan et al. (2022) build a hybrid control arm for a time-to-event trial from concurrent randomized controls plus an
external (real-world) cohort, with one data-driven down-weighting factor:

1. **Step 1 (controls only).** Fit λ(t; z_ext) = λ0(t)·exp(β_ext·z_ext) to concurrent + external controls. β̂_ext measures
   how different the external cohort's hazard is from the concurrent controls' ("residual bias" left after cohort
   alignment). The treated arm is not used, so the weight can be computed before unblinding the experimental arm.
2. **Weight.** w = exp(−c·|β̂_ext|), one value for all external patients. w = 1 when β̂_ext = 0 and decays to 0 as the
   hazards diverge; c > 0 is chosen in advance by simulation (grid search for the desired type I error / power).
3. **Step 2 (all patients).** Fit λ(t; z_exp) = λ0(t)·exp(β_exp·z_exp) to treated + concurrent controls + external
   controls (external weight w, trial weight 1). β̂_exp and its CI give the test (paper: one-sided α = 0.025).

The paper says the same model family must be used in both steps (exponential in its simulations; Weibull or Cox
possible). Output is **frequentist**: estimate, model-based SE, Wald CI, reject flag — no posterior.

## When to use it

- Time-to-event primary endpoint, one external cohort already aligned to the trial (eligibility, index date, follow-up)
  and covariate-balanced beforehand (e.g. by matching/weighting — that step is outside the method).
- When a simple, pre-specifiable, non-Bayesian rule is needed and regulators want type I error over a range of
  residual bias shown by simulation.
- As a frequentist comparator for commensurate / power-prior methods (the paper compares it with commensurate prior,
  test-then-pool and static power prior).

## Edge cases and failure modes

- **Weight estimated from the same data, SE ignores it.** The step-2 SE treats w as known. On MDS-1 the realised
  sd(β̂_h) under the null was 0.138 against a mean model SE of 0.115 over 400 replicates (verifier's re-measurement in
  adapters/M6_TAN.md; the spec's own figures in the same file are stale), so nominal coverage and type I error are not
  guaranteed; c must be calibrated by simulation for the design at hand.
- **Outcome drift the covariates cannot explain** is exactly what step 1 detects, but only as an average log-HR: a
  drift that cancels on average (part of the cohort better, part worse) gives β̂_ext ≈ 0 and full borrowing. Drift
  that is non-proportional in time is not captured by one HR.
- **Small drift is still borrowed.** With c = 10, β̂_ext = 0.05 still gives w ≈ 0.61, so a modest bias enters the
  estimate; the maximum type I error over the bias range is the quantity to report (paper: 0.097 at c = 8.25).
- **Working-model misspecification.** The exponential model's estimand is a pseudo-true log-HR: on MDS-1 its
  no-borrowing limit is −0.339 against a conditional log(0.70) = −0.357 and an unadjusted Cox limit of −0.328
  (master_dataset/README.md and the comments in the removed run_M6_TAN.R). Applies to the removed exponential version only.
- **SE**: `coxph` with non-integer weights switches to a robust (sandwich) variance by default; `TAN_method.R` keeps
  that default and reports the robust SE (the paper does not say which SE to use).
- **Zero events** in either control group (concurrent or external) makes β̂_ext undefined. `TAN_method()` does not check:
  `coxph` then returns a diverging coefficient and a weight that looks normal. Check before calling it and report
  "undefined_step1" (the smoke test does this, with a zero-event example).
- **Endpoints:** survival only in the paper. Binary/continuous/count would need a re-derivation of c.
- **Covariates:** none in the paper's models; differences in prognostic covariates between cohorts inflate |β̂_ext| and
  reduce borrowing unless balanced first.

## References

- Tan WK, Segal BD, Curtis MD, et al. (2022). Augmenting control arms with real-world data for cancer trials: hybrid
  control arm methods and considerations. *Contemp Clin Trials Commun* 30:101000.
- Web Appendix C of the same paper (`mmc1.docx`, in `stat_ai/borrowing_review/papers/`): data-generating process and c = 8.25.
- MDS-1 adapter `stat_ai/master_dataset/adapters/M6_TAN.md`: pinned hyperparameters, measured properties.
