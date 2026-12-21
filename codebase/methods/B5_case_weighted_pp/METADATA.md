# B5 — Case-weighted power prior: method metadata

DRAFT — not yet reviewed

## Current callable variant and validation (2026-11-29)

The platform's [freq_ppp_repaired.R](code/freq_ppp_repaired.R) (Steve's RWD_survival rewrite plus
the changes listed in the README) is checked directly. Repairs and exact scope
are in [VALIDATION_NOTES.md](code/VALIDATION_NOTES.md). Its event-interval censoring
model now counts only terminal censorings. RMST uses correctly ordered interval
hazards, time zero and a stable exponential integral.

Four runs pass 119 assertions and 93 required numerical checks; one of ten KDE
accuracy targets is missed. Thus this is partially validated, with the old study
bias, finite-KDE accuracy, OC calibration and paper-equivalence flags retained.
The in-house defaults p_star=1.5, c_star=.5 and q=20 are unchanged. It does not
implement the supplement's survivor imputation or censoring-rate cap.
Decision inference is a conditional log-HR Wald test. RMST is a point summary,
not a separate RMST test. Numeric covariates and identifiable fitted models are
required; the original minimum-five-external-censors guard is retained.
The following sections describe the published reference, not a claim that every
step of the in-house variant is identical to it.

## What it does

A power prior raises the external-data likelihood to a power a0 ∈ [0, 1]. The case-weighted power prior (Kwiatkowski
et al. 2024) gives **each external patient its own a0_i**, so compatible external patients are borrowed and outliers
are not, instead of one study-level a0. In the authors' implementation:

1. The time axis is split into intervals (two, cut at the median observed event time) and every patient becomes
   person-interval rows (piecewise-exponential PH model fitted as a Poisson GLM with offset log(exposure)).
2. A PH model (covariates + interval effects) is fitted to the **current trial** and a censoring model to the external
   controls (02A1-fit-initial-models.R). For every
   external row, 10⁴ times are drawn from this predictive (event and censoring), a kernel density is fitted on the log
   scale, and a0_i = Box's p-value = the fraction of predictive draws whose density is at or below the density at the
   observed time. Typical times → large a0_i, extreme times → a0_i ≈ 0. Parameter uncertainty enters by drawing the
   coefficients from their asymptotic normal distribution; censored external rows in earlier intervals can be
   imputed (`idx_n` repetitions).
3. Calibration: weights are shrunk toward 0.5 by `rotate3(a, p)` and multiplied by a near-step discount
   `g(2·mean(a0), t)` that turns all borrowing off when the average weight is too low (under perfect compatibility the
   p-values are roughly uniform, mean 0.5).
4. Analysis: weighted Poisson GLM (trial rows weight 1, external rows weight a0_i); treatment log-HR, Wald CI with the
   weights treated as fixed. A Bayesian variant puts the weights into a commensurate-prior Stan model (`com_a0.stan`).

## When to use it

- Time-to-event endpoint, external controls with patient-level data and the same prognostic covariates as the trial.
- When the external cohort is a **mixture** — some patients comparable, some not — and a single study-level discount
  would either over-borrow from the outliers or throw away the comparable patients.
- When patient-level heterogeneity of compatibility is of interest (the weights are interpretable diagnostics).

## Edge cases and failure modes

- **Uniform shift of the whole external cohort.** Box's p-value judges each patient against a predictive that is wide;
  a moderate whole-cohort hazard shift moves the weights only a little (smoke test: mean a0 0.440 with no drift vs
  0.424 with external hazard × 3 on one data set each). The protection in that case comes from the discount `g`
  (borrowing switched off when 2·mean(a0) < t), not from the individual weights. Choice of t therefore drives the
  operating characteristics.
- **Outcome drift the covariates cannot explain** is only detectable through the outcome times themselves; drift that
  changes the hazard by a factor the predictive cannot distinguish from noise is borrowed.
- **Censoring.** Censored external rows are compared against a predictive of the *observed* time (min of event and
  censoring), so the censoring model matters; the supplement fits it on its own partition (median external censoring
  time). In the authors' simulation code the trial rows are uncensored (02A-data-gen.R, "RCT all observed").
- **Discrete outcomes.** Binary and count outcomes break the construction (degenerate p-values); continuous is
  contested (variance handling unspecified).
- **Monte-Carlo noise.** Weights depend on random predictive draws and parameter draws; with idx_n = idx_a0_n = 1 the
  weights are noisy. MDS-1 measured a worst-case sd(logHR) of 0.009 across seeds at M = 10, and a single knife-edge
  replicate where `g` flips (slope 200) amplifies the noise strongly.
- **Inference.** Frequentist-looking output (Wald CI from a weighted GLM); the SE ignores the estimation of the weights.
- **Hard-coded structure.** Covariates (age, sex2), two intervals and their naming are hard-coded in the R formulas
  and in the Stan data blocks; the code is a simulation driver, not an API.

## References

- Kwiatkowski E, Zhu J, Li X, Pang H, Lieberman G, Psioda MA (2024). Case weighted power priors for hybrid control
  analyses with time-to-event data. *Biometrics* 80(2):ujae019. Supporting information: Web Appendices A–D, code.
- Box GEP (1980). Sampling and Bayes' inference in scientific modelling and robustness. *JRSS A* 143:383–430 (prior
  predictive p-value).
- Ibrahim JG, Chen M-H (2000). Power prior distributions for regression models. *Statistical Science* 15:46–60.
- MDS-1 adapter `stat_ai/master_dataset/adapters/M5_CWPP.md` (pinned settings for the GitHub version, measured MC noise).
