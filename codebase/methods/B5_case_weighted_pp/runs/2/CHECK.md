# B5 runs/2: the pieces of cwpp() against closed forms, and the guard

Result: partly passed, 46 of 47 checks.

- Censoring model: on three data sets (low and high censoring, and staggered follow-up with censored trial patients),
  the fitted log-rates equal log(count / exposure) counted from the patient-level data, for both counts (2e-8, glm's
  default stop). Last row: patients censored in the interval. Authors: the same, plus every external patient still at
  risk at κ, counted as censored in interval 1. On cell 18 that is 60 instead of 4 in interval 1, so the censoring rate
  before κ is 0.0027 instead of 0.00018 (14 times the rate after κ).
- Final fit: log-HR and SE for raw, transformed and discounted weights equal our own Newton-Raphson on the weighted
  Poisson likelihood (5e-7 with glm's default stop, 3e-12 with epsilon 1e-14). a0 = 1 and a0 = 0 equal the pooled and
  trial-only fits (0).
- rotate3 equals the paper's f_p (0).
- Guard: with no external censoring before the cut point, the unguarded glm gives interval-1 log-rate −22.2 (SE 1554);
  `cwpp()` warns, fits one rate (= log(censored / follow-up), 5e-9) and gives weights in (0, 1] and finite HRs. With no
  external censoring at all it warns and uses no censoring in the predictive.
- Box's p-value with ks::kde, against the exact one (density of log Y on a grid, confirmed by 2e5 draws to 0.0013),
  averaged over 50 draw sets of 10,000:
  - constant censoring (rates as fitted with the last-row count): within 0.011 everywhere;
  - censoring 14 times higher before κ (as fitted with the authors' count): not passed, off by up to 0.078 (exact
    0.348, KDE 0.426, just after κ, where the density of log Y jumps), 0.058 over the 0.02 limit;
  - both: over 2,000 points drawn from the predictive itself the p-values are uniform (mean 0.50, KS p 0.50 and 0.89).

The KDE error is a property of the authors' estimator; a single draw set is off by up to 0.14 (constant) and 0.19
(jump).

Rerun: `cd codebase/methods/B5_case_weighted_pp/runs/2 && Rscript run.R` (a few minutes)
