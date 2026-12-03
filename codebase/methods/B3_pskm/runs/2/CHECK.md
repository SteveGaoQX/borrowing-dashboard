# B3 runs/2: the whole PSKM pipeline written again in base R

Result: passed, 16 of 16 checks. Without psrwe or the survival package, our code gives psrwe's propensity scores
(3.6e-13), strata (no differences), overlap coefficients (4.0e-5), borrowed numbers n_s (1.1e-3 from our overlaps,
3.6e-15 from psrwe's), KM, RMST and log-rank estimates (4.0e-15) and all three SEs (1.7e-15).

What the check pinned down (formulas in the header of `run.R`):
- With borrowing, psrwe's naive KM SE is not Greenwood. survfit with fractional weights returns the infinitesimal
  jackknife √Σ (w_i ∂S/∂w_i)²; with all weights 1 it is Greenwood.
- jk deletes one patient at a time within a stratum and within the arm being fitted (control arm: current and external
  controls). sjk deletes over all patients with the strata, n_s and stratum weights fixed, as in Chen et al. (2024)
  Appendix A. Factor (n − 1)/n.
- The effect combines strata with weights N_s / N over all current patients. The arm curves use the arm's own
  counts, so S_T − S_C from the arm curves is in general not the reported effect.

Data: smoke-test generator, seeds 20261020–20261024, A = 30 and 100, 5 strata, τ = 12. The overlap coefficient uses
our own kernel density, hence tolerance 2e-3 (0.2 patients for n_s); everything else 1e-10 or tighter.

Rerun: `cd codebase/methods/B3_pskm/runs/2 && Rscript run.R` (about 5 min)
