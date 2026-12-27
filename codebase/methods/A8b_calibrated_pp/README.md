# A8b — Calibrated power prior (CPP)

CPP implementation and reproduction evidence for Pan, Yuan and Xia (2017), **Table 2 (normal)** and **Table 3 (binary)**. The implementation uses the paper's scaled KS statistic, logistic borrowing rule, two-point calibration and cumulative biosimilarity design. Only the reference arm borrows. KS was selected to follow the paper's stated method.

## Normal: Table 2

The model has unknown variances and initial density proportional to 1/v. Appendix A.3 prints reference df=delta*m-2, which can be nonpositive. The main implementation instead derives the posterior from the stated likelihood and prior: df=n+delta*m-1, with the corresponding scale and sum-of-squares expression. This is a documented model-based correction, not an author-confirmed erratum; see [POSTERIOR.md](POSTERIOR.md).

All 50 CPP cells were run with 10,000 cumulative trials each. Absolute probability differences from Table 2 average **4.2202 percentage points**, maximum **8.37**. Per-arm sample-size differences average **3.0326**, maximum **16.536**. The simulations run, but the table is not consistently reproduced.

## Binary: Table 3

Bernoulli likelihoods and Beta(1,1) initial priors give the reference posterior Beta(1+x+delta*x0, 1+n-x+delta*(m-x0)). Appendix A.2 writes p=gamma*p0, while Section 4.1 uses gamma=0/0.223 for the congruent/conflicting anchors. Gamma=0 sets p=0 rather than p=p0. All ten literal calibrations gave negative b, violating the required decreasing borrowing rule. Consequently the 50 Table 3 CPP cells cannot be completed under this literal combination of settings. This ambiguity was identified in the earlier review; the present code records its numerical consequences.

## Implementation settings

Normal calibration uses n=40 and 10,000 simulated samples per anchor, target weights 0.99/0.001. A fixed calibration history is retained per setting; calibrated a,b stay fixed while trial histories are regenerated. These calibration settings are specified for reproducibility.

Normal cumulative per-arm looks are 40/80/120, similarity interval (-0.223,0.223), cutoffs 0.4/0.955. Binary looks are 300/600/900, ratio interval (0.8,1.25), cutoffs 0.8/0.96; literal calibration uses n=300 and 10,000 samples per anchor. Published cutoffs are retained. BBI is evaluated by numerical integration, with refinement near stopping cutoffs. Uncertainty in estimating delta is not propagated.

## Inspect or reproduce

From this method folder:

```sh
python3 verify.py
Rscript runs/run.R check
Rscript runs/run.R derived /absolute/path/to/new-output
Rscript runs/run.R printed /absolute/path/to/new-output
Rscript runs/run.R plan-b /absolute/path/to/new-output
```

The runner sources `code/cppborrowpaper` directly; optional installation is `R CMD INSTALL code/cppborrowpaper`. Full simulation modes require time and an empty output directory. Consolidated CSVs retain one scenario or validity experiment per row. Paper values are stored once in `inst/extdata/paper_targets.csv`; input histories and seeds are retained for replay. Source provenance and check details are in SOURCE.md and `runs/validation.json`. Raw trials, installed packages, logs and caches are excluded.

## Appendix: exploratory Plan B

Interpret gamma as a **log risk ratio**, p=p0*exp(gamma), giving risk ratios 1 and exp(0.223)=1.24982057. This is motivated by the paper's log(1.25) margin; it is not an odds-ratio mapping or an author-confirmed definition. The remaining CPP workflow is retained; calibration uses exact binomial median anchors.

This interpretation computes **40/50 Table 3 cells**, with 10,000 trials per cell. Probability absolute differences average **1.189 percentage points**, maximum **2.89**. Per-arm sample-size differences average **7.02925**, maximum **16.02**. Ten cells remain invalid because p0=0.9 gives p>1. Closer agreement does not establish the intended mapping.

Author correspondence has not resolved these issues: a student response was offered, but no response has been received. This submission is for method review; no platform-ready status is requested.
