# B1 runs/2: beastt's IPW power prior and robust mixture posterior against closed forms

Result: passed, 20 of 20 checks. On three binary data sets and one continuous one, beastt's ATT weights e / (1 − e), its
Beta and normal power priors, the robust mixture's vague component, and the posterior components, weights, mean and SD
all equal ours. The largest difference is 6e-9, which comes from beastt's glm stopping at its default tolerance.

The prior's size is the raw sum of the weights: 48.9 to 50.3 external patients' worth from 300 external controls here.
In the data set with outcome drift (imbalanced_drift_neg_v1) the posterior weight on the informative part falls to 0.66,
against 0.86 without drift.

Settings as in the package vignettes: Beta(0.5, 0.5) initial and vague priors, N(0, 100) for the normal mean, known SDs
(the sample SDs), mixture weights 0.5 / 0.5.

Rerun: `cd codebase/methods/B1_ps_pp/runs/2 && Rscript run.R` (a few seconds)
