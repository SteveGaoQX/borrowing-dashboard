## Implementation

Adds CPP for the normal and binary examples in Pan, Yuan and Xia (2017), Tables 2 and 3. The paper's scaled KS statistic and logistic rule calibrate a,b to weights 0.99/0.001. KS was retained to follow the stated method. Analyses are cumulative, with the published similarity limits and stopping cutoffs; only the reference arm borrows.

Normal uses unknown variances and initial density proportional to 1/v. The posterior is derived from that model, with df=n+delta*m-1 and corresponding scale, because the printed df=delta*m-2 can be invalid. Binary uses Bernoulli likelihoods and Beta(1,1) initial priors. This is project-written research code; platform adoption is left for review.

## Results

- Table 2: 50 CPP cells, 10,000 trials each. Mean/max absolute probability differences: 4.22/8.37 percentage points; per-arm sample-size differences: 3.03/16.54. The table is not consistently reproduced.
- Table 3, literal p=gamma*p0 and gamma=0/0.223: all ten calibrations give negative b; 50 cells are blocked.
- Exploratory log-risk-ratio Plan B, p=p0*exp(gamma): 40/50 cells computed. Mean/max probability differences: 1.19/2.89 points; sample-size differences: 7.03/16.02 per arm. Ten cells have p>1. This is not an author-confirmed interpretation.

## Unresolved issues

The normal printed df and scales do not follow the stated likelihood/prior. The binary gamma ambiguity was already identified in the earlier review; this submission supplies executable checks and numerical evidence. Calibration uses n=40/300 and 10,000 samples per anchor, with fixed calibration histories and regenerated trial histories. These settings and the posterior correction are documented for reproducibility.

The author said a student would respond; no student response has been received. Source code, derivation, consolidated evidence and reproducible checks are included.
