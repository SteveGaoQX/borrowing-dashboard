# PS-SAM as a platform method (2026-10-27)

**PS_SAM 1.2 (2026-12-18).** Steve chose to follow the paper and the authors' code: the binary informative prior carries
the paper's initial Beta(1, 1); the continuous vague component is SAMprior's unit-information prior; continuous delta is
required. The delta and vague-component choices described under "Where the defaults come from" are the 1.0 / 1.1 ones;
the table gives the 1.2 values. Results and simulations computed before 1.2 were not rerun.

On 2026-10-27 Steve picked "PS-SAM on binary and continuous data" from the list of next steps and decided the default
setup: "PS score 我们自己 rockfish 上弄过，先默认用那个，然后把这个 setup 需要记录一下" (use the propensity-score setup we ran on
Rockfish as the default, and record it). This note says what was built and why the defaults are what they are; the
default-by-default record with source lines is `codebase/methods/B4_ps_sam/HYPERPARAMS.md`.

## What PS-SAM does

Two steps on participant-level data, both from SAMprior (the authors' package, 3.0.0; Zhao et al. 2025, Yang et al. 2023):

1. **Propensity score.** `PS_prior.beta` / `PS_prior.norm` with `ps.method = "Weighting"`: a logistic model of "current
   control vs external control" on the covariates; external controls with a PS outside `trim` are dropped, the rest are
   weighted by e / (1 - e) (so they resemble the current controls), and the weights are scaled to Kish's effective sample
   size n*. The result is an informative prior for the control rate (Beta) or mean (normal).
2. **SAM.** `SAM_weight` compares the current controls with that prior by a likelihood-ratio test at a clinically
   significant difference delta; the weight w (0 to 1) shrinks when they disagree. Prior = w x informative + (1 - w) x
   vague; posterior by `RBesT::postmix`.

The PS step removes differences in measured covariates; the SAM step reacts to differences the covariates do not explain.

## Where the defaults come from

Steve and Lang Lang ran PS-SAM in the RWD_lang study (`~/research_project/RWD_lang`, exp 26/27, 1000 seeds x 4 cells each,
continuous outcome, SAMprior 2.0.0, whose PS and SAM functions are identical to 3.0.0). The platform takes that block's
choices:

| Setting | RWD_lang | Platform default | SAMprior's own default |
|---|---|---|---|
| rows in the PS model | current + external controls, treated left out | the same | none (example: control rows) |
| covariates | all (X, X_cat), main effects, logistic | every listed covariate, main effects, logistic | formula required; glm |
| PS use | weighting | weighting | weighting |
| trim | [0.1, 0.9] | [0.1, 0.9] | [0.1, 0.9] |
| SAM test | LRT on the current-control records | the same | LRT |
| delta | 0.2 x 0.5 (0.5 = the simulation's residual SD) | required on both endpoints (1.2; before, continuous 0.2 x current-control sd) | required |
| vague component | N(0, 5^2), the analysis's vague prior | continuous: SAMprior's unit-information normal (1.2; before, the plan's `control_vague_prior`); binary: the plan's `control_vague_prior` | unit-information normal / Beta(1, 1) |
| binary informative prior | — (continuous only) | Beta(1 + sum w*y, 1 + n* - sum w*y), the paper's initial Beta(1, 1) (1.2; before, the package's Beta without it) | Beta(sum w*y, n* - sum w*y) |

Two choices had to be translated, because RWD_lang's numbers belong to its own simulation:

- **delta.** RWD_lang fixed sigma = 0.5, the true residual SD of its data generator. The platform never knows a true SD, so
  "0.2 outcome SDs" uses the observed current-control sd, the plug-in it uses for the known SD everywhere
  (`docs/design/CONTINUOUS_ENDPOINT.md`). On RWD_lang's data this gives 0.125 instead of 0.1 (the marginal SD includes the
  covariates' variance). For binary data RWD_lang has no value, so delta is required, as for the platform's SAM.
- **Vague component.** N(0, 5^2) is vague on RWD_lang's scale (10 outcome SDs) and is the prior RWD_lang also gives the
  treatment arm, i.e. "the analysis's vague prior". The platform's equivalent on any scale is the plan's
  `control_vague_prior`, which is also the no-borrowing prior; so a SAM weight of 0 reproduces NO_BORROW exactly. SAMprior's
  own default (a unit-information normal, worth one patient) would not.

Both stay parameters (`delta`, `nf_prior`), so RWD_lang's exact setup can be written into a plan; the engine test does that
and reproduces RWD_lang's block to 1e-10 on one of its own simulated datasets (HYPERPARAMS.md section 2).

## What was added

- Engine `engines/R/24_engine_ps_sam.R` (`engine_ps_sam`, both endpoints): reads and checks the participant-level records
  as PSCL does, calls `PS_prior.*` exactly as RWD_lang did, recomputes the PS prior itself (glm, trimming, odds weights,
  Kish) for the diagnostics and warns if the two disagree, refuses inputs where SAMprior would return an undefined or
  improper prior (no external control inside `trim`; binary kept controls all 0 or all 1; continuous Kish n* <= 1), then
  `SAM_weight` (LRT; PPR when `prior_odds` is given, since 1.1) -> `SAM_prior` -> `postmix` with the current-control records. Dispatcher entry and the continuous list
  in `engines/R/90_run.R`.
- Register `PS_SAM` 1.0, `ready`, endpoints binary and continuous, `participant_level: true`. Parameters `delta`, `trim`,
  `nf_prior` (binary delta required; continuous defaults as above); each description says where its default comes from.
  1.1 (2026-10-29, Steve) adds `prior_odds` on both endpoints, no default (absent = the LRT weight, earlier results
  unchanged): SAMprior's PPR weight 1 / (1 + R / prior_odds).
- Output: `weight` = the SAM weight (`sam_data_dependent_weight`); `conflict_diagnostics` (R, theta_h, delta and where it
  came from, the informative and vague components, Kish n*); `ps_diagnostics` (PS model, trimming counts, Kish n*, weights,
  SMD before trimming / after trimming / after PS weighting, PS histogram with the trimming range, thresholds); the
  effective control prior for the cross-method comparison block (ELIR ESS, borrowed fraction, prior-predictive tail).
- Warnings: how many external controls were trimmed (whenever any were), poor overlap when more than 20 % were, and
  residual imbalance when a covariate's |SMD| after weighting exceeds 0.1 (the same heuristic thresholds as PSCL); a
  prior ESS that RBesT cannot compute for the mixture is left out with a warning.
- Example plans add PS-SAM next to PSCL when a dataset has participant-level records (binary: delta = the plan's clinical
  margin; continuous: the default delta). Planning prompt `planning-v0.6`: PS_SAM parameters and defaults per endpoint.
- Results page: a "Propensity-score diagnostics (PS-SAM)" card with the trimmed share, Kish n*, the SAM weight and the worst
  |SMD| after weighting, the PS histogram (dashed lines at the trimming range) and the balance plot (before / after
  trimming / after PS weighting), reusing PSCL's two figures. The delta slider of the sensitivity grid covers PS-SAM.

## Checks

`engines/tests/testthat/test-ps-sam.R` (R) and `tests/test_ps_sam.py` (Python): the binary smoke-test numbers of
`codebase/methods/B4_ps_sam/smoke_result.json` come out of the engine; the PS prior equals an independent glm / trimming /
Kish recomputation (4 datasets x 2 trims) and SAMprior's generic `PS_prior`; the SAM weight equals the closed-form LRT;
prior and posterior equal the direct SAMprior / RBesT calls on both endpoints; RWD_lang's block is reproduced on its own
data; a weight of 0 is NO_BORROW and a weight of 1 the PS-weighted prior alone; the weight falls when external outcomes
drift beyond the covariates; diagnostics and input rejection; the round trip through the gates and the example plans. The
register's `validation_evidence` lists the numbers.

## Not done

- Matched-type-I comparison (`examples/oc_full/covariate_calib_v1/FINDINGS.md`): with the likelihood-ratio weight no
  tested setting met Steve's cap (2026-10-28); the prior odds were opened on 2026-10-29 (PS_SAM 1.1, SAMprior's PPR
  weight, as for SAM), and with odds 0.3 PS-SAM meets it in calibration on every tested history (on fresh data its
  choices lie at 0.052-0.056). Not done: odds below 0.01 with the
  plan's flat vague component on continuous data (down to 0.01 it does not qualify). The OC at the platform's fixed rule are in `examples/oc_demo_ps_sam/FINDINGS.md`
  (2026-10-27): with prognostic covariates the intervals are too narrow
  even when the sources agree (continuous type I 0.077 at the default trim), among the tested outcome drifts those around
  delta or below it inflate type I most (up to 0.233 continuous at the default trim), and with 600 external controls the
  default trim makes 5-7% of fits fail.
- PS matching (`ps.method = "Matching"`) is not exposed; several external studies are pooled into one group; the PS model
  is main effects only.
- Like PSCL, a plan that puts PS-SAM on aggregate-only data is caught by the agent's tools (`compatibility`) and by the
  engine (a failed configuration with a clear message), not by the runner's plan gate.
- The trimming range is absolute (SAMprior's rule). On the platform's examples (50 current : 300 external controls) it
  drops almost half of the external controls and leaves |SMD| up to 0.17 after weighting, where [0.01, 0.99] balances to
  0.05 (HYPERPARAMS.md section 1). It stays at [0.1, 0.9], SAMprior's default (the paper gives it as an example); the
  diagnostics show it.
