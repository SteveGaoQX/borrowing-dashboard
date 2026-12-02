# B6 PS_COMMENSURATE: engine proposal (for Steve to decide)

Sijia, 2026-11-26. Status: **proposal plus a working prototype; nothing is wired into the platform.** The prototype is in
`code/` (SOURCE.md there); its result is `code/prototype_result.json`.

## Summary

- **Recommended engine:** our own Stan program through rstan, as A4's COMMENSURATE, with participant-level covariates
  and per-patient PS weights, and with the commensurability precision τ **integrated out analytically**. Neither
  psBayesborrow nor psborrow2 as they are: both write the model in the centred form and both diverge (runs/3, 4, 6).
- **The prototype already works for a binary endpoint:** on the data of runs/1 and runs/6 it matches psborrow2 within
  2 Monte Carlo SE in 4 of 4 settings (both PS routes, three τ priors) with **0 divergent transitions** in 80,000 draws,
  including the vague Gamma(0.001, 0.001) prior where psborrow2 had 573 of 20,000.
- **Four decisions needed** before the engine goes into the platform (below): engine, PS route, what the engine reports,
  defaults. Then the integration itself is the usual list (last section).

## Decision 1: how the engine samples

| option | for | against |
|---|---|---|
| **A. own Stan, τ integrated out (prototype, recommended)** | 0 divergences in all 4 prototype settings; rstan, so no CmdStan; same model as psborrow2 and A4 (prior on the precision); fits in the A4 code pattern | our own code, so it needs its own tests (we have the references: runs/1, runs/6) |
| B. own Stan, non-centred (A4's current form) | A4 already does this | the prototype's first version did this and still had 100–1,328 divergent of 20,000 draws (adapt_delta 0.9): when 150 trial patients determine the baseline gap well, the non-centred form has the opposite funnel |
| C. call psborrow2 | Genentech's official package; runs/5 reproduces its vignette exactly | needs CmdStan (not on Steve's Mac); centred, 1.5–2.9 % divergent under its vignette prior (runs/6); no covariate-standardised rates |
| D. call psBayesborrow | precompiled rstan models, runs on the Mac | centred, no adapt_delta; small τ_SD not samplable (runs/3: 7–31 % divergent, n_eff down to 33, continuous 3.7 MC SE from its limit); 2–8 % divergent even at the package-example priors (runs/4); matching only |

Why A works: with δ = α_c − α_ext, the commensurate prior δ | τ ~ N(0, 1/τ) with τ ~ Gamma(a, b) (rate b) has the
exact marginal δ ~ Student-t(2a, 0, √(b/a)), and τ | δ ~ Gamma(a + 1/2, b + δ²/2). The sampler then works on
(α_ext, δ, θ, β) only, with no funnel, and τ is drawn from its exact conditional in generated quantities; the joint
posterior is unchanged. The same trick would also apply to A4's count-based program, if A4 ever shows divergences
(I have not checked A4).

## Decision 2: how the PS enters

| option | what it does | evidence |
|---|---|---|
| **weighting** (psborrow2's vignette) | all external controls kept; each patient's log-likelihood × weight | runs/5, runs/6, prototype |
| matching (psBayesborrow) | n.EC external controls selected, weights 1 | runs/1–4, prototype |

The prototype takes a weight vector, so it supports both (matching = weights 1 on the matched rows). On the same data
the two routes answer differently (binary full pooling: log-OR 0.643 matched, 0.433 weighted; runs/2, runs/6), so the
choice matters. If weighting, three sub-choices, where the platform's PS_SAM engine (B4) and psborrow2's vignette differ:

- **PS model:** PS_SAM fits current controls vs external controls (treated left out); runs/6 and the prototype fit the
  whole trial vs external controls.
- **Trimming:** PS_SAM drops external controls outside PS ∈ [0.1, 0.9]; runs/6 trims nothing.
- **Scale of the weights:** PS_SAM rescales the odds weights to sum to Kish's n*; psborrow2's vignette divides them by
  their maximum. In a weighted likelihood the scale is the amount of external information (like a power prior), so
  this is a borrowing choice, not a detail. (runs/6: maximum-scaled weights sum to 114 for 300 external controls,
  Kish n* = 266.)

Reusing PS_SAM's PS step (`engines/R/24_engine_ps_sam.R`: glm, trimming, diagnostics) would keep the two
covariate-aware methods consistent; the scale then still has to be decided.

## Decision 3: what the engine reports

The platform's other methods report the control rate, the treatment rate and the risk difference. The model gives a
conditional log-OR (covariates in the model). The prototype adds, per draw, the covariate-standardised rates over the
current trial's patients: p_control = mean_i expit(α_c + x_i'β), p_treatment = mean_i expit(α_c + θ + x_i'β), and
their difference. In the prototype these are about 0.30, 0.38 and 0.07–0.09. Alternatives: standardise over the
treated only (an ATT-type quantity), or report only the conditional log-OR. The borrowing summary would be the
posterior of τ and of the gap δ, as A4 reports.

## Decision 4: defaults

- **τ prior.** A4's default Gamma(0.001, 0.001) keeps the two commensurate methods comparable, but runs/6 showed it is
  not neutral (with agreeing data the posterior median of τ is large: 25.7 in the prototype and 27.7 in psborrow2 for
  binary, 38.1 for survival; strong borrowing). A stated alternative is Gamma(0.5, b): the
  SD of the gap then has density ∝ σ⁻² exp(−b/σ²), mode √b (b = 0.125: mode 0.35).
- **Other priors:** Normal(0, 1000) on α_ext, θ and β in the prototype (to match psborrow2); A4 uses N(0, 10). The
  covariates are centred (common means), which does not change α_c − α_ext.
- **MCMC:** prototype 4 chains × 7,500 (2,500 warmup), adapt_delta 0.9; R-hat ≤ 1.0005, bulk ESS ≥ 12,000. Shorter is
  probably enough for the platform.
- **Endpoints:** binary first; continuous is the same model with a normal likelihood (the t marginal works the same);
  survival needs the platform's survival conventions (`engines/R/25_survival.R`) and comes last.

## Prototype result (`code/prototype_result.json`; treatment log-OR, 4 chains × 5,000 draws each)

| setting | data | τ prior | ours: mean (MCSE) | psborrow2: mean (MCSE) | z | divergent (ours) | τ median | risk difference |
|---|---|---|---|---|---|---|---|---|
| weighting | runs/6, 450 patients | Gamma(0.5, 0.125) | 0.3715 (0.0027) | 0.3669 (0.0031) | 1.11 | 0 | 4.18 | 0.074 |
| weighting | runs/6 | Gamma(0.001, 0.001) | 0.3963 (0.0029) | 0.3941 (0.0035) | 0.47 | 0 (psborrow2 573) | 25.7 | 0.080 |
| matching | runs/1, 200 patients | Gamma(0.5, 0.125) | 0.4586 (0.0028) | 0.4605 (0.0017) | 0.60 | 0 | 2.90 | 0.089 |
| matching | runs/1 | Gamma(0.5, 2) | 0.3649 (0.0029) | 0.3673 (0.0017) | 0.72 | 0 | 0.31 | 0.071 |

The psborrow2 values for the matching rows are the average of the two psborrow2 seed sets of runs/1.

## What integration would touch (once decided)

From reading how A4 COMMENSURATE and B4 PS_SAM are wired in:

- `engines/R/NN_engine_ps_commensurate.R` (new number) and the Stan file under `engines/inst/stan/`;
  participant-level input through `read_participant_level` / `pl_analysis_frame` as PS_SAM does;
- `engines/R/90_run.R` (dispatch; `CONTINUOUS_METHODS` when continuous is added);
- `src/dynborrow/register/methods.yaml`: PS_COMMENSURATE from `implementation_needed` to `ready`, endpoints, model text,
  weight / ESS definitions, `params_schema`, `param_guide`;
- `src/dynborrow/plans.py`, `screening.py`, the dashboard (`app/app.py` parameter ranges, `theme.py` / `views.py`
  colours), and the Python tests that list methods (param-guide count, compare-all method lists);
- tests: R testthat against the stored psborrow2 results (runs/1, runs/6) and the fences (runs/2), Python register
  tests;
- `docs/design/PS_COMMENSURATE.md`.

## Steve's decisions

- **2026-11-29, decision 2 (how the PS enters): both routes, as two separately named methods.** The weighted route is the
  propensity score-weighted commensurate prior (register `PS_COMMENSURATE`), the matched route the propensity
  score-matched commensurate prior (`PS_COMMENSURATE_MATCHED`), both `implementation_needed`. The prototype already takes
  a weight vector, so one engine can serve both. Still open: decision 1 (sampler), decision 3 (what the engine reports),
  decision 4 (defaults), and for the weighted route the PS model, the trimming and the scale of the weights.

- **2026-12-02, Sijia, the rest (Steve asked me to decide; evidence in `runs/7/CHECK.md`):**
  1. Sampler: the τ-integrated program through rstan, cached with `auto_write` as A4 (first compile 71 s). `tau_fixed`
     added (0 estimates τ, > 0 fixes it): at 1e8 and 1e-8 it sits on the pooled and the separate-intercept glm (0.05 MLE-SE).
  2. Weighted route: odds weights rescaled to sum to Kish's n* (as PS_SAM). The max-scaled sum moves 16 % when the one
     largest weight is dropped; only Σw = n* makes the weighted likelihood's precision equal the variance of Σwy/Σw.
     The scale matters little here: borrowing reaches α_c through 1/(1/τ + 1/I_ext), and the log-OR posterior was the
     same under both scales (0.371 / 0.371; 0.396 / 0.397 under Gamma(0.001, 0.001)).
  3. Report the covariate-standardised control rate, treatment rate and risk difference; the conditional log-OR also,
     labelled conditional (0.03–0.04 above the marginal log-OR here).
  4. Default τ prior Gamma(0.5, 0.125) = Cauchy(0, 0.5) on the baseline gap. On the runs/4 replicates it keeps most of
     the power of Gamma(0.001, 0.001) (0.566 vs 0.586 without drift) with a lower worst type I error (0.046 vs 0.054);
     Gamma(0.001, 0.001) stays an option.
