# A7 BHM / EXNEX — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

- **BHM.** θ_j = logit(p_j), j = 1…J strata (historical studies and the current control), θ_j ~ N(μ, τ²), priors on μ
  and τ. Each stratum's posterior is shrunk towards μ; τ controls how much. Applied to historical controls, the
  current-stratum posterior equals that of the MAP approach (A5): the MAP prior is the BHM predictive, updated with
  the current data (meta-analytic-predictive = meta-analytic-combined).
- **EXNEX** (Neuenschwander et al. 2016). θ_j ~ p_j · N(μ, τ²) + (1 − p_j) · N(m_j, s_j²): with prior probability p_j
  stratum j is exchangeable with the others (EX), otherwise it has its own weakly informative prior (NEX). The
  posterior EX probability is reported per stratum. Several EX components are allowed (the paper's sarcoma example
  uses two). The p_j matrix selects the analysis: all 1 = BHM; 1 for historical and w for the current stratum =
  robust MAP; all < 1 = EXNEX in which historical strata may also defect; all ≈ 0 = stratified (no borrowing).

## When to use it

- Several historical control studies, and a concern that **one** of them (not all) may be non-exchangeable — the
  "single contaminated study" setting (review §T4 Family B). Robust MAP (A5) only protects against conflict between
  the historical data as a whole and the current trial; EXNEX can isolate an outlying historical study.
- Basket / multi-stratum trials (its original setting); for historical borrowing, treat each historical study and the
  current control as strata.
- Plain BHM when exchangeability is credible and a one-step analysis with study-level estimates is wanted.

## Edge cases and failure modes

- **τ with few strata.** With 3–4 strata τ is barely identified; the τ prior largely sets the amount of shrinkage
  (as in A5; in the A5 smoke example with three studies the posterior mean of τ was 0.21 against a
  HalfNormal(0.5) prior mean of 0.40 — the data move it, but the 95% interval stays wide, about
  0.01–0.74 in an exploratory run of the same fit).
- **Prior-data conflict.** BHM has no explicit protection: an outlying current stratum is pulled towards μ (smoke:
  13/30 = 0.43 shrunk to 0.33). EXNEX lets it escape (0.38 with p = 0.5), but small strata provide little evidence,
  so the posterior EX probability stays near its prior (0.51–0.54 from 0.5 in the smoke example).
- **Choice of p_j and the NEX prior** drives the result; NEX priors should be weakly informative (roughly unit
  information) and centred sensibly — a very vague NEX prior makes NEX look implausible and pushes strata to EX.
- **Label switching / multimodality** when several EX components are used; check traces.
- **Implementation pitfalls.** bhmbasket shares one EX weight across strata (cannot do the robust-MAP configuration);
  OncoBayes2 requires a dose (slope) term and bounds p to [1e-6, 1]; exnexstan's reported EX probabilities have the
  prior weights swapped (correct only at p = 0.5; posterior rates unaffected).
- **Survival.** Per-interval EXNEX on PWE log-hazards exists only as the Roychoudhury & Neuenschwander 2020 BUGS code;
  hdbayes' PWE BHM leaves interval hazards independent and so borrows nothing about the baseline hazard.
- **No covariates** in any EXNEX implementation found (OncoBayes2's covariate is dose).

## Endpoints

Binary (all implementations); continuous BHM (RBesT, hdbayes, historicalborrow; EXNEX-normal only in an arXiv paper);
count BHM (RBesT, hdbayes) and EXNEX (exnexstan); survival BHM (hdbayes PWE/AFT/cure) and EXNEX (2020 BUGS code).

## References

Neuenschwander B, Wandel S, Roychoudhury S, Bailey S (2016) Robust exchangeability designs for early phase clinical
trials with multiple strata. Pharmaceutical Statistics 15:123–134 · Neuenschwander B et al. (2010) Clinical Trials
7:5–18 · Schmidli H et al. (2014) Biometrics 70:1023–1032 · Roychoudhury S, Neuenschwander B (2020) Stat Med 39:984–995
· Chugh R et al. (2009) J Clin Oncol 27:3148–3153 (sarcoma basket data) · OncoBayes2 (Novartis, CRAN 0.10.0) ·
bhmbasket (CRAN 1.1.0) · exnexstan (GitHub 0.1.0).
