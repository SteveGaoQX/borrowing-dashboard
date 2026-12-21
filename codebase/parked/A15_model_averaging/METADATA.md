# A15 Model averaging / stacking over borrowing priors — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

Given M fitted borrowing models (each a full posterior for the same current-data parameters), form the ensemble
posterior p(θ | D) = Σ_m w_m p_m(θ | D, D₀) with weights from one of:

- **BMA:** w_m ∝ π_m · p_m(D | D₀), marginal likelihoods by bridge sampling (hdbayes `*.logml.*`).
- **Pseudo-BMA:** w_m ∝ exp(elpd_LOO,m), elpd from PSIS-LOO of each model's pointwise log-likelihood of the current
  data; **pseudo-BMA+** adds Bayesian-bootstrap regularisation.
- **Stacking:** w = argmax Σ_i log Σ_m w_m p_m(y_i | y_−i) over the simplex (Yao, Vehtari, Simpson & Gelman 2018).

hdbayes then draws from the ensemble by resampling model draws in proportion to w (`sample.ensemble`). This is a
software feature of hdbayes 0.2.0 with no methods paper for the borrowing context. The other method bundled in this
row, Schwartz et al. 2026 SPx, averages over three prior components for a binary rate — a different construction.

## When to use it

- When several borrowing priors are defensible and the analysis should not depend on choosing one; as a sensitivity
  or "model-uncertainty" summary next to a prespecified primary analysis.
- Exploratory or design-stage work; for confirmatory use the weights must be prespecified in method (not value) and
  operating characteristics simulated.

## Edge cases and failure modes

- **Stacking weights can be non-identified.** With a single binary arm, the stacking objective depends on the weights
  almost only through one averaged probability; in our closed-form check two weight vectors differing by 0.24 had the
  same objective to 1e-5. Validate the stacked predictive, not the weights.
- **Only the current data are scored.** Every weight rewards predicting the current data; a model that ignores the
  historical data (no borrowing) is favoured whenever the current data alone predict well — the ensemble can
  systematically down-weight borrowing in small trials, and with conflict it moves towards no borrowing (that is the
  intended protection, but it uses the current data twice: for weights and for the posterior).
- **BMA sensitivity** to vague priors in the component models (marginal likelihoods depend on prior scale); pseudo-BMA
  and stacking do not have this problem but need reliable PSIS (check Pareto k; hdbayes calls `loo()` without
  `r_eff`, so the MCSE of elpd ignores autocorrelation).
- **Component restrictions in hdbayes:** robust MAP (`glm.rmap`) has no pointwise log-likelihood, so it cannot be
  stacked; `lm.npp` is unsupported.
- **Operating characteristics** of ensemble decisions are unknown in general; simulate.

## Endpoints

Whatever the component models support: binary, continuous, count (GLM), survival (PWE, AFT, cure-PWE) in hdbayes.

## References

Yao Y, Vehtari A, Simpson D, Gelman A (2018) Using stacking to average Bayesian predictive distributions. Bayesian
Analysis 13:917–1007 · Vehtari A, Gelman A, Gabry J (2017) Practical Bayesian model evaluation using leave-one-out
cross-validation and WAIC. Statistics and Computing 27:1413–1432 · Alt EM, Chen X, Carvalho LM, Ibrahim JG (2026)
hdbayes. R Journal 18(1) (no ensemble material; feature added in 0.2.0) · Schwartz DE, Ji Y, Wang L (2026) Dynamic
borrowing from historical controls via the synthetic prior with covariates in randomized clinical trials. Stat Med
45:e70567.
