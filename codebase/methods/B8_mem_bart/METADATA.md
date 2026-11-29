# B8 — MEM + BART causal borrowing: method metadata

DRAFT — not yet reviewed

## What it does

Target: the population average treatment effect (PATE) in the **primary** source (e.g. the current trial),
E[Y(1) − Y(0)] averaged over the primary source's covariate distribution. Supplemental sources (external cohorts) can
sharpen the outcome model.

1. Multisource exchangeability models (Kaizer, Koopmeiners, Hobbs 2018): with r supplemental sources there are 2^r
   MEMs; in each, a subset of sources is declared exchangeable with the primary source (same conditional mean
   E[Y | A, X]) and pooled with it; the rest are modelled separately.
2. For each MEM, the conditional mean is fitted by BART (or a Bayesian linear model with a normal–inverse-gamma prior)
   on the pooled data; the PATE posterior is obtained by g-computation (predict Y under A = 1 and A = 0 for the primary
   source's covariates and average).
3. Each MEM's marginal likelihood (BART: estimated by Monte Carlo over `nprior` prior-tree draws; BLM: closed form, multivariate-t density `mvtnorm::dmvt` of the conjugate normal–inverse-gamma model) times its prior
   (product of per-source exchangeability probabilities, default 0.5) gives the posterior MEM probabilities; the final
   PATE posterior is the mixture.

So borrowing is all-or-nothing per source within a MEM, averaged over MEMs — source-level, not patient-level, and
based on the whole conditional mean function, not only the control baseline.

## When to use it

- Continuous outcome; several external sources of different quality; confounding by measured covariates in the
  primary or supplemental sources (the outcome model adjusts for them; BART avoids specifying the functional form).
- When some sources may be entirely incompatible and should be dropped as a whole.
- Hybrid control arm with external controls: supported for BART with ≥ 2 covariates (see failure modes).

## Edge cases and failure modes

- **Outcome drift the covariates cannot explain**: a shifted source changes E[Y | A, X], so its MEMs lose marginal
  likelihood and the source is dropped (smoke test: shift +1.5 → posterior exchangeability ≈ 0). A **small** shift
  relative to the noise is not detectable and is borrowed; the operating characteristics depend on the per-source
  prior probability (`exch_prob`, `model_prior`).
- **Controls-only supplemental sources** (the hybrid-control use): `estimator = "bayesian_lm"` errors ("0 (non-NA)
  cases") because each source is first fitted on its own and the treatment column is constant (the same happens for
  any column constant within a source); `estimator = "BART"` works with ≥ 2 varying predictors in every source, errors
  with one ("'dimnames' applied to non-array"), and with none (treatment-only formula and a controls-only source) R
  aborts with a segmentation fault. The platform's wrapper `engines/R/30_mem_bart_wrapper.R` (`mem_bart_pate()`)
  refuses these inputs with a message before borrowr is called (`engines/tests/testthat/test-mem-bart.R`).
- **Monte-Carlo marginal likelihood.** The BART marginal likelihood is an average over `nprior` prior-tree draws, so
  the MEM probabilities carry Monte-Carlo error. Near 0 or 1 it does not show; for a source in between, P(exchangeable)
  varied between seeds from 0.06 to 0.63 (SD 0.18) at the default nprior = 100 and with an SD of 0.11 at 400 (runs/3).
- **Warning of every BART fit**, "subscript out of bounds (index 0 >= vector size 0)": borrowr's sampler takes the
  address of element 0 of the empty test-set vector (`src/cwbart.cpp` line 82); the pointer is never used without test
  rows, and adding a test row removes the warning and leaves every result bit-identical (runs/5).
- **Number of MEMs grows as 2^r** — fine for 2–4 sources, not for many.
- **Effect heterogeneity.** PATE is defined on the primary source's covariate distribution; supplemental sources with
  different covariate ranges contribute through the outcome model (extrapolation risk for BART outside the support).
- **No binary, count or survival outcome** in the package or the paper.
- **Output is Bayesian** (posterior draws, `credint()`); frequentist operating characteristics need simulation.

## References

- Boatman JA, Vock DM, Koopmeiners JS (2021). Borrowing from supplemental sources to estimate causal effects from a
  primary data source. *Stat Med* 40(24):5115–5130.
- Kaizer AM, Koopmeiners JS, Hobbs BP (2018). Bayesian hierarchical modeling based on multisource exchangeability.
  *Biostatistics* 19(2):169–184.
- Chipman HA, George EI, McCulloch RE (2010). BART: Bayesian additive regression trees. *Ann Appl Stat* 4(1):266–298.
- borrowr 0.2.0 reference manual (CRAN).
