# Hyperparameter Review — Bayesian Borrowing Methods

## A3a — EB Power Prior

### 1. Maximum borrowed sample size (`max.dn`)

`max.dn` belongs to group (a), as it controls the maximum amount of borrowing. The default is `FALSE`, meaning no additional borrowing cap. The author's package examples use `FALSE`, `50`, and `125`, but no fixed value or general tuning range is recommended.

This parameter limits the total borrowed sample size, $\sum_i \delta_i n_i$, across all historical studies. If the estimated borrowing exceeds the cap, all discount weights are proportionally rescaled. A smaller cap may reduce type I error inflation at the cost of lower power at zero drift. However, the papers do not directly compare the operating characteristics under different caps.

**Recommendation:** Tune `max.dn`. The author-used settings are `FALSE`, `50`, and `125`. No general tuning range is specified.

Note that `max.dn = 0` does not disable borrowing in the current implementation; it is equivalent to having no additional cap.

**References:**

- Gravestock & Held (2017), p. 355, Section 4.1.
- `binom.PP.EB.R`, lines 11, 21, 55–57.
- `RandModel75.R`, lines 41–43.
- `Binomial_knitr.Rnw`, lines 189–190.

### 2. Multiple historical studies (Combined, Separate, Pooled)

Gravestock and Held (2019) compared all three approaches and explicitly recommended Combined.

- **Pooled:** Estimates a common discount for all historical studies and cannot adapt to between-study heterogeneity through study-specific discounts.
- **Separate:** Estimates each discount independently, which may lead to excessive borrowing.
- **Combined:** Estimates all discounts jointly. In the authors' simulations, it showed less type I error inflation, less power loss, and more stable operating characteristics.

This is a modelling choice that affects both the amount of borrowing and adaptation to prior-data conflict, rather than a numerical approximation (group c).

**Recommendation:** Fix the variant to Combined; no tuning is needed.

**References:**

- Gravestock & Held (2019), p. 1203, Sections 2.1.1–2.1.2; pp. 1204–1205, Section 2.3.
- p. 1208, Table 1.
- Sections 4.2.1 and 4.3, Figures 5–6.
- p. 1216, Section 5, first paragraph (explicit recommendation of Combined).

### 3. Continuous EB Power Prior (`normal.PP.EB`)

The continuous EB power prior has no tunable borrowing hyperparameters in the reviewed formulation. The paper assumes known and fixed standard errors and uses a flat initial prior on the mean.

For a single historical study, the EB estimate of $\delta$ is available in closed form, as given in Equation (4) of the Supporting Information.

The four arguments in `normal.PP.EB` — `x`, `sd`, `X`, and `SD` — represent the historical mean, historical standard error, current mean, and current standard error, respectively. They are data inputs rather than hyperparameters.

The numerical optimizer belongs to group (c) and should be fixed after accuracy checks.

**Recommendation:** No hyperparameter tuning is needed.

**References:**

- Gravestock & Held (2017), p. 351, Section 2.3.
- Supporting Information, p. 1, Sections A and A.1.
- Supporting Information, p. 2, Section A.3, Equations (3)–(4).
- `normal.PP.EB.R`, lines 11–35.

### 4. Borrowing weight ($\delta$)

$\delta$ is estimated from the historical and current data by maximizing the marginal likelihood over $[0,1]$, rather than being specified by the user.

The two clinical examples in Gravestock and Held (2017) yield estimates of $\delta = 0.44$ and $\delta = 1$. As the conflict between historical and current data increases, the estimated discount generally decreases, reducing the amount of borrowing.

**Recommendation:** Do not tune $\delta$ or assign a prior distribution to it in this EB formulation. It is a data-estimated parameter.

**References:**

- Gravestock & Held (2017), p. 351, Section 2.3, Equations (8)–(9).
- p. 352, Figure 1A.
- p. 353, Section 3.

### 5. Output format (`mix`)

The default is `FALSE`. Setting `mix = TRUE` returns a mixture prior object, while `mix = FALSE` returns a density function.

This argument is intended to change the output format, not the underlying statistical model or borrowing mechanism.

**Recommendation:** Fix `mix = TRUE` to avoid the documented indexing issue when a single observed current count is supplied. No tuning is needed.

**Reference:**

- `binom.PP.EB.R`, lines 12, 21, 62–77.

### 6. Initial prior

The operating-characteristics analysis in Gravestock and Held (2017) uses Beta(0.001, 0.001). The Combined formulation in Gravestock and Held (2019) uses Beta(1,1), which is also the default in StudyPrior. The continuous EB formulation uses a flat initial prior.

**Recommendation:** Keep the platform's prespecified initial prior fixed. No tuning is needed.

**References:**

- Gravestock & Held (2017), p. 355, Section 4.
- Gravestock & Held (2019), pp. 1204–1205, Section 2.3.
- Supporting Information (2017), p. 1, Section A.1.
- `binom.PP.EB.R`, line 21.

### Conclusion

For the comparison page, tune only `max.dn` for the binary EB power prior (author-used settings: `FALSE`, `50`, and `125`; no general tuning range is specified). Fix the multi-study variant to Combined, `mix = TRUE`, and the platform's prespecified initial prior. Estimate $\delta$ from the data, and do not tune any borrowing hyperparameters for the reviewed continuous EB power prior.

---

## A6 — EB Robust MAP (Zhang et al., 2023)

### Hyperparameters (EBrmap 1.0)

| hyperparameter | argument | meaning | default | how to choose | when to change |
|---|---|---|---|---|---|
| MAP prior | `map_obj` | RBesT mixture approximating the MAP prior; carries all gMAP hyperparameters (τ prior, intercept prior, MCMC) | none (required) | As in A5. Paper simulations: Binary: τ ~ HalfNormal(1), μ ~ N(0, 2²) (§3.2); Normal: τ ~ HalfNormal(44), μ ~ N(0, 88²) (§3.1); TTE: τ ~ HalfNormal(0.5), μ ~ N(0, 10²) (§3.3). | Few studies → τ-prior sensitivity |
| vague prior | `vague_prior` | robust component; must be the same family as `map_obj` | none | Binary: Beta(1,1) (ESS = 2) (paper §3.2). Normal: N(−50, 88²), ESS = 1 in the paper's simulation (§3.1). Gamma: mean from the MAP median (paper §3.3), with an effective number of events of 1. | Endpoint-specific |
| γ | `ppp_cut` | minimum two-sided prior-predictive p-value used to select the smallest vague prior weight; if no weight reaches γ, set the weight to 1 | none (required) | Paper: 0.80 binary, 0.85 normal, 0.75 TTE; 0.90 in the TTE clinical example. First inspect borrowing-weight curves, then calibrate by simulating type I error / power (§2.2). | Always state it; never change after unblinding |
| current sample size | `n` | binary/normal: number of current control subjects; TTE: total exposure | none | data | — |
| response range | `y_range` | continuous and Poisson/TTE: range of possible current responses for the weight table | NA | wide enough to contain any plausible y; Poisson/TTE limits must be non-negative integers | Normal: widen if observed y falls outside |
| grid size | `nbreak` | normal branch: number of grid points over `y_range` | 100 | finer grid = smaller approximation error, slower | If `wEB` returns a weight for a far grid point |
| weight grid | (hard-coded) | `w = seq(0, 1, 0.01)` in `R/EB_rMAP.R` | 0.01 step | not settable | — |

### 1. Review of the existing hyperparameter table

The existing table is mostly correct. The following revisions were made:

- `map_obj`: Added the heterogeneity prior and population-mean prior settings for normal and TTE endpoints.
- `vague_prior`: Added the actual normal prior used in the paper and clarified that the TTE vague prior has an effective number of events of 1, as specified in Section 3.3.
- `ppp_cut`: Added the fallback rule when no mixture weight satisfies the threshold, the TTE clinical example setting, and the two-step calibration procedure.
- `y_range`: Clarified that the limits must be non-negative integers for Poisson/TTE endpoints.

The remaining entries (`n`, `nbreak`, and weight grid) are correct and remain unchanged.

**References:** Zhang et al. (2023), Sections 2.2–2.3, 3.1–3.3, and 4; `EB_rMAP.R`, lines 103–106.

### 2. Prior-predictive p-value threshold γ (`ppp_cut`)

- **Classification:** (b), conflict back-off.
- **Default:** None (required).
- A larger γ imposes a stricter requirement for prior-data agreement and generally reduces borrowing. A smaller γ allows borrowing over a wider range of prior-data conflict.
- The paper uses γ = 0.80 for binary, 0.85 for normal, and 0.75 for TTE simulations. The TTE clinical example uses 0.90.
- The paper considers 0.75, 0.80, 0.85, 0.90, and 0.95. The author's normal vignette additionally considers 0.70.
- Figure 1 directly demonstrates the impact of γ on borrowing weights. However, the paper does not systematically compare type I error and power across different γ values.

**Recommendation:** Tune γ. The authors explicitly identify γ as the only additional tuning parameter in EB-rMAP. They recommend first examining borrowing-weight curves and then evaluating operating characteristics through simulations. No universal tuning range is specified.

**References:**

- pp. 849–850, Section 2.2, Equations (3)–(4): definition of PPP and γ.
- p. 850, Section 2.2: two-step calibration procedure.
- p. 852, Section 3.1, Figure 1: effect of γ on borrowing.
- p. 854, Section 3.2; p. 855, Section 3.3; pp. 856–857, Section 4: settings used.
- `EBrmap/vignettes/normal.Rmd`, lines 65–84.

### 3. MAP heterogeneity prior (τ prior)

- **Arguments:** `tau.dist`, `tau.prior`.
- **Classification:** affects baseline borrowing strength (a) and indirectly affects conflict back-off (b). It does not impose a hard borrowing cap.
- A smaller τ generally leads to more borrowing, while a larger τ allows greater between-trial heterogeneity and generally reduces borrowing.

The authors use the following priors:

- Binary: HalfNormal(1), on the log-odds scale.
- Normal: HalfNormal(44), on the original outcome scale.
- TTE: HalfNormal(0.5), on the log-hazard scale.

The authors fix the heterogeneity prior within each simulation and do not compare operating characteristics across different τ prior settings.

**Recommendation:** Fix an outcome-specific τ prior. No general tuning range is specified.

**References:**

- p. 848, Section 2.1, Hyper-priors: role of the heterogeneity parameter.
- p. 852, Section 3.1, first paragraph: normal setting.
- p. 854, Section 3.2, second paragraph: binary setting.
- p. 855, Section 3.3, second paragraph: TTE setting.

### 4. MAP population-mean prior

- **Argument:** `beta.prior`.
- **Classification:** model specification.
- The population-mean prior affects the construction of the MAP prior and therefore indirectly affects borrowing.

The authors use weakly informative normal priors:

- Binary: N(0, 2²), on the log-odds scale.
- Normal: N(0, 88²), on the original outcome scale.
- TTE: N(0, 10²), on the log-hazard scale.

The paper does not compare different population-mean priors in terms of type I error or power.

**Recommendation:** Fix a weakly informative prior appropriate for the outcome scale. No general tuning range is specified.

**References:**

- p. 848, Section 2.1, Hyper-priors.
- p. 852, Section 3.1, first paragraph.
- p. 854, Section 3.2, second paragraph.
- p. 855, Section 3.3, second paragraph.

### 5. Robust component (`vague_prior`)

- **Default:** None (required).
- **Classification:** robust component specification; affects conflict back-off and the resulting amount of borrowing.
- The vague prior must belong to the same distribution family as the MAP mixture components.

The authors use the following settings:

- Binary: Beta(1,1), ESS = 2. Beta(0.5,0.5) is also mentioned as an alternative but is not evaluated in the simulations.
- Normal: N(−50, 88²), ESS = 1. The mean is based on the historical meta-analysis, and the prior SD equals the known outcome SD.
- TTE: Gamma prior with its mean determined by the MAP median and an effective number of events of 1. In the clinical example, the vague prior has a mean of 0.42, equal to the MAP prior mean, and an effective number of events of 1.

The paper does not directly compare operating characteristics under different vague prior specifications.

**Recommendation:** Fix an endpoint-specific vague prior. No general tuning range is specified.

**References:**

- p. 848, Section 2.1, paragraph before Equation (2): binary prior alternatives.
- p. 850, Section 2.2: rationale for focusing on γ calibration.
- p. 851, Section 2.3: Gamma vague prior and effective number of events.
- p. 852, Section 3.1, first paragraph: normal setting.
- p. 854, Section 3.2, second paragraph: binary setting.
- p. 855, Section 3.3, second paragraph: TTE simulation setting.
- p. 856, Section 4, paragraph below Figure 2: TTE clinical example.

### 6. Outcome-specific parameter settings

| Parameter | Binary | Normal | Exponential TTE |
|---|---|---|---|
| Likelihood | Binomial | Normal (known SD) | Poisson (constant hazard) |
| MAP prior | Beta mixture | Normal mixture | Gamma mixture |
| Prior predictive distribution | Beta-Binomial mixture | Normal mixture | Gamma-Poisson mixture |
| γ | 0.80 | 0.85 | 0.75 |
| τ prior | HalfNormal(1) | HalfNormal(44) | HalfNormal(0.5) |
| Population-mean prior | N(0, 2²) | N(0, 88²) | N(0, 10²) |
| Vague prior | Beta(1,1) | N(−50, 88²) | Gamma, mean determined by MAP median |
| Vague prior ESS | 2 | 1 | 1 event |
| Reference | p. 854, §3.2 | p. 852, §3.1 | p. 855, §3.3 |

These are the settings used in the authors' simulations, not universal defaults. The corresponding likelihoods, priors, and prior predictive distributions are listed in Table 1 on p. 850.

### Conclusion

For the comparison page, tune only γ (`ppp_cut`) for EB-rMAP. The author-explored values are 0.70, 0.75, 0.80, 0.85, 0.90, and 0.95, including the package examples. No universal tuning range is specified.

Fix the outcome-specific heterogeneity prior, population-mean prior, and vague prior. The mixture weight is estimated from the current data using Equation (4). Numerical settings (`y_range`, `nbreak`, weight grid, MCMC settings, and mixture approximation) should be fixed after numerical accuracy checks rather than tuned for type I error or power.
