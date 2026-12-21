# A8 Elastic prior — hyperparameter guide (as specified in Jiang, Nie & Yuan 2023; the settings of the scripts in `code/` are at the end)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | meaning | paper's value | how the paper chooses it | when to change |
|---|---|---|---|---|
| δ | clinically significant difference between θ_c and θ_h; defines the incongruent scenarios of the calibration | binary 0.24; normal 1 (σ = 1); survival exp(1) on the HR scale; elastic MAP 1 | elicited from subject-matter experts (§2.1.2 step 1); must be large enough for T to separate it from 0 at the given n | larger δ → more borrowing and more type I inflation |
| elastic function form | logistic g(T) = 1/(1 + exp(a + b log T)); generalized logistic with exponent c on log T; step g = 1{T ≤ T_q0} | EP1 = logistic, EP2 = step | step "recommended for practical use" (§2.1.2) | logistic for smoother borrowing |
| a, b (logistic) | location and slope of g on log T; b > 0 | per scenario (not reported) | closed form from eq. (3) given T_q0, T_q1, C1, C2 | recompute whenever n_c, n_h or D_h change |
| c (generalized logistic) | rate of change from borrowing to no borrowing | not used in the simulations | — | optional |
| C1, C2 | target g at T_q0 and T_q1 | 0.99, 0.01 ("e.g.") | fixed constants close to 1 and 0 | rarely |
| q0, q1 | percentiles of T under congruence (q0) and incongruence (q1) defining the borrowing / no-borrowing regions | chosen by grid search | maximize utility U over {0.3, …, 0.9}² step 0.1 (SI Appendix A); step function: q0 only | — |
| w1, w2, η | utility U = ρ − w1·ψ − w2·(ψ − η)·1{ψ > η} | 1, 2, 0.1 | stated in §2.1.2 / §3.1 | w2 = ∞ caps type I error at η; customize to the application |
| R | number of simulated current-control datasets per calibration scenario | not stated | — | ≥ 10,000 recommended (choose so percentiles are stable) |
| congruence statistic T | scaled chi-square (binary), scaled abs(t) (normal), scaled log-rank (survival); each multiplied by max(n_c, n_h)^(−1/4) | as listed | needed for consistency (Theorem 1) | any statistic that → 0 under congruence and → ∞ otherwise |
| π0 | vague initial prior | binary Beta(α0, β0), "e.g. α0 = β0 = 0.1"; normal flat; survival Ga(0.1, 0.1) per interval | small values | sensitivity |
| PWE cutpoints | survival intervals | J = 3, cutpoints 16 and 28 (SI Appendix I) | not discussed | revisit the cutpoint convention after reproducing SI Table 1 |
| probability cutoff C | reject H0 if P(θ_t − θ_c > 0 \| data) > C | calibrated per method | 5% type I error under the null congruent scenario, 10,000 simulated trials | — |
| treatment-arm prior | vague, no borrowing | NP | — | — |

## Settings in the scripts (`code/`, reviewed 2026-11-10)

C1 = 0.99 and C2 = 0.01 everywhere; R = 50,000 calibration simulations; c = 1. The quantiles are the ones fixed in the
source code for the paper's designs; the grid search over (q0, q1) is not part of the scripts, so a new design needs new ones.

| script | delta | logistic: q0 (congruent), q1 (incongruent) | step: quantile of T under congruence | efficacy cutoff |
|---|---|---|---|---|
| `binary_calibrated.R` | 0.24 | 0.90, 0.10 | 0.91 | calibrated on 10,000 null trials: 0.9420 (EP1), 0.9443 (EP2) |
| `normal_optimized.R` | 1 | 0.95, 0.02 | 0.987 | the source's 0.918 |
| `normal_covariate_optimized.R` | 1, 0.2, 1.5 (outcome, binary covariate, continuous covariate) | 0.999, 0.001 | 0.999 | calibrated: 0.9189 (both); the source's 0.912 with `use_calibrated_cutoff <- FALSE` |
| `multiple_optimized.R` | 1 | 0.995, 0.03 | 0.99 | calibrated: 0.9180 (EMAP1), 0.9233 (EMAP2) |
| `survival_optimized.R` | hazard ratio exp(1) | 0.99, 0.05 | 0.995 | calibrated: 0.9708 (both); the source's was 0.922 |

`smoke_test.R` still records `not_run` (it predates the code).

---

# A8 Elastic prior — hyperparameter review

**Working draft (2026-12-10--12-12, 12-17) —  the recommendations are provisional for discussion.**

The roles of these hyper params follow the review request: (a) it controls maximum available borrowing, (b) it controls withdrawal of borrowing under conflict.
Here I wrote modeling and decision choices separately. Authors' choices and our recommendations are kept apart.

## δ: review note

The authors recommend eliciting δ from subject-matter experts: it specifies a
clinically meaningful discrepancy under which borrowing is inappropriate. We cannot really estimate this internally from the model. (§2.1.2, pp. 52–53).

- **Role:** primarily the conflict scale for withdrawal of borrowing (b), not a
  separate maximum-borrowing cap. Larger δ generally encourages more borrowing
  (p. 53).
- **Authors' choices:** binary δ=0.24 (24 percentage points); normal δ=1 outcome
  unit (simulation σ=1); survival δ=exp(1)≈2.72 on the hazard-ratio scale;
  elastic MAP δ=1 (see code notation below). With covariates, the discrepancies
  are (1, 0.2, 1.5) for the outcome, binary covariate and continuous covariate.
- **Evidence:** the supplied scripts doesnt have any δ sensitivity sweep; the choices
  are design specific, and they do not establish a universal value or tuning range.
- **Our provisional recommendation:** use the authors' choices as reference
  settings for their respective designs. For a new application, prespecify δ
  clinically and assess possible alternatives; should recalibrate when δ changes.

**Code notation:** In the authors' code, δ is called `gamma` for binary,
normal and covariate calibration,and `hr` for survival.
[Elastic MAP](code/multiple_optimized.R) uses `gamma*sig`,
so its `gamma` is an SD multiplier; single-history normal `gamma` is in outcome units.

## Elastic function form

- **Role:** a modeling choice governing the borrowing transition (b).
- **Authors' choices:** logistic EP1 and step EP2; the paper reports similar
  operating characteristics and recommends the simpler step function for practical
  use (§2.1.1–2.1.2, pp. 51–54, equations 2/5).
- **Our provisional recommendation:** use step as the primary reference; treat
  logistic as a separately declared variant rather than an extra continuous reference.

## Shape parameter c

- **Role:** changes the transition's shape (b).
- **Authors' choices:** all supplied OC scripts fix c=1. Figure 1 illustrates
  c=-6, -2, 1, 4 and 8, but is not an OC sensitivity study (pp. 51–52).
- **Our provisional recommendation:** fix c=1; the reviewed evidence does not
  establish an OC-based tuning range for c.

## Derived logistic coefficients a and b

- **Role:** jointly locate and shape withdrawal of borrowing (b).
- **Authors' procedure:** derive a,b from `g(T_q0)=C1` and `g(T_q1)=C2`;
  there is no universal numerical pair (§2.1.2, equation 3, p. 53;
  [calibration code](code/binary_calibrated.R), `decide_para`).
- **Our provisional recommendation:** recompute them for each calibration;
  avoid adding a,b as independent tuning dimensions. For c=1 and C1>C2,
  require T_q0<T_q1 to obtain a decreasing curve with b>0.

## Calibration quantiles q0 and q1

- **Role:** define the borrowing and withdrawal regions (b), affecting the
  power/type-I-error trade-off (§2.1.2, p. 53).
- **Authors' choices:** Appendix A has a joint grid `{0.3,0.4,...,0.9}²`;
  step uses q0 alone. The supplied code uses the endpoint-specific values below,
  with paper q0/q1 named `q1`/`q2` in the functions.
- **Evidence limit:** several supplied settings fall outside that Appendix A
  grid; the scripts supply chosen values, but without a utility-search implementation(which is what the paper said how we should actually choose those values for q0 and q1.).
  Their selection history is therefore not established by this code.
- **Our provisional recommendation:** these should be studio's main tuning candidate:
  q0 alone for step, or q0/q1 jointly for logistic. Use the paper grid and reported
  code values(such as type1 error and power) as reference to pick the best performing candidates.


## Anchor weights C1 and C2

- **Role:** target borrowing weights at the calibration anchors (b); C1 is not
  a global maximum-borrowing cap.
- **Authors' choices:** C1=0.99, C2=0.01, described as examples near 1/0 in
  equation 3 and fixed in all supplied scripts as `large`/`small` (p. 53).
- **Our provisional recommendation:** fix these at 0.99/0.01; no separate
  sensitivity sweep is supplied to justify two more tuning dimensions.

## Utility weights w1, w2 and threshold η

- **Role:** decision preferences selecting the borrowing curve, rather than
  direct borrowing caps: `U=power-w1*ψ-w2*(ψ-η)*I(ψ>η)`.
- **Authors' choices:** w1=1, w2=2, η=0.1; the paper permits customization
  (§2.1.2, equation 4, p. 53). ψ is assessed at the specified incongruent case;
  η=0.1 is not Studio's additional 2.5-percentage-point error allowance.
- **Our provisional recommendation:** use (1,2,0.1) for the paper reference.
  Keep the comparison objective fixed; for Studio, I consulted with codex
  and we think its better to select quantiles against its
  stated drift-window error budget rather than also tuning these penalties.

## Congruence statistic T and its scaling

- **Role:** a modeling choice determining how conflict is measured (b).
- **Authors' choices:** binary χ², normal |t| and survival a log-rank statistic
  (the supplement does not say which form),
  each scaled by `max(n_c,n_h)^(-1/4)` (§2.1.1/2.2, pp. 51, 54–55;
  Supplement E, p. 6). Covariates use `-log(Fisher combined p)` after scaling
  the component statistics (Supplement H, p. 9).
- **Elastic MAP:** `T=-log(two-sided posterior predictive p)`, without that
  scaling; the paper distinguishes this from its consistency-preserving
  alternative (§2.3, pp. 55–56; [MAP code](code/multiple_optimized.R)).
- **Our provisional recommendation:** probably fix the statistic and scaling within
  each declared variant; recalibrate if they change.

## Priors constructing the elastic MAP prior

- **Role:** both (a) and (b): they affect the MAP information available before
  discounting and the predictive distribution used to measure conflict.
- **Authors' code choices:** between-study precision `sig ~ Uniform(0.01,100)`;
  population mean `mu ~ Normal(mu.par, precision=0.01)`, hence SD=10.
  `mu.par` is the unweighted average of the four historical sample means.
  Within-study precisions also use Uniform(0.01,100)
  ([JAGS model](code/multiple_optimized.R), `model`).
- **Our provisional recommendation:** keep these as reference priors for the
  authors' data scale, with sensitivity assessment for a new scale/design.
  I didnt find any prior sensitivity checks from code or paper. Note JAGS `sig` is a precision;the same name outside JAGS is also used for the sampling SD.

## Other fixed modeling and decision settings

- **Initial priors:** paper examples are binary Beta(0.1,0.1), normal flat,
  and survival Gamma(0.1,0.1), shape/rate (§2.1.1/2.2; Supplement E, p. 6).
  The [survival script](code/survival_optimized.R) instead uses hazard-prior
  shape `lambda_hat²/100` and rate `lambda_hat/100`. Record this difference
  and retain the chosen implementation's priors as fixed modeling settings.
- **Survival intervals:** three PWE intervals, with cuts 16 and 28
  (Supplement I, p. 11).
- **Decision cutoff C:** calibrate to the declared error criterion for each
  design, which the paper targets at 5% at the congruent null (§3.1, p. 56;
  Supplement A/I). We have Supplied and our own calibrated
  numerical cutoffs separated below.
- **Numerical approximations:** hold fixed after accuracy checks; simulation
  effort and sampler settings are excluded from the tuning set.

## Supplied author-code choices versus repository settings

The quantile choices below are from authors' `SimulationCode` scripts.(their code is in large incomplete in terms of reflecting the modeling procedure of what they wrote in the paper, for example, the utility-search driver described in Appendix A) The
repository [adaptations](code/SOURCE.md) retain these inputs, but several
efficacy cutoffs were recalibrated by me. The recorded repository values are not new
results from this review.

| Repository script | δ input | Logistic q0, q1 | Step q0 | Supplied author C: logistic / step | Recorded repository C: logistic / step |
|---|---|---|---|---|---|
| [binary_calibrated.R](code/binary_calibrated.R) | 0.24 | 0.90, 0.10 | 0.91 | 0.942 / 0.945 | 0.9420 / 0.9443 |
| [normal_optimized.R](code/normal_optimized.R) | 1 outcome unit | 0.95, 0.02 | 0.987 | 0.918 / 0.918 | 0.918 / 0.918 |
| [normal_covariate_optimized.R](code/normal_covariate_optimized.R) | (1, 0.2, 1.5) | 0.999, 0.001 | 0.999 | 0.912 / 0.912 | 0.9189 / 0.9189 |
| [multiple_optimized.R](code/multiple_optimized.R) | gamma=1; shift=gamma*sig | 0.995, 0.03 | 0.99 | 0.905 / 0.908 | 0.9180 / 0.9233 |
| [survival_optimized.R](code/survival_optimized.R) | HR exp(1) | 0.99, 0.05 | 0.995 | 0.922 / 0.922 | 0.9708 / 0.9708 |

With `use_calibrated_cutoff` FALSE the covariate script still calibrates, but
evaluates with the source cutoff C=0.912;
`multiple_optimized.R` also has a variance-formula switch. These reference
variants are described in [SOURCE.md](code/SOURCE.md).

## Provisional minimal tuning set

For Studio, I think we should focus first on tune **q0 only for step**, or **q0/q1 jointly for logistic**, deriving a,b for each candidate; prespecify δ clinically(not through the model), fix c=1 and C1/C2=0.99/0.01,and keep the statistic, reference priors, interval model and comparison objective declared and fixed.

## References

[Jiang, Nie & Yuan (2023)](https://doi.org/10.1111/biom.13551), Biometrics 79(1),
49–60, and Supporting Information. Section/page/equation locators above refer to
the published paper and the supplement's own page numbering. Code evidence uses
the supplied replication scripts and the versioned repository adaptations;
[provenance](code/SOURCE.md) distinguishes the latter.
