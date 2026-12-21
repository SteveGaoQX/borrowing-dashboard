# B2 PSCL — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19; draws on methods.yaml `PSCL` and `examples/oc_demo_pscl/FINDINGS.md`)

## What it does

Augments the control arm of a current trial (or the single arm of a single-arm study) with participant-level external
controls. A logistic propensity score for "being in the current trial" is fitted on the covariates; the PS of all
current participants is cut into S strata (default 5, as in Chen et al. 2020); external patients outside the current PS
range are trimmed. A total amount of
borrowing A — the number of external patients' worth of information, fixed in advance — is split across strata in
proportion to the overlap of the current and external PS distributions in each stratum (capped at the number of
external patients there; strata with fewer than 10 external patients borrow nothing). In stratum s the external
likelihood is down-weighted by λ_s = A_s / n_ext,s and combined with the current likelihood (composite likelihood); the
stratum estimates are averaged with current-trial weights. Output: point estimate, jackknife standard error and a Wald
confidence interval for the control rate (or mean), the treatment rate and their difference.

## When to use it

- Participant-level covariates for current and external patients; measured covariate imbalance between the sources.
- A frequentist analysis is required, or a pre-specified fixed amount of borrowing is preferred to an adaptive one.
- As the frequentist companion of B1 (psrwe stratified power prior): same PS stage, different inference.

## Assumptions, edge cases and failure modes

- **No unmeasured confounding of trial membership; outcome definitions aligned.** A drift that no covariate explains
  passes straight through. In the platform's OC study (1000 reps; n_t = 100, n_c = 50, 300 external) an external control
  drift of −0.6 on the logit scale that no covariate explains (about −0.12 on the rate) raised one-sided type I error from 0.025 to 0.096 / 0.151 / 0.252 at
  A = 25 / 50 / 100 (the full-pooling level at A = 100); with the drift in the other direction the test became
  conservative (power 0.49 → 0.20). PS adjustment can even worsen the bias slightly when the covariate shift partly
  offsets the drift (FINDINGS.md finding 3).
- **A does not react to prior-data conflict.** Run A as a sensitivity grid, or pair PSCL with a conflict-aware method
  (B4 PS-SAM).
- **PS overlap.** With poor overlap (about 55% of external patients trimmed in the OC study) PSCL degrades gracefully
  into little borrowing: the realised A falls short of the requested A because a stratum's share is capped and not
  redistributed. Report requested and realised A.
- **Trimming** is one-sided by design: external patients outside the current PS range are dropped.
- **Overlap from controls only.** The overlap r_s that splits A is computed from current and external controls in each
  stratum; psrwe fixes this for an RCT (the paper uses all current participants), and no argument changes it.
- **Small strata.** At A = 0 the stratified Wald test is anti-conservative (type I about 0.033–0.043 against 0.025 with
  about 10 current controls per stratum); SE / empirical SD = 0.92. With borrowing the jackknife SE is close to calibrated
  (SE / SD 0.95–1.02). A stratum with a control rate of 0 or 1 and no borrowing has a binomial SE of 0.
- **The interval is a frequentist confidence interval, not a credible interval;** there are no posterior or decision
  probabilities. The SE ignores PS-estimation uncertainty (PS model, strata and A_s held fixed in the jackknife).
- **Different weights per quantity.** The control rate is weighted by current-control counts, the treatment rate by
  current-treatment counts and the risk difference by all current counts, so RD need not equal p_t − p_c exactly (the
  adapter warns when they differ).
- **Other designs** (runs/7, 2026-11-27): with 25 current controls or 10 strata (5 controls per stratum) the A = 0
  Wald test is anti-conservative (type I 0.051–0.058), and some replicates have a stratum without a treated patient
  (no estimate); 3 strata leave a small residual bias under imbalance. Leaving confounders out of the PS model leaves
  their bias (+0.013 on the control rate); a nonlinear true PS fitted with main effects did no harm.
- **Only `distance` allocation is offered.** psrwe's `inverse_distance` gives strata with overlap 0 a share, and with a
  single external control there the jackknife SE is undefined (35–37 % of replicates under poor overlap, runs/7).
- **SE methods** (runs/6): psrwe's sjk, cjk and sbs are correct; cjk is the only one that carries the PS-estimation
  uncertainty (effect SE 12–45 % larger than jk); cbs is correct but turns the treatment and effect SEs into NA when a
  resample's refit has a stratum without treated patients.

## References

- Wang C, Lu N, Chen WC, Li H, Tiwari R, Xu Y, Yue LQ (2020). PS-integrated composite likelihood, single-arm. J Biopharm Stat 30(3):495–507.
- Chen WC, Wang C, Li H, Lu N, Tiwari R, Xu Y, Yue LQ (2020). PS-integrated composite likelihood, RCT control augmentation. J Biopharm Stat 30(3):508–520.
- Wang C, Li H, Chen WC, et al. (2019). PS-integrated power prior (shared PS stage). J Biopharm Stat 29(5):731–748.
- Rosenbaum PR, Rubin DB (1983). The central role of the propensity score in observational studies. Biometrika 70:41–55.
