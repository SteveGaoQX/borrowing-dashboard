# B1 PS-integrated power prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

Borrows external (real-world or historical trial) control patients into the control arm of a current trial, after
adjusting for measured differences in baseline covariates through a propensity score (PS) for being in the current
trial. Two published constructions, implemented by two packages, are different methods:

1. **Stratified PS power prior (psrwe; Wang et al. 2019 single-arm, Lu et al. 2022 RCT control augmentation).**
   Fit a logistic PS model, cut the current-trial PS into S strata (default 5), drop external patients whose PS is outside
   the current range, and choose a total amount of borrowing A (number of external patients' worth of information).
   A is split across strata in proportion to the overlap of the current and external PS distributions in that stratum;
   stratum s uses a power prior with a_s = A·r_s / n_ext,s (capped at 1). Within each stratum the posterior is a
   standard power-prior posterior (conjugate Beta for binary with a fixed a_s); strata are combined with weights equal to
   the current-trial stratum sizes. A "random" variant puts a Dirichlet prior on the split of A.
2. **IPW power prior with robust mixture (beastt; Psioda et al. 2025).** Each external control gets an ATT
   weight e(x)/(1 − e(x)) so that the weighted external sample resembles the current controls; the weighted likelihood
   (times an initial vague prior) is the power prior; it is mixed 50/50 with a vague component; the posterior mixture
   weight then adapts to agreement between the current control data and the prior (dynamic borrowing). Binary (Beta),
   continuous (normal) and time-to-event (Weibull, approximated by a bivariate normal on log-shape and intercept).

## When to use it

- Participant-level covariates are available for current and external patients, and the external population differs
  from the current trial in *measured* baseline characteristics.
- Control-arm augmentation of an RCT (or a single-arm study with an external comparator).
- psrwe route when a pre-specified, fixed amount of borrowing is wanted (the method papers come from FDA CDRH
  statisticians); beastt route when the borrowing should shrink automatically if the outcomes disagree.

## Assumptions, edge cases and failure modes

- **No unmeasured confounding of trial membership.** The PS only balances the covariates in the model. An outcome
  difference that the covariates do not explain (calendar time, standard of care, endpoint ascertainment) passes straight
  into the prior. The PSCL operating-characteristic study (`examples/oc_demo_pscl/FINDINGS.md`, B2, same PS and budget
  machinery as the psrwe route) shows type I error rising to 0.25 at A = 100 under such a drift; the fixed psrwe power
  prior has no conflict check either, so expect the same behaviour (not yet simulated for B1). beastt's robust mixture
  limits but does not remove the damage.
- **PS overlap.** psrwe trims external patients outside the current PS range and borrows nothing in strata with fewer
  than 10 external patients; with poor overlap the realised borrowing falls below A (it is capped, not redistributed).
  beastt does not trim by default: extreme PS give extreme odds weights, so the IPW power prior can be dominated by a few
  patients — use `trim_ps()` / `rescale_ps()` and inspect `prop_scr_hist` / `prop_scr_love`.
- **Prior size in beastt is the raw sum of the ATT weights.** It is not normalised to n_ext or to an effective sample
  size; in the smoke test the 300 external controls carried a prior weight of 48.9 (binary) — fine here, but with large
  external data and good overlap the prior can outweigh the current controls. `rescale_ps(n = …)` fixes the total.
- **Fixed a_s does not react to conflict** (psrwe `prior_type = "fixed"`); run A as a sensitivity grid.
- **Strata vs weights.** Stratification leaves residual imbalance within strata (especially with 5 strata and small
  current arms); IPW removes more imbalance but has higher variance. The two routes will not agree on the same data.
- **PS-estimation uncertainty** is ignored by both routes (PS treated as known).
- **Treatment arm.** Both routes borrow for the control arm only; the treatment arm gets a vague prior.
- **psrwe 3.2-2 RNG side effect.** `psrwe_powerp(seed =)` reseeds the global RNG and does not restore it.
- **Continuous psrwe model** uses the external stratum SD as known in the prior; a stratum with a_s = 0 while A > 0
  gets prior SD 0 in `powerps.stan` and psrwe_powerp stops with an error (runs/1). This happens whenever a stratum has
  fewer than `min_n0` external patients.
- **Interval coverage of the stratified psrwe route.** The 95 % intervals can be too narrow even when the bias is small:
  coverage 0.67–0.88 in Scenario II of Wang et al. (2019), in the paper and in runs/4.
- **beastt 0.0.3 does not check its input:** a binary response coded 1/2, an event indicator that is not 0/1 or a
  negative external SD gives a prior without an error (runs/3); the vendored snapshot has the checks.

## Output

psrwe: posterior mean and SD of the control rate / mean per stratum and overall, treatment and effect (RCT), and the
`Borrow` table (per-stratum n, overlap r_s, proportion, N_Borrow, a_s). beastt: `distributional` prior/posterior objects
(Beta mixtures) for binary/normal, a stanfit with draws of S(t) for Weibull.

## References

- Wang C, Li H, Chen WC, Lu N, Tiwari R, Xu Y, Yue LQ (2019). PS-integrated power prior, single-arm. J Biopharm Stat 29(5):731–748.
- Lu N, Wang C, Chen WC, et al. (2022). PS-integrated power prior, RCT control augmentation, multiple external sources. J Biopharm Stat 32(1):158–169.
- Psioda MA, et al. (2025). Method paper behind beastt (IPW power prior + robust mixture). J Biopharm Stat, doi:10.1080/10543406.2025.2489285 (not read; cited from `beastt/vignettes/tte.Rmd:27`).
- Wang J, Tiwari R (2025) Pharm Stat 24(2):e2474; Wang J, Zhang H, Tiwari R (2024) Stat Biopharm Res 16(2):182–191 (IPW / EB variants).
- Polak TB et al. (2023). PS-weighted power priors in expanded access. arXiv:2306.01557.
- Ibrahim JG, Chen MH (2000). Power prior distributions for regression models. Stat Sci 15:46–60.
