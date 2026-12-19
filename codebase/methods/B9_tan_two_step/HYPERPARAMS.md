# B9 — Tan two-step: hyperparameters

DRAFT — not yet reviewed

Chosen implementation: `TAN_method(data, c_adj_TAN, rmst_tau, power_eta)` in `code/TAN_method.R` (Cox in both steps).
The exponential version `tan_exp_twostep()` (`run_M6_TAN.R`) was removed on 2026-12-18 (Steve: Cox only).

| hyperparameter | meaning | default in code | how to choose | when to change |
|---|---|---|---|---|
| `c_adj` (`c_adj_TAN`) | decay constant in w = exp(−c·\|β̂_ext\|). Larger c → weight falls faster → less borrowing, lower type I error inflation, lower power when there is no bias | no default in `TAN_method` (the removed MDS-1 script pinned 10) | Pre-specify by simulation of the planned design: grid over c, pick the value meeting the type I error ceiling over a plausible range of residual bias and the power target at no bias (paper §2.2.1, Fig. 3). The paper's design gives c = 8.25 (Web Appendix C). | Whenever sample sizes, event counts, accrual or the plausible bias range change. Never tune on the analysed data. |
| `alpha` (`1 − power_eta`) | one-sided significance level of the step-2 Wald test; reject if z = β̂_h / se_h < qnorm(alpha) | 0.025 in the smoke test (paper Table 3); `TAN_method` takes `power_eta`, the RWD_survival Rockfish script passes 0.95 (i.e. α = 0.05) | Protocol's α | Only to match a protocol. Check which convention a caller uses (`power_eta = 0.975` ↔ α = 0.025). |
| model family (steps 1 and 2) | Cox in both steps; paper: same family in both steps | Cox | Steve 2026-12-18: Cox only (no constant-hazard assumption) | — |
| `tau` (`rmst_tau`) | horizon for the secondary RMST difference output (`survfit` on the weighted Cox fit) | 24 in the smoke test | Clinical horizon within follow-up | Must not exceed minimum follow-up if extrapolation is to be avoided |
| SE type | `vcov(coxph)`, which is robust/sandwich when weights are non-integer | robust (as in `TAN_method.R`) | Paper does not say which SE to use and does not correct for the estimated w | Only if a study-specific bootstrap is pre-specified |
| zero events in step 1 | either control group (concurrent or external) has no event, so β̂_ext is undefined | `TAN_method()` does not check (coxph gives a diverging coefficient) | Check before calling `TAN_method()` and report "undefined_step1" (done in the smoke test) | No continuity correction |
| weight granularity | one common w for all external patients (pooled across external studies) | common | as in the paper | Per-study weights are not part of the method |

## Settings used in `smoke_test.R` (2026-12-18)

- Data: seed 20261019; 150 treated, 75 concurrent controls, 150 external controls; rate 0.05/month ×
  exp(0.3·X1 − 0.4·X2 + 0.2·X3 + log(0.70)·Z + log(1.10)·E); external X1 mean 0.3; follow-up ~ U(24, 48).
- `TAN_method()`: `c_adj_TAN = 10`, `rmst_tau = 24`, `power_eta = 0.975`.
- Result: |β̂_ext| = 0.042, w = 0.660, β̂_h = −0.498 (robust se 0.129; model-based se 0.135).
