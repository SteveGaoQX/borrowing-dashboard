# B9 — Tan two-step: hyperparameters

DRAFT — not yet reviewed

Chosen implementation: `tan_exp_twostep(d, c_adj, alpha, tau)` in `code/run_M6_TAN.R`. Second candidate:
`TAN_method(data, c_adj_TAN, rmst_tau, power_eta)` in `code/TAN_method.R`.

| hyperparameter | meaning | default in code | how to choose | when to change |
|---|---|---|---|---|
| `c_adj` (`c_adj_TAN`) | decay constant in w = exp(−c·\|β̂_ext\|). Larger c → weight falls faster → less borrowing, lower type I error inflation, lower power when there is no bias | 10 (MDS-1 pin; `C_ADJ_TAN`); no default in `TAN_method` | Pre-specify by simulation of the planned design: grid over c, pick the value meeting the type I error ceiling over a plausible range of residual bias and the power target at no bias (paper §2.2.1, Fig. 3). The paper's design gives c = 8.25 (Web Appendix C). | Whenever sample sizes, event counts, accrual or the plausible bias range change. Never tune on the analysed data. |
| `alpha` (`1 − power_eta`) | one-sided significance level of the step-2 Wald test; reject if z = β̂_h / se_h < qnorm(alpha) | 0.025 (MDS-1 pin = paper Table 3); `TAN_method` takes `power_eta`, the RWD_survival Rockfish script passes 0.95 (i.e. α = 0.05) | Protocol's α | Only to match a protocol. Check which convention a caller uses (`power_eta = 0.975` ↔ α = 0.025). |
| model family (steps 1 and 2) | exponential (closed form) in candidate 1, Cox in candidate 2; paper: same family in both steps | exponential | Exponential reproduces the paper's simulations; Cox is more robust to non-constant hazards | Use Cox (or Weibull, not implemented) if the baseline hazard is clearly non-constant; then also re-calibrate c |
| `tau` (`rmst_tau`) | horizon for the secondary RMST difference output (closed form under exponential; `survfit` under Cox) | 24 (MDS-1 pin) | Clinical horizon within follow-up | Must not exceed minimum follow-up if extrapolation is to be avoided |
| SE type | model-based sqrt(1/D1w + 1/D0w) (candidate 1); `vcov(coxph)` in candidate 2, which is robust/sandwich when weights are non-integer | model-based | Paper does not correct for the estimated w | Only if a study-specific bootstrap is pre-specified; the MDS-1 adapter forbids it for grading |
| continuity correction | added events/exposure to avoid log(0) | none | none | Do not add the eps = 0.5 used by the RDB_006 harness; with zero events report "undefined" |
| weight granularity | one common w for all external patients (pooled across external studies) | common | as in the paper | Per-study weights are not part of the method |

## Settings used in `smoke_test.R` (2026-10-19)

- Data: seed 20261019; 150 treated, 75 concurrent controls, 150 external controls; rate 0.05/month ×
  exp(0.3·X1 − 0.4·X2 + 0.2·X3 + log(0.70)·Z + log(1.10)·E); external X1 mean 0.3; follow-up ~ U(24, 48).
- Candidate 1: `c_adj = 10`, `alpha = 0.025`, `tau = 24`; arm sizes asserted by the function (`N_TRT`, `N_CTL`, `N_EXT`).
- Candidate 2: `c_adj_TAN = 10`, `rmst_tau = 24`, `power_eta = 0.975`.
- Result: β̂_ext = −0.047, w = 0.626, β̂_h = −0.517 (se 0.135); no-borrowing −0.542, full pooling −0.512;
  Cox variant β̂_h = −0.498 (w = 0.660).
