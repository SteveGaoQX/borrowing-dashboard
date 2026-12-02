# B12 PIP — hyperparameters

Sources: Egidi, Pauli & Torelli (2022), Can J Stat 50(2):491–510; the authors' supplement (`code/authors_supplement/`);
runs/6, runs/11, runs/12 (the last two in PR 3).

## α (alpha): (b), with some (a)

- Paper: the level in Eq. (6), ψ = smallest value with P(t0) ≥ α. "α acts as a tuning parameter" (p. 494); no
  calibration rule.
- Not fixed: 0.25 in Sec. 3.8 (pp. 498–499; `priorconflictcheck.R` line 28), 0.05 in Sec. 4 (p. 499; `4.1 ...R` line
  157, `4.3 ...R` line 116), but 0.001 in the bioassay code (`4.2 ...R` lines 76, 86, 96). The authors' functions also
  take the ψ with the smallest P above the threshold, not the smallest ψ (`separation_function.R` line 52; runs/6).
- Effect: large. At 0.05 a drift of −0.10 is detected in only 24 % / 38 % of trials (30 / 60 current controls), so the
  worst type I error is 0.277 / 0.315; 0.135 / 0.132 at 0.5 and 0.101 / 0.092 at 0.7, power 0.610 / 0.835 → 0.487 /
  0.705 (runs/11). It also lowers borrowing with no conflict (informative weight 0.80 at α 0.5).
- Range: {0.05, 0.1, 0.2, 0.3, 0.5, 0.7}.

## Weak component (binary Beta, continuous normal): (b)

- Paper: q must not itself conflict with the data; Gelman et al. (2008)'s weakly informative priors, N(0, 10²)
  intercept and N(0, 2.5²) slopes, in every example (pp. 494–495, 501–502, 506). Never varied. No two-arm rate version;
  Beta(1, 1) and N(0, (100σ)²) are WOW's and the platform's.
- Effect: binary small, three weak components give 0.274–0.277 at α 0.05, since the peak is set by detection
  (runs/11). Continuous large: N(0, 1000²) is so flat that PIP almost fully pools (worst type I 0.71 at α 0.05);
  N(historical mean, σ²) gives 0.148 / 0.149 at α 0.5 (runs/12). With α tuned the weak components lie on one trade-off
  curve.

## psi_step: (c)

The paper defines ψ as an infimum and gives no grid (p. 494); the authors' code uses 0.01 (`priorconflictcheck.R`
line 21) and 0.1 (`separation_function.R` line 8). Exact p-values instead of the paper's simulated ones are (c) too.

**Conclusion:** tune α only; fix binary Beta(1, 1), continuous N(historical mean, σ²), psi_step 0.01.
