# A10 LEAP — proposed validated reproducible runs (task 4)

None exists yet; all need Rockfish (hdbayes / CmdStan).

1. **TODO (Rockfish):** degenerate limits inside hdbayes. γ fixed at 1 (bounds [1, 1] or [0.999, 1]) vs
   `glm.pp(a0 = 1)` on the same data (full pooling of the exchangeable class); γ ≤ 0.001 vs `glm.post` (no
   borrowing). Data: the smoke-test simulation, seed 20261019. Reference: second model in the same package (closed
   relationship). Tolerance: coefficient posterior means within 3 × MCSE.
2. **TODO (Rockfish):** recovery simulation — the smoke-test DGP over 200 replicates (seeds 20261019 + r); reference:
   the true exchangeable fraction 0.7 and true treatment coefficient 0.5. Acceptance: 95% interval coverage of γ and
   of the treatment coefficient within Monte Carlo error of 0.95.
3. **TODO (Rockfish):** identifiability constraint demonstration — intercept-only Bernoulli (smoke count data) with
   prob.conc = (1,1) and (5,1): the posterior of γ should track its prior. Reference: the prior (Beta(1,1) / Beta(5,1)).
   This documents the platform constraint rather than validating a number.
4. **TODO (Rockfish):** reproduce the LEAP paper's data application or simulation table (Alt et al. 2024; check which
   data — the hdbayes example uses ACTG019 / ACTG036 subsets, shipped with hdbayes as `actg019`, `actg036`).
   Tolerance: Monte Carlo error of the paper's numbers.
5. **TODO (Rockfish):** survival — `pwe.leap` vs the Alt et al. 2025 supplementary code, if obtainable and runnable.
