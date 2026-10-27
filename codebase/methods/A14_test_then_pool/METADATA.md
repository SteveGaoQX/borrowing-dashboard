# A14 Test-then-pool — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

Two steps. (1) Test whether the current control arm and the (pooled) historical controls share the same response rate,
H0: p_c = p_h vs H1: p_c ≠ p_h, at size α_test. (2) If H0 is not rejected, analyse the trial as if the historical controls
were concurrent controls (pooled control arm); if it is rejected, analyse the current trial alone. Viele et al. (2014)
describe it as "a basic form of dynamic borrowing": the amount borrowed (all or nothing) depends on the current data.
The platform engine reports maximum-likelihood rates with Wilson intervals, the risk difference with Newcombe's
hybrid-score interval, and decision rules as one-sided Wald z-tests — frequentist quantities throughout, never posterior
probabilities.

## When to use it

- As the frequentist baseline against which the Bayesian dynamic-borrowing methods are judged (pooling and separate
  analysis are its two limits: α_test = 0 always pools, α_test = 1 never pools).
- When a sponsor or regulator wants a rule that can be explained without priors.
- Binary and continuous endpoints (both implemented; continuous = the equality test on the mean as a z-test with the arm
  sds known, 2026-10-27); Li, Liu & Snavely 2020 (unread) is cited for an equivalence-test version, not implemented.

## Behaviour under prior-data conflict and type I error

- **Discontinuity ("cliffs").** Borrowing jumps from all to nothing at the rejection boundary; Viele et al. report that with
  65/100 historical and n_c = 200, size 0.10 ignores the history entirely at 108 current responses and pools it in full at 109. In the smoke test the same data pool
  at α_test = 0.05 and do not pool at 0.10.
- **Three regions** (Viele §2.2–2.3): near the historical rate there is a "sweet spot" of lower MSE, higher power and lower
  type I error; moderately away from it, the test often fails to reject and pooling biases the control estimate, inflating
  type I error (or losing power, depending on direction); far away, the test rejects and the analysis reverts to separate.
  Maximal type I inflation in Viele's example occurs for true control rates around 0.75 vs historical 0.65.
- **Low power of the equality test** with small current control arms means pooling under real conflict is common — the
  method's main weakness; type I error is bounded only by the size of the region where the test fails to reject.
- Operating characteristics are discontinuous in the true and observed historical rate and must be computed by exact
  enumeration or simulation.

## Edge cases and failure modes

- Choice of equality test matters near the boundary: chi-square without continuity correction (engine default), Fisher
  exact, or Yates-corrected chi-square give different pooling regions (smoke test: 111–148 vs 109–149 for Viele's example).
- Both rates 0 or 1: the test is undefined; the engine sets p = 1 (pool).
- Several historical studies are pooled before testing (assumes they are exchangeable with each other).
- The final test after pooling ignores that a data-dependent selection occurred (no adjustment for the pre-test), so its
  nominal level is not its actual level.
- Intervals are confidence intervals; they cannot be combined with posterior-based decision rules of other methods.

## References

- Viele K, Berry S, Neuenschwander B, et al. (2014). Use of historical control data for assessing treatment effects in
  clinical trials. *Pharm Stat* 13(1):41–54.
- Li W, Liu F, Snavely D (2020). Revisit of test-then-pool methods and some practical considerations. *Pharm Stat*
  19(5):498–517 (not read; paywalled).
- Newcombe RG (1998). Interval estimation for the difference between independent proportions: comparison of eleven methods.
  *Stat Med* 17:873–890 (method 10).
- Wilson EB (1927). Probable inference, the law of succession, and statistical inference. *JASA* 22:209–212.
