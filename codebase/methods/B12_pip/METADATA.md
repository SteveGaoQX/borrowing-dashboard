# B12 PIP — metadata (DRAFT — not yet reviewed)

**What it does.** Robustifies an informative prior with a weak component, psi * weak + (1 - psi) * informative, choosing psi
as small as possible subject to the current data not being extreme under the prior predictive (p-value >= alpha). With
no conflict psi = 0 and the informative prior is used fully; as conflict grows, psi increases until the data are no longer
surprising. The weight is computed once, before the posterior update, from the prior predictive of the current data.

**When to use.** One informative source (or several pooled first) and one parameter per mixture; a cheap, transparent
robustification whose amount is set by a calibration threshold alpha rather than a prespecified robust weight (contrast
robust MAP, A5) or a likelihood-ratio weight (SAM, A8c).

**Edge cases.** psi lives on a grid (0.02 binary, 0.01 normal in the WOW code); the Monte Carlo p-value of the WOW code is
noisy (S = 2000) and, with first-passing selection, biased towards smaller psi under conflict (smoke test); the paper is
written for regression coefficients, and the historical-posterior informative block is our adaptation; operating
characteristics depend on alpha and must be simulated. With alpha 0.05 the check is lenient at small current arms: on
the platform's binary grid (runs/9, 30 or 60 current controls against 300 historical) PIP keeps 1 - psi at 0.93-1.00
even under a shift of +-0.20, and its type I error with historical controls 0.10 worse is 0.275-0.330, close to full
pooling; it protects only against large conflicts unless alpha is calibrated. The platform engine computes the p-value exactly; before
register 1.1 (2026-11-27) its binary version counted outcomes more probable than the observed one as ties under a large
conflict and so borrowed too much, and its continuous version gave full pooling when the observed mean was extremely far
from both components (Steve's review of PR 3; runs/10). With a weak component other than Beta(1, 1), and for continuous
data, the conflict p-value need not rise monotonically with psi (runs/10); psi is the first grid value that passes. The
weak component (the plan's control vague prior) changes the borrowing with no single direction: through the conflict
check that picks psi, and at a given psi through the posterior weights (continuous: widening a weak component that is
already wider than the distance from its centre to the observed mean gives the informative component more weight, a
narrower one can do the opposite; binary: the direction depends on the data). The grid step is a numerical resolution: a coarser step does not guarantee less borrowing.

**References.** Egidi L, Pauli F, Torelli N (2022). Avoiding prior–data conflict in regression models via mixture priors. Can J Stat 50(2):491–510.
