# A4 survival: near-pooling limit

At fixed tau 10000, five posterior means match independent 3D quadrature and the exact pooled-hazard model within six quantity-specific MCSE plus 1e-4 for the finite-tau approximation. The maximum 3D finite-tau versus 2D exact-pooling reference difference is 5.18e-5. No published example is claimed.

Reproduce using `Rscript codebase/methods/A4_commensurate/code/survival_validation/run.R` and independently verify references with `python codebase/methods/A4_commensurate/code/survival_validation/reference.py 160` from the repository root. See the parent runs README for prerequisites.
