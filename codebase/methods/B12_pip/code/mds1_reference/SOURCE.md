# MDS-1 reference answers for PIP (M4)

`M4_PIP.csv` is copied unchanged from `stat_ai/master_dataset/reference/answers/M4_PIP.csv` (2026-10-20). It is the
output of `stat_ai/master_dataset/reference/run_M4_PIP.R`: the exact PIP rule (Egidi, Pauli & Torelli 2022, Eq. 3 and 6)
by enumeration of the beta-binomial mixture predictive, alpha = 0.05, psi grid step 0.02, informative component
Beta(1 + r_h, 1 + n_h - r_h), vague component Beta(1, 1); spec `stat_ai/master_dataset/adapters/M4_PIP.md`.
25 replicates x 3 settings (null / alt / congruent; null and alt share the control data).
