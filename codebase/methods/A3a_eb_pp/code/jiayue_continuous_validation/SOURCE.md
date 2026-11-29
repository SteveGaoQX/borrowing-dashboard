# Source provenance

Repository baseline inspected: SteveGaoQX/borrowing-dashboard main commit b7704f73da512150c4fca6c2ba7fc30d566065b6.

- Required check: codebase/methods/A3a_eb_pp/runs/README.md, item 5 (known SE, closed-form reference, tolerance 1e-4).
- Existing example inputs: codebase/methods/A3b_ppp_pp/smoke_test.R, check 2.
- Author function: codebase/packages/StudyPrior/StudyPrior/R/normal.PP.EB.R, Git blob 74aba8a70c84351a0311e0e6088a75cf32720372.
- Installed package: StudyPrior 0.0.16, obtained from the author's repository https://github.com/igrave/StudyPrior . The downloaded function's Git blob matches the pinned project snapshot exactly. Full source/archive retained locally, excluded from this submission.
- Original method: Gravestock & Held (2017), https://doi.org/10.1002/pst.1814 .
- Independently derived normal predictive variance optimum; corroborating explicit formula: BORROWING USING HISTORICAL-BIAS POWER PRIOR WITH EMPIRICAL BAYES, Appendix A, https://pmc.ncbi.nlm.nih.gov/articles/PMC12145460/ . That article explicitly attributes the flat-prior EB estimate to Gravestock & Held (2017). Full article HTML was retrieved and inspected locally; it is not copied into the evidence.

All new validation code is confined to the scoped known-SE continuous discount check. Submission branch: jiayue/A3a-continuous-validation. The platform registry and existing binary evidence are unchanged.
