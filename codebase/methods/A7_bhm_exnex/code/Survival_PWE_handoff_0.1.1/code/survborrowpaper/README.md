# survborrowpaper: development snapshot

Piecewise exponential historical borrowing for target control survival, based on
Roychoudhury and Neuenschwander (2020), https://arxiv.org/pdf/1908.07265.

The original 908-line source is preserved in inst/reference/original_core.R.txt.
R/00_paper_core.R has only packaging-related text encoding cleanup; JAGS models
and numerical settings are unchanged. Public wrappers and the standalone
survival envelope adapter are separate files.

Methods: MAP (exchangeable MAC joint computation), RMAP (the paper's interval
EXNEX formulation, explicitly not a global MAP/weak mixture), and STRAT.

This is a development implementation for review. It is not a certified full
Table 2 reproduction or a ready-to-plug adapter for the binary-only dashboard.
See the delivery START_HERE_中文.md and INTERFACE.md, installed examples, and
inst/schema for the standalone contract. Dependencies include system JAGS.

No non-interactive fit launches at package load. Prior and NEX settings are
explicit. Unsupported decision rules are rejected. New data require appropriate
units, prior review, and diagnostic assessment. The maintainer address and public
license must be resolved before publication.
