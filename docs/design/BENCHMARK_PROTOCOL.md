# Fair-start benchmark for external-control borrowing: protocol (draft v0.1, 2026-10-31)

Status: design draft for Steve and Prof. Xu, not yet decided. Target: ICML 2027 (abstract late January 2027; fallback
NeurIPS 2027 Datasets & Benchmarks). The course project is this work, so the December course report is the paper's
first draft. Chinese discussion version: `docs/design/BENCHMARK_PROTOCOL_discussion_zh.md`. Review record in section 11.

## 0. The question

Methods that borrow external (historical, real-world) control data are compared in the literature mostly at their
package defaults or at hand-picked hyperparameters, and their gains in power are reported against a trial that borrows
nothing. Such comparisons are not on one footing: the hyperparameter sets how much is borrowed, and how much is borrowed
decides both the gain under agreement and the type I error under conflict. This benchmark compares methods after each
has been calibrated under the same declared protocol (a *fair start*), certifies the calibration on independent
replicates, and studies how the ranking changes when the protocol changes.

## 1. Contribution, after the first design review

The first draft framed the paper around an impossibility claim ("under a uniform type I error cap no method can gain
power"). The review (section 11, round 1) showed that this overstates Kopp-Schneider, Calderazzo and Wiesenfarth (2020),
whose result compares against a most powerful test under their restrictions and does not cover restricted exchangeability
models or covariate-adjusted analyses; and that explicitly budgeting the inflation is already the subject of Calderazzo
et al. (preprint, arXiv 2508.16348, to be read in full). The contribution is therefore not a theorem and not "fairness is
a protocol choice"; it is the benchmark itself:

1. **A declared protocol family with certified calibration.** Each method's borrowing hyperparameter is chosen under a
   protocol (error budget, drift window, history experiment), the chosen setting is frozen, and its type I error is then
   certified on independent replicates over a prespecified verification grid with simultaneous bounds. Reported gains
   are measured on data that played no part in the choice, against a trial-only rule calibrated to the same error
   budget (R2 at that budget); the usual no-borrowing rule is shown as a labelled orientation point.
2. **Transfer.** A setting chosen on one realized history is evaluated on other realized histories of the same design,
   and retuning on the new history is compared with carrying the frozen setting over. This separates "the method" from
   "the method as tuned to one history".
3. **Reproducible ranking changes.** The same runs are read under several protocols (cap, window, history experiment,
   power target) and the ranking's changes and their uncertainty are reported, with paired differences and equivalence
   bands rather than bare ranks.
4. **Covariates: a factorial ablation, not a bridge.** On identical participant-level datasets, covariate adjustment
   (none / working PS or regression / oracle) is crossed with borrowing (zero / calibrated), with adjusted trial-only
   and adjusted full-borrowing anchors, so that the effect of adjustment and of borrowing appear as an interaction
   table instead of an additive split. The scenarios include measured shift, poor overlap, additive unmeasured drift,
   a hidden covariate (defined through a population quantity, section 7.3) and a misspecified propensity model.

**Central, preregistered question** (round 2, finding 11 and addition 1): *do the power gains that borrowing methods
show over the usual no-borrowing analysis survive (i) a trial-only reference that spends the same error budget and
(ii) certification of the calibrated setting on independent data?* With a practically meaningful threshold fixed in
advance (a gain of at least 0.05 in power at drift 0, the same order as one additional patient in ten), stated per track
and endpoint, and an experiment that can answer "no". Steve (2026-10-31): strict control is not the aim and a budget
up to 8% is reasonable; what matters is whether the trade-off is visible. So the question is read as a *curve*: the gain
over the same-budget trial-only reference at budgets 0.025, 0.05 and 0.08, and the headline is where, if anywhere, that
curve is clearly above the threshold. Inference for that reading is fixed in advance (Codex review of 66deab1, finding
2): the confirmatory family is {0.025, 0.05, 0.08} x the methods of a track, per endpoint and scenario family; paired
gains over the same-budget R2 get simultaneous one-sided 95% lower bounds over that family (Bonferroni over its size).
Two claims, each only where its bound allows (Codex review of 42596da, finding 2): a *positive gain* at a budget where
the simultaneous lower bound is above zero, and a *gain of at least 0.05* only where the simultaneous lower bound itself
is above 0.05; an estimate above 0.05 with a lower bound between 0 and 0.05 is reported as a positive gain of uncertain
size. Anything outside the family (other windows, histories, sample sizes) is descriptive. Round 1 and the
existing results suggest the answer differs by
track (summary-level gains of 0.007-0.08 against R1 at the 5% cap; covariate methods +0.10 to +0.12 before
certification); establishing this cleanly is the paper's reusable finding. The experiments that answer it are protected
from the cut list (section 10).

**Competitors that are not optional** (round 2, findings 4 and 11): the inflation-budgeting procedure of Calderazzo et
al. (the closest predecessor) enters Track S as a method, not only the bibliography; one semiparametric borrowing
estimator (the doubly robust, locally efficient estimator of Li et al., Biometrics, doi 10.1111/biom.13583) enters
Track P. Both need implementation and validation; feasibility is decided by 11/8 after reading the papers, and if either
cannot be validated in time the paper says so as a limitation rather than silently dropping it.

Positioning for an ML audience: the external-control special case of combining a randomized trial with observational
data under distribution shift. Related work the paper must engage (references to be verified before writing): Viele
et al. 2014 (default-setting comparison); Kopp-Schneider et al. 2020 (assumptions stated precisely); Calderazzo et al.
(principled inflation; closest predecessor); Fu et al. 2023, Pharmaceutical Statistics (covariate handling crossed with
borrowing); Li et al., Biometrics (doi 10.1111/biom.13583); Gao et al. 2025, Biometrika (data-adaptive borrowing);
psborrow2 (Roche) and its papers; the ACIC causal-inference challenges as the model for "synthetic data with known
truth, many methods, one protocol"; FDA guidance on external controls. A review preprint on causal methods for external
controls (Zhu et al. 2026, arXiv 2605.03282) was named by the reviewer and is to be checked.

## 2. Estimand, decision rule, references

- Estimand: the treatment effect in the current trial's population (risk difference; mean difference). With covariates,
  the marginal effect over the current trial's covariate distribution; the generator's stored truth already is this.
- Decision: one-sided; Bayesian methods reject when P(effect > 0 | data) > 0.975; frequentist methods (PSCL,
  test-then-pool, the adjusted regression anchors) use the same one-sided rule in Wald form. Under the primary protocol
  the rule is fixed and only each method's borrowing hyperparameter moves (Steve, 2026-10-27).
- References spend the same budget as the methods they are compared with (round 1, finding 2; Steve, 2026-10-31:
  "either both 2.5% or both 5%"):
  - **R1**, no borrowing at the 0.975 rule: type I error about 0.025 under the null, so a cap of 0.05 would hand the
    borrowing methods an error allowance R1 does not use. R1 is therefore not a gain baseline. It is one candidate in
    R2's threshold ladder, and it is **not** automatically R2 at 0.025: screening requires an observed maximum of at most
    cap - s and certification an upper bound of at most the cap, which a rule whose true error is about 0.025 cannot
    reliably pass at cap 0.025, and binary discreteness moves it further (Codex review of 66deab1, finding 1). R2 at 0.025
    is whatever the selection returns; R1 is drawn on the figures as a labelled, uncalibrated orientation point.
  - **R2**, a calibrated trial-only reference, one per budget level: the most powerful member of a prespecified
    trial-only family (the no-borrowing analysis with its posterior-probability threshold on a declared ladder) that
    qualifies on the screening replicates; it is frozen once and then certified, exactly like the borrowing methods, and
    a frozen R2 that fails certification is reported as uncertified, never replaced by the next member, unused budget
    allowed (binary outcomes are discrete, so the cap is rarely
    met exactly; a small-sample anti-conservative member may need a higher threshold). In Track P the family is the
    covariate-adjusted trial-only analysis. Reported as "gain over the calibrated reference R2", never as "gain
    attributable to borrowing" (round 2, finding 3): beating one trial-only family does not identify a borrowing effect;
    attribution comes only from the matched, analysis-specific comparisons of section 3.
  - The main figures are a small number of scenario-specific power versus largest-type-I-error frontiers (by endpoint
    and scenario family), with R2 drawn at each budget level and R1 as a labelled orientation point, estimated error and
    its certification bound drawn distinctly. The
    frontier shows the *frozen* settings chosen on the calibration seeds; an upper envelope over all evaluated settings
    would be a second selection on the evaluation data and is not drawn (round 2, finding 9).
- Secondary protocol: calibrate the threshold instead of the hyperparameter (a legitimate comparison of test procedures,
  not a loophole) and see whether the ranking changes.

## 3. Two tracks and a factorial ablation

- **Track S** (summary-level historical data): power prior (a0), normalized power prior (a0 ~ Beta(1, b)), robust MAP
  (robust weight), SAM (margin delta x prior odds), commensurate prior (tau prior scale T), discount prior (Weibull
  scale), test-then-pool (alpha): seven ladders; NO_BORROW (R1, R2) and FULL_POOL as anchors. Continuous: all exist
  (`scripts/make_oc_grid_continuous.py --calibration`). Binary: to be built (binary SAM has no prior-odds parameter yet).
- **Track P** (participant-level external controls with covariates): PSCL (total borrow A), PS_SAM (delta x prior odds
  x trim x vague component), the PS-weighted power prior of psborrow2 if it can be wired in time; anchors: trial-only
  adjusted (regression / g-computation on the current trial), full borrowing adjusted, and the oracle adjustment that
  uses the true slopes (diagnostic). Covariate methods are compared only with each other (Steve, 2026-10-27).
- **Ablation inside Track P** (round 1, finding 6 and Q3; round 2, finding 6), in two layers kept apart:
  - *Attribution layer*: one modular estimator in which the components are toggled while everything else is held
    fixed (target weights, interval construction, tuning policy): outcome adjustment on / off, PS weighting on / off,
    external outcomes used / not used. Note that PSCL at A = 0 still uses the external covariates to build the strata:
    "no external outcomes" and "no external information" are different cells and both are labelled. Whole-procedure
    uncertainty (the PS, the strata and the borrowing amount are re-estimated in every replicate) needs implementation
    and validation; the current PSCL engine holds them fixed in its variance.
  - *Policy layer*: the whole procedures (PSCL, PS_SAM, the anchors, the semiparametric competitor), each recalibrated
    under the protocol; differences here are differences between procedures and are not attributed to components.
  - The two-stage "PS-standardize the external summary, then a Track-S method" is kept only as a descriptive extra,
    because the standardized summary is not an independent sufficient statistic and treating it as one understates its
    uncertainty. Oracle PS and oracle outcome adjustment are defined separately; neither sees a hidden covariate unless
    labelled as an extra diagnostic.
- The 2-D taxonomy (borrowing mechanism x covariate handling) is shown as a table of what exists; empty cells are not
  used as evidence.
- Ladders define procedures, not only settings (round 1, finding 8): PSCL at A = 0 is a stratified Wald analysis, not
  NO_BORROW; continuous PS_SAM's unit-information vague component is centred on the raw historical mean and so still
  uses the history when the mixture weight vanishes. Each method therefore gets its own analysis-specific zero-borrowing
  limit at the end of its ladder, package defaults and expanded ladders are reported separately, and the search budget
  (number of settings, refinement rule) is prespecified per method.

## 4. The protocol family

Primary protocol **P0** (Steve's criterion): history fixed; the largest type I error over drifts within +-0.5 SD of the
current-control outcome (steps of SD/8) is at most 0.05; among the qualifying settings, the highest power at drift 0.
Axes, varied one at a time from P0 and, for window x sample size x external size, crossed (round 1, Q8):
- error budget (cap): 0.025, 0.05 (primary: all existing runs use it), 0.08; 0.10 only as an uncertified stress level.
  Selection at every level reuses the same stored screening results, so *selection* costs no extra fits, under three
  conditions (Codex review of 66deab1, finding 4): one ladder per method frozen before screening that covers the
  method's declared parameter domain, with any thinning or refinement judged against all three caps, never the 5%
  choice alone; at each cap the outcome "no qualifying setting" and the outcome "every setting qualifies / domain
  boundary reached" are reported as such, never repaired by artificial crossing points or by moving the fixed decision
  threshold (Codex review of 42596da, finding 4); and replicate-level posterior
  probabilities (or test statistics) stored for the trial-only analysis so that R2 can be retuned at any threshold
  without refitting. Certification and evaluation of each distinct selected setting still cost fits and are entered in
  the cost ledger. Certification at 0.05 for everything and at 0.025 / 0.08 on the shared core;
- window: 0.5 SD absolute; and, as a separate experiment, in units of the *population* standard error of the
  current-control estimate (1 SE, 2 SE), which makes the tolerated conflict scale with n_c; the absolute window stays
  the clinically interpretable one (round 1, Q2; note 0.5 SD is 2.2 SE at n_c = 20, so it is not undetectable, only
  imperfectly discriminable);
- history experiment (round 1, finding 5), two different experiments kept apart:
  - **conditional stress test**: one realized history; drift is measured from what that history shows (the realized
    pooled mean, or with covariates the oracle-standardized realized intercept); every replicate draws only the current
    trial. Numbers are conditional on that history. This is what the existing grids do.
  - **repeated-history experiment**: the population parameters of history and current trial are fixed; the history is
    redrawn (or taken from a bank of K realized histories) and drift is measured between populations. History-specific
    tuning is then evaluated as one prespecified algorithm with an **information contract** (round 2, finding 4): the
    tuning sees the realized history and the declared design assumptions (window, cap, drift grid, the generator's
    declared family) and never the true nuisance parameters or the hidden-drift structure; its inputs, simulation
    budget, seed streams and fallback are fixed before the run. The two experiments report different quantities and
    are never averaged into each other: per history the conditional curve p_H(d) and its maximum over the window
    (E_H[max_d p_H(d)] across the bank); for the fixed population the error at each drift averaged over histories
    (max_d E_H[p_H(d)]).
  - A bank of K = 30 realized histories per design serves both, on a **shared limited core** (P0 at all three budgets
    with their same-budget R2, plus two protocol axes, two current-control sizes), not the full factorial (round 2,
    findings 4 and 10). Reported as the distribution across
    histories (median, IQR, paired gains with interval estimates that account for the shared current-trial random
    numbers) with a prespecified accuracy target for the paired history-level gain, and the certification frequency
    across histories with its interval. K = 30 supports central tendencies, not tail guarantees (zero violations in 30
    histories still leave a one-sided 95% upper bound near 9.5% for their population frequency; round 1 Q6, round 2
    finding 8), and the paper says so. Transfer uses disjoint source and destination histories, and retuning on the
    destination has its own simulation budget.
  - The population model behind each synthetic history design (study-size and between-study distribution) is written
    down with the bank; the Crohn history has no population model and is reported conditionally only.
- power target: at drift 0 (P0) or averaged over a declared drift prior (secondary; a full Bayes risk would need a prior
  on the effect and nuisance parameters and a loss, which is out of scope).
- threshold calibration instead of hyperparameter calibration (secondary, section 2).
Alternative fair starts read from the same runs: equal prior ESS at agreement (then compare inflation and power); equal
power at agreement (then compare inflation).

## 5. Calibration = screen, freeze, certify (round 1, finding 3 and Q5)

1. **Screen** on calibration replicates (seed set A): the current selection rule on the planned drift grid of the
   window, with a slack s: a setting qualifies if its largest observed type I error is at most cap - s. The slack and
   the certification sample size are chosen **together** from the pilots (round 2, finding 2), so that a setting whose
   true error is cap - s at **every** point of G passes the **whole-grid** certification (every one of the |G| = 17
   bounds at most the cap) with at least 90% probability; subtracting one Monte Carlo SE is not such a rule. Sizing for
   one worst point is not enough (Codex review of 66deab1, finding 3): a single point at 0.045 under cap 0.05 needs about
   30,000 certification replicates for 90% passage of a Bonferroni-adjusted 95% bound, and whole-grid passage with all
   17 points at cap - s needs more. Slack and size are set **per cap**, s(c) and N(c), because a fixed s = 0.01 would
   consume 40%, 20% and 12.5% of the 0.025, 0.05 and 0.08 budgets. Reference calculation, all 17 points at cap - s,
   proportional slack s = 0.2c, sized with the dependence-free requirement that the 17 per-point failure probabilities
   sum to at most 0.10 (common random numbers alone do not prove the pass events positively associated, so independence
   is only a benchmark; Codex review of 42596da, finding 3): N = 24,600 at cap 0.025 (whole-grid passage at least 0.904;
   0.908 under independence), 12,100 at 0.05 (0.905; 0.909), 7,400 at 0.08 (0.913; 0.917); s = 0.1c roughly
   quadruples these and s = 0.3c halves them (scripts `cert_n.py`, `cert_check.py` in the shared notes folder).
   Candidates: proportional slack with these sizes, or sequential certification with a valid stopping rule; the table
   s(c), N(c) is decided after the pilots and written here before the full runs.
2. **Freeze** the chosen setting per method, history and protocol. Nothing chosen after this step is called calibrated.
3. **Certify** on independent replicates (seed set B, data and engine seed streams both separate from A) with an
   explicit **certification contract** (round 2, finding 1): the acceptance set G = the window's planned drifts and
   their midpoints under the null (the frozen procedure, the fixed history, the declared nuisance values); simulation
   confidence 1 - delta = 0.95 per frozen procedure, Bonferroni over |G| one-sided Clopper-Pearson bounds; "certified at
   cap c on G" means every bound is at most c. The claim is gridwise Monte Carlo certification on G and nothing more:
   no claim between grid points (an interpolation bound would need an analytical argument, which the paper does not
   make) and none for the composite null beyond the declared nuisance values. Out-of-window drifts and negative effects
   are **stress points**, reported with their bounds but outside pass / fail. A procedure that fails is reported as
   "uncertified" with its bounds; it is never replaced by another candidate. Each budget-specific frozen procedure is a
   separate procedure with its own 95% certificate; whether certificates are also stated jointly across all advertised
   procedures (Bonferroni over their number, which raises N) is decided with the pilots.
4. **Evaluate** power and the other metrics on seed set B (or a third set if B is reused for any selection). The
   reported numbers never come from the replicates that chose the setting. Displayed comparisons (which settings, which
   protocols, which reversals) are fixed from A; ranking reversals discovered on B are confirmed on a further holdout
   or stated with simultaneous inference over the whole evaluated family (round 2, finding 9).
5. **Selection-effect estimate**: the whole screen-freeze-certify cycle is repeated on a subset of histories with new
   seeds, so that the optimism of the selected power (selected A-minus-B power difference) and the certification
   frequency are estimated rather than asserted, separately from the "maximum of noisy errors" statistic (round 1,
   finding 10: a fresh maximum above 0.05 is not by itself evidence of selection optimism).
6. **Analytical verification suite** (round 2, addition 4): the normal known-variance cases and small enumerated binary
   cases have exact rejection probabilities; the decision rule, the selection, the certification bounds and the seed
   discipline are checked against them before any large run, and numerical decision stability near the posterior cutoff
   is examined.

## 6. Scenario suite

Common to both tracks: endpoints binary and continuous (survival named as future work); current trial 2:1 with n_c =
20, 50, 100; effects 0 and two positive sizes (0.4 SD and a smaller one), binary with two baseline risks; calibration
drifts -0.5 .. +0.5 SD in steps of SD/8; the certification grid G adds the midpoints (17 points); +-0.75 SD and,
where feasible, +-1 SD are stress points, evaluated separately, outside pass / fail and outside the Bonferroni count.
Feasibility (round 1, finding 9; round 2, finding 7): on the binary endpoint drift is expressed on the risk scale with
a fixed agreement-reference SD (sqrt(p(1 - p)) at the population control rate, not at a drift-dependent rate); the
admissible domain is declared jointly for every arm, effect and source (all true rates within a declared interval, a
design restriction stated as such, not a mathematical one); a scenario outside it is refused, never clipped; histories
whose realized anchor leaves no admissible window are not redrawn (that would change the history distribution) but
counted and reported as "conditional window unavailable"; logit-scale stress scenarios are labelled as such.
Track S history designs: three studies homogeneous, three heterogeneous, one single study (synthetic, parameters as in
the continuous grid), and the real Crohn placebo arms (one history; a repeated version needs an explicit resampling
model or is reported conditional only). K = 30 realized histories per synthetic design.
Track P (external n = 300; section 7 for definitions): measured covariate shift 0 / 0.5 / 1.0 SD; poor overlap (1.5 SD
shift with spread x 0.6); additive unmeasured drift over the window; hidden covariate at two or three strengths; PS
misspecification; hidden covariate crossed with overlap (round 1, Q4); optional treatment-effect heterogeneity;
covariate dimension 4, optionally 10 with null covariates.

## 7. Definitions that the review changed

7.1 **Drift, Track S.** Conditional experiment: the realized pooled historical mean minus the true current-control mean,
in current-control SD units, sign so that positive = history better. Repeated-history experiment: the same between
population means.

7.2 **PS misspecification** must come from the covariate / source distribution, not from nonlinear outcome terms alone:
the true source-membership log odds are made nonlinear in the observed covariates (a mixture or a source-specific
dependence between covariates) while every method keeps fitting a linear logistic PS; the true PS is documented. (The
existing unequal-spread option already induces quadratic terms; this becomes explicit.)

7.3 **Hidden covariate and its drift** (round 1, finding 7; round 2, finding 5). The generator is a joint model
P(S, X, U, Y) with source S, observed covariates X, hidden covariate U and outcome Y, written down explicitly. Let
m_s(x) be the expected control outcome given the observed covariates x in source s (external E, current C),
integrating U within that source (on the logistic scale this integral is not the linear predictor with the "true
slopes": it is computed numerically with controlled integration error). The residual drift of a scenario is
d = E_{X | S = C}[ m_E(X) - m_C(X) ] / s_C, positive when the external controls look better, computed from the
generating model and stored as truth; the realized history's sampling error is stored separately. In the
hidden-covariate experiment the **current population is held fixed** and the discrepancy is created on the external
side only; the conditional-stress recentring of section 4 is not applied there, because refitting an intercept would
absorb the average hidden discrepancy. Additive drift and hidden drift are separate scenario families and are not
summed into one budgeted d. The shape of m_E - m_C is varied (an interaction with x1), because equal average drift can
hide different bias under trimming and weighting.

7.4 **Zero-borrowing limits and references** are analysis-specific (section 3): every ladder ends in a setting that
borrows nothing under that method's own analysis, and gains are reported against that limit and against R2 at the same budget.

7.5 **Undefined decisions** (round 1, finding 10): the participant-level path counts a replicate without a decision as
not rejected; the summary-level simulator reports rates over defined decisions. Both counts are reported everywhere and
the paper uses one convention (every replicate counts; a trial that cannot compute its test cannot claim success).

## 8. Metrics

Per scenario x setting: rejection rate (type I / power) with both failure conventions; bias; RMSE; empirical versus
reported standard error; interval coverage and width (conditional on the history where applicable); prior ESS and
borrowed fraction (reported as what they are, not as interchangeable fractions); out-of-window type I error; run time;
failure and undefined-decision rates; Track P adds overlap and residual balance diagnostics and realized information.
Per protocol: chosen setting; certified largest type I error; fresh-data power and paired gain over the selected R2 at the
same budget, with that R2's certification status, and MC SE (R1 only as the labelled orientation point); area under the power curve over the window; the power versus largest-error frontier; the ranking with paired
differences, practical-equivalence bands and rank uncertainty; Kendall tau across protocols only after those.

## 9. Infrastructure

Exists: one dispatcher for every method (`run_configuration`), summary-level simulator with fixed / redrawn history and
common random numbers (`engines/R/80_simulate.R`), participant-level simulator with exact truth
(`src/dynborrow/sim/participants.py`), calibration selection with tests (`scripts/calibrate_oc.py`), covariate
calibration with split seeds and validation (`scripts/calibrate_oc_covariate.py`), Rockfish array jobs with one tarball
per task (file quota), provenance checks that refuse mixed revisions.
To build (two side sessions proposed 2026-10-31, one per track; `docs/TASKS.md` section 8): history bank; binary calibration ladders with the
genuine zero-borrowing limits and disjoint seed sets; the same-budget trial-only reference R2; the certification
script; hidden covariate, PS misspecification by source distribution, feasibility guards, adjusted anchors and the
oracle diagnostic; aligned failure counting. Later: scenario specification files, a leaderboard / report generator, a
pre-registered evaluation set, an anonymized repository for submission.
Compute (round 2, finding 10 corrected the first estimate): the continuous calibration was 21,024,000 fits on 4
histories; 30 histories per synthetic design plus the Crohn history is 91 histories, about 23x, or 478 million fits for
the same grid, and Track P's two histories per endpoint become 60 (30x), before extra sample sizes, violations,
certification and ablations. The legacy grids are therefore **not multiplied**: the pilots produce a scenario-by-method
cost ledger (MAP prefits, posterior draws, queue limits, storage, reruns), and the full design is the shared limited
core of section 4 with ladders thinned where the pilots show the choice does not move, expensive cells piloted first.

## 10. Timeline (13 weeks) and cuts

Design note and decisions (to 11/8, including the feasibility of the two required competitors); infrastructure,
analytical verification suite and pilots with the cost ledger (to 11/22); **go / no-go for ICML on 11/22** (round 2,
decision 6): validated end-to-end pilots, a realistic ledger and a demonstrable central result, else the same work
targets NeurIPS's evaluation track (called "Evaluations & Datasets" in 2026) in May; full runs (to 12/13); course report
= draft v0 with results and figures (12/20); extra runs (transfer, selection-effect repeat, sensitivity) and writing
(to 1/10); final text, two review rounds, anonymized repository, appendix (to 1/25; ICML 2026 used January 23 for
abstracts and January 28 for papers, the 2027 dates are an assumption). Cuts in order: redundant protocol axes;
extra Track-P borrowing variants (the PS-weighted power prior); K from 30 to 10 outside the core; transfer to the
appendix only if it stops being a headline. Never cut: the experiments that answer the central question (both tracks
at all three budgets, each with its same-budget R2 and certification, on the named common core, whose cost and
feasibility are part of the 11/22 gate and whose full run is the 12/13 deliverable), the selection-effect repeat, the
hidden-covariate experiment, the two required
competitors unless shown infeasible by 11/8.

## 11. Review record

**Round 1 (2026-10-31, Codex, GPT-6 astra, reasoning high, read-only against e284032; input: the skeleton `skeleton_v0`;
output kept in the shared notes folder).** Ten findings, three blocking: (1) the impossibility thesis overstated
Kopp-Schneider et al. 2020 -> contribution rewritten (section 1); (2) P0 gives borrowing methods a 5% budget while the
no-borrowing reference spends 2.5% -> R2 and the power-error frontier added (section 2); (3) selecting on empirical
maxima at nine drift points does not establish the cap -> screen / freeze / certify with simultaneous bounds (section 5);
(4) predecessors (Calderazzo et al.; Fu et al. 2023; Li et al.) and missing competitors -> related work and adjusted
anchors added, the thesis demoted; (5) recentring on each realized history changes the experiment -> two history
experiments kept apart (section 4); (6) the bridge cannot give an additive decomposition -> factorial ablation inside
Track P (section 3); (7) hidden-covariate drift needs a population definition -> section 7.3; (8) ladders define
different procedures (unit-information fallback, PSCL A = 0) -> analysis-specific zero-borrowing limits, defaults and
expanded ladders reported separately, prespecified search budgets; (9) invalid coordinates (binary shift scales, PS
misspecification by outcome terms only, infeasible +-1 SD on the risk scale) -> section 7.2 and feasibility rules;
(10) noisy rankings -> selection-effect repeat, paired differences, equivalence bands, aligned failure counting. Answers:
the SE-unit window is sound as a separate local-departure experiment with a population SE; K = 30 supports central
tendencies only; first missing metric is power against a trial-only rule at the same budget. Facts corrected: Track S
continuous has eight method ids including NO_BORROW and excluding FULL_POOL (seven ladders); gains 0.0065-0.0815;
continuous truth is closed-form; the covariate validation separates data seeds but reuses posterior-draw seeds.
**Round 2 (2026-10-31, same reviewer and settings; input: draft v0.1 before the edits below, plus its own round-1
text).** Of the ten round-1 findings it judged one resolved (the thesis), one resolved as a definition (hidden drift)
and eight partly resolved. Eleven new findings, two blocking: (1) "certified" had an ambiguous domain (out-of-window
points inside pass / fail, no confidence statement, no multiplicity family) -> the certification contract in section 5
(acceptance set G, 95% per procedure, Bonferroni Clopper-Pearson, stress points outside pass / fail, "uncertified"
reported, no replacement); (2) the screening slack was disconnected from certification power (a 0.045 worst point needs
about 28,000 certification replicates to pass at 17 points) -> slack and certification size chosen together from the
pilots. Important: (3) R2 is one trial-only family, not the best trial-only test, and binary discreteness prevents
exact saturation -> R2 redefined as the most powerful certified member of a declared family, "gain over R2" wording,
adjusted R2 in Track P; (4) the repeated-history tuning algorithm lacked an information contract, and
max_d E_H[p_H(d)] differs from E_H[max_d p_H(d)] -> section 4; (5) section 7.3 conflicted with conditional recentring
and "true slopes" do not define m_E(x) after integrating a logistic response -> joint generator, current population
fixed, numerical integration, oracle PS and outcome adjustment defined separately; (6) the ablation did not identify
component effects (PSCL at A = 0 still uses external covariates; the PSCL engine holds PS and strata fixed in its
variance) -> attribution layer with one modular estimator, policy layer separately; (7) the (0.02, 0.98) rule is a
design restriction, control-only checks miss treatment risks, redrawing infeasible histories changes the history
distribution -> section 6; (8) K = 30 needs an uncertainty plan and transfer needs disjoint histories with its own
budget -> section 4; (9) independent seeds do not protect a validation-selected frontier, and the covariate validation
reused posterior-draw seeds -> frozen displays, separate engine streams, holdout for discovered reversals; (10) the
compute multiplier was understated by a factor of three (23x, 478 million fits if the legacy grid were multiplied) ->
cost ledger and the shared limited core; (11) the contribution needed a decisive comparison -> the preregistered
central question, Calderazzo et al.'s procedure in Track S and a semiparametric competitor in Track P as required
methods. Advice on the six decisions: proceed with the framing but centre on one testable claim; keep R1 and R2 with
scenario-specific frontiers; both history experiments on a shared core with K = 30; adjusted anchors and a small
modular ablation, one semiparametric competitor before more PS variants; do not adopt section 5 unchanged (done);
treat ICML as a gated January attempt with a November 22 decision. Five additions it ranked highest: a preregistered
central hypothesis (adopted), the two competitors (adopted as required), a semi-synthetic participant-level
application grounded in a documented source-selection mechanism (not adopted for January; candidate for the May
version), an analytical verification suite (adopted), an independent reproduction by another researcher from the
released interface (candidate for the May version). Deadlines it could verify: ICML 2026 January 23 / 28; NeurIPS 2026
track "Evaluations & Datasets"; 2027 dates remain assumptions.

**Review of the decision update (2026-10-31 evening, Codex, reasoning high, read-only against 66deab1; output kept in
the shared notes folder).** Eight findings, one blocking: (1) R1 is not automatically the certified R2 at 0.025 -> R1 a
labelled orientation point, R2(0.025) whatever selection returns (section 2); (2) reading the curve at three budgets
needs a multiplicity rule -> preregistered family and simultaneous lower bounds (section 1); (3) sizing certification
for one worst point does not give whole-grid passage, and a fixed slack is a different strictness at each cap -> s(c),
N(c) per cap with a whole-grid reference calculation (section 5); (4) "no extra fits" holds for selection only and
needs a ladder bracketing all three caps plus stored replicate-level scores for R2 (section 4); (5) the cut list and
the shared core did not protect the three-budget question -> both now do (sections 4, 10); (6) the Chinese R2 wording
implied selection on certification -> select on screening, freeze, certify, keep failures (both notes); (7) contribution
and decision text still required two separate references -> updated; (8) stress points were listed with the
verification grid -> separated (section 6).

**Review of the fixes (Codex, read-only against 42596da).** Findings 4-8 of the previous review resolved; four left:
(1, blocking) the metrics still reported a gain over R1 at 0.025 -> removed, gains only over the selected same-budget R2
with its certification status (section 8); (2) a lower bound above zero supports a positive gain, not a gain of at
least 0.05 -> two claims with their own bounds (section 1); (3) the certification sizes were right under independence
but common random numbers do not prove positive association -> sized with a dependence-free union bound, 12,000 ->
12,100 at cap 0.05 (section 5); (4) mandatory bracketing assumed crossing settings exist -> ladders cover the declared
domain, "none qualifies" and "all qualify" reported as such (section 4). The Chinese line wrapping was checked and
breaks no number, formula or emphasis.

**What the first runs found (2026-11-01; Track S binary pilot in `BENCHMARK_TRACK_S_BINARY.md` section 8, Track P
smoke in `BENCHMARK_TRACK_P.md`).** Pilot numbers on 500 (Track S) or 200 (Track P) replicates per point, not results.
- Track S binary, conditional experiment, K = 3 histories per design, n_c = 20 and 50, all 100 settings: 9.0 million
  screening fits and 1.78 million certification and evaluation fits per history experiment, none failed. Frozen at
  budget 0.05 with slack 0.01, the borrowing choices' median fresh-data power gain is +0.026 over R1 but -0.008 over the
  same-budget R2, which itself gains +0.030 over R1 by lowering its threshold to 0.95-0.985. Only SAM has a positive
  median gain over R2 (+0.020). 14 of 101 gains have a positive simultaneous lower bound (10 in the repeated-history
  experiment); none has a bound above 0.05. At 500 replicates per point only 2 of 137 frozen procedures certified, both
  trial-only; in all 101 borrowing-versus-R2 pairs both procedures are uncertified, so every gain is exploratory. The
  screening limit was 0.04 and the fresh largest errors reached 0.068. That shows why independent certification is
  needed and is consistent with selection effects, but does not measure them (Monte Carlo noise and the added
  midpoints contribute); the selection-effect estimate of section 5 is what measures them.
- At budget 0.025 the binary window is barely usable: the 0.975 rule already reaches 0.02-0.05 somewhere in the
  window, 4 of 126 borrowing choices qualify, and R2 sits at the top of its ladder (threshold 0.99) in 6 of 18
  history x n_c cells and finds no qualifying threshold in a seventh.
- At control rate 0.30 the risk-scale window is asymmetric: the +0.75 SD stress point is not a probability and
  +0.5 SD gives current-control rates of 0.031-0.101 across the pilot histories (0.071 at the population rate). The
  pilot ran one baseline risk; section 6 names two.
- Analysis-specific zero-borrowing limits are not error-neutral: the current-only Wald test (test-then-pool) and the
  commensurate model without external data reach 0.06-0.10 at n_c = 20, so those methods qualify only by borrowing.
- The commensurate prior had MCMC warnings in 47-79% of its replicates per borrowing setting and sample size (2 chains
  x 1,500 iterations), the first warning mostly 1-6 divergent transitions; the protocol has no numerical-quality rule
  yet.
- Cost: 15.5 (no borrowing) to 168 (commensurate) engine-seconds per 1,000 fits; commensurate takes 30% of the
  screening time. For the conditional experiment at one baseline risk with n_c = 20 and 50 (K = 30, 2,000 screening
  replicates, s = 0.2c), the full Track S binary run is about 3,900 engine-hours of screening; certification is about
  3,800 at 12,100 replicates per point, so about 7,700 / 3,800 / 2,300 at the section 5 sizes 24,600 / 12,100 / 7,400;
  evaluation is about 320 per budget. That is about 18,700 engine-hours for the three budgets, certification costing
  more than screening; the repeated-history experiment's certification and a second baseline risk come on top. The
  group's Rockfish allocation for October-December is 350,000 core-hours (whole jobs, somewhat more than engine time)
  with about 8,000 used on 11/1, so core-hours are not the constraint; wall time and the file quota are.
- Track P smoke (13 scenario points x 12 configurations x 200 replicates, null effects): realized means agree with the
  truth (largest |z| 1.98 over 39 comparisons); the PS misspecification is real (after weighting with the fitted linear
  PS, x1^2 keeps a standardized mean difference of 0.31 under the mixture and x1 x3 of 0.32 under the dependence, both
  below 0.015 with the true PS); at d = -0.25 the adjusted full-pooling estimator is biased as predicted (+0.104
  against +0.105 with the binary hidden covariate), with type I error 0.44-0.61 over the seven options while the
  trial-only analyses stay at 0.010-0.045; the adjusted reference's SEs are 0.91-1.05 of the empirical SDs; existing scenarios
  reproduce byte for byte (562 hashes). Four points of section 7.3 and the ablation do not work as written: on a
  continuous outcome a hidden covariate independent of the observed ones is a constant drift plus noise, a distinct
  challenge only on binary outcomes or with a sloped drift; the realized history's sampling error has no method-free
  definition (the stored values are oracle diagnostics); oracle PS and oracle outcome adjustment cannot run through
  the dispatcher (a known-slopes diagnostic was built instead); the modular estimator has no dynamic-weight switch and
  does not propagate PS-estimation uncertainty.

## 12. Decisions needed (Steve, Prof. Xu)

1. Contribution as in section 1 (benchmark with certified calibration, transfer, ranking changes, ablation), the
   preregistered central question with its 0.05 threshold, and the ML framing (trial + external data under shift)?
2. Two references R1 and R2 both reported, with scenario-specific frontiers as the main figures? (Answered below:
   gains only over the same-budget R2; R1 a labelled orientation point.)
3. The two history experiments both run on a shared limited core (conditional per realized history, and
   repeated-history with fixed parameters), K = 30 on the core?
4. Track P anchors and the two-layer ablation as in section 3; the two required competitors (Calderazzo et al.'s
   procedure, Li et al.'s doubly robust estimator) with a feasibility decision by 11/8; the PS-weighted power prior
   only if cheap?
5. The certification contract and the joint choice of slack and certification size from the pilots (section 5)?
6. Venue and date: ICML (late January) gated by a go / no-go on 11/22, else NeurIPS's evaluation track (May)?

**Decisions taken (Steve, 2026-10-31 evening; Prof. Xu may still amend):** (1) references must spend the same budget
as the methods, so the budget is a protocol parameter (0.025 / 0.05 / 0.08), gains are measured only over R2 at the same
budget, and R1 is a labelled orientation point, not automatically R2 at 0.025 (sections 2 and 4); (2) screen / freeze /
certify: build it now, daily progress; (3) compute step by step: pilots and the cost
ledger before any wider core; (4) the definitions of section 7 as written; (5) strict control is not the aim, budgets
up to 8% are reasonable, the central question is read as the gain-over-R2 curve across budgets (section 1); (6) the
11/22 gate stands. The two infrastructure side sessions started the same evening.

**Decided after the first runs (2026-11-01: Steve adopted all six proposed defaults that evening; Prof. Xu may amend):**

7. Binary window at control rate 0.30, where +0.75 SD is not a probability: keep the risk scale of section 6, run
   the second baseline risk near 0.5 that section 6 already names, and evaluate each stress point only where it is
   feasible
8. Budget 0.025 on binary: keep it in the family; extend R2's threshold ladder above 0.99 (to 0.999) with exact Beta
   posterior probabilities in place of 4,000 draws, which needs only no-borrowing reruns; "no qualifying setting" is
   reported as a result, not repaired
9. Zero-borrowing limits that are themselves anti-conservative (test-then-pool, commensurate at n_c = 20): no change
   to selection; report each method's own zero-limit error next to its choice
10. A numerical-quality rule for MCMC methods: before the full screening, write from the pilot an acceptance table:
   limits for divergent transitions, treedepth saturation, R-hat and effective sample size; a limit on the Monte Carlo
   error of the decision probability near the threshold (or on decision stability across reruns); the maximum number
   of retries and their exact settings. A fit still outside the limits after the retries is unresolved and counts as a
   failure, so as a rejection in certification. The same table applies in screening, certification and evaluation and
   is frozen with the other execution settings; the diagnostics are reported per procedure; cost decides feasibility
   only once these limits are met
11. Order of the full run: the named core at 0.05 first, 0.08 and 0.025 reselected from the same screening, one
   certification grid per budget with its N(c); with core-hours ample, wall time and the file quota set the pace
12. Track P hidden covariate: keep the binary hidden-covariate challenge and the continuous sloped-drift challenge;
   the continuous case with an independent hidden covariate and no slope is kept only as a constant-drift control
