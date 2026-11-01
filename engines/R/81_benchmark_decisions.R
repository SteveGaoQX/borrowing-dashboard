# Undefined decisions in the operating characteristics (docs/design/BENCHMARK_TRACK_P.md, "Failure handling").
# Two conventions exist in the platform:
#   - over defined decisions: sim_summarise() (R/80_simulate.R, used by both simulators) reports rejection_rate over the
#     replicates whose rule could be evaluated (fitted, with a finite decision score); metric_n lists the exceptions.
#   - every replicate counts: a failed fit or an undefined rule counts as "not rejected" (a trial that cannot compute its
#     test cannot claim success); scripts/calibrate_oc_covariate.py converts to this when it collects.
# bench_decisions() gives both from the per-replicate decision scores, and the paired difference against a reference
# configuration under the every-replicate convention with its Monte Carlo SE computed directly from the paired 0/1
# differences over all replicates (not the both-defined SE of sim_summarise). engines/exec/simulate_participant_level.R
# reports them when the spec asks for benchmark_outputs.
#   score      per-replicate decision score of the configuration (posterior probability, or Phi(z) for a Wald rule);
#              NA = no decision (failed fit or undefined rule)
#   score_ref  the same for the reference configuration (NULL: no paired difference)
bench_decisions <- function(score, score_ref = NULL, probability) {
  R <- length(score)
  if (R == 0) stop("no replicates")
  dec <- is.finite(score)
  rej <- dec & score > probability                          # undefined -> not rejected
  p_all <- mean(rej)
  out <- list(reps = R, decisions = sum(dec), no_decision = R - sum(dec),
              rejection_rate_defined = if (any(dec)) mean(score[dec] > probability) else NA_real_,
              rejection_rate_all_replicates = p_all,
              rejection_rate_all_replicates_mc_se = sqrt(p_all * (1 - p_all) / R),
              convention = "rejection_rate_defined: over replicates with a decision; rejection_rate_all_replicates: every replicate, an undefined decision counts as not rejected")
  if (!is.null(score_ref)) {
    if (length(score_ref) != R) stop("score_ref must have one value per replicate")
    d <- as.numeric(rej) - as.numeric(is.finite(score_ref) & score_ref > probability)
    out$rejection_diff_vs_reference_all_replicates <- mean(d)
    out$rejection_diff_all_replicates_mc_se <- if (R > 1) stats::sd(d) / sqrt(R) else NA_real_
  }
  out
}
