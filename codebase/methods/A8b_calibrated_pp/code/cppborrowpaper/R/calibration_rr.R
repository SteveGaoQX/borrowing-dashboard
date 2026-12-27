# Risk-ratio interpretation is an explicit implementation choice.
cpp_calibrate_binary_rr <- function(x0, m, n_current, r_congruent,
                                    r_conflict,
                                    delta_congruent = 0.99,
                                    delta_conflict = 0.001) {
  .counts(x0,m,"historical"); .scalar(m,"m",1,integer=TRUE)
  .scalar(r_congruent,"r_congruent",0,Inf)
  .scalar(r_conflict,"r_conflict",0,Inf)
  if (x0 == 0) stop("Zero historical success rate cannot define distinct multiplicative anchors; use explicit probability anchors")
  p0 <- x0/m
  pc <- r_congruent*p0; pd <- r_conflict*p0
  if (pc > 1 || pd > 1) stop("Risk-ratio anchors imply probabilities outside [0,1]; choose explicit valid ratios; no clipping or direction switching is performed")
  if (abs(pd-p0) <= abs(pc-p0)) stop("Conflict anchor must be farther from the historical probability than the congruent anchor")
  ans <- cpp_calibrate_binary_exact(x0,m,n_current,pc,pd,
                                     delta_congruent,delta_conflict)
  ans$r_congruent <- r_congruent
  ans$r_conflict <- r_conflict
  ans$calibration_parameterization <- "risk_ratio"
  ans$provenance <- "Explicit risk-ratio convention p=r*historical_rate; not confirmed author gamma definition"
  ans
}
