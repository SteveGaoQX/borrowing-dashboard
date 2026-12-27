# Deterministic binomial enumeration, conditional on a fixed historical count.
# This removes calibration Monte Carlo noise, not the paper's gamma ambiguity.
cpp_calibrate_binary_exact <- function(x0, m, n_current, p_congruent, p_conflict,
                                       delta_congruent = 0.99,
                                       delta_conflict = 0.001) {
  .counts(x0,m,"historical"); .scalar(m,"m",1,integer=TRUE)
  .scalar(n_current,"n_current",1,1000000,integer=TRUE)
  .scalar(p_congruent,"p_congruent",0,1)
  .scalar(p_conflict,"p_conflict",0,1)
  # Equal absolute count discrepancies are grouped before taking the quantile.
  # Restrict integer products to the exactly represented range of doubles.
  if (m*n_current > 2^53) stop("m * n_current exceeds exact integer precision")
  k <- 0:n_current
  distance <- abs(x0*n_current-k*m)
  ord <- order(distance); ds <- distance[ord]
  starts <- c(TRUE,diff(ds)!=0)
  groups <- cumsum(starts)
  unique_s <- ds[starts]/(m*n_current)*max(m,n_current)^0.25
  median_s <- function(p) {
    mass <- as.vector(rowsum(stats::dbinom(k[ord],n_current,p),groups,reorder=FALSE))
    total <- sum(mass)
    if (!is.finite(total) || abs(total-1)>1e-8) stop("Binomial mass check failed")
    unique_s[which(cumsum(mass/total)>=0.5)[1L]]
  }
  ans <- cpp_anchors(median_s(p_congruent),median_s(p_conflict),
                     delta_congruent,delta_conflict)
  c(ans,list(endpoint="binary",x0=x0,m=m,n_current=n_current,
             p_congruent=p_congruent,p_conflict=p_conflict,scaled=TRUE,
             calibration_engine="binomial_enumeration",
             median_convention="Lower population median (left 0.5 quantile)",
             provenance="Explicit probability anchors; paper gamma unresolved"))
}
