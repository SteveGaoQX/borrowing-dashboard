# Vectorized quadrature uses the same integral as the public BBI functions.
.bbi_batch <- function(T, R, endpoint, limits, nodes) {
  g <- .gauss(nodes); k <- nrow(T)
  u <- rep(g$u,each=k)
  if (endpoint=="binary") {
    rr <- matrix(qbeta(u,rep(R[,1],nodes),rep(R[,2],nodes)),k,nodes)
    hi <- pbeta(pmin(1,as.vector(limits[2]*rr)),rep(T[,1],nodes),rep(T[,2],nodes))
    lo <- pbeta(pmin(1,as.vector(limits[1]*rr)),rep(T[,1],nodes),rep(T[,2],nodes))
  } else {
    rr <- matrix(rep(R[,1],nodes)+rep(R[,2],nodes)*qt(u,rep(R[,3],nodes)),k,nodes)
    hi <- pt((as.vector(rr)+limits[2]-rep(T[,1],nodes))/rep(T[,2],nodes),rep(T[,3],nodes))
    lo <- pt((as.vector(rr)+limits[1]-rep(T[,1],nodes))/rep(T[,2],nodes),rep(T[,3],nodes))
  }
  as.vector(matrix(hi-lo,k,nodes) %*% g$w)
}
.normal_rows <- function(y) {
  mm <- rowMeans(y)
  list(mean=mm,ss=rowSums((y-mm)^2),n=ncol(y))
}
.normal_parameters <- function(y,h,delta,form="derived") {
  N <- y$n+delta*h$n
  Q <- y$ss+delta*h$ss+delta*h$n*y$n/N*(h$mean-y$mean)^2
  location <- (y$n*y$mean+delta*h$n*h$mean)/N
  if(form=="printed") {
    Qp <- y$ss*y$n/(y$n-1)+delta*h$ss*h$n/(h$n-1)+delta*h$n*y$n/N*(h$mean-y$mean)^2
    return(cbind(location,sqrt(Qp/(N*(N-2))),delta*h$n-2))
  }
  cbind(location,sqrt(Q/(N*(N-1))),N-1)
}
.wilson <- function(k,n) {
  z <- qnorm(.975); p <- k/n; d <- 1+z^2/n
  center <- (p+z^2/(2*n))/d
  half <- z*sqrt(p*(1-p)/n+z^2/(4*n^2))/d
  c(max(0,center-half),min(1,center+half))
}

cpp_simulate <- function(endpoint = c("normal","binary"), method = "CPP",
                         mu0, mu_reference, mu_test, m, calibration = NULL,
                         looks = NULL, sd0 = 0.5, sd_reference = 0.5, sd_test = 0.5,
                         limits = NULL, futility = NULL, success = NULL,
                         trials = 1000, seed = 20261102, nodes = 96,
                         historical_mode = c("regenerate","fixed"),
                         historical = NULL, chunk_size = 500, progress = FALSE,
                         posterior_form = c("derived","printed")) {
  posterior_form <- match.arg(posterior_form)
  endpoint <- match.arg(endpoint); if (!identical(method,"CPP")) stop("Only CPP is supported")
  historical_mode <- match.arg(historical_mode)
  binary <- endpoint=="binary"
  if (is.null(looks)) looks <- if(binary)c(300,600,900) else c(40,80,120)
  if (is.null(limits)) limits <- if(binary)c(.8,1.25) else c(-.223,.223)
  if (is.null(futility)) futility <- if(binary).8 else .4
  if (is.null(success)) success <- if(binary).96 else .955
  .limits(limits,binary)
  if (!is.numeric(looks) || !length(looks) || any(!is.finite(looks)) || any(looks!=floor(looks)) ||
      any(looks<2) || any(diff(looks)<=0)) stop("looks must be increasing per-arm sample sizes >= 2")
  .scalar(trials,"trials",2,integer=TRUE); .scalar(m,"m",2,integer=TRUE)
  .scalar(nodes,"nodes",8,1024,TRUE); .scalar(chunk_size,"chunk_size",1,integer=TRUE)
  .scalar(futility,"futility",0,1); .scalar(success,"success",0,1)
  if (futility>=success) stop("futility must be smaller than success")
  for(v in c(mu0,mu_reference,mu_test)) .scalar(v,"true mean",if(binary)0 else -Inf,if(binary)1 else Inf)
  if (!binary) for(v in c(sd0,sd_reference,sd_test)) .scalar(v,"sd",.Machine$double.eps)
  {
    if(is.null(calibration)) stop("CPP requires a prespecified calibration")
    cpp_weight(1,calibration$a,calibration$b)
  }
  if(historical_mode=="fixed") {
    .data_vector(historical,"historical",binary,2)
    if(length(historical)!=m) stop("historical length must equal m")
  }
  # No decisions or random data are conditioned on published target values.
  raw <- .local_seed(seed, {
    records <- vector("list",ceiling(trials/chunk_size))
    for(ch in seq_along(records)) {
      first <- (ch-1)*chunk_size+1; k <- min(chunk_size,trials-first+1)
      if(binary) {
        x0 <- if(historical_mode=="fixed") rep(sum(historical),k) else rbinom(k,m,mu0)
        increments <- diff(c(0,looks))
        XR <- XT <- matrix(0,k,length(looks))
        for(j in seq_along(looks)) {
          XR[,j] <- rbinom(k,increments[j],mu_reference)
          XT[,j] <- rbinom(k,increments[j],mu_test)
          if(j>1) { XR[,j] <- XR[,j]+XR[,j-1]; XT[,j] <- XT[,j]+XT[,j-1] }
        }
      } else {
        H <- if(historical_mode=="fixed") matrix(rep(historical,each=k),k,m)
             else matrix(rnorm(k*m,mu0,sd0),k,m)
        YR <- matrix(rnorm(k*max(looks),mu_reference,sd_reference),k,max(looks))
        YT <- matrix(rnorm(k*max(looks),mu_test,sd_test),k,max(looks))
        hs <- .normal_rows(H)
      }
      active <- rep(TRUE,k); won <- rep(FALSE,k); stopped <- rep(max(looks),k)
      reason <- rep("final_no_similarity",k)
      last_bbi <- first_delta <- last_delta <- rep(NA_real_,k)
      for(j in seq_along(looks)) {
        ix <- which(active); if(!length(ix)) break
        n <- looks[j]
        if(binary) {
          s <- max(m,n)^.25*abs(x0[ix]/m-XR[ix,j]/n)
          delta <- cpp_weight(s,calibration$a,calibration$b)
          R <- cbind(1+XR[ix,j]+delta*x0[ix],1+n-XR[ix,j]+delta*(m-x0[ix]))
          T <- cbind(1+XT[ix,j],1+n-XT[ix,j])
        } else {
          {
            s <- vapply(ix,function(i)cpp_ks(H[i,],YR[i,seq_len(n)]),numeric(1))
            delta <- cpp_weight(s,calibration$a,calibration$b)
          }
          rs <- .normal_rows(YR[ix,seq_len(n),drop=FALSE])
          ts <- .normal_rows(YT[ix,seq_len(n),drop=FALSE])
          hh <- list(mean=hs$mean[ix],ss=hs$ss[ix],n=m)
          R <- .normal_parameters(rs,hh,delta,posterior_form)
          T <- cbind(ts$mean,if(posterior_form=="printed") ts$ss/(n*(n-1)) else sqrt(ts$ss/(n*(n-1))),rep(n-1,length(ix)))
          if(any(R[,3]<=0)) stop("Printed Appendix A.3 gives nonpositive reference df; full simulation undefined")
        }
        bbi <- .bbi_batch(T,R,endpoint,limits,nodes)
        # Refine borderline decisions with an independent adaptive integral.
        # Small quadrature errors must not decide whether a trial stops.
        near <- which(abs(bbi-success)<1e-4 |
                      (j<length(looks) & abs(bbi-futility)<1e-4))
        for (ii in near) {
          if (binary) {
            bbi[ii] <- cpp_bbi_binary(
              list(shape1=T[ii,1],shape2=T[ii,2]),
              list(shape1=R[ii,1],shape2=R[ii,2]),limits,engine="adaptive")
          } else {
            bbi[ii] <- cpp_bbi_normal(
              list(location=T[ii,1],scale=T[ii,2],df=T[ii,3]),
              list(location=R[ii,1],scale=R[ii,2],df=R[ii,3]),limits,engine="adaptive")
          }
        }
        if(any(!is.finite(bbi)) || any(bbi< -1e-8 | bbi>1+1e-8)) stop("Nonfinite or invalid BBI")
        last_bbi[ix] <- bbi; last_delta[ix] <- delta
        if(j==1) first_delta[ix] <- delta
        yes <- bbi>success
        no <- if(j<length(looks)) bbi<futility else rep(TRUE,length(ix))
        done <- yes|no
        won[ix[yes]] <- TRUE
        reason[ix[yes]] <- "similarity"
        if(j<length(looks)) reason[ix[!yes & no]] <- "futility"
        stopped[ix[done]] <- n
        active[ix[done]] <- FALSE
      }
      records[[ch]] <- data.frame(trial=seq.int(first,length.out=k),similarity=won,
        n_per_arm=stopped,n_total=2*stopped,reason=reason,BBI=last_bbi,
        delta_first=first_delta,delta_final=last_delta)
      if(progress) message("Completed ",min(first+k-1,trials)," / ",trials)
    }
    do.call(rbind,records)
  })
  p <- mean(raw$similarity); ci <- .wilson(sum(raw$similarity),trials)
  is_similar <- if(binary)mu_test/mu_reference>limits[1] && mu_test/mu_reference<limits[2]
                else mu_test-mu_reference>limits[1] && mu_test-mu_reference<limits[2]
  summary <- data.frame(endpoint=endpoint,method=method,mu0=mu0,mu_reference=mu_reference,
    mu_test=mu_test,m=m,trials=trials,seed=seed,nodes=nodes,historical_mode=historical_mode,
    estimand=if(is_similar)"power" else "type_I_error",probability=p,
    probability_mcse=sqrt(p*(1-p)/trials),probability_lower=ci[1],probability_upper=ci[2],
    mean_n_per_arm=mean(raw$n_per_arm),n_per_arm_mcse=sd(raw$n_per_arm)/sqrt(trials),
    mean_n_total=mean(raw$n_total),early_stop=mean(raw$n_per_arm<max(looks)),
    mean_delta_first=mean(raw$delta_first),mean_delta_final=mean(raw$delta_final))
  list(summary=summary,trials=raw,settings=list(endpoint=endpoint,method=method,
    mu0=mu0,mu_reference=mu_reference,mu_test=mu_test,m=m,calibration=calibration,
    looks_per_arm=looks,sd0=sd0,sd_reference=sd_reference,sd_test=sd_test,limits=limits,
    futility=futility,success=success,trials=trials,seed=seed,nodes=nodes,
    historical_mode=historical_mode,chunk_size=chunk_size,
    decision_refinement="Adaptive integration when BBI is within 1e-4 of an active threshold",
    normal_posterior=posterior_form,
    note="No fitting to published table outcomes; simulation agreement is not proof of validity"))
}

cpp_paper_targets <- function(table = NULL) {
  p <- system.file("extdata","paper_targets.csv",package="cppborrowpaper")
  ans <- read.csv(p,stringsAsFactors=FALSE)
  if(!is.null(table)) ans <- ans[ans$table %in% table,,drop=FALSE]
  ans
}

cpp_compare <- function(simulation, targets, paper_trials = 10000) {
  if(is.list(simulation) && !is.data.frame(simulation)) simulation <- simulation$summary
  keys <- c("endpoint","method","mu0","mu_test","m")
  if(anyDuplicated(targets[keys])) stop("Target keys are not unique; select a table first")
  ans <- merge(simulation,targets,by=keys,all.x=TRUE,sort=FALSE)
  ans$probability_difference <- ans$probability-ans$paper_probability
  # Paper's trial-level records / sample-size SD are unavailable. Only a
  # probability MC comparison is possible, conditional on the assumed paper R.
  ans$assumed_paper_trials <- paper_trials
  ans$combined_mcse <- sqrt(ans$probability_mcse^2+
    ans$paper_probability*(1-ans$paper_probability)/paper_trials)
  ans$probability_z <- ans$probability_difference/ans$combined_mcse
  ans$within_3_combined_mcse <- abs(ans$probability_z)<=3
  ans$n_per_arm_difference <- ans$mean_n_per_arm-ans$paper_n_per_arm
  ans$comparison_status <- "descriptive_MC_screen_not_validation"
  ans
}
