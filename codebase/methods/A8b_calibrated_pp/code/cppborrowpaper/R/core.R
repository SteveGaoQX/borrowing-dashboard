# Project-written implementation; not author-provided software.
# See POSTERIOR.md in the method folder for the normal posterior derivation.

.scalar <- function(x, name, lower = -Inf, upper = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (integer && x != floor(x)))
    stop(name, " is outside its permitted range", call. = FALSE)
  invisible(x)
}
.data_vector <- function(x, name, binary = FALSE, min_n = 1L) {
  if (!is.numeric(x) || length(x) < min_n || any(!is.finite(x)) ||
      (binary && any(!x %in% c(0, 1))))
    stop(name, " must be finite numeric observations", call. = FALSE)
  invisible(x)
}
.counts <- function(x, n, prefix) {
  .scalar(n, paste0(prefix, " n"), 0, integer = TRUE)
  .scalar(x, paste0(prefix, " x"), 0, n, integer = TRUE)
}
.local_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  .scalar(seed, "seed", 0, .Machine$integer.max, TRUE)
  exists_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (exists_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (exists_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
          else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
            rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  force(expr)
}

cpp_weight <- function(S, a, b) {
  .scalar(a, "a"); .scalar(b, "b", .Machine$double.eps)
  if (!is.numeric(S) || any(is.na(S)) || any(S < 0)) stop("S must be nonnegative")
  plogis(-a - b * log(S)) # Stable at S = 0 and S = Inf.
}

cpp_ks <- function(historical, current, scaled = TRUE) {
  .data_vector(historical, "historical"); .data_vector(current, "current")
  h <- sort(historical); y <- sort(current)
  z <- sort(unique(c(h, y)))
  d <- max(abs(findInterval(z, h) / length(h) - findInterval(z, y) / length(y)))
  if (scaled) d * max(length(h), length(y))^0.25 else d
}

cpp_anchors <- function(s_congruent, s_conflict,
                        delta_congruent = 0.99, delta_conflict = 0.001) {
  .scalar(s_congruent, "s_congruent", .Machine$double.eps)
  .scalar(s_conflict, "s_conflict", .Machine$double.eps)
  .scalar(delta_congruent, "delta_congruent", .Machine$double.eps, 1-.Machine$double.eps)
  .scalar(delta_conflict, "delta_conflict", .Machine$double.eps, 1-.Machine$double.eps)
  if (s_conflict <= s_congruent || delta_conflict >= delta_congruent)
    stop("Need 0 < s_congruent < s_conflict and 0 < delta_conflict < delta_congruent < 1")
  hc <- log((1-delta_congruent)/delta_congruent)
  hd <- log((1-delta_conflict)/delta_conflict)
  b <- (hd-hc)/(log(s_conflict)-log(s_congruent))
  list(a = hc-b*log(s_congruent), b = b,
       s_congruent = s_congruent, s_conflict = s_conflict,
       delta_congruent = delta_congruent, delta_conflict = delta_conflict)
}

cpp_calibrate_normal <- function(historical, n_current, gamma_congruent = 0,
                                 gamma_conflict = 0.223, replicates = 5000,
                                 delta_congruent = 0.99, delta_conflict = 0.001,
                                 seed = 1201) {
  .data_vector(historical, "historical", min_n = 2)
  .scalar(n_current, "n_current", 2, integer = TRUE)
  .scalar(replicates, "replicates", 2, integer = TRUE)
  .scalar(gamma_congruent, "gamma_congruent"); .scalar(gamma_conflict, "gamma_conflict")
  s <- sd(historical)
  if (s <= 0) stop("Historical variance must be positive")
  sims <- .local_seed(seed, {
    lapply(c(gamma_congruent, gamma_conflict), function(gamma)
      replicate(replicates, cpp_ks(historical,
        rnorm(n_current, mean(historical)+gamma, s))))
  })
  ans <- cpp_anchors(median(sims[[1]]), median(sims[[2]]), delta_congruent, delta_conflict)
  c(ans, list(endpoint = "normal", n_current = n_current, m = length(historical),
              replicates = replicates, seed = seed, scaled = TRUE,
              gamma_congruent = gamma_congruent, gamma_conflict = gamma_conflict,
              historical_mean = mean(historical), historical_sd = s))
}

# Require actual probability anchors: no silent interpretation of the paper's
# contradictory binary gamma notation. Zero medians are rejected, not patched.
cpp_calibrate_binary <- function(x0, m, n_current, p_congruent, p_conflict,
                                 replicates = 5000, delta_congruent = 0.99,
                                 delta_conflict = 0.001, seed = 1202) {
  .counts(x0, m, "historical"); .scalar(m, "m", 1, integer = TRUE)
  .scalar(n_current, "n_current", 1, integer = TRUE)
  .scalar(replicates, "replicates", 2, integer = TRUE)
  .scalar(p_congruent, "p_congruent", 0, 1); .scalar(p_conflict, "p_conflict", 0, 1)
  sims <- .local_seed(seed, lapply(c(p_congruent, p_conflict), function(p)
    max(m,n_current)^0.25 * abs(x0/m-rbinom(replicates,n_current,p)/n_current)))
  ans <- cpp_anchors(median(sims[[1]]), median(sims[[2]]), delta_congruent, delta_conflict)
  c(ans, list(endpoint = "binary", n_current = n_current, m = m, x0 = x0,
              replicates = replicates, seed = seed, scaled = TRUE,
              p_congruent = p_congruent, p_conflict = p_conflict,
              provenance = "User-specified probability anchors; not a resolved paper gamma definition"))
}

cpp_binary_posterior <- function(x, n, x0 = 0, m = 0, delta = 0, prior = c(1,1)) {
  .counts(x,n,"current"); .counts(x0,m,"historical"); .scalar(delta,"delta",0,1)
  if (!is.numeric(prior) || length(prior) != 2 || any(!is.finite(prior)) || any(prior <= 0))
    stop("prior must contain two positive Beta shapes")
  shape <- prior + c(x, n-x) + delta*c(x0,m-x0)
  list(distribution = "beta", shape1 = shape[1], shape2 = shape[2], delta = delta,
       mean = shape[1]/sum(shape), variance = prod(shape)/(sum(shape)^2*(sum(shape)+1)))
}

cpp_normal_posterior <- function(current, historical = numeric(), delta = 0,
                                 form = c("derived","printed")) {
  form <- match.arg(form)
  .data_vector(current,"current",min_n=2); .scalar(delta,"delta",0,1)
  if (length(historical)) .data_vector(historical,"historical",min_n=2)
  n <- length(current); m <- length(historical)
  yh <- mean(current); xh <- if (m) mean(historical) else 0
  q <- sum((current-yh)^2) + delta*sum((historical-xh)^2)
  N <- n+delta*m
  q <- q + if (m) delta*m*n/N*(xh-yh)^2 else 0
  if (q <= 0) stop("Posterior scale is zero; degenerate data are unsupported")
  location <- (n*yh+delta*m*xh)/N
  if (form=="printed") {
    if (m) {
      Qprinted <- delta*m*var(historical)+n*var(current)+delta*m*n/N*(xh-yh)^2
      scale <- sqrt(Qprinted/((N-2)*N))
      df <- delta*m-2
    } else {
      Qprinted <- NA_real_
      scale <- var(current)/n
      df <- n-1
    }
    return(list(distribution="student_t",location=location,scale=scale,df=df,
      valid=is.finite(scale)&&scale>0&&is.finite(df)&&df>0,
      weighted_n=N,Q=Qprinted,delta=delta,form=form,
      source="Appendix A.3 printed expression; invalid df is retained, not repaired"))
  }
  list(distribution="student_t", location=location,
       scale=sqrt(q/(N*(N-1))), df=N-1, weighted_n=N, Q=q, delta=delta,
       valid=TRUE,form=form,
       variance_prior="pi(mu,v) proportional to 1/v; optional model-derived formula")
}

.quad_cache <- new.env(parent = emptyenv())
.gauss <- function(nodes) {
  .scalar(nodes,"nodes",8,1024,TRUE)
  key <- as.character(nodes)
  if (!exists(key,envir=.quad_cache,inherits=FALSE)) {
    j <- seq_len(nodes-1); v <- j/sqrt(4*j^2-1)
    A <- matrix(0,nodes,nodes); A[cbind(j,j+1)] <- v; A[cbind(j+1,j)] <- v
    e <- eigen(A,symmetric=TRUE); ord <- order(e$values)
    assign(key,list(u=(e$values[ord]+1)/2,w=e$vectors[1,ord]^2),envir=.quad_cache)
  }
  get(key,envir=.quad_cache,inherits=FALSE)
}

cpp_bbi_binary <- function(test, reference, limits = c(0.8,1.25), nodes = 96,
                            engine = c("adaptive","quadrature")) {
  engine <- match.arg(engine)
  .limits(limits, positive=TRUE)
  a <- test$shape1; b <- test$shape2; c <- reference$shape1; d <- reference$shape2
  if (any(!is.finite(c(a,b,c,d))) || any(c(a,b,c,d)<=0)) stop("Invalid Beta shapes")
  # Integrate over reference posterior probability u, avoiding sharp Beta densities.
  f <- function(u) {
    r <- qbeta(u,c,d)
    pbeta(pmin(1,limits[2]*r),a,b)-pbeta(pmin(1,limits[1]*r),a,b)
  }
  if (engine=="adaptive") {
    primary <- tryCatch(integrate(f,0,1,rel.tol=1e-9,subdivisions=1000)$value,
                        error=function(e) NA_real_)
    if (is.finite(primary)) return(primary)
    # Same probability in two density coordinates, used only if quantile integration fails.
    fr <- function(r) dbeta(r,c,d)*(pbeta(pmin(1,limits[2]*r),a,b)-pbeta(pmin(1,limits[1]*r),a,b))
    ft <- function(t) dbeta(t,a,b)*(pbeta(pmin(1,t/limits[1]),c,d)-pbeta(pmin(1,t/limits[2]),c,d))
    vr <- integrate(fr,0,1,rel.tol=1e-10,abs.tol=1e-11,subdivisions=2000)$value
    vt <- integrate(ft,0,1,rel.tol=1e-10,abs.tol=1e-11,subdivisions=2000)$value
    if (abs(vr-vt)>1e-8) stop("Independent BBI integrations disagree")
    return(vr)
  }
  g <- .gauss(nodes); sum(g$w*f(g$u))
}
.limits <- function(limits,positive=FALSE) {
  if (!is.numeric(limits) || length(limits)!=2 || any(!is.finite(limits)) ||
      limits[1]>=limits[2] || (positive && limits[1]<=0)) stop("Invalid similarity limits")
}

cpp_bbi_normal <- function(test, reference, limits = c(-0.223,0.223), nodes = 96,
                            engine = c("adaptive","quadrature")) {
  engine <- match.arg(engine); .limits(limits)
  for (p in list(test,reference)) if (any(!is.finite(c(p$location,p$scale,p$df))) ||
       p$scale<=0 || p$df<=0) stop("Invalid Student t posterior")
  f <- function(u) {
    r <- reference$location+reference$scale*qt(u,reference$df)
    pt((r+limits[2]-test$location)/test$scale,test$df) -
      pt((r+limits[1]-test$location)/test$scale,test$df)
  }
  if (engine=="adaptive") {
    primary <- tryCatch(integrate(f,0,1,rel.tol=1e-9,subdivisions=1000)$value,
                        error=function(e) NA_real_)
    if (is.finite(primary)) return(primary)
    # The quantile transform can fail near u=0/1 even for ordinary data.
    # Evaluate the same probability over the standardized reference density.
    density_integrand <- function(z) {
      r <- reference$location+reference$scale*z
      dt(z,reference$df)*
        (pt((r+limits[2]-test$location)/test$scale,test$df)-
         pt((r+limits[1]-test$location)/test$scale,test$df))
    }
    cuts <- sort(unique(c(-Inf,0,
      (test$location-reference$location-limits)/reference$scale,Inf)))
    return(sum(vapply(seq_len(length(cuts)-1),function(i)
      integrate(density_integrand,cuts[i],cuts[i+1],rel.tol=1e-9,
                abs.tol=1e-11,subdivisions=1000)$value,numeric(1))))
  }
  g <- .gauss(nodes); sum(g$w*f(g$u))
}

cpp_analyze <- function(historical, reference, test, endpoint = c("normal","binary"),
                        method = "CPP", calibration = NULL,
                        limits = NULL, nodes = 96,
                        engine = c("adaptive","quadrature"),
                        posterior_form = c("derived","printed")) {
  posterior_form <- match.arg(posterior_form)
  endpoint <- match.arg(endpoint); if (!identical(method,"CPP")) stop("Only CPP is supported")
  engine <- match.arg(engine)
  binary <- endpoint=="binary"
  .data_vector(reference,"reference",binary,if(binary)1 else 2)
  .data_vector(test,"test",binary,if(binary)1 else 2)
  {
    .data_vector(historical,"historical",binary,if(binary)1 else 2)
    if (is.null(calibration)) stop("CPP requires prespecified calibration")
    S <- cpp_ks(historical,reference)
    delta <- cpp_weight(S,calibration$a,calibration$b)
  }
  if (binary) {
    ppR <- cpp_binary_posterior(sum(reference),length(reference),sum(historical),length(historical),delta)
    ppT <- cpp_binary_posterior(sum(test),length(test))
    if(is.null(limits)) limits <- c(.8,1.25)
    bbi <- cpp_bbi_binary(ppT,ppR,limits,nodes,engine=engine)
  } else {
    ppR <- cpp_normal_posterior(reference,historical,delta,form=posterior_form)
    ppT <- cpp_normal_posterior(test,form=posterior_form)
    if(is.null(limits)) limits <- c(-.223,.223)
    bbi <- cpp_bbi_normal(ppT,ppR,limits,nodes,engine=engine)
  }
  list(endpoint=endpoint,method=method,S=S,delta=delta,reference=ppR,test=ppT,
       BBI=bbi,limits=limits,nodes=nodes,engine=engine,calibration=calibration,
       posterior_form=posterior_form,status="computed_not_paper_validation")
}
