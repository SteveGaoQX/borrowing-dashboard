# ----------------------------------------------------------------------------
# EB-rMAP weight grid
# ----------------------------------------------------------------------------
# Given an informative MAP prior and a vague (robustifying) prior, compute
# the empirical-Bayes weight on the vague component that satisfies the
# prior-predictive p-value cutoff `ppp_cut`. The output stores the weight
# for every possible value of the observed outcome, so per-trial lookups
# are O(1) once the grid is built.
#
# Supports two cases:
#   * binary outcome     (map_obj of class "betaMix")
#   * continuous outcome (map_obj of class "normMix"; needs y_range)
#
# Returned object has class "EBrMAP" and field `wdt` (a tibble) with
# columns y, w_eb, ppp_eb. `w_eb` is the weight on the vague component,
# so the implied weight on the informative prior is `1 - w_eb`.

EB_rMAP <- function(map_obj, vague_prior, ppp_cut, n,
                    y_range = NA, nbreak = 100) {

  if (class(map_obj)[1] == "betaMix") {
    assertthat::assert_that(class(vague_prior)[1] == "betaMix",
                            msg = "The vague prior distribution must be Beta.")

    a <- c(vague_prior)[2]
    b <- c(vague_prior)[3]
    for (y in 0:n) {
      w   <- seq(0, 1, 0.01)
      ppp <- rep(NA, length(w))
      for (i in 1:length(w)) {
        rmap      <- RBesT::robustify(map_obj, weight = w[i],
                                      mean = a / (a + b), n = a + b - 1)
        rmap_pred <- RBesT::preddist(rmap, n = n)
        p_lower   <- RBesT::pmix(rmap_pred, y)
        ppp[i]    <- ifelse(p_lower < 0.5, 2 * p_lower, 2 * (1 - p_lower))
      }
      pppdt <- tibble(w, ppp) %>%
        mutate(pass = (ppp >= ppp_cut)) %>%
        filter(pass)
      w_eb   <- ifelse(nrow(pppdt) == 0, 1, min(pppdt$w))
      ppp_eb <- as.numeric(pppdt %>% filter(w == w_eb) %>% select(ppp))

      if (y == 0) {
        wdt <- tibble(y, w_eb, ppp_eb)
      } else {
        wdt <- rbind(wdt, tibble(y, w_eb, ppp_eb))
      }
    }
    out_obj <- list(dist = "beta", n = n, ppp_cut = ppp_cut, wdt = wdt)
    class(out_obj) <- "EBrMAP"
    return(out_obj)
  }

  if (class(map_obj)[1] == "normMix") {
    assertthat::assert_that(class(vague_prior)[1] == "normMix",
                            msg = "The vague prior distribution must be Normal.")
    assertthat::assert_that(!all(is.na(y_range)),
                            msg = "Must specify the lower and upper limits of the observed response.")

    y_vec <- seq(y_range[1], y_range[2], length = nbreak)
    m <- c(vague_prior)[2]
    s <- c(vague_prior)[3]
    for (j in 1:length(y_vec)) {
      y   <- y_vec[j]
      w   <- seq(0, 1, 0.01)
      ppp <- rep(NA, length(w))
      for (i in 1:length(w)) {
        rmap      <- RBesT::robustify(map_obj, weight = w[i],
                                      mean = m, n = 1, sigma = s)
        rmap_pred <- RBesT::preddist(rmap, n = n, sigma = s)
        p_lower   <- RBesT::pmix(rmap_pred, y)
        ppp[i]    <- ifelse(p_lower < 0.5, 2 * p_lower, 2 * (1 - p_lower))
      }
      pppdt <- tibble(w, ppp) %>%
        mutate(pass = (ppp >= ppp_cut)) %>%
        filter(pass)
      w_eb   <- ifelse(nrow(pppdt) == 0, 1, min(pppdt$w))
      ppp_eb <- as.numeric(pppdt %>% filter(w == w_eb) %>% select(ppp))

      if (j == 1) {
        wdt <- tibble(y, w_eb, ppp_eb)
      } else {
        wdt <- rbind(wdt, tibble(y, w_eb, ppp_eb))
      }
    }
    out_obj <- list(dist = "norm", n = n, ppp_cut = ppp_cut, wdt = wdt)
    class(out_obj) <- "EBrMAP"
    return(out_obj)
  }
}


# wEB_robust()
#
# Look up the EB weight for a given observed outcome.
# For "beta": exact match on integer y. For "norm": snap to nearest grid
# point with tolerance of half a step.
wEB_robust <- function(obj, y_obs) {
  if (obj$dist == "norm") {
    y_min <- min(obj$wdt$y)
    y_max <- max(obj$wdt$y)

    # Out-of-range: return weight 1 (full vague)
    if (y_obs < y_min || y_obs > y_max) {
      return(1)
    }

    step    <- diff(obj$wdt$y)[1]
    y_round <- round(y_obs / step) * step

    matches <- tryCatch({
      obj$wdt %>% filter(dplyr::near(y, y_round, tol = step / 2))
    }, error = function(e) {
      # Fallback: minimum absolute error
      obj$wdt %>% mutate(ad = abs(y - y_obs)) %>% filter(ad == min(ad))
    })

    if (nrow(matches) == 0) {
      warning("Observation in range but no exact match; defaulting to weight 1")
      return(1)
    }
    return(matches$w_eb[1])

  } else if (obj$dist %in% c("beta", "gamma")) {
    w <- as.numeric(obj$wdt %>% filter(y == y_obs) %>% select(w_eb))
    return(w)

  } else {
    stop("Unsupported distribution type")
  }
}
