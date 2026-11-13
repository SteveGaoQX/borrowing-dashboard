.beta_mean_vec <-
function (a, b) 
a/(a + b)
.beta_update <-
function (a, b, x, n) 
{
    a_post <- a + x
    b_post <- b + n - x
    marg <- choose(n, x) * beta(a_post, b_post)/beta(a, b)
    list(a = a_post, b = b_post, marg = marg)
}
.beta_var_vec <-
function (a, b) 
a * b/((a + b)^2 * (a + b + 1))
.combine_oc_results_long_format <-
function (res_list, cal_list) 
{
    preferred_order <- c("NP", "rMAP", "SAM")
    method_names <- preferred_order[preferred_order %in% names(res_list)]
    n_scen <- nrow(res_list[[method_names[1]]])
    out_list <- vector("list", n_scen * length(method_names))
    idx <- 1L
    for (s in seq_len(n_scen)) {
        for (m in method_names) {
            res <- res_list[[m]]
            cal <- cal_list[[m]]
            out_list[[idx]] <- data.frame(Scenarios = s, theta = res$theta[s], 
                theta.t = res$theta.t[s], Methods = m, Cutoffs = cal$cutoff, 
                `Bias of theta` = res$bias[s], `RMSE of theta` = res$rmse[s], 
                Weight = res$mean_weight[s], `Probability of Rejection` = res$reject_prob[s])
            idx <- idx + 1L
        }
    }
    out <- do.call(rbind, out_list)
    rownames(out) <- NULL
    num_cols <- sapply(out, is.numeric)
    num_cols["Scenarios"] <- FALSE
    out[num_cols] <- lapply(out[num_cols], function(x) round(x, 
        4))
    out
}
.control_fixed_update <-
function (if.prior, nf.prior, ybar, n, sigma, weight) 
{
    if (!is.numeric(weight) || length(weight) != 1 || !is.finite(weight) || 
        weight < 0 || weight > 1) {
        stop("`weight` must be a finite scalar in [0, 1].")
    }
    if (!is.numeric(ybar) || length(ybar) != 1 || !is.finite(ybar)) {
        stop("`ybar` must be a finite scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || 
        sigma <= 0) {
        stop("`sigma` must be a positive scalar.")
    }
    inf_mix <- .extract_mixnorm(if.prior)
    nf_mix <- .extract_mixnorm(nf.prior)
    inf_upd <- lapply(seq_len(inf_mix$K), function(k) {
        .normal_update(mu = inf_mix$mu[k], sd = inf_mix$sd[k], 
            ybar = ybar, n = n, sigma = sigma)
    })
    nf_upd <- lapply(seq_len(nf_mix$K), function(k) {
        .normal_update(mu = nf_mix$mu[k], sd = nf_mix$sd[k], 
            ybar = ybar, n = n, sigma = sigma)
    })
    inf_marg <- vapply(inf_upd, `[[`, numeric(1), "marg")
    nf_marg <- vapply(nf_upd, `[[`, numeric(1), "marg")
    prior_w_inf <- weight * inf_mix$w
    prior_w_nf <- (1 - weight) * nf_mix$w
    post_w_unnorm <- c(prior_w_inf * inf_marg, prior_w_nf * nf_marg)
    den <- sum(post_w_unnorm)
    if (!is.finite(den) || den <= 0) {
        stop("Posterior weight normalization failed in `.control_fixed_update()`.")
    }
    post_w <- post_w_unnorm/den
    post_mu <- c(vapply(inf_upd, `[[`, numeric(1), "mean"), vapply(nf_upd, 
        `[[`, numeric(1), "mean"))
    post_var <- c(vapply(inf_upd, `[[`, numeric(1), "var"), vapply(nf_upd, 
        `[[`, numeric(1), "var"))
    list(w = post_w, mu = post_mu, var = post_var, weight = weight)
}
.control_fixed_update_bin <-
function (if.prior, nf.prior, x, n, weight) 
{
    if (!is.numeric(weight) || length(weight) != 1 || !is.finite(weight) || 
        weight < 0 || weight > 1) {
        stop("`weight` must be a finite scalar in [0, 1].")
    }
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || 
        x < 0 || x > n) {
        stop("`x` must be a scalar between 0 and `n`.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    inf_mix <- .extract_mixbeta(if.prior)
    nf_mix <- .extract_mixbeta(nf.prior)
    inf_upd <- lapply(seq_len(inf_mix$K), function(k) {
        .beta_update(inf_mix$a[k], inf_mix$b[k], x = x, n = n)
    })
    nf_upd <- lapply(seq_len(nf_mix$K), function(k) {
        .beta_update(nf_mix$a[k], nf_mix$b[k], x = x, n = n)
    })
    inf_marg <- vapply(inf_upd, `[[`, numeric(1), "marg")
    nf_marg <- vapply(nf_upd, `[[`, numeric(1), "marg")
    prior_w_inf <- weight * inf_mix$w
    prior_w_nf <- (1 - weight) * nf_mix$w
    post_w_unnorm <- c(prior_w_inf * inf_marg, prior_w_nf * nf_marg)
    den <- sum(post_w_unnorm)
    if (!is.finite(den) || den <= 0) {
        stop("Posterior weight normalization failed in `.control_fixed_update_bin()`.")
    }
    post_w <- post_w_unnorm/den
    post_a <- c(vapply(inf_upd, `[[`, numeric(1), "a"), vapply(nf_upd, 
        `[[`, numeric(1), "a"))
    post_b <- c(vapply(inf_upd, `[[`, numeric(1), "b"), vapply(nf_upd, 
        `[[`, numeric(1), "b"))
    list(w = post_w, a = post_a, b = post_b, weight = weight)
}
.control_sam_update <-
function (if.prior, nf.prior, ybar, n, sigma, delta, weight_fun, 
    method.w = "LRT", prior.odds = 1) 
{
    if (!is.function(weight_fun)) {
        stop("`weight_fun` must be a function returning the SAM weight w(ybar).")
    }
    if (!is.numeric(ybar) || length(ybar) != 1 || !is.finite(ybar)) {
        stop("`ybar` must be a finite scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || 
        sigma <= 0) {
        stop("`sigma` must be a positive scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    w_sam <- weight_fun(ybar = ybar, if.prior = if.prior, nf.prior = nf.prior, 
        n = n, sigma = sigma, delta = delta, method.w = method.w, 
        prior.odds = prior.odds)
    if (!is.finite(w_sam) || w_sam < 0 || w_sam > 1) {
        stop("`weight_fun` must return a finite value in [0, 1].")
    }
    inf_mix <- .extract_mixnorm(if.prior)
    nf_mix <- .extract_mixnorm(nf.prior)
    inf_upd <- lapply(seq_len(inf_mix$K), function(k) {
        .normal_update(inf_mix$mu[k], inf_mix$sd[k], ybar = ybar, 
            n = n, sigma = sigma)
    })
    nf_upd <- lapply(seq_len(nf_mix$K), function(k) {
        .normal_update(nf_mix$mu[k], nf_mix$sd[k], ybar = ybar, 
            n = n, sigma = sigma)
    })
    inf_marg <- vapply(inf_upd, `[[`, numeric(1), "marg")
    nf_marg <- vapply(nf_upd, `[[`, numeric(1), "marg")
    prior_w_inf <- w_sam * inf_mix$w
    prior_w_nf <- (1 - w_sam) * nf_mix$w
    post_w_unnorm <- c(prior_w_inf * inf_marg, prior_w_nf * nf_marg)
    den <- sum(post_w_unnorm)
    if (!is.finite(den) || den <= 0) {
        stop("Posterior weight normalization failed in `.control_sam_update()`.")
    }
    post_w <- post_w_unnorm/den
    post_mu <- c(vapply(inf_upd, `[[`, numeric(1), "mean"), vapply(nf_upd, 
        `[[`, numeric(1), "mean"))
    post_var <- c(vapply(inf_upd, `[[`, numeric(1), "var"), vapply(nf_upd, 
        `[[`, numeric(1), "var"))
    list(w = post_w, mu = post_mu, var = post_var, wSAM = w_sam)
}
.control_sam_update_bin <-
function (if.prior, nf.prior, x, n, delta, weight_fun, method.w = "LRT", 
    prior.odds = 1) 
{
    if (!is.function(weight_fun)) {
        stop("`weight_fun` must be a function returning the SAM weight w(x).")
    }
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || 
        x < 0 || x > n) {
        stop("`x` must be a scalar between 0 and `n`.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    w_sam <- weight_fun(x = x, if.prior = if.prior, nf.prior = nf.prior, 
        n = n, delta = delta, method.w = method.w, prior.odds = prior.odds)
    if (!is.finite(w_sam) || w_sam < 0 || w_sam > 1) {
        stop("`weight_fun` must return a finite value in [0, 1].")
    }
    inf_mix <- .extract_mixbeta(if.prior)
    nf_mix <- .extract_mixbeta(nf.prior)
    inf_upd <- lapply(seq_len(inf_mix$K), function(k) {
        .beta_update(inf_mix$a[k], inf_mix$b[k], x = x, n = n)
    })
    nf_upd <- lapply(seq_len(nf_mix$K), function(k) {
        .beta_update(nf_mix$a[k], nf_mix$b[k], x = x, n = n)
    })
    inf_marg <- vapply(inf_upd, `[[`, numeric(1), "marg")
    nf_marg <- vapply(nf_upd, `[[`, numeric(1), "marg")
    prior_w_inf <- w_sam * inf_mix$w
    prior_w_nf <- (1 - w_sam) * nf_mix$w
    post_w_unnorm <- c(prior_w_inf * inf_marg, prior_w_nf * nf_marg)
    den <- sum(post_w_unnorm)
    if (!is.finite(den) || den <= 0) {
        stop("Posterior weight normalization failed in `.control_sam_update_bin()`.")
    }
    post_w <- post_w_unnorm/den
    post_a <- c(vapply(inf_upd, `[[`, numeric(1), "a"), vapply(nf_upd, 
        `[[`, numeric(1), "a"))
    post_b <- c(vapply(inf_upd, `[[`, numeric(1), "b"), vapply(nf_upd, 
        `[[`, numeric(1), "b"))
    list(w = post_w, a = post_a, b = post_b, wSAM = w_sam)
}
.extract_mixbeta <-
function (prior) 
{
    comp <- prior[[1]]
    if (is.null(comp)) {
        stop("`prior[[1]]` is NULL.")
    }
    comp <- as.matrix(comp)
    rn <- rownames(comp)
    if (is.null(rn)) {
        stop("`prior[[1]]` must have row names 'w', 'a', and 'b'.")
    }
    w_idx <- match("w", rn)
    a_idx <- match("a", rn)
    b_idx <- match("b", rn)
    if (any(is.na(c(w_idx, a_idx, b_idx)))) {
        stop("Could not find rows 'w', 'a', 'b' in `prior[[1]]`.")
    }
    w <- as.numeric(comp[w_idx, , drop = TRUE])
    a <- as.numeric(comp[a_idx, , drop = TRUE])
    b <- as.numeric(comp[b_idx, , drop = TRUE])
    keep <- !(is.na(w) | is.na(a) | is.na(b))
    w <- w[keep]
    a <- a[keep]
    b <- b[keep]
    if (length(w) == 0) 
        stop("No mixture components found.")
    if (any(a <= 0) || any(b <= 0)) {
        stop("All beta shape parameters must be positive.")
    }
    w <- w/sum(w)
    list(w = w, a = a, b = b, K = length(w))
}
.extract_mixnorm <-
function (prior) 
{
    comp <- prior[[1]]
    if (is.null(comp)) {
        stop("`prior[[1]]` is NULL.")
    }
    comp <- as.matrix(comp)
    rn <- rownames(comp)
    if (is.null(rn)) {
        stop("`prior[[1]]` must have row names 'w', 'm', and 's'.")
    }
    w_idx <- match("w", rn)
    m_idx <- match("m", rn)
    s_idx <- match("s", rn)
    if (any(is.na(c(w_idx, m_idx, s_idx)))) {
        stop("Could not find rows 'w', 'm', 's' in `prior[[1]]`.")
    }
    w <- as.numeric(comp[w_idx, , drop = TRUE])
    mu <- as.numeric(comp[m_idx, , drop = TRUE])
    sd <- as.numeric(comp[s_idx, , drop = TRUE])
    keep <- !(is.na(w) | is.na(mu) | is.na(sd))
    w <- w[keep]
    mu <- mu[keep]
    sd <- sd[keep]
    if (length(w) == 0) 
        stop("No mixture components found.")
    if (any(sd <= 0)) 
        stop("All component SDs must be positive.")
    w <- w/sum(w)
    list(w = w, mu = mu, sd = sd, K = length(w))
}
.normal_update <-
function (mu, sd, ybar, n, sigma) 
{
    v_prior <- sd^2
    v_lik <- sigma^2/n
    v_post <- 1/(1/v_prior + 1/v_lik)
    m_post <- v_post * (mu/v_prior + ybar/v_lik)
    m_y <- dnorm(ybar, mean = mu, sd = sqrt(v_prior + v_lik))
    list(mean = m_post, var = v_post, marg = m_y)
}
.post_prob_bin_from_posts <-
function (post_t, post_c, margin, rel.tol) 
{
    out <- 0
    for (j in seq_along(post_t$w)) {
        wt_j <- post_t$w[j]
        a_tj <- post_t$a[j]
        b_tj <- post_t$b[j]
        for (k in seq_along(post_c$w)) {
            out <- out + wt_j * post_c$w[k] * .post_prob_pair_bin(a.t = a_tj, 
                b.t = b_tj, a.c = post_c$a[k], b.c = post_c$b[k], 
                margin = margin, rel.tol = rel.tol)
        }
    }
    out
}
.post_prob_pair_bin <-
function (a.t, b.t, a.c, b.c, margin, rel.tol) 
{
    key <- paste(a.t, b.t, a.c, b.c, format(margin, digits = 16), 
        format(rel.tol, digits = 16), sep = "|")
    if (exists(key, envir = .bin_postprob_cache, inherits = FALSE)) {
        return(get(key, envir = .bin_postprob_cache, inherits = FALSE))
    }
    lower <- max(0, margin)
    upper <- 1
    val <- if (lower >= upper) {
        0
    }
    else {
        integrand <- function(pt) {
            pbeta(pt - margin, shape1 = a.c, shape2 = b.c) * 
                dbeta(pt, shape1 = a.t, shape2 = b.t)
        }
        integrate(f = integrand, lower = lower, upper = upper, 
            rel.tol = rel.tol, subdivisions = 200L)$value
    }
    assign(key, val, envir = .bin_postprob_cache)
    val
}
.posterior_mix_update <-
function (prior, ybar, n, sigma) 
{
    mix <- .extract_mixnorm(prior)
    upd <- lapply(seq_len(mix$K), function(j) {
        .normal_update(mix$mu[j], mix$sd[j], ybar = ybar, n = n, 
            sigma = sigma)
    })
    marg <- vapply(upd, `[[`, numeric(1), "marg")
    post_w_unnorm <- mix$w * marg
    den <- sum(post_w_unnorm)
    if (!is.finite(den) || den <= 0) {
        stop("Posterior weight normalization failed in `.posterior_mix_update()`.")
    }
    post_w <- post_w_unnorm/den
    post_mean <- vapply(upd, `[[`, numeric(1), "mean")
    post_var <- vapply(upd, `[[`, numeric(1), "var")
    list(w = post_w, mu = post_mean, var = post_var, marg = marg)
}
.posterior_mixbeta_update <-
function (prior, x, n) 
{
    mix <- .extract_mixbeta(prior)
    upd <- lapply(seq_len(mix$K), function(j) {
        .beta_update(mix$a[j], mix$b[j], x = x, n = n)
    })
    marg <- vapply(upd, `[[`, numeric(1), "marg")
    post_w_unnorm <- mix$w * marg
    den <- sum(post_w_unnorm)
    if (!is.finite(den) || den <= 0) {
        stop("Posterior weight normalization failed in `.posterior_mixbeta_update()`.")
    }
    post_w <- post_w_unnorm/den
    post_a <- vapply(upd, `[[`, numeric(1), "a")
    post_b <- vapply(upd, `[[`, numeric(1), "b")
    list(w = post_w, a = post_a, b = post_b, marg = marg)
}
calibrate_cutoff_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, target = 0.050000000000000003, 
    n.t, n, theta.t = NULL, theta = NULL, delta, method = c("SAM", 
        "rMAP", "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, interval = c(0.5, 
        0.999), rel.tol = 1.0000000000000001e-05, oc_rel.tol = 9.9999999999999995e-07, 
    ...) 
{
    UseMethod("calibrate_cutoff_2arm")
}
calibrate_cutoff_2arm.betaMix <-
function (if.prior, nf.prior, prior.t = nf.prior, target = 0.050000000000000003, 
    n.t, n, theta.t = NULL, theta = NULL, delta, method = c("SAM", 
        "rMAP", "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, interval = c(0.5, 
        0.999), rel.tol = 1.0000000000000001e-05, oc_rel.tol = 1e-08, 
    ...) 
{
    calibrate_cutoff_bin_2arm(if.prior = if.prior, nf.prior = nf.prior, 
        prior.t = prior.t, target = target, n.t = n.t, n = n, 
        theta.t = theta.t, theta = theta, delta = delta, method = method, 
        alternative = alternative, margin = margin, weight_rMAP = weight_rMAP, 
        method.w = method.w, prior.odds = prior.odds, interval = interval, 
        rel.tol = rel.tol, oc_rel.tol = oc_rel.tol)
}
calibrate_cutoff_2arm.default <-
function (if.prior, nf.prior, prior.t = nf.prior, target = 0.050000000000000003, 
    n.t, n, theta.t = NULL, theta = NULL, delta, method = c("SAM", 
        "rMAP", "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, interval = c(0.5, 
        0.999), rel.tol = 1.0000000000000001e-05, oc_rel.tol = 9.9999999999999995e-07, 
    ...) 
{
    stop("Unsupported prior class for `calibrate_cutoff_2arm()`.")
}
calibrate_cutoff_2arm.normMix <-
function (if.prior, nf.prior, prior.t = nf.prior, target = 0.050000000000000003, 
    n.t, n, theta.t = NULL, theta = NULL, delta, method = c("SAM", 
        "rMAP", "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, interval = c(0.5, 
        0.999), rel.tol = 1.0000000000000001e-05, oc_rel.tol = 9.9999999999999995e-07, 
    sigma.t, sigma, n_sd_int = 8, ...) 
{
    if (missing(sigma.t)) {
        stop("`sigma.t` must be provided for continuous endpoints.")
    }
    if (missing(sigma)) {
        stop("`sigma` must be provided for continuous endpoints.")
    }
    calibrate_cutoff_cont_2arm(if.prior = if.prior, nf.prior = nf.prior, 
        prior.t = prior.t, target = target, n.t = n.t, n = n, 
        sigma.t = sigma.t, sigma = sigma, theta.t = theta.t, 
        theta = theta, delta = delta, method = method, alternative = alternative, 
        margin = margin, weight_rMAP = weight_rMAP, method.w = method.w, 
        prior.odds = prior.odds, interval = interval, rel.tol = rel.tol, 
        oc_rel.tol = oc_rel.tol, n_sd_int = n_sd_int)
}
calibrate_cutoff_bin_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, target = 0.050000000000000003, 
    n.t, n, theta.t = NULL, theta = NULL, delta, method = c("SAM", 
        "rMAP", "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, interval = c(0.5, 
        0.999), rel.tol = 1.0000000000000001e-05, oc_rel.tol = 1e-08) 
{
    method <- match.arg(method)
    alternative <- match.arg(alternative)
    if (!is.numeric(target) || length(target) != 1 || !is.finite(target) || 
        target <= 0 || target >= 1) {
        stop("`target` must be a scalar in (0, 1).")
    }
    if (!is.numeric(interval) || length(interval) != 2 || !all(is.finite(interval)) || 
        interval[1] >= interval[2]) {
        stop("`interval` must be an increasing length-2 numeric vector.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    if (!is.numeric(rel.tol) || length(rel.tol) != 1 || !is.finite(rel.tol) || 
        rel.tol <= 0) {
        stop("`rel.tol` must be a positive scalar.")
    }
    if (!is.numeric(oc_rel.tol) || length(oc_rel.tol) != 1 || 
        !is.finite(oc_rel.tol) || oc_rel.tol <= 0) {
        stop("`oc_rel.tol` must be a positive scalar.")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (is.null(theta.t)) 
        theta.t <- summary(if.prior)["mean"]
    if (is.null(theta)) 
        theta <- summary(if.prior)["mean"]
    f <- function(cutoff) {
        out <- eval_scenario_bin_2arm(if.prior = if.prior, nf.prior = nf.prior, 
            prior.t = prior.t, n.t = n.t, n = n, theta.t = theta.t, 
            theta = theta, cutoff = cutoff, delta = delta, method = method, 
            alternative = alternative, margin = margin, weight_rMAP = weight_rMAP, 
            method.w = method.w, prior.odds = prior.odds, rel.tol = oc_rel.tol)
        out$reject_prob - target
    }
    f_lo <- f(interval[1])
    f_hi <- f(interval[2])
    if (!is.finite(f_lo) || !is.finite(f_hi)) {
        stop("Calibration failed because the objective could not be evaluated at the interval endpoints.")
    }
    if (f_lo * f_hi > 0) {
        stop(sprintf("Root not bracketed on [%.3f, %.3f]: f(lower)=%.6f, f(upper)=%.6f", 
            interval[1], interval[2], f_lo, f_hi))
    }
    out <- uniroot(f, interval = interval, tol = rel.tol)
    list(cutoff = out$root, objective = out$f.root, target = target, 
        method = method, alternative = alternative, margin = margin, 
        theta = theta, theta.t = theta.t, interval = interval)
}
calibrate_cutoff_cont_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, target = 0.050000000000000003, 
    n.t, n, sigma.t, sigma, theta.t = NULL, theta = NULL, delta, 
    method = c("SAM", "rMAP", "NP"), alternative = c("greater", 
        "less"), margin = 0, weight_rMAP = 0.5, method.w = "LRT", 
    prior.odds = 1, interval = c(0.5, 0.999), rel.tol = 1.0000000000000001e-05, 
    oc_rel.tol = 9.9999999999999995e-07, n_sd_int = 8) 
{
    method <- match.arg(method)
    alternative <- match.arg(alternative)
    if (!is.numeric(target) || length(target) != 1 || !is.finite(target) || 
        target <= 0 || target >= 1) {
        stop("`target` must be a scalar in (0, 1).")
    }
    if (!is.numeric(interval) || length(interval) != 2 || !all(is.finite(interval)) || 
        interval[1] >= interval[2]) {
        stop("`interval` must be an increasing length-2 numeric vector.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    if (!is.numeric(rel.tol) || length(rel.tol) != 1 || !is.finite(rel.tol) || 
        rel.tol <= 0) {
        stop("`rel.tol` must be a positive scalar.")
    }
    if (!is.numeric(oc_rel.tol) || length(oc_rel.tol) != 1 || 
        !is.finite(oc_rel.tol) || oc_rel.tol <= 0) {
        stop("`oc_rel.tol` must be a positive scalar.")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (is.null(theta.t)) 
        theta.t <- summary(if.prior)["mean"]
    if (is.null(theta)) 
        theta <- summary(if.prior)["mean"]
    f <- function(cutoff) {
        out <- eval_scenario_cont_2arm(if.prior = if.prior, nf.prior = nf.prior, 
            prior.t = prior.t, n.t = n.t, n = n, sigma.t = sigma.t, 
            sigma = sigma, theta.t = theta.t, theta = theta, 
            cutoff = cutoff, delta = delta, method = method, 
            alternative = alternative, margin = margin, weight_rMAP = weight_rMAP, 
            method.w = method.w, prior.odds = prior.odds, rel.tol = oc_rel.tol, 
            n_sd_int = n_sd_int)
        out$reject_prob - target
    }
    f_lo <- f(interval[1])
    f_hi <- f(interval[2])
    if (!is.finite(f_lo) || !is.finite(f_hi)) {
        stop("Calibration failed because the objective could not be evaluated at the interval endpoints.")
    }
    if (f_lo * f_hi > 0) {
        stop(sprintf("Root not bracketed on [%.3f, %.3f]: f(lower)=%.6f, f(upper)=%.6f", 
            interval[1], interval[2], f_lo, f_hi))
    }
    out <- uniroot(f, interval = interval, tol = rel.tol)
    list(cutoff = out$root, objective = out$f.root, target = target, 
        method = method, alternative = alternative, margin = margin, 
        theta = theta, theta.t = theta.t, interval = interval)
}
eval_oc_bin_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, theta, theta.t, 
    n.t, n, delta, method = c("SAM", "rMAP", "NP"), cutoff, alternative = c("greater", 
        "less"), margin = 0, weight_rMAP = 0.5, method.w = "LRT", 
    prior.odds = 1, rel.tol = 1e-08) 
{
    alternative <- match.arg(alternative)
    method <- unique(method)
    valid_methods <- c("SAM", "rMAP", "NP")
    if (!all(method %in% valid_methods)) {
        stop("`method` must be a subset of c(\"SAM\", \"rMAP\", \"NP\").")
    }
    if (!is.numeric(theta) || !is.numeric(theta.t)) {
        stop("`theta` and `theta.t` must be numeric vectors.")
    }
    if (length(theta) != length(theta.t)) {
        stop("`theta` and `theta.t` must have the same length.")
    }
    if (length(theta) == 0) {
        stop("At least one scenario must be provided.")
    }
    if (any(!is.finite(theta)) || any(!is.finite(theta.t))) {
        stop("`theta` and `theta.t` must contain only finite values.")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    resolve_cutoff <- function(method_name, cutoff) {
        if (is.numeric(cutoff) && length(cutoff) == 1) {
            return(cutoff)
        }
        if (is.list(cutoff)) {
            cutoff <- unlist(cutoff, recursive = TRUE, use.names = TRUE)
        }
        if (!is.numeric(cutoff) || is.null(names(cutoff))) {
            stop("`cutoff` must be either a scalar or a named numeric vector/list by method.")
        }
        if (!(method_name %in% names(cutoff))) {
            stop(sprintf("Missing cutoff for method '%s'.", method_name))
        }
        out <- cutoff[[method_name]]
        if (!is.numeric(out) || length(out) != 1 || !is.finite(out)) {
            stop(sprintf("Cutoff for method '%s' must be a finite scalar.", 
                method_name))
        }
        out
    }
    out_list <- vector("list", length(theta) * length(method))
    idx <- 1L
    for (i in seq_along(theta)) {
        for (m in method) {
            cutoff_m <- resolve_cutoff(m, cutoff)
            res <- eval_scenario_bin_2arm(if.prior = if.prior, 
                nf.prior = nf.prior, prior.t = prior.t, n.t = n.t, 
                n = n, theta.t = theta.t[i], theta = theta[i], 
                cutoff = cutoff_m, delta = delta, method = m, 
                alternative = alternative, margin = margin, weight_rMAP = weight_rMAP, 
                method.w = method.w, prior.odds = prior.odds, 
                rel.tol = rel.tol)
            res$scenario <- i
            res <- res[, c("scenario", "theta", "theta.t", "delta_true", 
                "method", "alternative", "cutoff", "margin", 
                "reject_prob", "bias", "rmse", "mean_weight")]
            out_list[[idx]] <- res
            idx <- idx + 1L
        }
    }
    out <- do.call(rbind, out_list)
    rownames(out) <- NULL
    out
}
eval_oc_cont_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, theta, theta.t, 
    n.t, n, sigma.t, sigma, delta, method = c("SAM", "rMAP", 
        "NP"), cutoff, alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, rel.tol = 9.9999999999999995e-07, 
    n_sd_int = 8) 
{
    alternative <- match.arg(alternative)
    method <- unique(method)
    valid_methods <- c("SAM", "rMAP", "NP")
    if (!all(method %in% valid_methods)) {
        stop("`method` must be a subset of c(\"SAM\", \"rMAP\", \"NP\").")
    }
    if (!is.numeric(theta) || !is.numeric(theta.t)) {
        stop("`theta` and `theta.t` must be numeric vectors.")
    }
    if (length(theta) != length(theta.t)) {
        stop("`theta` and `theta.t` must have the same length.")
    }
    if (length(theta) == 0) {
        stop("At least one scenario must be provided.")
    }
    if (any(!is.finite(theta)) || any(!is.finite(theta.t))) {
        stop("`theta` and `theta.t` must contain only finite values.")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    resolve_cutoff <- function(method_name, cutoff) {
        if (is.numeric(cutoff) && length(cutoff) == 1) {
            return(cutoff)
        }
        if (is.list(cutoff)) {
            cutoff <- unlist(cutoff, recursive = TRUE, use.names = TRUE)
        }
        if (!is.numeric(cutoff) || is.null(names(cutoff))) {
            stop("`cutoff` must be either a scalar or a named numeric vector/list by method.")
        }
        if (!(method_name %in% names(cutoff))) {
            stop(sprintf("Missing cutoff for method '%s'.", method_name))
        }
        out <- cutoff[[method_name]]
        if (!is.numeric(out) || length(out) != 1 || !is.finite(out)) {
            stop(sprintf("Cutoff for method '%s' must be a finite scalar.", 
                method_name))
        }
        out
    }
    out_list <- vector("list", length(theta) * length(method))
    idx <- 1L
    for (i in seq_along(theta)) {
        for (m in method) {
            cutoff_m <- resolve_cutoff(m, cutoff)
            res <- eval_scenario_cont_2arm(if.prior = if.prior, 
                nf.prior = nf.prior, prior.t = prior.t, n.t = n.t, 
                n = n, sigma.t = sigma.t, sigma = sigma, theta.t = theta.t[i], 
                theta = theta[i], cutoff = cutoff_m, delta = delta, 
                method = m, alternative = alternative, margin = margin, 
                weight_rMAP = weight_rMAP, method.w = method.w, 
                prior.odds = prior.odds, rel.tol = rel.tol, n_sd_int = n_sd_int)
            res$scenario <- i
            res <- res[, c("scenario", "theta", "theta.t", "delta_true", 
                "method", "alternative", "cutoff", "margin", 
                "reject_prob", "bias", "rmse", "mean_weight")]
            out_list[[idx]] <- res
            idx <- idx + 1L
        }
    }
    out <- do.call(rbind, out_list)
    rownames(out) <- NULL
    out
}
eval_scenario_bin_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, n.t, n, theta.t, 
    theta, cutoff, delta, method = c("SAM", "rMAP", "NP"), alternative = c("greater", 
        "less"), margin = 0, weight_rMAP = 0.5, method.w = "LRT", 
    prior.odds = 1, rel.tol = 1e-08) 
{
    method <- match.arg(method)
    alternative <- match.arg(alternative)
    if (!is.numeric(n.t) || length(n.t) != 1 || !is.finite(n.t) || 
        n.t <= 0) {
        stop("`n.t` must be a positive scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(theta.t) || length(theta.t) != 1 || !is.finite(theta.t) || 
        theta.t < 0 || theta.t > 1) {
        stop("`theta.t` must be a scalar in [0, 1].")
    }
    if (!is.numeric(theta) || length(theta) != 1 || !is.finite(theta) || 
        theta < 0 || theta > 1) {
        stop("`theta` must be a scalar in [0, 1].")
    }
    if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 
        0 || cutoff >= 1) {
        stop("`cutoff` must be a scalar in (0, 1).")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    if (!is.numeric(rel.tol) || length(rel.tol) != 1 || !is.finite(rel.tol) || 
        rel.tol <= 0) {
        stop("`rel.tol` must be a positive scalar.")
    }
    if (method == "rMAP") {
        if (is.null(weight_rMAP) || length(weight_rMAP) != 1 || 
            !is.finite(weight_rMAP) || weight_rMAP < 0 || weight_rMAP > 
            1) {
            stop("`weight_rMAP` must be a scalar in [0, 1] when `method = \"rMAP\"`.")
        }
    }
    if (!exists(".post_prob_bin_from_posts", mode = "function")) {
        stop("Internal helper `.post_prob_bin_from_posts()` not found. Please source `post_summary_bin_2arm.R` first.")
    }
    post_mean_from_control <- function(post_c) {
        mean_comp <- post_c$a/(post_c$a + post_c$b)
        sum(post_c$w * mean_comp)
    }
    weight_fun_eval <- function(x) {
        if (method == "SAM") {
            weight_fun_betamix(x = x, if.prior = if.prior, nf.prior = nf.prior, 
                n = n, delta = delta, method.w = method.w, prior.odds = prior.odds)
        }
        else if (method == "rMAP") {
            weight_rMAP
        }
        else {
            0
        }
    }
    post_t_list <- lapply(0:n.t, function(xt) {
        .posterior_mixbeta_update(prior = prior.t, x = xt, n = n.t)
    })
    post_c_list <- lapply(0:n, function(xc) {
        if (method == "SAM") {
            .control_sam_update_bin(if.prior = if.prior, nf.prior = nf.prior, 
                x = xc, n = n, delta = delta, weight_fun = weight_fun_betamix, 
                method.w = method.w, prior.odds = prior.odds)
        }
        else if (method == "rMAP") {
            .control_fixed_update_bin(if.prior = if.prior, nf.prior = nf.prior, 
                x = xc, n = n, weight = weight_rMAP)
        }
        else {
            .posterior_mixbeta_update(prior = nf.prior, x = xc, 
                n = n)
        }
    })
    post_prob_from_posts <- function(post_t, post_c) {
        if (alternative == "greater") {
            .post_prob_bin_from_posts(post_t = post_t, post_c = post_c, 
                margin = margin, rel.tol = rel.tol)
        }
        else {
            1 - .post_prob_bin_from_posts(post_t = post_t, post_c = post_c, 
                margin = -margin, rel.tol = rel.tol)
        }
    }
    find_xt_boundary <- function(post_c) {
        decision_at <- function(xt) {
            post_prob_from_posts(post_t_list[[xt + 1L]], post_c) > 
                cutoff
        }
        dec_low <- decision_at(0)
        dec_high <- decision_at(n.t)
        if (alternative == "greater") {
            if (dec_low) 
                return(-1L)
            if (!dec_high) 
                return(n.t + 1L)
            lo <- 0L
            hi <- n.t
            while (lo + 1L < hi) {
                mid <- (lo + hi)%/%2L
                if (decision_at(mid)) {
                  hi <- mid
                }
                else {
                  lo <- mid
                }
            }
            hi
        }
        else {
            if (!dec_low) 
                return(-1L)
            if (dec_high) 
                return(n.t + 1L)
            lo <- 0L
            hi <- n.t
            while (lo + 1L < hi) {
                mid <- (lo + hi)%/%2L
                if (decision_at(mid)) {
                  lo <- mid
                }
                else {
                  hi <- mid
                }
            }
            lo
        }
    }
    reject_prob <- 0
    for (x in 0:n) {
        p_x <- dbinom(x, size = n, prob = theta)
        post_c <- post_c_list[[x + 1L]]
        xt_boundary <- find_xt_boundary(post_c)
        pr_reject_given_x <- if (alternative == "greater") {
            if (xt_boundary < 0L) {
                1
            }
            else if (xt_boundary > n.t) {
                0
            }
            else {
                pbinom(xt_boundary - 1L, size = n.t, prob = theta.t, 
                  lower.tail = FALSE)
            }
        }
        else {
            if (xt_boundary < 0L) {
                0
            }
            else if (xt_boundary > n.t) {
                1
            }
            else {
                pbinom(xt_boundary, size = n.t, prob = theta.t, 
                  lower.tail = TRUE)
            }
        }
        reject_prob <- reject_prob + pr_reject_given_x * p_x
    }
    mean_post <- 0
    mean_sq_post <- 0
    mean_weight <- 0
    for (x in 0:n) {
        p_x <- dbinom(x, size = n, prob = theta)
        post_c <- post_c_list[[x + 1L]]
        post_mean_x <- post_mean_from_control(post_c)
        weight_x <- weight_fun_eval(x)
        mean_post <- mean_post + post_mean_x * p_x
        mean_sq_post <- mean_sq_post + post_mean_x^2 * p_x
        mean_weight <- mean_weight + weight_x * p_x
    }
    bias <- mean_post - theta
    rmse <- sqrt(pmax(mean_sq_post - 2 * theta * mean_post + 
        theta^2, 0))
    data.frame(theta = theta, theta.t = theta.t, delta_true = theta.t - 
        theta, method = method, alternative = alternative, cutoff = cutoff, 
        margin = margin, reject_prob = reject_prob, bias = bias, 
        rmse = rmse, mean_weight = mean_weight)
}
eval_scenario_cont_2arm <-
function (if.prior, nf.prior, prior.t = nf.prior, n.t, n, sigma.t, 
    sigma, theta.t, theta, cutoff, delta, method = c("SAM", "rMAP", 
        "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1, rel.tol = 9.9999999999999995e-07, 
    n_sd_int = 8) 
{
    method <- match.arg(method)
    alternative <- match.arg(alternative)
    if (!is.numeric(n.t) || length(n.t) != 1 || !is.finite(n.t) || 
        n.t <= 0) {
        stop("`n.t` must be a positive scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(sigma.t) || length(sigma.t) != 1 || !is.finite(sigma.t) || 
        sigma.t <= 0) {
        stop("`sigma.t` must be a positive scalar.")
    }
    if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || 
        sigma <= 0) {
        stop("`sigma` must be a positive scalar.")
    }
    if (!is.numeric(theta.t) || length(theta.t) != 1 || !is.finite(theta.t)) {
        stop("`theta.t` must be a finite scalar.")
    }
    if (!is.numeric(theta) || length(theta) != 1 || !is.finite(theta)) {
        stop("`theta` must be a finite scalar.")
    }
    if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 
        0 || cutoff >= 1) {
        stop("`cutoff` must be a scalar in (0, 1).")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    if (!is.numeric(rel.tol) || length(rel.tol) != 1 || !is.finite(rel.tol) || 
        rel.tol <= 0) {
        stop("`rel.tol` must be a positive scalar.")
    }
    if (!is.numeric(n_sd_int) || length(n_sd_int) != 1 || !is.finite(n_sd_int) || 
        n_sd_int <= 0) {
        stop("`n_sd_int` must be a positive scalar.")
    }
    if (method == "rMAP") {
        if (is.null(weight_rMAP) || length(weight_rMAP) != 1 || 
            !is.finite(weight_rMAP) || weight_rMAP < 0 || weight_rMAP > 
            1) {
            stop("`weight_rMAP` must be a scalar in [0, 1] when `method = \"rMAP\"`.")
        }
    }
    se_t <- sigma.t/sqrt(n.t)
    se <- sigma/sqrt(n)
    lower_t <- theta.t - n_sd_int * se_t
    upper_t <- theta.t + n_sd_int * se_t
    lower <- theta - n_sd_int * se
    upper <- theta + n_sd_int * se
    post_c_fun <- function(ybar) {
        if (method == "SAM") {
            .control_sam_update(if.prior = if.prior, nf.prior = nf.prior, 
                ybar = ybar, n = n, sigma = sigma, delta = delta, 
                weight_fun = weight_fun_normmix, method.w = method.w, 
                prior.odds = prior.odds)
        }
        else if (method == "rMAP") {
            .control_fixed_update(if.prior = if.prior, nf.prior = nf.prior, 
                ybar = ybar, n = n, sigma = sigma, weight = weight_rMAP)
        }
        else {
            post_c <- .posterior_mix_update(prior = nf.prior, 
                ybar = ybar, n = n, sigma = sigma)
            post_c$weight <- 0
            post_c
        }
    }
    post_mean_fun <- function(ybar) {
        post_c <- post_c_fun(ybar)
        sum(post_c$w * post_c$mu)
    }
    weight_fun_eval <- function(ybar) {
        if (method == "SAM") {
            weight_fun_normmix(ybar = ybar, if.prior = if.prior, 
                nf.prior = nf.prior, n = n, sigma = sigma, delta = delta, 
                method.w = method.w, prior.odds = prior.odds)
        }
        else if (method == "rMAP") {
            weight_rMAP
        }
        else {
            0
        }
    }
    find_ybar_t_cutoff_general <- function(ybar) {
        gfun <- function(ybar_t) {
            ps <- post_summary_cont_2arm(ybar_t = ybar_t, ybar = ybar, 
                if.prior = if.prior, nf.prior = nf.prior, prior.t = prior.t, 
                n.t = n.t, n = n, sigma.t = sigma.t, sigma = sigma, 
                delta = delta, cutoff = cutoff, method = method, 
                alternative = alternative, margin = margin, weight_rMAP = weight_rMAP, 
                method.w = method.w, prior.odds = prior.odds)
            ps$post_prob - cutoff
        }
        gl <- gfun(lower_t)
        gu <- gfun(upper_t)
        if (alternative == "greater") {
            if (gl > 0) 
                return(-Inf)
            if (gu < 0) 
                return(Inf)
        }
        else {
            if (gl < 0) 
                return(-Inf)
            if (gu > 0) 
                return(Inf)
        }
        uniroot(gfun, interval = c(lower_t, upper_t), tol = 1e-08)$root
    }
    reject_integrand <- function(ybar) {
        vapply(ybar, function(x) {
            y_cut <- find_ybar_t_cutoff_general(x)
            pr_reject_given_y <- if (is.infinite(y_cut) && y_cut < 
                0) {
                if (alternative == "greater") 
                  1
                else 0
            }
            else if (is.infinite(y_cut) && y_cut > 0) {
                if (alternative == "greater") 
                  0
                else 1
            }
            else if (alternative == "greater") {
                1 - pnorm(y_cut, mean = theta.t, sd = se_t)
            }
            else {
                pnorm(y_cut, mean = theta.t, sd = se_t)
            }
            pr_reject_given_y * dnorm(x, mean = theta, sd = se)
        }, numeric(1))
    }
    reject_prob <- integrate(f = reject_integrand, lower = lower, 
        upper = upper, rel.tol = rel.tol, subdivisions = 200L)$value
    mean_integrand <- function(ybar) {
        vapply(ybar, function(x) {
            post_mean_fun(x) * dnorm(x, mean = theta, sd = se)
        }, numeric(1))
    }
    mean_sq_integrand <- function(ybar) {
        vapply(ybar, function(x) {
            post_mean_fun(x)^2 * dnorm(x, mean = theta, sd = se)
        }, numeric(1))
    }
    weight_integrand <- function(ybar) {
        vapply(ybar, function(x) {
            weight_fun_eval(x) * dnorm(x, mean = theta, sd = se)
        }, numeric(1))
    }
    mean_post <- integrate(f = mean_integrand, lower = lower, 
        upper = upper, rel.tol = rel.tol, subdivisions = 200L)$value
    mean_sq_post <- integrate(f = mean_sq_integrand, lower = lower, 
        upper = upper, rel.tol = rel.tol, subdivisions = 200L)$value
    mean_weight <- integrate(f = weight_integrand, lower = lower, 
        upper = upper, rel.tol = rel.tol, subdivisions = 200L)$value
    bias <- mean_post - theta
    rmse <- sqrt(pmax(mean_sq_post - 2 * theta * mean_post + 
        theta^2, 0))
    data.frame(theta = theta, theta.t = theta.t, delta_true = theta.t - 
        theta, method = method, alternative = alternative, cutoff = cutoff, 
        margin = margin, reject_prob = reject_prob, bias = bias, 
        rmse = rmse, mean_weight = mean_weight)
}
get_OC <-
function (if.prior, theta.h, method.w, prior.odds, nf.prior, 
    prior.t = nf.prior, delta, n, n.t, target = 0.050000000000000003, 
    if.rMAP = FALSE, weight.rMAP = 0.5, theta, theta.t, alternative = c("greater", 
        "less"), margin = 0, rel.tol = 1.0000000000000001e-05, 
    oc_rel.tol = 9.9999999999999995e-07, interval = c(0.5, 0.999), 
    n_sd_int = 8, ...) 
{
    UseMethod("get_OC")
}
get_OC.betaMix <-
function (if.prior, theta.h, method.w, prior.odds, nf.prior, 
    prior.t = nf.prior, delta, n, n.t, target = 0.050000000000000003, 
    if.rMAP = FALSE, weight.rMAP = 0.5, theta, theta.t, alternative = c("greater", 
        "less"), margin = 0, rel.tol = 1.0000000000000001e-05, 
    oc_rel.tol = 9.9999999999999995e-07, interval = c(0.5, 0.999), 
    n_sd_int = 8, ...) 
{
    alternative <- match.arg(alternative)
    if (length(theta) != length(theta.t)) {
        stop("Theta under control and treatment should be the same length!")
    }
    if (missing(if.prior)) {
        stop("Please input the informative prior!")
    }
    if (missing(n)) {
        stop("Please input the sample size for control arm!")
    }
    if (missing(n.t)) {
        stop("Please input the sample size for treatment arm!")
    }
    if (missing(delta)) {
        stop("Please input clinically significant difference!")
    }
    if (missing(theta.h)) {
        theta.h <- summary(if.prior)["mean"]
    }
    if (missing(method.w)) {
        method.w <- "LRT"
    }
    if (missing(prior.odds)) {
        prior.odds <- 1
    }
    if (missing(nf.prior)) {
        nf.prior <- mixbeta(nf.prior = c(1, 1, 1))
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    theta_cal <- theta[1]
    theta.t_cal <- if (alternative == "greater") {
        theta_cal + margin
    }
    else {
        theta_cal - margin
    }
    if (theta.t_cal < 0 || theta.t_cal > 1) {
        stop("Calibration scenario for binary endpoint is outside [0, 1].")
    }
    cal_list <- list()
    res_list <- list()
    message("Calibrating the posterior probability cutoff for NP prior method ...")
    cal_list$NP <- calibrate_cutoff_bin_2arm(if.prior = if.prior, 
        nf.prior = nf.prior, prior.t = prior.t, target = target, 
        n.t = n.t, n = n, theta.t = theta.t_cal, theta = theta_cal, 
        delta = delta, method = "NP", alternative = alternative, 
        margin = margin, weight_rMAP = NULL, method.w = method.w, 
        prior.odds = prior.odds, interval = interval, rel.tol = rel.tol, 
        oc_rel.tol = oc_rel.tol)
    if (if.rMAP) {
        message("Calibrating the posterior probability cutoff for rMAP prior method ...")
        cal_list$rMAP <- calibrate_cutoff_bin_2arm(if.prior = if.prior, 
            nf.prior = nf.prior, prior.t = prior.t, target = target, 
            n.t = n.t, n = n, theta.t = theta.t_cal, theta = theta_cal, 
            delta = delta, method = "rMAP", alternative = alternative, 
            margin = margin, weight_rMAP = weight.rMAP, method.w = method.w, 
            prior.odds = prior.odds, interval = interval, rel.tol = rel.tol, 
            oc_rel.tol = oc_rel.tol)
    }
    message("Calibrating the posterior probability cutoff for SAM prior method ...")
    cal_list$SAM <- calibrate_cutoff_bin_2arm(if.prior = if.prior, 
        nf.prior = nf.prior, prior.t = prior.t, target = target, 
        n.t = n.t, n = n, theta.t = theta.t_cal, theta = theta_cal, 
        delta = delta, method = "SAM", alternative = alternative, 
        margin = margin, weight_rMAP = NULL, method.w = method.w, 
        prior.odds = prior.odds, interval = interval, rel.tol = rel.tol, 
        oc_rel.tol = oc_rel.tol)
    message("Evaluating operating characteristics for NP prior method ...")
    res_list$NP <- eval_oc_bin_2arm(if.prior = if.prior, nf.prior = nf.prior, 
        prior.t = prior.t, theta = theta, theta.t = theta.t, 
        n.t = n.t, n = n, delta = delta, method = "NP", cutoff = cal_list$NP$cutoff, 
        alternative = alternative, margin = margin, weight_rMAP = NULL, 
        method.w = method.w, prior.odds = prior.odds, rel.tol = oc_rel.tol)
    if (if.rMAP) {
        message("Evaluating operating characteristics for rMAP prior method ...")
        res_list$rMAP <- eval_oc_bin_2arm(if.prior = if.prior, 
            nf.prior = nf.prior, prior.t = prior.t, theta = theta, 
            theta.t = theta.t, n.t = n.t, n = n, delta = delta, 
            method = "rMAP", cutoff = cal_list$rMAP$cutoff, alternative = alternative, 
            margin = margin, weight_rMAP = weight.rMAP, method.w = method.w, 
            prior.odds = prior.odds, rel.tol = oc_rel.tol)
    }
    message("Evaluating operating characteristics for SAM prior method ...")
    res_list$SAM <- eval_oc_bin_2arm(if.prior = if.prior, nf.prior = nf.prior, 
        prior.t = prior.t, theta = theta, theta.t = theta.t, 
        n.t = n.t, n = n, delta = delta, method = "SAM", cutoff = cal_list$SAM$cutoff, 
        alternative = alternative, margin = margin, weight_rMAP = NULL, 
        method.w = method.w, prior.odds = prior.odds, rel.tol = oc_rel.tol)
    .combine_oc_results_long_format(res_list = res_list, cal_list = cal_list)
}
get_OC.default <-
function (if.prior, theta.h, method.w, prior.odds, nf.prior, 
    prior.t = nf.prior, delta, n, n.t, target = 0.050000000000000003, 
    if.rMAP = FALSE, weight.rMAP = 0.5, theta, theta.t, alternative = c("greater", 
        "less"), margin = 0, rel.tol = 1.0000000000000001e-05, 
    oc_rel.tol = 9.9999999999999995e-07, interval = c(0.5, 0.999), 
    n_sd_int = 8, ...) 
{
    "Unknown density"
}
get_OC.normMix <-
function (if.prior, theta.h, method.w, prior.odds, nf.prior, 
    prior.t = nf.prior, delta, n, n.t, target = 0.050000000000000003, 
    if.rMAP = FALSE, weight.rMAP = 0.5, theta, theta.t, alternative = c("greater", 
        "less"), margin = 0, rel.tol = 1.0000000000000001e-05, 
    oc_rel.tol = 9.9999999999999995e-07, interval = c(0.5, 0.999), 
    n_sd_int = 8, ..., sigma) 
{
    alternative <- match.arg(alternative)
    if (length(theta) != length(theta.t)) {
        stop("Theta under control and treatment should be the same length!")
    }
    if (missing(if.prior)) {
        stop("Please input the informative prior!")
    }
    if (missing(n)) {
        stop("Please input the sample size for control arm!")
    }
    if (missing(n.t)) {
        stop("Please input the sample size for treatment arm!")
    }
    if (missing(delta)) {
        stop("Please input clinically significant difference!")
    }
    if (missing(theta.h)) {
        theta.h <- summary(if.prior)["mean"]
    }
    if (missing(method.w)) {
        method.w <- "LRT"
    }
    if (missing(prior.odds)) {
        prior.odds <- 1
    }
    if (missing(sigma)) {
        sigma <- RBesT::sigma(if.prior)
    }
    if (missing(nf.prior)) {
        nf.prior <- mixnorm(nf.prior = c(1, summary(if.prior)["mean"], 
            sigma), param = "ms")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    theta_cal <- theta[1]
    theta.t_cal <- if (alternative == "greater") {
        theta_cal + margin
    }
    else {
        theta_cal - margin
    }
    cal_list <- list()
    res_list <- list()
    message("Calibrating the posterior probability cutoff for NP prior method ...")
    cal_list$NP <- calibrate_cutoff_cont_2arm(if.prior = if.prior, 
        nf.prior = nf.prior, prior.t = prior.t, target = target, 
        n.t = n.t, n = n, sigma.t = sigma, sigma = sigma, theta.t = theta.t_cal, 
        theta = theta_cal, delta = delta, method = "NP", alternative = alternative, 
        margin = margin, weight_rMAP = NULL, method.w = method.w, 
        prior.odds = prior.odds, interval = interval, rel.tol = rel.tol, 
        oc_rel.tol = oc_rel.tol, n_sd_int = n_sd_int)
    if (if.rMAP) {
        message("Calibrating the posterior probability cutoff for rMAP prior method ...")
        cal_list$rMAP <- calibrate_cutoff_cont_2arm(if.prior = if.prior, 
            nf.prior = nf.prior, prior.t = prior.t, target = target, 
            n.t = n.t, n = n, sigma.t = sigma, sigma = sigma, 
            theta.t = theta.t_cal, theta = theta_cal, delta = delta, 
            method = "rMAP", alternative = alternative, margin = margin, 
            weight_rMAP = weight.rMAP, method.w = method.w, prior.odds = prior.odds, 
            interval = interval, rel.tol = rel.tol, oc_rel.tol = oc_rel.tol, 
            n_sd_int = n_sd_int)
    }
    message("Calibrating the posterior probability cutoff for SAM prior method ...")
    cal_list$SAM <- calibrate_cutoff_cont_2arm(if.prior = if.prior, 
        nf.prior = nf.prior, prior.t = prior.t, target = target, 
        n.t = n.t, n = n, sigma.t = sigma, sigma = sigma, theta.t = theta.t_cal, 
        theta = theta_cal, delta = delta, method = "SAM", alternative = alternative, 
        margin = margin, weight_rMAP = NULL, method.w = method.w, 
        prior.odds = prior.odds, interval = interval, rel.tol = rel.tol, 
        oc_rel.tol = oc_rel.tol, n_sd_int = n_sd_int)
    message("Evaluating operating characteristics for NP prior method ...")
    res_list$NP <- eval_oc_cont_2arm(if.prior = if.prior, nf.prior = nf.prior, 
        prior.t = prior.t, theta = theta, theta.t = theta.t, 
        n.t = n.t, n = n, sigma.t = sigma, sigma = sigma, delta = delta, 
        method = "NP", cutoff = cal_list$NP$cutoff, alternative = alternative, 
        margin = margin, weight_rMAP = NULL, method.w = method.w, 
        prior.odds = prior.odds, rel.tol = oc_rel.tol, n_sd_int = n_sd_int)
    if (if.rMAP) {
        message("Evaluating operating characteristics for rMAP prior method ...")
        res_list$rMAP <- eval_oc_cont_2arm(if.prior = if.prior, 
            nf.prior = nf.prior, prior.t = prior.t, theta = theta, 
            theta.t = theta.t, n.t = n.t, n = n, sigma.t = sigma, 
            sigma = sigma, delta = delta, method = "rMAP", cutoff = cal_list$rMAP$cutoff, 
            alternative = alternative, margin = margin, weight_rMAP = weight.rMAP, 
            method.w = method.w, prior.odds = prior.odds, rel.tol = oc_rel.tol, 
            n_sd_int = n_sd_int)
    }
    message("Evaluating operating characteristics for SAM prior method ...")
    res_list$SAM <- eval_oc_cont_2arm(if.prior = if.prior, nf.prior = nf.prior, 
        prior.t = prior.t, theta = theta, theta.t = theta.t, 
        n.t = n.t, n = n, sigma.t = sigma, sigma = sigma, delta = delta, 
        method = "SAM", cutoff = cal_list$SAM$cutoff, alternative = alternative, 
        margin = margin, weight_rMAP = NULL, method.w = method.w, 
        prior.odds = prior.odds, rel.tol = oc_rel.tol, n_sd_int = n_sd_int)
    .combine_oc_results_long_format(res_list = res_list, cal_list = cal_list)
}
is.dlink <-
function (x) 
inherits(x, "dlink")
is.dlink_identity <-
function (x) 
is.dlink(x) & x$name == "identity"
is.mixidentity_link <-
function (mix, l) 
is.dlink_identity(attr(mix, "link"))
mixinvlink <-
function (mix, x) 
attr(mix, "link")$invlink(x)
mixJinv_orig <-
function (mix, x) 
attr(mix, "link")$Jinv_orig(x)
mixlink <-
function (mix, x) 
attr(mix, "link")$link(x)
mixlJinv_link <-
function (mix, l) 
attr(mix, "link")$lJinv_link(l)
mixlJinv_orig <-
function (mix, x) 
attr(mix, "link")$lJinv_orig(x)
post_summary_bin_2arm <-
function (x.t, x, if.prior, nf.prior, prior.t = nf.prior, n.t, 
    n, delta, cutoff, method = c("SAM", "rMAP", "NP"), alternative = c("greater", 
        "less"), margin = 0, weight_rMAP = 0.5, method.w = "LRT", 
    prior.odds = 1, rel.tol = 1e-08) 
{
    method <- match.arg(method)
    alternative <- match.arg(alternative)
    if (!is.numeric(x.t) || length(x.t) != 1 || !is.finite(x.t) || 
        x.t < 0 || x.t > n.t) {
        stop("`x.t` must be a scalar between 0 and `n.t`.")
    }
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || 
        x < 0 || x > n) {
        stop("`x` must be a scalar between 0 and `n`.")
    }
    if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 
        0 || cutoff >= 1) {
        stop("`cutoff` must be a scalar in (0, 1).")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (!is.numeric(n.t) || length(n.t) != 1 || !is.finite(n.t) || 
        n.t <= 0) {
        stop("`n.t` must be a positive scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    if (!is.numeric(rel.tol) || length(rel.tol) != 1 || !is.finite(rel.tol) || 
        rel.tol <= 0) {
        stop("`rel.tol` must be a positive scalar.")
    }
    post_t <- .posterior_mixbeta_update(prior = prior.t, x = x.t, 
        n = n.t)
    if (method == "SAM") {
        post_c <- .control_sam_update_bin(if.prior = if.prior, 
            nf.prior = nf.prior, x = x, n = n, delta = delta, 
            weight_fun = weight_fun_betamix, method.w = method.w, 
            prior.odds = prior.odds)
        weight_used <- post_c$wSAM
    }
    else if (method == "rMAP") {
        if (is.null(weight_rMAP) || length(weight_rMAP) != 1 || 
            !is.finite(weight_rMAP) || weight_rMAP < 0 || weight_rMAP > 
            1) {
            stop("`weight_rMAP` must be a scalar in [0, 1] when `method = \"rMAP\"`.")
        }
        post_c <- .control_fixed_update_bin(if.prior = if.prior, 
            nf.prior = nf.prior, x = x, n = n, weight = weight_rMAP)
        weight_used <- weight_rMAP
    }
    else {
        post_c <- .posterior_mixbeta_update(prior = nf.prior, 
            x = x, n = n)
        weight_used <- 0
    }
    post_prob_greater <- .post_prob_bin_from_posts(post_t = post_t, 
        post_c = post_c, margin = margin, rel.tol = rel.tol)
    post_prob <- if (alternative == "greater") {
        post_prob_greater
    }
    else {
        1 - .post_prob_bin_from_posts(post_t = post_t, post_c = post_c, 
            margin = -margin, rel.tol = rel.tol)
    }
    mean_t <- sum(post_t$w * .beta_mean_vec(post_t$a, post_t$b))
    var_t <- sum(post_t$w * (.beta_var_vec(post_t$a, post_t$b) + 
        .beta_mean_vec(post_t$a, post_t$b)^2)) - mean_t^2
    mean_c <- sum(post_c$w * .beta_mean_vec(post_c$a, post_c$b))
    var_c <- sum(post_c$w * (.beta_var_vec(post_c$a, post_c$b) + 
        .beta_mean_vec(post_c$a, post_c$b)^2)) - mean_c^2
    post_mean <- mean_t - mean_c
    post_var <- var_t + var_c
    list(post_prob = post_prob, post_prob_greater = post_prob_greater, 
        post_mean = post_mean, post_var = post_var, decision = as.numeric(post_prob > 
            cutoff), weight = weight_used, method = method, alternative = alternative, 
        margin = margin, x.t = x.t, x = x)
}
post_summary_cont_2arm <-
function (ybar_t, ybar, if.prior, nf.prior, prior.t = nf.prior, 
    n.t, n, sigma.t, sigma, delta, cutoff, method = c("SAM", 
        "rMAP", "NP"), alternative = c("greater", "less"), margin = 0, 
    weight_rMAP = 0.5, method.w = "LRT", prior.odds = 1) 
{
    method <- match.arg(method)
    alternative <- match.arg(alternative)
    if (!is.numeric(ybar_t) || length(ybar_t) != 1 || !is.finite(ybar_t)) {
        stop("`ybar_t` must be a finite scalar.")
    }
    if (!is.numeric(ybar) || length(ybar) != 1 || !is.finite(ybar)) {
        stop("`ybar` must be a finite scalar.")
    }
    if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 
        0 || cutoff >= 1) {
        stop("`cutoff` must be a scalar in (0, 1).")
    }
    if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || 
        margin < 0) {
        stop("`margin` must be a non-negative scalar.")
    }
    if (!is.numeric(n.t) || length(n.t) != 1 || !is.finite(n.t) || 
        n.t <= 0) {
        stop("`n.t` must be a positive scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(sigma.t) || length(sigma.t) != 1 || !is.finite(sigma.t) || 
        sigma.t <= 0) {
        stop("`sigma.t` must be a positive scalar.")
    }
    if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || 
        sigma <= 0) {
        stop("`sigma` must be a positive scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    post_t <- .posterior_mix_update(prior = prior.t, ybar = ybar_t, 
        n = n.t, sigma = sigma.t)
    if (method == "SAM") {
        post_c <- .control_sam_update(if.prior = if.prior, nf.prior = nf.prior, 
            ybar = ybar, n = n, sigma = sigma, delta = delta, 
            weight_fun = weight_fun_normmix, method.w = method.w, 
            prior.odds = prior.odds)
        weight_used <- post_c$wSAM
    }
    else if (method == "rMAP") {
        if (is.null(weight_rMAP) || length(weight_rMAP) != 1 || 
            !is.finite(weight_rMAP) || weight_rMAP < 0 || weight_rMAP > 
            1) {
            stop("`weight_rMAP` must be a scalar in [0, 1] when `method = \"rMAP\"`.")
        }
        post_c <- .control_fixed_update(if.prior = if.prior, 
            nf.prior = nf.prior, ybar = ybar, n = n, sigma = sigma, 
            weight = weight_rMAP)
        weight_used <- weight_rMAP
    }
    else {
        post_c <- .posterior_mix_update(prior = nf.prior, ybar = ybar, 
            n = n, sigma = sigma)
        weight_used <- 0
    }
    post_prob_from_margin <- function(m) {
        out <- 0
        for (j in seq_along(post_t$w)) {
            for (k in seq_along(post_c$w)) {
                z_jk <- (post_t$mu[j] - post_c$mu[k] - m)/sqrt(post_t$var[j] + 
                  post_c$var[k])
                out <- out + post_t$w[j] * post_c$w[k] * pnorm(z_jk)
            }
        }
        out
    }
    post_prob_greater <- post_prob_from_margin(margin)
    post_prob <- if (alternative == "greater") {
        post_prob_greater
    }
    else {
        1 - post_prob_from_margin(-margin)
    }
    mean_t <- sum(post_t$w * post_t$mu)
    var_t <- sum(post_t$w * (post_t$var + post_t$mu^2)) - mean_t^2
    mean_c <- sum(post_c$w * post_c$mu)
    var_c <- sum(post_c$w * (post_c$var + post_c$mu^2)) - mean_c^2
    post_mean <- mean_t - mean_c
    post_var <- var_t + var_c
    list(post_prob = post_prob, post_prob_greater = post_prob_greater, 
        post_mean = post_mean, post_var = post_var, decision = as.numeric(post_prob > 
            cutoff), weight = weight_used, method = method, alternative = alternative, 
        margin = margin, ybar_t = ybar_t, ybar = ybar)
}
PS_prior <-
function (formula, data, outcome, study, treat, method, distance, 
    ratio, ps.method, trim) 
{
    if (missing(outcome)) {
        stop("Plase input the name of outcome variable.")
    }
    else if (!outcome %in% colnames(data)) {
        stop("The name of outcome variable does not match any column names in the dataset.")
    }
    if (missing(study)) {
        stop("Plase input the name of study indicator.")
    }
    else if (!study %in% colnames(data)) {
        stop("The name of study indicator does not match any column names in the dataset.")
    }
    if (missing(treat)) {
        stop("Plase input the name of treatment indicator.")
    }
    else if (!treat %in% colnames(data)) {
        stop("The name of treatment indicator does not match any column names in the dataset.")
    }
    if (missing(distance)) {
        message("Using default glm method to estimate the propensity score.")
        distance <- "glm"
    }
    if (missing(ps.method)) {
        message("Using default mehtod Weighting to construct PS prior.")
        ps.method <- "Weighting"
    }
    else {
        if (sum(ps.method %in% c("Matching", "Weighting")) == 
            0) {
            stop("Plase input the ps.method as either Weighting or Matching.")
        }
    }
    if (missing(method) & ps.method == "Matching") {
        message("Using default nearest neighbor matching method for propensity score matching.")
        method <- "nearest"
    }
    else if (missing(method)) {
        method <- "nearest"
    }
    if (missing(ratio) & ps.method == "Matching") {
        message("Using default ratio as 1 for propensity score matching.")
        ratio <- 1
    }
    else if (missing(ratio)) {
        ratio <- NULL
    }
    if (missing(trim) & ps.method == "Weighting") {
        message("Using default triming range as [0.1, 0.9].")
        trim <- c(0.10000000000000001, 0.90000000000000002)
    }
    else if (missing(trim)) {
        trim <- c(0.10000000000000001, 0.90000000000000002)
    }
    checkmate::assert_number(trim[1], lower = 0, upper = 1)
    checkmate::assert_number(trim[2], lower = 0, upper = 1)
    outcome_data <- data[, outcome]
    is_binary <- all(outcome_data %in% c(0, 1))
    is_continuous <- is.numeric(outcome_data) && !is_binary
    if (is_binary) {
        out <- PS_prior.beta(formula = formula, data = data, 
            outcome = outcome, study = study, treat = treat, 
            method = method, distance = distance, ratio = ratio, 
            ps.method = ps.method, trim = trim)
    }
    else if (is_continuous) {
        out <- PS_prior.norm(formula = formula, data = data, 
            outcome = outcome, study = study, treat = treat, 
            method = method, distance = distance, ratio = ratio, 
            ps.method = ps.method, trim = trim)
    }
    else {
        stop("Unsupported outcome type. Outcome must be either binary or continuous.")
    }
    return(out)
}
PS_prior.beta <-
function (formula, data, outcome, study, treat, method, distance, 
    ratio, ps.method, trim) 
{
    if (ps.method == "Matching") {
        m.out <- MatchIt::matchit(formula = as.formula(formula), 
            data = data, method = method, distance = distance, 
            ratio = ratio, caliper = 0.20000000000000001)
        out <- match.data(m.out, data = data)
        dat_h <- subset(out, out[, treat] == 0 & out[, study] == 
            0)
        dat_h <- dat_h[, outcome]
        n_h <- length(dat_h)
        x_h <- sum(dat_h)
        if.prior <- RBesT::mixbeta(c(1, x_h, n_h - x_h))
    }
    if (ps.method == "Weighting") {
        m.out <- MatchIt::matchit(formula = as.formula(formula), 
            data = data, distance = distance)
        out <- match.data(m.out, data = data)
        data$distance <- m.out$distance
        data_trimed <- subset(data, data$distance >= trim[1] & 
            data$distance <= trim[2])
        data_trimed <- subset(data_trimed, data_trimed[, study] == 
            0 & data_trimed[, treat] == 0)
        w_alpha <- data_trimed$distance/(1 - data_trimed$distance)
        n_h0 <- ((sum(w_alpha))^2)/(sum((w_alpha)^2))
        w_c <- w_alpha/sum(w_alpha) * n_h0
        x_h0 <- sum(data_trimed[, outcome] * w_c)
        if.prior <- RBesT::mixbeta(c(1, x_h0, n_h0 - x_h0))
    }
    return(if.prior)
}
PS_prior.default <-
function (formula, data, outcome, study, treat, method, distance, 
    ratio, ps.method, trim) 
"Unknown density"
PS_prior.norm <-
function (formula, data, outcome, study, treat, method, distance, 
    ratio, ps.method, trim) 
{
    if (ps.method == "Matching") {
        m.out <- MatchIt::matchit(formula = as.formula(formula), 
            data = data, method = method, distance = distance, 
            ratio = ratio, caliper = 0.20000000000000001)
        out <- match.data(m.out, data = data)
        dat_h <- subset(out, out[, treat] == 0 & out[, study] == 
            0)
        dat_h <- dat_h[, outcome]
        n_h <- length(dat_h)
        x_h <- mean(dat_h)
        if.prior <- RBesT::mixnorm(c(1, x_h, sqrt(var(dat_h)/n_h)), 
            sigma = sqrt(var(dat_h)))
    }
    if (ps.method == "Weighting") {
        m.out <- MatchIt::matchit(formula = as.formula(formula), 
            data = data, distance = distance)
        out <- match.data(m.out, data = data)
        data$distance <- m.out$distance
        data_trimed <- subset(data, data$distance >= trim[1] & 
            data$distance <= trim[2])
        data_trimed <- subset(data_trimed, data_trimed[, study] == 
            0 & data_trimed[, treat] == 0)
        data_trimed <- subset(data_trimed, data_trimed[, study] == 
            0)
        w_alpha <- data_trimed$distance/(1 - data_trimed$distance)
        n_h0 <- ((sum(w_alpha))^2)/(sum((w_alpha)^2))
        w_c <- w_alpha/sum(w_alpha) * n_h0
        x_h0 <- sum(data_trimed[, outcome] * w_c)/sum(w_c)
        var_h0 <- sum((data_trimed[, outcome] - x_h0)^2 * w_c)/(n_h0 - 
            1)
        if.prior <- RBesT::mixnorm(c(1, x_h0, sqrt(var_h0/n_h0)), 
            sigma = sqrt(var_h0))
    }
    return(if.prior)
}
SAM_prior <-
function (if.prior, nf.prior, weight, ...) 
UseMethod("SAM_prior")
SAM_prior.betaMix <-
function (if.prior, nf.prior, weight, ...) 
{
    checkmate::assert_number(weight, lower = 0, upper = 1)
    if (missing(nf.prior)) {
        message("Using default uniform prior as non-informative prior.")
        nf.prior <- RBesT::mixbeta(nf.prior = c(1, 1, 1))
    }
    mixcombine(if.prior, nf.prior, weight = c(weight, 1 - weight))
}
SAM_prior.default <-
function (if.prior, nf.prior, weight, ...) 
"Unknown density"
SAM_prior.gammaMix <-
function (if.prior, nf.prior, weight, ...) 
{
    checkmate::assert_number(weight, lower = 0, upper = 1)
    if (missing(nf.prior)) {
        message(paste("Using default flat gamma prior as non-informative prior"))
        nf.prior <- mixgamma(nf.prior = c(1, 0.001, 0.001), param = "ab", 
            likelihood = "exp")
    }
    mixcombine(if.prior, nf.prior, weight = c(weight, 1 - weight))
}
SAM_prior.normMix <-
function (if.prior, nf.prior, weight, ..., sigma) 
{
    checkmate::assert_number(weight, lower = 0, upper = 1)
    if (missing(sigma)) {
        message("Using default prior reference scale ", RBesT::sigma(if.prior))
        sigma <- RBesT::sigma(if.prior)
    }
    if (missing(nf.prior)) {
        message(paste("Using default unit-information prior as non-informative prior"))
        nf.prior <- mixnorm(nf.prior = c(1, summary(if.prior)["mean"], 
            sigma), param = "ms")
    }
    mixcombine(if.prior, nf.prior, weight = c(weight, 1 - weight))
}
SAM_weight <-
function (if.prior, theta.h, method.w, prior.odds, data, delta, 
    ...) 
UseMethod("SAM_weight")
SAM_weight.betaMix <-
function (if.prior, theta.h, method.w, prior.odds, data, delta, 
    n, r, ...) 
{
    if (!missing(data)) {
        assertthat::assert_that(all(data %in% c(0, 1)))
        r <- sum(data)
        n <- length(data)
    }
    if (!missing(method.w)) {
        assertthat::assert_that(all(method.w %in% c("LRT", "PPR")))
        assertthat::assert_that(length(method.w) == 1)
    }
    if (missing(theta.h)) {
        message("Using the posterior mean from informative prior as the estimate of the treatment effect based on historical data.")
        theta.h <- summary(if.prior)["mean"]
    }
    if (missing(method.w)) {
        message("Using the LRT (Likelihood Ratio Test) as the default method to calculate mixture weight for SAM priors.")
        method.w = "LRT"
    }
    if (method.w == "PPR" & missing(prior.odds)) {
        message("Missing the prior odds, set as 1.")
        prior.odds = 1
    }
    theta_h_hat <- theta.h
    R <- max(dbinom(x = r, size = n, prob = min(theta_h_hat + 
        delta, 0.98999999999999999)), dbinom(x = r, size = n, 
        prob = max(theta_h_hat - delta, 0.01)))
    R <- R/dbinom(x = r, size = n, prob = theta_h_hat)
    if (method.w == "PPR") 
        R = R/prior.odds
    w = 1/(1 + R)
    return(w)
}
SAM_weight.default <-
function (if.prior, theta.h, method.w, prior.odds, data, delta, 
    ...) 
"Unknown distribution"
SAM_weight.gammaMix <-
function (if.prior, theta.h, method.w, prior.odds, data, delta, 
    u, w, ...) 
{
    if (!missing(data)) {
        u <- sum(data[1, ])
        w <- sum(data[2, ])
    }
    else {
        if (missing(u) | missing(w)) {
            stop("Individual or summary data must be given.")
        }
    }
    if (!missing(method.w)) {
        assertthat::assert_that(all(method.w %in% c("LRT", "PPR")))
        assertthat::assert_that(length(method.w) == 1)
    }
    if (missing(theta.h)) {
        message("Using the posterior mean from informative prior as the estimate of the treatment effect based on historical data.")
        theta.h <- summary(if.prior)["mean"]
    }
    if (missing(method.w)) {
        message("Using the LRT (Likelihood Ratio Test) as the default method to calculate mixture weight for SAM priors.")
        method.w = "LRT"
    }
    if (method.w == "PPR" & missing(prior.odds)) {
        message("Missing the prior odds, set as 1.")
        prior.odds = 1
    }
    hazard_h_hat <- theta.h
    R <- max(dgamma(hazard_h_hat + delta, shape = u + 1, rate = w), 
        dgamma(hazard_h_hat - delta, shape = u + 1, rate = w))
    R <- R/dgamma(hazard_h_hat, shape = u + 1, rate = w)
    if (method.w == "PPR") 
        R = R/prior.odds
    w = 1/(1 + R)
    return(w)
}
SAM_weight.normMix <-
function (if.prior, theta.h, method.w, prior.odds, data, delta, 
    m, n, sigma, ...) 
{
    if (!missing(data)) {
        m <- mean(data)
        n <- length(data)
        if (n == 1 & missing(sigma)) {
            stop("Standard deviation in the control arm must be given.")
        }
        else if (n > 1 & missing(sigma)) {
            sigma <- sd(data)
        }
        if_summary <- FALSE
    }
    else {
        if_summary = TRUE
    }
    if (!missing(method.w)) {
        assertthat::assert_that(all(method.w %in% c("LRT", "PPR")))
        assertthat::assert_that(length(method.w) == 1)
    }
    if (missing(theta.h)) {
        message("Using the posterior mean from informative prior as the estimate of the treatment effect based on historical data.")
        theta.h <- summary(if.prior)["mean"]
    }
    if (missing(method.w)) {
        message("Using the LRT (Likelihood Ratio Test) as the default method to calculate mixture weight for SAM priors.")
        method.w = "LRT"
    }
    if (method.w == "PPR" & missing(prior.odds)) {
        message("Missing the prior odds, set as 1.")
        prior.odds = 1
    }
    theta_h_hat <- theta.h
    if (!if_summary) {
        R1 <- sum(dnorm(data, mean = theta_h_hat - delta, sigma, 
            log = T) - dnorm(data, mean = theta_h_hat, sigma, 
            log = T))
        R2 <- sum(dnorm(data, mean = theta_h_hat + delta, sigma, 
            log = T) - dnorm(data, mean = theta_h_hat, sigma, 
            log = T))
        R <- exp(max(R1, R2))
    }
    else {
        R1 <- -1/2 * ((n * delta * (delta - 2 * m + 2 * theta_h_hat))/sigma^2)
        R2 <- -1/2 * ((n * delta * (delta + 2 * m - 2 * theta_h_hat))/sigma^2)
        R <- 1/exp(-max(R1, R2))
    }
    if (method.w == "PPR") 
        R = R/prior.odds
    w = 1/(1 + R)
    return(w)
}
support <-
function (mix) 
UseMethod("support")
support.betaMix <-
function (mix) 
mixlink(mix, c(0, 1))
support.default <-
function (mix) 
"Unknown mixture"
support.gammaMix <-
function (mix) 
mixlink(mix, c(0, Inf))
support.normMix <-
function (mix) 
mixlink(mix, c(-Inf, Inf))
weight_fun_betamix <-
function (x, if.prior, nf.prior, n, delta, method.w = "LRT", 
    prior.odds = 1) 
{
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || 
        x < 0 || x > n) {
        stop("`x` must be a scalar between 0 and `n`.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(delta) || length(delta) != 1 || !is.finite(delta) || 
        delta < 0) {
        stop("`delta` must be a non-negative scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    theta_h <- summary(if.prior)["mean"]
    p1 <- min(theta_h + delta, 0.98999999999999999)
    p2 <- max(theta_h - delta, 0.01)
    num <- max(dbinom(x = x, size = n, prob = p1), dbinom(x = x, 
        size = n, prob = p2))
    den <- dbinom(x = x, size = n, prob = theta_h)
    if (!is.finite(den) || den <= 0) {
        stop("SAM weight calculation failed in `weight_fun_betamix()`.")
    }
    R <- num/den
    if (method.w == "PPR") {
        R <- R/prior.odds
    }
    1/(1 + R)
}
weight_fun_normmix <-
function (ybar, if.prior, nf.prior, n, sigma, delta, method.w = "LRT", 
    prior.odds = 1) 
{
    if (!is.numeric(ybar) || length(ybar) != 1 || !is.finite(ybar)) {
        stop("`ybar` must be a finite scalar.")
    }
    if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || 
        n <= 0) {
        stop("`n` must be a positive scalar.")
    }
    if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || 
        sigma <= 0) {
        stop("`sigma` must be a positive scalar.")
    }
    if (!is.numeric(delta) || length(delta) != 1 || !is.finite(delta) || 
        delta < 0) {
        stop("`delta` must be a non-negative scalar.")
    }
    if (!method.w %in% c("LRT", "PPR")) {
        stop("`method.w` must be either \"LRT\" or \"PPR\".")
    }
    if (!is.numeric(prior.odds) || length(prior.odds) != 1 || 
        !is.finite(prior.odds) || prior.odds <= 0) {
        stop("`prior.odds` must be a positive scalar.")
    }
    theta_h <- summary(if.prior)["mean"]
    R1 <- -0.5 * (n * delta * (delta - 2 * ybar + 2 * theta_h))/sigma^2
    R2 <- -0.5 * (n * delta * (delta + 2 * ybar - 2 * theta_h))/sigma^2
    a <- max(R1, R2)
    if (method.w == "PPR") {
        a <- a - log(prior.odds)
    }
    if (a > 700) {
        return(0)
    }
    1/(1 + exp(a))
}
