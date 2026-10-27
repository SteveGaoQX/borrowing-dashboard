"""Independent (Python/scipy) reference calculations used to cross-check the R engines."""
from __future__ import annotations

import numpy as np
from scipy.special import betaln
from scipy.stats import beta as beta_dist


def control_counts(ds: dict) -> tuple[int, int, np.ndarray, np.ndarray]:
    xc, nc = ds["current"]["control"]["x"], ds["current"]["control"]["n"]
    xh = np.array([h["x"] for h in ds["historical"]], dtype=float)
    nh = np.array([h["n"] for h in ds["historical"]], dtype=float)
    return xc, nc, xh, nh


def pp_fixed_posterior(ds: dict, a0, prior=(1.0, 1.0)) -> tuple[float, float]:
    xc, nc, xh, nh = control_counts(ds)
    a0 = np.broadcast_to(np.asarray(a0, dtype=float), xh.shape) if xh.size else np.array([])
    a = prior[0] + float(np.sum(a0 * xh)) + xc
    b = prior[1] + float(np.sum(a0 * (nh - xh))) + (nc - xc)
    return a, b


def beta_summary(a: float, b: float, level: float = 0.95) -> dict:
    d = beta_dist(a, b)
    return {"mean": d.mean(), "median": d.median(), "sd": d.std(),
            "lower": d.ppf((1 - level) / 2), "upper": d.ppf(1 - (1 - level) / 2)}


def npp_quadrature(ds: dict, a0_prior=(1.0, 1.0), prior=(1.0, 1.0)) -> dict:
    """Common-a0 normalized power prior for binomial data: p(a0 | D) integrated adaptively over u = logit(a0) with
    scipy.integrate.quad (breakpoints at the Beta prior's quantiles; the Beta mass beyond a0 = 1e-15 and 1 - 1e-15 sits at
    a0 = 0 and 1). An independent check of engines/R/11_engine_npp.R, which integrates the same density on a two-pass grid."""
    from scipy.integrate import quad
    from scipy.special import expit, log_expit, logit
    xc, nc, xh, nh = control_counts(ds)
    sx, sf = xh.sum(), (nh - xh).sum()
    a, b = a0_prior

    def llik(a0):
        return betaln(prior[0] + a0 * sx + xc, prior[1] + a0 * sf + nc - xc) - betaln(prior[0] + a0 * sx, prior[1] + a0 * sf)

    def lu(u):   # Beta(a, b) density of a0 times da0/du
        return a * log_expit(u) + b * log_expit(-u) - betaln(a, b)

    def mom(a0):
        A, B = prior[0] + a0 * sx + xc, prior[1] + a0 * sf + nc - xc
        m = A / (A + B)
        return np.array([1.0, a0, m, A * B / ((A + B) ** 2 * (A + B + 1)) + m * m])

    U = -logit(1e-15)
    br = sorted(set(np.clip([-U, *logit(beta_dist.ppf([1e-10, 1e-4, 0.5, 1 - 1e-4, 1 - 1e-10], a, b)), U], -U, U)))
    scan = np.concatenate([np.linspace(-U, U, 2001), np.linspace(br[1], br[-2], 201)])
    c0 = float(np.max(lu(scan) + llik(expit(scan))))
    tot = np.zeros(4)
    for k in range(4):
        tot[k] = sum(quad(lambda u: np.exp(lu(u) + llik(expit(u)) - c0) * mom(expit(u))[k], lo, hi, epsabs=1e-14, epsrel=1e-11, limit=2000)[0]
                     for lo, hi in zip(br[:-1], br[1:]))
    tails = [(beta_dist.logcdf(1e-15, a, b) + llik(0.0), 0.0), (beta_dist.logsf(1 - 1e-15, a, b) + llik(1.0), 1.0)]
    for lw, a0 in tails:
        tot += np.exp(lw - c0) * mom(a0)
    mean = tot[2] / tot[0]
    return {"a0_mean": float(tot[1] / tot[0]), "pc_mean": float(mean), "pc_sd": float(np.sqrt(tot[3] / tot[0] - mean ** 2))}


def mixture_cdf(q: float, w, a, b) -> float:
    return float(np.sum(w * beta_dist.cdf(q, a, b)))


def mixture_quantile(p: float, w, a, b, tol: float = 1e-10) -> float:
    lo, hi = 0.0, 1.0
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if mixture_cdf(mid, w, a, b) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2
