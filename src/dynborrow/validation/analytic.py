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


def npp_quadrature(ds: dict, a0_prior=(1.0, 1.0), prior=(1.0, 1.0), grid_size: int = 2001) -> dict:
    """Common-a0 normalized power prior for binomial data by midpoint quadrature. Mirrors engines/R/11_engine_npp.R."""
    xc, nc, xh, nh = control_counts(ds)
    sx, sf = xh.sum(), (nh - xh).sum()
    g = (np.arange(1, grid_size + 1) - 0.5) / grid_size
    lp = beta_dist(*a0_prior).logpdf(g) + betaln(prior[0] + g * sx + xc, prior[1] + g * sf + nc - xc) - betaln(prior[0] + g * sx, prior[1] + g * sf)
    w = np.exp(lp - lp.max()); w /= w.sum()
    a_i = prior[0] + g * sx + xc
    b_i = prior[1] + g * sf + nc - xc
    m_i = a_i / (a_i + b_i)
    v_i = a_i * b_i / ((a_i + b_i) ** 2 * (a_i + b_i + 1))
    mean = float(np.sum(w * m_i))
    var = float(np.sum(w * (v_i + m_i**2)) - mean**2)
    return {"a0_mean": float(np.sum(w * g)), "pc_mean": mean, "pc_sd": float(np.sqrt(var)), "weights": w, "a": a_i, "b": b_i}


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
