"""B12 runs/12: exact operating characteristics of continuous PIP (known SD) on the homog3 history of the continuous grid.

The known-SD block of examples/oc_full/continuous_v1 (current_sd "true"): sigma = 10, history 3 x 100 with means
49 / 50 / 51 (SD 10), current n_c = 20 or 50, n_t = 2 n_c, drift s = -1 ... +1 SD (the pooled historical mean is better
than the true current-control mean by s SD; higher is better), effect 0 or 0.4 SD. With known SDs PIP depends on the data
through the two arm means, so the OC are one-dimensional integrals over the control mean (midpoint rule on +-8 SE) with
the treatment mean handled in closed form.

PIP as in engines/R/29_engine_pip.R (engine_pip_normal):
  informative = pooled historical posterior under the control vague prior N(0, 1000^2)
  weak        = the vague prior N(0, 1000^2) (engine), or another weak component (WEAK below)
  p(psi)      = P_m(f(Y) <= f(ybar)), m = psi N(weak, sw^2 + se^2) + (1 - psi) N(inf, si^2 + se^2)   (exact)
  psi         = smallest value on the 0.01 grid with p >= alpha, 1 if none
  decision    = P(mu_t - mu_c > 0 | data) > 0.975; treatment prior N(0, 1000^2)

Usage: python3 exact_oc_normal.py <out.csv> [--part i/k] [config ...]   config = "<alpha>:<weak>"
Rows are appended as they finish; rerunning with the same arguments resumes.
"""
import csv, os, sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm

SIGMA, HIST_MEANS, HIST_N = 10.0, (49.0, 50.0, 51.0), 100
VAGUE = (0.0, 1000.0)
PSI = np.round(np.arange(0, 1 + 1e-9, 0.01), 10)
N_GRID = 801


def pooled_informative():
    prec = sum(HIST_N / SIGMA ** 2 for _ in HIST_MEANS) + 1 / VAGUE[1] ** 2
    mean = (sum(HIST_N * m / SIGMA ** 2 for m in HIST_MEANS) + VAGUE[0] / VAGUE[1] ** 2) / prec
    return mean, 1 / np.sqrt(prec)


INF = pooled_informative()


def weak_params(kind):
    """'v' = the vague prior N(0, 1000^2) (engine); 'h<k>' = N(pooled historical mean, (k sigma)^2)"""
    if kind == "v":
        return VAGUE
    if kind.startswith("h"):
        return INF[0], float(kind[1:]) * SIGMA
    raise ValueError(kind)


class PCurve:
    """p(psi, ybar) for one (inf, weak, se), exact: roots of f(y) = f(ybar) and the mixture CDF between them"""
    def __init__(self, inf, weak, se):
        self.si, self.sw = np.hypot(inf[1], se), np.hypot(weak[1], se)
        self.mi, self.mw = inf[0], weak[0]
        lo = min(self.mw - 12 * self.sw, self.mi - 12 * self.si); hi = max(self.mw + 12 * self.sw, self.mi + 12 * self.si)
        self.y = np.unique(np.concatenate([np.linspace(lo, hi, 20001), np.linspace(self.mi - 12 * self.si, self.mi + 12 * self.si, 20001)]))
        self.fi_y, self.fw_y = norm.pdf(self.y, self.mi, self.si), norm.pdf(self.y, self.mw, self.sw)

    def f(self, y, psi):
        return psi * norm.pdf(y, self.mw, self.sw) + (1 - psi) * norm.pdf(y, self.mi, self.si)

    def F(self, y, psi):
        return psi * norm.cdf(y, self.mw, self.sw) + (1 - psi) * norm.cdf(y, self.mi, self.si)

    def p(self, ybar, psi):
        return self.p_vec(np.array([ybar]), psi)[0]

    def fp(self, y, psi):
        return -(psi * norm.pdf(y, self.mw, self.sw) * (y - self.mw) / self.sw ** 2 +
                 (1 - psi) * norm.pdf(y, self.mi, self.si) * (y - self.mi) / self.si ** 2)

    def p_vec(self, ybar, psi, chunk=64):
        """p for a vector of ybar at one psi: crossings of f(y) = f(ybar) on the grid, linear interpolation, then
        Newton steps on the analytic f; the mass where f > f(ybar) lies between consecutive pairs of roots"""
        out = np.empty(len(ybar))
        fy = psi * self.fw_y + (1 - psi) * self.fi_y
        for c0 in range(0, len(ybar), chunk):
            yb = ybar[c0:c0 + chunk]
            f0 = self.f(yb, psi)
            G = fy[None, :] - f0[:, None]
            r, j = np.nonzero(G[:, 1:] * G[:, :-1] < 0)
            g0, g1 = G[r, j], G[r, j + 1]
            x = self.y[j] + (self.y[j + 1] - self.y[j]) * g0 / (g0 - g1)
            for _ in range(6):
                d = self.fp(x, psi)
                step = np.where(d != 0, (self.f(x, psi) - f0[r]) / np.where(d != 0, d, 1), 0)
                x = np.clip(x - step, self.y[j], self.y[j + 1])
            for i in range(len(yb)):
                if f0[i] == 0:
                    out[c0 + i] = 0.0; continue
                xs = np.sort(x[r == i])
                fi = self.F(xs, psi)
                above = sum(fi[2 * k + 1] - fi[2 * k] for k in range(len(fi) // 2))
                out[c0 + i] = max(0.0, min(1.0, 1 - above))
        return out


def update(prior, ybar, se):
    m0, s0 = prior
    prec = 1 / s0 ** 2 + 1 / se ** 2
    return (m0 / s0 ** 2 + ybar / se ** 2) / prec, 1 / np.sqrt(prec)


def scenario_oc(nc, drift, effect, alpha, weak_kind, prob=0.975, n_grid=N_GRID):
    nt = 2 * nc
    se_c, se_t = SIGMA / np.sqrt(nc), SIGMA / np.sqrt(nt)
    mu_c = INF_ANCHOR - drift * SIGMA          # the pooled historical mean is better by `drift` SD
    mu_t = mu_c + effect * SIGMA
    weak = weak_params(weak_kind)
    pc = PCurve(INF, weak, se_c)
    # treatment posterior mean is a + b ybar_t, sd s_t
    prec_t = 1 / VAGUE[1] ** 2 + 1 / se_t ** 2
    b_t, a_t, s_t = (1 / se_t ** 2) / prec_t, (VAGUE[0] / VAGUE[1] ** 2) / prec_t, 1 / np.sqrt(prec_t)
    z = np.linspace(-8, 8, n_grid)
    w = norm.pdf(z); w /= w.sum()
    yc_all = mu_c + z * se_c
    psi_all = np.ones(len(z)); p0_all = None; todo = np.arange(len(z))
    for s in PSI:
        pv = pc.p_vec(yc_all[todo], s)
        if p0_all is None:
            p0_all = pv.copy()
        ok = pv >= alpha
        psi_all[todo[ok]] = s
        todo = todo[~ok]
        if len(todo) == 0:
            break
    rej = bias = mse = w_inf = flagged = 0.0
    for yc, wi, psi, p0 in zip(yc_all, w, psi_all, p0_all):
        comps = [(1 - psi, INF), (psi, weak)]
        comps = [(q, c) for q, c in comps if q > 0]
        lw = np.array([np.log(q) + norm.logpdf(yc, c[0], np.hypot(c[1], se_c)) for q, c in comps])
        wp = np.exp(lw - lw.max()); wp /= wp.sum()
        post = [update(c, yc, se_c) for _, c in comps]
        mean_c = sum(q * m for q, (m, _) in zip(wp, post))

        def prob_gt(m_t):
            return sum(q * norm.cdf((m_t - m) / np.hypot(s_t, sd)) for q, (m, sd) in zip(wp, post))
        lo, hi = mean_c - 50 * SIGMA, mean_c + 50 * SIGMA
        mt_star = brentq(lambda m: prob_gt(m) - prob, lo, hi, xtol=1e-10)
        yt_star = (mt_star - a_t) / b_t
        rej += wi * norm.sf((yt_star - mu_t) / se_t)
        e_est = a_t + b_t * mu_t - mean_c
        bias += wi * (e_est - (mu_t - mu_c))
        mse += wi * ((b_t * se_t) ** 2 + (e_est - (mu_t - mu_c)) ** 2)
        w_inf += wi * (1 - psi)
        flagged += wi * (p0 < alpha)
    return dict(rejection_rate=rej, bias=bias, rmse=np.sqrt(mse), mean_weight=w_inf, share_conflict_flagged=flagged)


INF_ANCHOR = 50.0
DRIFTS = (-1, -0.75, -0.5, -0.375, -0.25, -0.125, 0, 0.125, 0.25, 0.375, 0.5, 0.75, 1)
DEFAULT_CONFIGS = [f"{a}:{w}" for w in ("v", "h10", "h2", "h1") for a in (0.05, 0.2, 0.5, 0.7)]

if __name__ == "__main__":
    out = sys.argv[1]; args = sys.argv[2:]; part = (0, 1)
    if args[:1] == ["--part"]:
        i, k = args[1].split("/"); part = (int(i), int(k)); args = args[2:]
    configs = args or DEFAULT_CONFIGS
    cells = [(nc, d, e) for nc in (20, 50) for e in (0.0, 0.4) for d in DRIFTS]
    fields = ["n_control", "drift_sd", "effect_sd", "config_id", "alpha", "weak", "rejection_rate", "bias", "rmse",
              "mean_weight", "share_conflict_flagged"]
    done = set()
    if os.path.exists(out):          # resume: rows already written are kept
        done = {(int(r["n_control"]), float(r["drift_sd"]), float(r["effect_sd"]), r["config_id"]) for r in csv.DictReader(open(out))}
    else:
        with open(out, "w", newline="") as f:
            csv.DictWriter(f, fieldnames=fields).writeheader()
    for nc, d, e in cells[part[0]::part[1]]:
        for cfg in configs:
            a, wk = cfg.split(":")
            cid = f"pip_a{a}_{wk}"
            if (nc, float(d), float(e), cid) in done:
                continue
            r = scenario_oc(nc, d, e, float(a), wk)
            with open(out, "a", newline="") as f:
                csv.DictWriter(f, fieldnames=fields).writerow(dict(n_control=nc, drift_sd=d, effect_sd=e, config_id=cid, alpha=float(a), weak=wk, **r))
            print(nc, d, e, cfg, f"{r['rejection_rate']:.4f}", flush=True)
