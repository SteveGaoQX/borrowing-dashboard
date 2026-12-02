"""B12 runs/11: exact operating characteristics of binary PIP on the grid_v1 scenarios.

No simulation: every replicate of grid_v1 is a draw of (x_c, X_h, x_t), with
  x_c ~ Bin(n_c, p_c), X_h = sum of the historical counts (sum of independent binomials), x_t ~ Bin(n_t, p_t),
and PIP's result depends on the data only through these three counts (the informative component is the pooled
historical posterior). So rejection rate, bias and RMSE are exact sums over all (x_c, X_h, x_t), weighted by their
probabilities. X_h values with probability below 1e-12 are dropped (total dropped mass is reported).

PIP as in engines/R/29_engine_pip.R (PIP 1.1):
  informative = Beta(a0 + X_h, b0 + N_h - X_h), a0 = b0 = 1 (the grid's control vague prior)
  weak        = Beta(1, 1) (the engine), or another weak component (see WEAK below)
  p(psi)      = P_m(m(K) <= m(x_c)), m = (1 - psi) BetaBin(inf) + psi BetaBin(weak), exact
  psi         = smallest grid value with p(psi) >= alpha, psi = 1 if none
  posterior   = conjugate update of the mixture; treatment Beta(1 + x_t, 1 + n_t - x_t)
  decision    = P(p_t - p_c > 0 | data) > 0.975 (here exact by quadrature; the engine uses 4000 draws)
  estimate    = posterior mean of p_t - p_c

Usage: python3 exact_oc.py <out.csv> [--part i/k] [config ...]   config = "<alpha>:<weak>", weak as in weak_params();
default: the study grid. --part i/k runs every k-th scenario starting at i (for parallel runs; merge the csv files).
"""
import json, glob, os, sys
import numpy as np
from scipy.special import gammaln, betaln, betainc
from scipy.stats import binom, beta as beta_dist

HERE = os.path.dirname(os.path.abspath(__file__))
SPECS = sorted(glob.glob(os.path.join(HERE, "..", "9", "specs", "*.spec.json")))
PSI_STEP = 0.02
GRID = np.round(np.arange(0, 1 + 1e-9, PSI_STEP), 10)
REL_TOL = 1e-12
MASS_TOL = 1e-12
GL_X, GL_W = np.polynomial.legendre.leggauss(200)


def weak_params(kind, xh, nh):
    """weak component; 'u' = Beta(1, 1); 'c<m>' = centred on the pooled historical rate with prior sample size m"""
    if kind == "u":
        return 1.0, 1.0
    if kind.startswith("c"):
        m = float(kind[1:])
        ph = (1 + xh) / (2 + nh)
        return ph * m, (1 - ph) * m
    raise ValueError(kind)


def lbb(k, n, a, b):
    return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) + betaln(k + a, n - k + b) - betaln(a, b)


def p_curve_all(n, inf, weak):
    """p(psi) for every x in 0..n and every psi on GRID, as engine pip_pvalue_binary: array [psi, x]"""
    k = np.arange(n + 1)
    uniform = weak[0] == 1 and weak[1] == 1
    lI = lbb(k, n, *inf)
    lW = np.full(n + 1, -np.log(n + 1)) if uniform else lbb(k, n, *weak)
    I, W = np.exp(lI), np.exp(lW)
    out = np.empty((len(GRID), n + 1))
    for j, psi in enumerate(GRID):
        m = (1 - psi) * I + psi * W
        for x in range(n + 1):
            if psi == 1:
                le = lW <= lW[x] + REL_TOL
            elif psi == 0:
                le = lI <= lI[x] + REL_TOL
            else:
                if uniform:
                    weq = np.ones(n + 1, bool)
                elif weak[0] == weak[1]:
                    weq = (k == x) | (k == n - x)
                else:
                    weq = k == x
                le = np.where(weq, lI <= lI[x] + REL_TOL, psi * (W - W[x]) + (1 - psi) * (I - I[x]) <= 0)
            out[j, x] = m[le].sum()
    return out


def prob_t_greater(at, bt, a, b):
    """P(Beta(at, bt) > Beta(a, b)) for vectors at, bt (same length) and scalar a, b, by Gauss-Legendre on the
    central 1 - 1e-14 of Beta(a, b)"""
    lo, hi = beta_dist.ppf([1e-15, 1 - 1e-15], a, b)
    p = (hi - lo) / 2 * GL_X + (hi + lo) / 2
    w = (hi - lo) / 2 * GL_W * beta_dist.pdf(p, a, b)
    s = 1 - betainc(at[:, None], bt[:, None], p[None, :])
    return s @ w


def scenario_oc(spec, alpha, weak_kind, prob=0.975):
    nc, nt, pc, pt = spec["n_control"], spec["n_treatment"], spec["p_control"], spec["p_treatment"]
    hist = spec["historical"]
    nh = sum(h["n"] for h in hist)
    fh = np.array([1.0])
    for h in hist:
        fh = np.convolve(fh, binom.pmf(np.arange(h["n"] + 1), h["n"], h["p"]))
    xs_h = np.nonzero(fh > MASS_TOL)[0]
    dropped = 1 - fh[xs_h].sum()
    fc = binom.pmf(np.arange(nc + 1), nc, pc)
    xt = np.arange(nt + 1)
    ft = binom.pmf(xt, nt, pt)
    at, bt = 1 + xt, 1 + nt - xt
    mean_t = at / (at + bt)
    cache = {}
    def pgt_comp(a, b):
        key = (round(a, 12), round(b, 12))
        if key not in cache:
            cache[key] = prob_t_greater(at, bt, a, b)
        return cache[key]
    rej = bias = mse = w_inf = psi_mean = p0_below = 0.0
    true_rd = pt - pc
    for xh in xs_h:
        inf = (1.0 + xh, 1.0 + nh - xh)
        weak = weak_params(weak_kind, xh, nh)
        pcv = p_curve_all(nc, inf, weak)
        for x in range(nc + 1):
            wgt = fh[xh] * fc[x]
            if wgt < 1e-16:
                continue
            ok = np.nonzero(pcv[:, x] >= alpha)[0]
            psi = GRID[ok[0]] if len(ok) else 1.0
            comps = [(1 - psi, inf), (psi, weak)]
            comps = [(wp, c) for wp, c in comps if wp > 0]
            lw = np.array([np.log(wp) + lbb(x, nc, *c) for wp, c in comps])
            wpost = np.exp(lw - lw.max()); wpost /= wpost.sum()
            post = [(c[0] + x, c[1] + nc - x) for _, c in comps]
            mean_c = sum(wq * a / (a + b) for wq, (a, b) in zip(wpost, post))
            pgt = sum(wq * pgt_comp(a, b) for wq, (a, b) in zip(wpost, post))
            est = mean_t - mean_c
            rej += wgt * (ft * (pgt > prob)).sum()
            bias += wgt * (ft * (est - true_rd)).sum()
            mse += wgt * (ft * (est - true_rd) ** 2).sum()
            w_inf += wgt * (1 - psi)
            p0_below += wgt * (pcv[0, x] < alpha)
    tot = fh[xs_h].sum()
    return dict(rejection_rate=rej / tot, bias_rd=bias / tot, rmse_rd=np.sqrt(mse / tot), mean_weight=w_inf / tot,
                share_conflict_flagged=p0_below / tot, dropped_mass=dropped)


DEFAULT_CONFIGS = [f"{a}:{w}" for w in ("u", "c2", "c10") for a in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7)]

if __name__ == "__main__":
    out = sys.argv[1]
    args = sys.argv[2:]
    part = (0, 1)
    if args[:1] == ["--part"]:
        i, k = args[1].split("/"); part = (int(i), int(k)); args = args[2:]
    configs = args or DEFAULT_CONFIGS
    rows = []
    for f in SPECS[part[0]::part[1]]:
        spec = json.load(open(f))
        for cfg in configs:
            a, w = cfg.split(":")
            r = scenario_oc(spec, float(a), w)
            rows.append(dict(scenario=spec["scenario_id"], config_id=f"pip_a{a}_{w}", alpha=float(a), weak=w, **r))
            print(spec["scenario_id"], cfg, f"{r['rejection_rate']:.4f}", flush=True)
    import csv
    with open(out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader(); wr.writerows(rows)
