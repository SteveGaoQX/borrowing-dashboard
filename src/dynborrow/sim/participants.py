"""Synthetic participant-level data (current treatment, current control, external control) with known truth.

Covariates: x1, x2 continuous (normal), x3, x4 binary. Outcome model (same in every source unless `outcome_drift`):

    logit P(Y = 1) = b0 + b1 x1 + b2 x2 + b3 x3 + b4 x4 + gamma * treatment + drift * external

Covariate imbalance moves the external covariate distribution (`ext_shift`, in current-trial SD units for x1, x2 and on
the logit scale for the prevalence of x3, x4); poor overlap combines a large shift with a smaller external spread
(`ext_scale`). `outcome_drift` is an outcome difference that no covariate explains, so no PS method can remove it.

Truth is the marginal response rate over the *current-trial* covariate distribution, computed by Gauss-Hermite
quadrature (exact to ~1e-12 for these smooth integrands), not by Monte Carlo. It is stored under provenance.truth and
is never shown to the agent.

Continuous outcome (`outcome="continuous"`, docs/design/CONTINUOUS_ENDPOINT.md): the same linear predictor is the mean,

    Y = b0 + b1 x1 + b2 x2 + b3 x3 + b4 x4 + gamma * treatment + drift * external + e,   e ~ N(0, sigma_e^2),

so the marginal means are closed-form (b0 + beta'E[x] + offsets) and the dataset reports n, mean and sd per arm.

Units of `ext_shift` (unchanged since the first version, stated here because it was found confusing): the external means of
x1 and x2 move by ext_shift current-trial SDs; the external prevalences of x3 and x4 move by ext_shift on the LOGIT scale
(prevalence 0.4 with ext_shift 0.5 becomes expit(logit(0.4) + 0.5) = 0.524). `outcome_drift` is on the linear predictor:
the logit scale for a binary outcome, outcome units for a continuous one.

Fair-start benchmark, participant-level track (docs/design/BENCHMARK_TRACK_P.md): `BenchmarkScenario` adds a hidden fifth
covariate (drawn, used in the outcome model, never written to the dataset), a drift whose size varies with x1, a
treatment-effect modifier, two external covariate distributions that make the true propensity score nonlinear in the
observed covariates, the residual drift d of the population (stored as truth) and the realized history's sampling error.
A BenchmarkScenario's true marginal rates must lie in FEASIBLE_RATE (binary; check_scenario_feasible applies the same
check to any scenario on request); nothing is clipped. Existing scenarios are `ParticipantScenario` instances and keep
their code path, random-number stream and truth exactly (no new check on that path either).
"""
from __future__ import annotations

import datetime as dt
import json
from dataclasses import asdict, dataclass, field, fields, replace
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.polynomial.hermite_e import hermegauss

COVARIATES = ["x1", "x2", "x3", "x4"]
HIDDEN = "x5"                       # the hidden covariate of BenchmarkScenario; never in a dataset handed to methods
FEASIBLE_RATE = (0.02, 0.98)        # declared design domain for every true marginal rate (binary); a restriction, not mathematics


def expit(z):
    return 1.0 / (1.0 + np.exp(-z))


def logit(p):
    return np.log(p / (1.0 - p))


@dataclass
class CovariateDist:
    mean: tuple[float, float] = (0.0, 0.0)  # x1, x2
    sd: tuple[float, float] = (1.0, 1.0)
    prev: tuple[float, float] = (0.4, 0.5)  # P(x3 = 1), P(x4 = 1)


@dataclass
class ParticipantScenario:
    """Participant-level scenario. ext_shift: external x1, x2 means + ext_shift current SDs; external x3, x4 prevalences
    + ext_shift on the logit scale. ext_scale multiplies the external SDs of x1, x2. outcome_drift: added to the external
    linear predictor (logit scale for binary, outcome units for continuous)."""
    n_treatment: int = 100
    n_control: int = 50
    n_external: int = 300
    b0: float = -0.85
    beta: tuple[float, float, float, float] = (0.6, -0.4, 0.5, 0.3)
    gamma: float = 0.7  # treatment effect on the logit scale
    ext_shift: float = 0.0
    ext_scale: float = 1.0
    outcome_drift: float = 0.0
    current: CovariateDist = field(default_factory=CovariateDist)
    outcome: str = "binary"  # or "continuous": identity link with residual SD sigma_e
    sigma_e: float = 1.0

    def external(self) -> CovariateDist:
        c = self.current
        mean = tuple(m + self.ext_shift * s for m, s in zip(c.mean, c.sd))
        sd = tuple(s * self.ext_scale for s in c.sd)
        prev = tuple(float(expit(logit(p) + self.ext_shift)) for p in c.prev)
        return CovariateDist(mean=mean, sd=sd, prev=prev)


def marginal_rate(dist: CovariateDist, b0: float, beta, offset: float = 0.0, n_nodes: int = 60) -> float:
    """E[expit(b0 + beta'x + offset)] over independent x1, x2 ~ N, x3, x4 ~ Bernoulli (Gauss-Hermite in x1, x2)."""
    z, w = hermegauss(n_nodes)
    w = w / w.sum()  # weights of the standard normal
    x1 = dist.mean[0] + dist.sd[0] * z
    x2 = dist.mean[1] + dist.sd[1] * z
    lin12 = beta[0] * x1[:, None] + beta[1] * x2[None, :]
    ww = w[:, None] * w[None, :]
    total = 0.0
    for x3, x4 in product((0, 1), (0, 1)):
        pb = (dist.prev[0] if x3 else 1 - dist.prev[0]) * (dist.prev[1] if x4 else 1 - dist.prev[1])
        total += pb * float(np.sum(ww * expit(b0 + lin12 + beta[2] * x3 + beta[3] * x4 + offset)))
    return total


def marginal_mean(dist: CovariateDist, b0: float, beta, offset: float = 0.0) -> float:
    """E[b0 + beta'x + offset]: exact, the continuous outcome model is linear in the covariates."""
    return b0 + beta[0] * dist.mean[0] + beta[1] * dist.mean[1] + beta[2] * dist.prev[0] + beta[3] * dist.prev[1] + offset


def scenario_truth(sc: ParticipantScenario) -> dict:
    if isinstance(sc, BenchmarkScenario):
        return benchmark_truth(sc)
    if sc.outcome == "continuous":
        mc = marginal_mean(sc.current, sc.b0, sc.beta)
        mt = marginal_mean(sc.current, sc.b0, sc.beta, offset=sc.gamma)
        me = marginal_mean(sc.external(), sc.b0, sc.beta, offset=sc.outcome_drift)
        return {"mean_control": mc, "mean_treatment": mt, "mean_difference": mt - mc, "historical_mean": [me], "sigma": sc.sigma_e,
                "estimand": "marginal outcome means over the current-trial covariate distribution",
                "method": "closed form (outcome model linear in the covariates); sigma is the residual SD"}
    pc = marginal_rate(sc.current, sc.b0, sc.beta)
    pt = marginal_rate(sc.current, sc.b0, sc.beta, offset=sc.gamma)
    pe = marginal_rate(sc.external(), sc.b0, sc.beta, offset=sc.outcome_drift)
    return {"p_control": pc, "p_treatment": pt, "risk_difference": pt - pc, "historical_p": [pe],
            "estimand": "marginal response rates over the current-trial covariate distribution",
            "method": "Gauss-Hermite quadrature (60 x 60 nodes) over x1, x2; exact sum over x3, x4"}


def _draw(rng: np.random.Generator, dist: CovariateDist, n: int) -> pd.DataFrame:
    return pd.DataFrame({
        "x1": rng.normal(dist.mean[0], dist.sd[0], n),
        "x2": rng.normal(dist.mean[1], dist.sd[1], n),
        "x3": rng.binomial(1, dist.prev[0], n),
        "x4": rng.binomial(1, dist.prev[1], n),
    })


def simulate_participants(sc: ParticipantScenario, seed: int, external_study_id: str = "EXT1", include_hidden: bool = False) -> pd.DataFrame:
    """Records of one replicate. include_hidden (BenchmarkScenario with a hidden covariate only) keeps the column x5, for
    tests and oracle diagnostics; datasets and replicates handed to methods never contain it."""
    if isinstance(sc, BenchmarkScenario):
        return _simulate_benchmark(sc, seed, external_study_id, include_hidden)
    rng = np.random.default_rng(seed)
    parts = []
    for source, arm, n, dist in (("current", "treatment", sc.n_treatment, sc.current),
                                 ("current", "control", sc.n_control, sc.current),
                                 ("historical", "control", sc.n_external, sc.external())):
        d = _draw(rng, dist, n)
        lin = sc.b0 + d[COVARIATES].to_numpy() @ np.asarray(sc.beta)
        lin = lin + (sc.gamma if arm == "treatment" else 0.0) + (sc.outcome_drift if source == "historical" else 0.0)
        if sc.outcome == "continuous":
            d["outcome"] = (lin + rng.normal(0.0, sc.sigma_e, n)).round(6)
        else:
            d["outcome"] = rng.binomial(1, expit(lin))
        d.insert(0, "arm", arm)
        d.insert(0, "study", "CURRENT" if source == "current" else external_study_id)
        d.insert(0, "source", source)
        parts.append(d)
    df = pd.concat(parts, ignore_index=True)
    df.insert(0, "id", [f"P{i + 1:05d}" for i in range(len(df))])
    df["x1"] = df["x1"].round(6)
    df["x2"] = df["x2"].round(6)
    return df


def make_participant_dataset(dataset_id: str, seed: int, sc: ParticipantScenario, out_dir: Path, scenario: str = "",
                             title: str = "", external_study_id: str = "EXT1") -> dict:
    """Write <dataset_id>.participants.csv and <dataset_id>.json into out_dir; return the dataset dict.

    The aggregate counts (binary) or n, mean and sd (continuous) in the JSON are computed from the CSV, so the two views
    cannot disagree.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    df = simulate_participants(sc, seed, external_study_id)   # never the hidden covariate
    assert HIDDEN not in df.columns
    csv_name = f"{dataset_id}.participants.csv"
    df.to_csv(out_dir / csv_name, index=False)

    cont = sc.outcome == "continuous"

    def summary(s: pd.DataFrame) -> dict:
        if cont:
            return {"n": len(s), "mean": float(s.outcome.mean()), "sd": float(s.outcome.std(ddof=1))}
        return {"n": len(s), "x": int(s.outcome.sum())}

    def arm(source: str, arm: str) -> dict:
        return summary(df[(df.source == source) & (df.arm == arm)])

    endpoint = ({"type": "continuous", "name": "outcome score", "definition": "synthetic continuous outcome (higher is better)", "direction": "higher_is_better"}
                if cont else {"type": "binary", "name": "response", "definition": "synthetic binary response", "direction": "higher_is_better"})
    ds = {
        "schema_version": "0.1", "dataset_id": dataset_id, "title": title or dataset_id,
        "endpoint": endpoint,
        "design": {"arms": 2, "randomized": True},
        "current": {"treatment": arm("current", "treatment"), "control": arm("current", "control")},
        "historical": [{"study_id": external_study_id, "arm": "control", **summary(df[df.source == "historical"]),
                        "endpoint_definition_matches": True, "source": "synthetic external control (participant-level)"}],
        "participant_level": {"path": csv_name, "format": "csv",
                              "columns": {"id": "id", "source": "source", "arm": "arm", "outcome": "outcome",
                                          "covariates": list(COVARIATES), "study": "study"}},
        "provenance": {"source": "synthetic", "created_at": dt.date.today().isoformat(),
                       "truth": dict(scenario_truth(sc), scenario=scenario),
                       "generator": {"module": "dynborrow.sim.participants", "seed": seed, "scenario": _jsonable(asdict(sc))}},
    }
    if isinstance(sc, BenchmarkScenario):   # the realized history's sampling error, next to the population drift
        ds["provenance"]["truth"]["realized_history"] = history_sampling_error(sc, df[df.source == "historical"])
        ds["provenance"]["generator"]["scenario_class"] = "BenchmarkScenario"
    (out_dir / f"{dataset_id}.json").write_text(json.dumps(ds, indent=1))
    return ds


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    return obj


# ---- Fair-start benchmark, participant-level track (docs/design/BENCHMARK_TRACK_P.md) ---------------------------------

@dataclass
class BenchmarkScenario(ParticipantScenario):
    """ParticipantScenario plus the options of the benchmark's participant-level track. Every option is off at its default,
    and a BenchmarkScenario with all defaults draws exactly the records of the ParticipantScenario with the same fields.

    hidden_beta, hidden_ext_shift   hidden covariate U (column x5, never in a dataset): current U ~ N(0, 1), external
                                    U ~ N(hidden_ext_shift, 1), independent of the observed covariates within each source;
                                    hidden_beta is its outcome coefficient. U exists (n standard normals drawn per source,
                                    after x1..x4) iff hidden_beta != 0, so at a fixed hidden_beta the shifts share random numbers.
    drift_x1                        external-only term drift_x1 * z1 on the linear predictor, z1 = (x1 - current mean of x1) /
                                    current SD of x1: the residual drift varies with x1 (on the identity link its average over
                                    the current population is unchanged). With U independent of X, "U's external mean rises by
                                    s per unit of z1" is exactly drift_x1 = hidden_beta * s on either link.
    gamma_x1                        treatment-arm term gamma_x1 * z1: the treatment effect varies with x1 (on the identity link
                                    the marginal effect in the current population stays gamma).
    ext_x1_mix = (w, shift, scale)  external x1 ~ (1 - w) N(m, s^2) + w N(m + shift * current SD of x1, (scale * s)^2), with
                                    (m, s) the external mean and SD of x1 implied by ext_shift and ext_scale.
    ext_x1_x3_dep                   external source only: logit P(x3 = 1 | x1) = a + ext_x1_x3_dep * (x1 - m) / s, with the
                                    intercept a solved so that the external MARGINAL prevalence of x3 stays the one ext_shift
                                    gives (over the external x1 distribution, mixture included); in the current trial x3 stays
                                    independent of x1.
    The last two make the true source-membership log odds nonlinear in the observed covariates (true_ps_logit), while the
    methods fit a main-effects logistic propensity score.
    """
    hidden_beta: float = 0.0
    hidden_ext_shift: float = 0.0
    drift_x1: float = 0.0
    gamma_x1: float = 0.0
    ext_x1_mix: tuple[float, float, float] = (0.0, 0.0, 1.0)
    ext_x1_x3_dep: float = 0.0

    def __post_init__(self):
        w, _, scale = self.ext_x1_mix
        if not (0.0 <= w < 1.0 and scale > 0):
            raise ValueError(f"ext_x1_mix = {self.ext_x1_mix}: the weight must lie in [0, 1) and the scale be > 0")
        if self.hidden_beta == 0.0 and self.hidden_ext_shift != 0.0:
            raise ValueError("hidden_ext_shift needs hidden_beta != 0 (a hidden covariate without an outcome effect is not drawn)")


def _as_benchmark(sc: ParticipantScenario) -> BenchmarkScenario:
    if isinstance(sc, BenchmarkScenario):
        return sc
    return BenchmarkScenario(**{f.name: getattr(sc, f.name) for f in fields(ParticipantScenario)})


def check_feasible(rates: dict, domain: tuple[float, float] = FEASIBLE_RATE) -> None:
    """Every true marginal rate must lie strictly inside the declared domain; otherwise a ValueError names each offender.
    Nothing is clipped."""
    bad = {k: v for k, v in rates.items() if not (domain[0] < v < domain[1])}
    if bad:
        raise ValueError(f"true rate(s) outside the declared feasibility domain ({domain[0]:g}, {domain[1]:g}): "
                         + ", ".join(f"{k} = {v:.4g}" for k, v in bad.items()))


def scenario_rates(sc: ParticipantScenario) -> dict:
    """Binary: the four true marginal rates of any scenario, named as in the truth dict (evaluator only; never raises)."""
    r = _rates(_as_benchmark(sc))
    return {"p_control": r["control"], "p_treatment": r["treatment"], "historical_p": r["external"],
            "external_transported_to_current": r["transported"]}


def check_scenario_feasible(sc: ParticipantScenario, domain: tuple[float, float] = FEASIBLE_RATE) -> None:
    """The feasibility check of the benchmark path, for any scenario (binary): every rate in scenario_rates inside domain."""
    if sc.outcome == "binary":
        check_feasible(scenario_rates(sc), domain)


def _x1_components(sc: BenchmarkScenario, source: str) -> list[tuple[float, float, float]]:
    """(weight, mean, sd) of the normal components of x1 in the source ("current" or "historical")."""
    if source == "current":
        return [(1.0, sc.current.mean[0], sc.current.sd[0])]
    e = sc.external()
    w, shift, scale = sc.ext_x1_mix
    comps = [(1.0 - w, e.mean[0], e.sd[0])]
    if w > 0:
        comps.append((w, e.mean[0] + shift * sc.current.sd[0], scale * e.sd[0]))
    return comps


def _x3_intercept(sc: BenchmarkScenario) -> float:
    """Intercept a of the external logit P(x3 = 1 | x1) = a + dep * (x1 - m) / s that keeps the external marginal prevalence
    of x3 at the value ext_shift gives (Gauss-Hermite over the external x1 distribution, every mixture component)."""
    e = sc.external()
    z, w = hermegauss(60)
    w = w / w.sum()
    comps = _x1_components(sc, "historical")
    t = (np.concatenate([m + sd * z for _, m, sd in comps]) - e.mean[0]) / e.sd[0]
    wt = np.concatenate([c * w for c, _, _ in comps])
    return _bisect(lambda a: float(np.sum(wt * expit(a + sc.ext_x1_x3_dep * t))) - e.prev[0], -40.0, 40.0)


def _p3(sc: BenchmarkScenario, source: str, x1) -> np.ndarray:
    """P(x3 = 1 | x1) in the source."""
    x1 = np.asarray(x1, dtype=float)
    if source == "current" or sc.ext_x1_x3_dep == 0.0:
        return np.full_like(x1, (sc.current if source == "current" else sc.external()).prev[0])
    e = sc.external()
    return expit(_x3_intercept(sc) + sc.ext_x1_x3_dep * (x1 - e.mean[0]) / e.sd[0])


def _linpred(sc: BenchmarkScenario, x1, x2, x3, x4, u, arm: str, outcome_source: str):
    """Linear predictor given (x, U) for an arm, with the external-only terms when outcome_source is "historical"."""
    b = sc.beta
    lin = sc.b0 + b[0] * x1 + b[1] * x2 + b[2] * x3 + b[3] * x4 + sc.hidden_beta * u
    z1 = (x1 - sc.current.mean[0]) / sc.current.sd[0]
    if arm == "treatment":
        lin = lin + sc.gamma + sc.gamma_x1 * z1
    if outcome_source == "historical":
        lin = lin + sc.outcome_drift + sc.drift_x1 * z1
    return lin


def _grid(sc: BenchmarkScenario, x_source: str, u_source: str, n_nodes: int = 60):
    """Nodes of (x1, x2, x3, x4, U) with X distributed as in x_source and U as in u_source, broadcast to the shape
    (n_x1, n_x2, n_u, 2, 2), and their probability weights: Gauss-Hermite in x1 (per mixture component), x2 and U, exact
    sums over x3 (given x1) and x4. Without a hidden covariate U has the single node 0."""
    z, w = hermegauss(n_nodes)
    w = w / w.sum()
    dist = sc.current if x_source == "current" else sc.external()
    comps = _x1_components(sc, x_source)
    x1 = np.concatenate([m + s * z for _, m, s in comps])
    w1 = np.concatenate([c * w for c, _, _ in comps])
    x2 = dist.mean[1] + dist.sd[1] * z
    if sc.hidden_beta != 0.0:
        u, wu = (sc.hidden_ext_shift if u_source == "historical" else 0.0) + z, w
    else:
        u, wu = np.zeros(1), np.ones(1)
    p3 = _p3(sc, x_source, x1)[:, None, None, None, None]
    v = np.array([0.0, 1.0])
    X1, X2, U = x1[:, None, None, None, None], x2[None, :, None, None, None], u[None, None, :, None, None]
    X3, X4 = v[None, None, None, :, None], v[None, None, None, None, :]
    W = (w1[:, None, None, None, None] * w[None, :, None, None, None] * wu[None, None, :, None, None]
         * np.where(X3 == 1, p3, 1 - p3) * np.where(X4 == 1, dist.prev[1], 1 - dist.prev[1]))
    return X1, X2, X3, X4, U, W


def _expit_stable(z):
    """expit without overflow warnings for very negative arguments (quadrature tails, large hidden shifts). The record
    draws keep expit(), so that their random-number path and arithmetic stay those of the base class."""
    return np.exp(-np.logaddexp(0.0, -np.asarray(z, dtype=float)))


def _link(sc: BenchmarkScenario):
    return (lambda e: e) if sc.outcome == "continuous" else _expit_stable


def _expect(sc: BenchmarkScenario, grid, arm: str, outcome_source: str) -> float:
    X1, X2, X3, X4, U, W = grid
    return float(np.sum(W * _link(sc)(_linpred(sc, X1, X2, X3, X4, U, arm, outcome_source))))


def current_control_sd(sc: ParticipantScenario) -> float:
    """SD of the current-control outcome: continuous sqrt(sigma_e^2 + Var_C(beta'x) + hidden_beta^2) (closed form, the current
    covariates are independent); binary sqrt(p_C (1 - p_C)) at the current-control marginal rate."""
    b = _as_benchmark(sc)
    if b.outcome == "continuous":
        c, bt = b.current, b.beta
        v = (b.sigma_e ** 2 + (bt[0] * c.sd[0]) ** 2 + (bt[1] * c.sd[1]) ** 2 + bt[2] ** 2 * c.prev[0] * (1 - c.prev[0])
             + bt[3] ** 2 * c.prev[1] * (1 - c.prev[1]) + b.hidden_beta ** 2)
        return float(np.sqrt(v))
    pc = _expect(b, _grid(b, "current", "current"), "control", "current")
    return float(np.sqrt(pc * (1 - pc)))


def _rates(sc: BenchmarkScenario, n_nodes: int = 60) -> dict:
    """The four true marginal quantities: current control and treatment, external control, and the external controls'
    outcome model averaged over the current covariate distribution (E_{X|C}[m_E(X)])."""
    gcc = _grid(sc, "current", "current", n_nodes)
    return {"control": _expect(sc, gcc, "control", "current"), "treatment": _expect(sc, gcc, "treatment", "current"),
            "external": _expect(sc, _grid(sc, "historical", "historical", n_nodes), "control", "historical"),
            "transported": _expect(sc, _grid(sc, "current", "historical", n_nodes), "control", "historical")}


DRIFT_DEFINITION = ("d = E_{X|S=C}[m_E(X) - m_C(X)] / s_C, m_s(x) = E[Y(0) | X = x, S = s] over the hidden covariate's "
                    "distribution in source s, X the observed covariates, s_C the current-control outcome SD; positive = the "
                    "external controls do better than the current controls with the same observed covariates")


def residual_drift(sc: ParticipantScenario, n_nodes: int = 60) -> dict:
    """The population residual drift d and the shape of m_E(x) - m_C(x) over the current covariate distribution.

    Continuous: d = (outcome_drift + hidden_beta * hidden_ext_shift) / s_C exactly, shape SD = |drift_x1| / s_C. Binary:
    Gauss-Hermite quadrature over (x1, x2, U), exact sums over (x3, x4). m_E(x) depends only on U's external distribution
    and the drift terms, so every pure covariate-shift scenario (ext_shift, ext_scale, ext_x1_mix, ext_x1_x3_dep) has d = 0.
    """
    b = _as_benchmark(sc)
    s_c = current_control_sd(b)
    g = _link(b)
    X1, X2, X3, X4, Uc, W = _grid(b, "current", "current", n_nodes)
    Ue = _grid(b, "current", "historical", n_nodes)[4]          # same X nodes and weights, U from the external source
    wx = W.sum(axis=2, keepdims=True)
    safe = np.where(wx > 0, wx, 1.0)      # a cell of zero covariate weight (e.g. P(x3 | x1) rounding to 0 or 1) contributes 0
    m_c = np.sum(W * g(_linpred(b, X1, X2, X3, X4, Uc, "control", "current")), axis=2, keepdims=True) / safe
    m_e = np.sum(W * g(_linpred(b, X1, X2, X3, X4, Ue, "control", "historical")), axis=2, keepdims=True) / safe
    diff = m_e - m_c
    mean = float(np.sum(wx * diff))
    shape = float(np.sqrt(np.sum(wx * (diff - mean) ** 2)))
    if b.outcome == "continuous":
        d = (b.outcome_drift + b.hidden_beta * b.hidden_ext_shift) / s_c
        assert abs(d - mean / s_c) < 1e-9, (d, mean / s_c)
        shape_sd, how = abs(b.drift_x1) / s_c, "closed form (identity link)"
    else:
        d, shape_sd, how = mean / s_c, shape / s_c, f"Gauss-Hermite quadrature ({n_nodes} nodes in x1, x2 and U), exact sums over x3, x4"
    return {"d": d, "s_c": s_c, "shape_sd": shape_sd,
            "external_transported_to_current": float(np.sum(wx * m_e)), "current_control": float(np.sum(wx * m_c)),
            "definition": DRIFT_DEFINITION, "shape_definition": "SD over the current covariate distribution of (m_E(X) - m_C(X)) / s_C",
            "method": how}


def benchmark_truth(sc: BenchmarkScenario) -> dict:
    """Truth of a BenchmarkScenario: the marginal quantities over the current-trial covariate distribution (hidden covariate
    integrated in each source), the external marginal, and the residual drift (residual_drift)."""
    r = _rates(sc)
    rd = residual_drift(sc)
    est = "marginal outcome means" if sc.outcome == "continuous" else "marginal response rates"
    how = ("Gauss-Hermite quadrature (60 nodes) over x1 (per mixture component), x2 and the hidden covariate; exact sums over "
           "x3 (given x1) and x4" + ("; identity link, so exact up to the x3-given-x1 integral" if sc.outcome == "continuous" else ""))
    common = {"estimand": f"{est} over the current-trial covariate distribution (hidden covariate integrated within each source)",
              "method": how, "residual_drift": rd,
              "options": {k: _jsonable(getattr(sc, k)) for k in ("hidden_beta", "hidden_ext_shift", "drift_x1", "gamma_x1", "ext_x1_mix", "ext_x1_x3_dep")}}
    if sc.outcome == "continuous":
        return {"mean_control": r["control"], "mean_treatment": r["treatment"], "mean_difference": r["treatment"] - r["control"],
                "historical_mean": [r["external"]], "sigma": sc.sigma_e, "sd_control": rd["s_c"], **common}
    check_feasible({"p_control": r["control"], "p_treatment": r["treatment"], "historical_p": r["external"],
                    "external_transported_to_current": r["transported"]})
    return {"p_control": r["control"], "p_treatment": r["treatment"], "risk_difference": r["treatment"] - r["control"],
            "historical_p": [r["external"]], **common}


def _m_e_rows(b: BenchmarkScenario, rows: pd.DataFrame) -> np.ndarray:
    """m_E(x) at each row's observed covariates (hidden covariate integrated over its external distribution)."""
    z, w = hermegauss(60)
    w = w / w.sum()
    x = [rows[c].to_numpy(dtype=float)[:, None] for c in COVARIATES]
    u = (b.hidden_ext_shift + z)[None, :] if b.hidden_beta != 0.0 else np.zeros((1, 1))
    wu = w[None, :] if b.hidden_beta != 0.0 else np.ones((1, 1))
    return np.sum(wu * _link(b)(_linpred(b, *x, u, "control", "historical")), axis=1)


def history_sampling_error(sc: ParticipantScenario, rows: pd.DataFrame, drift: dict | None = None, residual_sd: float | None = None) -> dict:
    """Oracle labels of one realized history (never shown to methods), from its observed covariates and outcomes and the true
    m_E (hidden covariate integrated out), in units of s_C:
      mean_residual            e_H = mean_i (y_i - m_E(x_i)) / s_C: the outcome residual of the history around its own
                               population regression; E[e_H | covariates] = 0. It leaves out the history's covariate
                               composition, so it is not the whole sampling error of the history mean.
      oracle_residual_shift    d + e_H: the population residual drift plus that residual (a diagnostic label, not the
                               discrepancy every method sees).
      transported_residual     sum_i r_i (y_i - m_E(x_i)) / (s_C sum_i r_i), r = f_C / f_E the true density ratio: the residual
                               reweighted to the current covariate distribution.
      mean_residual_sd_theory  sqrt(E_E[Var(Y | X, E)] / n) / s_C, the SD of e_H over histories of this size.
    drift / residual_sd: residual_drift(sc) and history_residual_sd(sc, n) when already computed (many replicates)."""
    b = _as_benchmark(sc)
    rd = drift or residual_drift(b)
    res = rows.outcome.to_numpy(dtype=float) - _m_e_rows(b, rows)
    r = np.exp(source_log_density_ratio(b, rows))
    e = float(np.mean(res) / rd["s_c"])
    return {"n": int(len(rows)), "mean_residual": e, "oracle_residual_shift": rd["d"] + e,
            "transported_residual": float(np.sum(r * res) / np.sum(r) / rd["s_c"]),
            "mean_residual_sd_theory": residual_sd if residual_sd is not None else history_residual_sd(b, len(rows)),
            "definition": "mean_residual = mean over the history of (y - m_E(x)) / s_C; oracle_residual_shift = d + mean_residual; "
                          "transported_residual = the same residual weighted by the true density ratio f_C / f_E"}


def history_residual_sd(sc: ParticipantScenario, n: int) -> float:
    """SD of the history mean residual e_H over histories of n external controls: sqrt(E_E[Var(Y | X, E)] / n) / s_C, with
    Var(Y | X = x, E) = m_E(x)(1 - m_E(x)) (binary) or sigma_e^2 + hidden_beta^2 (continuous)."""
    b = _as_benchmark(sc)
    s_c = current_control_sd(b)
    if b.outcome == "continuous":
        return float(np.sqrt((b.sigma_e ** 2 + b.hidden_beta ** 2) / n) / s_c)
    X1, X2, X3, X4, U, W = _grid(b, "historical", "historical")
    wx = W.sum(axis=2, keepdims=True)
    m_e = np.sum(W * _expit_stable(_linpred(b, X1, X2, X3, X4, U, "control", "historical")), axis=2, keepdims=True) / np.where(wx > 0, wx, 1.0)
    return float(np.sqrt(np.sum(wx * m_e * (1 - m_e)) / n) / s_c)


def with_residual_drift(sc: BenchmarkScenario, d: float, via: str = "outcome_drift") -> BenchmarkScenario:
    """The scenario with its population residual drift set to d by moving outcome_drift (constant-drift family) or
    hidden_ext_shift (hidden-covariate family; needs hidden_beta != 0); the current population is not touched."""
    if via not in ("outcome_drift", "hidden_ext_shift"):
        raise ValueError("via must be 'outcome_drift' or 'hidden_ext_shift'")
    if via == "hidden_ext_shift" and sc.hidden_beta == 0.0:
        raise ValueError("the hidden-covariate family needs hidden_beta != 0")
    if sc.outcome == "continuous":        # d = (outcome_drift + hidden_beta * hidden_ext_shift) / s_C exactly
        s_c = current_control_sd(sc)
        v = (d * s_c - sc.hidden_beta * sc.hidden_ext_shift if via == "outcome_drift"
             else (d * s_c - sc.outcome_drift) / sc.hidden_beta)
    else:
        sign = 1.0 if via == "outcome_drift" else float(np.sign(sc.hidden_beta))   # d increases in sign * value
        v = _bisect_expanding(lambda t: sign * (residual_drift(replace(sc, **{via: t}), n_nodes=40)["d"] - d))
    out = replace(sc, **{via: v})
    rd = residual_drift(out)["d"]
    if abs(rd - d) > 1e-8:
        raise ValueError(f"could not set d = {d}: reached {rd}")
    return out


def _bisect_expanding(f, start: float = 1.0, limit: float = 1e6) -> float:
    """Root of an increasing function on the real line: the bracket [-b, b] doubles from `start` until it holds a sign
    change (an unattainable target, e.g. a binary drift beyond what any rate allows, is an error at `limit`)."""
    b = start
    while not (f(-b) < 0 < f(b)):
        b *= 2.0
        if b > limit:
            raise ValueError(f"target not attainable within [-{limit:g}, {limit:g}]")
    return _bisect(f, -b, b, 1e-12 * max(1.0, b))


def _bisect(f, lo: float, hi: float, tol: float = 1e-12) -> float:
    """Root of an increasing function on [lo, hi] by bisection; an unattainable target is an error."""
    flo, fhi = f(lo), f(hi)
    if not (flo < 0 < fhi):
        raise ValueError(f"target not attainable in [{lo}, {hi}]")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


def feasible_drift_range(sc: ParticipantScenario, move: str = "external", domain: tuple[float, float] = FEASIBLE_RATE) -> dict:
    """Binary only: how far a drift can go before a true rate leaves the domain.

    move = "external": outcome_drift moves (external population; the current trial fixed, the design of the residual-drift
    families). move = "current": the current-trial intercept moves by delta and outcome_drift by -delta (the current population
    moves, the external population stays; treatment shift gamma kept on the logit scale), the direction of the conditional
    stress designs. Returns the logit-scale interval of delta, the binding rate at each end, the drift on the risk scale
    (E_{X|C}[m_E] - p_C) at both ends, and the same in SD units of the FIXED reference SD sqrt(p_C (1 - p_C)) of the
    unshifted scenario."""
    b = _as_benchmark(sc)
    if b.outcome != "binary":
        raise ValueError("feasible_drift_range is for a binary outcome")
    if move not in ("external", "current"):
        raise ValueError("move must be 'external' or 'current'")
    names = {"control": "p_control", "treatment": "p_treatment", "external": "historical_p", "transported": "external_transported_to_current"}
    r0 = _rates(b, 40)
    check_feasible({names[k]: v for k, v in r0.items()}, domain)
    shifted = (lambda t: replace(b, outcome_drift=b.outcome_drift + t)) if move == "external" else \
              (lambda t: replace(b, b0=b.b0 + t, outcome_drift=b.outcome_drift - t))
    moving = ("external", "transported") if move == "external" else ("control", "treatment")
    lows, highs = {}, {}
    for k in moving:
        lows[k] = _bisect(lambda t: _rates(shifted(t), 40)[k] - domain[0], -25.0, 25.0, 1e-9)
        highs[k] = _bisect(lambda t: _rates(shifted(t), 40)[k] - domain[1], -25.0, 25.0, 1e-9)
    k_lo = max(lows, key=lows.get); k_hi = min(highs, key=highs.get)
    ref_sd = float(np.sqrt(r0["control"] * (1 - r0["control"])))
    ends = []
    for t in (lows[k_lo], highs[k_hi]):
        r = _rates(shifted(t), 40)
        ends.append(r["transported"] - r["control"])
    return {"move": move, "domain": list(domain), "logit_interval": [lows[k_lo], highs[k_hi]],
            "binding_rate": [names[k_lo], names[k_hi]], "risk_scale_interval": ends,
            "sd_units_interval": [e / ref_sd for e in ends], "reference_sd": ref_sd, "reference_p_control": r0["control"],
            "note": "delta is added to outcome_drift (external) or to the current intercept (current); the risk-scale drift "
                    "is E_{X|C}[m_E(X)] - p_C, the SD units use the reference SD of the unshifted scenario"}


def _log_normal_pdf(x, m, s):
    return -0.5 * ((x - m) / s) ** 2 - np.log(s) - 0.5 * np.log(2 * np.pi)


def _log_bernoulli(x, p):
    return np.where(x == 1, np.log(p), np.log1p(-p))


def source_log_density_ratio(sc: ParticipantScenario, rows: pd.DataFrame) -> np.ndarray:
    """log f_C(x) - log f_E(x) for the observed covariates x1..x4 of each row, f_s the covariate density of source s
    (normals for x1, x2, with the external x1 a mixture under ext_x1_mix; Bernoulli x3 with the external P(x3 | x1) under
    ext_x1_x3_dep; Bernoulli x4)."""
    b = _as_benchmark(sc)
    c, e = b.current, b.external()
    x1, x2, x3, x4 = (rows[k].to_numpy(dtype=float) for k in COVARIATES)
    lc = (_log_normal_pdf(x1, c.mean[0], c.sd[0]) + _log_normal_pdf(x2, c.mean[1], c.sd[1])
          + _log_bernoulli(x3, c.prev[0]) + _log_bernoulli(x4, c.prev[1]))
    terms = np.stack([np.log(wk) + _log_normal_pdf(x1, m, s) for wk, m, s in _x1_components(b, "historical") if wk > 0])
    top = terms.max(axis=0)
    le1 = top + np.log(np.exp(terms - top).sum(axis=0))
    if b.ext_x1_x3_dep == 0.0:
        l3 = _log_bernoulli(x3, e.prev[0])
    else:                                  # from the logit, so that a probability rounding to 0 or 1 stays finite
        eta = _x3_intercept(b) + b.ext_x1_x3_dep * (x1 - e.mean[0]) / e.sd[0]
        l3 = -np.logaddexp(0.0, np.where(x3 == 1, -eta, eta))
    le = le1 + _log_normal_pdf(x2, e.mean[1], e.sd[1]) + l3 + _log_bernoulli(x4, e.prev[1])
    return lc - le


def true_ps_logit(sc: ParticipantScenario, rows: pd.DataFrame, n_current: int, n_external: int) -> np.ndarray:
    """True log odds of being a current-trial record in a sample of n_current current and n_external external records
    (the propensity score a method estimates): log(n_current / n_external) + log f_C(x) - log f_E(x). PSCL fits it on all
    current participants, PS_SAM on the current controls (n_current = number of current controls)."""
    return np.log(n_current / n_external) + source_log_density_ratio(sc, rows)


def _external_options(rng: np.random.Generator, sc: BenchmarkScenario, d: pd.DataFrame, n: int) -> None:
    """External covariate options, drawn after x1..x4 so that x2, x4 (and x1, x3 where unchanged) keep their random numbers."""
    w, shift, scale = sc.ext_x1_mix
    e = sc.external()
    if w > 0:
        second = rng.random(n) < w
        alt = rng.normal(e.mean[0] + shift * sc.current.sd[0], scale * e.sd[0], n)
        d["x1"] = np.where(second, alt, d["x1"].to_numpy())
    if sc.ext_x1_x3_dep != 0.0:
        d["x3"] = (rng.random(n) < _p3(sc, "historical", d["x1"].to_numpy())).astype(d["x3"].dtype)


def _simulate_benchmark(sc: BenchmarkScenario, seed: int, external_study_id: str, include_hidden: bool) -> pd.DataFrame:
    """simulate_participants for a BenchmarkScenario: the base draws in the same order, then (external) the covariate
    options, then (every source) the hidden covariate, then the outcome. The arithmetic of the linear predictor matches the
    base path, so with every option off the records are identical."""
    if include_hidden and sc.hidden_beta == 0.0:
        raise ValueError("this scenario has no hidden covariate (hidden_beta = 0)")
    rng = np.random.default_rng(seed)
    parts = []
    for source, arm, n, dist in (("current", "treatment", sc.n_treatment, sc.current),
                                 ("current", "control", sc.n_control, sc.current),
                                 ("historical", "control", sc.n_external, sc.external())):
        d = _draw(rng, dist, n)
        if source == "historical":
            _external_options(rng, sc, d, n)
        lin = sc.b0 + d[COVARIATES].to_numpy() @ np.asarray(sc.beta)
        if sc.hidden_beta != 0.0:
            u = (sc.hidden_ext_shift if source == "historical" else 0.0) + rng.standard_normal(n)
            lin = lin + sc.hidden_beta * u
            d[HIDDEN] = u
        z1 = (d["x1"].to_numpy() - sc.current.mean[0]) / sc.current.sd[0]
        lin = lin + ((sc.gamma + sc.gamma_x1 * z1) if arm == "treatment" else 0.0) + ((sc.outcome_drift + sc.drift_x1 * z1) if source == "historical" else 0.0)
        if sc.outcome == "continuous":
            d["outcome"] = (lin + rng.normal(0.0, sc.sigma_e, n)).round(6)
        else:
            d["outcome"] = rng.binomial(1, expit(lin))
        d.insert(0, "arm", arm)
        d.insert(0, "study", "CURRENT" if source == "current" else external_study_id)
        d.insert(0, "source", source)
        parts.append(d)
    df = pd.concat(parts, ignore_index=True)
    df.insert(0, "id", [f"P{i + 1:05d}" for i in range(len(df))])
    df["x1"] = df["x1"].round(6)
    df["x2"] = df["x2"].round(6)
    if HIDDEN in df.columns:
        if include_hidden:
            df[HIDDEN] = df[HIDDEN].round(6)
        else:
            df = df.drop(columns=HIDDEN)
    return df


# Named scenario family used by the examples, the tests and the OC simulator.
PSCL_SCENARIOS: dict[str, ParticipantScenario] = {
    "balanced": ParticipantScenario(),
    "imbalanced": ParticipantScenario(ext_shift=0.5),
    "poor_overlap": ParticipantScenario(ext_shift=1.5, ext_scale=0.6),
    "imbalanced_drift": ParticipantScenario(ext_shift=0.5, outcome_drift=0.6),
    # external controls do worse than any covariate explains: the direction that inflates the type I error
    "imbalanced_drift_neg": ParticipantScenario(ext_shift=0.5, outcome_drift=-0.6),
}

# Demonstration examples (examples/datasets/demo3_*, demo4_*; scripts/make_examples.py): each shows one thing on the
# results page. They are not part of PSCL_SCENARIOS, which the tests and the OC simulator iterate over.
#   external_better: the external controls respond better than any covariate explains (drift +0.7 on the logit scale) and
#     the treatment effect is real: full pooling and NPP, adjusted for the covariates, still reject but shrink the
#     effect; the methods that read the conflict (SAM, PS-SAM,
#     test-then-pool) stay out and keep it. No method does better than no borrowing here.
#   covariates_explain: the external controls respond better only because their covariates differ (strongly prognostic
#     covariates shifted 0.4 SD, outcome model shared). SAM and test-then-pool do not adjust: they read the raw gap as a
#     conflict, stay out and do not reject. No borrowing, full pooling and NPP adjust by regression, PSCL and PS-SAM by
#     the propensity score, and all of them reject; PSCL's strata leave x4 over the 0.1 balance limit. The effect (+0.135) is sized so that the expected data
#     show this: z about 1.7 without borrowing, above 2 with the adjusted external controls.
DEMO_SCENARIOS: dict[str, ParticipantScenario] = {
    "external_better": ParticipantScenario(n_external=150, ext_shift=0.3, outcome_drift=0.7, gamma=0.9),
    "covariates_explain": ParticipantScenario(n_external=150, b0=-2.05, beta=(1.2, 1.2, 0.9, 0.7), gamma=0.9, ext_shift=0.4),
}

# Continuous counterpart (identity link): treatment effect 3 against a residual SD of 6 and a marginal SD near 7. The
# family mirrors PSCL_SCENARIOS (scripts/run_oc_ps_sam.py); the outcome drift of +-3 is the size of the treatment effect,
# as the binary +-0.6 logit drift is about the size of the binary effect (+-0.12 to 0.13 vs 0.15 on the rate scale).
_CONTINUOUS_BASE = dict(outcome="continuous", b0=20.0, beta=(3.0, -2.0, 2.0, 1.5), gamma=3.0, sigma_e=6.0)
CONTINUOUS_PSCL_SCENARIOS: dict[str, ParticipantScenario] = {
    "continuous_imbalanced": ParticipantScenario(**_CONTINUOUS_BASE, ext_shift=0.5),
    "continuous_balanced": ParticipantScenario(**_CONTINUOUS_BASE),
    "continuous_poor_overlap": ParticipantScenario(**_CONTINUOUS_BASE, ext_shift=1.5, ext_scale=0.6),
    "continuous_imbalanced_drift": ParticipantScenario(**_CONTINUOUS_BASE, ext_shift=0.5, outcome_drift=3.0),
    "continuous_imbalanced_drift_neg": ParticipantScenario(**_CONTINUOUS_BASE, ext_shift=0.5, outcome_drift=-3.0),
}
