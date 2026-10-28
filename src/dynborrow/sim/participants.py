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
"""
from __future__ import annotations

import datetime as dt
import json
from dataclasses import asdict, dataclass, field
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.polynomial.hermite_e import hermegauss

COVARIATES = ["x1", "x2", "x3", "x4"]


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


def simulate_participants(sc: ParticipantScenario, seed: int, external_study_id: str = "EXT1") -> pd.DataFrame:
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
    df = simulate_participants(sc, seed, external_study_id)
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
    (out_dir / f"{dataset_id}.json").write_text(json.dumps(ds, indent=1))
    return ds


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    return obj


# Named scenario family used by the examples, the tests and the OC simulator.
PSCL_SCENARIOS: dict[str, ParticipantScenario] = {
    "balanced": ParticipantScenario(),
    "imbalanced": ParticipantScenario(ext_shift=0.5),
    "poor_overlap": ParticipantScenario(ext_shift=1.5, ext_scale=0.6),
    "imbalanced_drift": ParticipantScenario(ext_shift=0.5, outcome_drift=0.6),
    # external controls do worse than any covariate explains: the direction that inflates the type I error
    "imbalanced_drift_neg": ParticipantScenario(ext_shift=0.5, outcome_drift=-0.6),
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
