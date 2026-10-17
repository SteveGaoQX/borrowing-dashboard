"""Synthetic scenario generator with known truth. Truth is stored under provenance.truth and never shown to the agent."""
from __future__ import annotations

import datetime as dt

import numpy as np


def make_dataset(dataset_id: str, seed: int, p_treatment: float, p_control: float, n_treatment: int, n_control: int,
                 historical: list[dict], scenario: str = "", title: str = "", endpoint_name: str = "response") -> dict:
    """historical: list of {"study_id", "n", "p"} (p = true historical control rate)."""
    rng = np.random.default_rng(seed)
    xt = int(rng.binomial(n_treatment, p_treatment))
    xc = int(rng.binomial(n_control, p_control))
    hist = []
    for h in historical:
        hist.append({"study_id": h["study_id"], "arm": "control", "n": int(h["n"]), "x": int(rng.binomial(h["n"], h["p"])),
                     "endpoint_definition_matches": True, "source": "synthetic"})
    return {
        "schema_version": "0.1", "dataset_id": dataset_id, "title": title or dataset_id,
        "endpoint": {"type": "binary", "name": endpoint_name, "direction": "higher_is_better"},
        "design": {"arms": 2, "randomized": True},
        "current": {"treatment": {"n": n_treatment, "x": xt}, "control": {"n": n_control, "x": xc}},
        "historical": hist, "participant_level": None,
        "provenance": {"source": "synthetic", "created_at": dt.date.today().isoformat(),
                       "truth": {"p_control": p_control, "p_treatment": p_treatment,
                                 "historical_p": [h["p"] for h in historical], "scenario": scenario},
                       "generator": {"module": "dynborrow.sim.scenarios", "seed": seed}},
    }


def scenario_family(p_control: float = 0.30, effect: float = 0.15, n_treatment: int = 60, n_control: int = 30,
                    n_hist: int = 2, hist_n: int = 100, shifts: tuple[float, ...] = (0.0, 0.10, 0.20, -0.10),
                    seed: int = 1) -> list[dict]:
    """Concordant and conflicting historical controls under null and alternative treatment effects."""
    out = []
    for eff in (0.0, effect):
        for s in shifts:
            hist = [{"study_id": f"H{i+1}", "n": hist_n, "p": min(max(p_control + s, 0.01), 0.99)} for i in range(n_hist)]
            name = f"pc{p_control:.2f}_eff{eff:.2f}_shift{s:+.2f}"
            out.append(make_dataset(name.replace("+", "p").replace("-", "m"), seed, p_control + eff, p_control, n_treatment, n_control, hist,
                                    scenario=f"effect={eff}, historical shift={s:+.2f}"))
            seed += 1
    return out
