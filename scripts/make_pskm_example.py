"""Example dataset for PSKM (propensity-score-stratified Kaplan-Meier borrowing): one row per patient with covariates.

Current trial 120 treated + 80 controls, one external control study of 300 patients whose covariates are shifted (older,
more often stage III), exponential event times with hazard 0.05 exp(0.4 x_age + 0.5 x_stage + 0.2 x_ecog - 0.36 trt)
(hazard ratio 0.7), administrative censoring uniform on 18-30 months. Same outcome model in both sources, so the
external controls are exchangeable once the covariates are accounted for.

    .venv/bin/python scripts/make_pskm_example.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

from dynborrow import EXAMPLES_DIR
from dynborrow.ingest import dataset_from_table, write_dataset

rng = np.random.default_rng(4202)


def group(n: int, source: str, arm: str, study: str, external: bool) -> pd.DataFrame:
    age = rng.normal(0.5 if external else 0.0, 1.0, n)                 # standardised age
    stage = rng.binomial(1, 0.55 if external else 0.40, n)             # stage III vs II
    ecog = rng.binomial(1, 0.35 if external else 0.30, n)              # ECOG 1 vs 0
    trt = 1.0 if arm == "treatment" else 0.0
    haz = 0.05 * np.exp(0.4 * age + 0.5 * stage + 0.2 * ecog - 0.36 * trt)
    t_event = rng.exponential(1 / haz)
    t_cens = rng.uniform(18, 30, n)
    return pd.DataFrame({"study": study, "source": source, "arm": arm, "time": np.round(np.minimum(t_event, t_cens), 4),
                         "event": (t_event <= t_cens).astype(int), "age_std": np.round(age, 4), "stage3": stage, "ecog1": ecog})


df = pd.concat([group(120, "current", "treatment", "TRIAL", False), group(80, "current", "control", "TRIAL", False),
                group(300, "historical", "control", "EXT1", True)], ignore_index=True)
df.insert(0, "id", [f"p{i + 1}" for i in range(len(df))])
conv = dataset_from_table(df, endpoint="survival", name="overall survival", direction="higher_is_better",
                          dataset_id="synthetic_pskm_v1", time_unit="months", time_breaks=[0, 3, 6, 9, 12, 18, 24, 30],
                          title="Synthetic survival with covariates for PSKM: 120 + 80 current, 300 external controls with shifted covariates (HR 0.7)")
conv.dataset["provenance"].update(source="synthetic", notes="scripts/make_pskm_example.py, numpy seed 4202; outcome model identical in both sources (no drift after covariate adjustment)")
path, warns = write_dataset(conv, EXAMPLES_DIR / "datasets")
print("wrote", Path(path).name, *warns, sep="\n  ")
