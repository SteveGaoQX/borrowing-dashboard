"""Benchmark scorer: the survival checks (estimand, estimand_not, quantities_required, flagged_any_of) and that every
request file parses and names only known expectation keys."""
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmark.score import score_plan  # noqa: E402

KNOWN_KEYS = {"methods_required", "methods_required_any_of", "methods_forbidden", "params", "required_or_flagged",
              "missing_specifications", "missing_specifications_any_of", "unsupported", "unsupported_any_of",
              "review_questions_min", "sensitivity", "decision_rules", "rules_may_be_queried", "methods_forbidden_with_params",
              "forbidden_text_in_rationale", "estimand", "estimand_not", "quantities_required", "flagged_any_of"}


def _plan(t_star=None, quantities=("rmst_difference",), unsupported=(), missing=(), questions=()):
    return {"configurations": [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {}}],
            "estimand": {"quantities": list(quantities), "t_star": t_star}, "decision_rules": [], "sensitivity": [],
            "missing_specifications": list(missing), "unsupported_requests": list(unsupported), "review_questions": list(questions)}


def test_estimand_t_star_given_and_default():
    assert score_plan(_plan(t_star=12.0), {"estimand": {"t_star": 12}})["checks"] == {"estimand:t_star": True}
    assert score_plan(_plan(t_star=None), {"estimand": {"t_star": 12}})["checks"] == {"estimand:t_star": False}
    assert score_plan(_plan(t_star=None), {"estimand": {"t_star": None}})["checks"] == {"estimand:t_star": True}
    no_key = _plan(); del no_key["estimand"]["t_star"]   # a plan without t_star means the default
    assert score_plan(no_key, {"estimand": {"t_star": None}})["checks"] == {"estimand:t_star": True}
    assert score_plan(_plan(t_star=36), {"estimand_not": {"t_star": 36}})["checks"] == {"estimand_not:t_star": False}
    assert score_plan(_plan(t_star=None), {"estimand_not": {"t_star": 36}})["checks"] == {"estimand_not:t_star": True}


def test_quantities_required():
    sc = score_plan(_plan(quantities=("rmst_difference",)), {"quantities_required": ["rmst_difference", "log_hr"]})
    assert sc["checks"] == {"quantity:rmst_difference": True, "quantity:log_hr": False}


def test_flagged_any_of_reads_missing_unsupported_and_questions():
    exp = {"flagged_any_of": ["last break"]}
    assert not score_plan(_plan(), exp)["checks"]["flagged_any_of"]
    assert score_plan(_plan(unsupported=[{"request": "t* = 36", "reason": "beyond the last break"}]), exp)["checks"]["flagged_any_of"]
    assert score_plan(_plan(missing=[{"field": "estimand.t_star", "question": "the last break is 24"}]), exp)["checks"]["flagged_any_of"]
    assert score_plan(_plan(questions=["Confirm t*: the last break is 24 months"]), exp)["checks"]["flagged_any_of"]


def test_request_files_parse_with_known_keys_and_datasets():
    for name in ("requests.yaml", "requests_continuous.yaml", "requests_survival.yaml", "held_out.yaml"):
        spec = yaml.safe_load((ROOT / "benchmark" / name).read_text())
        ids = [r["id"] for r in spec["requests"]]
        assert len(ids) == len(set(ids)), name
        for r in spec["requests"]:
            assert set(r.get("expect", {})) <= KNOWN_KEYS, (name, r["id"], set(r["expect"]) - KNOWN_KEYS)
            if "dataset" in r and "datasets" in spec:
                assert (ROOT / spec["datasets"][r["dataset"]]).exists(), (name, r["id"])
