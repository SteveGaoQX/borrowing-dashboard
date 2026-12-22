"""Deterministic execution of a confirmed plan through the R engines, with gates and provenance."""
from __future__ import annotations

import copy
import datetime as dt
import hashlib
import json
import os
import shutil
import subprocess
import uuid
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field, asdict
from pathlib import Path

from .. import ENGINES_DIR, RUNS_DIR
from ..compare import anchor_positions
from ..provenance import config_hash, dataset_hash, plan_hash
from ..register import MethodRegister
from ..schemas import check_dataset, check_plan, estimand_endpoint_issues, participant_level_path, schema_errors
from .remote import RockfishConfig, RockfishRunner

RSCRIPT = os.environ.get("DYNBORROW_RSCRIPT") or shutil.which("Rscript") or "/usr/local/bin/Rscript"
RUN_SCRIPT = ENGINES_DIR / "exec" / "run.R"


class ExecutionRefused(RuntimeError):
    """A gate refused to execute the plan. The message says which gate."""


@dataclass
class RunRecord:
    run_id: str
    plan_id: str
    plan_hash: str
    data_hash: str
    started_at: str
    finished_at: str | None = None
    gate_notes: list[str] = field(default_factory=list)
    executed_calls: list[dict] = field(default_factory=list)
    results: list[dict] = field(default_factory=list)
    allow_pending: bool = False
    comparison: list[dict] = field(default_factory=list)   # anchor positions per configuration (dynborrow.compare)

    def to_dict(self) -> dict:
        return asdict(self)


def sensitivity_changes(s: dict) -> list[dict]:
    """The parameter changes of one sensitivity entry, one dict per configuration it adds: {param: value} for each value
    of a one-parameter grid, or each item of `sets` (several parameters changed together)."""
    if "sets" in s:
        return [dict(x) for x in s["sets"]]
    return [{s["param"]: v} for v in s["values"]]


def sensitivity_name(s: dict) -> str:
    """The parameter(s) a sensitivity entry varies, as a name: "a0", or "delta, prior_odds" for sets."""
    if "sets" in s:
        names: list[str] = []
        for x in s["sets"]:
            names += [k for k in x if k not in names]
        return ", ".join(names)
    return s["param"]


def _show_change(v) -> str:
    return json.dumps(v, sort_keys=True) if isinstance(v, (list, dict)) else str(v)


def expand_configurations(plan: dict) -> list[dict]:
    """Materialise sensitivity grids into concrete configurations (role = sensitivity)."""
    configs = [copy.deepcopy(c) for c in plan["configurations"]]
    by_id = {c["config_id"]: c for c in configs}
    for s in plan.get("sensitivity", []):
        base = by_id[s["base_config_id"]]
        for i, change in enumerate(sensitivity_changes(s)):
            c = copy.deepcopy(base)
            if "sets" in s:          # several settings at once: a short id; the label names every changed value
                tag = f"set{i + 1}_{hashlib.sha256(json.dumps(change, sort_keys=True).encode()).hexdigest()[:8]}"
                c["config_id"] = f"{base['config_id']}__{tag}"
                c["label"] = f"{base['label']} (" + ", ".join(f"{k} = {_show_change(x)}" for k, x in change.items()) + ")"
            else:
                v = change[s["param"]]
                if isinstance(v, (list, dict)):   # e.g. one value per interval: a short, file- and Slurm-safe id; the label keeps the value
                    tag = f"v{i + 1}_{hashlib.sha256(json.dumps(v, sort_keys=True).encode()).hexdigest()[:8]}"
                else:
                    tag = str(v).replace('.', 'p')
                c["config_id"] = f"{base['config_id']}__{s['param']}_{tag}"
                c["label"] = f"{base['label']} ({s['param']} = {v})"
            c["role"] = "sensitivity"
            c["params"] = dict(base.get("params", {}), **change)
            configs.append(c)
    return configs


def _major(version: str | None) -> str:
    return str(version or "").split(".")[0]


def approval_issues(cfg: dict, register: MethodRegister, endpoint: str) -> str | None:
    """Whether an approved configuration still says exactly what will run (pinning: register.pin_configuration).
    Approved with a method_version: the register's version must have the same major number (a major version changes
    the model or a default). Approved without one (a plan drafted before pinning): refused when it leaves to its default
    a parameter whose default changed on this endpoint (register default_changes), since what was approved is then
    unclear; naming the parameter, or approving the plan again, settles it. An entry with `when` (the model of an engine
    changed) is refused when the configuration runs those values, named or by default; only approving it again settles it.
    An entry with `always: true` (the model changed whatever the values) refuses every such configuration on its endpoints."""
    m = register.get(cfg["method_id"])
    v = cfg.get("method_version")
    if v is not None:
        if _major(v) != _major(m.version):
            return (f"{cfg['config_id']} was approved under {m.method_id} {v}, and the register now has {m.method_id} {m.version}, "
                    "whose model or defaults differ; draft the plan again and approve it")
        return None
    params = cfg.get("params") or {}
    for d in register.default_changes(m.method_id, endpoint):
        if d.get("always"):
            return (f"{cfg['config_id']} was approved without a recorded method version, and the model of {m.method_id} changed in "
                    f"{m.method_id} {d['version']} on {endpoint} endpoints ({d.get('note', '')}); approve the plan again "
                    f"(it then runs {m.method_id} {m.version})")
        when = d.get("when")
        if when:
            try:
                full = register.validate_params(m.method_id, params, endpoint)
            except Exception:              # invalid parameters are refused by the gate's own check
                full = params
            if all(full.get(k) == v for k, v in when.items()):
                said = ", ".join(f"{k} {v}" for k, v in when.items())
                return (f"{cfg['config_id']} was approved without a recorded method version and runs {said}, whose model changed in "
                        f"{m.method_id} {d['version']} on {endpoint} endpoints ({d.get('note', '')}); approve the plan again "
                        f"(it then runs {m.method_id} {m.version})")
            continue
        left = [p for p in d.get("params", []) if p not in params]
        if left:
            return (f"{cfg['config_id']} was approved without a recorded method version and leaves {', '.join(left)} to the default, "
                    f"which changed in {m.method_id} {d['version']} on {endpoint} endpoints ({d.get('note', '')}); approve the plan again "
                    f"(it then runs {m.method_id} {m.version}), or name {', '.join(left)} in the configuration")
    return None


def gate_plan(plan: dict, dataset: dict, register: MethodRegister, allow_pending: bool = False,
              dataset_dir: Path | None = None) -> list[str]:
    """All deterministic pre-execution checks. Raises ExecutionRefused with the first violated gate."""
    notes: list[str] = []
    check_plan(plan)
    warnings = check_dataset(dataset, dataset_dir)
    notes += [f"dataset warning: {w}" for w in warnings]
    if plan["status"] != "confirmed":
        raise ExecutionRefused(f"gate: plan status is {plan['status']!r}; only confirmed plans execute")
    dh = dataset_hash(dataset, dataset_dir)
    if plan["dataset_ref"]["data_hash"] != dh:
        raise ExecutionRefused("gate: dataset changed since the plan was drafted (hash mismatch); redraft the plan")
    blocking = [m for m in plan.get("missing_specifications", []) if m.get("blocking", True)]
    if blocking:
        raise ExecutionRefused("gate: plan has blocking missing specifications: " + "; ".join(m["field"] for m in blocking))
    endpoint = dataset["endpoint"]["type"]
    mismatch = estimand_endpoint_issues(plan, endpoint, dataset)
    if mismatch:
        raise ExecutionRefused("gate: estimand does not match the dataset's endpoint: " + "; ".join(mismatch))
    earliest: dict = {}                                      # the records' earliest follow-up time, read once
    for c in expand_configurations(plan):
        m = register.get(c["method_id"])
        if m.status != "ready":
            if allow_pending and m.status == "validation_pending":
                notes.append(f"development mode: {c['config_id']} uses {m.method_id} with status validation_pending")
            else:
                raise ExecutionRefused(f"gate: {c['config_id']} uses {m.method_id} with status {m.status}; not executable")
        if endpoint not in m.endpoints:
            raise ExecutionRefused(f"gate: {c['config_id']} uses {m.method_id}, which has no {endpoint} engine")
        issue = approval_issues(c, register, endpoint)
        if issue:
            raise ExecutionRefused("gate: " + issue)
        if m.method_id == "EB_PP" and not dataset.get("historical"):
            raise ExecutionRefused("gate: EB_PP requires at least one historical study")
        if m.method_id == "ELASTIC_PRIOR" and len(dataset.get("historical", [])) != 1:
            raise ExecutionRefused("gate: ELASTIC_PRIOR requires exactly one historical study (the paper's single-study elastic prior)")
        from ..data_route import with_engine            # an unpinned configuration: the engine the data choose
        full = register.validate_params(m.method_id, with_engine(m.method_id, c.get("params"), dataset), endpoint)
        if m.method_id == "LEAP":
            from ..register import leap_data_issues
            issues = leap_data_issues(dataset, dataset_dir)
            if issues:
                raise ExecutionRefused(f"gate: {c['config_id']}: " + "; ".join(issues))
        if m.method_id == "SREC":
            issues = _srec_gate_issues(dataset, plan, full, endpoint, dataset_dir, earliest)
            if issues:
                raise ExecutionRefused(f"gate: {c['config_id']}: " + "; ".join(issues))
        if m.method_id == "CWPP" and endpoint == "continuous":
            from ..register import cwpp_data_issues
            issues = cwpp_data_issues(dataset)
            other = sorted({r.get("quantity") for r in plan.get("decision_rules", [])} - {"mean_difference"})
            if other:
                issues.append("CWPP on a continuous endpoint reports mean_difference only; decision rule quantity not available: "
                              + ", ".join(map(str, other)))
            if issues:
                raise ExecutionRefused(f"gate: {c['config_id']}: " + "; ".join(issues))
        elif m.method_id in ("TAN_TWO_STEP", "CWPP"):
            from ..survival import external_control_issues
            issues = external_control_issues(m.method_id, dataset, plan.get("estimand"), dataset_dir, earliest, params=full)
            if issues:
                raise ExecutionRefused(f"gate: {c['config_id']}: " + "; ".join(issues))
        if endpoint == "survival":
            from ..survival import survival_param_issues
            issues = survival_param_issues(m.method_id, full, dataset, plan["execution"]["n_draws"])
        else:
            from ..register import endpoint_param_issues
            issues = endpoint_param_issues(m.method_id, full, endpoint)
        from ..data_route import engine_data_issues   # the engine the data allow, and only its settings
        issues = list(issues) + engine_data_issues(m.method_id, c.get("params"), dataset)
        if issues:
            raise ExecutionRefused(f"gate: {c['config_id']}: " + "; ".join(issues))
    return notes


def _srec_gate_issues(dataset: dict, plan: dict, params: dict, endpoint: str, dataset_dir: Path | None,
                      earliest: dict) -> list[str]:
    """What srec_records() and engine_srec() in engines/R/34_engine_srec.R refuse, checked before any fit: the data
    (register.srec_data_issues) and, for survival, t* and the time grid (survival.srec_survival_issues, shared with the
    planning tools and compare-all screening)."""
    from ..register import srec_data_issues
    issues = srec_data_issues(dataset)
    if endpoint != "survival" or issues:
        return issues
    from ..survival import srec_survival_issues
    return srec_survival_issues(dataset, plan.get("estimand"), params, dataset_dir, earliest)


def _envelope(cfg: dict, plan: dict, register: MethodRegister, data_hash: str, endpoint: str = "binary",
              dataset: dict | None = None) -> dict:
    raw = cfg.get("params") or {}
    if dataset is not None:
        # a plan from before engines were pinned: a method whose engine follows the data runs the one the data choose,
        # not the register default (data_route.with_engine; other methods unchanged)
        from ..data_route import with_engine
        raw = with_engine(cfg["method_id"], raw, dataset)
    params = register.validate_params(cfg["method_id"], raw, endpoint)
    cfg = dict(cfg, params=params)
    return {
        "config": cfg,
        "estimand": plan["estimand"],
        "execution": plan["execution"],
        "decision_rules": plan.get("decision_rules", []),
        "method_version": register.get(cfg["method_id"]).version,
        "data_hash": data_hash,
        "config_hash": config_hash(cfg, plan["estimand"], plan["execution"], plan.get("decision_rules")),
    }


def run_one(envelope: dict, dataset: dict, run_dir: Path, timeout: int = 1800, site: str = "local", run_id: str | None = None,
            on_status=None) -> dict:
    cid = envelope["config"]["config_id"]
    notify = (lambda st: on_status(cid, st)) if on_status else (lambda st: None)
    env_path = run_dir / f"{cid}.envelope.json"
    data_path = run_dir / "dataset.json"
    out_path = run_dir / f"{cid}.result.json"
    # Written for cluster fits too: the run folder alone must re-run every configuration (reproduce.R, analysis packages).
    env_path.write_text(json.dumps(envelope, indent=1))
    if not data_path.exists():
        data_path.write_text(json.dumps(dataset, indent=1))
    if site == "rockfish":
        from .remote import RemoteExecutionError, RockfishRunner
        try:
            notify("SUBMITTING")
            pl = dataset.get("participant_level") or {}
            extra = [run_dir / pl["path"]] if pl.get("path") and (run_dir / pl["path"]).exists() else []
            res = RockfishRunner().run_one(envelope, dataset, run_id or run_dir.name, run_dir / f"{cid}.rockfish", on_status=notify, extra_files=extra)
            notify("DONE" if res.get("status") == "ok" else "FAILED")
            return res
        except RemoteExecutionError as e:
            notify("FAILED")
            return {"schema_version": "0.1", "config_id": cid, "method_id": envelope["config"]["method_id"],
                    "method_version": envelope["method_version"], "engine": {"name": "none", "package": "borrowengines", "package_version": "0"},
                    "status": "failed", "error": f"remote execution failed: {e}",
                    "provenance": {"data_hash": envelope["data_hash"], "config_hash": envelope["config_hash"],
                                   "seed": envelope["execution"]["seed"], "n_draws": envelope["execution"]["n_draws"],
                                   "r_version": "unknown", "timestamp": dt.datetime.now().isoformat(), "runtime_s": 0.0, "executed_on": "rockfish"}}
    env = dict(os.environ, BORROWENGINES_ROOT=str(ENGINES_DIR))
    notify("RUNNING")

    def failed(msg: str) -> dict:
        notify("FAILED")
        return {"schema_version": "0.1", "config_id": cid, "method_id": envelope["config"]["method_id"],
                "method_version": envelope["method_version"], "engine": {"name": "none", "package": "borrowengines", "package_version": "0"},
                "status": "failed", "error": msg,
                "provenance": {"data_hash": envelope["data_hash"], "config_hash": envelope["config_hash"],
                               "seed": envelope["execution"]["seed"], "n_draws": envelope["execution"]["n_draws"],
                               "r_version": "unknown", "timestamp": dt.datetime.now().isoformat(), "runtime_s": 0.0, "executed_on": "local"}}

    t0 = dt.datetime.now()
    try:
        proc = subprocess.run([RSCRIPT, str(RUN_SCRIPT), "--envelope", str(env_path), "--data", str(data_path), "--out", str(out_path)],
                              cwd=str(ENGINES_DIR), env=env, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:  # a hung engine fails this configuration only; the other configurations still run
        (run_dir / f"{cid}.stderr.log").write_text(f"timed out after {timeout} s")
        return failed(f"engine timed out after {timeout} s")
    except OSError as e:  # Rscript missing or not executable
        return failed(f"could not start the R engine ({RSCRIPT}): {e}")
    (run_dir / f"{cid}.stderr.log").write_text(proc.stderr)
    if not out_path.exists():
        return failed(f"R process exited with {proc.returncode} after {(dt.datetime.now() - t0).total_seconds():.1f} s: {proc.stderr[-2000:]}")
    result = json.loads(out_path.read_text())
    result.setdefault("provenance", {}).setdefault("executed_on", "local")
    errs = schema_errors(result, "result")
    if errs:
        result["status"] = "failed"
        result["error"] = "result failed schema validation: " + "; ".join(errs)
    notify("DONE" if result["status"] == "ok" else "FAILED")
    return result


def _snapshot_participant_level(dataset: dict, dataset_dir: Path | None, run_dir: Path) -> dict:
    """Copy the participant-level file into the run directory and point the run's dataset copy at it.

    The engines resolve a relative path against the directory of the dataset.json they are given, so a run directory
    is self-contained; the gate has already checked that this exact file matches the plan's data hash.
    """
    pl = dataset.get("participant_level")
    if not pl:
        return dataset
    src = participant_level_path(dataset, dataset_dir)
    dst = run_dir / src.name
    shutil.copy2(src, dst)
    out = copy.deepcopy(dataset)
    out["participant_level"]["path"] = dst.name
    return out


def _check_sites(sites: list[str], rec: "RunRecord", run_dir: Path) -> None:
    """Gate: a plan routed (even partly) to Rockfish is refused up front when the cluster is not usable from this machine,
    instead of failing minutes later inside a job. DYNBORROW_SKIP_SITE_CHECK=1 disables the probe."""
    n_remote = sum(s == "rockfish" for s in sites)
    if not n_remote or os.environ.get("DYNBORROW_SKIP_SITE_CHECK") == "1":
        return
    cfg = RockfishConfig()
    try:
        chk = RockfishRunner(cfg).check()
    except Exception as e:  # ssh failure, timeout, unknown host
        shutil.rmtree(run_dir, ignore_errors=True)
        raise ExecutionRefused(
            f"site check: {n_remote} configuration(s) are routed to Rockfish (host '{cfg.host}') but it is not reachable from this machine: "
            f"{str(e).strip()[:200]}. Point DYNBORROW_ROCKFISH_HOST/PROJECT/JOBS at your own clone (.env.example), or set "
            f"DYNBORROW_FORCE_SITE=local to run everything here (Stan engines then need DYNBORROW_LOCAL_STAN=1).") from e
    if not (chk.get("project_ok") and chk.get("library_ok")):
        shutil.rmtree(run_dir, ignore_errors=True)
        raise ExecutionRefused(
            f"site check: Rockfish is reachable but {cfg.project} has no engines checkout or no R library "
            f"(project_ok={chk.get('project_ok')}, library_ok={chk.get('library_ok')}); run rockfish/setup_env.slurm there, "
            f"or set DYNBORROW_ROCKFISH_PROJECT to a clone that has it.")
    rec.gate_notes.append(f"site check: rockfish reachable via {chk.get('host')} ({chk.get('queued_jobs')} jobs queued for this user)")


def run_plan(plan: dict, dataset: dict, register: MethodRegister | None = None, out_root: Path | None = None,
             allow_pending: bool = False, workers: int = 1, dataset_dir: Path | None = None, on_status=None) -> RunRecord:
    register = register or MethodRegister()
    notes = gate_plan(plan, dataset, register, allow_pending=allow_pending, dataset_dir=dataset_dir)
    dh = dataset_hash(dataset, dataset_dir)
    run_id = dt.datetime.now().strftime("%Y%m%dT%H%M%S") + "-" + uuid.uuid4().hex[:6]
    run_dir = (out_root or RUNS_DIR) / run_id
    run_dir.mkdir(parents=True, exist_ok=False)
    rec = RunRecord(run_id=run_id, plan_id=plan["plan_id"], plan_hash=plan_hash(plan), data_hash=dh,
                    started_at=dt.datetime.now().isoformat(), gate_notes=notes, allow_pending=allow_pending)
    dataset = _snapshot_participant_level(dataset, dataset_dir, run_dir)
    # Written once before any worker starts; run_one's own write (for single calls) would otherwise race between workers.
    (run_dir / "dataset.json").write_text(json.dumps(dataset, indent=1))
    envelopes = [_envelope(c, plan, register, dh, dataset["endpoint"]["type"], dataset) for c in expand_configurations(plan)]
    force = os.environ.get("DYNBORROW_FORCE_SITE")
    sites = [force or register.get(e["config"]["method_id"]).site_for(e["config"]["params"].get("engine")) for e in envelopes]
    _check_sites(sites, rec, run_dir)
    rec.executed_calls = [{"config_id": e["config"]["config_id"], "method_id": e["config"]["method_id"],
                           "method_version": e["method_version"], "config_hash": e["config_hash"], "params": e["config"]["params"], "site": s}
                          for e, s in zip(envelopes, sites)]
    jobs = list(zip(envelopes, sites))
    if workers > 1:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            rec.results = list(ex.map(lambda js: run_one(js[0], dataset, run_dir, site=js[1], run_id=run_id, on_status=on_status), jobs))
    else:
        rec.results = [run_one(e, dataset, run_dir, site=s, run_id=run_id, on_status=on_status) for e, s in jobs]
    rec.finished_at = dt.datetime.now().isoformat()
    rec.comparison = anchor_positions(rec.results)
    (run_dir / "plan.json").write_text(json.dumps(plan, indent=1))
    (run_dir / "record.json").write_text(json.dumps(rec.to_dict(), indent=1))
    return rec
