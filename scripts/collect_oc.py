"""Fetch a finished OC grid from the cluster (or read a local directory), write examples/oc_full/<grid>/oc_summary.csv and figures.
Binary grids (grid_v1: one <scenario>.oc.json per array task) and bundled grids (rockfish/oc_bundle.slurm: task_<k>.tar.gz,
e.g. the continuous grid continuous_v1) are both read; a bundled grid is kept in the repository as one archive,
oc_results.tar.gz, plus the MAP-prior report map_priors.json when the job folder has one.
Usage: python scripts/collect_oc.py grid_v1 [--remote /scratch4/yxu70/qgao13/borrowing-oc/grid_v1] [--host rockfish] [--local-only]
--host local reads the job folder on this machine (e.g. collecting on Rockfish itself).
--add merges a run's configurations into the grid's existing oc_results.tar.gz (same scenarios; a configuration present in
both runs, e.g. the no_borrow reference, must agree in every field but its run time).
Track-S grids (the fair-start benchmark, docs/design/BENCHMARK_TRACK_S_BINARY.md: specs whose design block has track "S")
get their own columns (track_s_row: bank history, experiment and anchor, drift and effect in SD units, stage and role,
each configuration's own decision threshold, the extra paired differences as JSON, the mean borrowed patients of the
current-control posterior, engines/R/80_simulate.R sim_borrowed_patients; for the joint grids on the percentage-point
scale also drift_scale and drift_pp) and a cost ledger, cost_ledger.csv:
fits and engine seconds per stage x design x n_c x method. When the run kept per-replicate files (REPS_OUT=1 in
rockfish/oc_bundle.slurm), a Track-S grid also gets reps_scores.csv.gz, replicate-level decision scores kept compact:
the trial-only analysis's posterior probability in every screening replicate (every member of the trial-only threshold
family R2 has the same one, so R2 can be retuned at any threshold without refitting: scripts/calibrate_oc.py --r2-step),
and every configuration's in every evaluation replicate at drift 0 (paired outcomes for simultaneous bounds on the gains).
Certification needs only counts, so its replicates are not kept."""
import argparse, glob, hashlib, io, json, subprocess, tarfile
from pathlib import Path
import pandas as pd
from dynborrow import REPO_ROOT


def _run(host: str, cmd: str, text: bool):
    return subprocess.run(["bash", "-c", cmd] if host == "local" else ["ssh", "-o", "BatchMode=yes", host, cmd], capture_output=True, text=text)


def check_complete(expected: list | None, got: list, allow_incomplete: bool) -> None:
    """Stop when scenarios of the spec bundle have no result (unless allowed) or a scenario came back twice."""
    if len(set(got)) != len(got):
        raise SystemExit("duplicate scenario results: " + ", ".join(sorted({s for s in got if got.count(s) > 1})))
    missing = sorted(set(expected or []) - set(got))
    if missing:
        msg = f"{len(missing)} of {len(expected)} scenarios have no result (failed array tasks?): {', '.join(missing[:8])}{' ...' if len(missing) > 8 else ''}"
        if not allow_incomplete:
            raise SystemExit(msg + "; re-run them or pass --allow-incomplete")
        print("WARNING:", msg)


def merge_runs(old: dict, new: dict, name: str) -> dict:
    """One scenario's results from two runs with the same seeds: the configurations of `new` appended to `old`; a
    configuration in both must agree in every field except seconds (it is then the same computation)."""
    if old["scenario"] != new["scenario"]:
        raise SystemExit(f"{name}: the two runs simulated different scenarios")
    if old.get("reference_config") != new.get("reference_config"):   # paired differences are relative to the reference
        raise SystemExit(f"{name}: the runs have different paired references ({old.get('reference_config')} vs {new.get('reference_config')}); include it in both")
    have = {r["config_id"]: r for r in old["results"]}
    for r in new["results"]:
        o = have.get(r["config_id"])
        if o is None:
            old["results"].append(r)
        elif {k: v for k, v in o.items() if k != "seconds"} != {k: v for k, v in r.items() if k != "seconds"}:
            raise SystemExit(f"{name}: configuration {r['config_id']} differs between the runs")
    old.setdefault("merged_runs", []).append(new.get("provenance"))
    return old


def fetch(remote: str, host: str, dest: Path, allow_incomplete: bool = False, add: bool = False) -> None:
    """Copy the results of a finished grid into dest: loose *.oc.json files as they are, task tarballs merged into
    dest/oc_results.tar.gz (the per-replicate files stay in the job folder: about 250 MB, reproducible from the seed).
    A bundled grid is checked against its specs/index.txt before anything in dest is replaced."""
    ls = _run(host, f"cd {remote} && ls", True)
    if ls.returncode != 0:
        raise SystemExit(f"fetch failed: {ls.stderr[-500:]}")
    names = ls.stdout.split()
    bundled = any(n.startswith("task_") and n.endswith(".tar.gz") for n in names)
    expected = None
    if bundled:
        idx = _run(host, f"cat {remote}/specs/index.txt", True)
        expected = idx.stdout.split() if idx.returncode == 0 else None
    pattern = "task_*.tar.gz" + (" map_priors.json" if "map_priors.json" in names else "") if bundled else "*.oc.json"
    p = _run(host, f"cd {remote} && tar -cf - {pattern}", False)
    if p.returncode != 0:
        raise SystemExit(f"fetch failed: {p.stderr.decode(errors='replace')[-500:]}")
    with tarfile.open(fileobj=io.BytesIO(p.stdout), mode="r:") as outer:
        if not bundled:
            outer.extractall(dest, filter="data")
            return
        members, reps, map_priors = {}, {}, None
        for m in outer.getmembers():
            f = outer.extractfile(m)
            if m.name == "map_priors.json":
                map_priors = f.read()
                continue
            try:
                with tarfile.open(fileobj=io.BytesIO(f.read()), mode="r:gz") as inner:
                    for im in inner.getmembers():
                        if im.name.endswith(".oc.json"):
                            members[Path(im.name).name] = inner.extractfile(im).read()
                        elif im.name.endswith(".reps.csv.gz"):
                            reps[Path(im.name).name[: -len(".reps.csv.gz")]] = inner.extractfile(im).read()
            except (tarfile.TarError, EOFError, OSError) as e:
                raise SystemExit(f"{m.name} is not a readable tarball ({e}); check that array task") from e
    check_complete(expected, [name[: -len(".oc.json")] for name in members], allow_incomplete)
    refused = _run(host, f"cat {remote}/specs/refused.csv", True)   # Track S: scenarios / histories the generator refused
    if refused.returncode == 0 and refused.stdout.strip():
        (dest / "refused.csv").write_text(refused.stdout)
    if add:
        with tarfile.open(dest / "oc_results.tar.gz", "r:gz") as t:
            existing = {m.name: t.extractfile(m).read() for m in t.getmembers() if m.name.endswith(".oc.json")}
        if set(existing) != set(members):
            raise SystemExit(f"--add needs the same scenarios: {len(set(members) - set(existing))} new, {len(set(existing) - set(members))} missing")
        members = {n: json.dumps(merge_runs(json.loads(existing[n]), json.loads(members[n]), n), indent=1).encode() for n in members}
    # scores first: a conflict must stop the collection before anything in dest is replaced
    scores = track_s_scores({n[: -len(".oc.json")]: json.loads(b) for n, b in members.items()}, reps) if reps else None
    if scores is not None and add and (dest / "reps_scores.csv.gz").exists():   # merge: a replicate in both runs must agree
        old = pd.read_csv(dest / "reps_scores.csv.gz")
        both = old.merge(scores, on=["scenario", "stage", "config", "rep"], suffixes=("_old", "_new"))
        if not ((both.prob_old == both.prob_new) | (both.prob_old.isna() & both.prob_new.isna())).all():
            raise SystemExit("--add: replicate-level scores differ between the runs for the same scenario, configuration and replicate")
        scores = pd.concat([old, scores], ignore_index=True).drop_duplicates(["scenario", "stage", "config", "rep"])
    if map_priors is not None and not add:
        (dest / "map_priors.json").write_bytes(map_priors)
    with tarfile.open(dest / "oc_results.tar.gz", "w:gz") as out:
        for name in sorted(members):
            info = tarfile.TarInfo(name); info.size = len(members[name]); info.mtime = 0
            out.addfile(info, io.BytesIO(members[name]))
    print(f"{len(members)} scenario results -> {_shown(dest / 'oc_results.tar.gz')}")
    if scores is not None:
        scores.to_csv(dest / "reps_scores.csv.gz", index=False)
        print(f"{len(scores):,} replicate-level scores -> {_shown(dest / 'reps_scores.csv.gz')}")
    elif not add and (dest / "reps_scores.csv.gz").exists():   # results replaced without scores: older scores would not match them
        (dest / "reps_scores.csv.gz").unlink()
        print("removed the previous reps_scores.csv.gz: this run kept no per-replicate files (REPS_OUT=1 keeps them)")


def _shown(path: Path):
    return path.relative_to(REPO_ROOT) if path.is_relative_to(REPO_ROOT) else path


def track_s_scores(results: dict, reps: dict) -> pd.DataFrame | None:
    """Replicate-level decision scores of a Track-S run (scenario, stage, config, rep, prob): screening = the no_borrow
    configuration's posterior probability (shared by every trial-only threshold member), evaluation = every
    configuration at drift 0. None for a grid that is not Track S."""
    parts = []
    for sid, raw in sorted(reps.items()):
        d = results.get(sid)
        des = (d or {}).get("scenario", {}).get("design", {})
        if des.get("track") != "S":
            return None
        stage = des.get("stage")
        if stage == "screen":
            keep = ["no_borrow"]
        elif stage == "evaluate" and abs(des.get("hist_shift_sd", 1)) < 1e-9:
            keep = [r["config_id"] for r in d["results"]]
        else:
            continue
        t = pd.read_csv(io.BytesIO(raw), compression="gzip", usecols=["rep", "config_id", "prob"])
        t = t[t.config_id.isin(keep)].rename(columns={"config_id": "config"})
        parts.append(t.assign(scenario=sid, stage=stage)[["scenario", "stage", "config", "rep", "prob"]])
    return pd.concat(parts, ignore_index=True) if parts else None


def load_results(dest: Path) -> list:
    archive = dest / "oc_results.tar.gz"
    if archive.exists():
        with tarfile.open(archive, "r:gz") as t:
            return [json.load(t.extractfile(m)) for m in sorted(t.getmembers(), key=lambda m: m.name) if m.name.endswith(".oc.json")]
    return [json.load(open(f)) for f in sorted(glob.glob(str(dest / "*.oc.json")))]


def binary_row(d: dict, r: dict) -> dict:
    """grid_v1's columns, unchanged; a configuration whose fits all failed keeps its counts with empty metrics."""
    sc = d["scenario"]
    eff = round(sc["p_treatment"] - sc["p_control"], 2)
    hist = sc["historical"][1] if len(sc["historical"]) > 1 else sc["historical"][0]
    rate = hist["p"] if "p" in hist else hist["x"] / hist["n"]
    return {"scenario": sc["scenario_id"], "n_control": sc["n_control"], "history": sc.get("design", {}).get("history", "homog"),
            "effect": eff, "hist_shift": round(rate - sc["p_control"], 2), "config": r["config_id"], "method": r["method_id"], "reps": r["fitted"],
            "failed": r["failed"], "rejection_rate": r.get("rejection_rate"), "rejection_mc_se": r.get("rejection_mc_se"), "rejection_is": r.get("rejection_is"),
            "coverage": r.get("coverage_rd"), "coverage_mc_se": r.get("coverage_mc_se"), "bias": r.get("bias_rd"), "rmse": r.get("rmse_rd"),
            "width": r.get("mean_interval_width"), "mean_weight": r.get("mean_weight"), "weight_definition": r.get("weight_definition"),
            "seconds": r["seconds"]}


def track_s_row(d: dict, r: dict) -> dict:
    """One configuration of one Track-S binary scenario (bank history, fixed). rejection_rule_probability is the
    configuration's own threshold (the trial-only reference family) or the spec's rule; paired holds the extra paired
    differences (simulate.R paired_references) as JSON."""
    sc = d["scenario"]; des = sc["design"]; bank = des["bank"]
    g = lambda k: r.get(k)
    return {"scenario": sc["scenario_id"], "endpoint": "binary", "track": "S", "stage": des.get("stage"), "role": des.get("role"),
            "experiment": des.get("experiment"), "design": bank["design"], "history": bank["history_id"], "history_k": bank["k"],
            "anchor_rate": des.get("anchor_rate"), "realized_rate": des.get("realized_rate"), "sd_reference": des.get("sd_reference"),
            "n_control": sc["n_control"], "n_treatment": sc["n_treatment"], "effect_sd": des.get("effect_sd"), "hist_shift_sd": des.get("hist_shift_sd"),
            "drift_scale": des.get("drift_scale"), "drift_pp": des.get("drift_pp"),
            "true_p_control": sc["p_control"], "true_p_treatment": sc["p_treatment"], "true_rd": d["truth"]["true_effect"],
            "config": r["config_id"], "method": r["method_id"], "rule_probability": r.get("rule_probability", d["truth"]["rule"]["probability"]),
            "reps": r["fitted"], "attempted": r["reps"], "failed": r["failed"], "failure_rate": g("failure_rate"), "warned": g("warned"),
            "first_error": g("first_error"), "first_warning": g("first_warning"),
            "metric_n": json.dumps(r["metric_n"]) if r.get("metric_n") else None, "reference_config": d.get("reference_config"), "paired_n": g("paired_n"),
            "rejection_rate": g("rejection_rate"), "rejection_rate_mc_se": g("rejection_mc_se"), "rejection_is": g("rejection_is"),
            "coverage": g("coverage"), "coverage_mc_se": g("coverage_mc_se"), "bias": g("bias"), "bias_mc_se": g("bias_mc_se"),
            "rmse": g("rmse"), "rmse_mc_se": g("rmse_mc_se"), "width": g("mean_interval_width"), "width_mc_se": g("width_mc_se"),
            "mean_weight": g("mean_weight"), "weight_definition": g("weight_definition"), "mean_post_inf_weight": g("mean_posterior_informative_weight"),
            "mean_prior_ess": g("mean_prior_ess"), "mean_borrowed_fraction": g("mean_borrowed_fraction"),
            "mean_borrowed_patients": g("mean_borrowed_patients"), "borrowed_patients_mc_se": g("borrowed_patients_mc_se"),
            "rejection_diff_vs_reference": g("rejection_diff_vs_reference"), "rejection_diff_mc_se": g("rejection_diff_mc_se"),
            "mse_diff_vs_reference": g("mse_diff_vs_reference"), "mse_diff_mc_se": g("mse_diff_mc_se"),
            "paired": json.dumps(r["paired_differences"]) if r.get("paired_differences") else None,
            "params": json.dumps(r.get("params", {}), sort_keys=True), "map_cache": (d.get("provenance") or {}).get("map_cache"),
            "map_priors_digest": map_priors_digest(d), "seconds": g("seconds"), **engine_commit_of(d)}


ENGINE_COMMIT = None   # --engine-commit: the checkout the runs used, for runs whose results do not record it


def engine_commit_of(d: dict) -> dict:
    """The engine commit of one Track-S result and where it comes from: recorded by the run (provenance engine_commit), given
    to the collector (--engine-commit), or the one the spec bundle was written for (make_oc_grid.py --joint stamps
    design engine_commit). Two of them that disagree stop the collection: rows of different engines must never mix."""
    found = [(s, str(v)) for s, v in (("run", (d.get("provenance") or {}).get("engine_commit")), ("collector", ENGINE_COMMIT),
                                       ("bundle", d["scenario"].get("design", {}).get("engine_commit"))) if v]
    for s, v in found[1:]:
        if not (v.startswith(found[0][1]) or found[0][1].startswith(v)):
            raise SystemExit(f"{d['scenario']['scenario_id']}: engine commit {found[0][1]} ({found[0][0]}) but {v} ({s})")
    return {"engine_commit": found[0][1] if found else None, "engine_commit_source": found[0][0] if found else None}


def map_priors_digest(d: dict) -> str | None:
    """A digest of the MAP priors a fixed-history run held (simulate.R map_priors: every prior of the frozen cache, with
    its fit seed and mixture), so two runs can be checked to have used the same MAP priors, not only the same file path."""
    mp = d.get("map_priors")
    return hashlib.sha256(json.dumps(mp, sort_keys=True).encode()).hexdigest()[:16] if mp else None


def cost_ledger(df: pd.DataFrame) -> pd.DataFrame:
    """Fits and engine seconds per stage x design x n_c x method (Track S). engine_seconds is the elapsed time inside
    the engines (run_configuration) summed over replicates, on one core per array task (so close to CPU time); R
    start-up, data generation and the MAP prefit are not in it (the prefit has its own log)."""
    g = df.groupby(["stage", "design", "n_control", "method"], sort=False)
    out = g.agg(configurations=("config", "nunique"), scenarios=("scenario", "nunique"), fits=("attempted", "sum"),
                failed=("failed", "sum"), engine_seconds=("seconds", "sum")).reset_index()
    out["engine_seconds_per_1000_fits"] = 1000 * out.engine_seconds / out.fits
    return out


def track_s_report(df: pd.DataFrame, dest: Path) -> None:
    led = cost_ledger(df)
    led.to_csv(dest / "cost_ledger.csv", index=False)
    tot = df.groupby("method")[["seconds", "attempted"]].sum()
    by_method = (1000 * tot.seconds / tot.attempted).sort_values()
    print(f"\nTrack S: {df.scenario.nunique()} scenarios, {df.history.nunique()} histories, stages {', '.join(sorted(df.stage.unique()))}; "
          f"failed fits {int(df.failed.sum())} of {int(df.attempted.sum()):,}; engine time {df.seconds.sum() / 3600:.1f} h (one core per task)")
    print("engine seconds per 1,000 fits by method:", ", ".join(f"{m} {v:.1f}" for m, v in by_method.items()))
    print(f"wrote {(dest / 'cost_ledger.csv').relative_to(REPO_ROOT) if dest.is_relative_to(REPO_ROOT) else dest / 'cost_ledger.csv'}; "
          "scripts/calibrate_oc.py selects, scripts/certify_calibration.py certifies")


def continuous_row(d: dict, r: dict) -> dict:
    """One configuration of one continuous scenario. Raw metrics are in outcome units; the *_sd columns divide by the
    true current-control SD, with bias signed in the benefit direction (positive = the estimate favours the treatment
    more than the truth does), so histories on different scales read together. MC SEs are <metric>_mc_se."""
    sc = d["scenario"]; des = sc.get("design", {}); sigma = float(sc["sd_control"])
    direction = sc["endpoint"].get("direction", "higher_is_better"); sign = 1.0 if direction == "higher_is_better" else -1.0
    g = lambda k: r.get(k)
    row = {"scenario": sc["scenario_id"], "endpoint": "continuous", "history": des.get("history"), "history_mode": d.get("history_mode"),
           "current_sd": sc.get("current_sd", "sampled"), "n_control": sc["n_control"], "n_treatment": sc["n_treatment"], "sigma": sigma,
           "direction": direction, "effect_sd": des.get("effect_sd"), "hist_shift_sd": des.get("hist_shift_sd"), "hist_mean": des.get("hist_mean"),
           "true_mean_control": sc["mean_control"], "true_md": d["truth"]["true_effect"],
           "config": r["config_id"], "method": r["method_id"], "reps": r["fitted"], "attempted": r["reps"], "failed": r["failed"],
           "failure_rate": g("failure_rate"), "failure_rate_mc_se": g("failure_rate_mc_se"), "failure_rate_upper95": g("failure_rate_upper95"),
           "warned": g("warned"), "first_error": g("first_error"), "first_warning": g("first_warning"),
           "metric_n": json.dumps(r["metric_n"]) if r.get("metric_n") else None, "reference_config": d.get("reference_config"), "paired_n": g("paired_n"),
           "rejection_rate": g("rejection_rate"), "rejection_rate_mc_se": g("rejection_mc_se"), "rejection_is": g("rejection_is"),
           "coverage": g("coverage"), "coverage_mc_se": g("coverage_mc_se"),
           "bias": g("bias"), "bias_mc_se": g("bias_mc_se"), "rmse": g("rmse"), "rmse_mc_se": g("rmse_mc_se"),
           "width": g("mean_interval_width"), "width_mc_se": g("width_mc_se"),
           "mean_weight": g("mean_weight"), "mean_weight_mc_se": g("weight_mc_se"), "weight_definition": g("weight_definition"),
           "mean_post_inf_weight": g("mean_posterior_informative_weight"), "mean_post_inf_weight_mc_se": g("posterior_informative_weight_mc_se"),
           "mean_prior_ess": g("mean_prior_ess"), "mean_prior_ess_mc_se": g("prior_ess_mc_se"),
           "mean_prior_ess_sigma": g("mean_prior_ess_sigma"), "mean_prior_ess_sigma_mc_se": g("prior_ess_sigma_mc_se"),
           "mean_borrowed_fraction": g("mean_borrowed_fraction"), "mean_borrowed_fraction_mc_se": g("borrowed_fraction_mc_se"),
           "mean_precision_gain": g("mean_precision_gain"), "mean_precision_gain_mc_se": g("precision_gain_mc_se"),
           "rejection_diff_vs_reference": g("rejection_diff_vs_reference"), "rejection_diff_mc_se": g("rejection_diff_mc_se"),
           "mse_diff_vs_reference": g("mse_diff_vs_reference"), "mse_diff_mc_se": g("mse_diff_mc_se"), "seconds": g("seconds")}
    scale = lambda v, f=1.0: None if v is None else f * v / sigma   # every field on its own: an MC SE is null with one fitted replicate
    row.update(bias_sd=scale(row["bias"], sign), bias_sd_mc_se=scale(row["bias_mc_se"]), rmse_sd=scale(row["rmse"]),
               rmse_sd_mc_se=scale(row["rmse_mc_se"]), width_sd=scale(row["width"]), width_sd_mc_se=scale(row["width_mc_se"]))
    return row


def binary_report(df: pd.DataFrame, dest: Path) -> None:
    # headline tables: type I error and power by method x shift, per (n_control, history)
    for (n_c, hist), sub in df.groupby(["n_control", "history"]):
        for kind in ("type_I_error", "power"):
            t = sub[sub.rejection_is == kind].pivot_table(index="config", columns="hist_shift", values="rejection_rate")
            if not t.empty:
                print(f"\n{kind}  n_control={n_c}  history={hist}  (rows: configuration, columns: historical shift)")
                print(t.round(3).to_string())
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        configs = list(dict.fromkeys(df["config"]))
        for metric, ylab, ref in (("rejection_rate", "P(declare superiority)", 0.025), ("coverage", "95% interval coverage", 0.95), ("rmse", "RMSE of RD estimate", None)):
            panels = sorted(df.groupby(["n_control", "history", "effect"]).groups.keys())
            fig, axes = plt.subplots(2, len(panels) // 2, figsize=(4.2 * len(panels) // 2, 7), sharey=(metric != "rmse")); axes = axes.ravel()
            for ax, key in zip(axes, panels):
                sub = df[(df.n_control == key[0]) & (df.history == key[1]) & (df.effect == key[2])]
                for c in configs:
                    s = sub[sub.config == c].sort_values("hist_shift")
                    ax.errorbar(s.hist_shift, s[metric], yerr=s[metric + "_mc_se"] if metric + "_mc_se" in s else None, marker="o", ms=3, lw=1, capsize=2, label=c)
                if ref is not None and (metric != "rejection_rate" or key[2] == 0): ax.axhline(ref, color="#888", ls=":", lw=1)
                ax.set_title(f"n_c={key[0]}, history {key[1]}, effect {key[2]:+.2f}", fontsize=9); ax.grid(alpha=0.3); ax.set_xlabel("historical shift")
            axes[0].set_ylabel(ylab); axes[0].legend(fontsize=7)
            fig.suptitle(f"{ylab} by historical shift; {int(df.reps.min())}-{int(df.reps.max())} replicates per point; error bars = Monte Carlo SE", fontsize=10)
            fig.tight_layout(); fig.savefig(dest / f"oc_{metric}.png", dpi=150); plt.close(fig)
        print("figures:", ", ".join(f"oc_{m}.png" for m in ("rejection_rate", "coverage", "rmse")))
    except Exception as e:  # figures are a convenience; the CSV is the deliverable
        print("figure step skipped:", e)


# line style per continuous configuration: one colour per method family, dashed = the second setting
CONT_STYLE = {"no_borrow": ("#6B7280", "-"), "full_pool": ("#111827", "-"), "pp_a0_0.25": ("#2563EB", "--"), "pp_a0_0.5": ("#2563EB", "-"),
              "rmap_w0.2": ("#059669", "-"), "rmap_w0.5": ("#059669", "--"), "rmap_w0.2_tau8": ("#84CC16", "-"), "rmap_w0.5_tau8": ("#84CC16", "--"),
              "sam_d0.25sd": ("#EA580C", "--"), "sam_d0.5sd": ("#EA580C", "-"), "ttp_a0.05": ("#B7791F", "-"),
              "discount_weibull": ("#DB2777", "-"), "npp": ("#1F5FA8", "-"), "commensurate": ("#7C3AED", "-")}
HISTORY_TITLES = {"homog3": "homogeneous 3 x 100", "hetero3": "heterogeneous 3 x 100", "single1": "single study x 300",
                  "crohn": "Crohn placebo history (6 studies)"}


def continuous_report(df: pd.DataFrame, dest: Path) -> None:
    main = df[df.current_sd == "sampled"]
    for (hist, n_c), sub in main.groupby(["history", "n_control"], sort=False):
        for kind in ("type_I_error", "power"):
            t = sub[sub.rejection_is == kind].pivot_table(index="config", columns="hist_shift_sd", values="rejection_rate", sort=False)
            if not t.empty:
                print(f"\n{kind}  history={hist}  n_control={n_c}  (rows: configuration, columns: drift in SDs, history better than current control)")
                print(t.round(3).to_string())
    null = main[main.rejection_is == "type_I_error"]
    worst = null.loc[null.groupby(["history", "n_control", "config"], sort=False)["rejection_rate"].idxmax()]
    print("\nlargest type I error over the evaluated drifts, with the drift where it occurs (the first drift in a tie):")
    cell = worst.assign(at=[f"{r:.3f} ({d:+g})" for r, d in zip(worst.rejection_rate, worst.hist_shift_sd)])
    print(cell.pivot_table(index="config", columns=["history", "n_control"], values="at", aggfunc="first", sort=False).to_string())
    print(f"\nfailed fits: {int(df.failed.sum())} of {int(df.attempted.sum()):,}; replicates with warnings: {int(df.warned.fillna(0).sum()):,}")
    if main.config.nunique() > len(CONT_STYLE):   # a calibration grid (hyperparameter ladders): scripts/calibrate_oc.py summarises it
        print(f"figure step skipped: {main.config.nunique()} configurations")
        return
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        hists = [h for h in HISTORY_TITLES if h in set(main.history)]; ncs = sorted(main.n_control.unique())
        figs = (("type1", "type_I_error", "rejection_rate", "type I error (effect 0)", 0.025), ("power", "power", "rejection_rate", "power (effect 0.4 SD)", None),
                ("coverage", "type_I_error", "coverage", "95% interval coverage (effect 0)", 0.95), ("rmse", "type_I_error", "rmse_sd", "RMSE of the mean difference, in SDs (effect 0)", None),
                ("precision_gain", "type_I_error", "mean_precision_gain", "posterior precision gain (patients)", 0.0))
        for tag, kind, metric, ylab, ref in figs:
            fig, axes = plt.subplots(len(hists), len(ncs), figsize=(6.2 * len(ncs), 3.6 * len(hists)), sharex=True, squeeze=False)
            for i, h in enumerate(hists):
                for j, n_c in enumerate(ncs):
                    ax = axes[i][j]; sub = main[(main.history == h) & (main.n_control == n_c) & (main.rejection_is == kind)]
                    for c in dict.fromkeys(sub.config):
                        s = sub[sub.config == c].sort_values("hist_shift_sd"); col, ls = CONT_STYLE.get(c, ("#999999", ":"))
                        se = s.get(metric + "_mc_se")
                        ax.errorbar(s.hist_shift_sd, s[metric], yerr=se if se is not None else None, color=col, ls=ls, marker="o", ms=2.5, lw=1.2, capsize=1.5, label=c)
                    if ref is not None: ax.axhline(ref, color="#888", ls=":", lw=1)
                    ax.axvline(0, color="#ccc", lw=0.8); ax.grid(alpha=0.3)
                    ax.set_title(f"{HISTORY_TITLES[h]}, n_c = {n_c}", fontsize=9)
                    if i == len(hists) - 1: ax.set_xlabel("history better than current control by (SDs); < 0 favours the treatment")
                    if j == 0: ax.set_ylabel(ylab, fontsize=8)
            axes[0][0].legend(fontsize=7, ncol=2)
            note = " (current-control patient equivalents, effect 0)" if tag == "precision_gain" else ""
            fig.suptitle(f"Continuous endpoint, fixed history: {ylab}{note}; {int(main.reps.min())}-{int(main.reps.max())} replicates per point; error bars = Monte Carlo SE", fontsize=10)
            fig.tight_layout(); fig.savefig(dest / f"oc_{tag}.png", dpi=140); plt.close(fig)
        known = df[df.current_sd == "true"]
        if not known.empty:
            fig, axes = plt.subplots(1, len(ncs), figsize=(6.2 * len(ncs), 3.8), squeeze=False)
            for j, n_c in enumerate(ncs):
                ax = axes[0][j]
                for c in ("no_borrow", "full_pool", "pp_a0_0.5", "rmap_w0.2", "sam_d0.5sd"):
                    for sd_mode, ls in (("sampled", "-"), ("true", "--")):
                        s = df[(df.history == "homog3") & (df.n_control == n_c) & (df.rejection_is == "type_I_error") & (df.config == c) & (df.current_sd == sd_mode)].sort_values("hist_shift_sd")
                        ax.errorbar(s.hist_shift_sd, s.rejection_rate, yerr=s.rejection_rate_mc_se, color=CONT_STYLE[c][0], ls=ls, marker="o", ms=2.5, lw=1.2, capsize=1.5,
                                    label=f"{c} ({'known SD' if sd_mode == 'true' else 'plug-in SD'})")
                ax.axhline(0.025, color="#888", ls=":", lw=1); ax.grid(alpha=0.3); ax.set_title(f"homogeneous history, n_c = {n_c}", fontsize=9)
                ax.set_xlabel("history better than current control by (SDs)")
            axes[0][0].set_ylabel("type I error"); axes[0][0].legend(fontsize=6, ncol=2)
            fig.suptitle("Plug-in SD (solid) vs known SD (dashed): the same replicates, only the arm SDs differ", fontsize=10)
            fig.tight_layout(); fig.savefig(dest / "oc_known_sd.png", dpi=140); plt.close(fig)
        print("figures:", ", ".join(sorted(p.name for p in dest.glob("oc_*.png"))))
    except Exception as e:  # figures are a convenience; the CSV is the deliverable
        print("figure step skipped:", e)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("grid")
    ap.add_argument("--remote", default=None)
    ap.add_argument("--host", default="rockfish")
    ap.add_argument("--local-only", action="store_true")
    ap.add_argument("--allow-incomplete", action="store_true", help="collect even when scenarios of the spec bundle are missing")
    ap.add_argument("--add", action="store_true", help="merge the fetched configurations into the existing oc_results.tar.gz")
    ap.add_argument("--engine-commit", default=None, help="Track S: the engine checkout the runs used (the pilot: 711db47), for results "
                    "that do not record it; it must agree with the bundle's stamp")
    a = ap.parse_args()
    global ENGINE_COMMIT
    ENGINE_COMMIT = a.engine_commit
    dest = REPO_ROOT / "examples" / "oc_full" / a.grid; dest.mkdir(parents=True, exist_ok=True)
    if not a.local_only:
        fetch(a.remote or f"/scratch4/yxu70/qgao13/borrowing-oc/{a.grid}", a.host, dest, a.allow_incomplete, a.add)
    results = load_results(dest)
    check_complete(None, [d["scenario"]["scenario_id"] for d in results], a.allow_incomplete)
    row = lambda d, r: (continuous_row(d, r) if d.get("endpoint") == "continuous"
                        else track_s_row(d, r) if d["scenario"].get("design", {}).get("track") == "S" else binary_row(d, r))
    rows = [row(d, r) for d in results for r in d["results"]]
    df = pd.DataFrame(rows)
    if df.empty:
        raise SystemExit("no results")
    df.to_csv(dest / "oc_summary.csv", index=False)
    print(f"{df.scenario.nunique()} scenarios, {len(df)} rows -> {dest.relative_to(REPO_ROOT)}/oc_summary.csv")
    if "track" in df and (df.track == "S").all():
        track_s_report(df, dest)
        return
    (continuous_report if "endpoint" in df and (df.endpoint == "continuous").all() else binary_report)(df, dest)


if __name__ == "__main__":
    main()
