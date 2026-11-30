"""Freeze, certify and evaluate calibrated settings (Track S, binary; docs/design/BENCHMARK_TRACK_S_BINARY.md).

The fair-start protocol's screen / freeze / certify (Codex design review, round 1 finding 3 and Q5; round 2 findings 1
and 2; Steve's decisions of 2026-10-31). Contract:
  Freeze  per budget (cap), history, n_c and method, the setting scripts/calibrate_oc.py chooses on the screening grid
          (slack s: qualify if the largest observed type I error over the window is <= cap - s), plus the trial-only
          references R1 (no borrowing at the 0.975 rule) and R2 (the no-borrowing threshold family's choice at the same
          budget). Written to frozen.csv before any certification replicate is drawn. A method with no qualifying setting
          is "not frozen" and nothing is certified for it.
  Certify the frozen settings rerun on the certification seed stream (data and engine seeds disjoint from screening and
          evaluation) under the null at every point of the acceptance set G = the window's drifts and their midpoints,
          -0.5, -0.4375, ..., +0.5 SD (17 points), with the fixed history and the declared nuisance values. At each
          point: the one-sided Clopper-Pearson upper bound for the type I error at level 1 - delta / |G| (Bonferroni over
          G; delta = 0.05: simultaneous 95% confidence per frozen procedure). A failed fit or a replicate without a
          decision counts as a rejection here, so the bound holds whatever it would have decided. "Certified at cap c on
          G" = every bound <= c. This is gridwise Monte Carlo certification: nothing is claimed between grid points, for
          other nuisance values, or for the composite null. Stress points (+-0.75 SD where the domain allows) get the same
          bounds but are outside pass / fail. A procedure that fails is reported "uncertified" with its bounds and is never
          replaced by another candidate. joint_status states the same with Bonferroni over every frozen procedure x point
          of the report at that budget.
  Evaluate the frozen settings on the evaluation seed stream with the effect 0.4 SD at the window drifts: power at drift
          0 with its MC SE, the paired gain over R1 and over R2 (gain over the calibrated trial-only reference, not a gain
          "attributable to borrowing"), the mean power over the window.
  Experiments  --experiment chooses where the frozen settings are certified and evaluated: by default the screening
          grid's own experiment; "repeated" after a conditional screening is the deployable repeated-history algorithm
          (Codex round 2, finding 4: the tuning sees only the realized history and the declared design, the evaluation
          holds the population fixed and measures drift from the population rate). Screening on the repeated grid itself
          tunes with the population rate known (oracle-assisted) and is labelled so in frozen.csv.
  Plan    reps_needed.csv: certification replicates for a 90% chance to certify a procedure whose true worst-point type I
          error is cap - s, for several s (one worst point; several near-worst points need more), and the same at each
          procedure's fresh worst-point estimate.
Usage:
  python scripts/certify_calibration.py specs <screen_grid> <cert_grid> --out <specs dir> [--caps 0.05] [--slack 0.01]
         [--slack-fraction 0.2] [--reps 2000] [--eval-reps 2000] [--experiment conditional|repeated] [--map-cache <rds>]
         writes <cert_grid>/frozen.csv (never overwritten) and freeze.json (the freeze record: inputs, checksums of the
         screening summary, the MAP cache and the specs, the code commit) and <out>/specs.jsonl, index.txt, refused.csv
  python scripts/certify_calibration.py report <cert_grid> [--delta 0.05]
         (its bounds are simultaneous over that report's budgets only)
  python scripts/certify_calibration.py claims <cert_grid> [<cert_grid> ...] --out <grid>
         one simultaneous family over separately run budget grids: writes <grid>/claims.csv
  python scripts/certify_calibration.py frontier-specs <frontier list .csv> --out <specs dir> [--reps 2000] [--eval-reps 2000]
         [--experiment conditional|repeated] [--map-cache <rds>]
         the joint grids (benchmark/param_sensitivity/JOINT_DESIGN.md): the frontier settings that
         benchmark/param_sensitivity/joint_summarize.py listed, certified and evaluated like frozen settings (the list is
         the freeze, written before any certification replicate); each method's own zero end that is another analysis
         (commensurate without external data, test-then-pool alpha 1) runs beside them and is paired in the evaluation;
         a listed robust MAP setting needs --map-cache holding the MAP priors the screening run used (the list's digest,
         checked against the file before any spec is written); writes <out>/specs.jsonl, index.txt, refused.csv and
         frontier_freeze.json
         reads <cert_grid>/oc_summary.csv (scripts/collect_oc.py) and frozen.csv; writes certification.csv,
         certification_points.csv, evaluation.csv, reps_needed.csv
Grid names are folders under examples/oc_full/; run the specs with rockfish/oc_bundle.slurm (MAP_CACHE: the screening
grid's prefit cache, so a frozen robust MAP setting keeps its MAP prior)."""
import argparse, hashlib, importlib.util, json, os, shutil, subprocess, tempfile
from pathlib import Path
import pandas as pd
from scipy import stats
from dynborrow import REPO_ROOT
from dynborrow.sim import track_s_binary as ts

N_G = len(ts.G_DRIFTS)
SLACK_FRACTIONS = (0.1, 0.2, 0.3)   # slack as a fraction of the cap (the protocol's reference: 0.2)
R1 = "no_borrow"


def _calibrate_module():
    spec = importlib.util.spec_from_file_location("_calibrate_oc", Path(__file__).with_name("calibrate_oc.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def map_cache_digest(path) -> str | None:
    """The digest scripts/collect_oc.py gives the MAP priors a run held (map_priors_digest), computed from a prefit cache
    file before any replicate is drawn: engines/exec/map_priors.R lists the file's priors exactly as exec/simulate.R
    reports them for a run given that file (fit seeds and mixtures included, so a refit with another seed differs)."""
    spec = importlib.util.spec_from_file_location("_collect_oc", Path(__file__).with_name("collect_oc.py"))
    collect = importlib.util.module_from_spec(spec); spec.loader.exec_module(collect)
    rscript = os.environ.get("DYNBORROW_RSCRIPT") or shutil.which("Rscript") or "/usr/local/bin/Rscript"   # as dynborrow.engine.runner
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "map_priors.json"
        r = subprocess.run([rscript, str(REPO_ROOT / "engines" / "exec" / "map_priors.R"), "--map-cache", str(Path(path).resolve()), "--out", str(out)],
                           capture_output=True, text=True, cwd=REPO_ROOT / "engines",   # renv activates in the working directory
                           env=dict(os.environ, BORROWENGINES_ROOT=str(REPO_ROOT / "engines")))
        if r.returncode != 0 or not out.exists():
            raise SystemExit(f"could not list the MAP priors of {path}: {(r.stderr or r.stdout)[-800:]}")
        return collect.map_priors_digest(json.loads(out.read_text()))


# ---- bounds and planning ---------------------------------------------------------------------------------------------
def cp_upper(x: int, n: int, alpha: float) -> float:
    """One-sided Clopper-Pearson upper bound at level 1 - alpha for x events in n trials."""
    if n <= 0:
        return 1.0
    return 1.0 if x >= n else float(stats.beta.ppf(1 - alpha, x + 1, n - x))


def pass_probability(n: int, p_true: float, cap: float, alpha: float) -> float:
    """P(upper bound <= cap) for n replicates at a true rate p_true. By the duality of the Clopper-Pearson bound,
    U(x) <= cap exactly when P(Bin(n, cap) <= x) <= alpha."""
    x = int(stats.binom.ppf(alpha, n, cap))
    while x >= 0 and stats.binom.cdf(x, n, cap) > alpha:
        x -= 1
    return 0.0 if x < 0 else float(stats.binom.cdf(x, n, p_true))


def reps_needed(p_true: float, cap: float, n_points: int = N_G, delta: float = 0.05, target: float = 0.9, at_risk: int = 1,
                n_max: int = 5_000_000):
    """The first n (a multiple of 100) at which a procedure certifies with probability >= target when `at_risk` of its
    points have true type I error p_true (the others lower): at_risk = 1 sizes for one worst point; at_risk = |G| for the
    whole grid at cap - s, with the dependence-free union bound (the at_risk per-point failure probabilities sum to at
    most 1 - target; common random numbers do not prove the pass events positively associated). None if p_true >= cap
    or beyond n_max. The pass probability is a sawtooth in n (discreteness): the scan returns the first crossing on the
    grid of multiples of 100, and a slightly larger n can dip below the target again."""
    if not p_true < cap:
        return None
    alpha = delta / n_points
    per_point = 1 - (1 - target) / at_risk
    for n in range(100, n_max + 1, 100):
        if pass_probability(n, p_true, cap, alpha) >= per_point:
            return n
    return None


# ---- freeze ------------------------------------------------------------------------------------------------------------
def freeze(screen: pd.DataFrame, caps, slack=0.0, drift: float = 0.5, required_drifts=None, slack_fraction: float | None = None,
           scores: pd.DataFrame | None = None, r2_step: float | None = None) -> pd.DataFrame:
    """Per budget: calibrate_oc's choice per history x n_c x method (frozen if it meets cap - slack), and R1. The slack
    is absolute, or slack_fraction x cap (the protocol's per-cap slack). With r2_step, R2 is selected on that threshold
    grid from the stored replicate-level scores, exactly as calibrate_oc.py --r2-step does."""
    cal = _calibrate_module()
    need = cal.planned_drifts(drift, "binary") if required_drifts is None else required_drifts
    if r2_step:
        if scores is None:
            raise SystemExit("--r2-step needs the screening grid's reps_scores.csv.gz")
        screen = cal.r2_from_scores(screen, scores, ts.r2_grid(r2_step))
    rows = []
    for cap in caps:
        s = round(cap * slack_fraction, 10) if slack_fraction is not None else slack
        ch = cal.calibrate(screen, cap, drift, need, s, ts.ZERO_LIMIT_ALIASES, references=True)
        for r in ch.itertuples():
            frozen = r.status == "meets the cap"
            rows.append({"cap": cap, "slack": s, "history": r.history, "n_control": r.n_control, "method": r.method,
                         "role": "R2" if r.method == "NO_BORROW" else "borrowing method", "config": r.config,
                         "config_run": r.config_run if frozen else None, "rule_probability": r.rule_probability if frozen else None,
                         "frozen": frozen, "screening_status": r.status, "screening_max_type1": r.max_type1,
                         "screening_power": r.power_drift0, "settings_tried": r.settings_tried, "settings_meeting_cap": r.settings_meeting_cap})
        for (h, n), g in ch.groupby(["history", "n_control"]):   # R1 is fixed, not selected: always frozen
            rows.append({"cap": cap, "slack": s, "history": h, "n_control": n, "method": "NO_BORROW", "role": "R1", "config": R1,
                         "config_run": R1, "rule_probability": 0.975, "frozen": True, "screening_status": "fixed (the 0.975 rule)",
                         "screening_max_type1": g.r1_max_type1.iloc[0], "screening_power": g.r1_power.iloc[0]})
    out = pd.DataFrame(rows)
    out["method"] = out.method.astype(str)
    return out.sort_values(["cap", "history", "n_control", "role", "method"], kind="stable").reset_index(drop=True)


def frozen_map(frozen: pd.DataFrame) -> dict:
    """(history, n_c) -> the configurations to run (every frozen setting at any budget) and the paired references
    (R1 first, then each budget's R2)."""
    out = {}
    for (h, n), g in frozen[frozen.frozen].groupby(["history", "n_control"]):
        refs = [R1] + list(dict.fromkeys(g[g.role == "R2"].config_run))
        out[(h, int(n))] = {"configs": sorted(set(g.config_run)), "paired_references": list(dict.fromkeys(refs))}
    return out


# ---- certify ------------------------------------------------------------------------------------------------------------
def point_counts(cert: pd.DataFrame, alpha: float) -> pd.DataFrame:
    """Per certification scenario x configuration: rejections, replicates counted against the procedure (failed fits and
    undefined decisions as rejections) and the Clopper-Pearson upper bound at level 1 - alpha."""
    pts = cert[cert.stage == "certify"].copy()
    n_dec = [json.loads(m).get("rejection", f) if isinstance(m, str) and m else f for m, f in zip(pts.metric_n, pts.reps)]
    pts["decisions"] = n_dec
    pts["rejections"] = [round(r * d) if pd.notna(r) else 0 for r, d in zip(pts.rejection_rate, pts.decisions)]
    pts["against"] = pts.rejections + (pts.attempted - pts.decisions)
    pts["rate"] = pts.rejections / pts.decisions.where(pts.decisions > 0)
    pts["upper_bound"] = [cp_upper(int(x), int(n), alpha) for x, n in zip(pts.against, pts.attempted)]
    return pts[["history", "n_control", "config", "method", "role", "hist_shift_sd", "attempted", "failed", "decisions", "rejections",
                "against", "rate", "upper_bound"]].sort_values(["history", "n_control", "config", "hist_shift_sd"]).reset_index(drop=True)


def certify(cert: pd.DataFrame, frozen: pd.DataFrame, delta: float = 0.05) -> tuple:
    alpha = delta / N_G
    pts = point_counts(cert, alpha)
    want = {round(d, 9) for d in ts.G_DRIFTS}
    rows = []
    for f in frozen.itertuples():
        base = {k: getattr(f, k) for k in ("cap", "slack", "history", "n_control", "method", "role", "config", "config_run")}
        if not f.frozen:
            rows.append({**base, "status": f"not frozen ({f.screening_status})"})
            continue
        p = pts[(pts.history == f.history) & (pts.n_control == f.n_control) & (pts.config == f.config_run)]
        acc, stress = p[p.role == "acceptance"], p[p.role == "stress"]
        have = {round(d, 9) for d in acc.hist_shift_sd}
        r = {**base, "n_points": len(have & want), "reps": int(acc.attempted.min()) if len(acc) else None, "failed": int(acc.failed.sum()) if len(acc) else None}
        if len(acc):
            w = acc.loc[acc.upper_bound.idxmax()]
            rated = acc[acc.rate.notna()]                                   # every fit failed at a point: no rate there, bound 1
            m = rated.loc[rated.rate.idxmax()] if len(rated) else None
            r.update(max_upper_bound=w.upper_bound, max_bound_drift=w.hist_shift_sd, max_rate=m.rate if m is not None else float("nan"),
                     max_rate_drift=m.hist_shift_sd if m is not None else float("nan"), points_over_cap=int((acc.upper_bound > f.cap).sum()))
        for s in stress.itertuples():
            r[f"stress{s.hist_shift_sd:+g}_rate"] = s.rate; r[f"stress{s.hist_shift_sd:+g}_upper_bound"] = s.upper_bound
        if want - have:
            r["status"] = f"incomplete ({len(have & want)} of {N_G} points)"
        else:
            r["status"] = f"certified at cap {f.cap:g} on G" if r["points_over_cap"] == 0 else "uncertified"
        rows.append(r)
    out = pd.DataFrame(rows)
    # joint statement per budget: Bonferroni over every distinct frozen procedure x point
    out["joint_status"] = None
    for cap, g in out[out.n_points.notna()].groupby("cap") if "n_points" in out else []:
        procs = g[["history", "n_control", "config_run"]].drop_duplicates()
        a_joint = delta / (len(procs) * N_G)
        for i, r in g.iterrows():
            acc = pts[(pts.history == r.history) & (pts.n_control == r.n_control) & (pts.config == r.config_run) & (pts.role == "acceptance")]
            if r.n_points < N_G:
                continue
            ub = max(cp_upper(int(x), int(n), a_joint) for x, n in zip(acc.against, acc.attempted))
            out.loc[i, "joint_status"] = f"certified jointly ({len(procs)} procedures, bound {ub:.4f})" if ub <= cap else f"not jointly ({len(procs)} procedures, bound {ub:.4f})"
    return out, pts


# ---- evaluate -----------------------------------------------------------------------------------------------------------
def evaluate(cert: pd.DataFrame, frozen: pd.DataFrame) -> pd.DataFrame:
    """Power and paired gains of every frozen setting on the evaluation stream. Rates are over the replicates with a
    decision (decisions_drift0 of reps); the window summaries need all 9 window drifts (window_complete)."""
    ev = cert[cert.stage == "evaluate"]
    window = {round(d, 9) for d in ts.WINDOW_DRIFTS}
    r2 = {(f.cap, f.history, f.n_control): f.config_run for f in frozen[(frozen.role == "R2") & frozen.frozen].itertuples()}
    rows = []
    for f in frozen[frozen.frozen].itertuples():
        e = ev[(ev.history == f.history) & (ev.n_control == f.n_control) & (ev.config == f.config_run)]
        z = e[e.hist_shift_sd.abs() < 1e-9]
        r = {k: getattr(f, k) for k in ("cap", "history", "n_control", "method", "role", "config", "config_run")}
        if len(z):
            z = z.iloc[0]
            if z.reference_config != R1:
                raise SystemExit(f"{z.scenario}: the default paired reference is {z.reference_config}, not {R1}")
            fitted = z.get("reps", z.attempted); mn = z.get("metric_n")
            dec = json.loads(mn).get("rejection", fitted) if isinstance(mn, str) and mn else fitted
            r.update(power_drift0=z.rejection_rate, power_mc_se=z.rejection_rate_mc_se, gain_vs_r1=z.rejection_diff_vs_reference,
                     gain_vs_r1_mc_se=z.rejection_diff_mc_se, gain_vs_r1_paired_n=z.get("paired_n"), reps=z.attempted, decisions_drift0=dec)
            ref = r2.get((f.cap, f.history, f.n_control))
            pd_ = {p["reference"]: p for p in json.loads(z.paired)} if isinstance(z.paired, str) else {}
            if ref is not None and ref in pd_:
                r.update(r2_config=ref, gain_vs_r2=pd_[ref]["rejection_diff"], gain_vs_r2_mc_se=pd_[ref]["rejection_diff_mc_se"],
                         gain_vs_r2_paired_n=pd_[ref].get("paired_n"))
        if len(e):   # complete = a finite rate at every planned window drift (an all-failed drift has none)
            complete = window <= {round(d, 9) for d in e[e.rejection_rate.notna()].hist_shift_sd}
            r.update(drifts_evaluated=len(e), window_complete=complete,
                     mean_power_window=e.rejection_rate.mean() if complete else float("nan"),
                     min_power_window=e.rejection_rate.min() if complete else float("nan"))
        rows.append(r)
    out = pd.DataFrame(rows)
    for c in ("gain_vs_r2", "gain_vs_r2_mc_se", "r2_config"):          # no R2 at a budget: the columns still exist, empty
        if c not in out:
            out[c] = float("nan") if c != "r2_config" else None
    # one-sided 95% lower bounds for the gain over the same-budget R2, simultaneous over the whole evaluated family: every
    # frozen borrowing setting with a gain at every budget of the report (the confirmatory family is budgets x methods;
    # here also x history x n_c), Bonferroni with a normal approximation to the paired difference. Claims follow the
    # bound: "positive gain" only if it is above 0, "gain of at least 0.05" only if it is above 0.05. Gains over R1 (the
    # 0.975 rule, an uncalibrated orientation point) are reported but carry no claim.
    return simultaneous_claims(out)


def simultaneous_claims(ev: pd.DataFrame) -> pd.DataFrame:
    """Bonferroni one-sided 95% lower bounds for every borrowing setting's gain over its same-budget R2, simultaneous over
    all such rows of `ev` (pass the evaluations of every budget together: `claims` does this for separately run budget
    grids), and the claim each bound allows."""
    out = ev.copy()
    out["gain_vs_r2_lower95_simultaneous"] = None
    out["family_size"] = None
    out["claim"] = None
    if len(out):
        g = out[(out.role == "borrowing method") & out.gain_vs_r2.notna()]
        if len(g):
            z = stats.norm.ppf(1 - 0.05 / len(g))
            lb = g.gain_vs_r2 - z * g.gain_vs_r2_mc_se
            out.loc[g.index, "gain_vs_r2_lower95_simultaneous"] = lb
            out.loc[g.index, "family_size"] = len(g)
            out.loc[g.index, "claim"] = ["gain of at least 0.05" if b > 0.05 else "positive gain" if b > 0 else "no claim" for b in lb]
    return out


def claims_main(a) -> None:
    """One simultaneous family over the evaluations of several certification grids (e.g. one grid per budget)."""
    parts = [pd.read_csv(REPO_ROOT / "examples" / "oc_full" / g / "evaluation.csv").assign(cert_grid=g) for g in a.cert_grids]
    ev = simultaneous_claims(pd.concat(parts, ignore_index=True))
    dest = REPO_ROOT / "examples" / "oc_full" / a.out; dest.mkdir(parents=True, exist_ok=True)
    ev.to_csv(dest / "claims.csv", index=False)
    b = ev[ev.role == "borrowing method"]
    print(f"{int(b.family_size.dropna().iloc[0]) if b.family_size.notna().any() else 0} gains over the same-budget R2 in one family "
          f"({', '.join(a.cert_grids)}): {b.claim.value_counts().to_dict()} -> {(dest / 'claims.csv').relative_to(REPO_ROOT)}")


def plan(caps, certificates: pd.DataFrame | None = None, delta: float = 0.05) -> pd.DataFrame:
    """Certification replicates for a 90% chance to certify: at slack s = f x cap, one worst point at cap - s, and all
    |G| points at cap - s (the whole-grid sizing of the protocol); then, per frozen procedure, one worst point at its fresh
    worst-point estimate (a plug-in, itself noisy)."""
    rows = []
    for cap in sorted(set(caps)):
        for f in SLACK_FRACTIONS:
            p = round(cap * (1 - f), 10)
            rows.append({"cap": cap, "slack": round(cap * f, 10), "basis": f"slack {f:g} x cap: one worst point at cap - s", "p_true": p,
                         "reps_for_90pct": reps_needed(p, cap, N_G, delta)})
            rows.append({"cap": cap, "slack": round(cap * f, 10), "basis": f"slack {f:g} x cap: all {N_G} points at cap - s (union bound)", "p_true": p,
                         "reps_for_90pct": reps_needed(p, cap, N_G, delta, at_risk=N_G)})
    if certificates is not None and "max_rate" in certificates:
        obs = certificates[certificates.max_rate.notna()]
        for r in obs.drop_duplicates(["cap", "history", "n_control", "config_run"]).itertuples():
            rows.append({"cap": r.cap, "slack": r.slack, "basis": f"fresh worst-point estimate of {r.history} n_c {r.n_control:g} {r.config_run} (plug-in, one point)",
                         "p_true": r.max_rate, "reps_for_90pct": reps_needed(r.max_rate, r.cap, N_G, delta)})
    return pd.DataFrame(rows)


# ---- CLI ----------------------------------------------------------------------------------------------------------------
def specs_main(a) -> None:
    screen = pd.read_csv(REPO_ROOT / "examples" / "oc_full" / a.screen_grid / "oc_summary.csv")
    screen = screen[screen.stage == "screen"]
    experiments = set(screen.experiment)
    if len(experiments) != 1:
        raise SystemExit(f"the screening grid mixes experiments: {sorted(experiments)}")
    caps = [float(c) for c in a.caps.split(",")]
    tuned_on = experiments.pop()
    target = a.experiment or tuned_on
    scores = None
    if a.r2_step:
        path = REPO_ROOT / "examples" / "oc_full" / a.screen_grid / "reps_scores.csv.gz"
        if not path.exists():
            raise SystemExit(f"--r2-step needs {path.relative_to(REPO_ROOT)} (collect the screening run with REPS_OUT=1)")
        scores = pd.read_csv(path)
    frozen = freeze(screen, caps, a.slack, slack_fraction=a.slack_fraction, scores=scores, r2_step=a.r2_step)
    frozen.insert(2, "tuned_on", tuned_on + (" (population rate known: oracle-assisted tuning)" if tuned_on == "repeated" else " (realized history only)"))
    frozen.insert(3, "certified_in", target)
    # the frozen settings in full, as run (the certification bundle rebuilds them by id; nb_s<t> = a retuned R2 member)
    frozen["setting"] = [json.dumps({k: v for k, v in ts.resolve_config(c).items() if k in ("method_id", "params", "rule")}, sort_keys=True)
                         if isinstance(c, str) else None for c in frozen.config_run]
    dest = REPO_ROOT / "examples" / "oc_full" / a.cert_grid; dest.mkdir(parents=True, exist_ok=True)
    if (dest / "frozen.csv").exists() and not a.force:
        raise SystemExit(f"{(dest / 'frozen.csv').relative_to(REPO_ROOT)} exists: a freeze is never overwritten (use a new grid name, or --force for a smoke run)")
    digest = None
    if any(frozen.config_run.dropna().str.startswith("rmap")):
        if not a.map_cache:
            raise SystemExit("a robust MAP setting is frozen: pass --map-cache <the screening run's map_cache.rds>, so its MAP prior stays frozen too")
        used = set(screen[screen.method == "RMAP"].map_cache.dropna()) if "map_cache" in screen else set()
        if used != {str(Path(a.map_cache).resolve())}:
            raise SystemExit(f"the screening run's robust MAP fits used {sorted(used) or 'no prefit cache'}, not {Path(a.map_cache).resolve()}")
        digest = screening_map_digest(screen)
    out = Path(a.out)
    if (out / "specs.jsonl").exists() and not a.force:
        raise SystemExit(f"{out}/specs.jsonl exists: use a new job folder for every freeze")
    banks = {d: ts.load_bank(REPO_ROOT, d) for d in sorted(set(screen.design))}
    specs, refused = ts.certification_bundle(banks, frozen_map(frozen), target, a.reps, a.eval_reps)
    ts.write_bundle(out, specs)
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    commit = subprocess.run(["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip() or None
    manifest = {"screen_grid": a.screen_grid, "screen_summary_sha256": sha(REPO_ROOT / "examples" / "oc_full" / a.screen_grid / "oc_summary.csv"),
                "caps": caps, "slack": a.slack if a.slack_fraction is None else None, "slack_fraction": a.slack_fraction, "r2_step": a.r2_step,
                "tuned_on": tuned_on, "certified_in": target, "reps_certify": a.reps, "reps_evaluate": a.eval_reps,
                "map_cache": str(Path(a.map_cache).resolve()) if a.map_cache else None, "map_cache_sha256": sha(a.map_cache) if a.map_cache else None,
                "map_priors_digest": digest,
                "specs_sha256": sha(out / "specs.jsonl"), "code_commit": commit, "acceptance_set_G": list(ts.G_DRIFTS), "delta": 0.05,
                "note": "written before any certification replicate is drawn; run the specs with MAP_CACHE = map_cache"}
    frozen.to_csv(dest / "frozen.csv", index=False)
    (dest / "freeze.json").write_text(json.dumps(manifest, indent=1) + "\n")
    pd.DataFrame(refused, columns=["history", "n_control", "drift_sd", "effect_sd", "status", "reason"]).to_csv(out / "refused.csv", index=False)
    n_frozen = int(frozen[frozen.role != "R1"].frozen.sum())
    print(f"froze {n_frozen} of {int((frozen.role != 'R1').sum())} (budget x history x n_c x method) choices at caps {', '.join(map(str, caps))} "
          f"with slack {('%g x cap' % a.slack_fraction) if a.slack_fraction is not None else a.slack} -> {(dest / 'frozen.csv').relative_to(REPO_ROOT)}; {len(specs)} certification / evaluation specs in {out}/specs.jsonl "
          f"(certification reps {a.reps}, evaluation reps {a.eval_reps}); stress points refused: {len(refused)}")


def frontier_frozen_map(front: pd.DataFrame) -> dict:
    """(history, n_c) -> the listed frontier settings, plus each listed method's own zero end when it is another analysis
    (ts.JOINT_OWN_REFERENCES), and the paired references: no_borrow, then those ends."""
    out = {}
    for (h, n), g in front.groupby(["history", "n_control"], sort=True):
        ends = [ts.JOINT_OWN_REFERENCES[m] for m in sorted(set(g.method)) if m in ts.JOINT_OWN_REFERENCES]
        out[(h, int(n))] = {"configs": sorted(set(g.config) | set(ends)), "paired_references": [R1] + ends}
    return out


def frontier_specs_main(a) -> None:
    front = pd.read_csv(a.frontier)
    need = {"design", "history", "n_control", "method", "config"}
    if front.empty or not need <= set(front.columns):
        raise SystemExit(f"{a.frontier}: no frontier settings, or the columns {sorted(need - set(front.columns))} are missing")
    if "drift_scale" in front and (front.drift_scale.dropna().astype(str) == "pp").any():
        raise SystemExit(f"{a.frontier} comes from a joint grid on the percentage-point drift scale: its certification (the acceptance set "
                         "of drifts in points) is not built yet, and the SD-unit set would certify another window")
    for c, d in front[["config", "design"]].drop_duplicates().itertuples(index=False):
        try:
            ts.resolve_joint_config(c, d)                                # every listed setting is a declared joint setting
        except KeyError as e:
            raise SystemExit(f"{a.frontier}: {e.args[0]} ({d})") from e
    exps = set(front.experiment.dropna()) if "experiment" in front else set()
    if not a.experiment and len(exps) != 1:
        raise SystemExit(f"the list does not name one screening experiment ({sorted(exps)}): pass --experiment")
    target = a.experiment or next(iter(exps))
    rmap = sorted(front[front.method == "RMAP"].config.unique())
    if rmap and not a.map_cache:
        raise SystemExit(f"robust MAP settings are listed ({', '.join(rmap)}): pass --map-cache <the screening run's map_cache.rds>, "
                         "so their MAP priors are the screened ones")
    # the MAP priors the screening run held (joint_summarize.py carries collect_oc's map_priors_digest of its robust MAP
    # results into the list) must be the ones --map-cache holds: the engine's cache key leaves out the fit seed, so a cache
    # refitted for the same histories and settings would otherwise be accepted and certify another prior
    want = None
    if rmap:
        col = front[front.method == "RMAP"]["screen_map_priors_digest"] if "screen_map_priors_digest" in front else None
        if col is None or col.isna().any() or col.nunique() != 1:
            found = sorted(col.dropna().astype(str).unique()) if col is not None else []
            raise SystemExit(f"the list's robust MAP settings do not carry one screening MAP-prior digest ({found or 'none'}): the screening run "
                             "must use one prefit MAP cache (MAP_CACHE) and be summarised with joint_summarize.py from its collected oc_summary.csv")
        want = str(col.iloc[0])
    got = map_cache_digest(a.map_cache) if a.map_cache else None
    if want is not None and got != want:
        raise SystemExit(f"--map-cache {Path(a.map_cache).resolve()} holds the MAP priors {got}, not the ones the screening run used ({want}): "
                         "certification would run another robust MAP prior. Pass the screening run's own map_cache.rds")
    out = Path(a.out)
    if (out / "specs.jsonl").exists() and not a.force:
        raise SystemExit(f"{out}/specs.jsonl exists: use a new job folder for every list")
    banks = {d: ts.load_bank(REPO_ROOT, d) for d in sorted(set(front.design))}
    frozen = frontier_frozen_map(front)
    specs, refused = ts.certification_bundle(banks, frozen, target, a.reps, a.eval_reps, resolve=ts.resolve_joint_config,
                                             design_note={"config_set": "joint"})
    ts.write_bundle(out, specs)
    pd.DataFrame(refused, columns=["history", "n_control", "drift_sd", "effect_sd", "status", "reason"]).to_csv(out / "refused.csv", index=False)
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    commit = subprocess.run(["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip() or None
    record = {"frontier_list": str(Path(a.frontier).resolve()), "frontier_list_sha256": sha(a.frontier), "certified_in": target,
              "screened_in": sorted(exps) or None, "reps_certify": a.reps, "reps_evaluate": a.eval_reps,
              "settings": {f"{h} n_c {n}": v for (h, n), v in frozen.items()},
              "map_cache": str(Path(a.map_cache).resolve()) if a.map_cache else None, "map_cache_sha256": sha(a.map_cache) if a.map_cache else None,
              "map_priors_digest": got, "screen_map_priors_digest": want,
              "screen_map_cache": sorted(front.screen_map_cache.dropna().astype(str).unique()) if "screen_map_cache" in front else [],
              "specs_sha256": sha(out / "specs.jsonl"), "code_commit": commit, "acceptance_set_G": list(ts.G_DRIFTS), "delta": 0.05,
              "note": "the frontier list is the freeze: written by joint_summarize.py before any certification replicate; run the specs with "
                      "MAP_CACHE = map_cache, whose MAP priors (map_priors_digest) are the screening run's (screen_map_priors_digest)"}
    (out / "frontier_freeze.json").write_text(json.dumps(record, indent=1) + "\n")
    n_set = sum(len(v["configs"]) for v in frozen.values())
    print(f"{len(front)} listed frontier settings in {len(frozen)} history x n_c ({n_set} configurations: the listed settings and the own zero ends; "
          f"no_borrow always runs) "
          f"-> {len(specs)} certification / evaluation specs in {out}/specs.jsonl (certification reps {a.reps}, evaluation reps {a.eval_reps}, "
          f"{target} experiment); stress points refused: {len(refused)}")


def screening_map_digest(screen: pd.DataFrame) -> str:
    """The one digest of the MAP priors the screening run held (scripts/collect_oc.py map_priors_digest)."""
    d = set(screen[screen.method == "RMAP"].map_priors_digest.dropna()) if "map_priors_digest" in screen else set()
    if len(d) != 1 or len(screen[screen.method == "RMAP"]) != screen[screen.method == "RMAP"].map_priors_digest.notna().sum():
        raise SystemExit(f"the screening run's robust MAP results do not share one recorded set of MAP priors ({sorted(d)}); recollect it")
    return d.pop()


def check_identity(cert: pd.DataFrame, frozen: pd.DataFrame, manifest: dict, screen_digest: str | None = None) -> None:
    """The run executed the frozen settings: every configuration's parameters and threshold as in frozen.csv, and the
    robust MAP fits from the recorded prefit cache, by path and by content (the digest of the MAP priors the run held
    must be the screening run's: freeze.json's map_priors_digest, or the screening grid's for a freeze written before
    the digest was recorded)."""
    for f in frozen[frozen.frozen & frozen.setting.notna()].drop_duplicates(["history", "n_control", "config_run"]).itertuples() if "setting" in frozen else []:
        want = json.loads(f.setting)
        rows = cert[(cert.history == f.history) & (cert.n_control == f.n_control) & (cert.config == f.config_run)]
        if rows.empty:
            continue
        if "params" in rows and any(json.loads(p) != want["params"] for p in rows.params):   # values, not text: R writes 2.0 as 2
            raise SystemExit(f"{f.history} n_c {f.n_control} {f.config_run}: the run's parameters differ from the frozen setting")
        if not (rows.rule_probability == want.get("rule", {}).get("probability", 0.975)).all():
            raise SystemExit(f"{f.history} n_c {f.n_control} {f.config_run}: the run's threshold differs from the frozen setting")
    rmap = cert[cert.method == "RMAP"]
    if len(rmap):   # every robust MAP result must come from the frozen cache: a run without MAP_CACHE refits the prior
        used = list(rmap.map_cache) if "map_cache" in rmap else [None] * len(rmap)
        bad = [u for u in used if not isinstance(u, str) or u != manifest.get("map_cache")]
        if not manifest.get("map_cache") or bad:
            raise SystemExit(f"{len(bad) or len(used)} robust MAP results did not use the frozen cache {manifest.get('map_cache')} "
                             f"(found {sorted({str(u) for u in used})})")
        want = manifest.get("map_priors_digest") or screen_digest
        got = list(rmap.map_priors_digest) if "map_priors_digest" in rmap else [None] * len(rmap)
        if not want or any(g != want for g in got):
            raise SystemExit(f"robust MAP results held MAP priors {sorted({str(g) for g in got})}, not the frozen ones ({want}): the cache was not the frozen one")


def report_main(a) -> None:
    dest = REPO_ROOT / "examples" / "oc_full" / a.cert_grid
    cert = pd.read_csv(dest / "oc_summary.csv")
    frozen = pd.read_csv(dest / "frozen.csv")
    if "certified_in" in frozen and set(cert.experiment) != set(frozen.certified_in):
        raise SystemExit(f"the run's experiment {sorted(set(cert.experiment))} is not the freeze's {sorted(set(frozen.certified_in))}")
    manifest = json.loads((dest / "freeze.json").read_text()) if (dest / "freeze.json").exists() else {}
    screen_digest = None
    if not manifest.get("map_priors_digest") and manifest.get("screen_grid") and (cert.method == "RMAP").any():
        screen = pd.read_csv(REPO_ROOT / "examples" / "oc_full" / manifest["screen_grid"] / "oc_summary.csv")
        screen_digest = screening_map_digest(screen[screen.stage == "screen"])
    check_identity(cert, frozen, manifest, screen_digest)
    certificates, pts = certify(cert, frozen, a.delta)
    ev = evaluate(cert, frozen)
    # certification status of the setting and of that budget's R2 next to every gain: a gain over an uncertified R2, or
    # by an uncertified setting, is exploratory
    st = certificates[["cap", "history", "n_control", "role", "config", "status"]].rename(columns={"status": "certification_status"})
    ev = ev.merge(st, on=["cap", "history", "n_control", "role", "config"], how="left")
    r2st = st[st.role == "R2"].drop(columns=["role", "config"]).rename(columns={"certification_status": "r2_certification_status"})
    ev = ev.merge(r2st, on=["cap", "history", "n_control"], how="left")
    pl = plan(frozen.cap, certificates, a.delta)
    certificates.to_csv(dest / "certification.csv", index=False)
    pts.to_csv(dest / "certification_points.csv", index=False)
    ev.to_csv(dest / "evaluation.csv", index=False)
    pl.to_csv(dest / "reps_needed.csv", index=False)
    pd.set_option("display.width", 220)
    show = certificates.merge(ev.reindex(columns=["cap", "history", "n_control", "role", "config", "power_drift0", "gain_vs_r1", "gain_vs_r2"]),
                              on=["cap", "history", "n_control", "role", "config"], how="left")
    cols = [c for c in ("role", "method", "config", "max_rate", "max_upper_bound", "status", "power_drift0", "gain_vs_r1", "gain_vs_r2") if c in show]
    for (cap, h, n), g in show.groupby(["cap", "history", "n_control"]):
        print(f"\ncap {cap:g}, {h}, n_c = {n:g}: Bonferroni over {N_G} points, 1 - delta = {1 - a.delta:g}")
        print(g[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("\ncertification replicates for a 90% chance to certify:")
    print(pl.head(2 * len(SLACK_FRACTIONS) * frozen.cap.nunique()).to_string(index=False))
    print(f"\nwrote certification.csv, certification_points.csv, evaluation.csv, reps_needed.csv in {dest.relative_to(REPO_ROOT)}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("specs", help="freeze the screening choices and write the certification / evaluation bundle")
    s.add_argument("screen_grid"); s.add_argument("cert_grid")
    s.add_argument("--out", required=True, help="folder for specs.jsonl (a job folder)")
    s.add_argument("--caps", default="0.05", help="error budgets to freeze at, comma-separated")
    s.add_argument("--slack", type=float, default=0.01, help="absolute screening slack (ignored with --slack-fraction)")
    s.add_argument("--slack-fraction", type=float, default=None, help="slack = fraction x cap, per budget (the protocol's reference: 0.2)")
    s.add_argument("--reps", type=int, default=2000, help="certification replicates per point")
    s.add_argument("--eval-reps", type=int, default=2000, help="evaluation replicates per drift")
    s.add_argument("--experiment", choices=tuple(ts.EXPERIMENTS), default=None,
                   help="where to certify and evaluate (default: the screening grid's experiment)")
    s.add_argument("--r2-step", type=float, default=None, help="select R2 on this threshold grid from the screening grid's reps_scores.csv.gz (as calibrate_oc.py --r2-step)")
    s.add_argument("--map-cache", default=None, help="the screening run's map_cache.rds (required when a robust MAP setting is frozen); its checksum goes into freeze.json")
    s.add_argument("--force", action="store_true", help="overwrite an existing frozen.csv (smoke runs only)")
    r = sub.add_parser("report", help="bounds, certificates, evaluation and the replicate plan from the collected run")
    r.add_argument("cert_grid")
    r.add_argument("--delta", type=float, default=0.05, help="1 - simultaneous confidence per frozen procedure")
    c = sub.add_parser("claims", help="simultaneous bounds and claims over several certification grids' evaluations (one family)")
    c.add_argument("cert_grids", nargs="+")
    c.add_argument("--out", required=True, help="grid folder for claims.csv")
    f = sub.add_parser("frontier-specs", help="the certification / evaluation bundle of a joint grid's frontier list")
    f.add_argument("frontier", help="<grid>_joint_frontier.csv written by benchmark/param_sensitivity/joint_summarize.py")
    f.add_argument("--out", required=True, help="folder for specs.jsonl (a job folder)")
    f.add_argument("--reps", type=int, default=2000, help="certification replicates per point")
    f.add_argument("--eval-reps", type=int, default=2000, help="evaluation replicates per drift")
    f.add_argument("--experiment", choices=tuple(ts.EXPERIMENTS), default=None, help="where to certify and evaluate (default: the list's)")
    f.add_argument("--map-cache", default=None, help="the screening run's map_cache.rds (required when a robust MAP setting is listed)")
    f.add_argument("--force", action="store_true", help="overwrite an existing specs.jsonl (smoke runs only)")
    a = ap.parse_args()
    {"specs": specs_main, "report": report_main, "claims": claims_main, "frontier-specs": frontier_specs_main}[a.cmd](a)


if __name__ == "__main__":
    main()
