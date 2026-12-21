"""Write the continuous operating-characteristics grid as simulate.R spec files (docs/design/OC_CONTINUOUS.md).

The historical studies are FIXED (one realised history per scenario, used unchanged in every replicate) and only the
current trial is simulated; the operating characteristics are conditional on that history. Scenario table: 4 fixed
histories x 13 drifts x 2 current-control sizes x 2 effects = 208 scenarios, each running the same 14 configurations on
the same replicate datasets (one seed for the whole grid, so every scenario sees the same standardised deviates).
--configs writes a subset (keep no_borrow, the paired reference); scripts/collect_oc.py --add merges such a run into an
archive, which equals one run of all configurations because a configuration's results depend only on the replicate's data
and seeds (the first run of 2026-10-27 was merged this way; the committed results are one run of all 14).
  history   homog3 / hetero3: 3 studies x 100, sd = sigma = 10, means 49/50/51 (spread = sampling noise, I^2 = 0) or
            47/50/53 (I^2 = 0.89), pooled mean 50 in both; crohn: examples/datasets/rbest_crohn.json (6 placebo arms,
            sd 88, lower is better).
  drift     the precision-weighted pooled historical mean is better than the true current-control mean by s x sigma
            ("better" follows endpoint.direction; s < 0 favours the treatment), s in DRIFTS: steps of sigma / 8 up to
            0.5 sigma (SAM's prior weight crosses 1/2 where the observed gap is delta / 2 = 0.125 or 0.25 sigma), then 0.75, 1.
  n_c       20 or 50, n_t = 2 n_c.
  effect    0 (type I error) or 0.4 sigma in the benefit direction (power).
single1 (added 2026-10-27, Steve): 1 study x 300 with the same pooled mean and total information as homog3; RMAP's tau then
rests on its prior. Known-SD benchmark block (52 more scenarios for homog3): the arm sds equal sigma instead of being drawn.
--calibration writes the hyperparameter ladders of calibration_configurations() on the drifts within +-0.5 SD (Steve,
2026-10-27: compare methods at a matched type I error by tuning each method's hyperparameter; criterion: the largest type I
error over those drifts <= 0.05; scripts/calibrate_oc.py picks the setting).
Output: one bundle, <out>/specs.jsonl (one spec per line, run by rockfish/oc_bundle.slurm) and <out>/index.txt.
Usage: python scripts/make_oc_grid_continuous.py [--reps 2000] [--out examples/oc_full/specs_continuous] [--limit N]
           [--history-mode fixed|redraw] [--histories homog3,hetero3,single1,crohn] [--known-sd-histories homog3] [--seed 2027]
           [--calibration]"""
import argparse, json
from dynborrow import EXAMPLES_DIR, REPO_ROOT

DRIFTS = (-1.0, -0.75, -0.5, -0.375, -0.25, -0.125, 0.0, 0.125, 0.25, 0.375, 0.5, 0.75, 1.0)
N_CONTROL = (20, 50)
EFFECTS = (0.0, 0.4)
CALIBRATION_DRIFT = 0.5            # the calibration criterion looks at the drifts within +-0.5 SD


def histories() -> dict:
    """name -> {studies [{study_id, n, mean, sd}], sigma, direction, label}. Synthetic outcome scale: sigma = 10, mean 50."""
    def synth(means, label):
        return {"studies": [{"study_id": f"H{i + 1}", "n": 100, "mean": m, "sd": 10.0} for i, m in enumerate(means)],
                "sigma": 10.0, "direction": "higher_is_better", "name": "score", "label": label}
    crohn = json.loads((EXAMPLES_DIR / "datasets" / "rbest_crohn.json").read_text())
    return {
        "homog3": synth((49.0, 50.0, 51.0), "3 studies x 100, means 49/50/51: spread = sampling noise (Cochran's Q = 2 on 2 df, I^2 = 0)"),
        "hetero3": synth((47.0, 50.0, 53.0), "3 studies x 100, means 47/50/53: heterogeneous (Q = 18 on 2 df, I^2 = 0.89), same pooled mean"),
        "single1": {"studies": [{"study_id": "H1", "n": 300, "mean": 50.0, "sd": 10.0}], "sigma": 10.0, "direction": "higher_is_better",
                    "name": "score", "label": "1 study x 300: the pooled mean and total information of homog3; RMAP's tau rests on its prior"},
        "crohn": {"studies": [{"study_id": h["study_id"], "n": h["n"], "mean": h["mean"], "sd": h["sd"]} for h in crohn["historical"]],
                  "sigma": 88.0, "direction": crohn["endpoint"]["direction"], "name": crohn["endpoint"]["name"],
                  "label": "RBesT Crohn placebo arms (6 studies, N = 671, sd 88; Q = 11.3 on 5 df, I^2 = 0.56); lower is better"},
    }


def pooled_mean(studies) -> float:
    w = [s["n"] / s["sd"] ** 2 for s in studies]
    return sum(wi * s["mean"] for wi, s in zip(w, studies)) / sum(w)


def configurations(sigma: float) -> list:
    """The same configurations in every scenario; settings with units are in outcome units (multiples of sigma). RMAP:
    tau ~ HalfNormal(sigma / 2) is the platform default (the RBesT article's choice); HalfNormal(sigma / 8) is a labelled
    sensitivity setting, crossed with both robust weights."""
    rmap = lambda w, tau_div: {"robust_weight": w, "tau_prior": {"dist": "HalfNormal", "scale": round(sigma / tau_div, 10)}, "n_components": 3,
                              "beta_prior": {"mean": 0, "sd": "wide"}}   # 3: engine default before RMAP 1.4; intercept prior N(0, (100 sigma_h)^2) as before RMAP 1.6
    return [
        {"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}},
        {"config_id": "full_pool", "method_id": "FULL_POOL", "params": {"engine": "analytic"}},
        {"config_id": "pp_a0_0.25", "method_id": "PP_FIXED", "params": {"a0": 0.25, "engine": "analytic"}},   # the grid's engines (default now hdbayes)
        {"config_id": "pp_a0_0.5", "method_id": "PP_FIXED", "params": {"a0": 0.5, "engine": "analytic"}},
        {"config_id": "rmap_w0.2", "method_id": "RMAP", "params": rmap(0.2, 2)},
        {"config_id": "rmap_w0.5", "method_id": "RMAP", "params": rmap(0.5, 2)},
        {"config_id": "rmap_w0.2_tau8", "method_id": "RMAP", "params": rmap(0.2, 8)},
        {"config_id": "rmap_w0.5_tau8", "method_id": "RMAP", "params": rmap(0.5, 8)},
        {"config_id": "sam_d0.25sd", "method_id": "SAM", "params": {"delta": round(0.25 * sigma, 10), "informative_prior": "pooled_normal"}},
        {"config_id": "sam_d0.5sd", "method_id": "SAM", "params": {"delta": round(0.5 * sigma, 10), "informative_prior": "pooled_normal"}},
        # stage 3a / 3b continuous engines, register defaults (as the binary grid's ttp / discount / npp / commensurate)
        {"config_id": "ttp_a0.05", "method_id": "TEST_THEN_POOL", "params": {"alpha_test": 0.05}},
        {"config_id": "discount_weibull", "method_id": "DISCOUNT_PRIOR", "params": {"discount_function": "weibull", "alpha_max": 1}},
        {"config_id": "npp", "method_id": "NPP", "params": {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "engine": "quadrature"}},
        {"config_id": "commensurate", "method_id": "COMMENSURATE", "params": {"engine": "quadrature"}},   # the grid's engine (default now psborrow2)
    ]


def calibration_configurations(sigma: float) -> list:
    """Hyperparameter ladders, one per method, from more to less borrowing or the reverse; no_borrow is the paired
    reference. RMAP keeps tau ~ HalfNormal(sigma / 2) and varies the robust weight; commensurate uses tau ~ Gamma(1, sigma^2 / T),
    a prior mean of T current-control patients' worth of precision between the control and the external means. The ends of the
    power-prior, test-then-pool, discount and NPP ladders (a0 0.002 / 0.005, alpha 0.8-0.95, scale 1.5-5, b 300 / 1000) were added
    after the first calibration run, where no setting of those methods met the cap on some histories; run with --configs and
    merged (collect_oc.py --add). SAM's LRT weight has no delta that reaches it (as delta -> 0 the weight tends to 1/2),
    so its prior odds were opened (Steve, 2026-10-28): delta x prior odds below 1 (SAMprior's PPR weight, w = 1 / (1 + R / odds),
    which tends to odds / (1 + odds)), 16 settings run with --configs and merged the same way."""
    cfg = lambda cid, mid, params: {"config_id": cid, "method_id": mid, "params": params}
    out = [cfg("no_borrow", "NO_BORROW", {"engine": "analytic"})]
    out += [cfg(f"pp_a0_{a}", "PP_FIXED", {"a0": a, "engine": "analytic"}) for a in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5)]
    out += [cfg(f"rmap_w{w}", "RMAP", {"robust_weight": w, "tau_prior": {"dist": "HalfNormal", "scale": round(sigma / 2, 10)}, "n_components": 3, "beta_prior": {"mean": 0, "sd": "wide"}}) for w in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9)]
    out += [cfg(f"sam_d{d}sd", "SAM", {"delta": round(d * sigma, 10), "informative_prior": "pooled_normal"}) for d in (0.05, 0.1, 0.15, 0.2, 0.25, 0.35, 0.5)]
    out += [cfg(f"sam_d{d}sd_q{q}", "SAM", {"delta": round(d * sigma, 10), "informative_prior": "pooled_normal", "prior_odds": q})
            for d in (0.1, 0.2, 0.35, 0.5) for q in (0.3, 0.1, 0.03, 0.01)]
    out += [cfg(f"ttp_a{a}", "TEST_THEN_POOL", {"alpha_test": a}) for a in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95)]
    out += [cfg(f"discount_scale{s}", "DISCOUNT_PRIOR", {"discount_function": "weibull", "alpha_max": 1, "weibull_scale": s}) for s in (0.135, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0)]
    out += [cfg(f"npp_b{b}", "NPP", {"a0_prior": {"dist": "beta", "a": 1, "b": b}, "engine": "quadrature"}) for b in (1, 2, 5, 10, 30, 100, 300, 1000)]
    out += [cfg(f"commensurate_T{t}", "COMMENSURATE", {"tau_prior": {"dist": "gamma", "shape": 1, "rate": round(sigma ** 2 / t, 10)}, "engine": "quadrature"})
            for t in (0.3, 1, 3, 10, 30, 100)]
    return out


def scenarios_for(hname: str, h: dict, current_sd: str, history_mode: str, reps: int, seed: int, configs: list | None = None,
                  calibration: bool = False) -> list:
    sigma = h["sigma"]; sign = 1.0 if h["direction"] == "higher_is_better" else -1.0; hist_mean = pooled_mean(h["studies"])
    out = []
    for n_c in N_CONTROL:
        for eff in EFFECTS:
            for s in (d for d in DRIFTS if not calibration or abs(d) <= CALIBRATION_DRIFT + 1e-9):
                mu_c = hist_mean - sign * s * sigma          # history better than the current control by s sigma
                mu_t = mu_c + sign * eff * sigma             # effect in the benefit direction
                sid = f"{hname}_nc{n_c}_eff{eff:.1f}_drift{s:+.3f}".replace("+", "p").replace("-", "m") + ("_knownsd" if current_sd == "true" else "")
                out.append({
                    "scenario_id": sid, "seed": seed, "reps": reps,
                    "endpoint": {"type": "continuous", "name": h["name"], "direction": h["direction"]},
                    "history_mode": history_mode, "current_sd": current_sd, "engine_seed_offset": 1000000,
                    "n_treatment": 2 * n_c, "n_control": n_c, "mean_treatment": round(mu_t, 10), "mean_control": round(mu_c, 10),
                    "sd_treatment": sigma, "sd_control": sigma,
                    "historical": [dict(st) for st in h["studies"]],
                    "design": {"history": hname, "history_label": h["label"], "sigma": sigma, "hist_mean": round(hist_mean, 10),
                               "hist_shift_sd": s, "effect_sd": eff, "direction": h["direction"], "current_sd": current_sd, "calibration": calibration,
                               "note": "hist_shift_sd: the pooled historical mean is better than the true current-control mean by this many SDs"},
                    "configurations": [c for c in (calibration_configurations if calibration else configurations)(sigma) if configs is None or c["config_id"] in configs],
                    "estimand": {"quantities": ["mean_control", "mean_treatment", "mean_difference"],
                                 "treatment_prior": {"dist": "normal", "mean": 0.0, "sd": 100 * sigma},
                                 "control_vague_prior": {"dist": "normal", "mean": 0.0, "sd": 100 * sigma}},
                    "execution": {"n_draws": 20000, "credible_level": 0.95},   # the analysis default (plans.py)
                    "rule": {"threshold": 0.0, "probability": 0.975, "direction": "greater" if sign > 0 else "less"}})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--out", default="examples/oc_full/specs_continuous", help="folder for specs.jsonl (one spec per line) and index.txt")
    ap.add_argument("--limit", type=int, default=0, help="write only the first N scenarios (smoke runs)")
    ap.add_argument("--history-mode", choices=("fixed", "redraw"), default="fixed",
                    help="fixed (default): the historical summaries are used as observed; redraw: they are the true study means and SDs")
    ap.add_argument("--histories", default=",".join(histories()), help="comma-separated subset of " + ", ".join(histories()))
    ap.add_argument("--known-sd-histories", default="homog3",
                    help="histories that also get the known-SD benchmark block (arm sds = sigma, same deviates); empty for none")
    ap.add_argument("--seed", type=int, default=2027, help="one seed for every scenario (common random numbers); simulate.R uses seed*1000 + i")
    ap.add_argument("--configs", default="", help="comma-separated configuration ids to write (default: all 14); keep no_borrow, the paired reference")
    ap.add_argument("--calibration", action="store_true", help="the hyperparameter ladders on the drifts within +-0.5 SD, no known-SD block")
    a = ap.parse_args()
    if a.calibration:
        a.known_sd_histories = ""
    configs = [c for c in a.configs.split(",") if c] or None
    out = REPO_ROOT / a.out; out.mkdir(parents=True, exist_ok=True)
    hs = histories()
    keep, known = [x for x in a.histories.split(",") if x], [x for x in a.known_sd_histories.split(",") if x]
    unknown = set(keep + known) - set(hs)
    if unknown:
        raise SystemExit(f"unknown histories: {sorted(unknown)} (known: {', '.join(hs)})")
    if configs:
        unknown_cfg = set(configs) - {c["config_id"] for c in (calibration_configurations if a.calibration else configurations)(1.0)}
        if unknown_cfg:
            raise SystemExit(f"unknown configurations: {sorted(unknown_cfg)}")
    scenarios = [sc for name in keep for sc in scenarios_for(name, hs[name], "sampled", a.history_mode, a.reps, a.seed, configs, a.calibration)]
    scenarios += [sc for name in known for sc in scenarios_for(name, hs[name], "true", a.history_mode, a.reps, a.seed, configs)]
    if a.limit:
        scenarios = scenarios[:a.limit]
    # one bundle instead of one file per scenario: the group's /scratch4 quota counts files (rockfish/oc_bundle.slurm)
    (out / "specs.jsonl").write_text("".join(json.dumps(sc, separators=(",", ":")) + "\n" for sc in scenarios))
    (out / "index.txt").write_text("\n".join(sc["scenario_id"] for sc in scenarios) + "\n")
    shown = out.relative_to(REPO_ROOT) if out.is_relative_to(REPO_ROOT) else out
    print(f"{len(scenarios)} specs in {shown}/specs.jsonl (reps {a.reps}, history {a.history_mode}; known-SD block: {', '.join(known) or 'none'}); "
          "index.txt lists them in array order")


if __name__ == "__main__":
    main()
