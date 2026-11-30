"""Write the Track-S history bank (docs/design/BENCHMARK_TRACK_S_BINARY.md): K realized histories per binary history
design, drawn from the declared population model with recorded seeds, as count tables usable as the `historical`
entries of a simulate.R spec (history_mode fixed).

Designs (src/dynborrow/sim/track_s_binary.py, DESIGNS; the generating parameters of scripts/make_oc_grid.py and the
history shapes of scripts/make_oc_grid_continuous.py): homog3 = 3 studies x 100 at 0.30; hetero3 = 3 studies x 100 at
fixed rates 0.25 / 0.30 / 0.35; single1 = 1 study x 300 at 0.30; homog5 = 5 studies x 60 at 0.30; hetero5 = 5 studies x 60
at 0.25 / 0.275 / 0.30 / 0.325 / 0.35 (homog3's and hetero3's 300 patients and range of rates in five studies); the
rare-event family single1r (1 x 600), homog3r (3 x 200) and hetero3r (3 x 200 at p0 x 0.75 / 1 / 1.25) at p0 = 0.05 and
0.10 (designs single1r_p05 .. hetero3r_p10; drift on the log-odds scale, their own domain (0.005, 0.995)). Each study's
count is Binomial(n, p), history k of design d (its position in DESIGNS) drawn with numpy RandomState(31,000,000 +
1000 d + k).
Each history records, for both experiments (conditional: drift from the realized pooled rate; repeated: drift from the
population rate 0.30), whether the protocol's whole window lies inside the declared domain (every true rate strictly
inside (0.02, 0.98)); a history whose window is not available is counted in the manifest's summary, never redrawn.
Output: examples/oc_full/history_bank/<design>/manifest.json. --check regenerates and compares with the committed files.
Usage: python scripts/make_history_bank.py [--k 30] [--designs homog3,...,hetero3r_p10] [--check]"""
import argparse, json
from dynborrow import REPO_ROOT
from dynborrow.sim import track_s_binary as ts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=ts.K_BANK, help=f"histories per design (at most {ts.K_MAX})")
    ap.add_argument("--designs", default=",".join(ts.DESIGNS))
    ap.add_argument("--check", action="store_true", help="regenerate and compare with the committed manifests; write nothing")
    a = ap.parse_args()
    designs = [d for d in a.designs.split(",") if d]
    unknown = set(designs) - set(ts.DESIGNS)
    if unknown:
        raise SystemExit(f"unknown designs: {sorted(unknown)} (known: {', '.join(ts.DESIGNS)})")
    bad = []
    for d in designs:
        text = json.dumps(ts.bank_manifest(d, a.k), indent=1) + "\n"
        path = REPO_ROOT / ts.BANK_DIR / d / "manifest.json"
        if a.check:
            if not path.exists() or path.read_text() != text:
                bad.append(str(path.relative_to(REPO_ROOT)))
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        m = json.loads(text)
        print(f"{d}: {m['K']} histories, pooled rate {m['summary']['pooled_rate_min']:.3f} .. {m['summary']['pooled_rate_max']:.3f}; "
              f"conditional window unavailable for {len(m['summary']['conditional_window_unavailable'])} "
              f"({', '.join(m['summary']['conditional_window_unavailable']) or 'none'}) -> {path.relative_to(REPO_ROOT)}")
    if a.check:
        if bad:
            raise SystemExit("history bank differs from the committed manifests: " + ", ".join(bad))
        print(f"history bank unchanged ({', '.join(designs)})")


if __name__ == "__main__":
    main()
