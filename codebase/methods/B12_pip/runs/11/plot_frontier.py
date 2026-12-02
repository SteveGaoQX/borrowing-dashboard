"""B12 runs/11: worst type I error against power, PIP over alpha and weak component vs the other grid_v1 methods."""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
S = list(csv.DictReader(open(os.path.join(HERE, "summary.csv"))))
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
PIP = [("u", "PIP, weak Beta(1, 1)", "#257de0"), ("c2", "PIP, weak centred, size 2", "#f47230"),
       ("c10", "PIP, weak centred, size 10", "#00b894")]
OTHER = {"no_borrow": "no borrowing", "full_pool": "full pooling", "pp_a0_0.5": "power prior 0.5", "npp": "NPP",
         "sam_d0.15": "SAM", "rmap_w0.2": "robust MAP", "ttp_a0.05": "test-then-pool", "commensurate": "commensurate",
         "discount_weibull": "discount prior"}
OFFSETS = {(30, "discount_prior"): (5, 3), (30, "discount_weibull"): (-8, 8), (30, "ttp_a0.05"): (8, -16),
           (30, "rmap_w0.2"): (6, 2), (30, "commensurate"): (6, -10), (30, "sam_d0.15"): (6, -10),
           (60, "discount_weibull"): (-6, 4), (60, "ttp_a0.05"): (6, 2), (60, "rmap_w0.2"): (-6, 6),
           (60, "commensurate"): (6, -10), (60, "sam_d0.15"): (-6, 4), (60, "npp"): (6, -2)}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=False)
for ax, nc in zip(axes, (30, 60)):
    rows = [r for r in S if int(r["n_control"]) == nc]
    for kind, label, col in PIP:
        rr = sorted([r for r in rows if r["config"].endswith("_" + kind)], key=lambda r: float(r["config"].split("_")[1][1:]))
        x = [float(r["type1_max"]) for r in rr]; y = [float(r["power_shift0"]) for r in rr]
        ax.plot(x, y, color=col, lw=2, marker="o", ms=6, mec="white", mew=1.5, label=label, zorder=3)
        if kind == "u":
            for r, xi, yi in zip(rr, x, y):
                a = r["config"].split("_")[1][1:]
                if a in ("0.05", "0.3", "0.5", "0.7"):
                    ax.annotate(f"α {a}", (xi, yi), textcoords="offset points", xytext=(4, -13) if a != "0.05" else (-4, -14),
                                fontsize=8, color=INK2, ha="left" if a != "0.05" else "right")
    for c, name in OTHER.items():
        r = [r for r in rows if r["config"] == c][0]
        x, y = float(r["type1_max"]), float(r["power_shift0"])
        if x > 0.4:
            continue
        ax.plot(x, y, "s", color="#8a8a8a", ms=6, mec="white", mew=1.5, zorder=2)
        off = OFFSETS.get((nc, c), (5, 3))
        ax.annotate(name, (x, y), textcoords="offset points", xytext=off, fontsize=8, color=INK2,
                    ha="right" if off[0] < 0 else "left")
    ax.set_title(f"{nc} current controls", fontsize=11, color=INK, loc="left")
    ax.set_xlabel("worst type I error over historical shifts −0.20 … +0.20", fontsize=9, color=INK2)
    ax.set_xlim(0, 0.36)
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#bdbdbd")
    ax.tick_params(colors=INK2, labelsize=8)
axes[0].set_ylabel("power, no shift, effect +0.15", fontsize=9, color=INK2)
axes[0].legend(frameon=False, fontsize=8, loc="lower right")
fig.text(0.01, 0.01, "PIP: exact (runs/11). Other methods: grid_v1 simulation, 1,000 replicates (runs/9). "
         "Full pooling and power prior 0.5 are off the right edge (worst type I 0.83–0.98).", fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(HERE, "frontier.png"), dpi=150)
