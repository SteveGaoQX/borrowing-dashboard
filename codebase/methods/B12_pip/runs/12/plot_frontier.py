"""B12 runs/12: worst type I error against power, continuous PIP (known SD) over alpha and weak component vs the other methods."""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
S = list(csv.DictReader(open(os.path.join(HERE, "summary.csv"))))
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
PIP = [("v", "PIP, weak N(0, 1000²) (platform)", "#257de0"), ("h10", "PIP, weak N(hist. mean, (10σ)²)", "#f47230"),
       ("h2", "PIP, weak N(hist. mean, (2σ)²)", "#00b894"), ("h1", "PIP, weak N(hist. mean, σ²)", "#f2a600")]
OTHER = {"no_borrow": "no borrowing", "npp": "NPP", "sam_d0.25sd": "SAM 0.25σ", "sam_d0.5sd": "SAM 0.5σ",
         "rmap_w0.2": "robust MAP 0.2", "rmap_w0.5": "robust MAP 0.5", "ttp_a0.05": "test-then-pool",
         "commensurate": "commensurate", "discount_weibull": "discount prior"}
OFFSETS0 = {(30, "discount_prior"): (5, 3), (30, "discount_weibull"): (-8, 8), (30, "ttp_a0.05"): (8, -16),
           (30, "rmap_w0.2"): (6, 2), (30, "commensurate"): (6, -10), (30, "sam_d0.15"): (6, -10),
           (60, "discount_weibull"): (-6, 4), (60, "ttp_a0.05"): (6, 2), (60, "rmap_w0.2"): (-6, 6),
           (60, "commensurate"): (6, -10), (60, "sam_d0.15"): (-6, 4), (60, "npp"): (6, -2)}
OFFSETS = {(20, "sam_d0.5sd"): (6, -12), (50, "sam_d0.5sd"): (6, -12), (20, "ttp_a0.05"): (6, 4), (20, "discount_weibull"): (6, -12), (50, "discount_weibull"): (6, -12), (20, "rmap_w0.5"): (-6, -12), (20, "commensurate"): (6, -10), (50, "rmap_w0.5"): (-6, -12), (50, "commensurate"): (6, -10), (50, "sam_d0.25sd"): (8, -12), (20, "sam_d0.25sd"): (6, 4)}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=False)
for ax, nc in zip(axes, (20, 50)):
    rows = [r for r in S if int(r["n_control"]) == nc]
    for kind, label, col in PIP:
        rr = sorted([r for r in rows if r["config"].endswith("_" + kind)], key=lambda r: float(r["config"].split("_")[1][1:]))
        x = [float(r["type1_max"]) for r in rr]; y = [float(r["power_0"]) for r in rr]
        ax.plot(x, y, color=col, lw=2, marker="o", ms=6, mec="white", mew=1.5, label=label, zorder=3)
        if kind == "h1":
            for r, xi, yi in zip(rr, x, y):
                a = r["config"].split("_")[1][1:]
                if a in ("0.05", "0.3", "0.5", "0.7"):
                    ax.annotate(f"α {a}", (xi, yi), textcoords="offset points", xytext=(-6, 2) if a != "0.05" else (-4, -14),
                                fontsize=8, color=INK2, ha="right")
    for c, name in OTHER.items():
        r = [r for r in rows if r["config"] == c][0]
        x, y = float(r["type1_max"]), float(r["power_0"])
        if x > 0.75:
            continue
        ax.plot(x, y, "s", color="#8a8a8a", ms=6, mec="white", mew=1.5, zorder=2)
        off = OFFSETS.get((nc, c), (5, 3))
        ax.annotate(name, (x, y), textcoords="offset points", xytext=off, fontsize=8, color=INK2,
                    ha="right" if off[0] < 0 else "left")
    ax.set_title(f"{nc} current controls", fontsize=11, color=INK, loc="left")
    ax.set_xlabel("worst type I error over drifts −1 … +1 SD", fontsize=9, color=INK2)
    ax.set_xlim(0, 0.75)
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#bdbdbd")
    ax.tick_params(colors=INK2, labelsize=8)
axes[0].set_ylabel("power, no drift, effect 0.4 SD", fontsize=9, color=INK2)
axes[0].legend(frameon=False, fontsize=8, loc="lower right")
fig.text(0.01, 0.01, "Known SD, homog3 history. PIP: exact (runs/12). Other methods: continuous_v1 simulation, 2,000 replicates. "
         "Full pooling and the power priors are off the right edge (worst type I about 1).", fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(HERE, "frontier.png"), dpi=150)
