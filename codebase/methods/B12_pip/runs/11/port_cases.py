"""Write p(psi) of the Python port (exact_oc.p_curve_all) for random cases, for check_port.R to compare with the engine."""
import csv, sys, numpy as np, exact_oc as e
rng = np.random.default_rng(20261202)
rows = []
for i in range(300):
    n = int(rng.choice([30, 60]))
    nh = 300
    xh = int(rng.integers(15, 160))
    weak_kind = str(rng.choice(["u", "c2", "c10"]))
    inf = (1.0 + xh, 1.0 + nh - xh)
    weak = e.weak_params(weak_kind, xh, nh)
    pc = e.p_curve_all(n, inf, weak)
    x = int(rng.integers(0, n + 1))
    for j in rng.choice(len(e.GRID), 5, replace=False):
        rows.append(dict(n=n, x=x, inf_a=inf[0], inf_b=inf[1], weak_a="%.17g" % weak[0], weak_b="%.17g" % weak[1], psi="%.17g" % e.GRID[j], p="%.17g" % pc[j, x]))
with open(sys.argv[1], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
