"""Write p(psi) of the Python version (exact_oc_normal.PCurve) for random cases, for check_port.R to compare with the engine."""
import csv, sys, numpy as np, exact_oc_normal as e
rng = np.random.default_rng(20261202)
rows = []
for i in range(200):
    nc = int(rng.choice([20, 50])); se = e.SIGMA / np.sqrt(nc)
    weak = e.weak_params(str(rng.choice(["v", "h10", "h2", "h1"])))
    pc = e.PCurve(e.INF, weak, se)
    ybar = e.INF[0] + float(rng.normal(0, 3)) * se
    for psi in rng.choice(e.PSI, 4, replace=False):
        rows.append(dict(ybar="%.17g" % ybar, se="%.17g" % se, inf_m="%.17g" % e.INF[0], inf_s="%.17g" % e.INF[1],
                         weak_m="%.17g" % weak[0], weak_s="%.17g" % weak[1], psi="%.17g" % psi, p="%.17g" % pc.p(ybar, psi)))
with open(sys.argv[1], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
