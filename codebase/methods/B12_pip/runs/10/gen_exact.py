"""B12 runs/10: exact binary PIP conflict p-values by rational arithmetic (Python fractions), the reference for run.R.

    python3 codebase/methods/B12_pip/runs/10/gen_exact.py        (about 30 seconds; writes exact_p.csv.gz here)

m(k) = (1 - psi) I(k) + psi W(k), I and W the beta-binomial pmfs of the informative and weak components (integer
parameters, so every pmf value is a rational number); p = sum of m(k) over the k with m(k) <= m(x), computed exactly.
Grid: n in {1, 5, 30, 100, 300} (every x for n <= 30, every 10th plus both ends otherwise) x 7 histories x 5 vague /
weak priors Beta(1, 1), (2, 2), (1, 3), (3, 1), (5, 5) x 25 values of psi; informative = vague + history.
"""
import csv, gzip, io, itertools, os
from fractions import Fraction as F
from math import comb, factorial

def beta_fn(p, q):                      # B(p, q) for positive integers, exactly
    return F(factorial(p - 1) * factorial(q - 1), factorial(p + q - 1))

def betabinom(n, a, b):
    bab = beta_fn(a, b)
    return [F(comb(n, k)) * beta_fn(k + a, n - k + b) / bab for k in range(n + 1)]

HISTORIES = [(20, 80), (4, 80), (2, 300), (298, 300), (150, 300), (40, 1000), (0, 50)]
VAGUE = [(1, 1), (2, 2), (1, 3), (3, 1), (5, 5)]
PSI = sorted(set([F(i, 20) for i in range(21)] + [F(1, 50), F(7, 25), F(6, 25), F(13, 25)]))

here = os.path.dirname(os.path.abspath(__file__))
rows = 0
with io.TextIOWrapper(gzip.GzipFile(os.path.join(here, "exact_p.csv.gz"), "wb", mtime=0), newline="") as fh:   # mtime 0: same bytes on every run
    w = csv.writer(fh)
    w.writerow(["x", "n", "inf_a", "inf_b", "weak_a", "weak_b", "psi_num", "psi_den", "p_exact"])
    for n in (1, 5, 30, 100, 300):
        xs = list(range(n + 1)) if n <= 30 else sorted(set(list(range(0, n + 1, 10)) + [0, 1, 2, n - 2, n - 1, n]))
        for (xh, nh), (va, vb) in itertools.product(HISTORIES, VAGUE):
            inf = (va + xh, vb + nh - xh)
            I, W = betabinom(n, *inf), betabinom(n, va, vb)
            for psi in PSI:
                m = [(1 - psi) * I[k] + psi * W[k] for k in range(n + 1)]
                for x in xs:
                    p = sum(v for v in m if v <= m[x])
                    w.writerow([x, n, inf[0], inf[1], va, vb, psi.numerator, psi.denominator, repr(float(p))])
                    rows += 1
print(f"wrote {rows} exact p-values to exact_p.csv.gz")
