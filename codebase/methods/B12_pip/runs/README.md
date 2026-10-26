# B12 runs (to be saved, Yao task 4)

1. Binary, no conflict: x = 13, n = 30, x_h = 20, n_h = 80, alpha 0.05 -> exact psi 0 (smoke test).
2. Binary, conflict: x = 24 -> exact psi 0.24; WOW Monte Carlo median 0.16 (finding).
3. Normal, conflict: ybar 2.0, n 50, sigma 3, history N(0.5, 0.3^2), weak N(0, 100^2) -> exact psi 0.05.
4. Authors' closed form (priorconflictcheck.R setting: theta0 0, SDs 4 / 400, data SD 1, n 100, sbar 1.2) -> p(psi) curve reproduced to 1e-14.
