# code/authors_sim — the authors' simulation code (not edited)

- Upstream: https://github.com/jeffrey-boatman/asymmetric-borrowing-simulation
- Commit: `f17300febb634ff7a0aa6573ae5d57c6cfded902` (2020-02-27)
- Copied 2026-11-16 by Sijia (git clone, `.git` and the `.Rproj` / `.gitignore` files left out).
- What it is: the simulation code of Boatman, Vock & Koopmeiners (2021), Stat Med 40:5115–5130 (arXiv 2003.09680).
  `R/functions.R::main_sim()` generates one replicate of Simulation Part 1 and fits every estimator through `borrowr::pate`;
  `R/sim.R` is the authors' driver for their five departmental servers (not used here); `R/summary-main.R` is how they
  summarised Part 1 (bias = mean error, rmse = sqrt(mean error²), weight = mean posterior weight); `R/functions.R::acic_sim()`
  and `R/summary-ACIC.R` are Part 2 (ACIC 2016, needs the `aciccomp2016` package; not run).
- The authors used a development build of borrowr (0.1.1.9999); we run CRAN borrowr 0.2.0, which still has the
  `model_prior = "power"` option their code uses.

Do not edit these files; runs/2/run_figure1.R calls `main_sim()` as it is.
