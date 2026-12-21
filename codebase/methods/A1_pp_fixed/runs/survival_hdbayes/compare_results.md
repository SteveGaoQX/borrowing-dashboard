hdbayes 0.2.0, CmdStan 2.40.0, 20,000 draws, t* = default; MCSE of the hdbayes log HR about 0.0043.

- test_helper: engines/tests/testthat/helper-survival.R surv_dataset(): 3 intervals, two external studies, summaries only
- synthetic_survival_v1: examples/datasets: 6 intervals, three external studies (one with records), no covariates
- synthetic_pskm_v1: examples/datasets: records with covariates age_std, stage3, ecog1 (hdbayes adjusts for them; the previous engines cannot)
- conflict: test_helper with external hazards about three times the current control's

| dataset | run | log HR (sd) | RMST diff (sd) | S_c(t*) | S_t(t*) | a0 (sd) | data | s |
|---|---|---|---|---|---|---|---|---|
| test_helper | PP_FIXED a0=0.5, analytic (previous) | -0.485 (0.311) | 0.801 (0.561) | 0.652 | 0.768 | 0.500 |  | 1.2 |
| test_helper | PP_FIXED a0=0.5, hdbayes | -0.535 (0.313) | 0.979 (0.528) | 0.639 | 0.764 | 0.500 | summary | 2.4 |
| test_helper | PP_FIXED a0=0.5, hdbayes, flat baseline (half-normal sd 1e4) | -0.533 (0.312) | 0.976 (0.526) | 0.640 | 0.764 | 0.500 | summary | 1.9 |
| test_helper | PP_FIXED a0=0.5, analytic, Gamma(1, 1e-8) priors | -0.534 (0.310) | 0.571 (0.580) | 0.638 | 0.721 | 0.500 |  | 0.2 |
| test_helper | NPP Beta(1,1), quadrature (previous) | — (—) | 0.800 (0.562) | 0.652 | 0.768 | 0.613 (0.247) |  | 0.1 |
| test_helper | NPP Beta(1,1), quadrature, Gamma(1, 1e-8) priors | — (—) | 0.569 (0.584) | 0.639 | 0.721 | 0.607 (0.249) |  | 0.1 |
| test_helper | NPP Beta(1,1), hdbayes | -0.529 (0.312) | 0.967 (0.528) | 0.640 | 0.764 | 0.622 (0.245) | summary | 12.0 |
| synthetic_survival_v1 | PP_FIXED a0=0.5, analytic (previous) | -0.175 (0.164) | 0.876 (0.856) | 0.417 | 0.515 | 0.500 |  | 0.1 |
| synthetic_survival_v1 | PP_FIXED a0=0.5, hdbayes | -0.209 (0.163) | 1.086 (0.832) | 0.403 | 0.478 | 0.500 | summary | 3.5 |
| synthetic_survival_v1 | PP_FIXED a0=0.5, hdbayes, flat baseline (half-normal sd 1e4) | -0.210 (0.163) | 1.089 (0.835) | 0.403 | 0.478 | 0.500 | summary | 3.6 |
| synthetic_survival_v1 | PP_FIXED a0=0.5, analytic, Gamma(1, 1e-8) priors | -0.209 (0.163) | 0.483 (0.847) | 0.404 | 0.433 | 0.500 |  | 0.1 |
| synthetic_survival_v1 | NPP Beta(1,1), quadrature (previous) | — (—) | 0.897 (0.876) | 0.414 | 0.515 | 0.563 (0.262) |  | 0.2 |
| synthetic_survival_v1 | NPP Beta(1,1), quadrature, Gamma(1, 1e-8) priors | — (—) | 0.584 (0.927) | 0.392 | 0.433 | 0.506 (0.276) |  | 0.2 |
| synthetic_survival_v1 | NPP Beta(1,1), hdbayes | -0.215 (0.169) | 1.118 (0.870) | 0.401 | 0.478 | 0.589 (0.252) | summary | 24.0 |
| synthetic_pskm_v1 | PP_FIXED a0=0.5, analytic (previous) | -0.334 (0.131) | 2.689 (1.116) | 0.145 | 0.263 | 0.500 |  | 0.2 |
| synthetic_pskm_v1 | PP_FIXED a0=0.5, hdbayes | -0.265 (0.131) | 2.019 (0.999) | 0.172 | 0.246 | 0.500 | participant_level | 7.2 |
| synthetic_pskm_v1 | PP_FIXED a0=0.5, hdbayes, flat baseline (half-normal sd 1e4) | -0.263 (0.130) | 2.004 (0.990) | 0.173 | 0.246 | 0.500 | participant_level | 7.3 |
| synthetic_pskm_v1 | PP_FIXED a0=0.5, analytic, Gamma(1, 1e-8) priors | -0.374 (0.130) | 2.371 (1.083) | 0.125 | 0.223 | 0.500 |  | 0.1 |
| synthetic_pskm_v1 | NPP Beta(1,1), quadrature (previous) | — (—) | 2.710 (1.123) | 0.144 | 0.263 | 0.607 (0.241) |  | 0.1 |
| synthetic_pskm_v1 | NPP Beta(1,1), quadrature, Gamma(1, 1e-8) priors | — (—) | 2.377 (1.079) | 0.125 | 0.223 | 0.598 (0.242) |  | 0.1 |
| synthetic_pskm_v1 | NPP Beta(1,1), hdbayes | -0.260 (0.130) | 1.978 (0.986) | 0.176 | 0.248 | 0.677 (0.208) | participant_level | 39.6 |
| conflict | PP_FIXED a0=0.5, analytic (previous) | -1.339 (0.295) | 3.236 (0.562) | 0.368 | 0.768 | 0.500 |  | 0.1 |
| conflict | PP_FIXED a0=0.5, hdbayes | -1.362 (0.292) | 3.390 (0.520) | 0.361 | 0.765 | 0.500 | summary | 2.3 |
| conflict | PP_FIXED a0=0.5, hdbayes, flat baseline (half-normal sd 1e4) | -1.364 (0.292) | 3.395 (0.517) | 0.361 | 0.765 | 0.500 | summary | 2.3 |
| conflict | PP_FIXED a0=0.5, analytic, Gamma(1, 1e-8) priors | -1.360 (0.295) | 2.972 (0.581) | 0.360 | 0.721 | 0.500 |  | 0.1 |
| conflict | NPP Beta(1,1), quadrature (previous) | — (—) | 1.536 (0.822) | 0.563 | 0.768 | 0.053 (0.069) |  | 0.1 |
| conflict | NPP Beta(1,1), quadrature, Gamma(1, 1e-8) priors | — (—) | 1.675 (0.866) | 0.505 | 0.721 | 0.095 (0.130) |  | 0.1 |
| conflict | NPP Beta(1,1), hdbayes | -0.967 (0.373) | 2.153 (0.832) | 0.501 | 0.765 | 0.106 (0.143) | summary | 31.7 |
