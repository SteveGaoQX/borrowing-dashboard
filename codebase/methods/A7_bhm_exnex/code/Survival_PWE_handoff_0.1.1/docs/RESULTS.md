# Fiocco package comparison (executed)

Only annual survival rows are audited. Combined endpoints are legacy reporting calculations, not a confirmed author interval algorithm.

| Model | Year | Package median | Combined lower | Combined upper | Paper median | Paper lower | Paper upper |
|---|---:|---:|---:|---:|---:|---:|---:|
| EX | 1 | 0.724 | 0.568 | 0.855 | 0.720 | 0.570 | 0.860 |
| EX | 2 | 0.502 | 0.309 | 0.713 | 0.500 | 0.310 | 0.710 |
| EX | 3 | 0.426 | 0.220 | 0.671 | 0.430 | 0.220 | 0.670 |
| EX | 4 | 0.406 | 0.193 | 0.664 | 0.410 | 0.190 | 0.670 |
| EXNEX | 1 | 0.743 | 0.590 | 0.861 | 0.740 | 0.590 | 0.860 |
| EXNEX | 2 | 0.528 | 0.313 | 0.737 | 0.530 | 0.310 | 0.750 |
| EXNEX | 3 | 0.447 | 0.221 | 0.695 | 0.450 | 0.220 | 0.710 |
| EXNEX | 4 | 0.425 | 0.193 | 0.688 | 0.440 | 0.200 | 0.710 |
| STRAT | 1 | 0.756 | 0.603 | 0.873 | 0.750 | 0.600 | 0.870 |
| STRAT | 2 | 0.555 | 0.335 | 0.768 | 0.540 | 0.320 | 0.770 |
| STRAT | 3 | 0.476 | 0.241 | 0.730 | 0.470 | 0.230 | 0.730 |
| STRAT | 4 | 0.450 | 0.206 | 0.722 | 0.440 | 0.200 | 0.710 |

Extended run: all three current diagnostic screens passed. Passing is not full validation.

Default-count regression against freshly executed full script: EXNEX/STRAT target theta draw maximum absolute differences = 0; EX yearly median max absolute difference ~0.00165.

Reference settings fixed before fitting. No seed selection or hyperparameter tuning was performed to improve agreement with paper values.