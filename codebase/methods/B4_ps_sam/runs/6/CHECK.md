# B4 runs/6: RWD_lang's PS_SAM block reproduced

Status (2026-11-26, Sijia): **passed**, 10 of 10 checks, largest difference 6.7e-16.

## What is checked

One dataset from RWD_lang's own simulation (experiment 26, seed 1; the study Steve and Lang Lang ran on Rockfish),
stored as the engines test fixture `rwd_lang_exp26_seed1`, with RWD_lang's settings (δ = 0.1, vague component and
treatment prior N(0, 5²), trim (0.1, 0.9)). Reference: RWD_lang's PS_SAM block run verbatim with SAMprior 2.0.0, whose
outputs are stored in `rwd_lang_exp26_seed1.expected.json` (copied into actual.json as `rwd_lang_expected`).

## Result (actual.json)

| quantity | platform engine | RWD_lang |
|---|---|---|
| PS prior | N(−0.0317, 0.0588²), σ 0.593 | same, difference ≤ 4.4e-16 |
| retained external controls | 222 | 222 |
| SAM weight | 0.1945 | same, 3.6e-16 |
| posterior control mean (SD) | 0.0252 (0.0498) | same, 5.2e-17 |
| posterior treatment mean (SD) | 0.1850 (0.0425) | same, 6.7e-16 |
| P(mean difference > 0) | 0.98805 | 0.98805 (Monte Carlo tolerance 6.9e-4) |
| decision P > 0.95 | 1 | 1 |

The engine (SAMprior 3.0.0) and RWD_lang (SAMprior 2.0.0) give the same numbers, so the package upgrade changed nothing
in this example.

## Rerun

```
cd codebase/methods/B4_ps_sam/runs/6 && Rscript run.R     # about 20 s
```
