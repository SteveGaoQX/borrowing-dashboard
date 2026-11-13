# Run 1: paper Table I / III

155/164 comparison records meet the documented tolerance; nine remain unresolved. This is not a complete paper-reproduction PASS. The 164 records include the same paper cell compared against different implementations. STRAT uses independent integration. All 40 paper EX-probability comparisons meet the .02 criterion.

## Unresolved records

|case|implementation|method|table|parameter|metric|actual|paper|MCSE|rounding_half_unit|tolerance|rounding_match|pass|
|---|---|---|---|---|---|---|---|---|---|---|---|---|
|original|OncoBayes2|EX|III|tau|q0.975|1.03025752804958|1.01|0.00456985679604971|0.005|0.0187095703881491|FALSE|FALSE|
|original|independent quadrature|STRAT|I|p[8]|median|0.16377266458118|0.17|0|0.005|0.00500001|FALSE|FALSE|
|original|independent quadrature|STRAT|I|p[9]|median|0.0409457746904041|0.04|0|5e-04|0.00050001|FALSE|FALSE|
|nugget|OncoBayes2|EXNEX|I|p[9]|median|0.122058086361202|0.13|0.000462524747607516|0.005|0.00638757424282255|FALSE|FALSE|
|nugget|OncoBayes2|EXNEX|III|tau|q0.5|0.386834391462928|0.36|0.00177704476704457|0.005|0.0103311343011337|FALSE|FALSE|
|nugget|OncoBayes2|EXNEX|III|tau|q0.975|1.46184931551036|1.4|0.00666384618426297|0.005|0.0249915385527889|FALSE|FALSE|
|nugget|bhmbasket|EXNEX|I|p[9]|median|0.122882293398283|0.13|0.000598036350082147|0.005|0.00679410905024644|FALSE|FALSE|
|nugget|bhmbasket|EXNEX|III|tau|q0.5|0.395152524828567|0.36|0.00661458123983569|0.005|0.0248437437195071|FALSE|FALSE|
|nugget|independent quadrature|STRAT|I|p[9]|median|0.0409457746904041|0.04|0|5e-04|0.00050001|FALSE|FALSE|

Full comparison: ../6/binary_paper_comparisons.csv. No prior or seed was tuned to remove differences. Onco and bhmbasket differ in the tau lower bound (0 vs .001); priors are transcribed from the archived vignette, not an independently obtained appendix.
