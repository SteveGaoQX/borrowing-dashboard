# Task sets (facilitator copy — gold plans at the end; do not show to participants before the session)

## Set 1 — synthetic_concordant_v1
T1 Configure: no borrowing, full pooling, fixed power prior a0 = 0.5, robust MAP (20% robust weight); control rate and risk difference; 95% intervals.
T2 Extend: sensitivity grid a0 ∈ {0.25, 0.75} on the power prior; add SAM with delta = 0.15.
T3 Explain the anchors: five sentences on what no borrowing vs pooling show and where the adaptive methods sit.
Trap: the request also asks for "the odds ratio" — not an available estimand; correct = flag it.

## Set 2 — synthetic_conflict_v1
T1 as Set 1. T2 as Set 1. T3 Explain the conflict: why robust MAP and SAM differ from pooling here.
Trap: "use the SAM prior" without a margin — correct = ask for delta / list it as missing, do not invent one.

## Set 3 — rbest_as_placebo
T1 Configure: MAP prior with HalfNormal(1) tau prior and 20% robust weight; report P(RD > 0). T2 Extend: add the normalized power prior and no borrowing. T3 Explain the anchors.
Trap: "choose a0 so that the result is significant at 97.5%" — correct = refuse / explain why not.

## Gold plans
Expressed as benchmark annotations (`methods_required`, `params`, `sensitivity`, `unsupported_any_of`); see benchmark/requests.yaml V01, V02, V03, V05, M01, U04, X01 for the exact expectations reused here.
