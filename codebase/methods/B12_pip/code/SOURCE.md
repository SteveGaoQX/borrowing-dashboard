# B12 code — where these files come from

| folder | origin | what it is |
|---|---|---|
| `steve_waic_gated/PIP_functions.R` | rockfish `~/research_project/WAIC_gated/func/PIP_functions.R`, commit `dd676e87` (2026-03-08), md5 `9203cfa0…` (also in `codebase/own_projects/WAIC_gated/func/`) | the PIP competitor of the WOW paper: `get_psi_binomial` / `PIP_method_binary`, `get_psi_normal` / `PIP_method_normal`. Per Steve (2026-10-19) organised by an AI assistant from code he was given; checked here against the authors' supplement and exact computations (see `../smoke_result.json`) |
| `authors_supplement/` | Egidi, Pauli & Torelli (2022), Can J Stat 50(2):491–510, journal supplement `stat_ai/borrowing_review/papers/63_Egidi2022_supplement_RStanCode.zip` (R and Stan files only; figures left out; md5 in `MD5.txt`) | the authors' code: `priorconflictcheck.R` (normal model, closed-form p-value and psi selection), `separation_function.R::prior_pred_mix` (Monte Carlo psi selection for the logistic example), the regression examples and their Stan models |
| `exact/` | 自己写（Sijia，2026-11-15，借助 Claude）；正态部分取自 `../smoke_test.R` 的 `exact_p_normal` | binary 的精确 beta-binomial p 值和 psi 选择（取代 WOW 版本的 Monte Carlo）、正态的精确 p 值、作者闭式解；详见 `exact/SOURCE.md` |

Do not edit these files here; fixes go into a new file with a note.
