# B9 code — where these files come from

The authors of Tan et al. (2022) released no code (the arXiv version says the Section 3 R code is "available online",
but the only supplement shipped with the journal and PMC versions is `mmc1.docx`, Web Appendices A–C, prose only;
see `stat_ai/borrowing_review/platform_todo_evidence.md`, row B9-survival). Both files here are **in-house**.
Copied unmodified on 2026-10-19 by the round-1 agent. Do not edit them here; fixes go into a new file with a note.

| file | copied from | original mtime | sha256 | what it is |
|---|---|---|---|---|
| `run_M6_TAN.R` | `/Users/stevegao/Documents/Codex/stat_ai/master_dataset/reference/run_M6_TAN.R` | 2026-07-24 18:54 | `5f8dd6ac630d8e0f8ff49fd8c31f51b7d7c82ef20649e7f3e8a41ef4210408c5` | MDS-1 reference implementation. `tan_exp_twostep()` = exponential model in both steps, closed-form MLE, weight `w = exp(-c·|β̂_ext|)`, model-based SE, one-sided α = 0.025. The driver part reads MDS-1 data and is **not** executed by `smoke_test.R` (only the function definitions are evaluated). **This is the chosen code.** |
| `TAN_method.R` | `/Users/stevegao/Documents/Codex/stat_ai/tmp/reference/multi_type_data/R/func/TAN_method.R` | 2026-04-02 16:08 | `9839344cf18abcb47f3453b24730921d9691cbf19e14d31c9661563c03f7c360` (md5 `9e375d32…`) | Cox model in both steps (`TAN_method()`; also `TAN_method_org()`), RMST from `survfit`. Byte-identical (md5) to `Codex/RWD_survival/TAN_method.R`, `Codex/MAP_with_typeI_and_typeII_data/R/func/TAN_method.R` and the StatsBench RDB_006 input artifact `stat_ai/workspace 2/RDB_006_…/input/artifacts/code/TAN_method.R`. The RWD_survival project runs it on Rockfish from `~/research_project/RWD_survival` (path in `MAP_with_typeI_and_typeII_data/slurm/19/submit_all.sh`; that script passes `POWER_ETA=0.95`, i.e. one-sided 0.05, not the paper's 0.025). |

Not copied (recorded only):

- `stat_ai/workspace 2/RDB_006_all-artifacts_codex_gpt-5.5_medium_seq20260703-082240_live/workspace/outputs/codes/run_exponential_twostep_simulation.R`
  — StatsBench agent's simulation harness for the paper's Figures 2b/3. Known defects (platform_todo_evidence.md,
  row B9-survival-code-RDB006): baseline hazard log(2)/18 instead of Web Appendix C's λ0 = 0.043, continuity
  correction eps = 0.5 (lines 93–97), c fitted on a grid instead of the paper's c = 8.25. Not a reference.
- The "in-house implementation validated on Rockfish 2026-09-15" named in `borrowing_methods_table.md` (row B9) and
  `platform_todo_draft.md` could **not** be located on this Mac: no R, shell or Markdown file with the Web Appendix C parameters
  (λ0 = 0.043, p_lost = 0.05, w_down = 0.6, d_target = 655) exists under `/Users/stevegao/Documents/Codex` outside the
  review notes. If that run exists it is on Rockfish (path unknown; candidates: `~/research_project/RWD_survival`,
  `/scratch4/yxu70/…`). TODO: find it and copy the script + output here.
