# B10 code — where these files come from

`Gaochenyin_SelectiveIntegrative-main/` is a copy (2026-10-19, round-1 agent; only change: files made user-writable)
of the StatsBench RDB_008 input artifact

`/Users/stevegao/Documents/Codex/stat_ai/workspace 2/RDB_008_all-artifacts_codex_gpt-5.5_medium_seq20260703-082240_live/input/artifacts/code/SelectiveIntegrative-main/`

whose `code_sources.md` records the origin as `https://github.com/Gaochenyin/SelectiveIntegrative` ("Included copy:
SelectiveIntegrative-main/", directory manifest SHA256 `6040aec8…`). It is the repository cited by the survival paper
(Gao et al., ICML 2025, arXiv 2410.18409).

Which commit: the R files carry mtime 2025-05-14 17:29:17 EDT = 21:29:17 UTC, which is exactly the committer time of
`c126485dda959982198b3deb93487e1a0a24350f` ("update survival framework"), the current HEAD of
Gaochenyin/SelectiveIntegrative (GitHub API, checked 2026-10-19). The installed package on this Mac reports
`RemoteSha: c126485dda959982198b3deb93487e1a0a24350f`, and `smoke_test.R` step 0 verifies that all 10 functions
defined in these R files are identical (deparsed body and arguments) to the installed namespace. The match of the
copy to that commit is inferred from the timestamps plus the function-level identity, not from a git checkout.

| file | sha256 |
|---|---|
| `R/srEC.R` (continuous: `srEC`) | `0b8577a41a9074bc7cbff6b58a601cdd4f6f7dec0f9d75b9f15972fbb78f72fa` |
| `R/srEC_Surv.R` (survival: `srEC_Surv`, `RMST`, `RMST.surv`) | `947eda24f03434c73ad9390b2460696f27312ac7b1066656e0f9cd60dd2d58c1` |
| `R/utils_ACW.R` (`estimate_hc`, `cal_eqs*`, `expit`, …) | `01bd7eb45442d08f1847339a2f5de1940c726abc8db968f6d59e01b7bca29619` |
| `DESCRIPTION` (Package SelectiveIntegrative, Version 2.0; Imports glmnet, MASS, survival, BB) | `3fa9c447d67bfac0fc393babc882a1606d28194647daab65803aa629e3e7453f` |

Installed copy used by the smoke test: `/Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/library/SelectiveIntegrative`
(system library — **not** `codebase/.library` as LIBRARY_LOG.md says), installed 2025-07-21 18:08 UTC by
remotes/devtools from GitHub (`RemoteType: github`, `RemoteUsername: Gaochenyin`, `RemoteRef: HEAD`). Note the
installed DESCRIPTION lacks `caret`, which `srEC()` calls as `caret::train` (caret 7.0.1 is in the system library).

TODO: add Gaochenyin/SelectiveIntegrative to `borrowing_review/fetch_sources.sh` and snapshot it with
`scripts/vendor_packages.py` (the snapshot in `codebase/packages/SelectiveIntegrative` is the different
IntegrativeStats/SelectiveIntegrative v0.5 repository); then this copy can be dropped.
