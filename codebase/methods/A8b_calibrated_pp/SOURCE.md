# Source and provenance

Pan H, Yuan Y, Xia J (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66(5):979–996. https://doi.org/10.1111/rssc.12204

Source: supplied journal PDF, Sections 2–4 and Appendices A.2–A.3. Tables 2–3 CPP reference values are stored once in `code/cppborrowpaper/inst/extdata/paper_targets.csv`. The paper PDF is not redistributed.

`cppborrowpaper` 0.6.2 is project-written code derived from the earlier 0.3.0 implementation, not software supplied or endorsed by the paper's authors. The original 0.3.0 source tarball SHA256 is a1937d8a0e40d72ae0928b0580669697ff9aaf0e52003575e3cdd4e89c546c4d.

Normal completed-run evidence and binary Plan B evidence are retained from the prior cumulative experiments, restricted here to Tables 2–3. The printed-formula and literal-binary audits were rerun on 2026-12-27. They are failure evidence, not completed sequential trials. The subsequent paper audit replayed all 50 normal and 40 Plan B scenarios (900,000 trials total); all common retained summary fields matched exactly. The 200 paper probability/sample-size values were independently checked against the journal tables.

The earlier review already noted binary gamma ambiguity, unspecified calibration sample size and failure to recover Table 1 constants. Current implementation choices and the independent normal posterior derivation are documented in README.md and POSTERIOR.md. Author correspondence offered a student response; no response has been received.

Binary rows in paper_targets.csv leave sd0 blank because a standard-deviation input is not applicable to Bernoulli outcomes. This metadata correction does not change any simulation result.

Hashes normalize CRLF to LF. README.md, status.json and the manifest itself are excluded from MANIFEST_SHA256.json.

Repository submission base: SteveGaoQX/borrowing-dashboard `d620909ce2a3ba7fe02772ee4388a406573e75c1`. Source and simulation evidence match the approved checked package; status and smoke/run entry points are integrated with the existing method folder.
