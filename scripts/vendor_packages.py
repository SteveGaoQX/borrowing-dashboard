"""Snapshot every package / author-code repository used by the borrowing review into codebase/packages/<name>/.

Source: the shallow clones in <stat_ai>/borrowing_review/src/<name>/ (made by borrowing_review/fetch_sources.sh).
Each snapshot is the clone minus .git, pkgdown sites and files above --max-size; SOURCE.md records the upstream URL,
commit, commit date, package name/version (from DESCRIPTION) and every excluded file, so the snapshot is reproducible.
codebase/packages/INDEX.csv lists all snapshots with the review rows that use them and the version pinned in engines/renv.lock.

Re-runnable: an existing snapshot is replaced only with --force.

Local changes: a snapshot listed in LOCAL_PATCHES gets its patch (scripts/vendor_patches/<name>.patch) applied after
every copy, and SOURCE.md / SOURCE.json record it; if the patch no longer applies to the upstream copy, the script stops
and leaves the old snapshot in place, so a refresh can never silently drop the change.

    python3 scripts/vendor_packages.py            # snapshot everything listed in PACKAGES
    python3 scripts/vendor_packages.py --only RBesT hdbayes
    python3 scripts/vendor_packages.py --force
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_SRC = Path("/Users/stevegao/Documents/Codex/stat_ai/borrowing_review/src")
DEST = REPO / "codebase" / "packages"
PATCHES = REPO / "scripts" / "vendor_patches"

# snapshot -> the local change applied on every copy (scripts/vendor_patches/<name>.patch) and its record
LOCAL_PATCHES: dict[str, str] = {
    "SelectiveIntegrative_Gaochenyin": (
        "2.0.1 (Steve, 2026-12-20): R/srEC_Surv.R, the 10 predict(<coxph>, type = 'risk') calls get reference = 'zero', "
        "the reference of basehaz(centered = FALSE); upstream mixes the two, so survival curves and the selection depended "
        "on where covariates are zero (x1 + 60: 232 -> 1 external controls kept). DESCRIPTION Version 2.0 -> 2.0.1. Nothing "
        "else changed: the '* len' factor in the augmentation is kept and engine_srec() gives the time in units of t* "
        "(codebase/methods/B10_srec/README.md)."),
}

# name in borrowing_review/src  ->  (scope, review rows that use it, one-line role)
# scope: kept = in the platform's candidate set; parked = belongs to a method dropped from version one (A12 MEM, B7, B11)
PACKAGES: dict[str, tuple[str, str, str]] = {
    "hdbayes":                 ("kept",   "A1;A2;A4;A5;A7;A10;A15", "Stan (CmdStan) GLM/PWE/AFT/cure: PP, NPP, NAPP, commensurate, rMAP, BHM, LEAP, ensemble"),
    "RBesT":                   ("kept",   "A5;A7;A8c",             "MAP / robust MAP via gMAP + mixtures; ESS; OCs; reference for mixture posteriors"),
    "psborrow2":               ("kept",   "A1;A4;B6",              "Genentech; fixed PP, hierarchical commensurate, full/no borrowing; CmdStan"),
    "NPP":                     ("kept",   "A2",                    "normalized power prior MCMC, analytic normalizing constants"),
    "BayesPPD":                ("kept",   "A1;A2",                 "fixed / random a0 power prior, design OCs (Rcpp)"),
    "BayesPPDSurv":            ("kept",   "A1;A2",                 "power prior for stratified PWE survival (Rcpp)"),
    "psrwe":                   ("kept",   "B1;B2;B3",              "PS-integrated power prior, composite likelihood, PS-stratified KM"),
    "SAMprior":                ("kept",   "A8c;B4",                "SAM prior (binary, continuous, exp survival) and PS-SAM"),
    "bayesDP":                 ("kept",   "A11",                   "Bayesian discount prior (binomial, normal, survival)"),
    "BayesCTDesign":           ("kept",   "A1",                    "design simulation with historical controls (fixed power prior)"),
    "historicalborrow":        ("kept",   "A5;A7",                 "JAGS hierarchical / mixture / pool / independent borrowing (continuous)"),
    "historicalborrowlong":    ("kept",   "A7",                    "longitudinal version of historicalborrow (Stan)"),
    "borrowr":                 ("kept",   "B8",                    "MEM + BART causal borrowing (continuous)"),
    "StudyPrior":              ("kept",   "A1;A3a;A5",             "Gravestock's empirical-Bayes power prior (binary, normal); reference implementation of A3a"),
    "EBrmap":                  ("kept",   "A6",                    "EB-rMAP package (binary, normal, TTE)"),
    "EB_rMAP_scripts":         ("kept",   "A6",                    "authors' simulation scripts for the EB-rMAP paper"),
    "psBayesborrow":           ("kept",   "A4;B6",                 "PS matching + commensurate prior (binary, continuous, TTE; Stan)"),
    "BayesFBHborrow":          ("kept",   "A4;B6",                 "AstraZeneca; commensurate-type borrowing on piecewise baseline hazards"),
    "beastt":                  ("kept",   "B1",                    "GSK; IPW power prior -> robust mixture (binary, normal, Weibull)"),
    "tipmap":                  ("kept",   "A5",                    "tipping-point analysis on the robust-MAP weight"),
    "bhmbasket":               ("kept",   "A7",                    "BHM / EXNEX for basket trials (binary)"),
    "OncoBayes2":              ("kept",   "A7",                    "Novartis; blrm_exnex (EXNEX)"),
    "exnexstan":               ("kept",   "A7",                    "EXNEX in Stan (binary, Poisson)"),
    "NAPrior":                 ("kept",   "A5;A8",                 "network MAP incl. an elastic mixing weight on log-HR summaries"),
    "powerprior":              ("kept",   "A1",                    "conjugate normal power prior (CRAN)"),
    "npowerPrioR":             ("kept",   "A2",                    "normalized power prior: normalizing-constant estimation (Grinsztajn-style)"),
    "propriety_power_priors":  ("kept",   "A2",                    "scripts behind the normalized-power-prior propriety / normalizing-constant paper"),
    "case-weighted-power-priors": ("kept", "B5",                   "authors' R + Stan simulation code for case-weighted power priors (survival)"),
    "SelectiveIntegrative_Gaochenyin": ("kept", "B10",            "srEC / srEC_Surv, the authors' repository (Gaochenyin, version 2.0; the Studio's snapshot is 2.0.1, one local change in srEC_Surv, SOURCE.md): continuous and survival; the code B10 runs (added 2026-11-15)"),
    "ElasticIntegrative":      ("kept",   "A14;B10",               "elastic integrative analysis (test-then-integrate); closest public code to test-then-pool"),
    "the-code-of-ECP":         ("kept",   "A8",                    "elastic commensurate prior repository: README only, scripts never pushed"),
    "psioda_hist_control":     ("kept",   "A1",                    "Psioda & Ibrahim design code: Bayesian design with historical controls"),
    "psioda_hist_cure_rate":   ("kept",   "A1",                    "Psioda & Ibrahim design code: cure-rate models with historical data"),
    "psioda_treatment_effect": ("kept",   "A1",                    "Psioda & Ibrahim design code: borrowing on the treatment effect"),
    "psioda_BMA_basket":       ("kept",   "A15",                   "Psioda BMA for basket trials (model averaging over borrowing)"),
    "PowerPriorEAP_Polak":     ("kept",   "B1",                    "propensity-score-weighted normalized power prior (03Estimation.R); secondary code for B1, not in its top three (classified 2026-10-19)"),
    "RE_MA_AD_Roever":         ("kept",   "A5",                    "robust MAP for trial-level event counts under competing constant hazards (Stan, MAP mixed with a vague prior at weight mw); cannot run as-is: Windows paths, data not in repo, needs Stan (classified 2026-10-19)"),
    # ---- parked (methods dropped from version one; kept so they can be found later) ----
    "basket":                  ("parked", "A12",                   "MEM for basket trials (CRAN)"),
    "MEM_Koopmeiners":         ("parked", "A12",                   "authors' MEM code (continuous)"),
    "MEM_platform_Kaizer":     ("parked", "A12",                   "MEM platform-design code"),
    "groupseqMEM":             ("parked", "A12",                   "group-sequential MEM"),
    "PW-MEM":                  ("parked", "B7",                    "PS-weighted MEM author scripts"),
    "rdborrow":                ("parked", "B11",                   "Genentech doubly-robust borrowing (longitudinal continuous)"),
    "InfluenceBorrowing":      ("parked", "B11",                   "influence-score subset selection + AIPW"),
}

# directories that never hold method code: VCS metadata, pkgdown sites, rendered vignettes (inst/doc, doc), figure
# dumps, slide decks, R project state
EXCLUDE_DIRS = {".git", ".github", "docs", "doc", ".Rproj.user", "renv", "__pycache__", ".ipynb_checkpoints",
                "figures", "figure", "plots", "Presentation", "presentation"}
# compiled objects, executables and raw SAS datasets are not code
EXCLUDE_SUFFIXES = {".DS_Store", ".o", ".so", ".dll", ".dylib", ".exe", ".sas7bdat", ".sas7bcat", ".Rhistory",
                    ".err", ".out", ".Rout", ".log"}   # job logs and console output are not code
BINARY_MAGIC = (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xca\xfe\xba\xbe", b"MZ")


def is_binary_executable(p: Path) -> bool:
    try:
        with p.open("rb") as f:
            head = f.read(4)
    except OSError:
        return False
    return any(head.startswith(m) for m in BINARY_MAGIC)
# top-level directories of one repository that are not code (job logs, simulation output, bundled third-party packages)
PER_PACKAGE_EXCLUDE: dict[str, set[str]] = {
    "case-weighted-power-priors": {"logs", "output", "rpkgs", "slurm"},
}


def sh(cmd: list[str], cwd: Path) -> str:
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False).stdout.strip()


def find_description(root: Path) -> Path | None:
    """The repository's own package DESCRIPTION: at the root, or in a subfolder named like the repository (StudyPrior/StudyPrior).
    DESCRIPTION files of bundled third-party packages (e.g. an rpkgs/ directory) do not count."""
    cands = [root / "DESCRIPTION", root / root.name / "DESCRIPTION"]
    for c in cands:
        if c.is_file():
            return c
    return None


def parse_description(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    key = None
    for line in path.read_text(errors="replace").splitlines():
        m = re.match(r"^([A-Za-z][A-Za-z0-9/@._-]*):\s*(.*)$", line)
        if m:
            key = m.group(1)
            out[key] = m.group(2).strip()
        elif key and line.startswith((" ", "\t")):
            out[key] += " " + line.strip()
    return out


def renv_lock_versions() -> dict[str, str]:
    lock = REPO / "engines" / "renv.lock"
    if not lock.is_file():
        return {}
    data = json.loads(lock.read_text())
    return {k: v.get("Version", "") for k, v in data.get("Packages", {}).items()}


def snapshot(name: str, src_root: Path, max_size: int, force: bool) -> dict[str, str]:
    scope, rows, role = PACKAGES[name]
    src = src_root / name
    dest = DEST / name
    if not src.is_dir():
        return {"name": name, "scope": scope, "status": "MISSING clone", "rows": rows, "role": role}
    if dest.exists():
        if not force:
            # keep the existing snapshot; still report it
            meta = json.loads((dest / "SOURCE.json").read_text()) if (dest / "SOURCE.json").is_file() else {}
            meta.update({"status": "exists (kept)"})
            return meta

    excluded: list[tuple[str, int]] = []
    n_files = 0
    total = 0

    per_pkg = PER_PACKAGE_EXCLUDE.get(name, set())

    def ignore(dirpath: str, names: list[str]) -> set[str]:
        nonlocal n_files, total
        skip: set[str] = set()
        for n in names:
            p = Path(dirpath) / n
            rel = str(p.relative_to(src))
            if n in EXCLUDE_DIRS and p.is_dir():
                skip.add(n)
                continue
            if p.is_dir() and Path(dirpath) == src and n in per_pkg:
                skip.add(n)
                excluded.append((rel + "/ (directory, not code)", sum(f.stat().st_size for f in p.rglob("*") if f.is_file())))
                continue
            if any(n.endswith(s) for s in EXCLUDE_SUFFIXES):
                skip.add(n)
                continue
            if p.is_file():
                size = p.stat().st_size
                if is_binary_executable(p):
                    skip.add(n)
                    excluded.append((rel + " (compiled binary)", size))
                    continue
                if size > max_size:
                    skip.add(n)
                    excluded.append((rel, size))
                else:
                    n_files += 1
                    total += size
        return skip

    # copy to a staging folder, patch there, and only then replace the old snapshot
    stage = DEST / f".{name}.staging"
    if stage.exists():
        shutil.rmtree(stage)
    shutil.copytree(src, stage, ignore=ignore, symlinks=False)
    patch_note = LOCAL_PATCHES.get(name)
    if patch_note:
        pf = PATCHES / f"{name}.patch"
        r = subprocess.run(["patch", "-p1", "--forward", "--batch", "-d", str(stage), "-i", str(pf)], capture_output=True, text=True)
        if r.returncode != 0 or list(stage.rglob("*.rej")):
            shutil.rmtree(stage)
            raise SystemExit(f"{name}: the local patch {pf.relative_to(REPO)} does not apply to the upstream copy; the old "
                             f"snapshot is kept. Update the patch first.\n{r.stdout}{r.stderr}")
        for f in list(stage.rglob("*.orig")):
            f.unlink()
    if dest.exists():
        shutil.rmtree(dest)
    stage.rename(dest)

    url = sh(["git", "remote", "get-url", "origin"], src)
    commit = sh(["git", "rev-parse", "HEAD"], src)
    cdate = sh(["git", "log", "-1", "--format=%cs"], src)
    desc_path = find_description(src)
    desc = parse_description(desc_path) if desc_path else {}
    pkg = desc.get("Package", "")
    ver_up = desc.get("Version", "")
    patched = find_description(dest) if patch_note else None
    ver = parse_description(patched).get("Version", ver_up) if patched else ver_up
    lic = desc.get("License", "")
    kind = "R package" if desc_path else "scripts / repository"
    today = dt.date.today().isoformat()

    lines = [
        f"# {name} — vendored snapshot",
        "",
        f"- Upstream: {url}",
        f"- Commit: `{commit}` ({cdate})",
        f"- Kind: {kind}" + (f"; package `{pkg}` version {ver_up}" if pkg else ""),
        f"- License (DESCRIPTION): {lic or 'see LICENSE file in the tree, if any'}",
        f"- Snapshot taken: {today} by scripts/vendor_packages.py from borrowing_review/src/{name}",
        f"- Scope: {scope}; used by review rows: {rows}",
        f"- Role: {role}",
        f"- Files copied: {n_files} ({total/1e6:.1f} MB). Excluded: `.git`, `.github`, pkgdown / rendered-doc / figure / presentation directories, compiled objects and executables, SAS datasets, and files above {max_size/1e6:.1f} MB.",
        "",
        "Do not edit files inside this folder: it is a snapshot. Fixes go into engines/ or codebase/methods/<row>/ with a note here.",
    ]
    if patch_note:
        lines += ["", f"**Local change, version {patch_note}**", "", "Applied by scripts/vendor_packages.py from "
                  f"`scripts/vendor_patches/{name}.patch` on every snapshot; each changed line of R code is marked `# Studio {ver}`."]
    if excluded:
        lines += ["", "## Excluded files (above the size limit)", ""]
        lines += [f"- `{rel}` ({size/1e6:.1f} MB)" for rel, size in sorted(excluded)]
    (dest / "SOURCE.md").write_text("\n".join(lines) + "\n")
    meta = {
        "name": name, "scope": scope, "rows": rows, "role": role, "upstream": url, "commit": commit,
        "commit_date": cdate, "kind": kind, "package": pkg, "version": ver, "license": lic,
        "snapshot_date": today, "n_files": str(n_files), "mb": f"{total/1e6:.1f}",
        "excluded": str(len(excluded)), "status": "snapshot",
    }
    if patch_note:
        meta["local_changes"] = patch_note
    (dest / "SOURCE.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", type=Path, default=DEFAULT_SRC)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--max-size", type=int, default=1_500_000, help="bytes; larger files are listed in SOURCE.md and not copied")
    a = ap.parse_args()
    DEST.mkdir(parents=True, exist_ok=True)
    names = a.only or list(PACKAGES)
    lock = renv_lock_versions()
    rows = []
    for n in names:
        if n not in PACKAGES:
            print(f"unknown package {n}", file=sys.stderr)
            return 2
        m = snapshot(n, a.src, a.max_size, a.force)
        m["renv_lock_version"] = lock.get(m.get("package") or n, "")
        rows.append(m)
        print(f"{m['status']:16s} {n:28s} {m.get('package','')} {m.get('version','')}  rows={m['rows']}  {m.get('mb','')}MB")
    cols = ["name", "scope", "rows", "package", "version", "renv_lock_version", "kind", "upstream", "commit", "commit_date",
            "snapshot_date", "n_files", "mb", "excluded", "license", "role", "status"]
    with (DEST / "INDEX.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for m in rows:
            w.writerow({c: m.get(c, "") for c in cols})
    print(f"\nINDEX written: {DEST / 'INDEX.csv'} ({len(rows)} entries)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
