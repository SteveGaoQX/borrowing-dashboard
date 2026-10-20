"""Download the exact-version CRAN source tarballs of the engine packages into codebase/packages/cran_tarballs/.

Versions come from engines/renv.lock (the platform's pinned versions); packages that the Mac lockfile does not hold
(hdbayes, psborrow2: need CmdStan, not installed on this Mac) use the version in PINNED below. CRAN keeps every released version under
src/contrib/Archive/<pkg>/, so this works after an upstream package is updated or removed from the main index.
A MANIFEST.csv with SHA-256 sums is written next to the tarballs; `--check` verifies the existing files against it.

    python3 scripts/vendor_cran_tarballs.py
    python3 scripts/vendor_cran_tarballs.py --check
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LOCK = REPO / "engines" / "renv.lock"
DEST = REPO / "codebase" / "packages" / "cran_tarballs"
CRAN = "https://cloud.r-project.org/src/contrib"

# engine packages (method implementations the platform calls); infrastructure (rstan, jsonlite, testthat) is not vendored
ENGINE_PACKAGES = ["RBesT", "BayesPPD", "NPP", "SAMprior", "psrwe", "bayesDP", "hdbayes", "psborrow2", "BayesPPDSurv", "psBayesborrow"]
PINNED = {"hdbayes": "0.2.0", "psborrow2": "0.0.5.1", "BayesPPDSurv": "1.0.5", "psBayesborrow": "1.1.0"}


def lock_versions() -> dict[str, str]:
    if not LOCK.is_file():
        return {}
    return {k: v.get("Version", "") for k, v in json.loads(LOCK.read_text()).get("Packages", {}).items()}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(pkg: str, ver: str) -> tuple[Path | None, str]:
    name = f"{pkg}_{ver}.tar.gz"
    out = DEST / name
    if out.is_file():
        return out, "exists"
    for url in (f"{CRAN}/{name}", f"{CRAN}/Archive/{pkg}/{name}"):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                data = r.read()
            out.write_bytes(data)
            return out, url
        except urllib.error.HTTPError as e:
            if e.code != 404:
                return None, f"HTTP {e.code} at {url}"
        except Exception as e:  # network
            return None, f"{type(e).__name__}: {e}"
    return None, "not found on CRAN (current or Archive)"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="verify existing tarballs against MANIFEST.csv")
    a = ap.parse_args()
    DEST.mkdir(parents=True, exist_ok=True)
    manifest = DEST / "MANIFEST.csv"
    if a.check:
        rows = list(csv.DictReader(manifest.open())) if manifest.is_file() else []
        bad = 0
        for r in rows:
            p = DEST / r["file"]
            ok = p.is_file() and sha256(p) == r["sha256"]
            bad += not ok
            print(f"{'ok ' if ok else 'BAD'} {r['file']}")
        print(f"{len(rows) - bad}/{len(rows)} tarballs verified")
        return 1 if bad else 0
    versions = {**{p: lock_versions().get(p, "") for p in ENGINE_PACKAGES}, **{p: v for p, v in PINNED.items() if not lock_versions().get(p)}}
    rows = []
    for pkg in ENGINE_PACKAGES:
        ver = versions.get(pkg) or PINNED.get(pkg, "")
        if not ver:
            print(f"skip {pkg}: no version in renv.lock or PINNED"); continue
        path, src = fetch(pkg, ver)
        if path is None:
            print(f"FAILED {pkg} {ver}: {src}"); rows.append({"package": pkg, "version": ver, "file": "", "sha256": "", "source": src, "bytes": ""}); continue
        rows.append({"package": pkg, "version": ver, "file": path.name, "sha256": sha256(path), "source": src, "bytes": path.stat().st_size})
        print(f"{pkg:14s} {ver:8s} {path.stat().st_size/1e6:5.1f} MB  <- {src}")
    with manifest.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["package", "version", "file", "sha256", "source", "bytes"])
        w.writeheader(); w.writerows(rows)
    print(f"manifest: {manifest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
