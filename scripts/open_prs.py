"""Write the open pull requests of a GitHub repository as JSON, with every changed file (paginated, so a pull request
that changes more than 100 files is complete), for scripts/build_checklist.py --prs and scripts/build_status_md.py --prs.
Opening a pull request is how a checklist row is claimed (CONTRIBUTING.md). Needs the GitHub CLI (`gh`) and a token.

    python3 scripts/open_prs.py --repo OWNER/NAME --out open_prs.json
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path


def gh(*args: str) -> str:
    return subprocess.run(["gh", *args], check=True, capture_output=True, text=True).stdout


def paths_from_tsv(text: str) -> list[str]:
    """lines "filename<TAB>previous_filename" -> every path the pull request touches (a renamed file counts for its old
    place too, so a file moved out of a method folder still claims that row)"""
    out = []
    for line in text.splitlines():
        for p in line.split("\t"):
            if p.strip() and p.strip() not in out:
                out.append(p.strip())
    return out


def open_prs(repo: str) -> list[dict]:
    prs = json.loads(gh("pr", "list", "--repo", repo, "--state", "open", "--limit", "500",
                        "--json", "number,title,author,url,isDraft"))
    for pr in prs:
        tsv = gh("api", "--paginate", f"repos/{repo}/pulls/{pr['number']}/files",
                 "--jq", '.[] | [.filename, (.previous_filename // "")] | @tsv')
        pr["files"] = [{"path": p} for p in paths_from_tsv(tsv)]
    return sorted(prs, key=lambda p: p["number"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    prs = open_prs(args.repo)
    args.out.write_text(json.dumps(prs, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"{args.out}: {len(prs)} open pull requests, {sum(len(p['files']) for p in prs)} changed files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
