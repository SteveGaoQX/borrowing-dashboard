"""Write the short status table STATUS.md: one row per method, its validation status per endpoint, its entry in the
platform register, and who is working on it.

Sources are the ones scripts/build_checklist.py reads (codebase/methods/*/status.json, codebase/parked/README.md) plus the
method register src/dynborrow/register/methods.yaml. The workflow .github/workflows/status.yml runs this script and
build_checklist.py on every push to main and publishes STATUS.md, CHECKLIST.csv and CHECKLIST.xlsx on the `status`
branch (main is protected, so the workflow does not commit to main).

Opening a pull request is how a row is claimed (CONTRIBUTING.md): the "谁在做" column lists the open pull requests that
change files in the row's codebase/methods/<row>_<name>/ folder (from `--prs`, the JSON of
scripts/open_prs.py, every changed file), followed by any `claims` still in status.json.

    python3 scripts/build_status_md.py [--out STATUS.md] [--sha <commit of main>] [--prs open_prs.json]

A pull request that adds a method folder not yet on main is listed under "其他开着的 PR" with that folder.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_checklist as bc  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
REGISTER = REPO / "src" / "dynborrow" / "register" / "methods.yaml"
GITHUB = "https://github.com/SteveGaoQX/borrowing-dashboard"
LABEL = re.compile(r"^(validated \([^)]*\)|partially validated|used, (?:unchecked|flagged)|defect found|not run|no code|"
                   r"not validated|validated)")
ENDPOINT_ZH = {"binary": "二分类", "continuous": "连续", "survival": "生存"}
LEGEND = ("validated (check)：和闭式解、第二个独立实现、作者代码或论文表格核对过；validated (package)：官方包在我们完成的研究里"
          "用过；used, unchecked：用过但没核对；used, flagged：用过且发现要注意的问题；partially validated：只核对了一部分；"
          "defect found：发现缺陷；not run：有代码但没跑过；no code：没有实现；—：这个终点不在这个方法的范围内。")


def label(text: str) -> str:
    """the status words at the start of a validation_by_endpoint cell, without the evidence that follows"""
    t = str(text).strip()
    m = LABEL.match(t)
    return m.group(1) if m else t.split(":")[0].strip()[:40]


def cell(text: str) -> str:
    return str(text).replace("|", "\\|").replace("\n", "<br>")


def register() -> dict:
    data = yaml.safe_load(REGISTER.read_text(encoding="utf-8")) or {}
    return {m["method_id"]: m for m in data.get("methods") or [] if isinstance(m, dict) and m.get("method_id")}


def register_by_row(reg: dict) -> dict:
    """checklist row -> the register entries that name it in review_row (a row can have several formulations)"""
    by = {}
    for mid, m in reg.items():
        if m.get("review_row"):
            by.setdefault(str(m["review_row"]), []).append(mid)
    return by


def claims(v) -> str:
    out = []
    for c in v or []:
        if not isinstance(c, dict):
            out.append(str(c)); continue
        eps = "、".join(ENDPOINT_ZH.get(e, e) for e in c.get("endpoints") or []) or "整行"
        bits = [b for b in (eps, c.get("state", "")) if b]
        out.append(f"{c.get('who', '?')}（{'，'.join(bits)}）")
    return "<br>".join(out)


def pr_link(pr: dict) -> str:
    who = (pr.get("author") or {}).get("login", "?")
    draft = "（草稿）" if pr.get("isDraft") else ""
    return f"{who} [#{pr.get('number')}]({pr.get('url', '')}){draft}"


def method_rows(reg: dict) -> list[dict]:
    rows = []
    by_row = register_by_row(reg)
    for folder in sorted(p for p in bc.METHODS.iterdir() if p.is_dir()):
        sj = folder / "status.json"
        if not sj.is_file():
            continue
        try:
            s = json.loads(sj.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            rows.append({"row_id": folder.name.split("_")[0], "name": folder.name, "overall": "status.json 格式错误",
                         "folder": folder.name})
            continue
        vb = s.get("validation_by_endpoint") or {}
        scope = s.get("endpoints_in_scope") or []
        r = {"row_id": s.get("row_id", folder.name.split("_")[0]), "name": s.get("name", ""), "folder": folder.name,
             "overall": s.get("simulation_validation_status", ""), "claims": claims(s.get("claims"))}
        for e in bc.ENDPOINTS:
            r[e] = label(vb[e]) if isinstance(vb, dict) and e in vb else ("" if e in scope else "—")
            if e not in scope and r[e] in ("no code", ""):
                r[e] = "—"
        mids = list(dict.fromkeys(m for m in [s.get("method_id") or ""] + by_row.get(str(r["row_id"]), []) if m))
        r["platform"] = "<br>".join(
            f"{m} {reg[m].get('version', '')}：{reg[m].get('status', '')}".replace(" ：", "：") if m in reg else m for m in mids
        ) or "未登记"
        rows.append(r)
    rows.sort(key=lambda r: bc._row_key(r["row_id"]))
    return rows


def render(sha: str | None, prs: list[dict] | None = None) -> str:
    reg = register()
    rows = method_rows(reg)
    by_folder, other_prs = bc.prs_by_folder(prs)
    known = {r["folder"] for r in rows}
    new_folders = {}
    for d, plist in by_folder.items():
        if d not in known:
            for pr in plist:
                new_folders.setdefault(pr["number"], (pr, []))[1].append(d)
    for r in rows:
        r["claims"] = "<br>".join([pr_link(pr) for pr in by_folder.get(r["folder"], [])] + ([r["claims"]] if r.get("claims") else []))
    parked = bc.parked_rows()
    when = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    src = f"main 的提交 [`{sha[:7]}`]({GITHUB}/commit/{sha})" if sha else "当前工作目录"
    out = [
        "# 方法状态总表",
        "",
        f"自动生成：{src}，{when}。每个方法一行；“谁在做”是改了这一行文件夹的、还开着的 PR（开 PR 就是认领，见 CONTRIBUTING.md）。详细的清单（论文、选用代码、缺口和待办）在同一分支的 `CHECKLIST.csv` 和 `CHECKLIST.xlsx`。"
        "内容来自 main 上每个方法文件夹里的 `status.json` 和平台登记表 `src/dynborrow/register/methods.yaml`，要改请改这两处，不要改这张表。",
        "",
        "| 编号 | 方法 | 整体 | 二分类 | 连续 | 生存 | 平台登记 | 谁在做 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        rid = f"[{r['row_id']}]({GITHUB}/tree/main/codebase/methods/{r['folder']})"
        out.append("| " + " | ".join(cell(x) for x in (rid, r["name"], r.get("overall", ""), r.get("binary", ""),
                                                        r.get("continuous", ""), r.get("survival", ""),
                                                        r.get("platform", ""), r.get("claims", ""))) + " |")
    out += ["", LEGEND, ""]
    if other_prs or new_folders:
        out += ["## 其他开着的 PR（没有改已有的方法文件夹）", ""]
        out += [f"- {pr_link(pr)}：{cell(pr.get('title', ''))}（新文件夹 {'、'.join(sorted(ds))}）" for pr, ds in new_folders.values()]
        out += [f"- {pr_link(pr)}：{cell(pr.get('title', ''))}" for pr in other_prs if pr["number"] not in new_folders]
        out.append("")
    if parked:
        out += ["## 暂缓的方法", "", "| 编号 | 方法 |", "|---|---|"]
        out += [f"| {cell(p.get('row_id', ''))} | {cell(p.get('name', ''))} |" for p in parked]
        out.append("")
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=REPO / "STATUS.md")
    ap.add_argument("--sha", default=None, help="commit of main the table is built from (shown and linked)")
    ap.add_argument("--prs", type=Path, default=None, help="JSON of scripts/open_prs.py (open pull requests with every changed file)")
    args = ap.parse_args()
    prs = json.loads(args.prs.read_text(encoding="utf-8")) if args.prs else None
    args.out.write_text(render(args.sha, prs), encoding="utf-8")
    print(f"{args.out} written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
