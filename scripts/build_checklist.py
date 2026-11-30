"""Assemble codebase/CHECKLIST.csv (and .xlsx when openpyxl is available) from codebase/methods/*/status.json.

One row per method folder: the method and its key papers (codebase/PAPERS.json), Yao Zhao's four status columns
(codebase links, local status, confirm status, simulation validation status), validation per endpoint, where the method
the details (chosen code, evidence, gaps and to-dos per endpoint), and last where the method already runs in Steve's own projects.
Parked rows are appended from codebase/parked/README.md with scope = parked (Chinese notes from parked/notes_zh.json).

Since 2026-10-20 (Steve) the explanatory cells are plain-language Chinese, gaps and to-dos have one column per endpoint
(binary / continuous / survival) plus one to-do column for work that belongs to no endpoint, and the sheet headers carry
a Chinese label above the column id. The count endpoint is out of version one and is not shown. Since 2026-11-10 the
fourth column, claims (谁在做), says who is working on what in the row, so that two people do not take the same work
(CONTRIBUTING.md); contributors edit status.json only, and the checklist is rebuilt on Steve's side after a merge.

The xlsx has three sheets: Checklist, Legend, Tasks; `--sheet DIR` also writes the HTML / TSV files that are pasted
into the shared Google Sheet "Borrowing method comparison" (codebase/README.md, "Shared copy"). Re-run after any
status.json change:

    uv run --with openpyxl python3 scripts/build_checklist.py [--sheet DIR]
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
METHODS = REPO / "codebase" / "methods"
PARKED = REPO / "codebase" / "parked" / "README.md"
PARKED_ZH = REPO / "codebase" / "parked" / "notes_zh.json"
PAPERS = REPO / "codebase" / "PAPERS.json"
OUT_CSV = REPO / "codebase" / "CHECKLIST.csv"
OUT_XLSX = REPO / "codebase" / "CHECKLIST.xlsx"
ENDPOINTS = ("binary", "continuous", "survival")

# reading order: what the method is -> who is working on it -> its paper -> Yao Zhao's four columns -> details ->
# Steve's own projects (last)
COLS = ["row_id", "scope", "name", "claims", "key_paper", "key_paper_citation", "key_paper_link", "other_papers",
        "code_availability", "codebase_links",
        "local_status", "confirm_status", "simulation_validation_status",
        "validation_by_endpoint", "validation_summary_en",
        "endpoints_in_scope", "method_id", "chosen", "chosen_reason", "local_path", "folder",
        "confirm_where", "confirm_date", "confirm_summary", "validation_evidence",
        "metadata_status", "hyperparams_status",
        "gap_binary", "gap_continuous", "gap_survival",
        "todo_binary", "todo_continuous", "todo_survival", "todo_general",
        "notes", "updated", "updated_by",
        "own_project_use"]  # last column since 2026-10-20 (Steve): supporting detail, its key points are in validation_evidence

LABEL_ZH = {
    "row_id": "编号", "scope": "范围", "name": "方法", "claims": "谁在做（认领）", "key_paper": "关键论文", "key_paper_citation": "论文出处",
    "key_paper_link": "论文链接", "other_papers": "其他论文", "code_availability": "现有代码类型",
    "codebase_links": "代码库链接（最多三个）", "local_status": "本地保存", "confirm_status": "确认运行",
    "simulation_validation_status": "模拟验证", "validation_by_endpoint": "各终点验证",
    "validation_summary_en": "各终点核对摘要（英文）",
    "own_project_use": "我们自己项目里的使用", "endpoints_in_scope": "适用终点", "method_id": "平台方法编号",
    "chosen": "选定实现", "chosen_reason": "为什么选它", "local_path": "代码位置", "folder": "方法文件夹",
    "confirm_where": "确认机器", "confirm_date": "确认日期", "confirm_summary": "确认时跑了什么",
    "validation_evidence": "验证依据", "metadata_status": "元数据文档", "hyperparams_status": "超参数说明",
    "gap_binary": "缺口：binary", "gap_continuous": "缺口：continuous", "gap_survival": "缺口：survival",
    "todo_binary": "待办：binary", "todo_continuous": "待办：continuous", "todo_survival": "待办：survival",
    "todo_general": "待办：不分终点", "notes": "备注", "updated": "更新日期", "updated_by": "更新来源",
}

LEGEND = [
    ("row_id", "方法在已核对的综述表（stat_ai/borrowing_review/borrowing_methods_table.md）里的行号。A 开头是只借用结局的先验方法，B 开头是用到协变量或外部对照的方法。"),
    ("scope", "kept 表示放进平台第一版。parked 表示暂时不做，原因和什么时候重新考虑写在 codebase/parked/README.md，这张表的备注列里也有中文说明。"),
    ("name", "方法名称。"),
    ("claims", "谁在做这一行的哪件事，用来避免两个人重复做同一件事。每条写成“名字（GitHub 账号）｜终点｜做什么｜状态｜登记日期｜在哪里｜备注”，"
               "“在哪里”是分支、提交或 PR，它和备注可以没有；终点写“整行”表示不分终点。状态只有三种：进行中；待复核，表示代码已经推到 GitHub、等 Steve 这边复核；"
               "暂停。空着表示现在没人在做，可以认领。认领的办法写在仓库根目录的 CONTRIBUTING.md：开一个改这一行文件夹的 PR（可以是草稿）"
               "就是认领；status 分支上的清单和状态总表把开着的 PR 写在这一列最前面，每条是“GitHub 账号｜PR #号｜PR 标题”。"
               "以前在 status.json 里加的 claims 照样显示，做完合并以后删掉。"),
    ("key_paper", "定义这个方法的论文标题，点击可以跳到 DOI。"),
    ("key_paper_citation", "关键论文的第一作者、年份、期刊和卷期页。"),
    ("key_paper_link", "关键论文的 DOI 或 arXiv 链接。"),
    ("other_papers", "同一个方法的其他相关论文，比如扩展到别的终点的论文、软件论文。"),
    ("code_availability", "这个方法目前能找到哪几种代码：CRAN 包、GitHub 包、作者脚本、期刊附件代码、我们自己写的实现，以及在 Steve 自己项目里实际跑过的代码（“我们项目里的代码”，包括调用官方包的代码）。"),
    ("codebase_links", "Yao Zhao 定的第 1 列。最多列三个代码库，官方的、用得最多的排在前面，格式是“名称（类型，版本）：链接”。"),
    ("local_status", "Yao Zhao 定的第 2 列。saved 表示代码已经存进我们的仓库：可能在 codebase/packages 的快照里，在 engines/ 里，或者在 codebase/methods/<行号>/code 里并附有来源说明。not saved 表示还没存。"),
    ("confirm_status", "Yao Zhao 定的第 3 列，回答“这份代码我们自己跑通过吗”，不回答结果对不对。codebase confirmed 表示我们在某台写明的机器上用一个小例子跑通了选定的代码，机器写在“确认机器”一列。needs CmdStan 表示这份代码需要 CmdStan 或者需要编译，Steve 的 Mac 上没有，所以还没跑过；它可以在 Rockfish 或任何装了 CmdStan 的电脑上确认。not checked 表示还没有可跑的代码，或者还没跑。"),
    ("simulation_validation_status", "Yao Zhao 定的第 4 列，回答“结果对不对”。validated 表示每个有代码的终点都有成文的核对，满足下面三条之一：(a) 平台的测试集拿它和闭式解、第二个独立实现或论文里的例子对上了；(b) 官方包（方法作者的，或公认的参考实现）以标准方式在我们已完成的研究里用过，比如 WOW、T-RECS、multi_type；(c) 我们自己写的实现和独立实现、作者代码、闭式解或论文表格对上了，而且数字记在仓库里。partially validated 表示只有部分终点满足。not validated 表示都不满足。两个实现互相一致但没有参照，或者只是跑过没核对，都不算验证。某个终点哪里都没有代码，算缺口，不算验证失败。"),
    ("validation_by_endpoint", "上一列按终点拆开写。validated (check) 表示按 (a) 或 (c) 核对过；validated (package) 表示按 (b) 官方包在我们的研究里用过；used, unchecked 表示我们用过但没核对；used, flagged 表示用过而且发现了需要注意的问题；defect found 表示发现了缺陷；not run 表示有代码但我们没跑过；no code 表示哪里都没有实现。每一格的具体依据写在“验证依据”一列。"),
    ("validation_summary_en", "上一列每个终点的一句英文短摘要：和什么对过、结果怎样，30 个词以内。Borrowing Studio 的方法列表在核对状态旁边显示这句话。"
                              "谁改了某个终点的“各终点验证”，同一个提交里也改这个终点的摘要（CONTRIBUTING.md）。空着表示还没写。"),
    ("endpoints_in_scope", "这个方法在我们平台上要覆盖哪些终点。标准是这个方法在这个终点上有定义：论文里有，或者有人写过代码。它不管我们现在有没有代码；有定义但还没代码的终点，会在对应的“缺口”列里写出来。count 终点按 2026-10-19 的决定不放进第一版，所以表里不显示。"),
    ("method_id", "方法在平台登记表 src/dynborrow/register/methods.yaml 里的编号。登记表决定 dashboard 能运行哪些方法，只有状态为 ready 的方法能运行。空着表示还没登记。"),
    ("chosen", "第一轮之后保留的那一个实现。第二轮会再核对这个选择。"),
    ("chosen_reason", "为什么选这个实现。"),
    ("local_path", "选定的代码在仓库里的位置。"),
    ("folder", "这个方法的文件夹，里面有 README（候选代码和怎么运行）、status.json（这张表的数据来源）、smoke_test.R（冒烟测试）、METADATA.md、HYPERPARAMS.md 和 runs/。"),
    ("confirm_where / confirm_date / confirm_summary", "最近一次冒烟测试在哪台机器、哪天跑的，跑了什么例子，结果是什么。mac 指 Steve 的 MacBook。"),
    ("validation_evidence", "“模拟验证”那一列的结论凭什么，附关键数字和文件位置。"),
    ("metadata_status / hyperparams_status", "Yao Zhao 的第 2、3 项任务，分别是方法元数据文档（METADATA.md）和超参数说明（HYPERPARAMS.md）。draft 表示第一轮 agent 写的草稿，还没人审过；reviewed 表示审过；missing 表示没有。"),
    ("gap_binary / gap_continuous / gap_survival", "这个方法在这个终点上还缺什么、为什么缺。“不适用”表示方法在这个终点上没有定义；“无缺口”表示这个终点已经有经过确认的实现。"),
    ("todo_binary / todo_continuous / todo_survival", "这个终点接下来要做的事，按优先级排，最重要的在前面。每条写清楚做什么、在哪里或用什么做、做到什么程度算完成。"),
    ("todo_general", "不属于某一个终点的事，比如重新存一份包的快照、在登记表里加条目、整理 runs/ 文件夹。"),
    ("notes", "其他需要知道的事。"),
    ("updated / updated_by", "这一行最后一次修改的日期和来源。以后谁改了这一行，请写“名字 + 做了什么”。"),
    ("own_project_use", "放在最后一列。这个方法在 Steve 自己的研究代码里有没有用过、用的什么代码、规模多大、算不算验证。项目对应关系：WAIC_gated 是 WOW 论文，RWD_survival 是 T-RECS 论文，multi_type_data 是多类型生存数据借用，RWD_lang 是和 Lang Lang 合作的连续终点研究，RWD_two_steps 是 2024 年的生存一类错误研究。代码副本和证据在 codebase/own_projects/。"),
]

TASKS = [
    (1, "整理每个方法的代码：官方代码库，或者经过验证的本地实现，记下来源和版本", "codebase/packages/<包名>/ + codebase/methods/<行号>/README.md + smoke_test.R", "codebase_links, local_status, confirm_status"),
    (2, "写方法元数据文档", "codebase/methods/<行号>/METADATA.md", "metadata_status"),
    (3, "写超参数说明", "codebase/methods/<行号>/HYPERPARAMS.md", "hyperparams_status"),
    (4, "每个方法 3 到 5 个经过验证、可以复现的运行", "codebase/methods/<行号>/runs/", "simulation_validation_status"),
    (5, "把每个方法做成 MCP 工具和 skill，并测试 agent 能不能正确调用", "src/dynborrow/agent/，engines/ 里的适配代码", "-"),
    (6, "动态借用的 agent 流程", "src/dynborrow/agent/orchestrator.py", "-"),
]

# column widths in characters (xlsx); in the Google Sheet the columns are set by hand (260 px, short columns 60-140 px)
WIDTHS = {"row_id": 7, "scope": 8, "name": 30, "claims": 40, "key_paper": 44, "key_paper_citation": 30, "key_paper_link": 22, "other_papers": 40,
          "code_availability": 24, "codebase_links": 60, "local_status": 12, "confirm_status": 16, "simulation_validation_status": 18,
          "validation_by_endpoint": 30, "validation_summary_en": 60, "own_project_use": 50, "method_id": 16, "chosen": 34, "chosen_reason": 50, "local_path": 34,
          "folder": 30, "confirm_summary": 50, "validation_evidence": 60, "gap_binary": 45, "gap_continuous": 45, "gap_survival": 45,
          "todo_binary": 55, "todo_continuous": 55, "todo_survival": 55, "todo_general": 55, "notes": 45}

KIND_LABEL = [("cran", "CRAN 包"), ("github", "GitHub 包"), ("authors", "作者脚本"), ("supplement", "期刊附件代码"), ("in-house", "我们自己写的")]
STATUS_COLS = ("local_status", "confirm_status", "simulation_validation_status", "metadata_status", "hyperparams_status")
FILL = {"codebase confirmed": "C6EFCE", "saved": "C6EFCE", "validated": "C6EFCE", "partially validated": "FFEB9C",
        "needs CmdStan": "FFEB9C", "not checked": "FFC7CE", "not saved": "FFC7CE", "not validated": "FFC7CE",
        "draft": "FFEB9C", "reviewed": "C6EFCE", "missing": "FFC7CE"}


def _links(items: list[dict] | None) -> str:
    out = []
    for l in items or []:
        if not isinstance(l, dict):
            out.append(str(l)); continue
        kind = l.get("kind", ""); ver = l.get("version", "")
        tag = ", ".join(x for x in (kind, ver) if x)
        out.append(f"{l.get('name', '?')}" + (f" ({tag})" if tag else "") + (f": {l.get('url')}" if l.get("url") else ""))
    return "\n".join(out)


def _availability(items: list[dict] | None, own: list | None = None) -> str:
    kinds = [str(l.get("kind", "")).lower() for l in items or [] if isinstance(l, dict)]
    labels = [lab for key, lab in KIND_LABEL if any(key in k for k in kinds)]
    # code that ran in Steve's own projects (package calls or own implementations); entries whose verdict is
    # "not run" (e.g. commented-out calls) do not count
    if own and any(isinstance(u, dict) and u.get("verdict") != "not run" for u in own):
        labels.append("我们项目里的代码")
    return " + ".join(labels) if labels else "没有找到代码"


def _by_endpoint(v) -> str:
    """{"binary": "validated: ...", ...} -> "binary: validated\ncontinuous: ...\nsurvival: ..." (status words only, in
    endpoint order)"""
    if not v:
        return ""
    if isinstance(v, dict):
        return "\n".join(f"{k}: {str(v[k]).split(':')[0].strip()}" for k in ENDPOINTS if k in v)
    return str(v)


def _summary_en(v) -> str:
    """{"binary": "Matches ...", ...} -> "binary: Matches ...\ncontinuous: ..." (the whole sentence, in endpoint order)"""
    if not v:
        return ""
    if isinstance(v, dict):
        return "\n".join(f"{k}: {' '.join(str(v[k]).split())}" for k in ENDPOINTS if k in v and str(v[k]).strip())
    return " ".join(str(v).split())


def _own_use(v) -> str:
    """fallback when status.json has no own_project_summary: "project (endpoints; scale; verdict)" per entry"""
    if not v:
        return ""
    out = []
    for u in v if isinstance(v, list) else [v]:
        if not isinstance(u, dict):
            out.append(str(u)); continue
        bits = [", ".join(u.get("endpoints") or []), u.get("scale", ""), u.get("verdict", "")]
        out.append(f"{u.get('project', '?')} ({'; '.join(b for b in bits if b)})")
    return "\n".join(out)


CLAIM_STATES = ("进行中", "待复核", "暂停")


def _claims(v) -> str:
    """[{"who", "github", "endpoints", "task", "state", "recorded", "where", "note"}, ...] -> one line per claim (CONTRIBUTING.md)"""
    out = []
    for c in v or []:
        if not isinstance(c, dict):
            out.append(str(c)); continue
        who = str(c.get("who", "?")) + (f"（{c['github']}）" if c.get("github") else "")
        bits = [who, "、".join(c.get("endpoints") or []) or "整行", c.get("task", ""), c.get("state", ""),
                f"{c['recorded']} 登记" if c.get("recorded") else "", c.get("where", ""), c.get("note", "")]
        out.append("｜".join(str(b) for b in bits if b))
    return "\n".join(out)


def prs_by_folder(prs: list[dict] | None) -> tuple[dict, list[dict]]:
    """open pull requests (scripts/open_prs.py) -> {method folder: the PRs that change files in codebase/methods/<folder>/}
    and the PRs that change no method folder. Opening a pull request is how a row is claimed (CONTRIBUTING.md)."""
    by, other = {}, []
    for pr in sorted(prs or [], key=lambda x: x.get("number", 0)):
        paths = [f.get("path", "") for f in pr.get("files") or []]
        folders = sorted({p.split("/")[2] for p in paths if p.startswith("codebase/methods/") and p.count("/") >= 3})
        for d in folders:
            by.setdefault(d, []).append(pr)
        if not folders:
            other.append(pr)
    return by, other


def pr_claim(pr: dict) -> str:
    """the claims line of an open pull request: GitHub account｜PR #n（草稿）｜title"""
    who = (pr.get("author") or {}).get("login", "?")
    num = f"PR #{pr.get('number')}" + ("（草稿）" if pr.get("isDraft") else "")
    return "｜".join(b for b in (who, num, str(pr.get("title", "")).strip()) if b)


def add_pr_claims(rows: list[dict], prs: list[dict] | None) -> None:
    """put the open pull requests first in the claims column of the rows whose folder they change"""
    by, _ = prs_by_folder(prs)
    for r in rows:
        lines = [pr_claim(p) for p in by.get(Path(r.get("folder", "")).name, [])]
        if lines:
            r["claims"] = "\n".join(lines + ([r["claims"]] if r.get("claims") else []))


def _numbered(items) -> str:
    items = [str(x).strip() for x in (items or []) if str(x).strip()]
    if len(items) == 1:
        return items[0]
    return "\n".join(f"{i}. {x}" for i, x in enumerate(items, start=1))


def _gap_cols(g) -> dict:
    if isinstance(g, dict):
        return {f"gap_{e}": str(g.get(e, "") or "") for e in ENDPOINTS}
    return {"gap_binary": "", "gap_continuous": "", "gap_survival": "", "notes_extra": " | ".join(map(str, g or []))}


def _todo_cols(t) -> dict:
    if isinstance(t, dict):
        out = {f"todo_{e}": _numbered(t.get(e)) for e in ENDPOINTS}
        out["todo_general"] = _numbered(t.get("general"))
        return out
    return {"todo_binary": "", "todo_continuous": "", "todo_survival": "", "todo_general": _numbered(t)}


def _papers() -> dict:
    return json.loads(PAPERS.read_text()).get("rows", {}) if PAPERS.is_file() else {}


def _paper_cols(rid: str, papers: dict) -> dict:
    ps = papers.get(rid) or []
    if not ps:
        return {}
    k = ps[0]
    return {"key_paper": k.get("title", ""), "key_paper_citation": k.get("citation", ""), "key_paper_link": k.get("url", ""),
            "other_papers": "\n".join(f"{p.get('citation', '')}: {p.get('url', '')}" for p in ps[1:])}


def _row_key(rid: str) -> tuple:
    m = re.match(r"([AB])(\d+)([a-z]?)", rid or "")
    return (m.group(1), int(m.group(2)), m.group(3)) if m else ("Z", 999, rid)


def method_rows() -> list[dict]:
    rows = []
    for folder in sorted(p for p in METHODS.iterdir() if p.is_dir()) if METHODS.is_dir() else []:
        sj = folder / "status.json"
        if not sj.is_file():
            rows.append({"row_id": folder.name.split("_")[0], "scope": "kept", "folder": f"codebase/methods/{folder.name}",
                         "notes": "status.json 缺失（第一轮没有完成）", "confirm_status": "not checked", "local_status": "not saved",
                         "simulation_validation_status": "not validated"})
            continue
        try:
            s = json.loads(sj.read_text())
        except json.JSONDecodeError as e:
            rows.append({"row_id": folder.name.split("_")[0], "scope": "kept", "folder": f"codebase/methods/{folder.name}", "notes": f"status.json 格式错误：{e}"})
            continue
        ce = s.get("confirm_evidence") or {}
        r = {
            "row_id": s.get("row_id", folder.name.split("_")[0]), "scope": "kept", "method_id": s.get("method_id") or "",
            "name": s.get("name", ""), "claims": _claims(s.get("claims")), "folder": f"codebase/methods/{folder.name}",
            "endpoints_in_scope": ", ".join(e for e in s.get("endpoints_in_scope") or [] if e in ENDPOINTS),
            "code_availability": _availability(s.get("codebase_links"), s.get("own_project_use")),
            "codebase_links": _links(s.get("codebase_links")), "chosen": s.get("chosen", ""), "chosen_reason": s.get("chosen_reason", ""),
            "local_status": s.get("local_status", ""), "local_path": s.get("local_path", ""),
            "confirm_status": s.get("confirm_status", ""), "confirm_where": ce.get("where", ""), "confirm_date": ce.get("date", ""),
            "confirm_summary": ce.get("summary", ""),
            "simulation_validation_status": s.get("simulation_validation_status", ""),
            "validation_by_endpoint": _by_endpoint(s.get("validation_by_endpoint")),
            "validation_summary_en": _summary_en(s.get("validation_summary_en")),
            "validation_evidence": s.get("validation_evidence", ""),
            "own_project_use": s.get("own_project_summary") or _own_use(s.get("own_project_use")),
            "metadata_status": s.get("metadata_status", ""), "hyperparams_status": s.get("hyperparams_status", ""),
            "notes": s.get("notes", ""), "updated": s.get("updated", ""), "updated_by": s.get("updated_by", ""),
        }
        r.update(_gap_cols(s.get("endpoint_gaps")))
        r.update(_todo_cols(s.get("todos")))
        extra = r.pop("notes_extra", "")
        if extra:
            r["notes"] = (r["notes"] + "\n" if r["notes"] else "") + extra
        rows.append(r)
    return rows


def parked_rows() -> list[dict]:
    if not PARKED.is_file():
        return []
    zh = json.loads(PARKED_ZH.read_text()) if PARKED_ZH.is_file() else {}
    rows = []
    for line in PARKED.read_text().splitlines():
        if not line.startswith("| ") or line.startswith("| Row") or line.startswith("|---"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 5:
            continue
        rid, name, why, code, reopen = cells[:5]
        held = "packages/" in code or "papers/" in code
        rows.append({"row_id": rid, "scope": "parked", "name": name, "folder": "codebase/parked/README.md",
                     "code_availability": "见代码位置一列" if held else "没有找到代码",
                     "local_status": "saved" if "packages/" in code else "not saved", "local_path": code,
                     "confirm_status": "not checked", "simulation_validation_status": "not validated",
                     "notes": zh.get(rid) or f"parked: {why}. Reopen when: {reopen}"})
    return rows


def all_rows() -> list[dict]:
    papers = _papers()
    rows = method_rows() + parked_rows()
    for r in rows:
        r.update(_paper_cols(r.get("row_id", ""), papers))
    rows.sort(key=lambda r: _row_key(r.get("row_id", "")))
    return rows


def header(c: str) -> str:
    return f"{LABEL_ZH.get(c, c)}\n{c}"


def _legend_label(c: str) -> str:
    return " / ".join(f"{LABEL_ZH.get(x.strip(), x.strip())}（{x.strip()}）" for x in c.split("/"))


def write_sheet_files(rows: list[dict], out: Path) -> None:
    """HTML (pasted into Google Sheets: keeps fills, links, line breaks) and TSV (plain-text fallback) per tab."""
    out.mkdir(parents=True, exist_ok=True)
    esc = lambda v: html.escape(str(v)).replace("\n", "<br>")
    flat = lambda v: " / ".join(str(v).replace("\t", " ").splitlines())
    th = 'style="background:#DDDDDD;font-weight:bold;vertical-align:top;white-space:normal"'
    table = '<meta charset="utf-8"><table border="1" style="border-collapse:collapse;font-family:Arial;font-size:10pt">'
    # Google Sheets ignores column widths in pasted HTML: after pasting, set them by hand (codebase/README.md, "Shared copy")
    h = [table, "<tr>" + "".join(f"<th {th}>{esc(header(c))}</th>" for c in COLS) + "</tr>"]
    for r in rows:
        tds = []
        for c in COLS:
            v = str(r.get(c, "") or ""); st = "vertical-align:top;white-space:normal"
            if c in STATUS_COLS and v in FILL:
                st += f";background:#{FILL[v]}"
            if r.get("scope") == "parked" and c not in STATUS_COLS:
                st += ";color:#777777"
            cell = f'<a href="{html.escape(r["key_paper_link"])}">{esc(v)}</a>' if c == "key_paper" and r.get("key_paper_link") else esc(v)
            tds.append(f'<td style="{st}">{cell}</td>')
        h.append("<tr>" + "".join(tds) + "</tr>")
    h.append("</table>")
    (out / "checklist.html").write_text("\n".join(h))
    (out / "checklist.tsv").write_text("\t".join(flat(header(c)) for c in COLS) + "\n"
                                       + "\n".join("\t".join(flat(r.get(c, "") or "") for c in COLS) for r in rows) + "\n")
    for name, head, body in (("legend", ["列", "含义"], [[_legend_label(c), m] for c, m in LEGEND]),
                             ("tasks", ["编号", "任务", "在哪里", "对应的列"], [list(map(str, t)) for t in TASKS])):
        hh = [table, "<tr>" + "".join(f"<th {th}>{esc(x)}</th>" for x in head) + "</tr>"]
        hh += ["<tr>" + "".join(f'<td style="vertical-align:top;white-space:normal">{esc(x)}</td>' for x in row) + "</tr>" for row in body]
        (out / f"{name}.html").write_text("\n".join(hh + ["</table>"]))
        (out / f"{name}.tsv").write_text("\n".join("\t".join(flat(x) for x in row) for row in [head] + body) + "\n")
    print(f"sheet files written to {out}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", type=Path, help="also write checklist/legend/tasks .html + .tsv for pasting into the Google Sheet")
    ap.add_argument("--prs", type=Path, help="JSON of scripts/open_prs.py: the open pull requests go into the claims column")
    args = ap.parse_args()
    rows = all_rows()
    if args.prs:
        add_pr_claims(rows, json.loads(args.prs.read_text(encoding="utf-8")))
    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})
    print(f"{OUT_CSV}: {len(rows)} rows ({sum(r['scope'] == 'kept' for r in rows)} kept, {sum(r['scope'] == 'parked' for r in rows)} parked)")
    if args.sheet:
        write_sheet_files(rows, args.sheet)
    try:
        import openpyxl
        from openpyxl.styles import Alignment, Font, PatternFill
    except ImportError:
        print("openpyxl not available: CHECKLIST.xlsx not written (run with: uv run --with openpyxl python3 scripts/build_checklist.py)")
        return 0
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Checklist"
    ws.append([header(c) for c in COLS])
    for r in rows:
        ws.append([r.get(c, "") for c in COLS])
    status_cols = {COLS.index(c) + 1 for c in STATUS_COLS}
    paper_col, link_col = COLS.index("key_paper") + 1, COLS.index("key_paper_link") + 1
    for cell in ws[1]:
        cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="DDDDDD")
        cell.alignment = Alignment(wrap_text=True, vertical="top")
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
            if cell.column in status_cols and str(cell.value) in FILL:
                cell.fill = PatternFill("solid", fgColor=FILL[str(cell.value)])
        url = row[link_col - 1].value
        if url and row[paper_col - 1].value:
            row[paper_col - 1].hyperlink = url
            row[paper_col - 1].font = Font(color="1155CC", underline="single")
        if row[COLS.index("scope")].value == "parked":
            for cell in row:
                if cell.column not in status_cols:
                    cell.font = Font(color="777777")
    for i, c in enumerate(COLS, start=1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = WIDTHS.get(c, 16)
    ws.freeze_panes = "D2"
    ws.auto_filter.ref = ws.dimensions
    wsl = wb.create_sheet("Legend")
    wsl.append(["列", "含义"])
    for c, m in LEGEND:
        wsl.append([_legend_label(c), m])
    ws2 = wb.create_sheet("Tasks")
    ws2.append(["编号", "任务", "在哪里", "对应的列"])
    for t in TASKS:
        ws2.append(list(t))
    for sh in (wsl, ws2):
        for cell in sh[1]:
            cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="DDDDDD")
        for row in sh.iter_rows(min_row=2):
            for cell in row:
                cell.alignment = Alignment(wrap_text=True, vertical="top")
    wsl.column_dimensions["A"].width = 40; wsl.column_dimensions["B"].width = 120
    for col, wdt in zip("ABCD", (6, 50, 70, 44)):
        ws2.column_dimensions[col].width = wdt
    wb.save(OUT_XLSX)
    print(f"{OUT_XLSX} written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
