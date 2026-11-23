"""Small filesystem harness: inspect project sources and edit task-owned artifacts."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

from langchain_core.tools import StructuredTool

MAX_BYTES = 256_000
PROJECT_DIRS = {"src", "docs", "engines", "codebase"}
PROJECT_FILES = {"README.md", "pyproject.toml"}
SKIP = {"renv", "node_modules", "__pycache__", "library", "staging"}
WINDOWS_DEVICES = {"CON", "PRN", "AUX", "NUL"} | {f"{p}{i}" for p in ("COM", "LPT") for i in range(1, 10)}


class WorkspaceTools:
    def __init__(self, project: Path, workspace: Path):
        self.project, self.workspace = project.resolve(), workspace.resolve()
        self.workspace.mkdir(parents=True, exist_ok=True)

    def resolve(self, path: str, *, write=False) -> Path:
        parts = path.replace("\\", "/").split("/")
        if not parts or parts[0] not in {"project", "workspace"}:
            raise ValueError("Use project/... or workspace/... paths")
        if any(p.startswith(".") or ":" in p or p in SKIP for p in parts[1:] if p):
            raise ValueError("Hidden, parent, drive, and dependency paths are unavailable")
        if any(p.rstrip(" .") != p or p.split(".")[0].upper() in WINDOWS_DEVICES for p in parts[1:] if p):
            raise ValueError("Ambiguous paths and Windows device names are unavailable")
        root = self.project if parts[0] == "project" else self.workspace
        target = root.joinpath(*parts[1:]).resolve()
        if not target.is_relative_to(root):
            raise ValueError("Path escapes its mounted root")
        if parts[0] == "project":
            if write:
                raise ValueError("Project sources are read-only; write task artifacts under workspace/")
            relative = target.relative_to(root)
            if relative.parts and relative.parts[0] not in PROJECT_DIRS | PROJECT_FILES:
                raise ValueError("Only project source and documentation mounts are readable")
        return target

    def list_files(self, path: str = "workspace") -> dict:
        """List one directory in project/ (sources, read-only) or workspace/ (task files)."""
        target = self.resolve(path)
        items = []
        for child in sorted(target.iterdir()):
            name = path.rstrip("/") + "/" + child.name
            try:
                self.resolve(name)
            except ValueError:
                continue
            items.append({"path": name, "directory": child.is_dir()})
            if len(items) == 200:
                break
        return {"entries": items, "limit": 200}

    def read_file(self, path: str, start_line: int = 1, max_lines: int = 200) -> dict:
        """Load a UTF-8 text, JSON, CSV, code, or Markdown file, with line numbers and content hash."""
        target = self.resolve(path)
        if target.stat().st_size > MAX_BYTES:
            raise ValueError("File exceeds the 256 KB text-file limit")
        if start_line < 1 or not 1 <= max_lines <= 400:
            raise ValueError("start_line must be positive and max_lines between 1 and 400")
        raw = target.read_bytes()
        lines = raw.decode("utf-8-sig").splitlines()
        return {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "start_line": start_line,
                "total_lines": len(lines), "content": "\n".join(lines[start_line - 1:start_line - 1 + max_lines])}

    def write_file(self, path: str, content: str, expected_sha256: str = "") -> dict:
        """Create a workspace text file. To overwrite, pass the sha256 returned by read_file."""
        target = self.resolve(path, write=True)
        raw = content.encode("utf-8")
        if len(raw) > MAX_BYTES:
            raise ValueError("Content exceeds the 256 KB text-file limit")
        if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest() != expected_sha256:
            raise ValueError("File changed or overwrite hash missing; read_file first")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(raw)
        return {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}

    def edit_file(self, path: str, old_text: str, new_text: str, expected_sha256: str) -> dict:
        """Replace one exact occurrence in a workspace file; require its current sha256."""
        target = self.resolve(path, write=True)
        if target.stat().st_size > MAX_BYTES:
            raise ValueError("File exceeds the 256 KB text-file limit")
        content = target.read_bytes().decode("utf-8")
        if not old_text or content.count(old_text) != 1:
            raise ValueError("old_text must match exactly once")
        return self.write_file(path, content.replace(old_text, new_text, 1), expected_sha256)

    def search_files(self, query: str, path: str = "project/docs") -> dict:
        """Search literal text in source or workspace files; return at most 50 matching lines."""
        if not query:
            raise ValueError("query must not be empty")
        root = self.resolve(path)
        matches, scanned = [], 0
        for directory, dirs, files in os.walk(root, followlinks=False):
            dirs[:] = [d for d in dirs if not d.startswith(".") and d not in SKIP]
            for name in files:
                candidate = Path(directory) / name
                mounted = path.rstrip("/") + "/" + candidate.relative_to(root).as_posix()
                try:
                    candidate = self.resolve(mounted)
                    if candidate.stat().st_size > MAX_BYTES:
                        continue
                    content = candidate.read_text(encoding="utf-8")
                except (OSError, ValueError):
                    continue
                scanned += 1
                for number, line in enumerate(content.splitlines(), 1):
                    if query.casefold() in line.casefold():
                        matches.append({"path": mounted, "line": number, "text": line[:500]})
                        if len(matches) >= 50:
                            return {"matches": matches, "truncated": True}
                if scanned >= 2000:
                    return {"matches": matches, "truncated": True}
        return {"matches": matches, "truncated": False}

    def tools(self):
        return [StructuredTool.from_function(fn) for fn in (
            self.list_files, self.read_file, self.search_files, self.write_file, self.edit_file)]
