"""Remote execution of one configuration envelope on the JHU Rockfish cluster (ADR-002).

One Slurm job per envelope: the job folder (envelope.json + dataset.json) is streamed to the cluster, the job runs
engines/exec/run.R there with the project's own renv library, and result.json comes back through the same JSON
contract. Nothing here interprets results; provenance gains executed_on, slurm_job_id and node.
Configuration via environment variables (defaults match rockfish/README.md):
  DYNBORROW_ROCKFISH_HOST (ssh alias, default 'rockfish'), DYNBORROW_ROCKFISH_PROJECT, DYNBORROW_ROCKFISH_JOBS,
  DYNBORROW_ROCKFISH_POLL_S (default 30), DYNBORROW_ROCKFISH_TIMEOUT_S (default 14400), DYNBORROW_ROCKFISH_SBATCH (extra flags).
"""
from __future__ import annotations

import datetime as dt
import io
import json
import os
import shlex
import subprocess
import tarfile
import time
from dataclasses import dataclass, field
from pathlib import Path


class RemoteExecutionError(RuntimeError):
    pass


@dataclass
class RockfishConfig:
    host: str = field(default_factory=lambda: os.environ.get("DYNBORROW_ROCKFISH_HOST", "rockfish"))
    project: str = field(default_factory=lambda: os.environ.get("DYNBORROW_ROCKFISH_PROJECT", "/scratch4/yxu70/qgao13/borrowing-dashboard"))
    jobs_root: str = field(default_factory=lambda: os.environ.get("DYNBORROW_ROCKFISH_JOBS", "/scratch4/yxu70/qgao13/borrowing-jobs"))
    poll_s: float = field(default_factory=lambda: float(os.environ.get("DYNBORROW_ROCKFISH_POLL_S", "30")))
    timeout_s: float = field(default_factory=lambda: float(os.environ.get("DYNBORROW_ROCKFISH_TIMEOUT_S", str(4 * 3600))))
    sbatch_extra: tuple[str, ...] = field(default_factory=lambda: tuple(shlex.split(os.environ.get("DYNBORROW_ROCKFISH_SBATCH", ""))))


@dataclass
class RemoteJob:
    job_dir: str
    slurm_job_id: str
    submitted_at: str


class RockfishRunner:
    def __init__(self, cfg: RockfishConfig | None = None):
        self.cfg = cfg or RockfishConfig()

    # ---- transport ------------------------------------------------------------------------------------------
    def _ssh(self, command: str, stdin: bytes | None = None, timeout: int = 120) -> subprocess.CompletedProcess:
        return subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=30", self.cfg.host, command],
                              input=stdin, capture_output=True, timeout=timeout)

    def _ssh_text(self, command: str, timeout: int = 120) -> str:
        p = self._ssh(command, timeout=timeout)
        if p.returncode != 0:
            raise RemoteExecutionError(f"ssh {self.cfg.host} failed ({p.returncode}): {p.stderr.decode(errors='replace')[-800:]}")
        return p.stdout.decode(errors="replace")

    def check(self) -> dict:
        """Connectivity and environment check (cheap)."""
        out = self._ssh_text(f"hostname && test -d {shlex.quote(self.cfg.project)}/engines && echo PROJECT_OK; "
                             f"test -d {shlex.quote(self.cfg.project)}/engines/renv/library && echo LIBRARY_OK; squeue -u $(whoami) -h | wc -l")
        lines = out.split()
        return {"host": lines[0] if lines else "?", "project_ok": "PROJECT_OK" in out, "library_ok": "LIBRARY_OK" in out,
                "queued_jobs": int(lines[-1]) if lines and lines[-1].isdigit() else None}

    # ---- job lifecycle --------------------------------------------------------------------------------------
    def submit(self, envelope: dict, dataset: dict, run_id: str, config_id: str, extra_files: list[Path] | None = None) -> RemoteJob:
        job_dir = f"{self.cfg.jobs_root}/{run_id}/{config_id}"
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tar:
            for name, obj in (("envelope.json", envelope), ("dataset.json", dataset)):
                data = json.dumps(obj, indent=1).encode()
                info = tarfile.TarInfo(name); info.size = len(data); info.mtime = int(time.time())
                tar.addfile(info, io.BytesIO(data))
            for f in extra_files or []:   # participant-level files live next to dataset.json (relative path in the dataset)
                tar.add(str(f), arcname=Path(f).name)
        q = shlex.quote
        extra = " ".join(q(x) for x in self.cfg.sbatch_extra)
        cmd = (f"mkdir -p {q(job_dir)} && tar -xzf - -C {q(job_dir)} && cd {q(self.cfg.project)} && "
               f"sbatch --parsable {extra} --export=ALL,JOB_DIR={q(job_dir)} rockfish/run_envelope.slurm")
        p = self._ssh(cmd, stdin=buf.getvalue())
        if p.returncode != 0:
            raise RemoteExecutionError(f"submit failed: {p.stderr.decode(errors='replace')[-800:]}")
        slurm_id = p.stdout.decode().strip().split(";")[0]
        if not slurm_id.isdigit():
            raise RemoteExecutionError(f"unexpected sbatch output: {p.stdout.decode()[:200]}")
        return RemoteJob(job_dir=job_dir, slurm_job_id=slurm_id, submitted_at=dt.datetime.now().isoformat(timespec="seconds"))

    def status(self, job: RemoteJob) -> str:
        """'PENDING' | 'RUNNING' | 'DONE' | 'FAILED' | <other squeue state>."""
        q = shlex.quote
        out = self._ssh_text(f"test -f {q(job.job_dir)}/exit_code && echo EXIT=$(cat {q(job.job_dir)}/exit_code); "
                             f"squeue -h -j {q(job.slurm_job_id)} -o %T 2>/dev/null || true")
        for line in out.splitlines():
            if line.startswith("EXIT="):
                return "DONE" if line.strip() == "EXIT=0" else "FAILED"
        state = out.strip().splitlines()[-1].strip() if out.strip() else ""
        return state or "UNKNOWN"

    def fetch(self, job: RemoteJob, local_dir: Path) -> dict:
        q = shlex.quote
        p = self._ssh(f"cd {q(job.job_dir)} && tar -czf - result.json job.json stdout.log stderr.log exit_code 2>/dev/null")
        if p.returncode != 0:
            raise RemoteExecutionError(f"fetch failed: {p.stderr.decode(errors='replace')[-800:]}")
        local_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(fileobj=io.BytesIO(p.stdout), mode="r:gz") as tar:
            tar.extractall(local_dir, filter="data")
        res_path = local_dir / "result.json"
        if not res_path.exists():
            err = (local_dir / "stderr.log").read_text(errors="replace")[-2000:] if (local_dir / "stderr.log").exists() else ""
            raise RemoteExecutionError(f"job {job.slurm_job_id} produced no result.json: {err}")
        result = json.loads(res_path.read_text())
        jobinfo = json.loads((local_dir / "job.json").read_text()) if (local_dir / "job.json").exists() else {}
        prov = result.setdefault("provenance", {})
        prov["executed_on"] = "rockfish"
        prov["slurm_job_id"] = job.slurm_job_id
        prov["node"] = jobinfo.get("node")
        return result

    def run_one(self, envelope: dict, dataset: dict, run_id: str, local_dir: Path, on_status=None, extra_files: list[Path] | None = None) -> dict:
        job = self.submit(envelope, dataset, run_id, envelope["config"]["config_id"], extra_files=extra_files)
        (local_dir / "remote_job.json").parent.mkdir(parents=True, exist_ok=True)
        (local_dir / "remote_job.json").write_text(json.dumps(job.__dict__, indent=1))
        t0 = time.time()
        last = None
        while True:
            st = self.status(job)
            if st != last and on_status:
                on_status(st); last = st
            if st in ("DONE", "FAILED"):
                break
            if time.time() - t0 > self.cfg.timeout_s:
                raise RemoteExecutionError(f"job {job.slurm_job_id} exceeded {self.cfg.timeout_s:.0f} s (last state {st})")
            time.sleep(self.cfg.poll_s)
        return self.fetch(job, local_dir)
