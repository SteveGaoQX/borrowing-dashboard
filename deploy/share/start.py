"""launchd entry point installed at BorrowingStudio/share/start.py on the Mac mini."""
import fcntl
import json
import logging
import os
import signal
import shutil
import subprocess
from logging.handlers import RotatingFileHandler
from pathlib import Path


def main():
    base = Path("/Volumes/T7/BorrowingStudio")
    if not os.path.ismount("/Volumes/T7"):
        raise RuntimeError("T7 is not mounted")
    info = subprocess.run(["/usr/sbin/diskutil", "info", "/Volumes/T7"], capture_output=True, text=True, check=True)
    if "EC9BF15E-49A8-416F-A237-646F00F13D95" not in info.stdout:
        raise RuntimeError("The expected T7 is not mounted")
    lock_path = Path.home() / ".cache/borrowing-studio-share.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    lock = lock_path.open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    release = (base / "shared-current").resolve(strict=True)
    config_path = Path.home() / ".config/borrowing-studio-share/config.json"
    config = json.loads(config_path.read_text())
    temporary = base / "data/shared/tmp"
    if temporary.exists():
        shutil.rmtree(temporary)
    temporary.mkdir(parents=True, mode=0o700)
    registry = json.loads((Path.home() / ".config/portreg/ports.json").read_text())["ports"]
    port = next(p for p, v in registry.items() if v.get("name") == "borrowing-studio-share")
    proc = subprocess.run(["/bin/zsh", "-c", 'source /Volumes/T7/BorrowingStudio/config/env.sh && env -0'],
                          capture_output=True, check=True)
    env = dict(item.split("=", 1) for item in proc.stdout.decode().split("\0") if "=" in item)
    env.update(DYNBORROW_SHARED="1", DYNBORROW_SHARE_CONFIG=str(config_path),
               DYNBORROW_RUNS_DIR=str(base / "data/shared/runs"), DYNBORROW_PROVIDER="codex",
               DYNBORROW_CODEX_MODEL=config.get("model", "gpt-5.6-sol"),
               DYNBORROW_CODEX_EFFORT=config.get("effort", "high"), DYNBORROW_ANALYST="",
               COPYFILE_DISABLE="1", PYTHONUNBUFFERED="1", TMPDIR=str(temporary))
    Path(env["DYNBORROW_RUNS_DIR"]).mkdir(parents=True, exist_ok=True)
    log = logging.getLogger("shared-studio")
    log.setLevel(logging.INFO)
    handler = RotatingFileHandler(base / "logs/shared-studio.log", maxBytes=10_000_000, backupCount=3)
    handler.setFormatter(logging.Formatter("%(asctime)s %(message)s"))
    log.addHandler(handler)
    log.info("Starting %s on 127.0.0.1:%s, model=%s effort=%s", release.name, port,
             env["DYNBORROW_CODEX_MODEL"], env["DYNBORROW_CODEX_EFFORT"])
    command = [str(release / ".venv/bin/python"), "-m", "uvicorn", "dynborrow.app.shared:app",
               "--host", "127.0.0.1", "--port", port, "--no-access-log", "--proxy-headers",
               "--forwarded-allow-ips", "127.0.0.1", "--ws-max-size", "4194304"]
    child = subprocess.Popen(command, cwd=release, env=env, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, start_new_session=True)

    def forward(sig, frame):
        try:
            os.killpg(child.pid, sig)
        except ProcessLookupError:
            pass

    signal.signal(signal.SIGTERM, forward)
    signal.signal(signal.SIGINT, forward)
    for line in iter(child.stdout.readline, b""):
        log.info(line.decode(errors="replace").rstrip())
    raise SystemExit(child.wait())


if __name__ == "__main__":
    main()
