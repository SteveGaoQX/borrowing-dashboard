"""Host-selected subscription and bounded work for the invited Studio instance."""
import os
import shutil
import tempfile
import threading
import time
from pathlib import Path

from ..agent.adapters.subscription_cli import AdapterResult, CodexAdapter

MODEL = os.environ.get("DYNBORROW_CODEX_MODEL", "gpt-5.6-sol")
EFFORT = os.environ.get("DYNBORROW_CODEX_EFFORT", "high")
AGENT_SLOTS = threading.BoundedSemaphore(2)
ENGINE_SLOT = threading.BoundedSemaphore(1)


class SharedUploads:
    """Own one session's converted tables; retain them until its running work finishes."""
    def __init__(self, root):
        self.root, self.directory, self.closed = Path(root), None, False

    def new(self):
        if self.closed:
            raise RuntimeError("This browser session has ended")
        if self.directory is None:
            self.root.mkdir(parents=True, exist_ok=True)
            self.directory = Path(tempfile.mkdtemp(prefix="studio-session-", dir=self.root))
        return Path(tempfile.mkdtemp(prefix="upload-", dir=self.directory))

    def close_when_idle(self, is_busy):
        self.closed = True

        def cleanup():
            while is_busy():
                time.sleep(0.1)
            if self.directory is not None:
                shutil.rmtree(self.directory, ignore_errors=True)

        if is_busy():
            threading.Thread(target=cleanup, daemon=True).start()
        else:
            cleanup()


class SharedAdapter(CodexAdapter):
    def __init__(self):
        super().__init__(model=MODEL, effort=EFFORT)

    def generate(self, *args, **kwargs):
        if not AGENT_SLOTS.acquire(timeout=5):
            return AdapterResult(provider="codex", model=self.model, effort=self.effort,
                                 error_code="busy", error="The shared assistant is busy. Please try again shortly.")
        try:
            return super().generate(*args, **kwargs)
        finally:
            AGENT_SLOTS.release()


def make_shared_adapter(provider=None, **kwargs):
    """Browser inputs cannot change the host's provider, model, or reasoning setting."""
    return SharedAdapter()


def launch_shared(launch, operation, *, background=False, activity="Running engines"):
    if activity != "Running engines":
        return launch(operation, background=background, activity=activity)
    if not ENGINE_SLOT.acquire(blocking=False):
        raise RuntimeError("Another shared analysis is running. Please try again when it finishes.")
    started = False

    def bounded():
        nonlocal started
        started = True
        try:
            return operation()
        finally:
            ENGINE_SLOT.release()

    try:
        return launch(bounded, background=background, activity=activity)
    except BaseException:
        if not started:
            ENGINE_SLOT.release()
        raise
