"""Host-selected subscription and bounded work for the invited Studio instance."""
import os
import threading

from ..agent.adapters.subscription_cli import AdapterResult, CodexAdapter

MODEL = os.environ.get("DYNBORROW_CODEX_MODEL", "gpt-5.6-sol")
EFFORT = os.environ.get("DYNBORROW_CODEX_EFFORT", "high")
AGENT_SLOTS = threading.BoundedSemaphore(2)
ENGINE_SLOT = threading.BoundedSemaphore(1)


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
