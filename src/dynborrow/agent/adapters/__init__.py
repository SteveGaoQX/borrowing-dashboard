"""Structured-response adapters; independent of the existing planning backends."""

from .subscription_cli import (
    AdapterResult,
    ClaudeCodeAdapter,
    CodexAdapter,
    make_adapter,
)

__all__ = ["AdapterResult", "ClaudeCodeAdapter", "CodexAdapter", "make_adapter"]
