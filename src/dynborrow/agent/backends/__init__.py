from .base import AgentTrace, LLMBackend  # noqa: F401


def make_backend(name: str, **kwargs) -> LLMBackend:
    """Factory: 'claude' (Claude Agent SDK, developer subscription) or 'gemini' (google-genai, end-user default)."""
    if name in ("claude", "claude_agent_sdk"):
        from .claude_sdk import ClaudeSDKBackend
        return ClaudeSDKBackend(**kwargs)
    if name in ("gemini", "google"):
        from .gemini import GeminiBackend
        return GeminiBackend(**kwargs)
    raise ValueError(f"unknown backend {name!r}; use 'claude' or 'gemini'")
