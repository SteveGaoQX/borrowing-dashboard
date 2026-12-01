"""dynborrow: AI-agent-assisted dashboard for dynamic borrowing (binary endpoint, two-arm)."""
import os
from pathlib import Path

__version__ = "0.1.0"
PACKAGE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PACKAGE_DIR.parents[1]
ENGINES_DIR = REPO_ROOT / "engines"
EXAMPLES_DIR = REPO_ROOT / "examples"

try:  # execution-site and credential settings live in a gitignored .env at the repository root
    from dotenv import load_dotenv as _load_dotenv
    _load_dotenv(REPO_ROOT / ".env")
except Exception:  # pragma: no cover
    pass

RUNS_DIR = Path(os.environ.get("DYNBORROW_RUNS_DIR", REPO_ROOT / "runs")).expanduser().resolve()
