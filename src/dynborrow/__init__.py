"""dynborrow: AI-agent-assisted dashboard for dynamic borrowing (binary endpoint, two-arm)."""
from pathlib import Path

__version__ = "0.1.0"
PACKAGE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PACKAGE_DIR.parents[1]
ENGINES_DIR = REPO_ROOT / "engines"
EXAMPLES_DIR = REPO_ROOT / "examples"
RUNS_DIR = REPO_ROOT / "runs"
