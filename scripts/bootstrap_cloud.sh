#!/usr/bin/env bash
# Environment check (and optional setup) for the dynamic borrowing dashboard.
#   bash scripts/bootstrap_cloud.sh                 # report only: Python, R, compilers, network, credentials (presence only)
#   bash scripts/bootstrap_cloud.sh --setup-python  # uv venv + editable install
#   bash scripts/bootstrap_cloud.sh --restore-r     # renv::restore() for engines/ (compiles rstan on Linux)
#   bash scripts/bootstrap_cloud.sh --test          # pytest + testthat
set -u
cd "$(dirname "$0")/.." || exit 1
ROOT="$(pwd)"
ok()   { printf '  [ok]   %s\n' "$*"; }
warn() { printf '  [warn] %s\n' "$*"; }
fail() { printf '  [FAIL] %s\n' "$*"; }
have() { command -v "$1" >/dev/null 2>&1; }

echo "== Python"
if have python3; then ok "python3 $(python3 --version 2>&1 | awk '{print $2}')"; else fail "python3 missing"; fi
if have uv; then ok "uv $(uv --version 2>&1 | awk '{print $2}')"; else warn "uv missing: pip install uv (or: curl -LsSf https://astral.sh/uv/install.sh | sh)"; fi
[ -x "$ROOT/.venv/bin/python" ] && ok ".venv present" || warn ".venv missing: run with --setup-python"

echo "== R"
if have Rscript; then
  ok "$(Rscript -e 'cat(R.version.string)' 2>/dev/null)"
  if [ -d "$ROOT/engines/renv/library" ]; then ok "engines/renv/library present"; else warn "renv library not restored: run with --restore-r (Linux: 20-40 min, compiles rstan)"; fi
else
  fail "R not installed (need R >= 4.3; Debian/Ubuntu: apt-get install -y r-base r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev)"
fi

echo "== build tools (needed to compile R packages from source on Linux)"
for t in gcc g++ gfortran make; do have "$t" && ok "$t" || warn "$t missing"; done

echo "== network (10 s timeout each)"
for u in https://cloud.r-project.org https://pypi.org https://github.com https://api.anthropic.com https://generativelanguage.googleapis.com; do
  code=$(curl -s -o /dev/null -m 10 -w '%{http_code}' "$u" 2>/dev/null || echo 000)
  if [ "$code" != "000" ]; then ok "$u (HTTP $code)"; else fail "$u unreachable"; fi
done

echo "== credentials (presence only; values are never printed)"
for v in CLAUDE_CODE_OAUTH_TOKEN ANTHROPIC_API_KEY GEMINI_API_KEY GOOGLE_API_KEY; do
  if [ -n "${!v:-}" ]; then ok "$v is set"; else warn "$v not set"; fi
done
[ -f "$ROOT/.env" ] && ok ".env file present (loaded by the dashboard)" || warn "no .env file"
if have claude; then
  if claude auth status 2>/dev/null | grep -q '"loggedIn": true'; then ok "claude CLI logged in"; else warn "claude CLI present but not logged in (claude auth login)"; fi
else
  warn "claude CLI not on PATH (the Agent SDK bundles its own binary; needs a token or login)"
fi

echo "== verdict"
if have Rscript && [ -d "$ROOT/engines/renv/library" ]; then ok "R engines can run here"; else warn "R engines cannot run here yet: Python-only work is possible (schemas, register, agent code, scorer, docs, slides)"; fi

for arg in "$@"; do
  case "$arg" in
    --setup-python)
      echo "== setting up Python"
      have uv || { fail "uv required"; exit 1; }
      uv venv --python 3.13 .venv >/dev/null 2>&1 || uv venv .venv
      uv pip install --python .venv/bin/python -e ".[dev]" && ok "python package installed" || fail "pip install failed";;
    --restore-r)
      echo "== restoring R library (this compiles packages; be patient)"
      have Rscript || { fail "R required"; exit 1; }
      ( cd engines && RENV_PATHS_LIBRARY="$ROOT/engines/renv/library" Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org")); if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv"); renv::restore(prompt=FALSE)' ) && ok "renv restore done" || fail "renv restore failed";;
    --test)
      echo "== running tests"
      [ -x .venv/bin/pytest ] && .venv/bin/pytest -q tests || warn "pytest not available"
      have Rscript && ( cd engines && Rscript -e 'testthat::test_dir("tests/testthat", reporter="summary")' ) || warn "testthat not run";;
  esac
done
