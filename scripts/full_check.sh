#!/usr/bin/env bash
# One-command local CI mirror for OmicsFlow (T8 E5).
# Usage: ./scripts/full_check.sh [--with-smoke] [--with-web-build]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
WITH_SMOKE=0; WITH_WEB=0
for arg in "$@"; do
  case "$arg" in
    --with-smoke) WITH_SMOKE=1 ;;
    --with-web-build) WITH_WEB=1 ;;
    *) echo "unknown arg: $arg" >&2; exit 2 ;;
  esac
done

echo "[1/7] precommit_check"
python3 scripts/precommit_check.py

echo "[2/7] release_check"
python3 scripts/release_check.py

echo "[3/7] base unittest (all tests)"
PYTHONPATH=. .venv/bin/python -m unittest discover -s tests

if [ -x .venv-sc/bin/python ]; then
  echo "[4/7] scRNA/spatial pytest"
  PYTHONPATH=. .venv-sc/bin/python -m pytest tests/test_scrna.py tests/test_scrna_delivery.py -q
  if [ "$WITH_SMOKE" = "1" ]; then
    echo "[4b] smoke scrna + spatial synthetic"
    PYTHONPATH=. .venv-sc/bin/python tests/smoke_sc_spatial.py
  fi
else
  echo "[4/7] skip pytest: .venv-sc missing"
fi

if [ "$WITH_WEB" = "1" ]; then
  echo "[5/7] web frontend build"
  (cd web && npm run build)
else
  echo "[5/7] skip web build (pass --with-web-build)"
fi

echo "[6/7] red-team adversarial checks
PYTHONPATH=. .venv-sc/bin/python scripts/red_team_checks.py

echo "[7/7] done""
