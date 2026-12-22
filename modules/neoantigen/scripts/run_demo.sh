#!/usr/bin/env bash
# One-command NeoAgFlow public-data demo (reproducible gate + report + figures).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PYTHON="${PYTHON:-/home/user/vm/neoagflow/.venv/bin/python}"
if [ ! -x "$PYTHON" ]; then PYTHON="python3"; fi
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"
OUT="${1:-results/demo}"
mkdir -p "$OUT"
"$PYTHON" -m neoagflow validate-public --public-dir data/public --out "$OUT"
"$PYTHON" - <<'PY' "$OUT"
import sys, pathlib, json
out=pathlib.Path(sys.argv[1]); r=json.load(open(out/'validation_report.json'))
print('VALIDATION_STATUS', r['status'])
for d in r['datasets']:
    print('DATASET', d['id'], d['status'], 'elapsed_sec=', d.get('elapsed_sec'))
print('REPORT', out/'neoantimon_dhx15'/'report.html')
print('VALIDATION_REPORT', out/'validation_report.md')
PY
