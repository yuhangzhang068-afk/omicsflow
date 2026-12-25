#!/usr/bin/env bash
# Usage: bash scripts/env_task.sh LABEL RAM_GB DOWNLOAD_GB UNPACKED_GB TEMP_GB COMMAND ...
set -euo pipefail
cd "$(dirname "$0")/.."
label=$1; ram=$2; download=$3; unpacked=$4; temp=$5
shift 5
guard="$HOME/CreativeStudio/bin/resource-guard"
: "${OMICS_VOLUME:?set OMICS_VOLUME to the external volume mount point}"
export OMICS_VOLUME
# Check mount identity before preflight and again after waiting for the machine lock.
python3 -B scripts/omics_volume.py "$guard" preflight --name omicsflow-env --target "$OMICS_VOLUME" \
  --download-gb "$download" --unpacked-gb "$unpacked" --temp-gb "$temp" |
  python3 -Bc 'import json,os,sys
p=json.load(sys.stdin)
print(json.dumps(p,ensure_ascii=False),flush=True)
if p["verdict"] not in ("OK","OK_WITH_PREFLIGHT_PASS") or p["measured_at"]!=os.environ["OMICS_VOLUME"]: sys.exit(1)'
exec "$guard" run --label "omicsflow-$label" --need-gb "$ram" --wait 7200 -- python3 -B scripts/omics_volume.py "$@"
