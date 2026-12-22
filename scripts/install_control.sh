#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
exec bash scripts/env_task.sh control 4 2 5 1 bash -ec '
    : "${OMICSFLOW_CONTROL:?}"
    if [[ -f "$OMICSFLOW_CONTROL/conda-meta/history" ]]; then
        conda env update --prefix "$OMICSFLOW_CONTROL" --file environments/control-osx-arm64.yml
    else
        conda env create --prefix "$OMICSFLOW_CONTROL" --file environments/control-osx-arm64.yml --yes
    fi
'
