#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
exec bash scripts/env_task.sh py311 3 1 2 1 bash -ec '
    prefix="$CONDA_ENVS_PATH/python311"
    if [[ ! -f "$prefix/conda-meta/history" ]]; then
        conda create --yes --use-index-cache --repodata-fn repodata.json --platform osx-arm64 \
            --override-channels -c conda-forge --prefix "$prefix" python=3.11
    fi
    python3 -B -m scripts.lock_python311
'
