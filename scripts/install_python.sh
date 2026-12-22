#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
if [[ "$#" == 0 ]]; then
    set -- matchms mass ms2 copy-number scanpy single latent squidpy spatial signals imaging spatialde composition stagate analysis
fi
status=0
for group in "$@"; do
    result=0
    bash scripts/env_task.sh "python-$group" 5 5 10 3 python3 -B -m scripts.python_profiles --install "$group" || result=$?
    if (( result )); then status=1; fi
    printf '%s %s %s\n' "$(date '+%F %T %Z')" "$group" "$result" >>.cache/python-progress.log
    if [[ -f PROGRESS.md ]]; then
        printf -- '- %s %s 外置 Python 组 %s 安装流程结束，退出 %d。实际导入另见 doctor。\n' "$(date '+%F %T %Z')" "$(git rev-parse --short HEAD)" "$group" "$result" >>PROGRESS.md
    fi
done
exit "$status"
