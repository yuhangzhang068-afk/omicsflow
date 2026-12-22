#!/usr/bin/env bash
# Reacquire the resource guard between independent groups.
set -eu
cd "$(dirname "$0")/.."
if [[ "$#" == 0 ]]; then
    set -- read-qc alignment phylogeny alignment-qc core splicing variation taxonomy assembly
fi
status=0
for group in "$@"; do
  result=0
  bash scripts/env_task.sh "native-$group" 5 4 10 2 python3 -B -m scripts.native_envs "$group" || result=$?
  if (( result )); then status=1; fi
  if [[ -f PROGRESS.md ]]; then
    printf -- '- %s %s 原生安装组 %s 结束，退出 %d。构建记录和工具探针分开验收。\n' "$(date '+%F %T %Z')" "$(git rev-parse --short HEAD)" "$group" "$result" >>PROGRESS.md
  fi
done
exit "$status"
