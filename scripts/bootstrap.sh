#!/usr/bin/env bash
# 一条命令还原 OmicsFlow 的运行环境（干净克隆后执行一次即可）：
#
#   ./scripts/bootstrap.sh
#
# 做的事：
#   1. 建外置虚拟环境（Python 3.13），按 requirements.lock（逐包 sha256，--require-hashes）安装依赖；
#   2. 以可编辑方式安装本项目本身（omicsflow 命令行入口）；
#   3. 若系统有 Rscript，按 renv.lock 把 R 库还原到外置项目库（不写系统库/用户库）。
#
# 依赖：uv（https://docs.astral.sh/uv/，在 PATH 或 ~/.local/bin/uv，或用环境变量 UV= 指定）；
#       R 可选（波次 1 的流程不需要 R；没有 Rscript 时只跳过第 3 步）。
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
if [[ "${1:-}" != "--external" ]]; then
  exec bash scripts/env_task.sh bootstrap 4 2 5 1 bash scripts/bootstrap.sh --external
fi
: "${OMICSFLOW_ROOT:?external volume required}"
VENV="$OMICSFLOW_ROOT/python/venv"
export UV_PYTHON_INSTALL_DIR="$OMICSFLOW_ROOT/python/managed"


PYTHON_VERSION="${PYTHON_VERSION:-3.13}"

UV="${UV:-}"
if [ -z "$UV" ]; then
  if command -v uv >/dev/null 2>&1; then
    UV="$(command -v uv)"
  elif [ -x "$HOME/.local/bin/uv" ]; then
    UV="$HOME/.local/bin/uv"
  else
    echo "[bootstrap] 找不到 uv：请先安装 uv（https://docs.astral.sh/uv/），或用 UV=<uv 路径> 指定。" >&2
    exit 1
  fi
fi

echo "[bootstrap] uv $("$UV" --version)"
if [ ! -x "$VENV/bin/python" ]; then
  echo "[bootstrap] 创建外置虚拟环境（Python ${PYTHON_VERSION}）"
  "$UV" venv --python "$PYTHON_VERSION" "$VENV"
else
  echo "[bootstrap] 复用外置虚拟环境"
fi

echo "[bootstrap] 按 requirements.lock（--require-hashes）安装 Python 依赖"
"$UV" pip install --python "$VENV/bin/python" --require-hashes --no-deps -r requirements.lock

echo "[bootstrap] 以可编辑方式安装 omicsflow"
"$UV" pip install --python "$VENV/bin/python" --no-deps -e .

if command -v Rscript >/dev/null 2>&1; then
  Rscript --vanilla scripts/bootstrap_r.R
else
  echo "[bootstrap] 未找到 Rscript：跳过 R 库还原（renv.lock 已记录 R 版本与 R 依赖）"
fi

echo "[bootstrap] 完成：$VENV/bin/omicsflow --version"