#!/usr/bin/env bash
# 客户演示一键脚本：依次运行 4 个公开数据集，打印耗时、数值核对徽章与报告路径；
# 任一数据集运行失败或缺少本地公开缓存时，自动改用预生成的 demo_ready/ 结果。
# 用法：
#   bash scripts/demo_for_client.sh                # 现场运行，逐数据集展示
#   bash scripts/demo_for_client.sh --refresh      # 只从 .cache/gate 刷新 demo_ready/
#   bash scripts/demo_for_client.sh --prebuilt     # 直接展示 demo_ready/（不运行）
# 环境变量（干净克隆演练时可选）：OMICSFLOW_PYTHON, CROSSCHECK_DIR
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${OMICSFLOW_PYTHON:-$ROOT/.venv/bin/python}"
if [ ! -x "$PY" ]; then PY="$(command -v python3 || true)"; fi
CLI="$ROOT/.venv/bin/omicsflow"
REG="$ROOT/datasets/gate_registry.json"
READY="$ROOT/demo_ready"
MODE="${1:-run}"
DATASETS=(rnaseq_o19 amplicon_dietswap metabolomics_nutrimouse)

if [ -z "$PY" ]; then echo "[demo] 找不到 Python；请使用 --prebuilt 直接展示预生成结果。" >&2; exit 1; fi
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"
mkdir -p "$READY"

json_get() {
  "$PY" - "$@" <<'PYEOF'
import json, sys
kind, path = sys.argv[1], sys.argv[2]
data = json.load(open(path, encoding="utf-8"))
if kind == "badge":
    d = next(x for x in data["datasets"] if x["dataset"] == sys.argv[3])
    s = d.get("crosscheck", {}).get("summary", {})
    total, verified = s.get("total", 0), s.get("verified", 0)
    partial, needs = s.get("partial", 0), s.get("needs_review", 0)
    refuted = s.get("refuted", 0)
    if total and verified >= total:
        text = f"✓ {verified}/{total} 数值核对通过"
    elif refuted == 0 and partial + needs > 0:
        text = f"数值核对：{partial + needs} 项待核（0 项未通过）"
    elif not d.get("crosscheck", {}).get("ran"):
        text = "数值核对：未运行"
    else:
        text = f"数值核对：{total - verified} 项未通过"
    print(text)
elif kind == "timing":
    d = next(x for x in data["datasets"] if x["dataset"] == sys.argv[3])
    print(d.get("timing", {}).get("single_run_seconds", "—"))
elif kind == "status":
    d = next(x for x in data["datasets"] if x["dataset"] == sys.argv[3])
    print(d.get("status_text") or ("PASS" if d.get("passed") else "FAIL"))
elif kind == "delivery":
    d = next(x for x in data["datasets"] if x["dataset"] == sys.argv[3])
    print(d.get("delivery_dir", ""))
PYEOF
}

publish_dataset() {
  local id="$1" report_json="$2" out_root="$3"
  local src stage
  if [ "$id" = "rnaseq_o19" ]; then
    src="$out_root/$id/run1/project/results"
    stage="$READY/$id/delivery"
  else
    src="$out_root/$id/run1/delivery"
    stage="$READY/$id/delivery"
  fi
  if [ -d "$src" ]; then
    rm -rf "$stage"
    mkdir -p "$READY/$id"
    cp -R "$src" "$stage"
    cp "$stage/6.Report/report.html" "$READY/$id/report.html" 2>/dev/null || true
    cp "$stage/6.Report/report_en.html" "$READY/$id/report_en.html" 2>/dev/null || true
    cp "$report_json" "$READY/$id/gate_report.json" 2>/dev/null || true
  fi
}

refresh_from_cache() {
  local out_root="${DEMO_CACHE_OUT:-$ROOT/.cache/gate}"
  local report_json="$out_root/gate_report.json"
  if [ ! -f "$report_json" ]; then
    echo "[demo] 找不到 $report_json；请先运行 gate。" >&2
    return 1
  fi
  for id in "${DATASETS[@]}"; do
    publish_dataset "$id" "$report_json" "$out_root"
  done
  cp "$report_json" "$READY/gate_report.json" 2>/dev/null || true
  [ -f "$out_root/gate_report.md" ] && cp "$out_root/gate_report.md" "$READY/gate_report.md" 2>/dev/null || true
}

write_index() {
  cat > "$READY/index.html" <<'HTMLEOF'
<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<title>OmicsFlow 客户演示结果</title>
<style>body{font-family:"Songti SC",serif;max-width:56rem;margin:2rem auto;line-height:1.8;color:#222}
h1{border-bottom:2px solid #222;padding-bottom:.4rem}li{margin:.5rem 0}a{color:#8a3b2e}</style></head>
<body><h1>OmicsFlow 客户演示结果（4 个公开数据集）</h1><ol>
<li><a href="rnaseq_o19/report.html">rnaseq_o19（RNA-seq）</a></li>
<li><a href="amplicon_dietswap/report.html">amplicon_dietswap（16S）</a></li>
<li><a href="metabolomics_nutrimouse/report.html">metabolomics_nutrimouse（代谢组）</a></li>
</ol><p>总报告：<a href="gate_report.md">gate_report.md</a></p></body></html>
HTMLEOF
}

if [ "$MODE" = "--refresh" ]; then
  refresh_from_cache || exit 1
  write_index
  echo "[demo] 已刷新 $READY/index.html"
  exit 0
fi

if [ "$MODE" = "--prebuilt" ]; then
  if [ ! -f "$READY/index.html" ]; then echo "[demo] 缺少预生成 demo_ready/；请先运行 --refresh。" >&2; exit 1; fi
  echo "[demo] 预生成演示入口：$READY/index.html"
  for id in "${DATASETS[@]}"; do echo "[demo] $id -> $READY/$id/report.html"; done
  exit 0
fi

TOTAL_START=$(date +%s)
FAILED=0
RUN_OUT="$ROOT/.cache/demo_run"
for i in "${!DATASETS[@]}"; do
  id="${DATASETS[$i]}"
  echo "[demo] ($((i+1))/4) 运行 $id …"
  START=$(date +%s)
  if [ -x "$CLI" ] && "$CLI" gate --registry "$REG" --dataset "$id" --out "$RUN_OUT" --report-dir "$RUN_OUT" >/dev/null 2>&1 \
     && [ -f "$RUN_OUT/gate_report.json" ]; then
    ELAPSED=$(( $(date +%s) - START ))
    SINGLE=$(json_get timing "$RUN_OUT/gate_report.json" "$id" 2>/dev/null || echo "—")
    STATUS=$(json_get status "$RUN_OUT/gate_report.json" "$id" 2>/dev/null || echo "—")
    BADGE=$(json_get badge "$RUN_OUT/gate_report.json" "$id" 2>/dev/null || echo "—")
    publish_dataset "$id" "$RUN_OUT/gate_report.json" "$RUN_OUT"
    cp "$RUN_OUT/gate_report.md" "$READY/publish_${id}.md" 2>/dev/null || true
    echo "[demo] $id: $STATUS｜单次耗时 ${SINGLE}s（墙钟 ${ELAPSED}s）｜$BADGE｜报告 $READY/$id/report.html"
  else
    FAILED=1
    echo "[demo] $id 运行失败，改用预生成结果：$READY/$id/report.html"
    if [ ! -f "$READY/$id/report.html" ]; then echo "[demo] 预生成结果缺失，请先运行 bash scripts/demo_for_client.sh --refresh" >&2; fi
  fi
done
if [ "$FAILED" = "0" ]; then
  cp "$RUN_OUT/gate_report.md" "$READY/gate_report.md" 2>/dev/null || true
  # per-dataset report in RUN_OUT only covers one dataset; keep full 4-dataset gate_report from cache if present
  [ -f "$ROOT/.cache/gate/gate_report.md" ] && cp "$ROOT/.cache/gate/gate_report.md" "$READY/gate_report.md" 2>/dev/null || true
  [ -f "$ROOT/.cache/gate/gate_report.json" ] && cp "$ROOT/.cache/gate/gate_report.json" "$READY/gate_report.json" 2>/dev/null || true
fi
write_index
echo "[demo] 总墙钟 $(( $(date +%s) - TOTAL_START ))s；入口：$READY/index.html"
exit 0
