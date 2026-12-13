#!/usr/bin/env bash
# 篡改演示：把交付包复制到 .cache/，改 report.md 里一个数字、改 data/differential.csv 里一个值，
# 再用 agent-crosscheck 的 verify 核对，看它能抓到什么。只动 .cache/tamper_demo/，不动交付包。
#
#   scripts/tamper_demo.sh [交付包目录]        默认 deliverables/demo
#
# 需要：先跑过 `.venv/bin/omicsflow demo --out deliverables/demo`（包里有 0.SupFile/crosscheck_pack），
# 以及 .cache/vendor/agent-crosscheck（可用环境变量 CROSSCHECK_DIR 指到别处）。
set -euo pipefail

cd "$(dirname "$0")/.."
PACKAGE="${1:-deliverables/demo}"
WORK=".cache/tamper_demo"
CROSSCHECK_DIR="${CROSSCHECK_DIR:-.cache/vendor/agent-crosscheck}"
PYTHON="${PYTHON:-python3}"

if [ ! -d "$PACKAGE/0.SupFile/crosscheck_pack" ]; then
  echo "找不到核对包：$PACKAGE/0.SupFile/crosscheck_pack" >&2
  echo "先跑：.venv/bin/omicsflow demo --out $PACKAGE" >&2
  exit 2
fi
if [ ! -f "$CROSSCHECK_DIR/crosscheck/__main__.py" ]; then
  echo "找不到 agent-crosscheck：$CROSSCHECK_DIR" >&2
  echo "先克隆：git clone --depth 1 https://github.com/yuhangzhang068-afk/agent-crosscheck $CROSSCHECK_DIR" >&2
  exit 2
fi

CROSSCHECK_DIR="$(cd "$CROSSCHECK_DIR" && pwd)"
rm -rf "$WORK"
mkdir -p "$WORK"
cp -R "$PACKAGE" "$WORK/package"
PACK="$(cd "$WORK/package/0.SupFile/crosscheck_pack" && pwd)"
# 这两份是上一次运行留下的报告，删掉，副本里只留协议文件
rm -f "$PACK/verify_report.json" "$PACK/heuristic_report.json"

echo "== 工具 =="
PYTHONPATH="$CROSSCHECK_DIR" "$PYTHON" -m crosscheck --version

echo
echo "== 1. 未改动的副本（verify 的 24 行逐条结果只留最后一行汇总） =="
status=0
PYTHONPATH="$CROSSCHECK_DIR" "$PYTHON" -m crosscheck verify "$PACK" | tail -1 || status=$?
echo "（crosscheck verify 退出码 ${status}）"

echo
echo "== 2. 改动两处（各一处；改哪里由 claims.json 决定，不写死） =="
"$PYTHON" - "$PACK" <<'PY'
import csv
import json
import re
import sys
from pathlib import Path

pack = Path(sys.argv[1])
claims = json.loads((pack / "claims.json").read_text(encoding="utf-8"))["claims"]

# report.md：第一条 text_number 主张，把它 quote 里等于 value 的那个数字加 2
text = next(c for c in claims if c["kind"] == "text_number")
quote, value = text["params"]["quote"], text["params"]["value"]
tokens = re.findall(r"[-+]?\d[\d,]*\.?\d*", quote)  # 与 crosscheck/verify.py 同一个正则
token = next(t for t in tokens if float(t.replace(",", "")) == float(value))
decimals = len(token.split(".")[1]) if "." in token else 0
bumped = f"{float(token.replace(',', '')) + 2:.{decimals}f}"
report = pack / "report.md"
before = report.read_text(encoding="utf-8")
after = before.replace(quote, quote.replace(token, bumped), 1)
assert after != before, "report.md 里找不到要改的句子"
report.write_text(after, encoding="utf-8")
print(f'report.md（{text["id"]}）："{quote}" → "{quote.replace(token, bumped)}"')

# data/differential.csv：第一条 csv_cell 主张，把 expected 那个单元格加 1
cell = next(c for c in claims if c["kind"] == "csv_cell")
params = cell["params"]
path = pack / params["file"]
with open(path, encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle)
    header, rows = list(reader.fieldnames or []), [dict(row) for row in reader]
old = None
new_value = repr(float(params["expected"]) + 1)
for row in rows:
    if all(row[k] == str(v) for k, v in params["where"].items()):
        old = row[params["column"]]
        row[params["column"]] = new_value
        break
assert old is not None, "data/differential.csv 里找不到要改的行"
with open(path, "w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=header, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
where = "、".join(f"{k}={v}" for k, v in params["where"].items())
print(f'{params["file"]}（{cell["id"]}）：{where} 的 {params["column"]} {old} → {new_value}')
PY

echo
echo "== 3. 改动后再核对（完整输出） =="
status=0
PYTHONPATH="$CROSSCHECK_DIR" "$PYTHON" -m crosscheck verify "$PACK" || status=$?
echo "（crosscheck verify 退出码 ${status}）"

echo
echo "== 4. 同一份被改的包跑 heuristic-baseline（规则程序，不是 AI） =="
status=0
PYTHONPATH="$CROSSCHECK_DIR" "$PYTHON" -m crosscheck heuristic-baseline "$PACK" || status=$?
echo "（crosscheck heuristic-baseline 退出码 ${status}）"
