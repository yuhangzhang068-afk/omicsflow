#!/usr/bin/env python3
"""当量差距的唯一口径：按 floors.json 的计数规则核对交付包并写 docs/parity/STATUS.md。

用法：
    python3 scripts/parity_report.py --package rnaseq=<delivery_dir> [--package amplicon=<dir> ...]
    python3 scripts/parity_report.py --from-status     # 按 STATUS.json 里登记的包重新统计

计数与必需层级判定复用 scripts/parity_check.py（同一套规则，只读文件名，不读内容）。
每个模态记录一个当前交付包；再次给出同一模态时覆盖旧记录。
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parity_check as pc  # noqa: E402

ROOT = pc.REPO_ROOT
METRICS = (("files", "文件"), ("distinct_figures", "图"), ("distinct_tables", "表"))


def relative(path: Path) -> str:
    """Paths are stored relative to the repository so that no home directory is committed."""
    absolute = path.expanduser().absolute()
    try:
        return absolute.relative_to(ROOT).as_posix()
    except ValueError:
        return f"(仓库外)/{absolute.name}"


def measure(modality: str, package: Path, floors: dict) -> dict:
    scan = pc.scan_package(package)
    result = pc.evaluate(scan, [], floors[modality], modality)
    missing = [c["level"] for c in result["required_levels"] if not c["passed"]]
    return {
        "package": relative(package),
        "measured_on": date.today().isoformat(),
        "actual": {key: scan["total"][key] for key, _ in METRICS},
        "floor": {key: floors[modality]["floor"][key] for key, _ in METRICS},
        "missing_levels": missing,
        "levels": {name: stats["files"] for name, stats in scan["by_level"].items()},
        "floor_verified": result["floor_verified"],
        "passed": result["passed"],
    }


def render(records: dict, floors: dict, commit: str) -> str:
    lines = [
        "# 六类组学的交付当量现状",
        "",
        f"由 `scripts/parity_report.py` 生成（{date.today().isoformat()}，提交 {commit}）。计数规则与必需层级取自 "
        "`docs/parity/floors.json`。计数达标只说明数量和目录齐全，内容是否真实、图注与复现路径是否完整另行验收。",
        "",
        "| 组学 | 文件（实际/下限） | 图 | 表 | 缺少的必需层级 | 下限依据 | 结论 |",
        "|---|---|---|---|---|---|---|",
    ]
    for modality in pc.MODALITIES:
        name = floors[modality]["display_name"]
        record = records.get(modality)
        if record is None:
            floor = floors[modality]["floor"]
            cells = [f"0/{floor[key]}" for key, _ in METRICS]
            lines.append(f"| {name} | {cells[0]} | {cells[1]} | {cells[2]} | 全部 | — | 无交付包 |")
            continue
        cells = []
        for key, _ in METRICS:
            actual, floor = record["actual"][key], record["floor"][key]
            cells.append(f"{actual}/{floor}（{actual / floor:.0%}）")
        basis = "实测" if record["floor_verified"] else "公式值，未经厂商实物核对"
        lines.append(f"| {name} | {cells[0]} | {cells[1]} | {cells[2]} | "
                     f"{'、'.join(record['missing_levels']) or '无'} | {basis} | "
                     f"{'数量达标' if record['passed'] else '未达标'} |")
    lines += ["", "## 计数所用交付包", ""]
    for modality in pc.MODALITIES:
        record = records.get(modality)
        if record:
            levels = "，".join(f"{k} {v}" for k, v in record["levels"].items())
            lines.append(f"- {floors[modality]['display_name']}：`{record['package']}`"
                         f"（{record['measured_on']}；各层文件数：{levels}）")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--package", action="append", default=[], metavar="MODALITY=DIR")
    parser.add_argument("--from-status", action="store_true", help="重新统计 STATUS.json 里登记的交付包")
    parser.add_argument("--out-dir", default=str(ROOT / "docs" / "parity"))
    args = parser.parse_args(argv)

    floors = pc.load_floors(ROOT / "docs" / "parity" / "floors.json")
    out = Path(args.out_dir)
    state_file = out / "STATUS.json"
    records = json.loads(state_file.read_text(encoding="utf-8")) if state_file.is_file() else {}

    wanted: dict[str, Path] = {}
    if args.from_status:
        wanted = {m: ROOT / r["package"] for m, r in records.items() if not r["package"].startswith("(")}
    for item in args.package:
        modality, _, directory = item.partition("=")
        if modality not in pc.MODALITIES or not directory:
            parser.error(f"--package 需要 MODALITY=DIR，模态为 {', '.join(pc.MODALITIES)}：{item}")
        wanted[modality] = Path(directory)
    if not wanted and not records:
        parser.error("没有可统计的交付包")

    for modality, package in wanted.items():
        if not package.is_dir():
            print(f"parity_report: 交付包目录不存在，保留旧记录：{package}", file=sys.stderr)
            return 1
        records[modality] = measure(modality, package, floors)

    head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True)
    out.mkdir(parents=True, exist_ok=True)
    state_file.write_text(json.dumps(records, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    text = render(records, floors, head.stdout.strip() or "未知")
    (out / "STATUS.md").write_text(text, encoding="utf-8")
    print(text)
    return 0 if records and all(r["passed"] for r in records.values()) and len(records) == len(pc.MODALITIES) else 2


if __name__ == "__main__":
    sys.exit(main())
