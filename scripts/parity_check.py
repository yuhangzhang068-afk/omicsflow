#!/usr/bin/env python3
"""诺禾对照账本与当量地板检查器。

用法：
    python3 scripts/parity_check.py --modality rnaseq --package <delivery_dir>
    python3 scripts/parity_check.py --modality amplicon --package <delivery_dir> \
        --ledger docs/parity/amplicon.csv --floor-file docs/parity/floors.json \
        --json parity_result.json
    python3 scripts/parity_check.py --self-test

退出码：0 达标；2 低于地板或存在覆盖缺口；1 自测失败/运行错误。

只统计交付包内文件的路径与扩展名，不读取文件内容：
- 总文件数：递归所有普通文件；
- 不同图：png/pdf/svg/jpg/jpeg 按相对路径去扩展名后的 stem 去重；
- 不同表：tsv/csv/xls/xlsx 按相对路径去扩展名后的 stem 去重；
- 各编号目录：顶层以数字开头的目录（如 0.SupFile、3.Quant、02.QC、98.SupFile）。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

MODALITIES = ("rnaseq", "amplicon", "metabolomics", "scrna", "spatial", "multi_omics")
FIGURE_EXTS = {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
TABLE_EXTS = {".tsv", ".csv", ".xls", ".xlsx"}
LEDGER_COLUMNS = [
    "modality", "level", "sublevel", "di_level",
    "novogene_files", "novogene_distinct_figures", "novogene_distinct_tables",
    "our_module", "our_status",
    "our_files", "our_distinct_figures", "our_distinct_tables",
    "source", "notes",
]
DI_LEVEL_RE = re.compile(r"^\d+[.\-_]")


def _ext(name: str) -> str:
    return os.path.splitext(name)[1].lower()


def _level_sort_key(name: str):
    m = re.match(r"^(\d+)", name)
    return (int(m.group(1)) if m else 10**9, name)


def _stats(rel_paths: list[str]) -> dict:
    figures: set[str] = set()
    tables: set[str] = set()
    for rel in rel_paths:
        stem, ext = os.path.splitext(rel)
        ext = ext.lower()
        if ext in FIGURE_EXTS:
            figures.add(stem)
        elif ext in TABLE_EXTS:
            tables.add(stem)
    return {
        "files": len(rel_paths),
        "distinct_figures": len(figures),
        "distinct_tables": len(tables),
    }


def scan_package(package: str | Path) -> dict:
    """Only walks directory entries and file names; never opens file contents."""
    root = Path(package)
    if not root.is_dir():
        raise FileNotFoundError(f"交付包目录不存在：{root}")
    files: list[str] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        for name in sorted(filenames):
            full = Path(dirpath) / name
            if full.is_file() or full.is_symlink():
                files.append(full.relative_to(root).as_posix())
    total = _stats(files)
    grouped: dict[str, list[str]] = {}
    root_files = 0
    for rel in files:
        if "/" in rel:
            first = rel.split("/", 1)[0]
            if DI_LEVEL_RE.match(first):
                grouped.setdefault(first, []).append(rel)
                continue
        root_files += 1
    by_level = {}
    for level in sorted(grouped, key=_level_sort_key):
        by_level[level] = _stats(grouped[level])
    # second-level folders ("5.Enrichment/3.Reactome") for required levels that name a subfolder
    by_subdir: dict[str, int] = {}
    for rel in files:
        parts = rel.split("/")
        if len(parts) > 2 and DI_LEVEL_RE.match(parts[0]):
            by_subdir["/".join(parts[:2])] = by_subdir.get("/".join(parts[:2]), 0) + 1
    extensions = Counter(_ext(rel) or "(none)" for rel in files)
    return {
        "package": str(root),
        "total": total,
        "by_level": by_level,
        "by_subdir": by_subdir,
        "root_files": root_files,
        "extensions": dict(extensions.most_common()),
    }


def load_ledger(path: str | Path, modality: str | None = None) -> list[dict]:
    p = Path(path)
    with p.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = reader.fieldnames or []
        missing = [c for c in LEDGER_COLUMNS if c not in fieldnames]
        if missing:
            raise ValueError(f"账本缺少列：{', '.join(missing)}")
        rows = []
        for raw in reader:
            if modality and (raw.get("modality") or "").strip() != modality:
                continue
            rows.append({k: (raw.get(k) or "").strip() for k in LEDGER_COLUMNS})
    return rows


def load_floors(path: str | Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError("floors.json 顶层必须是对象")
    return data


def _int_value(value) -> int | None:
    text = str(value or "").strip()
    if not text:
        return None
    return int(float(text))


def evaluate(scan: dict, ledger_rows: list[dict], floor_entry: dict,
             modality: str, excluded_markers: list[str] | None = None) -> dict:
    floor = dict(floor_entry.get("floor") or {})
    failures: list[str] = []
    metric_keys = [("files", "files"), ("distinct_figures", "distinct_figures"),
                   ("distinct_tables", "distinct_tables")]
    metrics = {}
    for key, label in metric_keys:
        actual = int(scan["total"].get(key, 0))
        target = _int_value(floor.get(key))
        if target is None:
            metrics[label] = {"actual": actual, "floor": None, "passed": True, "shortfall": 0}
            continue
        passed = actual >= target
        shortfall = max(0, target - actual)
        metrics[label] = {"actual": actual, "floor": target, "passed": passed, "shortfall": shortfall}
        if not passed:
            failures.append(f"{key} 低于地板：{actual} < {target}")

    required_levels = list(floor_entry.get("required_levels") or [])
    level_checks = []
    actual_levels = scan.get("by_level") or {}
    subdirs = scan.get("by_subdir") or {}
    for req in required_levels:
        if "/" in req:
            hit = [k for k in subdirs if k.lower() == req.lower()]
            files = sum(subdirs[k] for k in hit)
            level_checks.append({"level": req, "matched": hit, "files": files, "passed": files > 0})
            if not files:
                failures.append(f"必需编号目录缺失或为空：{req}")
            continue
        matched = [k for k in actual_levels if k.lower() == req.lower()]
        if not matched:
            matched = [k for k in actual_levels if k.lower().startswith(req.lower() + ".")]
        files = sum(int(actual_levels[k]["files"]) for k in matched) if matched else 0
        passed = bool(matched) and files > 0
        level_checks.append({
            "level": req,
            "matched": sorted(matched, key=_level_sort_key),
            "files": files,
            "passed": passed,
        })
        if not passed:
            failures.append(f"必需编号目录缺失或为空：{req}")

    markers = excluded_markers if excluded_markers is not None else []
    required_rows: list[dict] = []
    excluded_rows: list[dict] = []
    status_counts: Counter = Counter()
    gaps: list[dict] = []
    partials: list[dict] = []
    for row in ledger_rows:
        notes = row.get("notes") or ""
        status = (row.get("our_status") or "").strip()
        if any(marker in notes for marker in markers):
            excluded_rows.append(row)
            continue
        if not status:
            continue
        required_rows.append(row)
        status_counts[status] += 1
        if status == "无":
            gaps.append(row)
        elif status == "部分":
            partials.append(row)
        elif status != "有":
            gaps.append(row)
    total_required = len(required_rows)
    covered = total_required - len(gaps)
    coverage_pct = round(covered / total_required * 100.0, 1) if total_required else 100.0
    if gaps:
        failures.append(f"覆盖缺口：{len(gaps)} 个下游子层级 our_status=无")
    if partials:
        failures.append(f"覆盖不完整：{len(partials)} 个下游子层级 our_status=部分（P1 v1.0 要求每行为有）")

    passed = not failures
    return {
        "modality": modality,
        "display_name": floor_entry.get("display_name") or modality,
        "passed": passed,
        "exit_code": 0 if passed else 2,
        "failures": failures,
        "metrics": metrics,
        "required_levels": level_checks,
        "coverage": {
            "required_rows": total_required,
            "excluded_rows": len(excluded_rows),
            "status_counts": dict(status_counts),
            "covered_rows": covered,
            "coverage_percent": coverage_pct,
            "gaps": [
                {"level": r.get("level", ""), "sublevel": r.get("sublevel", ""),
                 "di_level": r.get("di_level", ""), "our_status": r.get("our_status", "")}
                for r in gaps
            ],
            "partials": [
                {"level": r.get("level", ""), "sublevel": r.get("sublevel", ""),
                 "di_level": r.get("di_level", "")}
                for r in partials
            ],
        },
        "floor_verified": bool(floor_entry.get("verified", False)),
        "floor_calculation": floor_entry.get("calculation", ""),
        "unverified": list(floor_entry.get("unverified") or []),
    }


def format_report(result: dict, scan: dict, ledger_path: str, floor_path: str,
                  ledger_rows: int) -> str:
    lines: list[str] = []
    lines.append(f"模态：{result['modality']}（{result['display_name']}）")
    lines.append(f"交付包：{scan['package']}")
    lines.append(
        f"账本：{ledger_path}（{ledger_rows} 行；必需 {result['coverage']['required_rows']} 行，"
        f"排除 {result['coverage']['excluded_rows']} 行）"
    )
    verified = "已实测" if result["floor_verified"] else "提案/未实测"
    lines.append(f"地板：{floor_path}（口径状态：{verified}）")
    labels = [
        ("files", "总文件数"),
        ("distinct_figures", "不同图数"),
        ("distinct_tables", "不同表数"),
    ]
    for key, label in labels:
        m = result["metrics"][key]
        if m["floor"] is None:
            lines.append(f"{label}：{m['actual']}（未设地板）")
            continue
        mark = "达标" if m["passed"] else f"未达标（差 {m['shortfall']}）"
        lines.append(f"{label}：{m['actual']} / 地板 ≥ {m['floor']} -> {mark}")
    lines.append("各编号目录文件数：")
    if scan.get("by_level"):
        for level, st in scan["by_level"].items():
            lines.append(
                f"  {level}: 文件 {st['files']} / 不同图 {st['distinct_figures']} / "
                f"不同表 {st['distinct_tables']}"
            )
    else:
        lines.append("  （未发现顶层编号目录）")
    if scan.get("root_files"):
        lines.append(f"  包根/非编号文件：{scan['root_files']}")
    if result["required_levels"]:
        lines.append("必需编号目录：")
        for chk in result["required_levels"]:
            state = "通过" if chk["passed"] else "缺失或为空"
            matched = ",".join(chk["matched"]) if chk["matched"] else "无"
            lines.append(f"  {chk['level']}: {state}（匹配 {matched}，文件 {chk['files']}）")
    cov = result["coverage"]
    counts = cov["status_counts"]
    lines.append(
        f"账本覆盖：必需 {cov['required_rows']} 项，有 {counts.get('有', 0)} / "
        f"部分 {counts.get('部分', 0)} / 无 {counts.get('无', 0)}，"
        f"覆盖率 {cov['coverage_percent']}%"
    )
    if cov["gaps"]:
        lines.append(f"覆盖缺口（{len(cov['gaps'])} 项，our_status=无）：")
        for gap in cov["gaps"][:60]:
            where = gap["di_level"] or gap["level"]
            lines.append(f"  - {gap['level']}/{gap['sublevel']}（{where}）")
        if len(cov["gaps"]) > 60:
            lines.append(f"  ... 其余 {len(cov['gaps']) - 60} 项见 --json 输出")
    if cov["partials"]:
        lines.append(f"部分覆盖（{len(cov['partials'])} 项，仍未达当量，见 --json）：")
        for item in cov["partials"][:20]:
            lines.append(f"  ~ {item['level']}/{item['sublevel']}")
        if len(cov["partials"]) > 20:
            lines.append(f"  ... 其余 {len(cov['partials']) - 20} 项见 --json 输出")
    if result["unverified"]:
        lines.append("未验证项：" + "；".join(result["unverified"]))
    if result["passed"]:
        lines.append("结论：达标（退出码 0）")
    else:
        lines.append("结论：未达标（退出码 2）：" + "；".join(result["failures"]))
    return "\n".join(lines)


def run_self_test() -> int:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    with tempfile.TemporaryDirectory(prefix="parity_selftest_") as tmp:
        base = Path(tmp)
        pkg = base / "pkg"
        files = {
            "0.SupFile/table_a.tsv": "x",
            "0.SupFile/table_a.csv": "x",
            "3.Quant/fig1.png": "x",
            "3.Quant/fig1.pdf": "x",
            "3.Quant/table_b.tsv": "x",
            "5.Enrichment/fig2.jpg": "x",
            "5.Enrichment/curve.svg": "x",
            "8.WGCNA/readme.txt": "x",
            "root_notes.txt": "x",
        }
        for rel, content in files.items():
            path = pkg / rel
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8")

        scan = scan_package(pkg)
        check(scan["total"]["files"] == 9, "总文件数应为 9")
        check(scan["total"]["distinct_figures"] == 3, "不同图应为 3（png/pdf 同 stem 去重）")
        check(scan["total"]["distinct_tables"] == 2, "不同表应为 2（tsv/csv 同 stem 去重）")
        check(scan["root_files"] == 1, "包根文件应为 1")
        check(scan["by_level"]["3.Quant"]["files"] == 3, "3.Quant 文件数应为 3")
        check(scan["by_level"]["3.Quant"]["distinct_figures"] == 1, "3.Quant 不同图应为 1")
        check(scan["by_level"]["5.Enrichment"]["distinct_figures"] == 2, "5.Enrichment 不同图应为 2")

        floor_entry = {
            "floor": {"files": 9, "distinct_figures": 3, "distinct_tables": 2},
            "required_levels": ["0.SupFile", "3.Quant", "5.Enrichment", "8.WGCNA"],
            "verified": True,
        }
        ledger = [
            {"modality": "rnaseq", "level": "0.SupFile", "sublevel": "root", "di_level": "0.SupFile",
             "our_status": "有", "notes": "核心"},
            {"modality": "rnaseq", "level": "3.Quant", "sublevel": "dist", "di_level": "3.Quant",
             "our_status": "有", "notes": "核心"},
            {"modality": "rnaseq", "level": "5.Enrichment", "sublevel": "up", "di_level": "5.Enrichment",
             "our_status": "无", "notes": "说明文件，不做"},
            {"modality": "rnaseq", "level": "8.WGCNA", "sublevel": "soft", "di_level": "8.WGCNA",
             "our_status": "有", "notes": "核心"},
        ]
        result = evaluate(scan, ledger, floor_entry, "rnaseq", ["说明文件"])
        check(result["passed"] and result["exit_code"] == 0, "达标场景应通过")
        check(result["coverage"]["required_rows"] == 3, "排除说明文件行后应有 3 个必需行")
        check(result["coverage"]["status_counts"].get("有") == 3, "全部为有应计数")
        partial_ledger = [dict(r) for r in ledger]
        partial_ledger[1]["our_status"] = "部分"
        r_partial = evaluate(scan, partial_ledger, floor_entry, "rnaseq", ["说明文件"])
        check(not r_partial["passed"] and r_partial["exit_code"] == 2, "部分覆盖应退出码 2")
        check(r_partial["coverage"]["status_counts"].get("部分") == 1, "部分覆盖应计数")

        # below floor -> exit 2
        low = dict(floor_entry)
        low["floor"] = {"files": 10, "distinct_figures": 3, "distinct_tables": 2}
        r_low = evaluate(scan, ledger, low, "rnaseq", ["上游"])
        check(not r_low["passed"] and r_low["exit_code"] == 2, "低于地板应退出码 2")

        # missing required level -> exit 2
        missing = dict(floor_entry)
        missing["required_levels"] = ["9.Missing"]
        r_miss = evaluate(scan, ledger, missing, "rnaseq", ["上游"])
        check(not r_miss["passed"] and r_miss["exit_code"] == 2, "必需目录缺失应退出码 2")

        # coverage gap -> exit 2
        ledger_gap = [dict(r) for r in ledger]
        ledger_gap[0]["our_status"] = "无"
        r_gap = evaluate(scan, ledger_gap, floor_entry, "rnaseq", ["上游"])
        check(not r_gap["passed"] and r_gap["exit_code"] == 2, "覆盖缺口应退出码 2")
        check(r_gap["coverage"]["gaps"][0]["level"] == "0.SupFile", "缺口应指向 0.SupFile")

        # CLI smoke on synthetic files
        floor_path = base / "floors.json"
        floor_path.write_text(json.dumps({
            "excluded_note_markers": ["说明文件"],
            "rnaseq": {"display_name": "bulk RNA-seq", "floor": floor_entry["floor"],
                        "required_levels": floor_entry["required_levels"], "verified": True},
        }, ensure_ascii=False), encoding="utf-8")
        ledger_path = base / "rnaseq.csv"
        with ledger_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=LEDGER_COLUMNS)
            writer.writeheader()
            for row in ledger:
                writer.writerow({c: row.get(c, "") for c in LEDGER_COLUMNS})
        out_json = base / "out.json"
        rc = main(["--modality", "rnaseq", "--package", str(pkg),
                   "--ledger", str(ledger_path), "--floor-file", str(floor_path),
                   "--json", str(out_json)])
        check(rc == 0, f"CLI 达标场景应返回 0，实得 {rc}")
        payload = json.loads(out_json.read_text(encoding="utf-8"))
        check(payload["passed"] is True, "JSON passed 应为 true")
        check(payload["stats"]["total"]["files"] == 9, "JSON 文件数应为 9")

    print(f"parity_check self-test: OK ({checks} checks)")
    return 0


def _resolve_default(value: str | None, default_rel: str) -> Path:
    if value:
        return Path(value)
    return REPO_ROOT / default_rel


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="诺禾对照账本与当量地板检查器")
    parser.add_argument("--modality", choices=MODALITIES, help="模态")
    parser.add_argument("--package", help="待检查的交付包目录")
    parser.add_argument("--ledger", help="账本 CSV（默认 docs/parity/<modality>.csv）")
    parser.add_argument("--floor-file", help="地板 JSON（默认 docs/parity/floors.json）")
    parser.add_argument("--json", dest="json_out", help="把结果写入 JSON 文件")
    parser.add_argument("--self-test", action="store_true", help="运行内置快速自测")
    args = parser.parse_args(argv)

    if args.self_test:
        try:
            return run_self_test()
        except AssertionError as exc:
            print(f"parity_check self-test: FAIL - {exc}")
            return 1

    if not args.modality or not args.package:
        parser.error("非自测模式必须提供 --modality 与 --package")

    ledger_path = _resolve_default(args.ledger, f"docs/parity/{args.modality}.csv")
    floor_path = _resolve_default(args.floor_file, "docs/parity/floors.json")
    try:
        scan = scan_package(args.package)
    except FileNotFoundError as exc:
        print(f"parity_check: {exc}")
        return 2
    try:
        floors = load_floors(floor_path)
    except (OSError, ValueError) as exc:
        print(f"parity_check: 无法读取地板文件 {floor_path}：{exc}")
        return 2
    if args.modality not in floors:
        print(f"parity_check: 地板文件缺少模态 {args.modality}")
        return 2
    try:
        rows = load_ledger(ledger_path, args.modality)
    except (OSError, ValueError) as exc:
        print(f"parity_check: 无法读取账本 {ledger_path}：{exc}")
        return 2

    excluded = floors.get("excluded_note_markers") or []
    result = evaluate(scan, rows, floors[args.modality], args.modality, excluded)
    result["stats"] = scan
    result["ledger"] = str(ledger_path)
    result["floor_file"] = str(floor_path)

    print(format_report(result, scan, str(ledger_path), str(floor_path), len(rows)))
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return int(result["exit_code"])


if __name__ == "__main__":
    sys.exit(main())
