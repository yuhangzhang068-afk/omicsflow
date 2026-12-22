#!/usr/bin/env python3
"""当量公式计算器：读取 docs/parity/items_<modality>.yaml，换算期望文件/图/表并冻结到 floors.json。

依据 P1 附录第 2 节：
  期望文件数 = Σ(base × 倍数)
  参考设计：3 组 × 6 样本（n=18）、3 个两两比较；scRNA 12 cluster × 3 样本。
  地板 = max(已知实测值, 公式值)（按文件 / 不同图 / 不同表三项分别取 max）。

用法：
  python3 scripts/floor_calc.py [--json out.json]      # 打印
  python3 scripts/floor_calc.py --write                # 写回 docs/parity/floors.json
  python3 scripts/floor_calc.py --check                # 校验 floors.json 与公式一致（不一致退出码 2）
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
PARITY_DIR = REPO_ROOT / "docs" / "parity"
MODALITIES = ("rnaseq", "amplicon", "metabolomics", "scrna", "spatial", "multi_omics")
MULTIPLIER_KEYS = {
    "global": None,
    "per_sample": "samples",
    "per_group": "groups",
    "per_comparison": "pairwise_comparisons",
    "per_cluster": "clusters",
}
METRICS = ("files", "distinct_figures", "distinct_tables")


class FloorSpecError(ValueError):
    """items 注册表不符合 P1 附录第 2 节的硬约束。"""


def multiplier_value(name: str, design: dict) -> int:
    if name not in MULTIPLIER_KEYS:
        raise FloorSpecError(f"未知倍数 m：{name}")
    key = MULTIPLIER_KEYS[name]
    if key is None:
        return 1
    value = int(design.get(key) or 0)
    if value <= 0:
        raise FloorSpecError(f"参考设计缺少 {key}，无法换算 {name}")
    return value


def validate_items(data: dict, modality: str) -> list[dict]:
    if data.get("modality") != modality:
        raise FloorSpecError(f"{modality}: modality 字段不匹配")
    design = data.get("reference_design") or {}
    items = list(data.get("items") or [])
    if not items:
        raise FloorSpecError(f"{modality}: items 为空")
    min_items = int(data.get("min_items") or 0)
    if min_items and len(items) < min_items:
        raise FloorSpecError(f"{modality}: 分析项 {len(items)} < 标准下限 {min_items}")
    seen: set[str] = set()
    normalized: list[dict] = []
    for raw in items:
        item_id = str(raw.get("id") or "").strip()
        if not item_id:
            raise FloorSpecError(f"{modality}: 存在空 id 的分析项")
        if item_id in seen:
            raise FloorSpecError(f"{modality}: id 重复 {item_id}")
        seen.add(item_id)
        raw = dict(raw)
        expansion = 1
        if data.get("schema") == "omicsflow.parity.items/2":
            for key in ("feature_levels", "value_forms"):
                axis = raw.get(key)
                if (not isinstance(axis, list) or not axis or
                        any(not isinstance(x, str) or not x.strip() for x in axis) or
                        len(set(axis)) != len(axis)):
                    raise FloorSpecError(f"{modality}/{item_id}: invalid {key}")
                expansion *= len(axis)
            formats = raw.get("outputs")
            if (not isinstance(formats, list) or not formats or
                    any(x not in ("figure", "table", "doc") for x in formats) or
                    len(set(formats)) != len(formats)):
                raise FloorSpecError(f"{modality}/{item_id}: invalid outputs")
            raw.update(tool=raw.get("implementation"), base=raw.get("base_files"),
                       multiplier=raw.get("multiplicity"),
                       outputs={x+"s": 1 for x in formats})
            if not raw["multiplier"]:
                raise FloorSpecError(f"{modality}/{item_id}: missing multiplicity")
        base = raw.get("base")
        if not isinstance(base, int) or base < 4:
            raise FloorSpecError(f"{modality}/{item_id}: base 必须是 ≥4 的整数，实得 {base!r}")
        outputs = raw.get("outputs") or {}
        if not isinstance(outputs, dict):
            raise FloorSpecError(f"{modality}/{item_id}: outputs 必须是对象")
        figures = int(outputs.get("figures", 0))
        tables = int(outputs.get("tables", 0))
        docs = int(outputs.get("docs", 0))
        if figures < 0 or tables < 0 or docs < 0:
            raise FloorSpecError(f"{modality}/{item_id}: outputs 不能为负")
        expected_base = figures * 2 + tables * 2 + docs + 1  # PDF+PNG / TSV+XLSX / 文档 / 层级 README
        if base != expected_base:
            raise FloorSpecError(
                f"{modality}/{item_id}: base={base} 与输出（图 {figures} 表 {tables} 文档 {docs} + README）"
                f"应得 {expected_base} 不一致"
            )
        m_name = str(raw.get("multiplier") or "global")
        m_value = multiplier_value(m_name, design) * expansion
        if not str(raw.get("tool") or "").strip():
            raise FloorSpecError(f"{modality}/{item_id}: 缺少公认实现 tool")
        normalized.append({
            "id": item_id,
            "level": raw.get("level") or "",
            "name": raw.get("name") or "",
            "tool": raw.get("tool") or "",
            "base": base,
            "figures": figures,
            "tables": tables,
            "docs": docs,
            "multiplier": m_name,
            "m_value": m_value,
        })
    return normalized


def compute_modality(modality: str, parity_dir: Path | None = None) -> dict:
    pdir = parity_dir or PARITY_DIR
    path = pdir / f"items_{modality}.yaml"
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    items = validate_items(data, modality)
    formula = {"files": 0, "distinct_figures": 0, "distinct_tables": 0}
    for item in items:
        m = item["m_value"]
        formula["files"] += item["base"] * m
        formula["distinct_figures"] += item["figures"] * m
        formula["distinct_tables"] += item["tables"] * m
    measured_raw = data.get("measured")
    measured = None
    if isinstance(measured_raw, dict):
        measured = {k: int(measured_raw[k]) for k in METRICS if measured_raw.get(k) is not None}
    floor = {}
    for key in METRICS:
        measured_value = (measured or {}).get(key, 0)
        floor[key] = max(int(measured_value), int(formula[key]))
    return {
        "modality": modality,
        "display_name": data.get("display_name") or modality,
        "items_file": f"docs/parity/items_{modality}.yaml",
        "analysis_items": len(items),
        "min_items": int(data.get("min_items") or 0),
        "formula": formula,
        "measured": measured,
        "measured_source": (measured_raw or {}).get("source") if isinstance(measured_raw, dict) else None,
        "floor": floor,
    }


def compute_all(parity_dir: Path | None = None) -> dict:
    return {m: compute_modality(m, parity_dir) for m in MODALITIES}


def apply_to_floors(floors: dict, computed: dict) -> dict:
    updated = json.loads(json.dumps(floors))
    updated["updated"] = "2026-12-19"
    updated["schema"] = "omicsflow.parity.floors/2"
    if "excluded_note_markers" in updated:
        # 新标准：1.QC/2.Mapping/6.AS/7.SNP 等湿实验上游也必须做；只保留说明文件等非分析层级排除。
        updated["excluded_note_markers"] = [
            m for m in updated["excluded_note_markers"] if m not in {"上游"}
        ]
    for modality, comp in computed.items():
        entry = updated.setdefault(modality, {})
        entry["display_name"] = comp["display_name"]
        for key, value in comp["floor"].items():
            if value < entry.get("floor", {}).get(key, 0):
                raise FloorSpecError(f"{modality}: refusing to lower {key}")
        entry["review_status"] = "pending-independent-review"
        entry["floor"] = comp["floor"]
        entry["formula"] = comp["formula"]
        entry["formula_basis"] = {
            "items_file": comp["items_file"],
            "analysis_items": comp["analysis_items"],
            "min_items": comp["min_items"],
            "reference_design": "3 组 × 6 样本（n=18）、3 个两两比较；scRNA 12 cluster × 3 样本",
        }
        entry["measured_floor"] = comp["measured"]
        entry["measured_source"] = comp["measured_source"]
        entry["verified"] = bool(entry.get("verified") and comp["measured"])
        entry["unverified"] = [] if comp["measured"] else [
            "无本机实测交付；地板取附录第 2 节公式值，待取得厂商实物后按实测上调"
        ]
        parts = [f"公式值 files={comp['formula']['files']} / figs={comp['formula']['distinct_figures']} / "
                 f"tables={comp['formula']['distinct_tables']}（{comp['analysis_items']} 分析项，"
                 f"items 注册表 {comp['items_file']}）"]
        if comp["measured"]:
            m = comp["measured"]
            parts.append(f"标准下限 files={m.get('files', 0)} / figs={m.get('distinct_figures', 0)} / "
                         f"tables={m.get('distinct_tables', 0)}（{comp['measured_source']}）")
        parts.append("地板 = max(实测, 公式) 逐项取大")
        entry["calculation"] = "；".join(parts)
        entry["items_registry"] = comp["items_file"]
        entry["analysis_items"] = comp["analysis_items"]
    return updated


def _format(computed: dict) -> str:
    lines = []
    for modality, comp in computed.items():
        f = comp["formula"]
        fl = comp["floor"]
        lines.append(
            f"{modality}: 分析项 {comp['analysis_items']} | 公式 files={f['files']} figs={f['distinct_figures']} "
            f"tables={f['distinct_tables']} | 地板 files={fl['files']} figs={fl['distinct_figures']} "
            f"tables={fl['distinct_tables']}"
        )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="当量公式计算器（P1 附录第 2 节）")
    parser.add_argument("--parity-dir", help="parity 目录（默认 docs/parity）")
    parser.add_argument("--modality", choices=MODALITIES, help="仅计算一个模态（默认全部六个）")
    parser.add_argument("--floors-file", help="floors.json（默认 <parity-dir>/floors.json）")
    parser.add_argument("--write", action="store_true", help="把公式与地板写回 floors.json")
    parser.add_argument("--check", action="store_true", help="只校验 floors.json 是否与公式一致")
    parser.add_argument("--json", dest="json_out", help="把计算结果写入 JSON")
    args = parser.parse_args(argv)

    pdir = Path(args.parity_dir) if args.parity_dir else PARITY_DIR
    fpath = Path(args.floors_file) if args.floors_file else pdir / "floors.json"
    try:
        if args.modality:
            computed = {args.modality: compute_modality(args.modality, pdir)}
        else:
            computed = compute_all(pdir)
    except (OSError, FloorSpecError, yaml.YAMLError) as exc:
        print(f"floor_calc: FAIL - {exc}")
        return 2

    print(_format(computed))
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(computed, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    if args.check:
        try:
            floors = json.loads(fpath.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            print(f"floor_calc: FAIL - 无法读取 {fpath}：{exc}")
            return 2
        problems = []
        for modality, comp in computed.items():
            entry = floors.get(modality) or {}
            if entry.get("floor") != comp["floor"]:
                problems.append(f"{modality}: floor {entry.get('floor')} != 公式/实测 {comp['floor']}")
            if entry.get("formula") != comp["formula"]:
                problems.append(f"{modality}: formula {entry.get('formula')} != {comp['formula']}")
            if int(entry.get("analysis_items") or 0) != comp["analysis_items"]:
                problems.append(f"{modality}: analysis_items 不一致")
        if problems:
            print("floor_calc check: FAIL - " + "；".join(problems))
            return 2
        print(f"floor_calc check: OK ({len(computed)} modalities)")
        return 0

    if args.write:
        floors = json.loads(fpath.read_text(encoding="utf-8"))
        try:
            updated = apply_to_floors(floors, computed)
        except FloorSpecError as exc:
            print(f"floor_calc: FAIL - {exc}")
            return 2
        fpath.write_text(json.dumps(updated, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(f"floor_calc: wrote {fpath}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
