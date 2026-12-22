"""Delivery skeleton for the scrna modality: numbered directories, README.md, 00.ReadMe.html,
MD5.txt and result_tree.html. Wording is bilingual (zh + en) in every module README.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

from ..package_contract import md5_file
from .common import LEVEL_META, MODALITY, sha256_file, write_json


def make_dirs(out_root: Path, levels: list[str]) -> None:
    for lv in levels:
        (out_root / lv).mkdir(parents=True, exist_ok=True)
    (out_root / "figures").mkdir(parents=True, exist_ok=True)
    (out_root / "98.SupFile").mkdir(parents=True, exist_ok=True)
    (out_root / "99.Report").mkdir(parents=True, exist_ok=True)


def write_module_readme(level_dir: Path, level: str, files: list[tuple[str, str, str]],
                        how_zh: str, how_en: str, methods_zh: str, methods_en: str) -> None:
    zh, en = LEVEL_META.get(level, ("", ""))
    lines = [f"# {level}", "", f"**中文** | {zh}", "", f"**English** | {en}", "",
             "## 这个模块回答什么问题 / What question does this module answer", "",
             f"- 中文：{zh}", f"- English: {en}", "",
             "## 文件清单 / Files", "", "| 文件 | 说明（中文） | Description (English) |", "|---|---|---|"]
    for name, dzh, den in files:
        lines.append(f"| `{name}` | {dzh} | {den} |")
    lines += ["", "## 怎么读 / How to read", "", f"- 中文：{how_zh}", f"- English: {how_en}", "",
              "## 方法与阈值 / Methods and thresholds", "", f"- 中文：{methods_zh}",
              f"- English: {methods_en}", ""]
    (level_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")


SCRNA_GLOSSARY = [
    ["HVG", "高变基因：在细胞间变异最大的基因，用于降维。", "Highly variable genes used for dimensionality reduction."],
    ["Leiden", "基于图模块度的聚类算法；分辨率越高簇越多。", "Graph modularity clustering; higher resolution yields more clusters."],
    ["ARI", "调整兰德指数：两套聚类标签的一致性，1 为完全一致。", "Adjusted Rand Index: agreement of two clusterings, 1 = identical."],
    ["伪批量 pseudobulk", "把每个样本×细胞类型的细胞计数相加，作为一个带重复的样本来做差异检验。", "Summing counts per sample x cell type to test DE with biological replicates."],
    ["置信度 confidence", "簇水平标志基因面板得分的相对置信度 top/(top+runner-up)；<0.60 或 margin<0.05 标为未注释。", "Cluster-level relative confidence top/(top+runner-up) of marker panel scores; <0.60 or margin <0.05 is unannotated."],
    ["探索性 exploratory", "轨迹、拟时序、细胞通讯等仅作提示，不作为结论。", "Trajectory/pseudotime/communication are hints only, not conclusions."],
]


def write_top_readme(out_root: Path, name: str, sections: list[dict], manifest: list[dict],
                     warnings: list[dict]) -> None:
    """00.ReadMe.html: offline delivery browser (shared renderer), guide + figure index."""
    from ..deliver import render_delivery_browser
    render_delivery_browser(
        out_root, title=name, modality="scrna", figures=manifest,
        notes=sections,
        warnings=[{"code": w.get("code", ""), "level": w.get("level", ""),
                   "zh": w.get("zh", ""), "en": w.get("en", "")} for w in warnings],
        glossary=SCRNA_GLOSSARY)


def write_md5(out_root: Path) -> Path:
    rows = []
    for p in sorted(out_root.rglob("*")):
        if p.is_file() and p.name != "MD5.txt":
            rows.append(f"{md5_file(p)}  {p.relative_to(out_root).as_posix()}")
    path = out_root / "MD5.txt"
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def write_result_tree(out_root: Path) -> Path:
    """Regenerate the offline browser if missing; keep the guide written by write_top_readme."""
    from ..deliver import render_delivery_browser, _read_figures_manifest
    tree = out_root / "result_tree.html"
    if not tree.is_file():
        render_delivery_browser(out_root, title=out_root.name, modality="scrna",
                                figures=_read_figures_manifest(out_root),
                                glossary=SCRNA_GLOSSARY)
    return tree


def write_delivery_json(out_root: Path, name: str, levels: list[str], files: list[str],
                        extra: dict | None = None) -> Path:
    data = {
        "modality": MODALITY,
        "name": name,
        "levels": levels,
        "files": files,
        "compat_aliases": {},
    }
    if extra:
        data.update(extra)
    return write_json(out_root / "delivery.json", data) or (out_root / "delivery.json")