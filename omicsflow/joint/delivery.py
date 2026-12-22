"""Delivery helpers for the bulk + single-cell joint modality (mirrors scrna delivery)."""

from __future__ import annotations

from pathlib import Path

from ..package_contract import md5_file
from .common import JOINT_GLOSSARY, LEVEL_META, LEVELS, MODALITY, sha256_file, write_json


def make_dirs(out_root: Path) -> None:
    out_root = Path(out_root)
    for lv in LEVELS:
        (out_root / lv).mkdir(parents=True, exist_ok=True)
    (out_root / "figures").mkdir(parents=True, exist_ok=True)


def write_module_readme(level_dir: Path, level: str, files: list[tuple[str, str, str]],
                        how_zh: str, how_en: str, methods_zh: str, methods_en: str) -> None:
    zh, en = LEVEL_META.get(level, (level, level))
    lines = [f"# {level}", "", f"**中文** | {zh}", "", f"**English** | {en}", "",
             "## 这个模块回答什么问题 / What question does this module answer", "",
             f"- 中文：{zh}", f"- English: {en}", "",
             "## 文件清单 / Files", "", "| 文件 | 说明（中文） | Description (English) |", "|---|---|---|"]
    for name, dzh, den in files:
        lines.append(f"| `{name}` | {dzh} | {den} |")
    lines += ["", "## 怎么读 / How to read", "", f"- 中文：{how_zh}", f"- English: {how_en}", "",
              "## 方法与阈值 / Methods and thresholds", "", f"- 中文：{methods_zh}",
              f"- English: {methods_en}", ""]
    (Path(level_dir) / "README.md").write_text("\n".join(lines), encoding="utf-8")


def write_md5(out_root: Path) -> Path:
    out_root = Path(out_root)
    rows = []
    for p in sorted(out_root.rglob("*")):
        if p.is_file() and p.name != "MD5.txt":
            rows.append(f"{md5_file(p)}  {p.relative_to(out_root).as_posix()}")
    path = out_root / "MD5.txt"
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def write_delivery_json(out_root: Path, name: str, files: list[str],
                        extra: dict | None = None) -> Path:
    data = {
        "modality": MODALITY,
        "name": name,
        "levels": list(LEVELS),
        "files": files,
        "compat_aliases": {},
    }
    if extra:
        data.update(extra)
    path = Path(out_root) / "delivery.json"
    write_json(path, data)
    return path


def write_top_readme(out_root: Path, name: str, sections: list[dict],
                     manifest: list[dict], warnings: list[dict]) -> None:
    from ..deliver import render_delivery_browser
    render_delivery_browser(
        out_root, title=name, modality=MODALITY, figures=manifest, notes=sections,
        warnings=[{"code": w.get("code", ""), "level": w.get("level", ""),
                   "zh": w.get("zh", ""), "en": w.get("en", "")} for w in warnings],
        glossary=JOINT_GLOSSARY)
