"""Canonical figure theme ``omicsflow_plate`` (T8-A5).

R 与 Python 双端读取同一份配置 ``docs/design/theme/omicsflow_plate.json``：
分类色板（≤8 色、固定顺序、色盲友好）、唯一连续色板、唯一发散色板、字号阶、
线宽、点大小、网格/坐标轴规则、面板字母、图例位置、图注模板、统一尺寸与 dpi。

本模块是 Python 侧的读取与应用层：

* :func:`load_theme` 读取并缓存 JSON 配置；
* :func:`apply_rcparams` 把字号/颜色/线宽/网格等写入 matplotlib rcParams，并把
  随仓库分发的字体注册进 matplotlib；
* :func:`categorical` / :func:`continuous_cmap` / :func:`diverging_cmap` 等
  提供各绘图模块共用的取色与 cmap 入口。

R 侧的对等实现在 ``scripts/theme/omicsflow_plate.R``，同样读取这份 JSON，
不允许两端各写一套色板、字号或 cmap。
"""

from __future__ import annotations

import copy
import json
import os
from functools import lru_cache
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parent.parent
_THEME_JSON = _REPO_ROOT / "docs" / "design" / "theme" / "omicsflow_plate.json"
_FONT_DIR = _REPO_ROOT / "assets" / "fonts"


def repo_root() -> Path:
    """仓库根目录（含 ``docs/design/theme`` 与 ``assets/fonts``）。"""
    return _REPO_ROOT


def theme_path() -> Path:
    """主题 JSON 的仓库内绝对路径。"""
    return _THEME_JSON


JOURNAL_PALETTES: dict[str, list[str]] = {
    # ggsci NPG / Lancet / JAMA palettes (categorical, fixed order; journal-specific colour schemes).
    "npg": ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000"],
    "lancet": ["#00468B", "#ED0000", "#42B6ED", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6"],
    "jama": ["#374E55", "#DF8F44", "#00A1D5", "#B24745", "#79AF97", "#6A6599", "#80796B", "#2F4F4F"],
}
_PALETTE_ALIASES = {"default": "default", "omicsflow": "default", "omicsflow_plate": "default",
                    "npg": "npg", "nature": "npg", "lancet": "lancet", "jama": "jama"}


def active_palette() -> str:
    """Return the active journal palette name from ``OMICSFLOW_PALETTE`` (default 'default')."""
    raw = os.environ.get("OMICSFLOW_PALETTE", "default").strip().lower()
    return _PALETTE_ALIASES.get(raw, "default")


@lru_cache(maxsize=1)
def _load_base_theme() -> dict[str, Any]:
    return json.loads(_THEME_JSON.read_text(encoding="utf-8"))


def load_theme(palette: str | None = None) -> dict[str, Any]:
    """读取主题配置 JSON，并按需叠加期刊分类色板（NPG/Lancet/JAMA）。"""
    name = _PALETTE_ALIASES.get((palette or active_palette()).strip().lower(), "default")
    if name == "default":
        return _load_base_theme()
    theme = copy.deepcopy(_load_base_theme())
    theme["colors"]["categorical"] = list(JOURNAL_PALETTES[name])
    theme["palette"] = name
    return theme


def _font_path(rel: str) -> Path:
    return _REPO_ROOT / rel


def bundled_font_files() -> list[Path]:
    """随仓库分发的字体文件（按 latin/cjk 顺序），供两端注册使用。"""
    theme = load_theme()
    files: list[Path] = []
    for block in (theme["fonts"]["latin"], theme["fonts"]["cjk"]):
        for rel in block["files"].values():
            path = _font_path(rel)
            if path.is_file():
                files.append(path)
    return files


def _register_fonts() -> None:
    """把随仓库分发的字体注册进 matplotlib（幂等：重复 addfont 不报错）。"""
    from matplotlib import font_manager

    for path in bundled_font_files():
        try:
            font_manager.fontManager.addfont(str(path))
        except Exception:  # noqa: BLE001 - 字体不可用时退回系统字体链
            continue


def _installed_families(chain: list[str]) -> list[str]:
    """回退链中本机实际存在的字体。

    链里缺失的字体名会让 matplotlib 在每次绘制文字时打印一条 findfont 警告
    （Linux CI 上日志因此超过 100 MB）；去掉缺失项不改变实际选用的字形。
    """
    from matplotlib import font_manager

    names = {font.name for font in font_manager.fontManager.ttflist}
    return [name for name in chain if name in names] or ["DejaVu Sans"]


def apply_rcparams(plt: Any = None) -> dict[str, Any]:
    """把主题写入 matplotlib rcParams（幂等）。

    每次新建图前调用；配置全部来自 JSON，不在代码里硬编码色板/字号。
    """
    theme = load_theme()
    if plt is None:
        import matplotlib.pyplot as plt  # noqa: PLC0415

    _register_fonts()

    ts = theme["type_scale"]
    colors = theme["colors"]
    line = theme["line"]
    axes = theme["axes"]
    figure = theme["figure"]
    chain = _installed_families(theme["fonts"]["fallback_chain"])

    plt.rcParams.update({
        "font.family": chain,
        "font.size": ts["base"],
        "axes.titlesize": ts["title"],
        "axes.labelsize": ts["axis_label"],
        "xtick.labelsize": ts["tick"],
        "ytick.labelsize": ts["tick"],
        "legend.fontsize": ts["legend"],
        "axes.edgecolor": colors["spine"],
        "axes.linewidth": line["axis"],
        "axes.labelcolor": colors["ink"],
        "axes.titlecolor": colors["ink"],
        "xtick.color": colors["ink"],
        "ytick.color": colors["ink"],
        "text.color": colors["ink"],
        "axes.facecolor": colors["background"],
        "figure.facecolor": colors["background"],
        "savefig.facecolor": colors["background"],
        "axes.spines.top": axes["spines_top"],
        "axes.spines.right": axes["spines_right"],
        "legend.frameon": theme["legend"]["frame"],
        "grid.color": colors["grid"],
        "grid.linewidth": line["grid"],
        "figure.dpi": figure["dpi"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    return theme


def categorical(index: int) -> str:
    """按固定顺序取分类色（序号循环，色盲友好 ≤8 色）。"""
    palette = load_theme()["colors"]["categorical"]
    return palette[index % len(palette)]


def categorical_palette() -> list[str]:
    """分类色板（固定顺序，副本，避免调用方改动配置）。"""
    return list(load_theme()["colors"]["categorical"])


def color(name: str) -> str:
    """取语义色：up / down / neutral / ink / muted / grid / spine / background。"""
    return load_theme()["colors"][name]


def up_color() -> str:
    return load_theme()["colors"]["up"]


def down_color() -> str:
    return load_theme()["colors"]["down"]


def neutral_color() -> str:
    return load_theme()["colors"]["neutral"]


_CMAP_CACHE: dict[tuple[str, str], Any] = {}


def categorical_listed_cmap() -> Any:
    """分类色板的 ListedColormap（离散类别着色，序号循环；随当前期刊色板切换）。"""
    from matplotlib.colors import ListedColormap

    key = (active_palette(), "cat")
    if key not in _CMAP_CACHE:
        _CMAP_CACHE[key] = ListedColormap(categorical_palette())
    return _CMAP_CACHE[key]


def continuous_cmap() -> Any:
    """唯一连续色板（米白 -> 砖红），全模态统一。"""
    from matplotlib.colors import LinearSegmentedColormap

    key = (active_palette(), "seq")
    if key not in _CMAP_CACHE:
        _CMAP_CACHE[key] = LinearSegmentedColormap.from_list("plate_seq", load_theme()["colors"]["continuous"]["stops"])
    return _CMAP_CACHE[key]


def diverging_cmap() -> Any:
    """唯一发散色板（蓝 -> 纸白 -> 红），全模态统一。"""
    from matplotlib.colors import LinearSegmentedColormap

    key = (active_palette(), "div")
    if key not in _CMAP_CACHE:
        _CMAP_CACHE[key] = LinearSegmentedColormap.from_list("plate_div", load_theme()["colors"]["diverging"]["stops"])
    return _CMAP_CACHE[key]


def type_scale(name: str) -> float:
    return float(load_theme()["type_scale"][name])


def line_width(name: str) -> float:
    return float(load_theme()["line"][name])


def marker(name: str) -> float:
    return float(load_theme()["markers"][name])


def figure_spec() -> dict[str, Any]:
    return dict(load_theme()["figure"])


def panel_letter(index: int) -> str:
    """面板字母 A/B/C…（多面板图左上角标注）。"""
    letters = load_theme()["panel"]["letters"]
    return letters[index % len(letters)]


def render_caption(title: str, method: str = "", how_to_read: str = "",
                   data_file: str = "") -> dict[str, str]:
    """按统一图注模板组装图注（标题 / 方法 / 如何阅读 / 数据文件）。"""
    tpl = load_theme()["caption_template"]
    return {
        "title": tpl["title"].format(title=title),
        "method": tpl["method"].format(method=method) if method else "",
        "how_to_read": tpl["how_to_read"].format(how_to_read=how_to_read) if how_to_read else "",
        "data_file": tpl["data_file"].format(data_file=data_file) if data_file else "",
    }
