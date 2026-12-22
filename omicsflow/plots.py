"""Figures for the differential step (matplotlib only, Agg backend, no seaborn).

Text is Chinese when matplotlib can find a CJK font on the machine, otherwise English - a
missing glyph would render as an empty box, which is worse than an English axis label. The
palette is the Okabe-Ito colour-blind-safe set.

Every figure is written as PNG (``FIGURE_DPI`` = 320 dpi, >= 300 dpi for print) together with a
vector PDF of the same canvas, so the report can embed the raster and the client can typeset
the vector original. :func:`build_rnaseq_figures` renders the full T5 first-tier RNA-seq figure
set and writes ``figures_manifest.json`` (id, file_png, file_pdf, title, caption_zh,
how_to_read_zh, n, test); every number in a caption is computed from the same tables that were
drawn.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import Circle, Patch  # noqa: E402

from . import theme

# 分类色板/语义色全部来自 omicsflow_plate 主题配置（R 端读取同一 JSON）。
OKABE_ITO = theme.categorical_palette()
UP, DOWN, NEUTRAL = theme.up_color(), theme.down_color(), theme.neutral_color()
# Room between the data and the axes, so that point labels near the edge are not cut off.
AXIS_MARGIN = float(theme.load_theme()["axes"]["axis_margin"])

CJK_CANDIDATES = ["Noto Sans SC", "PingFang SC", "Heiti SC", "Noto Sans CJK SC",
                  "Source Han Sans SC", "Microsoft YaHei", "WenQuanYi Micro Hei", "SimHei",
                  "Arial Unicode MS", "Songti SC"]

_FONT_CACHE: str | None = None
_FONT_CHECKED = False


def _font_supports_cjk(name: str) -> bool:
    """True when matplotlib can actually load ``name`` and the font has the glyphs we use."""
    from matplotlib.ft2font import FT2Font

    try:
        path = font_manager.findfont(font_manager.FontProperties(family=name), fallback_to_default=False)
        font = FT2Font(path)
    except Exception:  # noqa: BLE001 - a font that cannot be loaded is simply not a candidate
        return False
    return all(font.get_char_index(ord(char)) != 0 for char in "主成分分析显著基因")


def configure_fonts() -> str | None:
    """Apply the omicsflow_plate font stack; return a CJK-capable family name, or None.

    The bundled Noto Sans SC / IBM Plex Sans are registered through :mod:`omicsflow.theme`;
    the fallback chain is in the theme JSON. Each candidate is still loaded and checked for
    the glyphs the figures use, because a family listed by name may not open in matplotlib.
    """
    global _FONT_CACHE, _FONT_CHECKED
    theme.apply_rcparams(plt)
    if _FONT_CHECKED:
        return _FONT_CACHE
    chosen = None
    for name in CJK_CANDIDATES:
        if _font_supports_cjk(name):
            chosen = name
            break
    plt.rcParams["axes.unicode_minus"] = False
    _FONT_CACHE, _FONT_CHECKED = chosen, True
    return chosen


def _text(zh: str, en: str) -> str:
    return zh if configure_fonts() else en


FIGURE_DPI = int(theme.figure_spec()["dpi"])  # 300 dpi print-grade, from theme config
LFC_THRESHOLD = 1.0
# PDF bytes carry the creation time unless it is cleared; clearing it keeps repeated runs
# byte-identical (the pre-registered reproducibility check compares output hashes).
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}


def _style() -> None:
    # before any text object is created: they copy rcParams at construction
    configure_fonts()


def _write_figure(fig, path: str | Path, adjust: dict | None = None) -> str:
    """Save one figure as PNG (>=300 dpi) and a vector PDF sidecar, then close it."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    _style()
    rect = {"left": 0.14, "bottom": 0.20, "right": 0.96, "top": 0.88}
    if adjust:
        rect.update(adjust)
    fig.subplots_adjust(**rect)
    # fixed canvas (no tight bbox): tight-bbox rasterisation can shift a heatmap by 1 px
    # between processes, breaking the pre-registered byte-level reproducibility check
    fig.savefig(path, dpi=FIGURE_DPI, facecolor="white")
    if path.suffix.lower() == ".png":
        fig.savefig(path.with_suffix(".pdf"), facecolor="white", metadata=PDF_METADATA)
    plt.close(fig)
    return str(path)


def _save(fig, path: str | Path, adjust: dict | None = None) -> str:
    return _write_figure(fig, path, adjust=adjust)


def _pdf_of(path: str | Path) -> str:
    return str(Path(path).with_suffix(".pdf"))


def _label_of(row) -> str:
    """Gene symbol for a result row, falling back to the gene id when the symbol is missing."""
    name = row.get("gene_name")
    if name is not None and not pd.isna(name) and str(name).strip() not in ("", "nan", "None"):
        return str(name).strip()
    gene_id = row.get("gene_id")
    if gene_id is not None and not pd.isna(gene_id) and str(gene_id).strip():
        return str(gene_id).strip()
    return str(row.name)


def _group_levels(groups: pd.Series, level_order: list[str] | None = None) -> list[str]:
    levels = [str(level) for level in (level_order or [])]
    levels += [level for level in sorted(groups.dropna().astype(str).unique()) if level not in levels]
    return levels


def _short_term(term: str) -> str:
    name = str(term)
    for prefix in ("HALLMARK_", "GOBP_", "GOMF_", "GOCC_", "KEGG_"):
        if name.startswith(prefix):
            name = name[len(prefix):]
            break
    return name.replace("_", " ").title()


def pca_plot(vst: pd.DataFrame, groups: pd.Series, path: str | Path) -> str:
    """PCA of the VST counts. ``vst`` is samples x genes, ``groups`` is indexed by sample."""
    _style()
    from sklearn.decomposition import PCA

    # full SVD is deterministic across runs (randomised solver can flip component signs)
    pca = PCA(n_components=2, svd_solver="full")
    coords = pca.fit_transform(vst.to_numpy(dtype=float))
    explained = pca.explained_variance_ratio_ * 100

    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    for index, level in enumerate(sorted(groups.dropna().astype(str).unique())):
        mask = (groups.astype(str) == level).to_numpy()
        ax.scatter(coords[mask, 0], coords[mask, 1], s=70, label=str(level),
                   color=OKABE_ITO[index % len(OKABE_ITO)], edgecolor="white", linewidth=0.8)
    # the sample labels are drawn to the right of / above each point; without extra room the
    # labels of the outermost samples are cut off by the axes (seen on the 12-sample scale run)
    ax.margins(AXIS_MARGIN)
    for sample, (x, y) in zip(vst.index, coords):
        ax.annotate(str(sample), (x, y), textcoords="offset points", xytext=(6, 4), fontsize=7,
                    color=theme.color("ink"))
    ax.set_xlabel(f"PC1 ({explained[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({explained[1]:.1f}%)")
    ax.set_title(_text("主成分分析（VST 变换后的计数）", "PCA (VST counts)"))
    ax.legend(title=_text("分组", "group"), frameon=False, fontsize=8)
    ax.grid(alpha=0.25, linewidth=0.6)
    return _save(fig, path, adjust={"left": 0.12, "bottom": 0.14, "right": 0.97, "top": 0.90})


def sample_distance_plot(vst: pd.DataFrame, path: str | Path) -> str:
    """Euclidean distance between samples on the VST counts."""
    _style()
    from scipy.spatial.distance import pdist, squareform

    matrix = squareform(pdist(vst.to_numpy(dtype=float), metric="euclidean"))
    labels = [str(s) for s in vst.index]

    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    image = ax.imshow(matrix, cmap=theme.continuous_cmap(), interpolation="nearest")
    ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    if len(labels) <= 12:
        # The cell colour decides the text colour: black on the dark end of the colormap is
        # unreadable (the diagonal of a distance matrix is 0, i.e. the darkest cell).
        norm = matplotlib.colors.Normalize(vmin=float(matrix.min()), vmax=float(matrix.max()))
        cmap = image.get_cmap()
        for i in range(len(labels)):
            for j in range(len(labels)):
                value = matrix[i, j]
                red, green, blue, _ = cmap(norm(value))
                luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
                ax.text(j, i, f"{value:.0f}", ha="center", va="center", fontsize=7,
                        color=theme.color("ink") if luminance > 0.5 else "#ffffff")
    fig.colorbar(image, ax=ax, shrink=0.8,
                 label=_text("欧氏距离", "Euclidean distance"))
    ax.set_title(_text("样本间距离（VST 变换后的计数）", "Sample distance (VST counts)"))
    return _save(fig, path, adjust={"left": 0.14, "bottom": 0.22, "right": 0.92, "top": 0.90})


def _significant(results: pd.DataFrame, alpha: float, lfc_threshold: float) -> pd.Series:
    padj = results["padj"].fillna(1.0)
    lfc = results["log2FoldChange"].fillna(0.0)
    return (padj < alpha) & (lfc.abs() >= lfc_threshold)


def _volcano_classes(results: pd.DataFrame, alpha: float, lfc_threshold: float) -> dict:
    """Split a result table into the five visual classes of the double-threshold encoding."""
    frame = results.dropna(subset=["log2FoldChange", "padj"]).copy()
    frame["y"] = -np.log10(frame["padj"].clip(lower=1e-300))
    padj_sig = frame["padj"] < alpha
    fc_pass = frame["log2FoldChange"].abs() >= lfc_threshold
    return {
        "frame": frame,
        "neutral": ~padj_sig,
        "up_both": padj_sig & fc_pass & (frame["log2FoldChange"] > 0),
        "down_both": padj_sig & fc_pass & (frame["log2FoldChange"] < 0),
        "up_padj": padj_sig & ~fc_pass & (frame["log2FoldChange"] > 0),
        "down_padj": padj_sig & ~fc_pass & (frame["log2FoldChange"] < 0),
    }


def _draw_threshold_classes(ax, classes: dict, x_of: pd.Series, y_of: pd.Series,
                            alpha: float, lfc_threshold: float) -> None:
    """Scatter one contrast with the shared padj x fold-change encoding.

    Colour = padj class (orange up / blue down, grey not significant); fill/edge = fold change:
    filled markers pass both thresholds, open markers only padj < alpha, tiny grey points fail
    padj. Legend counts are the class sizes, so the figure and the caption agree.
    """
    frame = classes["frame"]
    neutral = classes["neutral"]
    ax.scatter(x_of[neutral], y_of[neutral], s=16, color=NEUTRAL, alpha=0.55, linewidths=0,
               label=_text(f"padj ≥ {alpha:g}（{int(neutral.sum())}）",
                           f"padj >= {alpha:g} (n={int(neutral.sum())})"))
    ax.scatter(x_of[classes["down_both"]], y_of[classes["down_both"]], s=28, color=DOWN,
               edgecolor="white", linewidth=0.4,
               label=_text(f"padj < {alpha:g} 且 log2FC ≤ -{lfc_threshold:g}（{int(classes['down_both'].sum())}）",
                           f"padj < {alpha:g} & log2FC <= -{lfc_threshold:g} (n={int(classes['down_both'].sum())})"))
    ax.scatter(x_of[classes["up_both"]], y_of[classes["up_both"]], s=28, color=UP,
               edgecolor="white", linewidth=0.4,
               label=_text(f"padj < {alpha:g} 且 log2FC ≥ {lfc_threshold:g}（{int(classes['up_both'].sum())}）",
                           f"padj < {alpha:g} & log2FC >= {lfc_threshold:g} (n={int(classes['up_both'].sum())})"))
    ax.scatter(x_of[classes["down_padj"]], y_of[classes["down_padj"]], s=24, facecolors="none",
               edgecolors=DOWN, linewidths=1.0,
               label=_text(f"仅 padj < {alpha:g}，下调、|log2FC| < {lfc_threshold:g}（{int(classes['down_padj'].sum())}）",
                           f"padj < {alpha:g} only, down, |log2FC| < {lfc_threshold:g} (n={int(classes['down_padj'].sum())})"))
    ax.scatter(x_of[classes["up_padj"]], y_of[classes["up_padj"]], s=24, facecolors="none",
               edgecolors=UP, linewidths=1.0,
               label=_text(f"仅 padj < {alpha:g}，上调、|log2FC| < {lfc_threshold:g}（{int(classes['up_padj'].sum())}）",
                           f"padj < {alpha:g} only, up, |log2FC| < {lfc_threshold:g} (n={int(classes['up_padj'].sum())})"))
    del frame


def _label_top_by_padj(ax, frame: pd.DataFrame, xs: pd.Series, ys: pd.Series, alpha: float,
                       n_labels: int = 10) -> list[str]:
    """Label the ``n_labels`` genes with the smallest padj; colour matches their class."""
    top = frame.dropna(subset=["padj"]).nsmallest(n_labels, "padj")
    labels = []
    anchor_x, anchor_y = [], []
    for index, row in top.iterrows():
        lfc = float(row["log2FoldChange"])
        padj = float(row["padj"])
        colour = theme.color("ink") if padj >= alpha else (DOWN if lfc < 0 else UP)
        anchor_x.append(float(xs.loc[index]))
        anchor_y.append(float(ys.loc[index]))
        labels.append(ax.text(float(xs.loc[index]), float(ys.loc[index]), _label_of(row),
                              fontsize=9, fontweight="semibold", color=colour))
    if labels:
        from adjustText import adjust_text

        # only the labelled genes are passed as avoid-objects: on a 50k-gene table the full
        # scatter would make adjustText take minutes for ten labels (and a scatter collection's
        # window extent can come back non-finite, so the anchors are a Line2D)
        anchors, = ax.plot(anchor_x, anchor_y, "o", ms=0.1, alpha=0.0)
        adjust_text(labels, x=anchor_x, y=anchor_y, objects=[anchors], ax=ax,
                    expand=(1.12, 1.35), min_arrow_len=8, time_lim=None, iter_lim=80,
                    arrowprops=dict(arrowstyle="-", color=theme.color("muted"), lw=0.7, shrinkA=0, shrinkB=1))
    return [label.get_text() for label in labels]


def volcano_plot(results: pd.DataFrame, path: str | Path, alpha: float = 0.1,
                 lfc_threshold: float = LFC_THRESHOLD, title: str = "") -> str:
    """Volcano plot: log2 fold change against -log10 adjusted p-value.

    Colour follows the adjusted p-value (padj < alpha: up orange / down blue; otherwise grey).
    Filled markers additionally pass |log2FC| >= lfc_threshold; padj-significant genes below the
    fold-change threshold are drawn as open markers, so the two counts are visually distinct.
    The ten genes with the smallest padj are labelled, with label colour matching their class.
    """
    _style()
    classes = _volcano_classes(results, alpha, lfc_threshold)
    frame = classes["frame"]
    x_of, y_of = frame["log2FoldChange"], frame["y"]

    fig, ax = plt.subplots(figsize=(9.2, 6.2))
    _draw_threshold_classes(ax, classes, x_of, y_of, alpha, lfc_threshold)
    ax.axhline(-np.log10(alpha), color=theme.color("muted"), linestyle="--", linewidth=0.9)
    for sign in (-1, 1):
        ax.axvline(sign * lfc_threshold, color=theme.color("muted"), linestyle="--", linewidth=0.9)
    ax.margins(AXIS_MARGIN)
    _label_top_by_padj(ax, frame, x_of, y_of, alpha)

    ax.set_xlabel(_text("log2 倍数变化", "log2 fold change"))
    ax.set_ylabel(_text("-log10（校正后 P 值）", "-log10(adjusted p-value)"))
    ax.set_title(title or _text("火山图", "Volcano plot"))
    # the legend sits to the right of the axes; the right margin is left wide enough for it
    ax.legend(frameon=False, fontsize=8.5, loc="center left", bbox_to_anchor=(1.02, 0.5))
    ax.grid(alpha=0.25, linewidth=0.6)
    return _save(fig, path, adjust={"left": 0.10, "bottom": 0.13, "right": 0.66, "top": 0.91})


def ma_plot(results: pd.DataFrame, path: str | Path, alpha: float = 0.1,
            lfc_threshold: float = LFC_THRESHOLD, title: str = "") -> str:
    """MA plot with the same padj/fold-change encoding as :func:`volcano_plot`."""
    _style()
    frame = results.dropna(subset=["baseMean", "log2FoldChange"]).copy()
    frame = frame[frame["baseMean"] > 0]
    frame["x"] = np.log10(frame["baseMean"])
    padj_sig = frame["padj"].fillna(1.0) < alpha
    fc_pass = frame["log2FoldChange"].fillna(0.0).abs() >= lfc_threshold
    classes = {
        "frame": frame,
        "neutral": ~padj_sig,
        "up_both": padj_sig & fc_pass & (frame["log2FoldChange"] > 0),
        "down_both": padj_sig & fc_pass & (frame["log2FoldChange"] < 0),
        "up_padj": padj_sig & ~fc_pass & (frame["log2FoldChange"] > 0),
        "down_padj": padj_sig & ~fc_pass & (frame["log2FoldChange"] < 0),
    }
    x_of, y_of = frame["x"], frame["log2FoldChange"]

    fig, ax = plt.subplots(figsize=(9.2, 6.0))
    _draw_threshold_classes(ax, classes, x_of, y_of, alpha, lfc_threshold)
    ax.axhline(0, color=theme.color("muted"), linewidth=0.9)
    for sign in (-1, 1):
        ax.axhline(sign * lfc_threshold, color=theme.color("muted"), linestyle="--", linewidth=0.7, alpha=0.7)
    ax.margins(AXIS_MARGIN)
    _label_top_by_padj(ax, frame, x_of, y_of, alpha)

    ax.set_xlabel(_text("log10（平均标准化计数）", "log10(mean normalised count)"))
    ax.set_ylabel(_text("log2 倍数变化", "log2 fold change"))
    ax.set_title(title or _text("MA 图", "MA plot"))
    ax.legend(frameon=False, fontsize=8.5, loc="center left", bbox_to_anchor=(1.02, 0.5))
    ax.grid(alpha=0.25, linewidth=0.6)
    return _save(fig, path, adjust={"left": 0.10, "bottom": 0.13, "right": 0.66, "top": 0.91})


def _group_strip(ax_strip, colours: list, labels: list[str], n_cols: int) -> None:
    """Coloured annotation strip with the group name written inside each contiguous block."""
    ax_strip.imshow(np.array([[matplotlib.colors.to_rgb(colour) for colour in colours]]),
                    aspect="auto", extent=(0, n_cols, 0, 1), interpolation="nearest")
    ax_strip.set_xlim(0, n_cols)
    ax_strip.set_ylim(0, 1)
    ax_strip.set_xticks([])
    ax_strip.set_yticks([])
    for spine in ax_strip.spines.values():
        spine.set_visible(False)
    start = 0
    for index in range(1, n_cols + 1):
        if index == n_cols or labels[index] != labels[start]:
            red, green, blue = matplotlib.colors.to_rgb(colours[start])
            luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
            ax_strip.text((start + index) / 2, 0.5, labels[start], ha="center", va="center",
                          fontsize=8, color=theme.color("ink") if luminance > 0.5 else "#ffffff")
            start = index


def sample_correlation_heatmap(vst: pd.DataFrame, groups: pd.Series, path: str | Path,
                               level_order: list[str] | None = None, title: str = "") -> str:
    """Pairwise Pearson correlation between samples (VST counts), rows/columns clustered.

    ``vst`` is samples x genes. Ordering uses average-linkage hierarchical clustering on the
    correlation distance ``1 - r``; the group strip above the matrix shows the design groups.
    """
    _style()
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.spatial.distance import squareform

    data = vst.to_numpy(dtype=float)
    corr = np.corrcoef(data)
    corr = np.nan_to_num(corr, nan=0.0)
    n = corr.shape[0]
    if n > 1:
        distance = np.clip(1.0 - corr, 0.0, None)
        np.fill_diagonal(distance, 0.0)
        order = leaves_list(linkage(squareform(distance, checks=False), method="average"))
    else:
        order = np.arange(n)
    samples = [str(s) for s in vst.index]
    ordered = [samples[i] for i in order]
    matrix = corr[np.ix_(order, order)]

    levels = _group_levels(groups, level_order)
    rank = {level: index for index, level in enumerate(levels)}
    group_of = {sample: str(groups.get(sample, "")) for sample in ordered}
    colours = [OKABE_ITO[rank.get(group_of[s], 0) % len(OKABE_ITO)] for s in ordered]

    fig = plt.figure(figsize=(max(5.6, 0.48 * n + 2.4), max(5.0, 0.45 * n + 2.6)))
    grid = fig.add_gridspec(2, 1, height_ratios=[0.22, max(1.0, 0.45 * n)], hspace=0.03)
    ax_strip = fig.add_subplot(grid[0])
    ax = fig.add_subplot(grid[1])
    vmin = min(float(matrix.min()), 0.8)
    image = ax.imshow(matrix, cmap=theme.diverging_cmap(), vmin=vmin, vmax=1.0,
                      interpolation="nearest")
    ax.set_xticks(range(n), ordered, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(n), ordered, fontsize=8)
    if n <= 16:
        norm = matplotlib.colors.Normalize(vmin=vmin, vmax=1.0)
        cmap = image.get_cmap()
        for i in range(n):
            for j in range(n):
                red, green, blue, _ = cmap(norm(matrix[i, j]))
                luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
                ax.text(j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=7,
                        color=theme.color("ink") if luminance > 0.5 else "#ffffff")
    _group_strip(ax_strip, colours, [group_of[s] for s in ordered], n)
    ax_strip.set_title(title or _text("样本相关性热图（VST，Pearson）", "Sample correlation (VST, Pearson)"))
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(length=0)
    handles = [Patch(facecolor=OKABE_ITO[rank[level] % len(OKABE_ITO)], label=level) for level in levels]
    if handles:
        ax.legend(handles=handles, title=_text("分组", "group"), frameon=False, fontsize=8,
                  loc="center left", bbox_to_anchor=(1.02, 0.5))
    cax = fig.add_axes([0.86, 0.22, 0.025, 0.45])
    fig.colorbar(image, cax=cax, label=_text("Pearson r", "Pearson r"))
    return _write_figure(fig, path, adjust={"left": 0.13, "bottom": 0.19, "right": 0.70, "top": 0.88})


def expression_distribution_plot(vst: pd.DataFrame, groups: pd.Series, path: str | Path,
                                 level_order: list[str] | None = None, title: str = "") -> str:
    """Per-sample boxplots of the VST expression values, ordered and coloured by group."""
    _style()
    levels = _group_levels(groups, level_order)
    rank = {level: index for index, level in enumerate(levels)}
    samples = [str(s) for s in vst.index]
    group_of = {sample: str(groups.get(sample, "")) for sample in samples}
    ordered = sorted(samples, key=lambda s: (rank.get(group_of[s], len(rank)), samples.index(s)))
    data = [vst.loc[s].to_numpy(dtype=float) for s in ordered]

    fig, ax = plt.subplots(figsize=(max(6.4, 0.5 * len(ordered) + 2.0), 4.8))
    boxes = ax.boxplot(data, patch_artist=True, widths=0.62, showfliers=False,
                       medianprops=dict(color="#ffffff", linewidth=1.3),
                       whiskerprops=dict(color=theme.color("muted"), linewidth=0.7),
                       capprops=dict(color=theme.color("muted"), linewidth=0.7),
                       boxprops=dict(linewidth=0.4, edgecolor=theme.color("muted")))
    for index, patch in enumerate(boxes["boxes"]):
        colour = OKABE_ITO[rank.get(group_of[ordered[index]], 0) % len(OKABE_ITO)]
        patch.set_facecolor(colour)
        patch.set_alpha(0.75)
    ax.set_xticks(range(1, len(ordered) + 1), ordered, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel(_text("VST 表达量", "VST expression"))
    ax.set_title(title or _text("表达量分布（VST，按分组排序）", "Expression distribution (VST, by group)"))
    ax.grid(axis="y", alpha=0.25, linewidth=0.6)
    handles = [Patch(facecolor=OKABE_ITO[rank[level] % len(OKABE_ITO)], label=level) for level in levels]
    if handles:
        ax.legend(handles=handles, title=_text("分组", "group"), frameon=False, fontsize=8,
                  loc="upper left", bbox_to_anchor=(1.01, 1.0))
    return _save(fig, path, adjust={"left": 0.10, "bottom": 0.24, "right": 0.82, "top": 0.89})


def significant_matrix(vst: pd.DataFrame, results: pd.DataFrame, groups: pd.Series,
                       alpha: float = 0.1, lfc_threshold: float = LFC_THRESHOLD,
                       level_order: list[str] | None = None) -> dict | None:
    """Row z-scores of *all* genes passing padj < alpha and |log2FC| >= lfc_threshold.

    ``vst`` is genes x samples. Returns ``None`` when no gene in ``vst`` passes both thresholds.
    """
    padj = results["padj"].fillna(1.0)
    lfc = results["log2FoldChange"].fillna(0.0)
    selected = results[(padj < alpha) & (lfc.abs() >= lfc_threshold)].copy()
    if selected.empty:
        return None
    selected["gene_id"] = selected["gene_id"].astype(str)
    selected = selected[selected["gene_id"].isin(vst.index)].drop_duplicates("gene_id")
    if selected.empty:
        return None
    matrix = vst.reindex(selected["gene_id"].to_numpy()).astype(float).dropna(how="all")
    if matrix.empty:
        return None
    names = {str(gene): _label_of(row) for gene, (_, row) in
             zip(selected["gene_id"], selected.iterrows())}
    std = matrix.std(axis=1, ddof=1).replace(0.0, np.nan)
    z = matrix.sub(matrix.mean(axis=1), axis=0).div(std, axis=0).fillna(0.0)
    z.index = [names.get(str(gene), str(gene)) for gene in z.index]
    levels = _group_levels(groups, level_order)
    rank = {level: index for index, level in enumerate(levels)}
    group_of = {str(sample): str(groups.get(sample, "")) for sample in z.columns}
    order = sorted(z.columns, key=lambda s: (rank.get(group_of[str(s)], len(rank)), str(s)))
    z = z[order]
    return {"z": z, "levels": levels, "rank": rank, "group_of": group_of}


def all_significant_heatmap(vst: pd.DataFrame, results: pd.DataFrame, groups: pd.Series,
                            path: str | Path, alpha: float = 0.1,
                            lfc_threshold: float = LFC_THRESHOLD,
                            level_order: list[str] | None = None, title: str = "") -> str:
    """Clustered heatmap of every gene passing both thresholds (row z-scores, VST counts).

    Genes (rows) are clustered by Euclidean average linkage, samples (columns) by correlation
    average linkage; the group strip sits above the matrix. When no gene passes both thresholds
    an explicit empty-state panel is drawn, so the figure stays truthful instead of blank.
    """
    _style()
    from scipy.cluster.hierarchy import leaves_list, linkage

    bundle = significant_matrix(vst, results, groups, alpha=alpha, lfc_threshold=lfc_threshold,
                                level_order=level_order)
    if bundle is None:
        fig, ax = plt.subplots(figsize=(7.2, 2.4))
        ax.text(0.5, 0.5, _text(
            f"没有基因同时满足 padj < {alpha:g} 且 |log2FC| ≥ {lfc_threshold:g}",
            f"no gene passes padj < {alpha:g} and |log2FC| >= {lfc_threshold:g}"),
            ha="center", va="center", fontsize=11)
        ax.axis("off")
        ax.set_title(title or _text("双阈值差异基因聚类热图（0 个基因）", "Significant-gene heatmap (0 genes)"))
        return _save(fig, path, adjust={"left": 0.04, "bottom": 0.06, "right": 0.96, "top": 0.86})

    z = bundle["z"]
    n_rows, n_cols = z.shape
    values = z.to_numpy(dtype=float)
    if n_rows > 1:
        row_order = leaves_list(linkage(values, method="average", metric="euclidean"))
    else:
        row_order = np.arange(n_rows)
    if n_cols > 2 and n_rows > 1:
        col_dist = 1.0 - np.corrcoef(values.T)
        col_dist = np.nan_to_num(col_dist, nan=0.0)
        np.fill_diagonal(col_dist, 0.0)
        from scipy.spatial.distance import squareform
        try:
            col_order = leaves_list(linkage(squareform(np.clip(col_dist, 0.0, None), checks=False),
                                            method="average"))
        except ValueError:
            col_order = np.arange(n_cols)
    else:
        col_order = np.arange(n_cols)
    values = np.clip(values[np.ix_(row_order, col_order)], -2.5, 2.5)
    row_labels = [str(z.index[i]) for i in row_order]
    col_labels = [str(z.columns[j]) for j in col_order]
    group_labels = [bundle["group_of"][sample] for sample in col_labels]
    colours = [OKABE_ITO[bundle["rank"].get(g, 0) % len(OKABE_ITO)] for g in group_labels]

    height = max(3.4, min(20.0, 0.14 * n_rows + 1.8))
    fig = plt.figure(figsize=(max(6.0, 0.36 * n_cols + 2.6), height))
    grid = fig.add_gridspec(2, 1, height_ratios=[0.30, max(1.0, 0.14 * n_rows)], hspace=0.02)
    ax_strip = fig.add_subplot(grid[0])
    ax = fig.add_subplot(grid[1])
    image = ax.imshow(values, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5,
                      interpolation="nearest")
    ax.set_xticks(range(n_cols), col_labels, rotation=90, fontsize=7)
    if n_rows <= 60:
        ax.set_yticks(range(n_rows), row_labels, fontsize=6.5)
    else:
        ax.set_yticks([])
        ax.set_ylabel(_text(f"{n_rows} 个基因", f"{n_rows} genes"))
    _group_strip(ax_strip, colours, group_labels, n_cols)
    ax_strip.set_title(title or _text(f"双阈值差异基因聚类热图（{n_rows} 个基因，行 z 分数）",
                                      f"Significant-gene heatmap ({n_rows} genes, row z-score)"))
    cax = fig.add_axes([0.88, 0.20, 0.022, 0.55])
    fig.colorbar(image, cax=cax, label=_text("行 z 分数", "row z-score"))
    return _write_figure(fig, path, adjust={"left": 0.20 if n_rows <= 60 else 0.10,
                                            "bottom": 0.20, "right": 0.84, "top": 0.86})


def enrichment_barplot(frame: pd.DataFrame, path: str | Path, title: str = "", top: int = 15) -> str:
    """Horizontal bars for the top enriched gene sets (expects gseapy ``res2d`` columns)."""
    _style()
    data = frame.copy()
    if data.empty:
        fig, ax = plt.subplots(figsize=(6.4, 2.0))
        ax.text(0.5, 0.5, _text("没有达到阈值的基因集", "no gene set passed the threshold"),
                ha="center", va="center")
        ax.axis("off")
        return _save(fig, path)

    data = data.head(top).iloc[::-1]
    labels = [_short_term(name) for name in data["Term"]]
    values = data["NES"].astype(float).to_numpy()
    colours = [UP if value > 0 else DOWN for value in values]

    fig, ax = plt.subplots(figsize=(8.0, max(2.4, 0.42 * len(labels) + 1.5)))
    ax.barh(range(len(labels)), values, color=colours, height=0.58)
    ax.set_ylim(-0.7, len(labels) - 0.3)  # keep a single bar from filling the whole axis
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    ax.axvline(0, color=theme.color("muted"), linewidth=0.8)
    ax.set_xlabel(_text("标准化富集分数（NES）", "normalised enrichment score (NES)"))
    ax.set_title(title or _text("基因集富集", "Gene set enrichment"))
    ax.grid(axis="x", alpha=0.25, linewidth=0.6)
    return _save(fig, path, adjust={"left": 0.30, "bottom": 0.16, "right": 0.96, "top": 0.90})


def gsea_bubble_plot(frame: pd.DataFrame, path: str | Path, fdr_threshold: float = 0.25,
                     top: int = 20, title: str = "") -> str | None:
    """Bubble chart of GSEA results: NES on x, gene sets on y, size = -log10(FDR).

    The ``top`` gene sets with the smallest FDR are shown (ties broken by |NES|); bars are
    coloured by direction (orange up-regulated, blue down-regulated). Returns ``None`` when the
    frame has no plottable row.
    """
    _style()
    data = frame.copy()
    data["NES"] = pd.to_numeric(data.get("NES"), errors="coerce")
    data["FDR q-val"] = pd.to_numeric(data.get("FDR q-val"), errors="coerce").fillna(1.0)
    data = data.dropna(subset=["NES", "Term"])
    if data.empty:
        return None
    data["_abs"] = data["NES"].abs()
    chosen = data.sort_values(["FDR q-val", "_abs"], ascending=[True, False], kind="stable").head(top)
    chosen = chosen.sort_values("NES", ascending=True, kind="stable").reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(8.6, max(3.4, 0.36 * len(chosen) + 1.6)))
    y = np.arange(len(chosen))
    fdr = chosen["FDR q-val"].clip(lower=1e-10).to_numpy(dtype=float)
    sizes = 26 + 26 * np.clip(-np.log10(fdr), 0.0, 12.0)
    colours = [UP if value > 0 else DOWN for value in chosen["NES"]]
    ax.scatter(chosen["NES"], y, s=sizes, c=colours, alpha=0.85, edgecolor="white", linewidth=0.8)
    ax.axvline(0, color=theme.color("muted"), linewidth=0.8)
    ax.set_yticks(y, [_short_term(term) for term in chosen["Term"]], fontsize=8)
    ax.set_ylim(-0.7, len(chosen) - 0.3)
    ax.set_xlabel(_text("标准化富集分数（NES）", "normalised enrichment score (NES)"))
    n_sig = int((chosen["FDR q-val"] < fdr_threshold).sum())
    ax.set_title(title or _text(
        f"GSEA 富集气泡图（FDR 最小的 {len(chosen)} 条基因集，其中 FDR < {fdr_threshold:g} 的 {n_sig} 条）",
        f"GSEA bubble chart (top {len(chosen)} gene sets by FDR; {n_sig} with FDR < {fdr_threshold:g})"))
    for value, label in ((1.3, "FDR ≈ 0.05"), (2.0, "FDR = 0.01"), (3.0, "FDR = 0.001")):
        ax.scatter([], [], s=26 + 26 * value, c=theme.neutral_color(), alpha=0.85, edgecolor="white",
                   label=label)
    ax.legend(title=_text("显著性（点大小）", "significance (size)"), frameon=False, fontsize=8,
              loc="center left", bbox_to_anchor=(1.02, 0.5), labelspacing=1.3)
    ax.grid(axis="x", alpha=0.25, linewidth=0.6)
    return _save(fig, path, adjust={"left": 0.34, "bottom": 0.14, "right": 0.78, "top": 0.90})


def running_enrichment(ranking: pd.Series, genes: set[str]) -> dict | None:
    """Running enrichment score (weighted, p = 1) of ``genes`` on a descending ranking.

    Returns the running-score curve, the hit mask and the enrichment score (the extreme of the
    curve with the larger absolute value), or ``None`` when there is nothing to score.
    """
    labels = [str(gene) for gene in ranking.index]
    values = ranking.to_numpy(dtype=float)
    n = len(labels)
    hit = np.array([1.0 if gene in genes else 0.0 for gene in labels], dtype=float)
    n_hits = int(hit.sum())
    if n == 0 or n_hits == 0 or n_hits == n:
        return None
    weights = np.abs(values) * hit
    if not np.isfinite(weights).any() or weights.sum() <= 0:
        weights = hit.copy()
    p_hit = np.cumsum(weights) / weights.sum()
    p_miss = np.cumsum(1.0 - hit) / (n - n_hits)
    running = p_hit - p_miss
    peak = int(np.argmax(np.abs(running)))
    return {"running": running, "hit": hit, "values": values, "es": float(running[peak]),
            "peak": peak, "n_hits": n_hits, "n_ranked": n,
            "n_missing_from_ranking": int(len(set(genes) - set(labels)))}


def gsea_curve_plot(ranking: pd.Series, genes: set[str], path: str | Path, term: str = "",
                    nes: float | None = None, fdr: float | None = None,
                    title: str = "") -> dict | None:
    """Classic three-panel GSEA running-score plot for one gene set.

    Top: weighted running enrichment score; middle: hit positions (barcode); bottom: the ranking
    metric. Returns the curve summary (including the computed ES) or ``None`` when the gene set
    has no hit in the ranking.
    """
    _style()
    curve = running_enrichment(ranking, genes)
    if curve is None:
        return None
    running = curve["running"]
    values = curve["values"]
    ranks = np.arange(len(running))
    positive = curve["es"] >= 0
    colour = UP if positive else DOWN

    fig = plt.figure(figsize=(7.4, 5.0))
    grid = fig.add_gridspec(3, 1, height_ratios=[3.2, 0.42, 1.15], hspace=0.06)
    ax = fig.add_subplot(grid[0])
    ax_hit = fig.add_subplot(grid[1], sharex=ax)
    ax_metric = fig.add_subplot(grid[2], sharex=ax)

    ax.plot(ranks, running, color=colour, linewidth=1.6)
    ax.axhline(0, color=theme.color("muted"), linewidth=0.7)
    ax.scatter([curve["peak"]], [curve["es"]], s=30, color=colour, zorder=3, edgecolor="white")
    ax.annotate(f"ES = {curve['es']:.3f}", (curve["peak"], curve["es"]),
                textcoords="offset points",
                xytext=(8, -12 if positive else 12), fontsize=8.5, color=colour,
                fontweight="semibold")
    ax.set_ylabel(_text("运行富集分数（ES）", "Running enrichment score"))
    subtitle = _text(f"NES = {nes:.2f}，FDR = {fdr:.3g}" if nes is not None and fdr is not None else "",
                     f"NES = {nes:.2f}, FDR = {fdr:.3g}" if nes is not None and fdr is not None else "")
    heading = _short_term(term) if term else ""
    ax.set_title(title or (f"{heading}\n{subtitle}" if subtitle else heading))
    ax.tick_params(labelbottom=False)

    hit_positions = np.where(curve["hit"] > 0)[0]
    ax_hit.vlines(hit_positions, 0, 1, color=theme.color("ink"), linewidth=0.6)
    ax_hit.set_ylim(0, 1)
    ax_hit.set_yticks([0.5], [_text("命中", "Hits")], fontsize=7.5)
    ax_hit.tick_params(labelbottom=False, length=0)

    ax_metric.fill_between(ranks, values, 0, color=theme.neutral_color(), linewidth=0)
    ax_metric.axhline(0, color=theme.color("muted"), linewidth=0.6)
    ax_metric.set_ylabel(_text("排序统计量", "Rank metric"), fontsize=9)
    ax_metric.set_xlabel(_text("排序基因位置（左端 = 统计量最高）", "Gene rank (left = highest metric)"))
    ax_metric.set_xlim(0, max(len(running) - 1, 1))
    return {"path": _write_figure(fig, path, adjust={"left": 0.12, "bottom": 0.13, "right": 0.97,
                                                     "top": 0.88}),
            "es": curve["es"], "n_hits": curve["n_hits"], "n_ranked": curve["n_ranked"],
            "n_missing_from_ranking": curve["n_missing_from_ranking"]}


def _venn2(ax, names: list[str], sets: list[set]) -> int:
    a, b = sets
    counts = {"a": len(a - b), "b": len(b - a), "ab": len(a & b)}
    ax.add_patch(Circle((0.38, 0.5), 0.30, facecolor=OKABE_ITO[0], alpha=0.42, edgecolor=OKABE_ITO[0]))
    ax.add_patch(Circle((0.62, 0.5), 0.30, facecolor=OKABE_ITO[1], alpha=0.42, edgecolor=OKABE_ITO[1]))
    ax.text(0.25, 0.5, str(counts["a"]), ha="center", va="center", fontsize=12, fontweight="semibold")
    ax.text(0.50, 0.5, str(counts["ab"]), ha="center", va="center", fontsize=12, fontweight="semibold")
    ax.text(0.75, 0.5, str(counts["b"]), ha="center", va="center", fontsize=12, fontweight="semibold")
    ax.text(0.30, 0.88, names[0], ha="center", va="center", fontsize=9)
    ax.text(0.70, 0.88, names[1], ha="center", va="center", fontsize=9)
    ax.set_xlim(0.02, 0.98)
    ax.set_ylim(0.10, 1.02)
    ax.set_aspect("equal")
    ax.axis("off")
    return len(a | b)


def _venn3(ax, names: list[str], sets: list[set]) -> int:
    a, b, c = sets
    centres = [(0.36, 0.60), (0.64, 0.60), (0.50, 0.39)]
    fills = [OKABE_ITO[0], OKABE_ITO[1], OKABE_ITO[2]]
    for centre, fill in zip(centres, fills):
        ax.add_patch(Circle(centre, 0.29, facecolor=fill, alpha=0.36, edgecolor=fill))
    regions = {
        "a": (a - b - c, (0.27, 0.70)),
        "b": (b - a - c, (0.73, 0.70)),
        "c": (c - a - b, (0.50, 0.22)),
        "ab": ((a & b) - c, (0.50, 0.68)),
        "ac": ((a & c) - b, (0.38, 0.44)),
        "bc": ((b & c) - a, (0.62, 0.44)),
        "abc": (a & b & c, (0.50, 0.55)),
    }
    for label, (members, (x, y)) in regions.items():
        ax.text(x, y, str(len(members)), ha="center", va="center", fontsize=11,
                fontweight="semibold")
    ax.text(0.27, 0.95, names[0], ha="center", va="center", fontsize=9)
    ax.text(0.73, 0.95, names[1], ha="center", va="center", fontsize=9)
    ax.text(0.50, 0.04, names[2], ha="center", va="center", fontsize=9)
    ax.set_xlim(0.02, 0.98)
    ax.set_ylim(0.0, 1.04)
    ax.set_aspect("equal")
    ax.axis("off")
    return len(a | b | c)


def _upset(ax_bar, ax_matrix, ax_sets, names: list[str], sets: list[set], top: int = 15) -> int:
    """UpSet-style layout for >3 sets: exact membership patterns, top N intersections."""
    from collections import Counter

    membership: Counter = Counter()
    for gene in set().union(*sets):
        bits = tuple(i for i, members in enumerate(sets) if gene in members)
        membership[bits] += 1
    patterns = sorted(membership.items(), key=lambda item: (-item[1], item[0]))[:top]
    n_sets, n_cols = len(names), len(patterns)
    x = np.arange(n_cols)
    counts = [count for _, count in patterns]
    ax_bar.bar(x, counts, color=OKABE_ITO[1], width=0.62)
    for xi, count in zip(x, counts):
        ax_bar.text(xi, count, str(count), ha="center", va="bottom", fontsize=8)
    ax_bar.set_xticks([])
    ax_bar.set_ylabel(_text("交集基因数", "Intersection size"))
    ax_bar.set_xlim(-0.6, n_cols - 0.4)
    ax_bar.spines["bottom"].set_visible(False)
    ax_bar.tick_params(axis="x", length=0)
    for i, name in enumerate(names):
        y = n_sets - 1 - i
        ax_matrix.text(-0.7, y, name, ha="right", va="center", fontsize=8)
        active = [col for col, (bits, _) in enumerate(patterns) if i in bits]
        ax_matrix.scatter(x, np.full(n_cols, y), s=42, color=theme.color("grid"), zorder=1)
        ax_matrix.scatter(active, np.full(len(active), y), s=42, color=OKABE_ITO[0], zorder=3)
        for col, (bits, _) in enumerate(patterns):
            if i in bits and len(bits) > 1:
                ys = [n_sets - 1 - j for j in bits]
                ax_matrix.plot([col, col], [min(ys), max(ys)], color=OKABE_ITO[0], linewidth=1.6, zorder=2)
    ax_matrix.set_xlim(-0.6, n_cols - 0.4)
    ax_matrix.set_ylim(-0.6, n_sets - 0.4)
    ax_matrix.set_xticks([])
    ax_matrix.set_yticks([])
    ax_matrix.spines["left"].set_visible(False)
    ax_matrix.spines["bottom"].set_visible(False)
    for i, name in enumerate(names):
        y = n_sets - 1 - i
        ax_sets.barh([y], [len(sets[i])], color=OKABE_ITO[0], height=0.55)
        ax_sets.text(len(sets[i]), y, f" {len(sets[i])}", va="center", fontsize=8)
    ax_sets.set_ylim(-0.6, n_sets - 0.4)
    ax_sets.invert_xaxis()
    ax_sets.set_yticks([])
    ax_sets.set_xlabel(_text("集合大小", "Set size"))
    ax_sets.spines["left"].set_visible(False)
    ax_sets.spines["top"].set_visible(False)
    return len(set().union(*sets))


def contrast_overlap_plot(sets: dict[str, set[str]], path: str | Path, title: str = "") -> str | None:
    """Overlap of gene sets across contrasts: Venn for 2-3 sets, UpSet-style bars for >=4."""
    if len(sets) < 2:
        return None
    names = list(sets.keys())
    members = [set(sets[name]) for name in names]
    if len(names) <= 3:
        fig, ax = plt.subplots(figsize=(6.2, 5.2))
        union = _venn2(ax, names, members) if len(names) == 2 else _venn3(ax, names, members)
        ax.set_title(title or _text("对比间显著基因重叠（Venn）", "Overlap of significant genes (Venn)"))
        saved = _write_figure(fig, path, adjust={"left": 0.04, "bottom": 0.04, "right": 0.96, "top": 0.90})
    else:
        fig = plt.figure(figsize=(max(7.2, 0.55 * len(names) + 4.5), max(3.6, 0.42 * len(names) + 2.2)))
        grid = fig.add_gridspec(2, 2, width_ratios=[0.24, 0.76], height_ratios=[0.55, 0.45],
                                wspace=0.05, hspace=0.05)
        ax_bar = fig.add_subplot(grid[0, 1])
        ax_matrix = fig.add_subplot(grid[1, 1])
        ax_sets = fig.add_subplot(grid[1, 0])
        union = _upset(ax_bar, ax_matrix, ax_sets, names, members)
        ax_bar.set_title(title or _text("对比间显著基因重叠（UpSet）", "Overlap of significant genes (UpSet)"))
        saved = _write_figure(fig, path, adjust={"left": 0.04, "bottom": 0.12, "right": 0.96, "top": 0.90})
    del union
    return saved


def top_gene_matrix(vst: pd.DataFrame, results: pd.DataFrame, groups: pd.Series,
                    level_order: list[str] | None = None, n: int = 30) -> pd.DataFrame | None:
    """Row z-scores of the top ``n`` genes by padj, columns ordered by group.

    ``vst`` is genes x samples, ``results`` the standard differential table of one contrast and
    ``groups`` is indexed by sample. ``None`` when no gene has a ``padj`` to rank by, or when none
    of the ranked genes is in ``vst``.
    """
    ranked = results.dropna(subset=["padj"]).sort_values("padj", kind="stable").head(n)
    if ranked.empty:
        return None
    ids = ranked["gene_id"].astype(str)
    names = ranked["gene_name"].astype(str).to_numpy()
    matrix = vst.reindex(ids.to_numpy()).astype(float).dropna(how="all")
    if matrix.empty:
        return None
    labels = {gene: (name if name and name != "nan" else gene) for gene, name in zip(ids, names)}
    matrix.index = [labels.get(str(gene), str(gene)) for gene in matrix.index]

    levels = [str(level) for level in (level_order or [])]
    levels += [level for level in sorted(groups.dropna().astype(str).unique()) if level not in levels]
    rank = {level: index for index, level in enumerate(levels)}
    group_of = {str(sample): str(groups.get(sample, "")) for sample in matrix.columns}
    order = sorted(matrix.columns, key=lambda sample: (rank.get(group_of[str(sample)], len(rank)), str(sample)))
    matrix = matrix[order]
    std = matrix.std(axis=1).replace(0.0, np.nan)
    return matrix.sub(matrix.mean(axis=1), axis=0).div(std, axis=0).fillna(0.0)


def top_genes_heatmap(vst: pd.DataFrame, results: pd.DataFrame, groups: pd.Series,
                      path: str | Path, level_order: list[str] | None = None, n: int = 30,
                      title: str = "") -> str | None:
    """Heatmap of the top ``n`` genes by padj: row z-scores of the VST counts, columns by group.

    The matrix and the colour bar are drawn by seaborn; the group strip above it is drawn here,
    because seaborn's ``col_colors`` carries no group labels. Returns ``None`` when there is
    nothing to rank by (see :func:`top_gene_matrix`).
    """
    _style()
    import seaborn as sns

    z = top_gene_matrix(vst, results, groups, level_order=level_order, n=n)
    if z is None or z.empty:
        return None
    limit = float(np.nanmax(np.abs(z.to_numpy())))
    limit = limit if limit > 0 else 1.0

    n_rows, n_cols = z.shape
    fig = plt.figure(figsize=(max(5.2, 0.34 * n_cols + 2.4), 0.26 * n_rows + 1.8))
    grid = fig.add_gridspec(2, 1, height_ratios=[0.35, 0.26 * n_rows], hspace=0.04)
    ax_strip = fig.add_subplot(grid[0])
    ax = fig.add_subplot(grid[1])

    sns.heatmap(z, ax=ax, cmap=theme.diverging_cmap(), vmin=-limit, vmax=limit, center=0,
                linewidths=0.4, linecolor="#ffffff",
                cbar_kws={"label": _text("行 z 分数（VST 变换后的计数）", "row z-score (VST counts)"),
                          "shrink": 0.6})
    ax.set_xticklabels([str(sample) for sample in z.columns], rotation=45, ha="right", fontsize=7)
    ax.set_yticklabels([str(gene) for gene in z.index], rotation=0, fontsize=7)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(length=0)

    levels = [str(level) for level in (level_order or [])]
    levels += [level for level in sorted(groups.dropna().astype(str).unique()) if level not in levels]
    rank = {level: index for index, level in enumerate(levels)}
    group_of = {str(sample): str(groups.get(sample, "")) for sample in z.columns}
    colours = [OKABE_ITO[rank.get(group_of[str(sample)], 0) % len(OKABE_ITO)] for sample in z.columns]
    _group_strip(ax_strip, colours, [group_of[str(sample)] for sample in z.columns], n_cols)
    ax_strip.set_title(title or _text("Top 差异基因", "Top differential genes"))
    return _save(fig, path)


# ----------------------------------------------------------------------
# T5 first-tier RNA-seq figure suite + manifest
# ----------------------------------------------------------------------
def _read_gmt(path: str | Path) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) >= 3 and parts[0].strip():
            sets[parts[0]] = {gene.strip() for gene in parts[2:] if gene.strip()}
    return sets


def _ranking_from_table(table: pd.DataFrame, metric: str = "stat") -> pd.Series:
    """Same deduplication rule as :func:`omicsflow.enrichment.build_ranking`."""
    frame = table.dropna(subset=[metric, "gene_name"]).copy()
    frame["gene_name"] = frame["gene_name"].astype(str)
    frame["_abs"] = frame[metric].abs()
    frame = frame.sort_values("_abs", ascending=False, kind="stable").drop_duplicates("gene_name")
    return frame.set_index("gene_name")[metric].astype(float).sort_values(ascending=False)


def _load_groups(differential_dir: Path, engine: dict, vst: pd.DataFrame) -> pd.Series:
    """Sample -> group series for ``vst.index``; falls back to a single label when metadata is absent."""
    candidates = [differential_dir.parent / "inputs" / "observations.tsv",
                  differential_dir / "inputs" / "observations.tsv",
                  differential_dir.parent.parent / "inputs" / "observations.tsv"]
    variable = (engine.get("contrasts") or [{}])[0].get("variable")
    for candidate in candidates:
        if not candidate.is_file():
            continue
        try:
            obs = pd.read_csv(candidate, sep="\t")
        except Exception:  # noqa: BLE001 - unreadable metadata degrades to no-group figures
            continue
        sample_col = "sample" if "sample" in obs.columns else obs.columns[0]
        group_col = variable if variable in obs.columns else (
            "group" if "group" in obs.columns else None)
        if group_col is None:
            continue
        mapping = dict(zip(obs[sample_col].astype(str), obs[group_col].astype(str)))
        groups = pd.Series([mapping.get(str(s), "NA") for s in vst.index], index=vst.index, name=group_col)
        return groups
    return pd.Series(["all"] * len(vst.index), index=vst.index, name="group")


def _manifest_entry(fid: str, png: str | Path, title: str, caption_zh: str,
                    how_to_read_zh: str, n: int, test: str) -> dict:
    png_path = Path(png)
    return {
        "id": fid, "file_png": png_path.name, "file_pdf": png_path.with_suffix(".pdf").name,
        "title": title, "caption_zh": caption_zh, "how_to_read_zh": how_to_read_zh,
        "n": int(n), "test": test,
    }


def build_rnaseq_figures(differential_dir: str | Path, out_dir: str | Path,
                         gmt: str | Path | None = None,
                         top_gsea_terms: int = 5, top_gsea_bubble: int = 20,
                         enrichment_dir: str | Path | None = None) -> list[dict]:
    """Render the complete T5 first-tier RNA-seq figure set into ``out_dir``.

    Reads the differential stage output (``engine.json``, ``vst_counts.tsv``, ``differential/``)
    and the enrichment stage output that lives next to ``out_dir`` (``enrichment.json``,
    ``enrichment/*_gsea.tsv``). Produces per figure a PNG (320 dpi) + vector PDF in ``out_dir``
    and writes ``out_dir/figures_manifest.json`` with one entry per figure (id, file_png,
    file_pdf, title, caption_zh, how_to_read_zh, n, test). Every number in a caption is computed
    from the plotted tables. Returns the manifest list.
    """
    differential_dir = Path(differential_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    engine_path = differential_dir / "engine.json"
    if not engine_path.is_file():
        return []
    engine = json.loads(engine_path.read_text(encoding="utf-8"))
    alpha = float(engine.get("alpha", 0.1))
    lfc_threshold = float(engine.get("lfc_threshold", LFC_THRESHOLD))
    enrichment_dir = Path(enrichment_dir) if enrichment_dir is not None else out_dir.parent
    enrichment_path = enrichment_dir / "enrichment.json"
    enrichment = json.loads(enrichment_path.read_text(encoding="utf-8")) if enrichment_path.is_file() else None
    gsea_parameters = (enrichment or {}).get("parameters", {})
    fdr_threshold = float(gsea_parameters.get("fdr_threshold", 0.25))
    metric = gsea_parameters.get("metric", "stat")
    permutations = gsea_parameters.get("permutation_num")
    gmt_sets = _read_gmt(gmt) if gmt and Path(gmt).is_file() else {}

    manifest: list[dict] = []
    vst_path = differential_dir / "vst_counts.tsv"
    # vst_counts.tsv is genes x samples (engine_pydeseq2 writes `vst.T` with index_label gene_id);
    # every downstream figure of this suite expects samples x genes, so transpose on read.
    vst = pd.read_csv(vst_path, sep="\t", index_col=0).T if vst_path.is_file() else None
    groups = _load_groups(differential_dir, engine, vst) if vst is not None else None
    contrasts = engine.get("contrasts") or []
    level_orders = {c["id"]: [str(c.get("reference", "")), str(c.get("target", ""))]
                    for c in contrasts}
    threshold_label = (f"PyDESeq2 Wald test (two-sided), BH-adjusted padj < {alpha:g}; "
                       f"|log2FC| >= {lfc_threshold:g}")

    # ---- global (all-sample) figures -------------------------------------
    if vst is not None and not vst.empty:
        n_samples = int(vst.shape[0])
        png = pca_plot(vst, groups, out_dir / "pca.png")
        manifest.append(_manifest_entry(
            "pca", png, "主成分分析（PCA）",
            f"VST 变换后全部基因（{int(vst.shape[1])} 个）的主成分分析，样本 n={n_samples}。",
            "每个点是一个样本，同组样本越靠拢说明组间差异越大于组内差异；坐标轴括号内为该主成分解释的方差百分比。",
            n_samples, "descriptive (PCA on VST counts, full SVD)"))
        png = sample_distance_plot(vst, out_dir / "sample_distance.png")
        manifest.append(_manifest_entry(
            "sample_distance", png, "样本间距离热图",
            f"VST 变换后样本间欧氏距离，样本 n={n_samples}。",
            "颜色越亮距离越远；对角线为 0；同组样本应形成较近的方块。",
            n_samples, "descriptive (Euclidean distance on VST counts)"))
        png = sample_correlation_heatmap(vst, groups, out_dir / "sample_correlation_heatmap.png")
        manifest.append(_manifest_entry(
            "sample_correlation", png, "样本相关性热图",
            f"VST 变换后样本间 Pearson 相关系数，样本 n={n_samples}；行/列按平均连接聚类排序，顶部色带为分组。",
            "颜色越红相关性越高；同组样本应聚在一起且相关系数接近 1。",
            n_samples, "Pearson correlation, average-linkage clustering"))
        png = expression_distribution_plot(vst, groups, out_dir / "expression_distribution.png")
        manifest.append(_manifest_entry(
            "expression_distribution", png, "表达量分布图",
            f"各样本 VST 变换后表达量的箱线图，样本 n={n_samples}，按分组排序并着色。",
            "每个箱体的中线为中位数，箱体为四分位范围；各样本分布应大体一致，明显偏移提示质控问题。",
            n_samples, "descriptive (boxplot of VST counts per sample)"))

    overlap_sets: dict[str, set[str]] = {}
    for contrast in contrasts:
        cid = contrast["id"]
        table_path = differential_dir / contrast["table"]
        if not table_path.is_file():
            continue
        table = pd.read_csv(table_path, sep="\t")
        padj_raw = pd.to_numeric(table.get("padj"), errors="coerce")
        padj = padj_raw.fillna(1.0)
        lfc = pd.to_numeric(table.get("log2FoldChange"), errors="coerce").fillna(0.0)
        padj_sig = padj < alpha
        fc_pass = lfc.abs() >= lfc_threshold
        both = padj_sig & fc_pass
        n_tested = int(padj_raw.notna().sum())
        n_padj = int(padj_sig.sum())
        n_both = int(both.sum())
        n_up_both = int((both & (lfc > 0)).sum())
        n_down_both = int((both & (lfc < 0)).sum())
        pair = f"{contrast['target']} vs {contrast['reference']}"
        test_label = threshold_label
        level_order = level_orders[cid]

        png = volcano_plot(table, out_dir / f"{cid}_volcano.png", alpha=alpha,
                           lfc_threshold=lfc_threshold, title=pair)
        manifest.append(_manifest_entry(
            f"{cid}_volcano", png, f"火山图：{pair}",
            f"{pair}；检验基因 {n_tested} 个。颜色表示 padj < {alpha:g}（上调橙色、下调蓝色，灰色为 padj ≥ {alpha:g}）；"
            f"实心点同时满足 |log2FC| ≥ {lfc_threshold:g}，空心点仅满足 padj < {alpha:g}。"
            f"padj < {alpha:g} 的基因 {n_padj} 个；双阈值（padj < {alpha:g} 且 |log2FC| ≥ {lfc_threshold:g}）"
            f"基因 {n_both} 个（上调 {n_up_both}，下调 {n_down_both}）。标注 padj 最小的 10 个基因。",
            "横轴为 log2 倍数变化，纵轴为 -log10(padj)；越靠上越显著，越靠左右两侧倍数变化越大。",
            n_tested, test_label))

        png = ma_plot(table, out_dir / f"{cid}_ma.png", alpha=alpha,
                      lfc_threshold=lfc_threshold, title=pair)
        manifest.append(_manifest_entry(
            f"{cid}_ma", png, f"MA 图：{pair}",
            f"{pair}；检验基因 {n_tested} 个。横轴 log10 平均标准化计数，纵轴 log2 倍数变化；着色与实心/空心规则同火山图。"
            f"padj < {alpha:g} 的基因 {n_padj} 个；双阈值基因 {n_both} 个（上调 {n_up_both}，下调 {n_down_both}）。"
            f"标注 padj 最小的 10 个基因。",
            "横轴为表达丰度，纵轴为倍数变化；用于检查差异是否由低表达噪声驱动。",
            n_tested, test_label))

        if vst is not None and not vst.empty:
            vst_genes = vst.T  # genes x samples
            top_matrix = top_gene_matrix(vst_genes, table, groups, level_order=level_order, n=30)
            png = top_genes_heatmap(vst_genes, table, groups, out_dir / f"{cid}_top_genes_heatmap.png",
                                    level_order=level_order, title=pair)
            if png and top_matrix is not None:
                manifest.append(_manifest_entry(
                    f"{cid}_top_genes_heatmap", png, f"Top 差异基因热图：{pair}",
                    f"{pair}；按 padj 取最小的 {int(top_matrix.shape[0])} 个基因（行 z 分数，VST 计数），"
                    f"列为样本 n={int(top_matrix.shape[1])}，按分组排序。",
                    "红色表示该基因在该样本中高于样本均值，蓝色低于均值；同组样本的色块应一致。",
                    int(top_matrix.shape[0]), test_label))

            png = all_significant_heatmap(vst_genes, table, groups,
                                          out_dir / f"{cid}_all_significant_heatmap.png",
                                          alpha=alpha, lfc_threshold=lfc_threshold,
                                          level_order=level_order,
                                          title=f"{pair}：双阈值差异基因（{n_both} 个）")
            manifest.append(_manifest_entry(
                f"{cid}_all_significant_heatmap", png, f"全部双阈值差异基因聚类热图：{pair}",
                f"{pair}；同时满足 padj < {alpha:g} 且 |log2FC| ≥ {lfc_threshold:g} 的全部 {n_both} 个基因"
                f"（上调 {n_up_both}，下调 {n_down_both}）的行 z 分数热图，样本 n={int(vst.shape[0])}；"
                f"行按欧氏平均连接聚类、列按相关性聚类。",
                "红色表示相对该基因均值更高、蓝色更低；若同一组样本成块聚集，说明该组基因表达模式一致。",
                n_both, test_label))

        overlap_sets[pair] = set()
        if n_both:
            selected_rows = table.loc[both.to_numpy()]
            ids = selected_rows["gene_id"].astype(str)
            if "gene_name" in selected_rows.columns:
                names = selected_rows["gene_name"].astype(str)
                names = names.where(~names.isin(["", "nan", "None"]), ids)
            else:
                names = ids
            overlap_sets[pair] = set(names.tolist())

        # ---- GSEA figures for this contrast ---------------------------------
        if enrichment is None:
            continue
        gsea_table = enrichment_dir / "enrichment" / f"{cid}_gsea.tsv"
        if not gsea_table.is_file():
            continue
        gsea = pd.read_csv(gsea_table, sep="\t")
        summary = next((c for c in enrichment.get("contrasts", []) if c["id"] == cid), {})
        n_tested_sets = int(len(gsea))
        n_sig_sets = int((pd.to_numeric(gsea["FDR q-val"], errors="coerce") < fdr_threshold).sum())
        gsea_test = (f"GSEA permutation test (gseapy.prerank, "
                     f"{permutations if permutations is not None else 'n'} permutations, seed "
                     f"{gsea_parameters.get('seed', 'NA')}, FDR < {fdr_threshold:g})")
        bubble = gsea_bubble_plot(gsea, out_dir / f"{cid}_gsea_bubble.png",
                                  fdr_threshold=fdr_threshold, top=top_gsea_bubble,
                                  title=f"{pair}：GSEA 富集气泡图")
        if bubble:
            shown = min(top_gsea_bubble, n_tested_sets)
            n_shown_sig = int((pd.to_numeric(gsea["FDR q-val"], errors="coerce")
                               .fillna(1.0).nsmallest(shown) < fdr_threshold).sum())
            manifest.append(_manifest_entry(
                f"{cid}_gsea_bubble", bubble, f"GSEA 富集气泡图：{pair}",
                f"{pair}；共检验 {n_tested_sets} 个基因集，FDR < {fdr_threshold:g} 的 {n_sig_sets} 个；"
                f"图中展示 FDR 最小的 {shown} 个（其中 {n_shown_sig} 个 FDR < {fdr_threshold:g}）。"
                f"点大小表示 -log10(FDR)，橙色为正 NES（上调富集）、蓝色为负 NES（下调富集）。",
                "横轴为标准化富集分数（NES），越靠右越偏上调、越靠左越偏下调；点越大越显著。",
                n_tested_sets, gsea_test))

        bar_frame_source = gsea.sort_values("FDR q-val", ascending=True, kind="stable")
        significant_sets = bar_frame_source[pd.to_numeric(bar_frame_source["FDR q-val"], errors="coerce") < fdr_threshold]
        bar_title = f"{pair}：FDR < {fdr_threshold:g} 基因集（{len(significant_sets)} 个）"
        bar_count_n = int(len(significant_sets)) if not significant_sets.empty else int(min(10, len(bar_frame_source)))
        bar_png = out_dir / f"{cid}_enrichment.png"
        enrichment_barplot(significant_sets if not significant_sets.empty
                           else bar_frame_source.head(10), bar_png, title=bar_title)
        manifest.append(_manifest_entry(
            f"{cid}_enrichment", bar_png, f"GSEA 条形图：{pair}",
            (f"{pair}；FDR < {fdr_threshold:g} 的基因集 {n_sig_sets} 个，图中展示 {bar_count_n} 个。"
             if n_sig_sets else
             f"{pair}；无 FDR < {fdr_threshold:g} 的基因集，图中展示 FDR 最小的 {bar_count_n} 个。"),
            "横轴为 NES，向右为正富集（上调），向左为负富集（下调）。",
            n_sig_sets, gsea_test))

        if gmt_sets:
            ranking = _ranking_from_table(table, metric=metric)
            ordered_gsea = gsea.copy()
            ordered_gsea["_fdr"] = pd.to_numeric(ordered_gsea["FDR q-val"], errors="coerce").fillna(1.0)
            ordered_gsea["_abs"] = pd.to_numeric(ordered_gsea["NES"], errors="coerce").abs().fillna(0.0)
            ordered_gsea = ordered_gsea.sort_values(["_fdr", "_abs"], ascending=[True, False], kind="stable")
            chosen_terms = ordered_gsea.head(top_gsea_terms)
            for rank_index, (_, row) in enumerate(chosen_terms.iterrows(), start=1):
                term = str(row["Term"])
                genes = gmt_sets.get(term)
                if not genes:
                    continue
                safe_term = "".join(ch if ch.isalnum() else "_" for ch in term)[:60]
                curve_png = out_dir / f"{cid}_gsea_curve_{rank_index:02d}_{safe_term}.png"
                curve = gsea_curve_plot(ranking, genes, curve_png, term=term,
                                        nes=float(row["NES"]), fdr=float(row["FDR q-val"]))
                if not curve:
                    continue
                manifest.append(_manifest_entry(
                    f"{cid}_gsea_curve_{rank_index:02d}", curve_png,
                    f"GSEA 富集曲线：{_short_term(term)}（{pair}）",
                    f"{pair}；基因集 {term}（GMT 中 {len(genes)} 个基因，命中排序表 {curve['n_hits']} 个）；"
                    f"排序基因 {curve['n_ranked']} 个（按 {metric} 降序）；"
                    f"NES = {float(row['NES']):.2f}，FDR = {float(row['FDR q-val']):.3g}，"
                    f"运行富集分数峰值 ES = {curve['es']:.3f}。",
                    "上图曲线为该基因集沿排序基因的运行富集分数，峰值离 0 越远富集越强；中图为命中基因位置条码；下图为排序统计量。",
                    curve["n_ranked"], gsea_test))

    if len(overlap_sets) > 1:
        stem = "contrast_overlap_venn" if len(overlap_sets) <= 3 else "contrast_overlap_upset"
        title = ("对比间双阈值差异基因重叠（Venn）" if len(overlap_sets) <= 3
                 else "对比间双阈值差异基因重叠（UpSet）")
        png = contrast_overlap_plot(overlap_sets, out_dir / f"{stem}.png", title=title)
        if png:
            union_n = len(set().union(*overlap_sets.values()))
            manifest.append(_manifest_entry(
                "contrast_overlap", png, title,
                f"{len(overlap_sets)} 个对比各自的双阈值差异基因（padj < {alpha:g} 且 |log2FC| ≥ {lfc_threshold:g}）"
                f"的重叠情况；并集 {union_n} 个基因（按基因名去重）。",
                "数字为各区域的基因数：仅属于某一对比、或同时属于多个对比。",
                union_n, test_label))

    (out_dir / "figures_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return manifest