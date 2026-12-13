"""Figures for the differential step (matplotlib only, Agg backend, no seaborn).

Text is Chinese when matplotlib can find a CJK font on the machine, otherwise English - a
missing glyph would render as an empty box, which is worse than an English axis label. The
palette is the Okabe-Ito colour-blind-safe set.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402

OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000"]
UP, DOWN, NEUTRAL = "#D55E00", "#0072B2", "#B3B3B3"
# Room between the data and the axes, so that point labels near the edge are not cut off.
AXIS_MARGIN = 0.10

CJK_CANDIDATES = ["PingFang SC", "Heiti SC", "Noto Sans CJK SC", "Noto Sans SC", "Source Han Sans SC",
                  "Microsoft YaHei", "WenQuanYi Micro Hei", "SimHei", "Arial Unicode MS", "Songti SC"]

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
    """Pick a CJK-capable font family; return its name, or None when none is usable.

    Availability by name is not enough: macOS lists fonts such as PingFang SC that matplotlib
    cannot open, and those would silently fall back to DejaVu Sans and draw empty boxes. Each
    candidate is therefore loaded and checked for the glyphs the figures use.
    """
    global _FONT_CACHE, _FONT_CHECKED
    if _FONT_CHECKED:
        return _FONT_CACHE
    chosen = None
    for name in CJK_CANDIDATES:
        if _font_supports_cjk(name):
            chosen = name
            break
    if chosen:
        plt.rcParams["font.family"] = [chosen, "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    _FONT_CACHE, _FONT_CHECKED = chosen, True
    return chosen


def _text(zh: str, en: str) -> str:
    return zh if configure_fonts() else en


def _save(fig, path: str | Path) -> str:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return str(path)


def pca_plot(vst: pd.DataFrame, groups: pd.Series, path: str | Path) -> str:
    """PCA of the VST counts. ``vst`` is samples x genes, ``groups`` is indexed by sample."""
    configure_fonts()  # before any text object is created: they copy rcParams at construction
    from sklearn.decomposition import PCA

    pca = PCA(n_components=2)
    coords = pca.fit_transform(vst.to_numpy(dtype=float))
    explained = pca.explained_variance_ratio_ * 100

    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    for index, level in enumerate(sorted(groups.dropna().unique())):
        mask = (groups == level).to_numpy()
        ax.scatter(coords[mask, 0], coords[mask, 1], s=70, label=str(level),
                   color=OKABE_ITO[index % len(OKABE_ITO)], edgecolor="white", linewidth=0.8)
    # the sample labels are drawn to the right of / above each point; without extra room the
    # labels of the outermost samples are cut off by the axes (seen on the 12-sample scale run)
    ax.margins(AXIS_MARGIN)
    for sample, (x, y) in zip(vst.index, coords):
        ax.annotate(str(sample), (x, y), textcoords="offset points", xytext=(6, 4), fontsize=7,
                    color="#444444")
    ax.set_xlabel(f"PC1 ({explained[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({explained[1]:.1f}%)")
    ax.set_title(_text("主成分分析（VST 变换后的计数）", "PCA (VST counts)"))
    ax.legend(title=_text("分组", "group"), frameon=False, fontsize=8)
    ax.grid(alpha=0.25, linewidth=0.6)
    return _save(fig, path)


def sample_distance_plot(vst: pd.DataFrame, path: str | Path) -> str:
    """Euclidean distance between samples on the VST counts."""
    configure_fonts()
    from scipy.spatial.distance import pdist, squareform

    matrix = squareform(pdist(vst.to_numpy(dtype=float), metric="euclidean"))
    labels = [str(s) for s in vst.index]

    fig, ax = plt.subplots(figsize=(6.0, 5.2))
    image = ax.imshow(matrix, cmap="viridis", interpolation="nearest")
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
                        color="#111827" if luminance > 0.5 else "#ffffff")
    fig.colorbar(image, ax=ax, shrink=0.8,
                 label=_text("欧氏距离", "Euclidean distance"))
    ax.set_title(_text("样本间距离（VST 变换后的计数）", "Sample distance (VST counts)"))
    return _save(fig, path)


def _significant(results: pd.DataFrame, alpha: float, lfc_threshold: float) -> pd.Series:
    padj = results["padj"].fillna(1.0)
    lfc = results["log2FoldChange"].fillna(0.0)
    return (padj < alpha) & (lfc.abs() >= lfc_threshold)


def volcano_plot(results: pd.DataFrame, path: str | Path, alpha: float = 0.1,
                 lfc_threshold: float = 1.0, title: str = "") -> str:
    """Volcano plot: log2 fold change against -log10 adjusted p-value.

    A point is coloured only when it passes both thresholds (``padj < alpha`` and
    ``|log2FoldChange| >= lfc_threshold``); the legend says so, because on a full-gene table most
    significant genes have a small fold change and would otherwise look "not significant".
    """
    configure_fonts()
    frame = results.dropna(subset=["log2FoldChange", "padj"]).copy()
    frame["y"] = -np.log10(frame["padj"].clip(lower=1e-300))
    significant = _significant(frame, alpha, lfc_threshold)
    up = significant & (frame["log2FoldChange"] > 0)
    down = significant & (frame["log2FoldChange"] < 0)

    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax.scatter(frame.loc[~(up | down), "log2FoldChange"], frame.loc[~(up | down), "y"], s=14,
               color=NEUTRAL, alpha=0.6, linewidths=0,
               label=_text(f"不显著或 |log2FC| < {lfc_threshold:g}",
                           f"not significant or |log2FC| < {lfc_threshold:g}"))
    ax.scatter(frame.loc[down, "log2FoldChange"], frame.loc[down, "y"], s=18, color=DOWN,
               linewidths=0, label=_text("显著下调", "significant down"))
    ax.scatter(frame.loc[up, "log2FoldChange"], frame.loc[up, "y"], s=18, color=UP,
               linewidths=0, label=_text("显著上调", "significant up"))
    ax.axhline(-np.log10(alpha), color="#666666", linestyle="--", linewidth=0.8)
    for sign in (-1, 1):
        ax.axvline(sign * lfc_threshold, color="#666666", linestyle="--", linewidth=0.8)
    ax.margins(AXIS_MARGIN)

    top = frame.nsmallest(8, "padj")
    labels = [ax.text(row["log2FoldChange"], row["y"], str(row.get("gene_name", row.name)),
                      fontsize=7, color="#333333") for _, row in top.iterrows()]
    if labels:
        # adjustText (MIT) pushes overlapping gene labels apart and keeps them inside the axes;
        # a thin grey line then connects a moved label to its point.
        from adjustText import adjust_text

        adjust_text(labels, x=[label.get_position()[0] for label in labels],
                    y=[label.get_position()[1] for label in labels], ax=ax,
                    expand=(1.08, 1.25), min_arrow_len=6,
                    arrowprops=dict(arrowstyle="-", color="#9ca3af", lw=0.6, shrinkA=0, shrinkB=1))

    ax.set_xlabel(_text("log2 倍数变化", "log2 fold change"))
    ax.set_ylabel(_text("-log10（校正后 P 值）", "-log10(adjusted p-value)"))
    ax.set_title(title or _text("火山图", "Volcano plot"))
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25, linewidth=0.6)
    return _save(fig, path)


def ma_plot(results: pd.DataFrame, path: str | Path, alpha: float = 0.1, title: str = "") -> str:
    """MA plot: log2 fold change against log10 mean normalised count."""
    configure_fonts()
    frame = results.dropna(subset=["baseMean", "log2FoldChange"]).copy()
    frame = frame[frame["baseMean"] > 0]
    frame["x"] = np.log10(frame["baseMean"])
    significant = frame["padj"].fillna(1.0) < alpha

    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    ax.scatter(frame.loc[~significant, "x"], frame.loc[~significant, "log2FoldChange"], s=14,
               color=NEUTRAL, alpha=0.6, linewidths=0, label=_text("不显著", "not significant"))
    ax.scatter(frame.loc[significant, "x"], frame.loc[significant, "log2FoldChange"], s=18,
               color=UP, linewidths=0, label=_text("显著", "significant"))
    ax.axhline(0, color="#666666", linewidth=0.8)
    ax.set_xlabel(_text("log10（平均标准化计数）", "log10(mean normalised count)"))
    ax.set_ylabel(_text("log2 倍数变化", "log2 fold change"))
    ax.set_title(title or _text("MA 图", "MA plot"))
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25, linewidth=0.6)
    return _save(fig, path)


def enrichment_barplot(frame: pd.DataFrame, path: str | Path, title: str = "", top: int = 15) -> str:
    """Horizontal bars for the top enriched gene sets (expects gseapy ``res2d`` columns)."""
    configure_fonts()
    data = frame.copy()
    if data.empty:
        fig, ax = plt.subplots(figsize=(6.4, 2.0))
        ax.text(0.5, 0.5, _text("没有达到阈值的基因集", "no gene set passed the threshold"),
                ha="center", va="center")
        ax.axis("off")
        return _save(fig, path)

    data = data.head(top).iloc[::-1]
    labels = [str(name).replace("HALLMARK_", "").replace("_", " ").title() for name in data["Term"]]
    values = data["NES"].astype(float).to_numpy()
    colours = [UP if value > 0 else DOWN for value in values]

    fig, ax = plt.subplots(figsize=(7.6, max(2.2, 0.7 * len(labels))))
    ax.barh(range(len(labels)), values, color=colours, height=0.55)
    ax.set_ylim(-0.8, len(labels) - 0.2)  # keep a single bar from filling the whole axis
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    ax.axvline(0, color="#666666", linewidth=0.8)
    ax.set_xlabel(_text("标准化富集分数（NES）", "normalised enrichment score (NES)"))
    ax.set_title(title or _text("基因集富集", "Gene set enrichment"))
    ax.grid(axis="x", alpha=0.25, linewidth=0.6)
    return _save(fig, path)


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
    return matrix.sub(matrix.mean(axis=1), axis=0).div(matrix.std(axis=1), axis=0)


def top_genes_heatmap(vst: pd.DataFrame, results: pd.DataFrame, groups: pd.Series,
                      path: str | Path, level_order: list[str] | None = None, n: int = 30,
                      title: str = "") -> str | None:
    """Heatmap of the top ``n`` genes by padj: row z-scores of the VST counts, columns by group.

    The matrix and the colour bar are drawn by seaborn; the group strip above it is drawn here,
    because seaborn's ``col_colors`` carries no group labels. Returns ``None`` when there is
    nothing to rank by (see :func:`top_gene_matrix`).
    """
    configure_fonts()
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

    sns.heatmap(z, ax=ax, cmap="RdBu_r", vmin=-limit, vmax=limit, center=0,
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
    ax_strip.imshow(np.array([[matplotlib.colors.to_rgb(colour) for colour in colours]]),
                    aspect="auto", extent=(0, n_cols, 0, 1), interpolation="nearest")
    ax_strip.set_xlim(0, n_cols)
    ax_strip.set_ylim(0, 1)
    ax_strip.set_xticks([])
    ax_strip.set_yticks([])
    for spine in ax_strip.spines.values():
        spine.set_visible(False)
    columns = list(z.columns)
    start = 0
    for index in range(1, n_cols + 1):
        if index == n_cols or group_of[str(columns[index])] != group_of[str(columns[start])]:
            red, green, blue = matplotlib.colors.to_rgb(colours[start])
            luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
            ax_strip.text((start + index) / 2, 0.5, group_of[str(columns[start])], ha="center", va="center",
                          fontsize=8, color="#111827" if luminance > 0.5 else "#ffffff")
            start = index
    ax_strip.set_title(title or _text("Top 差异基因", "Top differential genes"))
    return _save(fig, path)
