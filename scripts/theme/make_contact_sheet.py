"""生成 `omicsflow_plate` 六模态图件对比拼版（T8-A5 验收图）。

扫描各模态交付目录下刚由主题代码重新生成的 PNG，每模态挑一张代表图，
拼成至少 6 图的网格，输出 ``docs/design/theme/CONTACT_SHEET_PLATE.png``。

用法：
    python scripts/theme/make_contact_sheet.py [--out docs/design/theme/CONTACT_SHEET_PLATE.png]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

# 每个模态的候选目录（按优先级）；若新 gate 目录缺失，回退旧缓存根。
CANDIDATES: list[tuple[str, list[str]]] = [
    ("16S amplicon", [
        ".cache/gate/amplicon_dietswap/run1/delivery/4.Differential/figures",
        ".cache/gate_sc_pbmc3k",  # 占位，避免误匹配
    ]),
    ("metabolomics", [
        ".cache/gate/metabolomics_nutrimouse/run1/delivery/4.Differential/figures",
    ]),
    ("RNA-seq", [
        ".cache/gate/rnaseq_o19/run1/project/results/5.Enrichment/plots",
    ]),
    ("MultiOmics-GL / neoantigen", [
    ]),
    ("scrna", [
        ".cache/gate/sc_pbmc3k/run1/delivery/figures",
        ".cache/gate_sc_pbmc3k/sc_pbmc3k/run1/delivery/figures",
    ]),
    ("spatial", [
        ".cache/gate/sp_dlpfc/run1/delivery/figures",
        ".cache/gate_sp_final/sp_dlpfc/run1/delivery/figures",
    ]),
]

# 代表图关键词优先级：先挑 PCA / UMAP / 热图 / 火山 / 气泡 / 条形等主图。
KEYWORD_PRIORITY = [
    "umap", "heatmap", "dotplot", "composition", "volcano", "bubble", "pca",
    "distance", "correlation", "markers", "score", "gsea", "bar", "violin",
]


def _fig_dirs(rel: str) -> list[Path]:
    base = REPO / rel
    if base.is_dir():
        pngs = sorted(base.glob("*.png"))
        if pngs:
            return [base]
    # 递归兜底：在该根下找含 PNG 的 figures 目录
    if base.exists():
        for sub in sorted(base.rglob("figures")):
            if any(sub.glob("*.png")):
                return [sub]
    return []


def _pick(files: list[Path]) -> Path:
    def rank(p: Path) -> int:
        name = p.stem.lower()
        for i, kw in enumerate(KEYWORD_PRIORITY):
            if kw in name:
                return i
        return len(KEYWORD_PRIORITY)
    return sorted(files, key=lambda p: (rank(p), p.name))[0]


def collect() -> list[tuple[str, Path]]:
    chosen: list[tuple[str, Path]] = []
    for label, rels in CANDIDATES:
        for rel in rels:
            dirs = _fig_dirs(rel)
            if dirs:
                pngs = sorted(dirs[0].glob("*.png"))
                chosen.append((label, _pick(pngs)))
                break
    return chosen


def render(panels: list[tuple[str, Path]], out: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import image as mpimg
    from omicsflow import theme
    theme.apply_rcparams(plt)

    cols = 2
    rows = (len(panels) + cols - 1) // cols
    # 拼版为验收对比图（非交付图），180 dpi 控制体积 <2 MB。
    fig, axes = plt.subplots(rows, cols, figsize=(cols * 5.6, rows * 4.6))
    axes = np_array(axes)

    for ax, (label, png) in zip(axes.flat, panels):
        img = mpimg.imread(png)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_linewidth(0.6)
            spine.set_color("#8a8880")
        ax.set_title(f"{label} · {png.stem}", fontsize=11, loc="left", pad=8)
    for ax in axes.flat[len(panels):]:
        ax.axis("off")

    fig.suptitle("omicsflow_plate · 六模态图件对比（同一出品主题）",
                 fontsize=14, fontweight="bold", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=180, facecolor="white")
    plt.close(fig)


def np_array(axes):
    import numpy as np
    return np.atleast_1d(axes)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "docs/design/theme/CONTACT_SHEET_PLATE.png"))
    args = ap.parse_args()

    panels = collect()
    if len(panels) < 6:
        print(f"[contact-sheet] 警告：仅收集到 {len(panels)} 个模态图件（要求 ≥6）", file=sys.stderr)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    render(panels, out)
    print(f"[contact-sheet] {len(panels)} 图 -> {out}")
    for label, png in panels:
        print(f"  - {label}: {png.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
