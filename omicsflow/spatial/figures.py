"""Figure generation for OmicsFlow spatial transcriptomics (journal-editorial style)."""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Any

# deterministic PDF metadata in gate/reproducibility mode (matplotlib honours SOURCE_DATE_EPOCH)
os.environ.setdefault("SOURCE_DATE_EPOCH", "1765814400")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap  # noqa: F401  (kept for downstream use)

from .. import theme

#  restrained editorial palette: 全部取自 omicsflow_plate 主题配置。
INK = theme.color("ink")
MUTED = theme.color("muted")
ACCENT = theme.color("accent")
NEUTRAL = theme.color("grid")
PALETTE = theme.categorical_palette()
CMAP = theme.continuous_cmap()

MANIFEST: list[dict[str, Any]] = []


def _style():
    theme.apply_rcparams(plt)
    plt.rcParams["axes.titleweight"] = "bold"
    plt.rcParams["figure.dpi"] = int(theme.figure_spec()["dpi"])


def _save(fig, out_dir: Path, stem: str, title_zh: str, title_en: str,
          caption_zh: str, caption_en: str, how_zh: str, how_en: str,
          kind: str = "plot", exploratory: bool = False) -> str:
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    png = fig_dir / f"{stem}.png"
    pdf = fig_dir / f"{stem}.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    MANIFEST.append({
        "id": stem,
        "path": f"figures/{stem}.png",
        "pdf": f"figures/{stem}.pdf",
        "file_png": f"figures/{stem}.png",
        "file_pdf": f"figures/{stem}.pdf",
        "title_zh": title_zh,
        "title_en": title_en,
        "caption_zh": caption_zh + ("（探索性分析）" if exploratory else ""),
        "caption_en": caption_en + (" (exploratory)" if exploratory else ""),
        "how_to_read_zh": how_zh,
        "how_to_read_en": how_en,
        "type": kind,
        "exploratory": exploratory,
    })
    return str(png)


def reset_manifest():
    MANIFEST.clear()


def _coords(adata):
    return np.asarray(adata.obsm["spatial"], dtype=float)


def _save_bar(ax, labels, values, color=ACCENT):
    ax.bar(range(len(labels)), values, color=color, width=0.7)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right")


def plot_qc_hist(adata, qc, out_dir: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    specs = [
        ("total_counts", "Total counts / spot", qc.get("thresholds", {}).get("total_counts")),
        ("n_genes_by_counts", "Detected genes / spot", qc.get("thresholds", {}).get("n_genes")),
        ("mt_frac", "Mitochondrial fraction", qc.get("thresholds", {}).get("mt_frac")),
    ]
    for ax, (col, xlabel, th) in zip(axes, specs):
        vals = adata.obs[col].astype(float).values
        ax.hist(vals, bins=40, color=NEUTRAL, edgecolor="white", linewidth=0.4)
        if isinstance(th, dict):
            for key, color in (("lower", theme.categorical(1)), ("upper", ACCENT)):
                if th.get(key) is not None:
                    ax.axvline(float(th[key]), color=color, lw=1.0, ls="--")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Spots")
        ax.set_title(xlabel, loc="left")
    fig.suptitle("Spot-level quality control (dashed lines = adaptive MAD thresholds)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout()
    _save(fig, out_dir, "01_qc_distributions",
          "质控分布与自适应阈值", "Spot QC distributions and adaptive thresholds",
          f"展示过滤后 {adata.n_obs} 个 spot 的总 counts、检出基因数与线粒体比例分布；虚线为 MAD 自适应阈值（{json.dumps(qc.get('thresholds', {}), ensure_ascii=False)}）。",
          f"Distributions of total counts, detected genes and mitochondrial fraction across {adata.n_obs} retained spots; dashed lines mark MAD thresholds.",
          "若分布明显偏离虚线阈值，应回看组织覆盖或样本质控。",
          "Check whether distributions shift relative to dashed thresholds; inspect tissue coverage if not.",
          kind="qc")


def plot_qc_scatter(adata, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(4.6, 3.8))
    x = adata.obs["total_counts"].astype(float)
    y = adata.obs["n_genes_by_counts"].astype(float)
    ax.scatter(x, y, s=5, alpha=0.55, color=ACCENT, linewidths=0)
    ax.set_xlabel("Total counts / spot")
    ax.set_ylabel("Detected genes / spot")
    ax.set_title("Counts vs detected genes", loc="left")
    _save(fig, out_dir, "02_qc_counts_vs_genes",
          "总 counts 与检出基因数关系", "Total counts vs detected genes",
          "每个点为一个 spot；用于识别低质量 spot 或异常高深度 spot。",
          "Each point is one spot; used to spot low-quality or unusually deep spots.",
          "正常组织 spot 沿对角方向分布；离群点需结合组织位置判断。",
          "Healthy spots follow the diagonal; inspect spatial location of outliers.",
          kind="qc")


def plot_spatial_coverage(adata, out_dir: Path) -> None:
    xy = _coords(adata)
    fig, ax = plt.subplots(figsize=(4.8, 4.4))
    in_tissue = adata.obs.get("in_tissue", pd.Series(1, index=adata.obs_names)).astype(int).values
    colors = np.where(in_tissue == 1, ACCENT, theme.neutral_color())
    ax.scatter(xy[:, 0], xy[:, 1], s=7, c=colors, linewidths=0, alpha=0.85)
    ax.set_xlabel("spatial x")
    ax.set_ylabel("spatial y")
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_title("Tissue coverage (red = in tissue)", loc="left")
    _save(fig, out_dir, "03_spatial_coverage",
          "组织覆盖与 spot 分布", "Tissue coverage and spot coordinates",
          f"按原始空间坐标绘制 {adata.n_obs} 个保留 spot；红色为组织内 spot，灰色为 in_tissue=0（若输入提供该字段）。",
          f"Retained spots plotted by spatial coordinates; red = in tissue, grey = in_tissue=0 when provided.",
          "确认 spot 形成连续组织轮廓；大片空白可能表示组织脱片或过滤过严。",
          "Check that spots form a coherent tissue outline; large gaps may indicate tissue loss or over-filtering.",
          kind="qc")


def plot_hvg(adata, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    var = adata.var
    if "means" in var:
        x = var["means"].astype(float)
    elif "n_cells_by_counts" in var:
        x = np.log1p(var["n_cells_by_counts"].astype(float))
    else:
        x = np.log1p(np.asarray(adata.X.mean(axis=0)).ravel())
    for cand in ("variances_norm", "dispersions_norm", "variances", "dispersions"):
        if cand in var:
            y = var[cand].astype(float)
            break
    else:
        y = np.log1p(var["n_cells_by_counts"].astype(float)) if "n_cells_by_counts" in var else np.arange(adata.n_vars, dtype=float)
    hv = var.get("highly_variable", pd.Series(False, index=var.index)).astype(bool).values
    ax.scatter(x[~hv], y[~hv], s=4, alpha=0.35, color=theme.neutral_color(), linewidths=0)
    ax.scatter(x[hv], y[hv], s=5, alpha=0.8, color=ACCENT, linewidths=0)
    ax.set_xlabel("Mean expression")
    ax.set_ylabel("Normalized variance")
    ax.set_title("Highly variable genes", loc="left")
    _save(fig, out_dir, "04_hvg_selection",
          "高变基因筛选", "Highly variable gene selection",
          f"共筛选 {int(hv.sum())} 个高变基因（红色）；灰色为其余基因。",
          f"{int(hv.sum())} highly variable genes selected (red); grey shows remaining genes.",
          "高变基因用于 PCA 与下游空间可变基因检验，避免被低表达噪声主导。",
          "HVGs drive PCA and downstream spatially variable gene tests rather than low-expression noise.",
          kind="normalization")


def plot_pca_variance(adata, out_dir: Path) -> None:
    pcs = adata.uns.get("pca", {})
    vr = np.asarray(pcs.get("variance_ratio", []), dtype=float)
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    if vr.size:
        ax.plot(np.arange(1, len(vr) + 1), vr * 100, color=ACCENT, marker="o", ms=3)
        ax.set_xlabel("Principal component")
        ax.set_ylabel("Variance explained (%)")
    else:
        ax.text(0.5, 0.5, "no PCA variance", ha="center", va="center")
    ax.set_title("PCA scree plot", loc="left")
    _save(fig, out_dir, "05_pca_variance_explained",
          "PCA 碎石图", "PCA variance explained",
          f"前 10 个主成分解释方差比例：{', '.join(f'{v*100:.2f}%' for v in vr[:10])}。",
          f"Variance explained by top components: {', '.join(f'{v*100:.2f}%' for v in vr[:10])}.",
          "若前几个主成分占主导且随后明显下降，说明主要变异被前几维捕获。",
          "A steep drop after leading components indicates main variation is captured early.",
          kind="dimred")


def plot_umap(adata, out_dir: Path) -> None:
    xy = np.asarray(adata.obsm["X_umap"], dtype=float)
    labels = adata.obs["spatial_cluster"].astype(str).values
    cats = sorted(set(labels), key=lambda s: (len(s), s))
    fig, ax = plt.subplots(figsize=(5.0, 4.2))
    for i, c in enumerate(cats):
        mask = labels == c
        ax.scatter(xy[mask, 0], xy[mask, 1], s=5, alpha=0.75, color=PALETTE[i % len(PALETTE)], linewidths=0, label=c)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_title("UMAP of spatial domains", loc="left")
    ax.legend(title="domain", fontsize=7, title_fontsize=7, markerscale=0.8, loc="best", frameon=False, ncol=2 if len(cats) > 8 else 1)
    _save(fig, out_dir, "06_umap_domains",
          "空间域 UMAP 嵌入", "UMAP embedding of spatial domains",
          f"展示 {adata.n_obs} 个 spot 在 UMAP 上的分布，颜色对应 {len(cats)} 个空间域。",
          f"UMAP of {adata.n_obs} spots colored by {len(cats)} spatial domains.",
          "空间域在 UMAP 上分离程度只反映转录相似性，不等同于空间连续性；请与空间叠图联读。",
          "UMAP separation reflects transcriptional similarity only; read together with spatial maps.",
          kind="clustering")


def plot_spatial_cluster(adata, out_dir: Path) -> None:
    xy = _coords(adata)
    labels = adata.obs["spatial_cluster"].astype(str).values
    cats = sorted(set(labels), key=lambda s: (len(s), s))
    fig, ax = plt.subplots(figsize=(5.0, 4.4))
    for i, c in enumerate(cats):
        mask = labels == c
        ax.scatter(xy[mask, 0], xy[mask, 1], s=8, alpha=0.9, color=PALETTE[i % len(PALETTE)], linewidths=0, label=c)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("spatial x")
    ax.set_ylabel("spatial y")
    ax.set_title("Spatial domains (spatial-aware clustering)", loc="left")
    ax.legend(title="domain", fontsize=7, title_fontsize=7, markerscale=0.9, loc="best", frameon=False, ncol=2 if len(cats) > 8 else 1)
    _save(fig, out_dir, "07_spatial_domains",
          "空间域空间叠图", "Spatial domains on tissue coordinates",
          f"每个 spot 按其空间感知聚类标签着色（K={len(cats)}），坐标为原始空间坐标；本图为计算输出的空间分布，不构成生物学结论。",
          f"Spots colored by spatial-aware domain label (K={len(cats)}) in original spatial coordinates; computational output only.",
          "观察同色 spot 是否形成连续区域及边界是否清晰；必要时对照解剖标志基因。",
          "Check whether same-color spots form contiguous regions and compare boundaries with marker genes.",
          kind="clustering")


def plot_expression_clusters(adata, out_dir: Path) -> None:
    xy = _coords(adata)
    labels = adata.obs["expression_cluster"].astype(str).values
    cats = sorted(set(labels), key=lambda s: (len(s), s))
    fig, ax = plt.subplots(figsize=(5.0, 4.4))
    for i, c in enumerate(cats):
        mask = labels == c
        ax.scatter(xy[mask, 0], xy[mask, 1], s=7, alpha=0.9, color=PALETTE[i % len(PALETTE)], linewidths=0, label=c)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("spatial x")
    ax.set_ylabel("spatial y")
    ax.set_title("Expression-only Leiden clusters", loc="left")
    ax.legend(title="cluster", fontsize=6, title_fontsize=6, markerscale=0.8, loc="best", frameon=False, ncol=2)
    _save(fig, out_dir, "08_expression_clusters",
          "仅表达聚类对照", "Expression-only clustering comparison",
          f"仅使用表达谱的 Leiden 聚类（{len(cats)} 簇）在同一空间坐标上的分布，作为空间感知聚类的对照。",
          f"Expression-only Leiden clusters ({len(cats)}) shown on the same coordinates as a comparison to spatial-aware domains.",
          "比较与空间域图的空间连续性：表达聚类通常更碎片化。",
          "Compare spatial coherence with the spatial-domain map; expression-only clusters are usually more fragmented.",
          kind="clustering")


def plot_resolution_scan(scan_df: pd.DataFrame, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    ax.plot(scan_df["resolution"], scan_df["n_clusters"], color=ACCENT, marker="o")
    ax.set_xlabel("Leiden resolution")
    ax.set_ylabel("Number of clusters")
    ax.set_title("Resolution scan (expression clustering)", loc="left")
    _save(fig, out_dir, "09_resolution_scan",
          "Leiden 分辨率扫描", "Leiden resolution scan",
          "展示不同分辨率下的簇数变化，用于判断聚类分辨率敏感性。",
          "Number of clusters across Leiden resolutions; indicates resolution sensitivity.",
          "若某段分辨率区间簇数平台稳定，说明结果对该区间不敏感。",
          "A plateau indicates robustness to resolution choice over that interval.",
          kind="clustering")


def plot_marker_heatmap(adata, markers: pd.DataFrame, out_dir: Path) -> None:
    top = markers[markers["rank"] <= 8].copy()
    genes = []
    seen = set()
    clusters = []
    for c, sub in top.groupby("cluster", sort=True):
        clusters.append(str(c))
        for g in sub.sort_values("rank")["gene"].tolist():
            if g not in seen and g in adata.var_names:
                seen.add(g)
                genes.append(g)
    genes = genes[:28]
    fig, ax = plt.subplots(figsize=(max(5.5, len(genes) * 0.28 + 1.8), 4.0))
    if genes:
        X = adata[:, genes].X
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        # mean expression per cluster
        mat = []
        for c in clusters:
            mask = adata.obs["spatial_cluster"].astype(str).values == str(c)
            mat.append(np.asarray(X[mask].mean(axis=0)).ravel())
        mat = np.asarray(mat, dtype=float)
        # z-score genes
        mu = mat.mean(axis=0, keepdims=True)
        sd = mat.std(axis=0, keepdims=True)
        mat = (mat - mu) / np.where(sd == 0, 1, sd)
        im = ax.imshow(mat, aspect="auto", cmap=CMAP, interpolation="nearest")
        ax.set_yticks(range(len(clusters)))
        ax.set_yticklabels(clusters)
        ax.set_xticks(range(len(genes)))
        ax.set_xticklabels(genes, rotation=90, fontsize=6)
        fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, label="cluster mean (z-score)")
        ax.set_title("Top marker genes per spatial domain", loc="left")
    else:
        ax.text(0.5, 0.5, "no marker genes available", ha="center", va="center")
    _save(fig, out_dir, "10_marker_heatmap",
          "空间域标志基因热图", "Marker gene heatmap across spatial domains",
          "行为空间域，列为各域 top marker 基因（按簇内平均表达 z-score 缩放）。",
          "Rows are spatial domains; columns are top marker genes scaled by cluster-mean z-score.",
          "沿对角线出现高值块表示 marker 对对应域具有特异性。",
          "Blocks along the diagonal indicate domain-specific markers.",
          kind="markers")


def plot_marker_dotplot(adata, markers: pd.DataFrame, out_dir: Path) -> None:
    top = markers[markers["rank"] <= 6].copy()
    genes = []
    seen = set()
    clusters = sorted(adata.obs["spatial_cluster"].astype(str).unique())
    for c in clusters:
        for g in top[top["cluster"].astype(str) == c].sort_values("rank")["gene"]:
            if g not in seen and g in adata.var_names:
                seen.add(g)
                genes.append(g)
    genes = genes[:30]
    fig, ax = plt.subplots(figsize=(max(5.8, len(genes) * 0.26 + 1.8), 4.2))
    if genes:
        X = adata[:, genes].X
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        mean = np.zeros((len(clusters), len(genes)))
        frac = np.zeros_like(mean)
        for i, c in enumerate(clusters):
            mask = adata.obs["spatial_cluster"].astype(str).values == c
            sub = X[mask]
            mean[i] = sub.mean(axis=0)
            frac[i] = (sub > 0).mean(axis=0)
        m = mean / (mean.max(axis=0, keepdims=True) + 1e-9)
        for i in range(len(clusters)):
            ax.scatter(np.arange(len(genes)), np.full(len(genes), i), s=frac[i] * 90 + 3,
                       c=m[i], cmap=CMAP, vmin=0, vmax=1, edgecolors=theme.color("spine"), linewidths=0.3)
        ax.set_yticks(range(len(clusters)))
        ax.set_yticklabels(clusters)
        ax.set_xticks(range(len(genes)))
        ax.set_xticklabels(genes, rotation=90, fontsize=6)
        ax.set_title("Marker dot plot (size = detection fraction, color = scaled mean)", loc="left")
    else:
        ax.text(0.5, 0.5, "no marker genes available", ha="center", va="center")
    _save(fig, out_dir, "11_marker_dotplot",
          "空间域标志基因点图", "Marker dot plot across spatial domains",
          "点大小表示基因在该域的检出比例，颜色表示该域平均表达（按基因最大值缩放）。",
          "Dot size is detection fraction in each domain; color is mean expression scaled per gene.",
          "大且深的点表示该基因在该域稳定高表达。",
          "Large dark dots indicate robust high expression in that domain.",
          kind="markers")


def plot_svg_bar(svg: pd.DataFrame, out_dir: Path) -> None:
    top = svg.sort_values("moran_i", ascending=False).head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    if len(top):
        ax.barh(top["gene"], top["moran_i"], color=ACCENT, height=0.7)
        ax.set_xlabel("Moran's I")
        ax.set_title("Top spatially variable genes", loc="left")
    else:
        ax.text(0.5, 0.5, "no SVG results", ha="center", va="center")
    _save(fig, out_dir, "12_svg_moran_bar",
          "空间可变基因 Moran's I 排名", "Top spatially variable genes by Moran's I",
          f"按 Moran's I 排序的前 {len(top)} 个基因；显著性经 BH FDR 校正（q<0.05 记为显著）。",
          f"Top {len(top)} genes ranked by Moran's I; BH FDR q<0.05 considered significant.",
          "条形越长表示该基因在空间上越呈聚集分布，而非随机散布。",
          "Longer bars indicate stronger spatial clustering rather than random dispersion.",
          kind="svg")


def plot_svg_maps(adata, svg: pd.DataFrame, out_dir: Path) -> None:
    genes = svg.sort_values("moran_i", ascending=False)["gene"].head(4).tolist()
    genes = [g for g in genes if g in adata.var_names]
    xy = _coords(adata)
    fig, axes = plt.subplots(1, max(1, len(genes)), figsize=(3.2 * max(1, len(genes)), 3.2), squeeze=False)
    for ax, g in zip(axes[0], genes):
        vals = adata[:, g].X
        vals = np.asarray(vals.toarray() if hasattr(vals, "toarray") else vals).ravel()
        sc = ax.scatter(xy[:, 0], xy[:, 1], s=7, c=vals, cmap=CMAP, linewidths=0)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_title(g, loc="left", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
    if not genes:
        axes[0, 0].text(0.5, 0.5, "no SVG to plot", ha="center", va="center")
    fig.suptitle("Spatial expression of top SVG (log-normalized)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout()
    _save(fig, out_dir, "13_svg_spatial_maps",
          "top SVG 空间表达图", "Spatial maps of top SVGs",
          f"展示 Moran's I 最高的 {len(genes)} 个基因在组织坐标上的表达（log-normalized）；色阶深表示表达高。",
          f"Log-normalized expression of the top {len(genes)} Moran's I genes on tissue coordinates.",
          "若高表达区域与形态学解剖区一致，则支持该基因为空间模式基因。",
          "Concordance with anatomical regions supports spatial patterning.",
          kind="svg")


def plot_nhood_heatmap(nhood: pd.DataFrame, out_dir: Path) -> None:
    if nhood is None or nhood.empty:
        fig, ax = plt.subplots(figsize=(4, 2.5))
        ax.text(0.5, 0.5, "neighbourhood enrichment unavailable", ha="center", va="center")
        _save(fig, out_dir, "14_nhood_enrichment",
              "邻域富集热图", "Neighbourhood enrichment heatmap",
              "邻域富集未产生有效结果。", "Neighbourhood enrichment produced no valid result.",
              "不适用。", "Not applicable.", kind="neighborhood")
        return
    clusters = sorted(set(nhood["source"]).union(set(nhood["target"])))
    mat = np.zeros((len(clusters), len(clusters)))
    idx = {c: i for i, c in enumerate(clusters)}
    for _, r in nhood.iterrows():
        mat[idx[str(r["source"])], idx[str(r["target"])]] = float(r["zscore"])
    fig, ax = plt.subplots(figsize=(max(4.6, 0.35 * len(clusters) + 1.5), max(4.0, 0.35 * len(clusters) + 1.2)))
    vmax = max(3.0, float(np.nanmax(np.abs(mat))) if mat.size else 3.0)
    im = ax.imshow(mat, cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(clusters))); ax.set_xticklabels(clusters, rotation=90, fontsize=6)
    ax.set_yticks(range(len(clusters))); ax.set_yticklabels(clusters, fontsize=6)
    ax.set_title("Neighbourhood enrichment (z-score)", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    _save(fig, out_dir, "14_nhood_enrichment",
          "空间邻域富集热图", "Spatial neighbourhood enrichment",
          "热图行/列为空间域，颜色为邻域富集 z-score（置换检验）；正 z 表示两域相邻次数高于随机。",
          "Rows/columns are spatial domains; color is neighbourhood enrichment z-score from permutation test.",
          "沿对角线或非对角出现高 z 值表示同域聚集或特定域彼此相邻。",
          "High diagonal or off-diagonal z-scores indicate self-clustering or specific adjacency.",
          kind="neighborhood")


def plot_cooccurrence(cooc: pd.DataFrame, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    if cooc is not None and not cooc.empty:
        for i, (g, sub) in enumerate(cooc.groupby("gene")):
            ax.plot(sub["distance"], sub["value"], marker="o", ms=2.5, lw=1.2, color=PALETTE[i % len(PALETTE)], label=str(g))
        ax.set_xlabel("Distance (pixels or grid units)")
        ax.set_ylabel("Conditional co-occurrence")
        ax.set_title("Co-occurrence of spatial domains", loc="left")
        if cooc["gene"].nunique() <= 12:
            ax.legend(fontsize=6, ncol=2)
    else:
        ax.text(0.5, 0.5, "co-occurrence unavailable", ha="center", va="center")
    _save(fig, out_dir, "15_co_occurrence",
          "空间域共现分析", "Spatial domain co-occurrence",
          "展示各空间域在不同空间距离上的条件共现概率；距离单位由坐标决定（Visium 通常为像素/实验坐标）。",
          "Conditional co-occurrence probability of each domain across spatial distances.",
          "曲线随距离快速下降表示该域在空间上较紧凑；平缓延伸表示分布更广。",
          "A fast decay indicates a compact domain; a slow decay indicates a broad distribution.",
          kind="neighborhood")


def plot_canonical_markers(adata, out_dir: Path, marker_genes: list[str]) -> dict:
    xy = _coords(adata)
    present = []
    lookup = {str(g).lower(): str(g) for g in adata.var_names}
    for g in marker_genes:
        if str(g).lower() in lookup:
            present.append(lookup[str(g).lower()])
    present = present[:4]
    stats = {}
    fig, axes = plt.subplots(1, missing := 4, figsize=(12.4, 3.2), squeeze=False)
    for i, ax in enumerate(axes[0]):
        if i >= len(present):
            ax.axis("off")
            continue
        g = present[i]
        vals = adata[:, g].X
        vals = np.asarray(vals.toarray() if hasattr(vals, "toarray") else vals).ravel()
        sc = ax.scatter(xy[:, 0], xy[:, 1], s=7, c=vals, cmap=CMAP, linewidths=0)
        ax.set_aspect("equal"); ax.invert_yaxis()
        ax.set_title(g, loc="left", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
        stats[g] = {"present": True}
    fig.suptitle("Canonical spatial markers (log-normalized expression)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout()
    _save(fig, out_dir, "16_canonical_marker_maps",
          "经典解剖标志基因空间图", "Canonical anatomical marker maps",
          f"展示输入基因中存在的经典标志基因（{', '.join(present) if present else '无'}）的空间表达；用于与解剖区域定性核对。",
          f"Spatial expression of canonical markers present in the input ({', '.join(present) if present else 'none'}).",
          "若 Prox1 位于海马、Satb2 位于皮层、Mbp/Plp1 位于白质，可支持空间定位合理；仅为计算可视化。",
          "Prox1 in hippocampus, Satb2 in cortex, Mbp/Plp1 in white matter supports plausible spatial mapping.",
          kind="markers")
    return stats


def plot_marker_spatial_grid(adata, svg: pd.DataFrame, out_dir: Path) -> None:
    genes = svg.sort_values("moran_i", ascending=False)["gene"].head(6).tolist()
    genes = [g for g in genes if g in adata.var_names]
    if not genes:
        return
    xy = _coords(adata)
    ncol = 3
    nrow = int(math.ceil(len(genes) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(9.6, 3.0 * nrow), squeeze=False)
    for i, ax in enumerate(axes.flat):
        if i >= len(genes):
            ax.axis("off"); continue
        g = genes[i]
        vals = adata[:, g].X
        vals = np.asarray(vals.toarray() if hasattr(vals, "toarray") else vals).ravel()
        ax.scatter(xy[:, 0], xy[:, 1], s=6, c=vals, cmap=CMAP, linewidths=0)
        ax.set_aspect("equal"); ax.invert_yaxis()
        ax.set_title(g, loc="left", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("Top SVG spatial grids (log-normalized)", x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout()
    _save(fig, out_dir, "17_top_svg_grid",
          "top SVG 空间小图网格", "Spatial grid of top SVGs",
          "按 3 列网格展示 top 6 空间可变基因的表达分布，用于快速比较不同基因的空间模式。",
          "Top 6 spatially variable genes in a 3-column grid for pattern comparison.",
          "观察不同基因高表达区域的空间关系。",
          "Inspect spatial relationships among high-expression regions.",
          kind="svg")


def plot_cluster_layer_table(adata, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(5.4, 3.6))
    if "layer" in adata.obs and adata.obs["layer"].notna().any():
        tab = pd.crosstab(adata.obs["spatial_cluster"].astype(str), adata.obs["layer"].astype(str))
        im = ax.imshow(tab.values, aspect="auto", cmap=CMAP)
        ax.set_xticks(range(len(tab.columns))); ax.set_xticklabels(tab.columns, rotation=45, ha="right", fontsize=7)
        ax.set_yticks(range(len(tab.index))); ax.set_yticklabels(tab.index, fontsize=7)
        ax.set_title("Spatial domain vs provided labels", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="spots")
    else:
        sizes = adata.obs["spatial_cluster"].astype(str).value_counts()
        _save_bar(ax, sizes.index.tolist(), sizes.values.tolist())
        ax.set_ylabel("Spots")
        ax.set_title("Spots per spatial domain", loc="left")
    _save(fig, out_dir, "18_domain_composition",
          "空间域组成对照", "Spatial domain composition",
          "若提供人工层标注，展示空间域与标注的交叉表；否则展示各空间域 spot 数。",
          "Cross-tabulation of spatial domains with provided labels, or spot counts per domain.",
          "若空间域与层标注呈块对角对应，说明域与人工分层一致。",
          "Block-diagonal agreement supports concordance with reference layers.",
          kind="clustering")


def plot_spatial_metrics(metrics: dict, out_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(4.8, 3.0))
    labels, vals = [], []
    for k, v in metrics.items():
        if isinstance(v, (int, float)) and not (isinstance(v, float) and math.isnan(v)):
            labels.append(k); vals.append(float(v))
    if labels:
        _save_bar(ax, labels, vals)
        ax.set_ylim(0, max(1.0, max(vals) * 1.15))
        ax.set_ylabel("score")
        ax.set_title("Spatial evaluation metrics", loc="left")
    else:
        ax.text(0.5, 0.5, "no evaluation labels", ha="center", va="center")
    _save(fig, out_dir, "19_spatial_metrics",
          "空间评估指标", "Spatial evaluation metrics",
          "展示可用的空间评估指标（如对人工标注的 ARI/NMI 或与参考引擎的一致性）；无标注时仅作占位说明。",
          "Available spatial evaluation metrics (e.g., ARI/NMI vs labels or reference engine).",
          "仅反映计算一致性，不等同于生物学真实性。",
          "Reflects computational concordance, not biological truth.",
          kind="evaluation")


def plot_hne_overlay(adata, out_dir: Path, input_path: str | Path | None) -> bool:
    """Overlay spot coordinates on H&E image when available in uns['spatial']."""
    if "spatial" not in adata.uns or not isinstance(adata.uns["spatial"], dict) or not adata.uns["spatial"]:
        return False
    try:
        lib = next(iter(adata.uns["spatial"].keys()))
        images = adata.uns["spatial"][lib].get("images", {})
        scalef = adata.uns["spatial"][lib].get("scalefactors", {})
        img_key = "hires" if "hires" in images and images.get("hires") is not None else ("lowres" if "lowres" in images and images.get("lowres") is not None else None)
        img = images.get(img_key) if img_key else None
        if img is None:
            return False
        xy = _coords(adata)
        sf = float(scalef.get("tissue_hires_scalef" if img_key == "hires" else "tissue_lowres_scalef", 1.0))
        fig, ax = plt.subplots(figsize=(5.2, 5.0))
        ax.imshow(img)
        ax.scatter(xy[:, 0] * sf, xy[:, 1] * sf, s=7, c=adata.obs["spatial_cluster"].astype("category").cat.codes,
                   cmap=theme.categorical_listed_cmap(), alpha=0.75, linewidths=0)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title("Spatial domains overlaid on tissue image", loc="left")
        _save(fig, out_dir, "20_hne_overlay",
              "空间域与组织图像叠加", "Spatial domains overlaid on tissue image",
              "将空间域 spot 叠加在输入自带的组织图像上（若存在）；图像缩放使用 uns['spatial'] 中 scalefactors。",
              "Spatial domains overlaid on the tissue image when present, scaled with stored scalefactors.",
              "检查聚类区域是否与组织形态结构吻合。",
              "Check whether domains align with tissue morphology.",
              kind="overlay")
        return True
    except Exception:
        return False