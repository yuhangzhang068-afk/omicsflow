"""Figures for the scrna delivery package (matplotlib only, Agg backend).

Every figure is saved as PNG under ``<out>/figures`` and registered in
``figures/figures_manifest.json`` with bilingual titles, captions and reading guides.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from .. import theme

FIGURE_DPI = int(theme.figure_spec()["dpi"])
PALETTE = theme.categorical_palette()


def _setup():
    theme.apply_rcparams(plt)
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["savefig.bbox"] = "tight"


class FigureBook:
    def __init__(self, out_root: Path):
        _setup()
        self.out_root = Path(out_root)
        self.figdir = self.out_root / "figures"
        self.figdir.mkdir(parents=True, exist_ok=True)
        self.entries: list[dict] = []

    def add(self, fig, fid: str, title_zh: str, title_en: str, caption_zh: str, caption_en: str,
            how_zh: str, how_en: str, ftype: str) -> str:
        rel = f"figures/{fid}.png"
        rel_pdf = f"figures/{fid}.pdf"
        path = self.out_root / rel
        fig.savefig(path, dpi=FIGURE_DPI, metadata={"Software": "omicsflow"},
                    facecolor="white")
        plt.close(fig)
        self.entries.append({
            "id": fid, "path": rel, "pdf": rel_pdf,
            "file_png": rel, "file_pdf": rel_pdf,
            "title_zh": title_zh, "title_en": title_en,
            "caption_zh": caption_zh, "caption_en": caption_en,
            "how_to_read_zh": how_zh, "how_to_read_en": how_en, "type": ftype,
        })
        return rel

    def write_manifest(self) -> Path:
        path = self.figdir / "figures_manifest.json"
        path.write_text(json.dumps(self.entries, ensure_ascii=False, indent=2) + "\n",
                        encoding="utf-8")
        return path


def _scatter_2d(ax, x, y, labels, title, s=4, alpha=0.7, legend=True, max_legend=15):
    labels = pd.Series(labels).astype(str).to_numpy()
    cats = sorted(pd.unique(labels), key=lambda v: (len(v), v))
    for i, cat in enumerate(cats):
        m = labels == cat
        ax.scatter(x[m], y[m], s=s, alpha=alpha, label=cat, color=PALETTE[i % len(PALETTE)],
                   linewidths=0, rasterized=True)
    ax.set_title(title)
    if legend and len(cats) <= max_legend:
        ax.legend(markerscale=2.5, frameon=False, fontsize=7, loc="center left",
                  bbox_to_anchor=(1.0, 0.5), title="")
    ax.set_xticks([])
    ax.set_yticks([])


def plot_qc(qb: FigureBook, qc_tables: dict, qc: dict):
    df = qc_tables["cell_qc"]
    th = qc["mad_thresholds"]

    # 1) feature/count violins before filtering
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.2))
    for ax, col, label in ((axes[0], "n_feature", "nFeature (genes/cell)"),
                           (axes[1], "n_count", "nCount (UMI/cell)")):
        vals = np.log1p(df[col].to_numpy(dtype=float))
        ax.violinplot(vals, showmedians=True, showextrema=False)
        ax.set_ylabel("log1p")
        ax.set_title(label)
        ax.set_xticks([1]); ax.set_xticklabels([col])
        bound = th.get(col, {}).get("lower_value")
        if bound is not None:
            ax.axhline(np.log1p(bound), color=theme.up_color(), ls="--", lw=1,
                       label=f"lower threshold = {bound:.1f}")
            ax.legend(frameon=False, fontsize=7)
    qb.add(fig, "qc_violin_features_counts", "质控：基因数与 UMI 数分布",
           "QC: genes and UMI counts per cell",
           "过滤前每个细胞检出基因数（nFeature）与总 UMI（nCount）的 log1p 分布；虚线为 MAD 自适应下界阈值。",
           "log1p distribution of detected genes (nFeature) and total UMI (nCount) before filtering; dashed line = MAD adaptive lower threshold.",
           "分布左侧长尾低值细胞被判定为低质量并剔除；阈值数值见 02.QC/qc.json。",
           "Cells in the left low tail are removed as low quality; thresholds are in 02.QC/qc.json.",
           "qc")

    # 2) MT/ribo violins
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.2))
    for ax, col, label in ((axes[0], "pct_mt", "Mitochondrial %"),
                           (axes[1], "pct_ribo", "Ribosomal %")):
        vals = df[col].to_numpy(dtype=float)
        ax.violinplot(vals, showmedians=True, showextrema=False)
        ax.set_title(label)
        ax.set_xticks([1]); ax.set_xticklabels([col])
        upper = th.get(col, {}).get("upper_value")
        applied = th.get(col, {}).get("applied", False)
        if upper is not None and applied:
            ax.axhline(upper, color=theme.up_color(), ls="--", lw=1, label=f"upper = {upper:.2f}%")
            ax.legend(frameon=False, fontsize=7)
    qb.add(fig, "qc_violin_mt_ribo", "质控：线粒体与核糖体比例分布",
           "QC: mitochondrial and ribosomal fraction",
           "过滤前每个细胞的线粒体基因比例与核糖体基因比例；线粒体比例高于 MAD 上界阈值的细胞被剔除，核糖体比例仅记录不用于过滤。",
           "Mitochondrial and ribosomal transcript fractions before filtering; cells above the MAD upper threshold for mitochondrial fraction are removed; ribosomal fraction is recorded only.",
           "线粒体比例右侧长尾代表破损/低质量细胞；核糖体比例高可能是细胞状态，故不剔除。",
           "The right tail of mitochondrial fraction indicates damaged cells; high ribosomal fraction may reflect cell state and is not filtered.",
           "qc")

    # 3) nCount vs nFeature scatter coloured by QC pass
    fig, ax = plt.subplots(figsize=(5.0, 3.8))
    passed = df["pass_qc"].astype(bool).to_numpy()
    ax.scatter(df.loc[passed, "n_count"], df.loc[passed, "n_feature"], s=3, alpha=0.5,
               color=theme.down_color(), label=f"passed QC (n={int(passed.sum())})", rasterized=True)
    if (~passed).any():
        ax.scatter(df.loc[~passed, "n_count"], df.loc[~passed, "n_feature"], s=6, alpha=0.8,
                   color=theme.up_color(), label=f"removed (n={int((~passed).sum())})", rasterized=True)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("nCount (log scale)"); ax.set_ylabel("nFeature (log scale)")
    ax.set_title("QC scatter: nCount vs nFeature")
    ax.legend(frameon=False)
    qb.add(fig, "qc_ncount_nfeature_scatter", "质控散点：UMI 数与基因数",
           "QC scatter: UMI counts vs detected genes",
           "每个细胞的 UMI 总数与检出基因数（双对数）；蓝点为通过质控的细胞，红点为被 MAD 阈值剔除的细胞。",
           "Total UMI vs detected genes per cell (log-log); blue = passed QC, red = removed by MAD thresholds.",
           "双对数坐标下正常细胞呈对角线带状；偏离带外或计数极低的点被阈值剔除。",
           "Normal cells form a diagonal band on log-log axes; off-band or very low-count cells are removed.",
           "qc")

    # 4) filter summary bar
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    labels = ["raw cells", "after QC", "after doublets"]
    vals = [qc["n_cells_raw"], qc["n_cells_after_qc_filter"], qc["n_cells_filtered"]]
    bars = ax.bar(labels, vals, color=[theme.down_color(), theme.categorical(2), theme.down_color()])
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v, str(v), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("cells")
    ax.set_title(f"Cell filtering (genes {qc['n_genes_raw']} -> {qc['n_genes_filtered']})")
    qb.add(fig, "qc_filter_bar", "质控：细胞与基因过滤前后数量",
           "QC: cells and genes before/after filtering",
           f"原始 {qc['n_cells_raw']} 个细胞，MAD 质控后 {qc['n_cells_after_qc_filter']} 个，去除双细胞后 {qc['n_cells_filtered']} 个；基因由 {qc['n_genes_raw']} 过滤为 {qc['n_genes_filtered']}。",
           f"{qc['n_cells_raw']} raw cells, {qc['n_cells_after_qc_filter']} after MAD QC, {qc['n_cells_filtered']} after doublet removal; genes {qc['n_genes_raw']} -> {qc['n_genes_filtered']}.",
           "柱高为细胞数；上方数字为实际细胞数，基因过滤在 02.QC/qc.json 中记录。",
           "Bar height = cell count; gene filtering is recorded in 02.QC/qc.json.",
           "qc")

    # 5) doublet score histogram
    dbl = qc_tables["doublets"]
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    scores = pd.to_numeric(dbl["doublet_score"], errors="coerce").dropna().to_numpy()
    if scores.size:
        ax.hist(scores, bins=40, color=theme.categorical(3), alpha=0.85)
        ax.set_xlabel("scrublet doublet score"); ax.set_ylabel("cells")
        ax.set_title(f"Doublet scores (predicted doublets = {qc['doublet_count']})")
    else:
        ax.text(0.5, 0.5, "doublet detection not run", ha="center", va="center")
        ax.set_title("Doublet scores (not run)")
    qb.add(fig, "qc_doublet_hist", "质控：双细胞得分分布",
           "QC: doublet score distribution",
           f"scrublet 双细胞得分直方图；预测双细胞 {qc['doublet_count']} 个（{qc['doublet_rate'] * 100:.2f}%），已在后续分析中剔除。",
           f"Histogram of scrublet doublet scores; {qc['doublet_count']} predicted doublets ({qc['doublet_rate'] * 100:.2f}%) were removed.",
           "右侧高分峰为疑似双细胞/多细胞液滴；阈值由 scrublet 自动确定并随 qc.json 记录。",
           "The high-score right tail are likely doublets/multiplets; scrublet determines the threshold (recorded in qc.json).",
           "qc")


def plot_hvg_pca(qb: FigureBook, adata, info_pre: dict):
    hv = info_pre["hvg_table"].copy()
    fig, ax = plt.subplots(figsize=(5.4, 3.8))
    from .hvg_axes import positive_pairs
    pairs = positive_pairs(hv)
    if not pairs.empty:
        hv = pairs
        ax.scatter(hv["means"], hv["variances"], s=4, alpha=0.4, color=theme.neutral_color(),
                   label="other genes", rasterized=True)
        hi = hv["highly_variable"].astype(bool)
        ax.scatter(hv.loc[hi, "means"], hv.loc[hi, "variances"], s=5, alpha=0.7,
                   color=theme.up_color(), label=f"HVG top {int(hi.sum())}", rasterized=True)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("mean expression"); ax.set_ylabel("variance")
        ax.legend(frameon=False)
    else:
        ax.text(0.5, 0.5, "HVG statistics unavailable", ha="center", va="center")
    ax.set_title(f"HVG selection ({info_pre['hvg']['params']['flavor']}, n={info_pre['hvg']['n_hvg']})")
    qb.add(fig, "hvg_mean_variance", "高变基因选择",
           "Highly variable gene selection",
           f"基因平均表达与方差的关系（对数坐标）；红色为选出的前 {info_pre['hvg']['n_hvg']} 个高变基因（flavor={info_pre['hvg']['params']['flavor']}）。",
           f"Mean expression vs variance (log axes); red = top {info_pre['hvg']['n_hvg']} highly variable genes (flavor={info_pre['hvg']['params']['flavor']}).",
           "高变基因沿纵向方差高处以红色显示，用于后续 PCA；完整列表见 03.Normalization_HVG/hvg.tsv。",
           "HVGs are highlighted in red above the mean-variance trend; full list in 03.Normalization_HVG/hvg.tsv.",
           "hvg")

    var = info_pre["pca_variance_table"]
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    ax.plot(var["pc"], var["variance_ratio"] * 100, marker="o", ms=3, color=theme.down_color())
    ax.set_xlabel("principal component"); ax.set_ylabel("variance explained (%)")
    ax.set_title("PCA scree plot")
    ax.axhline(0, color="black", lw=0.5)
    qb.add(fig, "pca_variance_ratio", "PCA 碎石图",
           "PCA scree plot",
           f"前 {len(var)} 个主成分解释的方差比例；主成分数固定为 {info_pre['pca']['n_comps']}。",
           f"Variance explained by the top {len(var)} principal components (n_comps={info_pre['pca']['n_comps']}).",
           "前几个主成分通常解释主要细胞类型差异，之后曲线趋于平缓（拐点）。",
           "The leading PCs capture major cell-type variation and the curve flattens after the elbow.",
           "pca")

    pc = adata.obsm["X_pca"]
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    _scatter_2d(ax, pc[:, 0], pc[:, 1], adata.obs["cluster"], f"PCA (coloured by Leiden cluster)", s=4)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    qb.add(fig, "pca_scatter", "PCA 散点图（按簇着色）",
           "PCA scatter coloured by cluster",
           "前两个主成分上的细胞分布，颜色对应 Leiden 聚类簇。",
           "Cells on the first two principal components, coloured by Leiden cluster.",
           "空间上分离的点团对应表达谱差异明显的细胞群；簇边界与 Leiden 聚类结果对照阅读。",
           "Separated clouds correspond to distinct expression profiles; compare with the Leiden cluster labels.",
           "pca")


def plot_integration(qb: FigureBook, adata, info_pre: dict):
    integ = info_pre["integration"]
    if not integ.get("performed"):
        return
    bcol = integ["batch_column"]
    batches = adata.obs[bcol].astype(str).to_numpy()
    umap = adata.obsm["X_umap"]
    # pre/post embeddings: UMAP computed on integrated rep; show PCA vs harmony in PCA space?
    # Use the same UMAP coordinates, colour by batch before/after is misleading; instead show
    # kNN mixing bar + batch distribution on PCA (before) and Harmony (after).
    for tag, key, title in (("before", "X_pca", "Before integration (PCA, coloured by batch)"),
                            ("after", "X_pca_harmony", "After Harmony integration (coloured by batch)")):
        emb = adata.obsm[key]
        fig, ax = plt.subplots(figsize=(4.8, 3.8))
        _scatter_2d(ax, emb[:, 0], emb[:, 1], batches, title, s=4)
        ax.set_xlabel("dim 1"); ax.set_ylabel("dim 2")
        qb.add(fig, f"integration_{tag}", f"整合{'前' if tag == 'before' else '后'}：按批次着色",
               f"{'Before' if tag == 'before' else 'After'} integration: batch colours",
               f"Harmony 整合{'前（PCA）' if tag == 'before' else '后（Harmony）'}细胞在低维空间按批次列 {bcol} 着色；批次混合度整合前 {integ['before']['batch_mixing_score']}，整合后 {integ['after']['batch_mixing_score']}。",
               f"Cells coloured by batch column {bcol} {'before (PCA)' if tag == 'before' else 'after (Harmony)'} integration; batch mixing score {integ['before']['batch_mixing_score']} -> {integ['after']['batch_mixing_score']}.",
               "不同颜色的点若充分交叠说明批次效应被减弱；若按颜色分开则仍有批次残留，解读组间差异时需谨慎。",
               "Overlapping colours indicate reduced batch effect; separated colours indicate residual batch structure to consider when interpreting group differences.",
               "integration")
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    before, after = integ["before"], integ["after"]
    metrics = ["batch_mixing_score", "iLISI"]
    x = np.arange(len(metrics))
    ax.bar(x - 0.2, [before.get(m) or 0 for m in metrics], width=0.4, label="before", color=theme.categorical(2))
    ax.bar(x + 0.2, [after.get(m) or 0 for m in metrics], width=0.4, label="after", color=theme.down_color())
    ax.set_xticks(x); ax.set_xticklabels(metrics)
    ax.set_ylim(0, 1.05); ax.set_ylabel("score (0-1, higher = better mixing)")
    ax.legend(frameon=False)
    ax.set_title(f"Harmony batch mixing ({integ['n_batches']} batches)")
    qb.add(fig, "integration_mixing_bar", "整合前后批次混合度",
           "Batch mixing before/after integration",
           f"Harmony 整合前后批次混合度（1-|batch silhouette|）与归一化 iLISI：{before.get('batch_mixing_score')} → {after.get('batch_mixing_score')}；iLISI {before.get('iLISI')} → {after.get('iLISI')}。",
           f"Batch mixing score (1-|batch silhouette|) and normalized iLISI before -> after Harmony: {before.get('batch_mixing_score')} -> {after.get('batch_mixing_score')}; iLISI {before.get('iLISI')} -> {after.get('iLISI')}.",
           "柱越高表示批次混合越好（1 为完全混合）；指标定义见 04.Integration/README.md。",
           "Higher bars mean better mixing (1 = perfectly mixed); metric definitions are in 04.Integration/README.md.",
           "integration")


def plot_clustering(qb: FigureBook, adata, info_pre: dict):
    umap = adata.obsm["X_umap"]
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    _scatter_2d(ax, umap[:, 0], umap[:, 1], adata.obs["cluster"],
                f"UMAP + Leiden (resolution {info_pre['clustering']['resolution_primary']})", s=3)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    qb.add(fig, "umap_clusters", "UMAP 聚类图",
           "UMAP coloured by Leiden cluster",
           f"UMAP 降维上按 Leiden 簇（分辨率 {info_pre['clustering']['resolution_primary']}，共 {info_pre['clustering']['n_clusters']} 簇）着色。",
           f"UMAP embedding coloured by Leiden clusters (resolution {info_pre['clustering']['resolution_primary']}, {info_pre['clustering']['n_clusters']} clusters).",
           "每种颜色为一个簇；簇间距离只作定性参考，聚类成员关系见 05.DimReduction_Clustering/clusters.tsv。",
           "Each colour is a cluster; inter-cluster distances are qualitative only; membership is in 05.DimReduction_Clustering/clusters.tsv.",
           "clustering")

    if "X_tsne" in adata.obsm:
        tsne = adata.obsm["X_tsne"]
        fig, ax = plt.subplots(figsize=(5.0, 4.0))
        _scatter_2d(ax, tsne[:, 0], tsne[:, 1], adata.obs["cluster"], "t-SNE coloured by Leiden cluster", s=3)
        ax.set_xlabel("t-SNE1"); ax.set_ylabel("t-SNE2")
        qb.add(fig, "tsne_clusters", "t-SNE 聚类图",
               "t-SNE coloured by Leiden cluster",
               "t-SNE 降维上按同一套 Leiden 簇着色，作为 UMAP 的独立降维对照。",
               "t-SNE embedding coloured by the same Leiden clusters, an independent 2D embedding for comparison with UMAP.",
               "局部邻近结构应与 UMAP 一致；两图不一致处提示降维不稳定性。",
               "Local neighbourhood structure should agree with UMAP; disagreements flag embedding instability.",
               "clustering")

    scan = info_pre["resolution_scan"]
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.2))
    axes[0].plot(scan["resolution"], scan["n_clusters"], marker="o", color=theme.down_color())
    axes[0].set_xlabel("Leiden resolution"); axes[0].set_ylabel("number of clusters")
    axes[0].set_title("Resolution scan: cluster count")
    axes[1].errorbar(scan["resolution"], scan["stability_ari_median"],
                     yerr=[scan["stability_ari_median"] - scan["stability_ari_min"],
                           np.zeros(len(scan))], marker="o", color=theme.up_color(), capsize=3)
    axes[1].set_xlabel("Leiden resolution"); axes[1].set_ylabel("stability ARI (median, min)")
    axes[1].set_title("80% subsampling stability")
    axes[1].set_ylim(0, 1.02)
    qb.add(fig, "resolution_scan", "Leiden 分辨率扫描与稳定性",
           "Leiden resolution scan and stability",
           f"分辨率 {', '.join(str(r) for r in info_pre['clustering']['resolutions'])} 下的簇数（左）与 80% 子采样重复聚类 ARI 中位数及最小值（右）；主结果采用分辨率 {info_pre['clustering']['resolution_primary']}。",
           f"Number of clusters across resolutions {', '.join(str(r) for r in info_pre['clustering']['resolutions'])} (left) and ARI of 80% subsampling re-clustering (median and min, right); primary resolution = {info_pre['clustering']['resolution_primary']}.",
           "左图平缓区间说明簇数对分辨率不敏感；右图 ARI 越接近 1 说明聚类越稳定。",
           "A plateau in the left panel indicates resolution-insensitive cluster count; ARI near 1 on the right indicates stable clusters.",
           "clustering")


def plot_markers(qb: FigureBook, adata, markers: pd.DataFrame, tables_ann: dict):
    top_per_cluster = markers.groupby("cluster", sort=False).head(4)
    clusters = [c for c in pd.unique(markers["cluster"].astype(str))]
    genes = list(dict.fromkeys(top_per_cluster["gene"].astype(str)))
    genes = [g for g in genes if g in adata.var_names]
    if not genes:
        return
    X = adata[:, genes].layers["lognorm"]
    X = np.asarray(X.todense(), dtype=np.float32) if sp.issparse(X) else np.asarray(X, dtype=np.float32)
    cl = adata.obs["cluster"].astype(str).to_numpy()
    cl_list = sorted(np.unique(cl), key=lambda v: (len(v), v))

    # mean expression per cluster
    means = np.vstack([X[cl == c].mean(axis=0) for c in cl_list])
    pct = np.vstack([(X[cl == c] > 0).mean(axis=0) for c in cl_list])

    # dot plot
    fig, ax = plt.subplots(figsize=(max(6.5, 0.28 * len(genes) + 1.5), max(3.0, 0.35 * len(cl_list) + 1.5)))
    sc = ax.scatter(np.tile(np.arange(len(genes)), len(cl_list)),
                    np.repeat(np.arange(len(cl_list)), len(genes)),
                    s=(pct.ravel() * 90 + 2), c=means.ravel(), cmap=theme.continuous_cmap(), edgecolors="none")
    ax.set_xticks(np.arange(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=6.5)
    ax.set_yticks(np.arange(len(cl_list))); ax.set_yticklabels([f"cluster {c}" for c in cl_list], fontsize=7)
    ax.set_title("Marker dot plot (top markers per cluster)")
    cb = plt.colorbar(sc, ax=ax, fraction=0.025, pad=0.01); cb.set_label("mean log1p expression")
    qb.add(fig, "markers_dotplot", "标志基因点图",
           "Marker gene dot plot",
           "各簇前 4 个 Wilcoxon 标志基因的平均表达（颜色）与检出比例（点大小）。",
           "Mean expression (colour) and fraction of expressing cells (dot size) for the top 4 Wilcoxon markers per cluster.",
           "某簇在某基因上呈大而亮的点表示该基因为该簇标志基因；行对应簇，列对应基因。",
           "A large, bright dot for a cluster-gene pair marks a cluster-specific marker; rows = clusters, columns = genes.",
           "markers")

    # heatmap of scaled cluster means
    z = (means - means.mean(axis=0)) / (means.std(axis=0) + 1e-9)
    fig, ax = plt.subplots(figsize=(max(6.5, 0.28 * len(genes) + 1.5), max(3.0, 0.35 * len(cl_list) + 1.5)))
    im = ax.imshow(z, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2, vmax=2)
    ax.set_xticks(np.arange(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=6.5)
    ax.set_yticks(np.arange(len(cl_list))); ax.set_yticklabels([f"cluster {c}" for c in cl_list], fontsize=7)
    ax.set_title("Marker heatmap (row-scaled mean expression)")
    cb = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label("z-score of cluster mean")
    qb.add(fig, "markers_heatmap", "标志基因热图",
           "Marker gene heatmap",
           "各簇标志基因平均表达的列标准化 z 分数（每簇前 4 个基因）。",
           "Column-scaled z-scores of mean expression for the top markers of each cluster (top 4 per cluster).",
           "红色为该簇高表达，蓝色为低表达；沿对角线出现的红色块说明簇间标志清晰。",
           "Red = high in that cluster, blue = low; a red block along the diagonal indicates distinct cluster markers.",
           "markers")

    # violin: top 1 marker per cluster
    top1 = markers.groupby("cluster", sort=False).head(1)
    top1 = top1[top1["gene"].isin(adata.var_names)]
    if not top1.empty:
        n = len(top1)
        ncols = min(4, n); nrows = int(np.ceil(n / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(2.6 * ncols, 2.3 * nrows))
        axes = np.atleast_1d(axes).ravel()
        for i, (_, row) in enumerate(top1.iterrows()):
            gene = str(row["gene"]); cl_id = str(row["cluster"])
            vals = X[:, genes.index(gene)] if gene in genes else None
            if vals is None:
                continue
            ax = axes[i]
            data = [vals[cl == c] for c in cl_list]
            # subsample large groups for plotting speed
            data = [d if len(d) <= 2500 else d[:: max(1, len(d) // 2500)] for d in data]
            ax.violinplot(data, showmedians=True, showextrema=False)
            ax.set_xticks(np.arange(1, len(cl_list) + 1))
            ax.set_xticklabels(cl_list, fontsize=6)
            ax.set_title(f"{gene} (cluster {cl_id} marker)", fontsize=8)
        for j in range(n, len(axes)):
            axes[j].axis("off")
        qb.add(fig, "markers_violin", "标志基因小提琴图",
               "Top marker violin plots",
               "每个簇排名第 1 的标志基因在各簇中的 log1p 表达分布，用于检查特异性。",
               "Expression distribution (log1p) of the top-1 marker of each cluster across all clusters.",
               "若某基因在其对应簇中明显高于其他簇，则支持该标志的特异性；横轴为簇编号。",
               "A gene clearly higher in its own cluster than others supports specificity; x-axis = cluster id.",
               "markers")

    # marker rank plot (top 3 per cluster score)
    topn = markers.groupby("cluster", sort=False).head(3).copy()
    fig, ax = plt.subplots(figsize=(6.0, 0.3 * len(topn) + 1.2))
    y = np.arange(len(topn))
    ax.barh(y, topn["score"].astype(float), color=theme.down_color())
    ax.set_yticks(y); ax.set_yticklabels([f"{r.cluster}: {r.gene}" for r in topn.itertuples()], fontsize=6.5)
    ax.invert_yaxis(); ax.set_xlabel("Wilcoxon score")
    ax.set_title("Top markers per cluster (Wilcoxon score)")
    qb.add(fig, "markers_rank", "各簇前三个标志基因得分",
           "Top-3 markers per cluster by Wilcoxon score",
           "每个簇按 Wilcoxon 检验得分排序的前 3 个基因及其得分。",
           "Top 3 marker genes per cluster ranked by the Wilcoxon score.",
           "条形越长表示该基因在该簇相对其他簇的差异表达证据越强；完整表见 06.MarkerGenes/markers.tsv。",
           "Longer bars indicate stronger differential expression evidence; full table in 06.MarkerGenes/markers.tsv.",
           "markers")

    # annotation scores heatmap (cluster x cell type mean z-score)
    scores = tables_ann.get("cell_type_scores")
    if scores is not None and "cluster" in scores.columns:
        scores = scores.set_index("cluster")
    if scores is not None and scores.shape[1] > 0:
        fig, ax = plt.subplots(figsize=(1.0 * scores.shape[1] + 1.6, 0.4 * len(scores) + 1.4))
        im = ax.imshow(scores.to_numpy(dtype=float), aspect="auto", cmap=theme.diverging_cmap())
        ax.set_xticks(np.arange(scores.shape[1])); ax.set_xticklabels(scores.columns, rotation=45, ha="right", fontsize=7)
        ax.set_yticks(np.arange(len(scores))); ax.set_yticklabels([f"cluster {c}" for c in scores.index], fontsize=7)
        ax.set_title("Cell type annotation score (mean marker z-score)")
        plt.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
        qb.add(fig, "annotation_score_heatmap", "细胞类型注释得分热图",
               "Cell type annotation score heatmap",
               "各簇在 8 类 PBMC 标志基因打分上的平均 z 分数（红高蓝低）。",
               "Mean marker-panel z-score of each cluster across the 8 PBMC cell-type panels (red high, blue low).",
               "每行最高分的列即该簇的候选注释类型；若最高与次高差距小则置信度低，会被标为未注释。",
               "The highest-scoring column in each row is the candidate label; small gaps yield low confidence and are labelled unannotated.",
               "annotation")


def plot_annotation(qb: FigureBook, adata, tables_ann: dict, info_ann: dict):
    cell_table = tables_ann["cell_types"]
    umap = adata.obsm["X_umap"]
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    labels_plot = cell_table["cell_type"].astype(str).str.replace("未注释", "Unannotated", regex=False)
    _scatter_2d(ax, umap[:, 0], umap[:, 1], labels_plot, "UMAP coloured by cell type", s=3)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    qb.add(fig, "umap_celltypes", "UMAP 细胞类型注释图",
           "UMAP coloured by annotated cell type",
           f"UMAP 上按注释的细胞类型着色；赋值率 {info_ann['assigned_fraction'] * 100:.1f}%，未注释 {info_ann['n_unannotated']} 个细胞。",
           f"UMAP coloured by annotated cell type; {info_ann['assigned_fraction'] * 100:.1f}% of cells assigned, {info_ann['n_unannotated']} unannotated.",
           "同一颜色的细胞为同一注释类型；灰色/未注释点为置信度不足（<0.60 或 margin<0.05）未强行赋值的细胞。",
           "Same colour = same annotated type; unannotated cells had confidence <0.60 or margin <0.05 and were not force-labelled.",
           "annotation")

    ca = tables_ann["cluster_annotation"].copy()
    ca["cluster"] = ca["cluster"].astype(str)
    ca = ca.sort_values("cluster")
    conf_y = pd.to_numeric(ca["confidence"], errors="coerce").to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    colors = [theme.down_color() if c >= 0.60 else theme.up_color() for c in conf_y]
    bars = ax.bar(ca["cluster"], conf_y, color=colors, alpha=0.9)
    ax.axhline(0.60, color=theme.up_color(), ls="--", lw=1, label="confidence threshold 0.60")
    for b, c in zip(bars, conf_y):
        ax.text(b.get_x() + b.get_width() / 2, min(c + 0.02, 1.02), f"{c:.2f}", ha="center", va="bottom", fontsize=7)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel("cluster"); ax.set_ylabel("cluster confidence")
    ax.legend(frameon=False, fontsize=7)
    ax.set_title("Annotation confidence per cluster")
    qb.add(fig, "annotation_confidence_hist", "注释置信度分布",
           "Annotation confidence per cluster",
           "各簇注释相对置信度 top/(top+runner-up)；低于 0.60 的簇整簇标为“未注释”。",
           "Per-cluster annotation relative confidence top/(top+runner-up); clusters below 0.60 are labelled unannotated.",
           "柱越高说明该簇的标志基因面板越明确；虚线以下为证据不足。",
           "Higher bars indicate clearer marker-panel separation; dashed line marks the threshold.",
           "annotation")


def plot_composition(qb: FigureBook, tables_comp: dict):
    comp = tables_comp["composition"]
    if comp.empty:
        return
    comp = comp.copy()
    comp["cell_type"] = comp["cell_type"].astype(str).str.replace("未注释", "Unannotated", regex=False)
    groups = dict(zip(comp["sample"].astype(str), comp["group"].astype(str)))
    piv = comp.pivot_table(index="sample", columns="cell_type", values="proportion", fill_value=0.0)
    piv.index = piv.index.astype(str)
    order = sorted(piv.index, key=lambda s: (str(groups.get(s, "")), s))
    piv = piv.loc[order]
    fig, ax = plt.subplots(figsize=(max(5.5, 0.35 * len(order) + 2), 3.8))
    bottom = np.zeros(len(piv))
    types = list(piv.columns)
    x = np.arange(len(piv))
    for i, t in enumerate(types):
        vals = piv[t].to_numpy(dtype=float)
        ax.bar(x, vals, bottom=bottom, label=str(t), color=PALETTE[i % len(PALETTE)])
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels([f"{s}\n({groups.get(s, '')})" for s in piv.index], rotation=60, ha="right", fontsize=6.5)
    ax.set_ylabel("proportion of cells"); ax.set_ylim(0, 1)
    ax.legend(frameon=False, fontsize=6.5, ncol=2, loc="center left", bbox_to_anchor=(1.0, 0.5))
    ax.set_title("Cell type composition per sample")
    qb.add(fig, "composition_stacked_bar", "样本细胞组成堆叠柱图",
           "Cell type composition per sample",
           "每个样本中各类细胞的占比（按分组排序；样本名下方括号为分组）。",
           "Proportion of each cell type per sample (ordered by group; group in parentheses beneath sample names).",
           "比较同组样本间柱组成是否一致，以及组间某类细胞比例差异方向；统计检验结果见 09.Composition/composition_test.tsv。",
           "Compare composition consistency within groups and direction of between-group shifts; test results in 09.Composition/composition_test.tsv.",
           "composition")


def plot_de(qb: FigureBook, tables_de: dict, info_de: dict):
    de = tables_de["pseudobulk_de"]
    summary = tables_de["pseudobulk_summary"]
    if de is None or de.empty:
        return
    # summary bar
    tested = summary[summary["tested"].astype(bool)].copy() if len(summary) else pd.DataFrame()
    if tested.empty:
        return
    fig, ax = plt.subplots(figsize=(max(5.5, 0.6 * len(tested) + 1.5), 3.4))
    y = np.arange(len(tested))
    ax.barh(y, tested["n_up"].astype(float), color=theme.up_color(), label="up in target")
    ax.barh(y, -tested["n_down"].astype(float), color=theme.down_color(), label="down in target")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.cell_type} ({r.contrast})" for r in tested.itertuples()], fontsize=7)
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("number of significant genes (padj < 0.05)")
    ax.legend(frameon=False)
    ax.set_title("Pseudobulk DE summary per cell type")
    qb.add(fig, "de_summary_bar", "伪批量差异表达汇总",
           "Pseudobulk differential expression summary",
           "各细胞类型中伪批量 DESeq2 显著基因数（padj<0.05）：红色为目标组上调，蓝色为下调。",
           "Significant pseudobulk DESeq2 genes per cell type (padj<0.05): red up in target, blue down in target.",
           "横轴以 0 为界分别显示上/下调基因数；样本数不足 3 的细胞类型未检验、不显示。",
           "Bars show up/down counts around zero; cell types with <3 replicates per group were not tested.",
           "de")

    # volcano for the cell type with most significant genes
    best = tested.sort_values("n_significant", ascending=False).iloc[0]
    sub = de[(de["cell_type"].astype(str) == str(best["cell_type"])) &
             (de["contrast"].astype(str) == str(best["contrast"]))].copy()
    sub = sub.dropna(subset=["log2FoldChange", "padj"])
    sub["neglog10"] = -np.log10(np.clip(sub["padj"].astype(float), 1e-300, 1.0))
    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    colors = np.where(sub["direction"] == "up", theme.up_color(),
                      np.where(sub["direction"] == "down", theme.down_color(), theme.neutral_color()))
    ax.scatter(sub["log2FoldChange"], sub["neglog10"], s=6, c=colors, alpha=0.6, linewidths=0, rasterized=True)
    ax.axhline(-np.log10(0.05), color="black", ls="--", lw=0.8)
    ax.set_xlabel("log2 fold change (target / reference)")
    ax.set_ylabel("-log10 adjusted p")
    ax.set_title(f"Pseudobulk volcano: {best['cell_type']} ({best['contrast']})")
    top = sub.nsmallest(6, "padj")
    for _, r in top.iterrows():
        ax.annotate(str(r["gene"]), (float(r["log2FoldChange"]), float(r["neglog10"])),
                    fontsize=6, xytext=(3, 2), textcoords="offset points")
    qb.add(fig, "de_volcano", "伪批量差异表达火山图",
           "Pseudobulk DE volcano plot",
           f"显著基因最多的细胞类型 {best['cell_type']}（对比 {best['contrast']}）的火山图；横轴 log2 倍数变化，纵轴 -log10 校正 p 值，虚线为 padj=0.05。",
           f"Volcano plot for the cell type with most DE genes: {best['cell_type']} ({best['contrast']}); x = log2 fold change, y = -log10 adjusted p, dashed line = padj 0.05.",
           "右上红色为在目标组上调的显著基因，左上蓝色为下调；基因标签为 padj 最小的前 6 个。",
           "Top-right red = significant up in target, top-left blue = down; labels are the 6 smallest-padj genes.",
           "de")


def plot_enrichment(qb: FigureBook, tables_enr: dict):
    summary = tables_enr.get("enrichment_summary")
    if summary is None or summary.empty:
        return
    first = None
    for key, df in tables_enr.items():
        if key.startswith("gsea_") and not df.empty and "nes" in df.columns:
            first = df.copy(); break
    if first is not None:
        sub = first.head(12).copy()
        sub["label"] = sub["term"].astype(str).str.slice(0, 45)
        fig, ax = plt.subplots(figsize=(6.4, 0.32 * len(sub) + 1.2))
        y = np.arange(len(sub))
        vals = pd.to_numeric(sub["nes"], errors="coerce").fillna(0).to_numpy()
        ax.barh(y, vals, color=np.where(vals > 0, theme.up_color(), theme.down_color()))
        ax.set_yticks(y); ax.set_yticklabels(sub["label"], fontsize=6.5)
        ax.invert_yaxis(); ax.set_xlabel("NES")
        ax.set_title("Top GSEA hallmarks (padj sorted)")
        qb.add(fig, "enrichment_bar", "GSEA 富集条形图",
               "GSEA enrichment bar plot",
               "伪批量差异排序的 Hallmark GSEA 前 12 个基因集（按 FDR 排序）的归一化富集分数 NES；红色 NES>0（目标组富集），蓝色 NES<0。",
               "Normalized enrichment score (NES) of the top 12 Hallmark gene sets from pseudobulk GSEA (sorted by FDR); red NES>0, blue NES<0.",
               "NES 绝对值越大富集越强；这只是关联性富集结果，不构成生物学结论。",
               "Larger |NES| means stronger enrichment; this is an association result, not a biological conclusion.",
               "enrichment")


def plot_trajectory(qb: FigureBook, adata, tables_traj: dict, info_traj: dict):
    if not info_traj.get("ran"):
        return
    conn = tables_traj["paga_connectivities"].set_index("cluster")
    fig, ax = plt.subplots(figsize=(5.0, 4.2))
    mat = conn.to_numpy(dtype=float)
    im = ax.imshow(mat, cmap=theme.continuous_cmap())
    ax.set_xticks(np.arange(mat.shape[1])); ax.set_xticklabels([c.replace("cluster_", "") for c in conn.columns], fontsize=7)
    ax.set_yticks(np.arange(mat.shape[0])); ax.set_yticklabels([c.replace("cluster_", "") for c in conn.index], fontsize=7)
    ax.set_title("PAGA connectivity (exploratory)")
    plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    qb.add(fig, "paga_connectivity", "PAGA 连通性（探索性）",
           "PAGA connectivity (exploratory)",
           "基于图抽象的 PAGA 簇间连通性矩阵（探索性，不代表发育方向或因果）。",
           "PAGA cluster connectivity from graph abstraction (exploratory; not developmental direction or causality).",
           "数值越高表示两簇之间转录组连续性越强；仅作探索性参考。",
           "Higher values indicate stronger transcriptional continuity between clusters; exploratory only.",
           "trajectory")

    if "pseudotime" in tables_traj:
        dpt = tables_traj["pseudotime"].set_index("cell").reindex(adata.obs_names)["dpt_pseudotime"].to_numpy(dtype=float)
        umap = adata.obsm["X_umap"]
        fig, ax = plt.subplots(figsize=(5.2, 4.0))
        sca = ax.scatter(umap[:, 0], umap[:, 1], c=dpt, s=3, cmap=theme.continuous_cmap(), linewidths=0, rasterized=True)
        ax.set_title("Diffusion pseudotime on UMAP (exploratory)")
        ax.set_xticks([]); ax.set_yticks([])
        plt.colorbar(sca, ax=ax, fraction=0.04, pad=0.02, label="DPT (arbitrary root)")
        qb.add(fig, "pseudotime_umap", "扩散拟时序分布（探索性）",
               "Diffusion pseudotime on UMAP (exploratory)",
               f"以簇 {info_traj.get('root_cluster')} 中心细胞为任意根计算的扩散拟时序（DPT），在 UMAP 上着色；仅探索性展示。",
               f"Diffusion pseudotime (DPT) from an arbitrary root cell in cluster {info_traj.get('root_cluster')}, shown on UMAP; exploratory only.",
               "颜色由深到浅表示相对距离根的排序，不代表真实时间或发育方向。",
               "Colour indicates ordering distance from the arbitrary root, not real time or developmental direction.",
               "trajectory")