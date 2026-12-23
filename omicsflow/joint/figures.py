"""Figures for the joint bulk + single-cell delivery package (matplotlib, Agg).

Every figure is written under ``<out>/figures`` and registered in
``figures/figures_manifest.json`` with bilingual titles, captions and reading guides.
The figures only restate values computed in 02-05; no biological interpretation is added.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .. import theme  # noqa: E402
from .common import fmt  # noqa: E402
from .contrast import diff_column, target_of
from .deconvolution import CELL_TYPES  # noqa: E402

FIGURE_DPI = int(theme.figure_spec()["dpi"])
PALETTE = theme.categorical_palette()


def _setup() -> None:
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

    def add(self, fig, fid: str, title_zh: str, title_en: str, caption_zh: str,
            caption_en: str, how_zh: str, how_en: str, ftype: str) -> str:
        rel = f"figures/{fid}.png"
        fig.savefig(self.out_root / rel, dpi=FIGURE_DPI,
                    metadata={"Software": "omicsflow"}, facecolor="white")
        plt.close(fig)
        self.entries.append({
            "id": fid, "path": rel, "file_png": rel,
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


def _panel_axes(nrows: int, ncols: int, figsize: tuple[float, float]):
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize)
    axes = np.atleast_1d(axes).ravel()
    return fig, axes


def plot_deconvolution_proportions(qb: FigureBook, t: dict) -> None:
    meta = t["sample_metadata"]
    music = t["music_proportions"]
    df = music.merge(meta[["sample", "disease_group"]], on="sample", how="left")
    df["group_plot"] = df["disease_group"].fillna("Missing HbA1c")
    order = {"Normal": 0, "T2D": 1, "Missing HbA1c": 2}
    df["_ord"] = df["group_plot"].map(order).fillna(3)
    df = df.sort_values(["_ord", "beta", "sample"], ascending=[True, False, True]).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(9.2, 4.3))
    x = np.arange(len(df))
    bottom = np.zeros(len(df), dtype=float)
    for i, ct in enumerate(CELL_TYPES):
        vals = df[ct].to_numpy(dtype=float)
        ax.bar(x, vals, bottom=bottom, width=1.0, color=PALETTE[i], label=ct, linewidth=0)
        bottom += vals
    ax.set_xlim(-0.5, len(df) - 0.5)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("GSE50244 samples (sorted by disease group and MuSiC beta proportion)")
    ax.set_ylabel("Proportion")
    ax.set_title("MuSiC deconvolution proportions (89 samples)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), title="cell type", frameon=False)
    fig.tight_layout()
    qb.add(
        fig, "deconvolution_proportions_stacked",
        "MuSiC 去卷积比例（89 样本堆叠）",
        "MuSiC deconvolution proportions (89 samples, stacked)",
        f"GSE50244 89 个 bulk 样本的 MuSiC 6 类比例堆叠条形图（每样本行和为 1，最大偏差 "
        f"{t['deconv_summary']['method_agreement']['max_row_sum_dev_music']:.2e}）；样本按分组（Normal/T2D/HbA1c 缺失）与 beta 比例排序。",
        "Stacked bars of MuSiC 6-cell-type proportions for the 89 GSE50244 bulk samples "
        "(row sums = 1; max deviation ~1.55e-15); samples sorted by group (Normal/T2D/missing HbA1c) and beta proportion.",
        "看整体组成：每根柱为一个样本，色块高度是 6 类比例；组间差异的统计表见 02.Deconvolution/group_differences.tsv。",
        "Read composition per sample: each bar is one sample and segment height is the proportion; group tests are in 02.Deconvolution/group_differences.tsv.",
        "deconvolution",
    )


def plot_group_differences(qb: FigureBook, t: dict) -> None:
    meta = t["sample_metadata"]
    music = t["music_proportions"]
    df = music.merge(meta[["sample", "disease_group"]], on="sample", how="left")
    df = df[df["disease_group"].isin(["Normal", "T2D"])].copy()
    gd = t["group_differences"]
    gd_m = gd[gd["method"] == "music"].set_index("cell_type")

    fig, axes = plt.subplots(2, 3, figsize=(10.2, 5.6))
    axes = axes.ravel()
    for i, ct in enumerate(CELL_TYPES):
        ax = axes[i]
        norm = df.loc[df["disease_group"] == "Normal", ct].astype(float).to_numpy()
        t2d = df.loc[df["disease_group"] == "T2D", ct].astype(float).to_numpy()
        bp = ax.boxplot([norm, t2d], positions=[1, 2], widths=0.52, patch_artist=True,
                        showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.2})
        for patch, col in zip(bp["boxes"], (PALETTE[0], PALETTE[1])):
            patch.set_facecolor(col)
            patch.set_alpha(0.35)
            patch.set_edgecolor(col)
        for pos, vals, col in ((1, norm, PALETTE[0]), (2, t2d, PALETTE[1])):
            offs = np.linspace(-0.12, 0.12, len(vals)) if len(vals) > 1 else np.zeros(len(vals))
            ax.scatter(np.full(len(vals), pos) + offs, vals, s=9, alpha=0.65, color=col,
                       edgecolors="none", linewidths=0)
        ax.set_xticks([1, 2])
        ax.set_xticklabels(["Normal", "T2D"])
        ax.set_title(ct)
        if i % 3 == 0:
            ax.set_ylabel("MuSiC proportion")
        if ct in gd_m.index:
            row = gd_m.loc[ct]
            ax.text(0.02, 0.98,
                    f"diff={row[diff_column(t.get('reference', 'Normal'))]:.3f}\n"
                    f"Welch p={row['welch_p']:.3g}, BH q={row['welch_q']:.3g}",
                    transform=ax.transAxes, va="top", ha="left", fontsize=7.5)
    fig.suptitle("MuSiC proportions: Normal (n=66) vs T2D (n=11)", y=1.0)
    fig.tight_layout()
    qb.add(
        fig, "deconvolution_group_differences",
        "MuSiC 比例组间差异（Normal vs T2D）",
        "MuSiC proportion differences between Normal and T2D",
        "6 个细胞类型的 MuSiC 比例箱线图（Normal 66 例、T2D 11 例；仅含 HbA1c 非缺失样本）及逐类 Welch p、BH q；"
        "两方法均无 BH q<0.05 的细胞类型，MuSiC beta 名义 p=0.0184、q=0.1106、均值差 −0.1184。",
        "Box plots of MuSiC proportions per cell type (Normal n=66, T2D n=11; HbA1c non-missing only) with Welch p and BH q; "
        "no cell type passes BH q<0.05 for either method; MuSiC beta nominal p=0.0184, q=0.1106, mean difference -0.1184.",
        "每个面板一个细胞类型；点按组别排列。q 值为 BH 校正后的 Welch 检验结果，完整表见 02.Deconvolution/group_differences.tsv（含 BisqueRNA 与 Wilcoxon 检验）。",
        "One panel per cell type; points by group. q is BH-adjusted Welch p; full table (including BisqueRNA and Wilcoxon) is in 02.Deconvolution/group_differences.tsv.",
        "deconvolution",
    )


def plot_tutorial_regression(qb: FigureBook, t: dict) -> None:
    meta = t["sample_metadata"]
    reg = t["beta_regression"]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0))
    for ax, method, prop_key, label in (
        (axes[0], "music", "music_proportions", "MuSiC (weighted)"),
        (axes[1], "nnls", "music_proportions_nnls", "MuSiC NNLS (all genes)"),
    ):
        prop = t[prop_key][["sample", "beta"]]
        d = meta.merge(prop, on="sample", how="inner").dropna(subset=["hba1c", "beta"])
        d = d[d["hba1c"].notna()].copy()
        x = d["hba1c"].astype(float).to_numpy()
        y = d["beta"].astype(float).to_numpy()
        ax.scatter(x, y, s=20, alpha=0.8, color=PALETTE[0 if method == "music" else 1],
                   edgecolors="white", linewidths=0.4)
        slope, intercept = np.polyfit(x, y, 1)
        xx = np.linspace(x.min(), x.max(), 50)
        ax.plot(xx, intercept + slope * xx, color=theme.color("ink"), lw=1.2)
        row = reg[(reg["method"] == method) & (reg["term_key"] == "hba1c")].iloc[0]
        ax.set_xlabel("HbA1c")
        ax.set_ylabel("beta proportion")
        ax.set_title(f"{label}\nslope={row['estimate']:.6f}, R2={row['r_squared']:.4f}, p={row['p_value']:.4g}")
    fig.suptitle("Tutorial regression check: beta ~ HbA1c + Age + BMI + Gender (n=77)")
    fig.tight_layout()
    qb.add(
        fig, "deconvolution_tutorial_regression",
        "MuSiC 教程回归对照（beta ~ HbA1c 等，n=77）",
        "MuSiC tutorial regression check (beta ~ HbA1c + covariates, n=77)",
        "GSE50244 中 HbA1c 非缺失的 77 个样本上复算 MuSiC 教程回归；左为 MuSiC 加权比例（斜率 −0.061692，教程 −0.061396；R² 0.2456，教程 0.2439），"
        "右为 NNLS 比例（斜率 −0.009321，教程 −0.0093214；R² 0.057395，教程 0.0574），两法均在预登记容差内。",
        "Refit of the published MuSiC tutorial regression on the 77 GSE50244 samples with HbA1c; left: MuSiC weighted (slope -0.061692 vs tutorial -0.061396; R2 0.2456 vs 0.2439), "
        "right: NNLS (slope -0.009321 vs -0.0093214; R2 0.057395 vs 0.0574); both within pre-registered tolerance.",
        "横轴 HbA1c、纵轴 beta 比例；散点为样本，直线为最小二乘拟合。数值来自 02.Deconvolution/beta_regression.tsv 与 tutorial_comparison.tsv。",
        "x = HbA1c, y = beta proportion; dots are samples and lines are OLS fits. Values are in 02.Deconvolution/beta_regression.tsv and tutorial_comparison.tsv.",
        "deconvolution",
    )


def plot_method_agreement(qb: FigureBook, t: dict) -> None:
    music = t["music_proportions"]
    bisque = t["bisque_proportions"]
    df = music.merge(bisque, on="sample", suffixes=("_music", "_bisque"))
    agree = t["method_agreement"].set_index("cell_type")
    fig, axes = plt.subplots(2, 3, figsize=(10.2, 6.2))
    axes = axes.ravel()
    for i, ct in enumerate(CELL_TYPES):
        ax = axes[i]
        x = df[f"{ct}_music"].astype(float).to_numpy()
        y = df[f"{ct}_bisque"].astype(float).to_numpy()
        ax.scatter(x, y, s=14, alpha=0.7, color=PALETTE[i], edgecolors="none")
        lim = max(float(np.nanmax(x)), float(np.nanmax(y)), 0.05) * 1.05
        ax.plot([0, lim], [0, lim], ls="--", lw=0.9, color=theme.color("muted"))
        ax.set_xlim(-0.01, lim)
        ax.set_ylim(-0.01, lim)
        ax.set_xlabel("MuSiC")
        ax.set_ylabel("BisqueRNA")
        ax.set_title(ct)
        if ct in agree.index:
            ax.text(0.03, 0.97, f"r={agree.loc[ct, 'pearson_r']:.3f}\nmean|diff|={agree.loc[ct, 'mean_abs_diff']:.3f}",
                    transform=ax.transAxes, va="top", ha="left", fontsize=7.5)
    fig.suptitle("MuSiC vs BisqueRNA proportions (89 samples; dashed = identity)")
    fig.tight_layout()
    qb.add(
        fig, "deconvolution_method_agreement",
        "MuSiC 与 BisqueRNA 比例一致性（89 样本）",
        "MuSiC vs BisqueRNA proportion agreement (89 samples)",
        "逐细胞类型比较 MuSiC（x）与 BisqueRNA（y）的 89 样本比例，虚线为 y=x；逐类 Pearson r 中位数 0.9508（阈值 ≥0.70，pass），"
        "整体 534 对 Pearson r 0.6715（阈值 ≥0.75，deviation）；alpha/beta/ductal 等类的均值偏移在 02.Deconvolution/method_agreement.tsv 中列出。",
        "Per-cell-type comparison of MuSiC (x) and BisqueRNA (y) proportions across 89 samples; dashed line is y=x; median per-type Pearson r 0.9508 (threshold >=0.70, pass), "
        "pooled 534-pair Pearson r 0.6715 (threshold >=0.75, deviation); mean shifts are listed in 02.Deconvolution/method_agreement.tsv.",
        "点越贴近对角线两方法越一致；面板内数字为逐类 Pearson r 与平均绝对差。整体相关未达阈值按预登记记为 deviation，不调阈值。",
        "Points near the diagonal indicate agreement; numbers are per-type Pearson r and mean absolute difference. The pooled correlation is reported as deviation without changing thresholds.",
        "deconvolution",
    )


def plot_known_truth_scatter(qb: FigureBook, t: dict) -> None:
    kt = t["known_truth_proportions"]
    ks = t["known_truth_summary"]
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.9))
    for ax, method, col, label in (
        (axes[0], "music", "music_proportion", "MuSiC (weighted)"),
        (axes[1], "music_nnls", "music_nnls_proportion", "MuSiC NNLS"),
        (axes[2], "bisque", "bisque_proportion", "BisqueRNA"),
    ):
        x = kt["true_proportion"].astype(float).to_numpy()
        y = kt[col].astype(float).to_numpy()
        ax.scatter(x, y, s=14, alpha=0.55, color=PALETTE[0 if method == "music" else (1 if method == "music_nnls" else 2)],
                   edgecolors="none")
        ax.plot([0, 1], [0, 1], ls="--", lw=0.9, color=theme.color("muted"))
        ax.set_xlim(-0.01, 1.01); ax.set_ylim(-0.01, 1.01)
        ax.set_xlabel("True proportion")
        ax.set_ylabel("Predicted proportion")
        m = ks["methods"][method]
        ax.set_title(f"{label}\nRMSD={m['rmsd']:.4f}, r={m['pearson_r']:.4f}")
    fig.suptitle("Known-truth recovery (N=50 pseudo-bulks x 6 cell types)")
    fig.tight_layout()
    qb.add(
        fig, "known_truth_scatter",
        "Known-truth 还原散点（预测 vs 真值）",
        "Known-truth recovery scatter (predicted vs true)",
        "以 T2D 来源 1,043 个单细胞按已知比例合成 50 个 pseudo-bulk（共 300 个样本×类型对）后的比例还原；"
        "MuSiC RMSD 0.0716、Pearson r 0.8914（pass），NNLS RMSD 0.0920、r 0.8147，BisqueRNA RMSD 0.1651、r 0.4391（deviation）。",
        "Proportion recovery on 50 synthetic pseudo-bulks (300 sample x type pairs) built from 1,043 T2D single cells with known proportions; "
        "MuSiC RMSD 0.0716, Pearson r 0.8914 (pass); NNLS RMSD 0.0920, r 0.8147; BisqueRNA RMSD 0.1651, r 0.4391 (deviation).",
        "横轴为真值、纵轴为预测值，虚线 y=x；点越贴近对角线还原误差越小。阈值与逐类指标见 03.KnownTruth/known_truth_summary.json 与 known_truth_thresholds.json。",
        "x = true, y = predicted, dashed y=x; points nearer the diagonal have smaller recovery error. Thresholds and per-type metrics are in 03.KnownTruth/known_truth_summary.json and known_truth_thresholds.json.",
        "known_truth",
    )


def plot_known_truth_per_type(qb: FigureBook, t: dict) -> None:
    km = t["known_truth_metrics"]
    methods = [("music", "MuSiC"), ("music_nnls", "NNLS"), ("bisque", "BisqueRNA")]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))
    width = 0.26
    x = np.arange(len(CELL_TYPES))
    for k, (method, label) in enumerate(methods):
        rmse, pear = [], []
        for ct in CELL_TYPES:
            rows = km[(km["method"] == method) & (km["scope"] == f"cell_type:{ct}")]
            rmse.append(float(rows[rows["metric"] == "rmse"]["value"].iloc[0]))
            pear.append(float(rows[rows["metric"] == "pearson_r"]["value"].iloc[0]))
        axes[0].bar(x + (k - 1) * width, rmse, width=width, color=PALETTE[k], label=label)
        axes[1].bar(x + (k - 1) * width, pear, width=width, color=PALETTE[k], label=label)
    axes[0].set_xticks(x); axes[0].set_xticklabels(CELL_TYPES)
    axes[0].set_ylabel("RMSE")
    axes[0].set_title("Per-type RMSE")
    axes[1].set_xticks(x); axes[1].set_xticklabels(CELL_TYPES)
    axes[1].set_ylim(0, 1.02)
    axes[1].set_ylabel("Pearson r")
    axes[1].axhline(0.60, ls="--", lw=0.9, color=theme.color("muted"))
    axes[1].set_title("Per-type Pearson r (dashed = 0.60)")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Known-truth metrics by cell type (N=50)")
    fig.tight_layout()
    qb.add(
        fig, "known_truth_per_type_metrics",
        "Known-truth 逐细胞类型误差与相关",
        "Known-truth per-cell-type error and correlation",
        "逐细胞类型 RMSE（左）与 Pearson r（右，虚线为 0.60 阈值）；MuSiC 6/6 类型 Pearson ≥0.60（最低 beta 0.8886），"
        "逐类 RMSE 0.0538–0.0871；BisqueRNA alpha 偏移最大（RMSE 0.2912）。",
        "Per-cell-type RMSE (left) and Pearson r (right; dashed line = 0.60 threshold); MuSiC has 6/6 types with Pearson >=0.60 (lowest beta 0.8886), "
        "per-type RMSE 0.0538-0.0871; BisqueRNA alpha shows the largest shift (RMSE 0.2912).",
        "每个细胞类型三根柱为 MuSiC、NNLS、BisqueRNA；逐项数值见 03.KnownTruth/known_truth_metrics.tsv（表中同时给出 MAE 与均值）。",
        "Three bars per cell type correspond to MuSiC, NNLS and BisqueRNA; exact values are in 03.KnownTruth/known_truth_metrics.tsv (MAE and means also included).",
        "known_truth",
    )


def plot_bulk_de_volcano(qb: FigureBook, t: dict) -> None:
    de = t["bulk_de"].copy()
    y = -np.log10(de["adj.P.Val"].astype(float).clip(lower=1e-300))
    sig = de["adj.P.Val"].astype(float) < 0.05
    up = sig & (de["logFC"].astype(float) > 0)
    down = sig & (de["logFC"].astype(float) < 0)
    fig, ax = plt.subplots(figsize=(6.8, 4.5))
    ax.scatter(de.loc[~sig, "logFC"], y[~sig], s=7, alpha=0.35, color=theme.neutral_color(),
               edgecolors="none", label=f"not significant ({int((~sig).sum())})")
    ax.scatter(de.loc[down, "logFC"], y[down], s=16, alpha=0.85, color=theme.down_color(),
               edgecolors="none", label=f"down ({int(down.sum())})")
    ax.scatter(de.loc[up, "logFC"], y[up], s=16, alpha=0.85, color=theme.up_color(),
               edgecolors="none", label=f"up ({int(up.sum())})")
    ax.axhline(-np.log10(0.05), ls="--", lw=0.9, color=theme.color("muted"))
    ax.axvline(0, ls="-", lw=0.7, color=theme.color("muted"))
    ref = t.get("reference", "Normal")
    tgt = target_of(ref)
    n_bulk = t["bulk_marker_summary"]["bulk_de"]
    ax.set_xlabel(f"log2 fold change ({tgt} - {ref})")
    ax.set_ylabel("-log10(BH adjusted P)")
    ax.set_title("Bulk limma-voom DE (GSE50244, n=77)")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.text(0.02, 0.98,
            f"tested={int(len(de)):,}\nBH<0.05: {int(sig.sum())}",
            transform=ax.transAxes, va="top", ha="left", fontsize=8)
    fig.tight_layout()
    qb.add(
        fig, "bulk_de_volcano",
        "Bulk 差异表达火山图（limma-voom）",
        "Bulk differential expression volcano (limma-voom)",
        f"GSE50244 77 个样本（Normal 66、T2D 11）limma-voom 检验 {len(de):,} 个基因；BH adj.P.Val<0.05 显著 {int(sig.sum())} 个（上调 {int(up.sum())}、下调 {int(down.sum())}；"
        f"严格 |logFC|>0.5 计数 {n_bulk['significant_bh_0.05_abs_logfc_gt_0.5']} 个）。",
        f"limma-voom on 77 GSE50244 samples (Normal 66, T2D 11), {len(de):,} genes tested; {int(sig.sum())} significant at BH adj.P.Val<0.05 ({int(up.sum())} up, {int(down.sum())} down; "
        f"{n_bulk['significant_bh_0.05_abs_logfc_gt_0.5']} with |logFC|>0.5).",
        f"横轴为 {tgt}−{ref} 的 log2FC，纵轴为 BH 校正 P 的负对数；虚线为 adj.P.Val=0.05。完整表见 04.BulkCellMapping/bulk_de_limma_voom.tsv。",
        f"x = {tgt}-{ref} log2FC, y = -log10 BH adjusted P; dashed line = adj.P.Val 0.05. Full table in 04.BulkCellMapping/bulk_de_limma_voom.tsv.",
        "bulk_de",
    )


def plot_markers_top(qb: FigureBook, t: dict) -> None:
    mk = t["markers"]
    fig, axes = plt.subplots(2, 3, figsize=(11.2, 6.2))
    axes = axes.ravel()
    for i, ct in enumerate(CELL_TYPES):
        ax = axes[i]
        sub = mk[mk["cell_type"] == ct].sort_values("rank").head(8).iloc[::-1]
        vals = sub["cohen_d"].astype(float).to_numpy()
        genes = sub["gene"].astype(str).to_numpy()
        ax.barh(np.arange(len(genes)), vals, color=PALETTE[i], alpha=0.85)
        ax.set_yticks(np.arange(len(genes)))
        ax.set_yticklabels(genes, fontsize=7.5)
        ax.set_xlabel("Cohen's d")
        ax.set_title(f"{ct} (top 8 of 100)")
    fig.suptitle("Cell-type markers (scran scoreMarkers, healthy reference 995 cells)")
    fig.tight_layout()
    qb.add(
        fig, "cell_type_markers_top8",
        "各细胞类型前 8 个 marker（Cohen's d）",
        "Top 8 markers per cell type (Cohen's d)",
        "健康参考 995 个细胞 × 25,453 基因经 scuttle::logNormCounts + scran::scoreMarkers，每类取 mean.logFC.cohen>0 前 100 个 marker；"
        "图中每类展示前 8 个 Cohen's d。",
        "Healthy reference 995 cells x 25,453 genes processed with scuttle::logNormCounts + scran::scoreMarkers; top 100 markers per cell type by mean.logFC.cohen>0; "
        "each panel shows the top 8 by Cohen's d.",
        "每个面板一个细胞类型，柱长为 Cohen's d（类内相对其他类的效应量）；完整 600 个 marker 见 04.BulkCellMapping/cell_type_markers.tsv。",
        "One panel per cell type; bar length is Cohen's d (effect size within type vs others); all 600 markers in 04.BulkCellMapping/cell_type_markers.tsv.",
        "bulk_cell_mapping",
    )


def plot_decoupler_and_direction(qb: FigureBook, t: dict) -> None:
    dec = t["decoupler"].copy()
    dec["source"] = pd.Categorical(dec["source"], categories=CELL_TYPES, ordered=True)
    dec = dec.sort_values("source")
    gd = t["group_differences"]
    gm = gd[gd["method"] == "music"].set_index("cell_type").reindex(CELL_TYPES)
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))
    ax = axes[0]
    vals = dec["score"].astype(float).to_numpy()
    colors = [theme.up_color() if v > 0 else theme.down_color() for v in vals]
    ax.bar(range(len(CELL_TYPES)), vals, color=colors, alpha=0.85)
    ax.axhline(0, color=theme.color("ink"), lw=0.8)
    ax.set_xticks(range(len(CELL_TYPES))); ax.set_xticklabels(CELL_TYPES)
    ax.set_ylabel("ULM score (bulk t-statistic)")
    ax.set_title("decoupleR cell-type marker activity")
    ax.margins(y=0.22)  # room for the value labels above and below the bars
    for i, (v, p) in enumerate(zip(vals, dec["p_value"].astype(float))):
        ax.text(i, v + (0.4 if v >= 0 else -0.4), f"{v:.1f}\n(p={p:.1e})", ha="center",
                va="bottom" if v >= 0 else "top", fontsize=7)
    ax = axes[1]
    ref = t.get("reference", "Normal")
    tgt = target_of(ref)
    diffs = gm[diff_column(ref)].astype(float).to_numpy()
    colors2 = [theme.up_color() if v > 0 else theme.down_color() for v in diffs]
    ax.bar(range(len(CELL_TYPES)), diffs, color=colors2, alpha=0.85)
    ax.axhline(0, color=theme.color("ink"), lw=0.8)
    ax.set_xticks(range(len(CELL_TYPES))); ax.set_xticklabels(CELL_TYPES)
    ax.set_ylabel(f"{tgt} - {ref} mean proportion")
    ax.set_title("MuSiC group difference (direction check)")
    agree = t["bulk_marker_summary"]["direction_vs_music_trend"]["n_sign_agree_with_j1_music"]
    by_type = dict(zip(dec["source"].astype(str), zip(dec["score"].astype(float), dec["p_value"].astype(float))))
    beta_score, beta_p = by_type["beta"]
    beta_diff = float(gm.loc["beta", diff_column(ref)])
    cmp_text = "<" if beta_score < 0 else ">"
    fig.suptitle(f"decoupleR activity vs MuSiC group difference direction ({agree}/6 sign agreement)")
    fig.tight_layout()
    qb.add(
        fig, "decoupler_celltype_activity",
        "decoupleR 细胞类型活性与 MuSiC 组间差方向",
        "decoupleR cell-type activity and MuSiC group-difference direction",
        f"bulk limma-voom t 统计量（{tgt}−{ref}）对 6 类 marker 网络（600 边）做 decoupleR run_ulm：beta 得分 {beta_score:.2f}（p={beta_p:.2e}）{cmp_text}0，"
        f"与教程 beta 比例随 HbA1c 负相关（斜率 −0.061396）及 J1 MuSiC beta 组间差 {beta_diff:.4f} 方向一致；6 类符号与 J1 MuSiC {agree}/6 一致。",
        f"decoupleR run_ulm of bulk limma-voom t-statistics ({tgt}-{ref}) against the 6-type marker network (600 edges): beta score {beta_score:.2f} (p={beta_p:.2e}) {cmp_text} 0, "
        f"consistent with the tutorial beta HbA1c slope -0.061396 and J1 MuSiC beta difference {beta_diff:.4f}; {agree}/6 signs agree with J1 MuSiC.",
        f"左图 decoupleR 得分正负表示 marker 活性在 {tgt} 相对 {ref} 的方向；右图为 MuSiC 比例均值差方向。两边颜色同号对应方向一致；数值来自 04.BulkCellMapping/decoupler_celltype_activity.tsv 与 02.Deconvolution/group_differences.tsv。",
        f"Left: decoupleR score sign gives marker activity direction in {tgt} vs {ref}; right: MuSiC mean proportion difference direction. Same colour sign means agreement; values from 04.BulkCellMapping/decoupler_celltype_activity.tsv and 02.Deconvolution/group_differences.tsv.",
        "bulk_cell_mapping",
    )


def plot_pseudobulk_summary(qb: FigureBook, t: dict) -> None:
    ps = t["pseudobulk_summary"]
    per = ps["per_cell_type"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))
    ax = axes[0]
    x = np.arange(len(CELL_TYPES))
    n_normal = [int(per[ct]["n_normal_samples"]) for ct in CELL_TYPES]
    n_t2d = [int(per[ct]["n_t2d_samples"]) for ct in CELL_TYPES]
    ax.bar(x, n_normal, color=PALETTE[0], label="Normal")
    ax.bar(x, n_t2d, bottom=n_normal, color=PALETTE[1], label="T2D")
    for i, ct in enumerate(CELL_TYPES):
        ax.text(i, n_normal[i] + n_t2d[i] + 0.15, str(n_normal[i] + n_t2d[i]), ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(CELL_TYPES)
    ax.set_ylabel("retained donor pseudo-samples")
    ax.set_title("Retained samples (min_cells=3)")
    ax.legend(frameon=False, fontsize=8)
    ax = axes[1]
    tested = [int(per[ct]["n_genes_tested"]) for ct in CELL_TYPES]
    sig = [int(per[ct]["n_significant"]) for ct in CELL_TYPES]
    ax.bar(x, tested, color=PALETTE[2], alpha=0.8)
    for i, ct in enumerate(CELL_TYPES):
        ax.text(i, tested[i] + 200, f"sig={sig[i]}", ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(CELL_TYPES)
    ax.set_ylabel("genes tested")
    ax.set_title("muscat pbDS genes tested and significant")
    hits = [(ct, int(per[ct]["up"]), int(per[ct]["down"])) for ct in CELL_TYPES if int(per[ct]["n_significant"])]
    zh_hits = "、".join(f"{ct} 上调 {u} 个、下调 {d} 个" for ct, u, d in hits) or "无"
    en_hits = ", ".join(f"{u} up and {d} down in {ct}" for ct, u, d in hits) or "none"
    fig.suptitle("muscat pseudo-bulk DE (2,038 cells, 10 donors; p_adj.loc < 0.05)")
    fig.tight_layout()
    qb.add(
        fig, "pseudobulk_muscat_summary",
        "muscat pseudo-bulk 设计、检验基因数与显著基因数",
        "muscat pseudo-bulk design, genes tested and significant genes",
        "E-MTAB-5061 2,038 个细胞按供体×细胞类型聚合成 56 个保留 pseudo-sample（设计 60 行，min_cells=3）；"
        f"逐类检验基因 {min(tested):,}–{max(tested):,} 个，p_adj.loc<0.05 显著共 {sum(sig)} 个（{zh_hits}）。",
        "2,038 E-MTAB-5061 cells aggregated by donor x cell type into 56 retained pseudo-samples (60 design rows, min_cells=3); "
        f"{min(tested):,}-{max(tested):,} genes tested per type; {sum(sig)} significant at p_adj.loc<0.05 ({en_hits}).",
        "左图堆叠柱为保留的 Normal/T2D 供体数，右图为检验基因数并标注显著数；每类保留样本与完整结果见 05.PseudobulkDE/pseudobulk_design_retained.tsv 与 muscat_de_all.tsv。",
        "Left stacked bars show retained Normal/T2D donors; right shows genes tested with significant counts annotated; retained samples and full results in 05.PseudobulkDE/pseudobulk_design_retained.tsv and muscat_de_all.tsv.",
        "pseudobulk",
    )


def plot_pseudobulk_vs_bulk(qb: FigureBook, t: dict) -> None:
    de = t["muscat_de"]
    bulk = t["bulk_de"][["gene", "logFC"]].rename(columns={"logFC": "bulk_logFC"})
    comp = t["pseudobulk_vs_bulk"].set_index("cell_type")
    fig, axes = plt.subplots(2, 3, figsize=(11.0, 6.2))
    axes = axes.ravel()
    for i, ct in enumerate(CELL_TYPES):
        ax = axes[i]
        sub = de[de["cell_type"] == ct][["gene", "logFC"]].merge(bulk, on="gene", how="inner")
        x = sub["bulk_logFC"].astype(float).to_numpy()
        y = sub["logFC"].astype(float).to_numpy()
        ax.scatter(x, y, s=7, alpha=0.28, color=PALETTE[i], edgecolors="none", rasterized=True)
        lim = max(float(np.nanpercentile(np.abs(x), 99)), float(np.nanpercentile(np.abs(y), 99)), 0.5)
        lim = min(max(lim, 1.0), 5.0)
        ax.plot([-lim, lim], [-lim, lim], ls="--", lw=0.7, color=theme.color("muted"))
        ax.axhline(0, lw=0.5, color=theme.color("muted"))
        ax.axvline(0, lw=0.5, color=theme.color("muted"))
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_xlabel("bulk log2FC")
        ax.set_ylabel("muscat logFC")
        ax.set_title(ct)
        if ct in comp.index:
            rho = comp.loc[ct, "spearman_logfc_muscat_vs_bulk"]
            ax.text(0.03, 0.97, f"Spearman rho={rho:.3f}", transform=ax.transAxes,
                    va="top", ha="left", fontsize=7.5)
    fig.suptitle("muscat pseudo-bulk vs bulk logFC by cell type (descriptive)")
    fig.tight_layout()
    qb.add(
        fig, "pseudobulk_vs_bulk_logfc",
        "muscat 与 bulk logFC 描述性对照",
        "Descriptive comparison of muscat and bulk logFC",
        "逐细胞类型比较 muscat pseudo-bulk 与 bulk limma-voom 的共同基因 logFC；Spearman rho 为 −0.093（alpha）、−0.039（beta）、−0.066（delta）、"
        "−0.034（gamma）、−0.071（acinar）、−0.028（ductal），均为弱负相关，描述性报告不设阈值。",
        "Per-cell-type comparison of common-gene logFC between muscat pseudo-bulk and bulk limma-voom; Spearman rho is -0.093 (alpha), -0.039 (beta), -0.066 (delta), "
        "-0.034 (gamma), -0.071 (acinar), -0.028 (ductal), all weak negative, descriptive only with no threshold.",
        "横轴 bulk log2FC、纵轴 muscat logFC，虚线为 y=x；点越分散表示两类效应不一致。pseudo-bulk 去除了组成比例影响，不能与比例变化混为因果。",
        "x = bulk log2FC, y = muscat logFC, dashed y=x; scatter indicates discordance. Pseudo-bulk removes composition effects and is not a composition test.",
        "pseudobulk",
    )


def build_figures(out_root: Path, ctx: dict) -> list[dict]:
    qb = FigureBook(out_root)
    tables = ctx["tables"]
    plot_deconvolution_proportions(qb, tables)
    plot_group_differences(qb, tables)
    plot_tutorial_regression(qb, tables)
    plot_method_agreement(qb, tables)
    plot_known_truth_scatter(qb, tables)
    plot_known_truth_per_type(qb, tables)
    plot_bulk_de_volcano(qb, tables)
    plot_markers_top(qb, tables)
    plot_decoupler_and_direction(qb, tables)
    plot_pseudobulk_summary(qb, tables)
    plot_pseudobulk_vs_bulk(qb, tables)
    qb.write_manifest()
    return qb.entries
