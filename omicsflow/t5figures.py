"""Shared publication-style figures for 16S, metabolomics, OMI mirror and extra RNA panels.

All figures use one palette/style module, are saved as PNG (320 dpi) and PDF (vector),
and return metadata (title, caption with sample size/method/threshold, how-to-read).
"""
from __future__ import annotations

import base64
from pathlib import Path

import numpy as np
import pandas as pd

from . import theme

PALETTE = theme.categorical_palette()


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plots import configure_fonts
    configure_fonts()
    # Do not mutate global rcParams: gate runs two pipelines in one process and any
    # process-global style change would make run2 plots differ from run1.
    return plt


def save_figure(fig, base: Path) -> dict:
    plt = _plt()
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    png, pdf = base.with_suffix(".png"), base.with_suffix(".pdf")
    fig.subplots_adjust(left=0.14, bottom=0.20, right=0.96, top=0.88)
    fig.savefig(png, dpi=int(theme.figure_spec()["dpi"]), facecolor="white")
    fig.savefig(pdf, facecolor="white", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
    return {"png": png, "pdf": pdf}


def _meta(fid, title, caption, how_to, saved: dict, package: Path, section: str) -> dict:
    rel_png = saved["png"].relative_to(package).as_posix()
    rel_pdf = saved["pdf"].relative_to(package).as_posix()
    return {"id": fid, "title": title, "caption": caption, "how_to": how_to,
            "png": rel_png, "pdf": rel_pdf,
            "data_uri": "data:image/png;base64," + base64.b64encode(saved["png"].read_bytes()).decode("ascii")}


def _top_labels(series: pd.Series, n: int, other: str) -> pd.Series:
    top = series.value_counts().head(n).index.tolist()
    return series.where(series.isin(top), other)


# --------------------------------------------------------------------------- 16S
def amplicon_figures(package: Path, table_path: Path, obs_path: Path, taxonomy_path: Path,
                     result: dict, taxonomy_available: bool = True) -> list[dict]:
    plt = _plt()
    figdir = package / "4.Differential" / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    table = pd.read_csv(table_path, sep="\t")
    meta = pd.read_csv(obs_path, sep="\t", dtype=str)
    meta["group"] = meta["group"].astype(str)
    feat = table.set_index(table.columns[0])
    samples = [s for s in meta["sample"] if s in feat.columns]
    table = table[table.columns[0]].to_frame().join(table[samples])
    samples = list(samples)
    n = len(samples)
    groups = meta.set_index("sample").loc[samples, "group"].astype(str)
    rel = table.set_index(table.columns[0])
    rel = rel.div(rel.sum(axis=0).replace(0, np.nan), axis=1).fillna(0)
    tax = pd.read_csv(taxonomy_path, sep="\t", dtype=str) if taxonomy_available and taxonomy_path.is_file() else pd.DataFrame({"feature_id": table.iloc[:, 0]})
    tax = tax.set_index(tax.columns[0])
    tax_ok = taxonomy_available and "Phylum" in tax.columns and "Genus" in tax.columns
    figures = []
    group_levels = list(dict.fromkeys(groups.tolist()))

    # 1. stacked bar: phylum and genus, per sample and group mean
    if tax_ok:
        for level, label in (("Phylum", "门"), ("Genus", "属")):
            mapping = tax[level].reindex(rel.index).fillna("Unassigned").astype(str)
            agg = rel.groupby(mapping.reindex(rel.index)).sum()
            top_names = agg.mean(axis=1).sort_values(ascending=False).head(10).index.tolist()
            agg = agg.loc[top_names + (agg.index.difference(top_names).tolist())]
            other = agg.loc[agg.index.difference(top_names)].sum(axis=0)
            agg = agg.loc[top_names]
            if other.sum() > 0:
                agg.loc["其他"] = other
            for mode in ("sample", "group"):
                if mode == "sample":
                    data = agg.iloc[:, :40]  # first 40 samples for legibility; caption states subset
                    cap_mode = f"前 40 个样本（共 {n} 个样本；其余样本在交付表 3.Quant/feature_table.tsv）"
                    xlabel = "样本（前 40 个）"
                else:
                    data = agg.T.groupby(groups).mean().T
                    cap_mode = f"按组均值（{', '.join(f'{g}=n{int((groups==g).sum())}' for g in group_levels)}）"
                    xlabel = "分组"
                fig, ax = plt.subplots(figsize=(max(7, min(13, 0.28 * data.shape[1] + 3)), 4.8))
                bottom = np.zeros(data.shape[1])
                for i, name in enumerate(data.index):
                    vals = data.loc[name].to_numpy(dtype=float) * 100
                    ax.bar(range(data.shape[1]), vals, bottom=bottom,
                           color=PALETTE[i % len(PALETTE)], label=name, width=0.82)
                    bottom += vals
                ax.set_xticks(range(data.shape[1]))
                ax.set_xticklabels(data.columns, rotation=90 if data.shape[1] > 6 else 0, fontsize=7)
                ax.set_ylabel("相对丰度 (%)")
                ax.set_title(f"16S 物种组成（{label}，前 10 + 其他）— {cap_mode}")
                ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
                ax.set_xlabel(xlabel)
                saved = save_figure(fig, figdir / f"species_stacked_{level.lower()}_{mode}")
                figures.append(_meta(
                    f"stacked_{level.lower()}_{mode}",
                    f"图：{label}组成堆叠柱状图（{'按样本' if mode=='sample' else '按组均值'}）",
                    f"{cap_mode}；物种层级={label}，展示丰度前 10 的类群，其余合并为“其他”；相对丰度按样本总丰度归一化。",
                    "横轴为样本或分组，纵轴为相对丰度（%）；每一段颜色代表一个门/属，颜色跨图一致。", saved, package, "3.Quant"))

    # 2. top 30 genus abundance clustering heatmap (row z-score, group annotation)
    if tax_ok:
        mapping = tax["Genus"].reindex(rel.index).fillna("Unassigned").astype(str)
        gen = rel.groupby(mapping.reindex(rel.index)).sum()
        top30 = gen.mean(axis=1).sort_values(ascending=False).head(30)
        mat = gen.loc[top30.index].to_numpy(dtype=float)
        mat = (mat - mat.mean(axis=1, keepdims=True)) / np.where(mat.std(axis=1, keepdims=True) == 0, 1, mat.std(axis=1, keepdims=True))
        from scipy.cluster.hierarchy import linkage, leaves_list
        row_order = leaves_list(linkage(mat, method="average"))
        order = leaves_list(linkage(mat.T, method="average"))
        mat_ord = mat[row_order][:, order]
        fig, ax = plt.subplots(figsize=(11, 6.5))
        im = ax.imshow(mat_ord, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5, interpolation="nearest")
        ax.set_yticks(range(min(30, len(top30))))
        ax.set_yticklabels(top30.index[row_order], fontsize=7)
        ax.set_xlabel(f"样本（聚类排序，n={n}）")
        ax.set_title("16S 丰度前 30 属聚类热图（行 z 分数）")
        ax2 = ax.secondary_xaxis("top")
        bounds = np.cumsum([int((groups.iloc[order] == g).sum()) for g in group_levels])
        ax2.set_xticks(bounds[:-1] - np.array([int((groups.iloc[order] == g).sum()) for g in group_levels]) / 2)
        ax2.set_xticklabels(group_levels)
        for b in bounds[:-1]:
            ax.axvline(b - 0.5, color="black", lw=0.6, ls="--")
        fig.colorbar(im, ax=ax, shrink=0.7, label="行 z 分数")
        saved = save_figure(fig, figdir / "genus_top30_heatmap")
        figures.append(_meta(
            "genus_heatmap", "图：丰度前 30 属聚类热图",
            f"按属聚合后的相对丰度，取平均丰度前 30 个属；每行按行 z 分数标准化；样本按分组排列并聚类；n={n}。",
            "颜色越红表示该属在该样本中相对越富集（高于该属均值），越蓝表示越低；顶部虚线分隔分组。", saved, package, "4.Differential"))

    # 3. alpha diversity boxplots with points and Wilcoxon / Kruskal-Wallis p
    alpha_path = package / "4.Differential" / "analysis" / "alpha_diversity.tsv"
    alpha = pd.read_csv(alpha_path, sep="\t").rename(columns={pd.read_csv(alpha_path, sep="\t").columns[0]: "sample"})
    alpha = alpha.merge(meta[["sample", "group"]], on="sample", how="left")
    from scipy import stats
    for metric, label in (("observed", "Observed"), ("shannon", "Shannon"), ("simpson", "Simpson")):
        if metric not in alpha.columns:
            continue
        vals = [alpha.loc[alpha["group"] == g, metric].dropna().to_numpy(dtype=float) for g in group_levels]
        if len(group_levels) == 2:
            pval = float(stats.mannwhitneyu(vals[0], vals[1], alternative="two-sided").pvalue) if len(vals[0]) and len(vals[1]) else float("nan")
            test = "Wilcoxon 秩和检验（双尾）"
        else:
            pval = float(stats.kruskal(*[v for v in vals if len(v)]).pvalue) if len([v for v in vals if len(v)]) > 1 else float("nan")
            test = "Kruskal-Wallis 检验"
        fig, ax = plt.subplots(figsize=(5.4, 4.2))
        bp = ax.boxplot(vals, patch_artist=True, widths=0.55, showfliers=False)
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(PALETTE[i % len(PALETTE)]); patch.set_alpha(0.35)
        for i, v in enumerate(vals):
            x = np.random.default_rng(123 + i).normal(i + 1, 0.05, size=len(v))
            ax.scatter(x, v, s=12, color=PALETTE[i % len(PALETTE)], alpha=0.75, linewidths=0)
        ax.set_xticks(range(1, len(group_levels) + 1)); ax.set_xticklabels([f"{g} (n={len(vals[i])})" for i, g in enumerate(group_levels)])
        ax.set_ylabel(label); ax.set_title(f"α 多样性：{label}（{test} p={pval:.3g}）")
        saved = save_figure(fig, figdir / f"alpha_{metric}_box")
        figures.append(_meta(
            f"alpha_{metric}", f"图：α 多样性 {label} 箱线图",
            f"α 多样性指标={label}；分组={', '.join(f'{g}=n{len(vals[i])}' for i, g in enumerate(group_levels))}；统计检验={test}，p={pval:.3g}。",
            f"每个点是一个样本，箱体为四分位距；{test} p 值标在图标题中。", saved, package, "4.Differential"))

    # 4. PCoA for three distances with 95% ellipse and PERMANOVA F/R2/p
    import json
    res = result
    from scipy.spatial.distance import squareform
    # recompute distance matrices from filtered pair table? use result beta + pair_counts passed via closure not available; recompute filtered counts
    from .amplicon import load_counts, load_observations, filter_features, beta_distances
    raw_counts, _ = load_counts(table_path)
    meta_idx = load_observations(obs_path, res["params"].get("group_column", "group"))
    group_col = res["params"].get("group_column", "group")
    ref, tgt = res["params"].get("reference"), res["params"].get("target")
    pair_meta = meta_idx.loc[meta_idx[group_col].astype(str).isin([ref, tgt])]
    pair_counts = filter_features(raw_counts)[list(pair_meta.index)]
    dists = beta_distances(pair_counts)
    for metric, label in (("bray_curtis", "Bray-Curtis"), ("jaccard", "Jaccard"), ("aitchison", "Aitchison")):
        D = np.asarray(dists[metric], dtype=float)
        D = (D + D.T) / 2
        m = D.shape[0]
        H = np.eye(m) - np.ones((m, m)) / m
        B = -0.5 * H @ (D ** 2) @ H
        eigvals, eigvecs = np.linalg.eigh(B)
        idx = np.argsort(eigvals)[::-1]
        eigvals, eigvecs = eigvals[idx], eigvecs[:, idx]
        coords = eigvecs[:, :2] * np.sqrt(np.maximum(eigvals[:2], 0))
        pos = eigvals[eigvals > 0].sum()
        expl = (eigvals[:2] / pos * 100) if pos > 0 else np.array([0, 0])
        labs = pair_meta[group_col].astype(str).to_numpy()
        fig, ax = plt.subplots(figsize=(5.8, 4.8))
        from matplotlib.patches import Ellipse
        for gi, g in enumerate(sorted(set(labs))):
            mask = labs == g
            pts = coords[mask]
            col = PALETTE[gi % len(PALETTE)]
            ax.scatter(pts[:, 0], pts[:, 1], s=22, color=col, alpha=0.8, label=f"{g} (n={int(mask.sum())})", linewidths=0)
            if mask.sum() >= 3:
                cov = np.cov(pts.T)
                vals, vecs = np.linalg.eigh(cov)
                order = vals.argsort()[::-1]; vals, vecs = vals[order], vecs[:, order]
                angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
                w, h = 2 * np.sqrt(np.maximum(vals, 0) * 5.991)
                ax.add_patch(Ellipse(pts.mean(0), w, h, angle=angle, fill=False, edgecolor=col, lw=1.2, alpha=0.9))
        pm = res["beta_diversity"][metric]["permanova"]
        ax.set_xlabel(f"PCoA1 ({expl[0]:.1f}%)"); ax.set_ylabel(f"PCoA2 ({expl[1]:.1f}%)")
        ax.set_title(f"PCoA（{label}）PERMANOVA F={pm['pseudo_f']:.2f}, R²={pm['r2']:.3f}, p={pm['p_value']:.3f}")
        ax.legend(frameon=False)
        saved = save_figure(fig, figdir / f"pcoa_{metric}")
        figures.append(_meta(
            f"pcoa_{metric}", f"图：β 多样性 PCoA（{label}）",
            f"距离={label}；样本={ref} vs {tgt}，共 {int(m)} 个样本；阴影/椭圆为 95% 置信椭圆（n≥3 的组）；PERMANOVA pseudo-F={pm['pseudo_f']:.2f}, R²={pm['r2']:.3f}, p={pm['p_value']:.3f}（置换 {res['params'].get('permutations')} 次）。",
            "点越远表示群落组成差异越大；点按组着色，椭圆重叠越多表示组间差异越小；标题给出 PERMANOVA 统计量。", saved, package, "4.Differential"))

    # 5. differential abundance consensus lollipop
    cons_path = package / "4.Differential" / "analysis" / "differential_consensus.tsv"
    if cons_path.is_file():
        cons = pd.read_csv(cons_path, sep="\t")
        sig = cons[cons["consensus_significant"].astype(str).str.lower().isin(["true", "1"])].copy()
        if len(sig):
            eff_cols = [c for c in ("ancombc_effect", "maaslin2_effect", "linda_effect", "aldex2_effect") if c in sig.columns]
            sig["mean_effect"] = sig[eff_cols].apply(pd.to_numeric, errors="coerce").mean(axis=1)
            sig = sig.sort_values("mean_effect")
            names = sig["feature_id"].astype(str).tolist()
            if tax_ok:
                tax_map = tax.reset_index().set_index(tax.columns[0]) if tax.columns[0] != "feature_id" else tax.reset_index().set_index(tax.columns[0])
                # fallback: try original feature id lookup
            fig, ax = plt.subplots(figsize=(6.6, max(3.2, 0.25 * len(sig) + 1.6)))
            y = np.arange(len(sig))
            colors = [PALETTE[1] if v > 0 else PALETTE[0] for v in sig["mean_effect"]]
            ax.hlines(y, 0, sig["mean_effect"], color=colors, lw=1.5)
            ax.scatter(sig["mean_effect"], y, color=colors, s=30, zorder=3)
            ax.axvline(0, color=theme.color("muted"), lw=0.7)
            ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8)
            n_methods = int(sig["n_methods_significant"].max()) if "n_methods_significant" in sig else len(eff_cols)
            ax.set_xlabel("平均效应量（四种方法均值）")
            ax.set_title(f"差异丰度共识阳性（{len(sig)} 个特征；共识={n_methods} methods）")
            saved = save_figure(fig, figdir / "da_consensus_lollipop")
            figures.append(_meta(
                "da_consensus", "图：差异丰度共识棒棒糖图",
                f"四种差异丰度方法（ANCOM-BC2、MaAsLin2、LinDA、ALDEx2）的共识阳性特征 {len(sig)} 个；效应量为四种方法可用效应的均值；方向按正负着色。",
                "每个点/横线代表一个共识阳性特征，横轴为平均效应量，正负方向分别着色；越靠右/左表示效应越大。", saved, package, "4.Differential"))
    return figures


# --------------------------------------------------------------------- metabolomics
def metabolomics_extra_figures(out_dir: Path, processed: pd.DataFrame, meta: pd.DataFrame,
                               group_col: str, linear: pd.DataFrame, pls_info: dict,
                               reference: str, target: str, alpha: float) -> dict:
    plt = _plt()
    figdir = out_dir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    out = {}
    # PLS-DA scores + VIP + heatmap
    from sklearn.preprocessing import StandardScaler
    from sklearn.cross_decomposition import PLSRegression
    from scipy.stats import mannwhitneyu
    ids = [s for s in meta.index if str(meta.at[s, group_col]) in (reference, target) and s in processed.columns]
    if len(ids) >= 4:
        X = processed[ids].to_numpy(dtype=float).T
        labels = np.array([1 if str(meta.at[s, group_col]) == target else 0 for s in ids])
        Xs = StandardScaler().fit_transform(X)
        ncomp = int(max(1, min(2, pls_info.get("n_components_chosen", [2])[0] if isinstance(pls_info.get("n_components_chosen"), list) and pls_info.get("n_components_chosen") else 2)))
        pls = PLSRegression(n_components=ncomp).fit(Xs, labels)
        t = pls.x_scores_
        try:
            r2y = float(pls.score(Xs, labels))
        except Exception:
            r2y = float("nan")
        # label-permutation test (50 permutations, 5-fold CV Q2 null distribution)
        from sklearn.model_selection import StratifiedKFold
        from sklearn.metrics import r2_score
        rng = np.random.default_rng(123)
        n_perm = 50
        obs_q2 = pls_info.get("cv_q2", float("nan"))
        null = []
        try:
            for _ in range(n_perm):
                y_perm = rng.permutation(labels)
                preds = np.zeros(len(y_perm))
                skf = StratifiedKFold(n_splits=min(5, int(min((y_perm == 0).sum(), (y_perm == 1).sum()))), shuffle=True, random_state=123)
                for tr, te in skf.split(Xs, y_perm):
                    m = PLSRegression(n_components=ncomp).fit(Xs[tr], y_perm[tr])
                    preds[te] = m.predict(Xs[te]).ravel()
                null.append(float(1.0 - ((y_perm - preds) ** 2).sum() / max(((y_perm - y_perm.mean()) ** 2).sum(), 1e-12)))
            perm_p = float((1 + sum(v >= obs_q2 for v in null)) / (n_perm + 1))
        except Exception:
            perm_p = float("nan")
        fig, ax = plt.subplots(figsize=(5.8, 4.6))
        for gi, g in enumerate([reference, target]):
            mask = labels == gi
            ax.scatter(t[mask, 0], t[mask, 1] if t.shape[1] > 1 else np.zeros(mask.sum()), s=35,
                       color=PALETTE[gi], label=f"{g} (n={int(mask.sum())})", linewidths=0)
        ax.set_xlabel("PLS-DA 成分 1"); ax.set_ylabel("PLS-DA 成分 2")
        ax.set_title(f"PLS-DA 得分图（R²Y={r2y:.3f}; Q²={pls_info.get('cv_q2'):.3f}; 置换 p={perm_p:.3g}）")
        ax.legend(frameon=False)
        saved = save_figure(fig, figdir / "plsda_scores")
        out["plsda_scores"] = {"figure": "figures/plsda_scores.png", "pdf": "figures/plsda_scores.pdf",
            "title": "PLS-DA 得分图", "caption": f"PLS-DA（{reference} vs {target}，n={len(ids)}）；R²Y={r2y:.3f}，交叉验证 Q²={pls_info.get('cv_q2'):.3f}，平衡准确率={pls_info.get('balanced_accuracy_mean'):.3f}；{n_perm} 次标签置换检验 p={perm_p:.3g}。",
            "how_to": "点按分组着色，横纵轴为 PLS-DA 潜在成分；两组分离越开表示判别越好，但需结合 Q² 判断是否过拟合。"}
        # VIP scores
        weights = pls.x_weights_[:, 0]
        vip = np.sqrt(len(weights) * (weights ** 2) / np.sum(weights ** 2))
        vdf = pd.DataFrame({"feature_id": processed.index, "VIP": vip}).sort_values("VIP", ascending=False).head(20)
        fig, ax = plt.subplots(figsize=(5.6, max(3.2, 0.25 * len(vdf) + 1.4)))
        ax.barh(range(len(vdf)), vdf["VIP"][::-1], color=PALETTE[0])
        ax.set_yticks(range(len(vdf))); ax.set_yticklabels(vdf["feature_id"][::-1], fontsize=8)
        ax.axvline(1.0, color=theme.up_color(), ls="--", lw=0.8)
        ax.set_xlabel("VIP（成分 1）"); ax.set_title("VIP 前 20 代谢物")
        saved = save_figure(fig, figdir / "vip_top20")
        out["vip"] = {"figure": "figures/vip_top20.png", "pdf": "figures/vip_top20.pdf",
            "title": "VIP 条形图（前 20）", "caption": f"PLS-DA 成分 1 的变量重要性投影（VIP）前 20 个代谢物；虚线为 VIP=1；n={len(ids)}。",
            "how_to": "条形越长表示该代谢物对分组判别贡献越大；VIP>1 通常视为重要变量，但这是单变量之外的排序，不等同于显著差异。"}
        # heatmap of significant differential metabolites (or top 20 by q)
        sig = linear.sort_values("qvalue").head(min(30, len(linear)))
        mat = processed.loc[sig["feature_id"], ids].to_numpy(dtype=float)
        if mat.size:
            mat = (mat - mat.mean(axis=1, keepdims=True)) / np.where(mat.std(axis=1, keepdims=True) == 0, 1, mat.std(axis=1, keepdims=True))
            fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.23 * len(sig) + 1.5)))
            im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5, interpolation="nearest")
            ax.set_yticks(range(len(sig))); ax.set_yticklabels(sig["feature_id"], fontsize=7)
            ax.set_xticks(range(len(ids))); ax.set_xticklabels(ids, rotation=90, fontsize=6)
            ax.set_title(f"差异代谢物聚类热图（按 q 值前 {len(sig)}，行 z 分数）")
            fig.colorbar(im, ax=ax, shrink=0.7, label="行 z 分数")
            saved = save_figure(fig, figdir / "differential_heatmap")
            out["heatmap"] = {"figure": "figures/differential_heatmap.png", "pdf": "figures/differential_heatmap.pdf",
                "title": "差异代谢物热图", "caption": f"按线性模型 q 值排序前 {len(sig)} 个代谢物；行 z 分数；样本 n={len(ids)}；阈值 q<{alpha:g} 的差异代谢物见正文火山图。",
                "how_to": "红色表示相对该行均值更高，蓝色更低；行顺序按 q 值，列按分组排列。"}
    return out


def rnaseq_extra_figures(results: Path, alpha: float, lfc_threshold: float) -> list[dict]:
    plt = _plt()
    figdir = results / "4.Differential" / "plots"
    figdir.mkdir(parents=True, exist_ok=True)
    figures = []
    vst_path = results / "4.Differential" / "vst_counts.tsv"
    if vst_path.is_file():
        vst = pd.read_csv(vst_path, sep="\t", index_col=0)
        # 1. sample correlation heatmap with clustering
        corr = vst.corr(method="pearson")
        from scipy.cluster.hierarchy import linkage, leaves_list
        order = leaves_list(linkage(1 - corr.to_numpy(), method="average"))
        corr = corr.iloc[order, order]
        fig, ax = plt.subplots(figsize=(8.0, 6.8))
        im = ax.imshow(corr.to_numpy(), cmap=theme.continuous_cmap(), interpolation="nearest")
        ax.set_xticks(range(len(corr))); ax.set_xticklabels(corr.columns, rotation=90, fontsize=7)
        ax.set_yticks(range(len(corr))); ax.set_yticklabels(corr.index, fontsize=7)
        for i in range(len(corr)):
            for j in range(len(corr)):
                val = corr.iloc[i, j]
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=5.5,
                        color="white" if val < corr.to_numpy().mean() else "#111")
        ax.set_title(f"样本相关性热图（Pearson，聚类排序，n={len(corr)}）")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Pearson r")
        saved = save_figure(fig, figdir / "sample_correlation_heatmap")
        figures.append({**_meta("sample_correlation", "图：样本相关性热图", f"基于 VST 表达量的样本间 Pearson 相关；n={len(corr)}；行/列按平均连接聚类排序。", "颜色越亮表示样本间表达越相似；对角线为 1；聚类应使同组样本聚集。", saved, results, "4.Differential")})
        # 2. expression distribution
        fig, ax = plt.subplots(figsize=(8.0, 4.6))
        data = [vst[c].to_numpy(dtype=float) for c in vst.columns]
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False)
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(PALETTE[i % len(PALETTE)]); patch.set_alpha(0.5)
        ax.set_xticks(range(1, len(vst.columns) + 1)); ax.set_xticklabels(vst.columns, rotation=90, fontsize=7)
        ax.set_ylabel("VST 表达量"); ax.set_title(f"表达量分布（VST，n={len(vst.columns)} 样本）")
        saved = save_figure(fig, figdir / "expression_distribution")
        figures.append({**_meta("expression_distribution", "图：表达量分布图", f"各样本 VST 变换后表达量箱线图；样本 n={len(vst.columns)}。", "不同样本的箱体高度与中位数应接近，明显偏离可能提示质控问题。", saved, results, "4.Differential")})
    # 3. all differential genes heatmap
    diff_files = sorted((results / "4.Differential" / "differential").glob("*.tsv"))
    if diff_files and vst_path.is_file():
        diff = pd.read_csv(diff_files[0], sep="\t")
        padj = pd.to_numeric(diff.get("padj"), errors="coerce").fillna(1.0)
        sig = diff[(padj < alpha) & (pd.to_numeric(diff.get("log2FoldChange"), errors="coerce").fillna(0).abs() >= lfc_threshold)]
        if len(sig):
            ids = [g for g in sig["gene_id"].astype(str) if g in vst.index]
            mat = vst.loc[ids].to_numpy(dtype=float)
            mat = (mat - mat.mean(axis=1, keepdims=True)) / np.where(mat.std(axis=1, keepdims=True) == 0, 1, mat.std(axis=1, keepdims=True))
            from scipy.cluster.hierarchy import linkage, leaves_list
            g_order = leaves_list(linkage(mat, method="average")) if len(ids) > 1 else np.array([0])
            mat = mat[g_order]
            fig, ax = plt.subplots(figsize=(8.2, max(3.5, min(16, 0.16 * len(ids) + 2))))
            im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5, interpolation="nearest")
            labels = sig.set_index("gene_id").reindex([ids[i] for i in g_order]).get("gene_name", pd.Series(dtype=str)).astype(str).tolist()
            ax.set_yticks(range(len(ids))); ax.set_yticklabels(labels if len(labels) == len(ids) else [ids[i] for i in g_order], fontsize=6)
            ax.set_xticks(range(vst.shape[1])); ax.set_xticklabels(vst.columns, rotation=90, fontsize=6)
            ax.set_title(f"全部双阈值差异基因聚类热图（{len(ids)} 个基因，行 z 分数）")
            fig.colorbar(im, ax=ax, shrink=0.7, label="行 z 分数")
            saved = save_figure(fig, figdir / "all_significant_heatmap")
            figures.append({**_meta("all_sig_heatmap", "图：全部差异基因聚类热图", f"满足 padj < {alpha:g} 且 |log2FC| ≥ {lfc_threshold:g} 的全部 {len(ids)} 个基因；行 z 分数；样本 n={vst.shape[1]}；基因按聚类排序。", "红色表示相对该基因均值更高，蓝色更低；列按样本表顺序排列。", saved, results, "4.Differential")})
    # 4. GSEA curve + bubble from prerank tables
    gsea_files = sorted((results / "5.Enrichment" / "enrichment").glob("*_gsea.tsv"))
    if gsea_files:
        gdf = pd.read_csv(gsea_files[0], sep="\t")
        gdf = gdf.sort_values("NES", ascending=False)
        top = gdf.head(15)
        fig, ax = plt.subplots(figsize=(7.2, max(3.6, 0.3 * len(top) + 1.5)))
        y = np.arange(len(top))
        size = 40 + 160 * (top["FDR q-val"].fillna(1).clip(0, 1).rsub(1))
        colors = [PALETTE[1] if v > 0 else PALETTE[0] for v in top["NES"]]
        ax.scatter(top["NES"], y, s=size, c=colors, alpha=0.8, edgecolor="white")
        ax.axvline(0, color=theme.color("muted"), lw=0.7)
        ax.set_yticks(y); ax.set_yticklabels(top["Term"], fontsize=7); ax.invert_yaxis()
        ax.set_xlabel("NES（归一化富集分数）"); ax.set_title("GSEA 气泡图（前 15 条通路，尺寸=FDR 显著性）")
        saved = save_figure(fig, figdir / "gsea_bubble")
        figures.append({**_meta("gsea_bubble", "图：GSEA 富集气泡图", f"prerank GSEA 前 15 条通路（NES 排序）；点大小按 1-FDR 缩放；阈值 FDR<{gdf.attrs.get('fdr', 0.25)}（若表中无则按 0.25 约定）；共 {len(gdf)} 条通路。", "横轴为 NES，正值偏向上调、负值偏向调；点越大表示 FDR 越小（越显著）。", saved, results, "5.Enrichment")})
        # enrichment curve for top set using ranked genes and GMT if possible
        # rank by stat from differential table
        try:
            if diff_files and vst_path.is_file():
                diff = pd.read_csv(diff_files[0], sep="\t")
                ranked = diff.dropna(subset=["stat"]).sort_values("stat", ascending=False)
                top_term = top.iloc[0]["Term"]
                gmt_path = None
                for cand in (Path.cwd() / "omicsflow" / "datasets" / "h.all.v2023.2.Hs.symbols.gmt",):
                    if cand.is_file(): gmt_path = cand
                if gmt_path:
                    genes = None
                    for line in gmt_path.read_text(encoding="utf-8").splitlines():
                        parts = line.split("\t")
                        if parts and parts[0] == top_term:
                            genes = set(parts[2:]); break
                    if genes:
                        symbols = ranked["gene_name"].astype(str).tolist()
                        hits = np.array([1.0 if g in genes else 0.0 for g in symbols])
                        weights = ranked["stat"].astype(float).abs().to_numpy()
                        dec = weights * hits
                        N = len(symbols); missing = len(genes - set(symbols))
                        if missing: dec = np.concatenate([dec, np.zeros(missing)])
                        inc = np.cumsum(dec) / max(dec.sum(), 1e-12)
                        positions = np.where(hits > 0)[0]
                        if missing: positions = np.concatenate([positions, np.arange(N, N + missing)])
                        miss_steps = np.cumsum(1.0 - (positions.size > 0 and hits.sum() > 0) * np.zeros(N))  # placeholder
                        # running ES approximate: hit increments minus miss increments
                        # correct miss positions: all non-hits among ranked genes
                        is_hit_sorted = np.zeros(N, dtype=float); is_hit_sorted[positions[positions < N]] = 1.0
                        miss_cum = np.cumsum(1 - is_hit_sorted) / max((1 - is_hit_sorted).sum(), 1)
                        hit_cum = np.cumsum(is_hit_sorted)
                        hit_cum = hit_cum / max(hit_cum[-1], 1)
                        es = hit_cum - miss_cum
                        fig, ax = plt.subplots(figsize=(6.8, 3.8))
                        ax.plot(np.linspace(0, 1, len(es)), es, color=PALETTE[1] if top.iloc[0]["NES"] > 0 else PALETTE[0])
                        ax.axhline(0, color=theme.color("muted"), lw=0.7)
                        ax.set_xlabel("排序基因位置（0=高统计量端）"); ax.set_ylabel("Running enrichment score")
                        ax.set_title(f"GSEA 富集曲线：{top_term}（NES={top.iloc[0]['NES']:.2f}, FDR={top.iloc[0]['FDR q-val']:.3g}）")
                        saved = save_figure(fig, figdir / "gsea_curve")
                        figures.append({**_meta("gsea_curve", "图：GSEA 富集曲线", f"顶部通路 {top_term} 在全部排序基因（n={len(symbols)}，按 stat 排序）上的 running enrichment score；NES={top.iloc[0]['NES']:.2f}, FDR={top.iloc[0]['FDR q-val']:.3g}。", "曲线峰值越高（或谷值越深）表示富集越强；横轴从左到右为统计量从高到低。", saved, results, "5.Enrichment")})
        except Exception:
            pass
    return figures
