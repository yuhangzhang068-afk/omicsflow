"""Transcription factor activity family (decoupleR-style ULM) for bulk RNA-seq (Epic V2-B6).

The TF-target prior network is CollecTRI (mouse/human) cached offline in
``.cache/advanced_data/collectri_<organism>.tsv`` by ``scripts/fetch_advanced_data.py``;
tests may inject a synthetic network through ``ctx["tf_network"]`` (DataFrame or
TSV path).  Per-sample TF activity is estimated with the univariate linear model
(ULM) used by ``decoupleR::run_ulm``: the zero-padded mor vector of every TF is
correlated with each sample's expression vector across all expressed genes and
converted to a t-statistic (df = n_genes - 2).  The Python/scipy vectorised
implementation is the primary path; ``scripts/references/tf_activity_ref.R``
runs ``decoupleR::run_ulm`` from the optional ``.cache/Rlib`` as an independent
reference.  A signed mor-weighted mean expression (WME) score is additionally
written as a consistency check.

If no network is available the family degrades gracefully: it writes an empty
manifest and returns an explanatory summary without raising, so delivery is
never blocked.  Outputs live under ``<package>/9.Advanced/tf_activity/``.
"""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats

from . import theme
from .rnaseq_pathway_activity import (
    BASE_REL as _PATHWAY_BASE_REL,
    _bh_adjust,
    _cluster_order,
    _cohens_d,
    _draw_groupbar_heatmap,
    _expression_input,
    _get_contrasts,
    _group_colors,
    _groups_series,
    _jsonable,
    _pca_coordinates,
    _plate,
    _rel,
    _r,
    _safe_corr,
    _safe_token,
    _safe_ttest,
    _safe_wilcoxon,
    _sample_order,
    _save_fig,
    _short_label,
    _symbol_expression,
    _zscore_rows,
    compute_pathway_activity,
)

FAMILY = "tf_activity"
BASE_REL = Path("9.Advanced") / "tf_activity"
DEFAULT_NETWORK_DIR = Path(__file__).resolve().parents[1] / ".cache" / "advanced_data"
MIN_TARGETS = 5
TOP_HEATMAP = 30
TOP_BOX = 15
TOP_NETWORK_TARGETS = 40
TOP_TF_PATHWAY = 20
PDF_METADATA = {"CreationDate": None, "ModDate": None}


# --------------------------------------------------------------------------- network input
def _read_network_file(path: Path) -> pd.DataFrame:
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)


def _load_network_frame(ctx: dict, organism: str) -> tuple[pd.DataFrame | None, str, str]:
    """Return (network frame, source label, warning/error text)."""
    if "tf_network" in ctx and ctx.get("tf_network") is not None:
        value = ctx["tf_network"]
        if isinstance(value, pd.DataFrame):
            return value.copy(), "ctx.tf_network (DataFrame)", ""
        if isinstance(value, (str, Path)):
            path = Path(value)
            if path.is_file():
                try:
                    return _read_network_file(path), f"ctx.tf_network ({path.name})", ""
                except Exception as exc:  # noqa: BLE001
                    return None, "", f"读取 ctx.tf_network 失败：{type(exc).__name__}: {exc}"
            return None, "", f"ctx.tf_network 路径不存在：{path.name}"
        return None, "", f"不支持的 ctx.tf_network 类型：{type(value).__name__}"
    cache_path = DEFAULT_NETWORK_DIR / f"collectri_{organism}.tsv"
    if cache_path.is_file():
        try:
            return _read_network_file(cache_path), f".cache/advanced_data/{cache_path.name}", ""
        except Exception as exc:  # noqa: BLE001
            return None, "", f"读取缓存网络失败：{type(exc).__name__}: {exc}"
    return (None, "",
            f"未找到 CollecTRI 网络（.cache/advanced_data/collectri_{organism}.tsv 不存在）；"
            "运行时禁止联网，请先运行 scripts/fetch_advanced_data.py 离线缓存；"
            "测试可通过 ctx['tf_network'] 注入合成网络")


def _normalize_network(frame: pd.DataFrame) -> tuple[pd.DataFrame | None, str]:
    if frame is None or not isinstance(frame, pd.DataFrame) or frame.empty:
        return None, "network is empty"
    data = frame.copy()
    data.columns = [str(c).strip() for c in data.columns]
    rename = {
        "source_genesymbol": "source", "target_genesymbol": "target",
        "genesymbol_source": "source", "genesymbol_target": "target",
        "tf": "source", "gene": "target", "weight": "mor",
    }
    for old, new in rename.items():
        if old in data.columns and new not in data.columns:
            data = data.rename(columns={old: new})
    if "source" not in data.columns or "target" not in data.columns:
        return None, "network must contain source/target columns"
    data["source"] = data["source"].astype(str).str.strip()
    data["target"] = data["target"].astype(str).str.strip()
    data = data[(data["source"].ne("")) & data["target"].ne("") & data["source"].ne("nan") & data["target"].ne("nan")]
    # mode / mor
    def _parse_bool(series: pd.Series) -> pd.Series:
        return series.astype(str).str.strip().str.lower().isin(["true", "1", "yes", "t"])

    mode_col = None
    if "mor" in data.columns:
        mor = pd.to_numeric(data["mor"], errors="coerce")
    else:
        mor = pd.Series(np.nan, index=data.index, dtype=float)
        if "mode" in data.columns:
            mode_col = data["mode"].astype(str).str.strip().str.lower()
        elif "is_stimulation" in data.columns or "is_inhibition" in data.columns:
            stim = _parse_bool(data["is_stimulation"]) if "is_stimulation" in data.columns else pd.Series(False, index=data.index)
            inhib = _parse_bool(data["is_inhibition"]) if "is_inhibition" in data.columns else pd.Series(False, index=data.index)
            mor = pd.Series(np.where(inhib & ~stim, -1.0, 1.0), index=data.index, dtype=float)
            mode_col = pd.Series(np.where(mor < 0, "inhibition", "stimulation"), index=data.index)
        else:
            mor = pd.Series(1.0, index=data.index, dtype=float)
    if mode_col is not None:
        pos_tokens = {"activation", "activating", "activator", "stimulation", "stimulating", "stimulate", "up", "positive", "1", "+1", "true"}
        neg_tokens = {"repression", "repressing", "repressor", "inhibition", "inhibiting", "inhibit", "down", "negative", "-1", "false"}
        derived = np.where(mode_col.isin(neg_tokens), -1.0, np.where(mode_col.isin(pos_tokens), 1.0, np.nan))
        mor = mor.where(mor.notna(), pd.Series(derived, index=data.index))
    mor = pd.to_numeric(mor, errors="coerce")
    data["mor"] = mor.where(mor.notna(), 1.0)
    data["mor"] = data["mor"].replace(0.0, 1.0)
    data["mode"] = np.where(data["mor"] < 0, "repression", "activation")
    if "confidence" in data.columns:
        conf = pd.to_numeric(data["confidence"], errors="coerce")
    elif "curation_effort" in data.columns:
        conf = pd.to_numeric(data["curation_effort"], errors="coerce")
    elif "likelihood" in data.columns:
        conf = pd.to_numeric(data["likelihood"], errors="coerce")
    else:
        conf = pd.Series(1.0, index=data.index, dtype=float)
    data["confidence"] = conf.fillna(1.0)
    data = data[["source", "target", "mor", "mode", "confidence"]]
    data = data.sort_values(["source", "target", "mor"], kind="mergesort")
    data = data.drop_duplicates(subset=["source", "target"], keep="first").reset_index(drop=True)
    return data, ""


def _filter_network(network: pd.DataFrame, symbol_expr: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    genes = set(symbol_expr.index.astype(str))
    base = network[network["target"].isin(genes)].copy()
    if base.empty:
        return pd.DataFrame(columns=["source", "target", "mor", "mode", "confidence"]), MIN_TARGETS
    for minsize in (MIN_TARGETS, 2, 1):
        counts = base.groupby("source")["target"].nunique()
        keep = counts[counts >= minsize].index
        subset = base[base["source"].isin(keep)].copy()
        if not subset.empty:
            subset = subset.sort_values(["source", "target"], kind="mergesort").reset_index(drop=True)
            return subset, int(minsize)
    return pd.DataFrame(columns=["source", "target", "mor", "mode", "confidence"]), MIN_TARGETS


# --------------------------------------------------------------------------- ULM / WME
def _ulm_scores(network: pd.DataFrame, symbol_expr: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """decoupleR::run_ulm equivalent: Pearson correlation t-stat across all genes."""
    genes = list(symbol_expr.index.astype(str))
    samples = list(symbol_expr.columns.astype(str))
    if not genes or not samples or network.empty:
        empty = pd.DataFrame(index=samples)
        return empty, empty.copy()
    X = symbol_expr.to_numpy(dtype=float)
    n_genes = len(genes)
    df = n_genes - 2
    gene_index = {g: i for i, g in enumerate(genes)}
    mean_x = X.mean(axis=0)
    xc = X - mean_x
    norm_x = np.sqrt(np.sum(xc ** 2, axis=0))
    tfs = sorted(network["source"].astype(str).unique().tolist())
    scores: dict[str, np.ndarray] = {}
    pvalues: dict[str, np.ndarray] = {}
    for tf in tfs:
        sub = network[network["source"] == tf]
        idx = np.array([gene_index.get(str(t), -1) for t in sub["target"]], dtype=int)
        valid = idx >= 0
        idx = idx[valid]
        mor = sub["mor"].to_numpy(dtype=float)[valid]
        if len(idx) == 0:
            continue
        num = mor @ X[idx, :] - float(mor.sum()) * mean_x
        norm_m = math.sqrt(max(float(np.sum(mor ** 2) - (float(mor.sum()) ** 2) / n_genes), 0.0))
        denom = norm_m * norm_x
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(denom > 0, num / denom, 0.0)
        r = np.clip(r, -1.0 + 1e-15, 1.0 - 1e-15)
        if df > 0:
            score = r * np.sqrt(df / ((1.0 - r) * (1.0 + r)))
            pvals = 2.0 * _stats.t.sf(np.abs(score), df)
        else:
            score = np.zeros_like(r)
            pvals = np.ones_like(r)
        scores[tf] = score
        pvalues[tf] = pvals
    if not scores:
        empty = pd.DataFrame(index=samples)
        return empty, empty.copy()
    ordered = sorted(scores)
    return (pd.DataFrame({tf: scores[tf] for tf in ordered}, index=samples),
            pd.DataFrame({tf: pvalues[tf] for tf in ordered}, index=samples))


def _wme_scores(network: pd.DataFrame, symbol_expr: pd.DataFrame, tfs: list[str]) -> pd.DataFrame:
    genes = list(symbol_expr.index.astype(str))
    samples = list(symbol_expr.columns.astype(str))
    if not tfs or not genes or not samples:
        return pd.DataFrame(index=samples, columns=tfs, dtype=float)
    X = symbol_expr.to_numpy(dtype=float)
    gene_index = {g: i for i, g in enumerate(genes)}
    out = {}
    for tf in tfs:
        sub = network[network["source"] == tf]
        idx = np.array([gene_index.get(str(t), -1) for t in sub["target"]], dtype=int)
        valid = idx >= 0
        idx = idx[valid]
        mor = sub["mor"].to_numpy(dtype=float)[valid]
        if len(idx) == 0:
            out[tf] = np.zeros(len(samples))
            continue
        denom = float(np.sum(np.abs(mor)))
        out[tf] = (mor @ X[idx, :]) / denom if denom > 0 else np.zeros(len(samples))
    return pd.DataFrame(out, index=samples)


# --------------------------------------------------------------------------- stats
def _tf_differential(activity: pd.DataFrame, groups: pd.Series, contrasts: list[dict], alpha: float):
    rows = []
    mean_rows = []
    for contrast in contrasts:
        ref = contrast["reference"]
        tgt = contrast["target"]
        ref_samples = [s for s in activity.index if str(groups.get(s, "all")) == str(ref)]
        tgt_samples = [s for s in activity.index if str(groups.get(s, "all")) == str(tgt)]
        for tf in activity.columns:
            ref_vals = activity.loc[ref_samples, tf].to_numpy(dtype=float)
            tgt_vals = activity.loc[tgt_samples, tf].to_numpy(dtype=float)
            m_ref = float(np.mean(ref_vals)) if len(ref_vals) else float("nan")
            m_tgt = float(np.mean(tgt_vals)) if len(tgt_vals) else float("nan")
            diff = float(m_tgt - m_ref) if len(ref_vals) and len(tgt_vals) else float("nan")
            stat, pval = _safe_ttest(ref_vals, tgt_vals)
            p_wilcox = _safe_wilcoxon(ref_vals, tgt_vals)
            d = _cohens_d(ref_vals, tgt_vals)
            rows.append({
                "contrast_id": contrast["id"], "variable": contrast["variable"],
                "reference": ref, "target": tgt, "tf": tf,
                "n_reference": int(len(ref_vals)), "n_target": int(len(tgt_vals)),
                "mean_reference": m_ref, "mean_target": m_tgt, "mean_difference": diff,
                "t_statistic": stat, "t_pvalue": pval, "t_padj": np.nan,
                "wilcoxon_pvalue": p_wilcox, "wilcoxon_padj": np.nan,
                "cohens_d": d,
                "direction": "up" if (math.isfinite(diff) and diff > 0) else ("down" if (math.isfinite(diff) and diff < 0) else "unchanged"),
            })
            mean_rows.append({
                "contrast_id": contrast["id"], "variable": contrast["variable"],
                "reference": ref, "target": tgt, "tf": tf,
                "n_reference": int(len(ref_vals)), "n_target": int(len(tgt_vals)),
                "mean_reference": m_ref, "mean_target": m_tgt,
                "sd_reference": float(np.std(ref_vals, ddof=1)) if len(ref_vals) > 1 else float("nan"),
                "sd_target": float(np.std(tgt_vals, ddof=1)) if len(tgt_vals) > 1 else float("nan"),
                "mean_difference": diff,
            })
    differential = pd.DataFrame(rows)
    group_means = pd.DataFrame(mean_rows)
    if not differential.empty:
        for cid, index in differential.groupby("contrast_id", sort=False).groups.items():
            sub = differential.loc[index]
            differential.loc[index, "t_padj"] = _bh_adjust(sub["t_pvalue"].to_numpy(dtype=float))
            differential.loc[index, "wilcoxon_padj"] = _bh_adjust(sub["wilcoxon_pvalue"].to_numpy(dtype=float))
        differential["significant_t"] = pd.to_numeric(differential["t_padj"], errors="coerce") < alpha
        differential["significant_wilcox"] = pd.to_numeric(differential["wilcoxon_padj"], errors="coerce") < alpha
        differential["significant"] = differential["significant_t"]
        up = differential[(differential["significant_t"]) & (pd.to_numeric(differential["mean_difference"], errors="coerce") > 0)].copy()
        down = differential[(differential["significant_t"]) & (pd.to_numeric(differential["mean_difference"], errors="coerce") < 0)].copy()
    else:
        up = differential.copy()
        down = differential.copy()
    if not up.empty:
        up = up.sort_values(["t_padj", "mean_difference", "tf"],
                            ascending=[True, False, True], kind="mergesort")
    if not down.empty:
        down = down.sort_values(["t_padj", "mean_difference", "tf"],
                                ascending=[True, False, True], kind="mergesort")
    return differential, group_means, up.reset_index(drop=True), down.reset_index(drop=True)


def _tf_top_table(differential: pd.DataFrame, per_contrast: int = 20) -> pd.DataFrame:
    if differential.empty:
        return differential.copy()
    parts = []
    for cid, sub in differential.groupby("contrast_id", sort=False):
        part = sub.copy()
        part["_abs_diff"] = pd.to_numeric(part["mean_difference"], errors="coerce").abs().fillna(0.0)
        part["_padj"] = pd.to_numeric(part["t_padj"], errors="coerce").fillna(1.0)
        part = part.sort_values(["_padj", "_abs_diff", "tf"], ascending=[True, False, True], kind="mergesort")
        part = part.head(per_contrast).drop(columns=["_abs_diff", "_padj"]).copy()
        part.insert(0, "rank", np.arange(1, len(part) + 1))
        parts.append(part)
    return pd.concat(parts, ignore_index=True, sort=False)


def _histogram_table(values: np.ndarray, n_bins: int = 12, prefix: str = "bin") -> pd.DataFrame:
    arr = pd.to_numeric(pd.Series(values), errors="coerce").dropna().to_numpy(dtype=float)
    if arr.size == 0:
        return pd.DataFrame(columns=["bin_left", "bin_right", "count"])
    lo, hi = float(arr.min()), float(arr.max())
    if hi <= lo:
        return pd.DataFrame([{"bin_left": lo, "bin_right": hi, "count": int(arr.size)}])
    bins = int(max(2, min(n_bins, max(2, int(math.ceil(math.sqrt(arr.size)))))))
    counts, edges = np.histogram(arr, bins=bins, range=(lo, hi))
    return pd.DataFrame({
        "bin_left": [float(edges[i]) for i in range(len(counts))],
        "bin_right": [float(edges[i + 1]) for i in range(len(counts))],
        "count": [int(c) for c in counts],
    })


# --------------------------------------------------------------------------- output registry
class _Output:
    def __init__(self, package: Path):
        self.package = Path(package)
        self.base_dir = self.package / BASE_REL
        self.base_dir.mkdir(parents=True, exist_ok=True)
        (self.base_dir / "tables").mkdir(parents=True, exist_ok=True)
        (self.base_dir / "figures").mkdir(parents=True, exist_ok=True)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._fig_ids: set[str] = set()
        self._table_ids: set[str] = set()

    def add_table(self, frame: pd.DataFrame, name: str, table_id: str, title: str, caption: str) -> dict:
        if table_id in self._table_ids:
            raise ValueError(f"duplicate table id: {table_id}")
        self._table_ids.add(table_id)
        path = self.base_dir / "tables" / f"{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA")
        record = {
            "id": table_id, "path": _rel(path, self.package), "title": title,
            "caption": caption, "rows": int(len(frame)), "columns": [str(c) for c in frame.columns],
        }
        self.tables.append(record)
        return record

    def add_figure(self, plt, fig, name: str, figure_id: str, title: str, caption: str, how_to: str,
                   method: str, params: dict, table_ids: list[str]) -> dict:
        if figure_id in self._fig_ids:
            raise ValueError(f"duplicate figure id: {figure_id}")
        self._fig_ids.add(figure_id)
        saved = _save_fig(plt, fig, self.base_dir / "figures" / name)
        record = {
            "id": figure_id, "title": title, "caption": caption, "how_to": how_to,
            "png": _rel(saved["png"], self.package), "pdf": _rel(saved["pdf"], self.package),
            "method": method, "params": _jsonable(params),
            "tables": list(table_ids),
        }
        self.figures.append(record)
        return record


def _short_tf(name: str, width: int = 26) -> str:
    text = str(name)
    return text if len(text) <= width else text[: width - 1] + "…"


# --------------------------------------------------------------------------- figures
def _build_figures(plt, out: _Output, package: Path, activity: pd.DataFrame, groups: pd.Series,
                   network: pd.DataFrame, annotation: pd.DataFrame, differential: pd.DataFrame,
                   group_means: pd.DataFrame, top_table: pd.DataFrame, wme_scores: pd.DataFrame,
                   wme_consistency: pd.DataFrame, degree_table: pd.DataFrame, pca_df: pd.DataFrame,
                   pc1_pct: float, pc2_pct: float, contrasts: list[dict], alpha: float, seed: int,
                   method: str, settings: dict, pathway_activity: pd.DataFrame | None,
                   confidence_table: pd.DataFrame, target_size_table: pd.DataFrame) -> dict[str, str]:
    from matplotlib.patches import Patch

    samples = list(activity.index)
    tfs = list(activity.columns)
    levels = sorted(set(groups.astype(str).tolist()))
    colors = _group_colors(levels)
    group_counts = {lev: int((groups.astype(str) == lev).sum()) for lev in levels}
    group_text = ", ".join(f"{lev}=n{group_counts[lev]}" for lev in levels)
    table_id_by_name = {Path(tab["path"]).stem: tab["id"] for tab in out.tables}

    def tid(name: str) -> str:
        return table_id_by_name.get(name, "")

    fig_paths: dict[str, str] = {}

    # 1. TF activity heatmap top 30 TFs with group bar
    if tfs:
        variances = activity.var(axis=0, ddof=1).fillna(0.0)
        top_tfs = list(variances.sort_values(ascending=False, kind="mergesort").index[:TOP_HEATMAP])
        ordered_samples = _sample_order(samples, groups, levels)
        mat = activity.loc[ordered_samples, top_tfs].to_numpy(dtype=float).T
        zmat = _zscore_rows(mat)
        row_order = _cluster_order(zmat)
        fig = _draw_groupbar_heatmap(
            plt, zmat, ordered_samples, groups, levels, [_short_tf(t, 24) for t in top_tfs],
            f"TF activity (ULM) - top {len(top_tfs)} TFs, row z-score (n={len(samples)} samples)",
            "Samples (grouped)", "Transcription factor", "Row z-score", -2.5, 2.5, row_order,
        )
        caption = (
            f"TF 活性热图：基于 {len(network)} 条映射 TF-靶基因边，对 {len(tfs)} 个 TF × {len(samples)} 个样本"
            f"计算 decoupleR 风格 ULM 活性分数；图中展示样本间方差最大的前 {len(top_tfs)} 个 TF，"
            f"每行按 z 分数标准化，样本按分组排列（{group_text}）；完整矩阵见 tf_activity_matrix.tsv。"
        )
        how_to = (
            "行是 TF（名称截短），列是样本，顶部色条为分组；颜色为该 TF 在各样本间的 z 分数（红高蓝低），"
            "行按聚类排序；活性分数来自零填充 mor 向量与全基因表达向量的相关 t 统计量。"
        )
        rec = out.add_figure(
            plt, fig, "tf_activity_heatmap", "tf_activity:heatmap",
            "图：TF 活性热图（样本×top 30 TF，含分组条）", caption, how_to, method,
            {"n_samples": len(samples), "n_tfs": len(tfs), "top_n": len(top_tfs), "seed": seed},
            [tid("tf_activity_matrix")],
        )
        fig_paths["heatmap"] = rec["png"]

        # 2. TF activity PCA
        fig, ax = plt.subplots(figsize=(5.6, 4.6))
        merged_groups = pca_df["sample"].astype(str).map(lambda s: str(groups.get(s, "all")))
        for lev in levels:
            mask = merged_groups == lev
            if not mask.any():
                continue
            ax.scatter(pca_df.loc[mask, "PC1"], pca_df.loc[mask, "PC2"], s=32,
                       color=colors[lev], label=f"{lev} (n={int(mask.sum())})",
                       edgecolors="white", linewidths=0.5, alpha=0.9)
        ax.axhline(0, color=theme.color("muted"), linewidth=0.6)
        ax.axvline(0, color=theme.color("muted"), linewidth=0.6)
        ax.set_xlabel(f"PC1 ({pc1_pct:.1f}% variance)")
        ax.set_ylabel(f"PC2 ({pc2_pct:.1f}% variance)")
        ax.set_title(f"TF activity PCA (n={len(samples)} samples, {len(tfs)} TFs)")
        ax.legend(frameon=False, fontsize=theme.type_scale("legend"))
        caption = (
            f"TF 活性 PCA：对 {len(tfs)} 个 TF 的 ULM 活性分数按 TF 标准化后做 PCA，共 {len(samples)} 个样本；"
            f"PC1 解释 {pc1_pct:.1f}% 方差，PC2 解释 {pc2_pct:.1f}% 方差；分组为 {group_text}。坐标见 tf_pca_scores.tsv。"
        )
        how_to = "每个点是一个样本，按分组着色；括号内为解释方差比例；距离越近表示 TF 活性谱越相似。"
        rec = out.add_figure(
            plt, fig, "tf_activity_pca", "tf_activity:pca",
            "图：TF 活性 PCA", caption, how_to, method,
            {"n_samples": len(samples), "n_tfs": len(tfs),
             "pc1_variance_pct": pc1_pct, "pc2_variance_pct": pc2_pct, "seed": seed},
            [tid("tf_pca_scores")],
        )
        fig_paths["pca"] = rec["png"]

        # 3. per-sample score distribution
        data = [activity.loc[s].to_numpy(dtype=float) for s in samples]
        fig, ax = plt.subplots(figsize=(max(5.2, min(12.5, 0.36 * len(samples) + 2.2)), 4.0))
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False)
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(colors.get(str(groups.get(samples[i], "all")), theme.categorical(0)))
            patch.set_alpha(0.45)
        ax.set_xticks(range(1, len(samples) + 1))
        ax.set_xticklabels(samples, rotation=90, fontsize=theme.type_scale("note"))
        ax.set_xlabel("Sample")
        ax.set_ylabel("TF activity (ULM score)")
        ax.set_title(f"Per-sample TF activity distribution (n={len(samples)} samples, {len(tfs)} TFs)")
        caption = (
            f"每样本 TF 活性分布：每个箱体汇总该样本在 {len(tfs)} 个 TF 上的 ULM 活性分数；"
            f"样本数 n={len(samples)}，分组为 {group_text}，箱体颜色对应分组；长表见 tf_activity_long.tsv。"
        )
        how_to = "横轴为样本，纵轴为跨 TF 的 ULM 活性分数；箱体为四分位距、中线为中位数；样本间分布偏移提示批次效应。"
        rec = out.add_figure(
            plt, fig, "tf_activity_distribution", "tf_activity:distribution",
            "图：每样本 TF 活性分数分布箱线图", caption, how_to, method,
            {"n_samples": len(samples), "n_tfs": len(tfs)},
            [tid("tf_activity_long")],
        )
        fig_paths["distribution"] = rec["png"]

        # 4. sample-sample correlation heatmap of TF activity
        if len(samples) > 1:
            corr = activity.corr(method="pearson").fillna(0.0)
            order = _cluster_order(corr.to_numpy(dtype=float))
            ordered = corr.iloc[order, order]
            fig, ax = plt.subplots(figsize=(max(5.2, min(11.5, 0.34 * len(samples) + 2.4)),
                                              max(4.6, min(11.0, 0.34 * len(samples) + 2.2))))
            im = ax.imshow(ordered.to_numpy(dtype=float), cmap=theme.diverging_cmap(),
                           vmin=-1.0, vmax=1.0, aspect="auto", interpolation="nearest")
            ax.set_xticks(np.arange(len(ordered)))
            ax.set_xticklabels(ordered.columns, rotation=90, fontsize=theme.type_scale("note"))
            ax.set_yticks(np.arange(len(ordered)))
            ax.set_yticklabels(ordered.index, fontsize=theme.type_scale("note"))
            ax.set_xlabel("Sample")
            ax.set_ylabel("Sample")
            ax.set_title(f"Sample-sample TF activity correlation (Pearson r, n={len(samples)} samples)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Pearson r")
            fig.subplots_adjust(left=0.16, right=0.92, top=0.90, bottom=0.22)
            vals = ordered.to_numpy(dtype=float)
            off = vals[~np.eye(vals.shape[0], dtype=bool)] if vals.shape[0] > 1 else np.array([])
            caption = (
                f"样本间 TF 活性相关热图：基于 {len(tfs)} 个 TF 的 ULM 活性分数计算 {len(samples)} 个样本间 Pearson 相关；"
                f"非对角相关中位数 {float(np.median(off)) if off.size else float('nan'):.3f}，"
                f"范围 {float(np.min(off)) if off.size else float('nan'):.3f}–{float(np.max(off)) if off.size else float('nan'):.3f}；"
                f"样本按平均连接聚类排序。"
            )
            how_to = "行/列均为样本，颜色为 TF 活性谱的 Pearson 相关（红=相似、蓝=相反）；对角线为 1；同组样本应聚成块。"
            rec = out.add_figure(
                plt, fig, "tf_sample_correlation", "tf_activity:sample_correlation",
                "图：样本间 TF 活性相关热图", caption, how_to, method,
                {"n_samples": len(samples), "n_tfs": len(tfs)},
                [tid("tf_activity_matrix")],
            )
            fig_paths["sample_correlation"] = rec["png"]

        # 5. TF target count distribution
        if not target_size_table.empty:
            counts = pd.to_numeric(annotation["n_targets_mapped"], errors="coerce").dropna().to_numpy(dtype=float)
            fig, ax = plt.subplots(figsize=(6.0, 4.2))
            ax.hist(counts, bins=min(15, max(3, int(math.ceil(math.sqrt(max(len(counts), 1)))))) if len(counts) else 5,
                    color=theme.categorical(0), edgecolor="white")
            if len(counts):
                med = float(np.median(counts))
                ax.axvline(med, color=theme.up_color(), linestyle="--", linewidth=1.0,
                           label=f"median={med:.1f}")
                ax.legend(frameon=False, fontsize=theme.type_scale("legend"))
            ax.set_xlabel("Mapped target genes per TF")
            ax.set_ylabel("Number of TFs")
            ax.set_title(f"TF target-count distribution (n={len(counts)} TFs; range {int(counts.min()) if len(counts) else 0}-{int(counts.max()) if len(counts) else 0})")
            caption = (
                f"TF 靶基因数分布：映射到表达矩阵后 {len(counts)} 个 TF 的靶基因数范围 "
                f"{int(counts.min()) if len(counts) else 0}–{int(counts.max()) if len(counts) else 0}，"
                f"中位数 {float(np.median(counts)) if len(counts) else float('nan'):.1f}；"
                f"保留阈值至少 {settings.get('min_targets_used', MIN_TARGETS)} 个靶基因；分箱计数见 tf_target_size_distribution.tsv。"
            )
            how_to = "横轴为每个 TF 映射到的靶基因数，纵轴为 TF 个数；虚线为靶基因数中位数；长尾提示少数 TF 主导网络。"
            rec = out.add_figure(
                plt, fig, "tf_target_count_distribution", "tf_activity:target_count_distribution",
                "图：TF 靶基因数分布图", caption, how_to, method,
                {"n_tfs": int(len(counts)), "min_targets_used": int(settings.get("min_targets_used", MIN_TARGETS)),
                 "median_targets": float(np.median(counts)) if len(counts) else None},
                [tid("tf_target_size_distribution"), tid("tf_annotation")],
            )
            fig_paths["target_count"] = rec["png"]

        # 6. edge confidence distribution
        if not network.empty and not confidence_table.empty:
            conf = pd.to_numeric(network["confidence"], errors="coerce").fillna(1.0).to_numpy(dtype=float)
            log_conf = np.log1p(np.clip(conf, 0.0, None))
            fig, ax = plt.subplots(figsize=(6.0, 4.2))
            ax.hist(log_conf, bins=min(20, max(3, int(math.ceil(math.sqrt(max(len(log_conf), 1)))))) if len(log_conf) else 5,
                    color=theme.categorical(1), edgecolor="white")
            ax.set_xlabel("log1p(confidence / curation effort)")
            ax.set_ylabel("Number of TF-target edges")
            ax.set_title(f"TF-target edge confidence distribution (n={len(conf)} edges)")
            caption = (
                f"TF-靶基因边置信度/ curation effort 分布：共 {len(conf)} 条映射边，"
                f"原始置信度范围 {float(conf.min()):.3g}–{float(conf.max()):.3g}，中位数 {float(np.median(conf)):.3g}；"
                f"横轴为 log1p 转换后的置信度（便于展示长尾）；分箱计数见 tf_confidence_distribution.tsv。"
            )
            how_to = "横轴为 log1p(置信度/人工整理力度)，纵轴为边数；分布越靠右表示边证据越充分；无置信度列时全部记为 1。"
            rec = out.add_figure(
                plt, fig, "tf_confidence_distribution", "tf_activity:confidence_distribution",
                "图：TF-靶基因边置信度分布图", caption, how_to, method,
                {"n_edges": int(len(conf)), "confidence_min": float(conf.min()),
                 "confidence_median": float(np.median(conf)), "confidence_max": float(conf.max())},
                [tid("tf_confidence_distribution"), tid("tf_network_mapped")],
            )
            fig_paths["confidence"] = rec["png"]

        # 7. target count vs activity variability
        if not degree_table.empty:
            x = pd.to_numeric(degree_table["n_targets_mapped"], errors="coerce")
            y = pd.to_numeric(degree_table["activity_sd"], errors="coerce")
            rho, rho_p, n_pts = _safe_corr(x, y, "spearman")
            fig, ax = plt.subplots(figsize=(6.0, 4.5))
            ax.scatter(x, y, s=28, color=theme.categorical(0), alpha=0.8, edgecolors="white", linewidths=0.4)
            deg_sorted = degree_table.assign(_sd=y).sort_values("_sd", ascending=False, kind="mergesort").head(6)
            for _, row in deg_sorted.iterrows():
                ax.annotate(_short_tf(str(row["tf"]), 16), (float(row["n_targets_mapped"]), float(row["activity_sd"])),
                            xytext=(4, 2), textcoords="offset points",
                            fontsize=theme.type_scale("annotation"), color=theme.color("muted"))
            ax.set_xlabel("Mapped target genes per TF")
            ax.set_ylabel("TF activity standard deviation across samples")
            ax.set_title(f"TF target count vs activity variability (n={len(degree_table)} TFs; Spearman rho={rho:.2f})")
            caption = (
                f"TF 靶基因数与活性波动关系：共 {len(degree_table)} 个 TF，横轴为映射靶基因数，"
                f"纵轴为跨 {len(samples)} 个样本的 ULM 活性标准差；Spearman rho={rho:.2f}（p={rho_p:.3g}，n={n_pts}）；"
                f"波动最大的 TF 为 {deg_sorted.iloc[0]['tf'] if len(deg_sorted) else 'NA'}"
                f"（SD={float(deg_sorted.iloc[0]['activity_sd']):.3f}，靶基因={int(deg_sorted.iloc[0]['n_targets_mapped'])}）。"
            )
            how_to = "每个点是一个 TF；横轴越靠右靶基因越多，纵轴越高表示样本间活性波动越大；标注为 SD 最高的前列 TF。"
            rec = out.add_figure(
                plt, fig, "tf_degree_variability", "tf_activity:degree_variability",
                "图：TF 靶基因数与活性变异散点图", caption, how_to, method,
                {"n_tfs": int(len(degree_table)), "spearman_rho": rho, "spearman_p": rho_p},
                [tid("tf_degree_variability")],
            )
            fig_paths["degree_variability"] = rec["png"]

        # 8. ULM vs WME consistency
        if not wme_consistency.empty:
            cons = wme_consistency.copy()
            cons["_abs_r"] = pd.to_numeric(cons["pearson_ulm_wme"], errors="coerce").abs().fillna(0.0)
            cons_plot = cons.sort_values(["_abs_r", "tf"], ascending=[False, True], kind="mergesort").head(20)
            cons_plot = cons_plot.iloc[::-1].reset_index(drop=True)
            fig, ax = plt.subplots(figsize=(6.4, max(3.4, 0.30 * len(cons_plot) + 1.6)))
            vals = pd.to_numeric(cons_plot["pearson_ulm_wme"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
            bar_colors = [theme.up_color() if v >= 0 else theme.down_color() for v in vals]
            ax.barh(np.arange(len(cons_plot)), vals, color=bar_colors, height=0.62, alpha=0.88)
            ax.axvline(0.0, color=theme.color("muted"), linewidth=0.7)
            ax.set_yticks(np.arange(len(cons_plot)))
            ax.set_yticklabels([_short_tf(t, 20) for t in cons_plot["tf"]], fontsize=theme.type_scale("annotation"))
            ax.set_xlabel("Pearson correlation (ULM vs WME across samples)")
            ax.set_ylabel("Transcription factor")
            ax.set_title(f"ULM vs WME consistency (top {len(cons_plot)} TFs by |r|; all {len(cons)} TFs)")
            ax.set_xlim(-1.05, 1.05)
            best_cons = cons.sort_values("pearson_ulm_wme", ascending=False, kind="mergesort").iloc[0] if len(cons) else None
            caption = (
                f"ULM 与 WME 一致性检验：对 {len(cons)} 个 TF 计算跨 {len(samples)} 个样本的 ULM 活性分数与"
                f" mor 加权平均表达（WME）分数的 Pearson 相关；图中展示 |r| 最大的前 {len(cons_plot)} 个，"
                f"中位相关 {float(pd.to_numeric(cons['pearson_ulm_wme'], errors='coerce').median()):.3f}；"
                + (f"最高为 {best_cons['tf']}（r={float(best_cons['pearson_ulm_wme']):.3f}）；" if best_cons is not None else "")
                + "详见 tf_wme_consistency.tsv。"
            )
            how_to = "每个横条是一个 TF 的 ULM-WME 跨样本相关系数；正值表示两种打分方向一致，越接近 1 越一致；用于辅助判断 ULM 结果稳健性。"
            rec = out.add_figure(
                plt, fig, "tf_wme_consistency", "tf_activity:wme_consistency",
                "图：ULM 与 WME 一致性检验图", caption, how_to, method,
                {"n_tfs": int(len(cons)), "n_displayed": int(len(cons_plot))},
                [tid("tf_wme_consistency"), tid("tf_wme_scores")],
            )
            fig_paths["wme_consistency"] = rec["png"]

        # pick top TF for network and target heatmap
        top_tf = None
        top_tf_row = None
        if not top_table.empty:
            top_tf_row = top_table.iloc[0]
            top_tf = str(top_tf_row["tf"])
        if top_tf is None and len(tfs):
            top_tf = str(variances.sort_values(ascending=False, kind="mergesort").index[0])
        if top_tf is not None and top_tf in activity.columns:
            net_tf = network[network["source"] == top_tf].copy()
            if not net_tf.empty:
                # 9. top TF regulatory network (networkx fixed seed layout)
                net_tf["_conf"] = pd.to_numeric(net_tf["confidence"], errors="coerce").fillna(1.0)
                net_tf["_absmor"] = net_tf["mor"].astype(float).abs()
                net_plot = net_tf.sort_values(["_conf", "_absmor", "target"], ascending=[False, False, True],
                                              kind="mergesort").head(TOP_NETWORK_TARGETS)
                edges = [(top_tf, str(row["target"]), float(row["mor"]), float(row["_conf"]))
                         for _, row in net_plot.iterrows()]
                nodes = [top_tf] + sorted({edge[1] for edge in edges})
                pos: dict[str, tuple[float, float]] = {}
                try:
                    import networkx as nx

                    graph = nx.Graph()
                    graph.add_node(top_tf)
                    for _, target, _, _ in edges:
                        graph.add_edge(top_tf, target)
                    layout = nx.spring_layout(graph, seed=int(seed), k=1.6 / math.sqrt(max(len(nodes), 1)),
                                              iterations=60)
                    pos = {n: (float(layout[n][0]), float(layout[n][1])) for n in nodes}
                except Exception:  # noqa: BLE001 - deterministic circular fallback
                    pos = {top_tf: (0.0, 0.0)}
                    n_targets = len(nodes) - 1
                    for i, gene in enumerate(nodes[1:]):
                        angle = 2.0 * math.pi * i / max(n_targets, 1)
                        pos[gene] = (math.cos(angle), math.sin(angle))
                fig, ax = plt.subplots(figsize=(6.8, 5.8))
                for _, target, mor, conf in sorted(edges, key=lambda e: (e[0], e[1])):
                    color = theme.up_color() if mor >= 0 else theme.down_color()
                    width = 0.6 + min(1.8, 0.4 * math.log1p(max(conf, 0.0)))
                    ax.plot([pos[top_tf][0], pos[target][0]], [pos[top_tf][1], pos[target][1]],
                            color=color, linewidth=width, alpha=0.65, zorder=1)
                for node in nodes:
                    if node == top_tf:
                        ax.scatter([pos[node][0]], [pos[node][1]], s=260, color=theme.categorical(0),
                                   edgecolors="white", linewidths=0.8, zorder=3)
                    else:
                        ax.scatter([pos[node][0]], [pos[node][1]], s=34, color=theme.neutral_color(),
                                   edgecolors="white", linewidths=0.5, zorder=3)
                    if node == top_tf:
                        ax.annotate(node, pos[node], xytext=(0, 10), textcoords="offset points",
                                    ha="center", va="bottom", fontsize=theme.type_scale("annotation"),
                                    fontweight="bold", color=theme.color("ink"))
                    else:
                        ax.annotate(node, pos[node], xytext=(4, 3), textcoords="offset points",
                                    fontsize=theme.type_scale("note"), color=theme.color("ink"))
                ax.set_xticks([])
                ax.set_yticks([])
                for spine in ax.spines.values():
                    spine.set_visible(False)
                ax.set_title(f"Top TF regulatory network: {top_tf} and {len(net_plot)} target genes")
                handles = [
                    Patch(facecolor=theme.up_color(), label="Activation (mor > 0)"),
                    Patch(facecolor=theme.down_color(), label="Repression (mor < 0)"),
                ]
                ax.legend(handles=handles, frameon=False, fontsize=theme.type_scale("legend"), loc="best")
                caption = (
                    f"Top TF 调控网络图：取排名最高的 TF {top_tf}（排名来源对比 {top_tf_row['contrast_id'] if top_tf_row is not None else 'NA'}），"
                    f"展示其映射靶基因中按置信度与 |mor| 排序的前 {len(net_plot)} 个（该 TF 共 {len(net_tf)} 条映射边，"
                    f"全网络 {len(network)} 条边）；边颜色为调控方向（橙=激活，蓝=抑制），线宽随置信度增加；"
                    f"布局为 networkx spring_layout 固定 seed={seed}（失败时退化为环形固定布局）；边列表见 tf_network_mapped.tsv。"
                )
                how_to = (
                    "中心大节点是 TF，周围小节点是靶基因，边表示 CollecTRI 先验调控关系；"
                    "橙色边表示激活、蓝色边表示抑制；边越粗置信度越高；布局无坐标含义，仅用于展示邻接关系。"
                )
                rec = out.add_figure(
                    plt, fig, f"tf_regulatory_network_{_safe_token(top_tf, 40)}",
                    "tf_activity:regulatory_network",
                    f"图：Top TF 调控网络图（{top_tf}）", caption, how_to, method,
                    {"tf": top_tf, "n_targets": int(len(net_tf)), "n_targets_displayed": int(len(net_plot)),
                     "n_edges_total": int(len(network)), "seed": seed},
                    [tid("tf_network_mapped")],
                )
                fig_paths["regulatory_network"] = rec["png"]

    # per-contrast figures
    for contrast in contrasts:
        cid = contrast["id"]
        ref = contrast["reference"]
        tgt = contrast["target"]
        pair = f"{tgt} vs {ref}"
        sub = differential[differential["contrast_id"] == cid].copy() if not differential.empty else differential.copy()
        if sub.empty:
            continue
        n_tfs = int(len(sub))
        n_sig = int(sub["significant_t"].sum())
        n_up = int(((sub["significant_t"]) & (pd.to_numeric(sub["mean_difference"], errors="coerce") > 0)).sum())
        n_down = int(((sub["significant_t"]) & (pd.to_numeric(sub["mean_difference"], errors="coerce") < 0)).sum())
        ref_samples = [s for s in samples if str(groups.get(s, "all")) == str(ref)]
        tgt_samples = [s for s in samples if str(groups.get(s, "all")) == str(tgt)]
        ref_color = colors.get(str(ref), theme.categorical(0))
        tgt_color = colors.get(str(tgt), theme.categorical(1))

        # volcano
        x = pd.to_numeric(sub["mean_difference"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
        q = pd.to_numeric(sub["t_padj"], errors="coerce").fillna(1.0).clip(lower=1e-300).to_numpy(dtype=float)
        y = -np.log10(q)
        sig = sub["significant_t"].astype(bool).to_numpy()
        point_colors = [theme.up_color() if (s and v > 0) else (theme.down_color() if (s and v < 0) else theme.neutral_color())
                        for v, s in zip(x, sig)]
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        ax.scatter(x, y, s=[30 if s else 18 for s in sig], c=point_colors, alpha=0.85,
                   edgecolors="white", linewidths=0.4)
        ax.axvline(0.0, color=theme.color("muted"), linewidth=0.8)
        ax.axhline(-math.log10(max(alpha, 1e-300)), color=theme.color("muted"), linewidth=0.9, linestyle="--")
        sub_sorted = sub.assign(_q=pd.to_numeric(sub["t_padj"], errors="coerce").fillna(1.0))
        sub_sorted = sub_sorted.sort_values(["_q", "tf"], ascending=[True, True], kind="mergesort")
        for _, row in sub_sorted.head(5).iterrows():
            xi = float(row["mean_difference"]) if math.isfinite(float(row["mean_difference"])) else 0.0
            qi = float(row["t_padj"]) if math.isfinite(float(row["t_padj"])) else 1.0
            ax.annotate(_short_tf(str(row["tf"]), 18), (xi, -math.log10(max(qi, 1e-300))),
                        xytext=(4, 3), textcoords="offset points", fontsize=theme.type_scale("annotation"))
        ax.set_xlabel("TF activity difference (target - reference)")
        ax.set_ylabel("-log10(BH-adjusted p)")
        ax.set_title(f"TF activity volcano - {cid}: {pair} (n={n_tfs} TFs; q<{alpha:g}: {n_sig})")
        handles = [
            Patch(facecolor=theme.up_color(), label="Up (q<alpha)"),
            Patch(facecolor=theme.down_color(), label="Down (q<alpha)"),
            Patch(facecolor=theme.neutral_color(), label="Not significant"),
        ]
        ax.legend(handles=handles, frameon=False, fontsize=theme.type_scale("legend"), loc="upper right")
        top_row = sub_sorted.iloc[0]
        top_ann = annotation.set_index("tf") if not annotation.empty else pd.DataFrame()
        top_n_targets = int(top_ann.at[str(top_row["tf"]), "n_targets_mapped"]) if (not top_ann.empty and str(top_row["tf"]) in top_ann.index) else 0
        caption = (
            f"TF 活性火山图（对比 {pair}，变量 {contrast['variable']}）：共 {n_tfs} 个 TF，"
            f"Welch t 检验 BH q<{alpha:g} 的显著 TF {n_sig} 个（上调 {n_up}、下调 {n_down}）；"
            f"最显著 TF 为 {top_row['tf']}，活性差={float(top_row['mean_difference']):.3f}，q={float(top_row['t_padj']):.3g}，"
            f"Cohen's d={float(top_row['cohens_d']):.2f}，映射靶基因 {top_n_targets} 个；虚线为 -log10(alpha) 与 0。"
        )
        how_to = (
            "横轴为目标组减参考组的平均 ULM 活性差，纵轴为 -log10(BH 校正 p)；橙点为显著上调 TF、蓝点为显著下调 TF、灰点为不显著；"
            "点旁标注 q 值最小的前 5 个 TF。"
        )
        rec = out.add_figure(
            plt, fig, f"volcano/{_safe_token(cid)}_{_safe_token(ref)}_{_safe_token(tgt)}",
            f"tf_activity:volcano:{cid}", f"图：TF 活性火山图（{pair}）", caption, how_to, method,
            {"contrast": cid, "reference": ref, "target": tgt, "n_tfs": n_tfs,
             "n_significant_t": n_sig, "n_up": n_up, "n_down": n_down, "alpha": alpha},
            [tid("tf_differential")],
        )
        fig_paths[f"volcano:{cid}"] = rec["png"]

        # group mean bar
        bar_data = sub.copy()
        bar_data["_abs"] = pd.to_numeric(bar_data["mean_difference"], errors="coerce").abs().fillna(0.0)
        bar_data = bar_data.sort_values(["_abs", "tf"], ascending=[False, True], kind="mergesort").head(20)
        bar_data = bar_data.iloc[::-1].reset_index(drop=True)
        if len(bar_data):
            y_pos = np.arange(len(bar_data))
            fig, ax = plt.subplots(figsize=(7.8, max(3.6, 0.36 * len(bar_data) + 1.7)))
            ax.barh(y_pos + 0.18, pd.to_numeric(bar_data["mean_target"], errors="coerce").fillna(0.0),
                    height=0.34, color=tgt_color, label=f"{tgt} (n={len(tgt_samples)})")
            ax.barh(y_pos - 0.18, pd.to_numeric(bar_data["mean_reference"], errors="coerce").fillna(0.0),
                    height=0.34, color=ref_color, label=f"{ref} (n={len(ref_samples)})")
            ax.set_yticks(y_pos)
            ax.set_yticklabels([_short_tf(str(t), 24) for t in bar_data["tf"]], fontsize=theme.type_scale("annotation"))
            ax.axvline(0.0, color=theme.color("muted"), linewidth=0.7)
            ax.set_xlabel("Mean TF activity (ULM score)")
            ax.set_ylabel("Transcription factor")
            ax.set_title(f"Group mean TF activity - {cid}: {pair} (top {len(bar_data)} TFs by |difference|)")
            ax.legend(frameon=False, fontsize=theme.type_scale("legend"), loc="lower right")
            top_bar = bar_data.iloc[-1]
            caption = (
                f"分组均值条形图（对比 {pair}）：按 |活性差| 取前 {len(bar_data)} 个 TF（共 {n_tfs} 个），"
                f"每组样本数 {ref}=n{len(ref_samples)}、{tgt}=n{len(tgt_samples)}；差异最大的 TF 为 {top_bar['tf']}"
                f"（{ref} 均值={float(top_bar['mean_reference']):.3f}，{tgt} 均值={float(top_bar['mean_target']):.3f}，"
                f"差={float(top_bar['mean_difference']):.3f}，q={float(top_bar['t_padj']):.3g}）。"
            )
            how_to = "每个 TF 对应两条横柱，分别代表参考组与目标组的平均 ULM 活性分数；颜色与其它图的分组颜色一致。"
            rec = out.add_figure(
                plt, fig, f"group_mean_bar/{_safe_token(cid)}", f"tf_activity:group_mean_bar:{cid}",
                f"图：分组 TF 活性均值条形图（{pair}）", caption, how_to, method,
                {"contrast": cid, "n_tfs_total": n_tfs, "top_n": len(bar_data),
                 "n_reference": len(ref_samples), "n_target": len(tgt_samples)},
                [tid("tf_group_means")],
            )
            fig_paths[f"group_mean:{cid}"] = rec["png"]

        # top TF boxplots (one figure per TF)
        top_rows = top_table[top_table["contrast_id"] == cid] if not top_table.empty else pd.DataFrame()
        contrast_index = contrasts.index(contrast)
        for _, row in top_rows.head(TOP_BOX).iterrows():
            tf = str(row["tf"])
            rank = int(row.get("rank", 0))
            vals_ref = activity.loc[ref_samples, tf].to_numpy(dtype=float) if ref_samples else np.array([])
            vals_tgt = activity.loc[tgt_samples, tf].to_numpy(dtype=float) if tgt_samples else np.array([])
            fig, ax = plt.subplots(figsize=(4.9, 3.9))
            bp = ax.boxplot([vals_ref, vals_tgt], patch_artist=True, widths=0.5, showfliers=False, positions=[1, 2])
            for i, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(ref_color if i == 0 else tgt_color)
                patch.set_alpha(0.42)
            rng = np.random.default_rng(seed + 101 * contrast_index + 17 * rank)
            for i, (vals, col) in enumerate(((vals_ref, ref_color), (vals_tgt, tgt_color))):
                if len(vals):
                    xpos = i + 1 + rng.uniform(-0.08, 0.08, size=len(vals))
                    ax.scatter(xpos, vals, s=20, color=col, alpha=0.85, edgecolors="white", linewidths=0.4, zorder=3)
            ax.set_xticks([1, 2])
            ax.set_xticklabels([f"{ref}\n(n={len(vals_ref)})", f"{tgt}\n(n={len(vals_tgt)})"])
            ax.set_ylabel("TF activity (ULM score)")
            q_val = float(row["t_padj"]) if math.isfinite(float(row["t_padj"])) else float("nan")
            d_val = float(row["cohens_d"]) if math.isfinite(float(row["cohens_d"])) else float("nan")
            ax.set_title(f"{_short_tf(tf, 22)}\n{pair}; q={q_val:.2g}, d={d_val:.2f}")
            caption = (
                f"TF 活性箱线图（对比 {pair}，排名第 {rank}）：TF {tf}；"
                f"{ref} 均值={float(row['mean_reference']):.3f}（n={len(vals_ref)}），"
                f"{tgt} 均值={float(row['mean_target']):.3f}（n={len(vals_tgt)}），"
                f"活性差={float(row['mean_difference']):.3f}，Welch t p={float(row['t_pvalue']):.3g}，"
                f"BH q={q_val:.3g}，Wilcoxon p={float(row['wilcoxon_pvalue']):.3g}，Cohen's d={d_val:.2f}。"
            )
            how_to = "每个点是一个样本（横向抖动），箱体为四分位距、中线为中位数；左右分别为参考组与目标组，标题给出 q 值与 Cohen's d。"
            rec = out.add_figure(
                plt, fig, f"boxplots/{_safe_token(cid)}_{rank:02d}_{_safe_token(tf, 50)}",
                f"tf_activity:box:{cid}:{rank:02d}:{_safe_token(tf, 60)}",
                f"图：TF 活性箱线图（{pair}）{tf}", caption, how_to, method,
                {"contrast": cid, "tf": tf, "rank": rank,
                 "mean_reference": float(row["mean_reference"]), "mean_target": float(row["mean_target"]),
                 "mean_difference": float(row["mean_difference"]), "t_padj": q_val,
                 "cohens_d": d_val, "n_reference": len(vals_ref), "n_target": len(vals_tgt)},
                [tid("tf_differential")],
            )
            fig_paths[f"box:{cid}:{rank:02d}"] = rec["png"]

    # TF-pathway correlation heatmap
    if pathway_activity is not None and not pathway_activity.empty and tfs:
        tf_top = list(activity.var(axis=0, ddof=1).fillna(0.0).sort_values(ascending=False, kind="mergesort").index[:TOP_TF_PATHWAY])
        path_top = list(pathway_activity.var(axis=0, ddof=1).fillna(0.0).sort_values(ascending=False, kind="mergesort").index[:TOP_TF_PATHWAY])
        rows = []
        for tf in tf_top:
            for path in path_top:
                r, p, n = _safe_corr(activity[tf], pathway_activity[path], "pearson")
                rows.append({"tf": tf, "pathway": path, "pearson_r": r, "pvalue": p, "n_samples": n})
        corr_long = pd.DataFrame(rows)
        if not corr_long.empty:
            corr_wide = corr_long.pivot(index="tf", columns="pathway", values="pearson_r").fillna(0.0)
            # table already written by caller; only draw here using table ids if present
            fig, ax = plt.subplots(figsize=(max(6.2, min(13.0, 0.34 * len(path_top) + 3.0)),
                                              max(4.6, min(11.5, 0.34 * len(tf_top) + 2.4))))
            im = ax.imshow(corr_wide.to_numpy(dtype=float), aspect="auto", cmap=theme.diverging_cmap(),
                           vmin=-1.0, vmax=1.0, interpolation="nearest")
            ax.set_xticks(np.arange(len(corr_wide.columns)))
            ax.set_xticklabels([_short_label(str(c), 30) for c in corr_wide.columns], rotation=90,
                               fontsize=theme.type_scale("note"))
            ax.set_yticks(np.arange(len(corr_wide.index)))
            ax.set_yticklabels([_short_tf(str(t), 20) for t in corr_wide.index], fontsize=theme.type_scale("note"))
            ax.set_xlabel("Pathway")
            ax.set_ylabel("Transcription factor")
            ax.set_title(f"TF activity vs pathway activity correlation (top {len(tf_top)} TFs x top {len(path_top)} pathways, Pearson r)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Pearson r")
            fig.subplots_adjust(left=0.26, right=0.92, top=0.90, bottom=0.30)
            arr = corr_wide.to_numpy(dtype=float)
            best_idx = np.unravel_index(int(np.argmax(np.abs(arr))), arr.shape)
            best_tf = corr_wide.index[best_idx[0]]
            best_path = corr_wide.columns[best_idx[1]]
            best_r = float(arr[best_idx])
            caption = (
                f"TF 活性与通路活性相关热图：取样本间方差最大的前 {len(tf_top)} 个 TF 与 {len(path_top)} 条通路，"
                f"计算跨 {len(samples)} 个样本的 Pearson 相关（共 {len(corr_long)} 个 TF-通路对）；"
                f"|r| 最大的一对为 {best_tf} 与 {best_path}（r={best_r:.2f}）；数值见 tf_pathway_correlation.tsv。"
            )
            how_to = "行是 TF、列是通路，颜色为两者活性分数的跨样本 Pearson 相关（红=正相关、蓝=负相关）；聚类前按方差选取 top 集合。"
            rec = out.add_figure(
                plt, fig, "tf_pathway_correlation_heatmap", "tf_activity:pathway_correlation",
                "图：TF 活性与通路活性相关热图", caption, how_to, method,
                {"n_tfs_displayed": len(tf_top), "n_pathways_displayed": len(path_top),
                 "best_tf": str(best_tf), "best_pathway": str(best_path), "best_r": best_r},
                [tid("tf_pathway_correlation")],
            )
            fig_paths["pathway_correlation"] = rec["png"]

    # cross-contrast comparison heatmap when >1 contrast
    if len(contrasts) > 1 and not differential.empty:
        pivot = differential.pivot_table(index="tf", columns="contrast_id", values="mean_difference", aggfunc="first")
        if not pivot.empty:
            top_cross = pivot.abs().max(axis=1).sort_values(ascending=False, kind="mergesort").index[:30]
            cross = pivot.loc[top_cross]
            order = _cluster_order(cross.fillna(0.0).to_numpy(dtype=float))
            cross = cross.iloc[order]
            vmax = float(np.nanmax(np.abs(cross.to_numpy(dtype=float)))) if cross.size else 1.0
            vmax = vmax if vmax > 0 else 1.0
            fig, ax = plt.subplots(figsize=(max(5.6, 1.6 * len(contrasts) + 3.2),
                                              max(4.5, 0.28 * len(cross) + 2.2)))
            im = ax.imshow(cross.to_numpy(dtype=float), aspect="auto", cmap=theme.diverging_cmap(),
                           vmin=-vmax, vmax=vmax, interpolation="nearest")
            ax.set_xticks(np.arange(len(cross.columns)))
            ax.set_xticklabels([str(c) for c in cross.columns], rotation=30, ha="right",
                               fontsize=theme.type_scale("annotation"))
            ax.set_yticks(np.arange(len(cross.index)))
            ax.set_yticklabels([_short_tf(str(t), 20) for t in cross.index], fontsize=theme.type_scale("annotation"))
            ax.set_xlabel("Contrast")
            ax.set_ylabel("Transcription factor")
            ax.set_title(f"Cross-contrast TF activity differences (top {len(cross)} TFs)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="TF activity difference (target - reference)")
            fig.subplots_adjust(left=0.26, right=0.92, top=0.88, bottom=0.20)
            caption = (
                f"跨对比 TF 活性比较热图：共 {len(contrasts)} 个对比，展示 |活性差| 最大值前 {len(cross)} 个 TF"
                f"（全部 {pivot.shape[0]} 个）；颜色为目标组减参考组的平均 ULM 活性差；宽表见 tf_cross_contrast.tsv。"
            )
            how_to = "行是 TF，列是对比 ID，颜色红表示目标组活性更高、蓝表示更低；不同列方向不一致提示对比间效应不一致。"
            rec = out.add_figure(
                plt, fig, "tf_cross_contrast", "tf_activity:cross_contrast",
                "图：跨对比 TF 活性差异热图", caption, how_to, method,
                {"n_contrasts": len(contrasts), "n_tfs_displayed": len(cross),
                 "n_tfs_total": int(pivot.shape[0])},
                [tid("tf_cross_contrast"), tid("tf_differential")],
            )
            fig_paths["cross_contrast"] = rec["png"]
    return fig_paths


# --------------------------------------------------------------------------- entry point
def _write_manifest(package: Path, manifest: dict) -> None:
    base_dir = Path(package) / BASE_REL
    base_dir.mkdir(parents=True, exist_ok=True)
    (base_dir / "manifest.json").write_text(
        json.dumps(_jsonable(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def run_tf_activity(package: Path, ctx: dict) -> dict:
    """Run the TF-activity family and write figures/tables under 9.Advanced/tf_activity."""
    package = Path(package)
    base_dir = package / BASE_REL
    base_dir.mkdir(parents=True, exist_ok=True)
    out = _Output(package)
    seed = int(ctx.get("seed", 123) or 123)
    alpha = float(ctx.get("alpha", 0.05) or 0.05)
    organism = str(ctx.get("organism") or "human")
    method = (
        "TF activity by decoupleR-style univariate linear model (ULM): each TF's mor vector is "
        "zero-padded across all expressed genes and correlated with each sample's expression vector; "
        "score = r * sqrt(df / ((1-r)*(1+r))) with df = n_genes - 2 and two-sided t-test p-values "
        "(equivalent to decoupleR::run_ulm); group comparison by two-sided Welch t-test and "
        "Wilcoxon rank-sum with Benjamini-Hochberg FDR; Cohen's d (pooled SD); WME consistency check."
    )
    raw_network, network_source, network_error = _load_network_frame(ctx, organism)
    network_norm, norm_error = (None, network_error) if raw_network is None else _normalize_network(raw_network)
    if network_norm is None or network_norm.empty:
        message = norm_error or network_error or "TF-target network is unavailable or empty"
        summary = {
            "headline": "转录因子活性：未找到可用的 CollecTRI TF-靶基因网络，已跳过",
            "detail": (f"未能载入 TF 调控网络（{message}）；已按契约优雅跳过而不阻断交付。"
                       "请运行 scripts/fetch_advanced_data.py 将 CollecTRI 缓存到 .cache/advanced_data/，"
                       "或在 ctx['tf_network'] 注入网络（DataFrame 或 TSV 路径）。"),
            "value": 0.0, "figure": "", "note": "TF 活性模块已优雅跳过（网络缺失）。",
            "status": "skipped", "network_source": network_source or "missing",
            "n_figures": 0, "n_tables": 0, "method": method,
            "borrow": "Python/scipy ULM formula aligned with decoupleR::run_ulm; R reference scripts/references/tf_activity_ref.R",
        }
        manifest = {
            "schema": "omicsflow.tf_activity/1", "family": FAMILY,
            "n_figures": 0, "n_tables": 0, "figures": [], "tables": [],
            "summary": summary, "params": _jsonable({"seed": seed, "alpha": alpha, "organism": organism}),
            "network_source": network_source or "missing", "network_error": message,
        }
        _write_manifest(package, manifest)
        return {"family": FAMILY, "figures": [], "tables": [], "summary": _jsonable(summary)}

    expr, matrix_label = _expression_input(ctx)
    if expr.empty:
        summary = {
            "headline": "转录因子活性：表达矩阵为空，已跳过",
            "detail": "ctx 中没有可用的表达矩阵（vst/normalised/counts），无法计算 TF 活性。",
            "value": 0.0, "figure": "", "note": "TF 活性模块已优雅跳过（表达矩阵缺失）。",
            "status": "skipped", "network_source": network_source, "n_figures": 0, "n_tables": 0, "method": method,
        }
        _write_manifest(package, {"schema": "omicsflow.tf_activity/1", "family": FAMILY, "n_figures": 0,
                                  "n_tables": 0, "figures": [], "tables": [], "summary": summary,
                                  "params": _jsonable({"seed": seed, "alpha": alpha, "organism": organism})})
        return {"family": FAMILY, "figures": [], "tables": [], "summary": _jsonable(summary)}

    symbol_expr = _symbol_expression(expr, ctx.get("gene_names"))
    samples = list(symbol_expr.columns.astype(str))
    groups = _groups_series(ctx, samples)
    network, min_targets_used = _filter_network(network_norm, symbol_expr)
    activity, activity_pvalue = _ulm_scores(network, symbol_expr)
    tfs = list(activity.columns)
    if activity.empty or not tfs:
        message = ("TF-target network has no targets overlapping the expression matrix after minsize filtering"
                   if network.empty else "ULM scoring produced no TFs")
        summary = {
            "headline": "转录因子活性：网络与表达矩阵无足够重叠，已跳过",
            "detail": f"{message}（表达符号基因 {len(symbol_expr)} 个，网络边 {len(network_norm)} 条）；未生成 TF 活性结果。",
            "value": 0.0, "figure": "", "note": "TF 活性模块已优雅跳过（网络靶基因不匹配）。",
            "status": "skipped", "network_source": network_source, "n_figures": 0, "n_tables": 0, "method": method,
        }
        _write_manifest(package, {"schema": "omicsflow.tf_activity/1", "family": FAMILY, "n_figures": 0,
                                  "n_tables": 0, "figures": [], "tables": [], "summary": summary,
                                  "params": _jsonable({"seed": seed, "alpha": alpha, "organism": organism}),
                                  "network_source": network_source})
        return {"family": FAMILY, "figures": [], "tables": [], "summary": _jsonable(summary)}

    contrasts = _get_contrasts(ctx, groups)
    levels = sorted(set(groups.astype(str).tolist()))

    # annotation table
    ann_rows = []
    for tf in tfs:
        sub = network[network["source"] == tf]
        n_targets = int(len(sub))
        n_act = int((sub["mor"] > 0).sum())
        n_rep = int((sub["mor"] < 0).sum())
        conf = pd.to_numeric(sub["confidence"], errors="coerce").fillna(1.0)
        ann_rows.append({
            "tf": tf, "n_targets_mapped": n_targets, "n_activation": n_act, "n_repression": n_rep,
            "sum_mor": float(sub["mor"].sum()), "confidence_mean": float(conf.mean()) if n_targets else float("nan"),
            "confidence_median": float(conf.median()) if n_targets else float("nan"),
            "confidence_max": float(conf.max()) if n_targets else float("nan"),
            "mapped_targets": ";".join(sub["target"].astype(str).tolist()),
        })
    annotation = pd.DataFrame(ann_rows)
    out.add_table(annotation, "tf_annotation", "tf_annotation", "TF 注释与网络统计表",
                  f"{len(tfs)} 个参与 ULM 评分的 TF：映射靶基因数、激活/抑制靶基因数、mor 总和与置信度统计（保留阈值≥{min_targets_used} 靶基因）。")

    network_table = network.rename(columns={"source": "tf", "target": "gene_symbol"})[
        ["tf", "gene_symbol", "mor", "mode", "confidence"]
    ]
    out.add_table(network_table, "tf_network_mapped", "tf_network_mapped", "TF-靶基因映射网络表",
                  f"过滤到表达矩阵靶基因后的 TF-靶基因先验网络（{len(network_table)} 条边，{len(tfs)} 个 TF）；"
                  f"mor>0 为激活、mor<0 为抑制；confidence 为原始置信度/curation effort（缺失记 1）。")

    target_size_table = _histogram_table(annotation["n_targets_mapped"].to_numpy(dtype=float), n_bins=12)
    out.add_table(target_size_table, "tf_target_size_distribution", "tf_target_size_distribution",
                  "TF 靶基因数分布表",
                  f"每个 TF 映射靶基因数的直方图分箱（{len(target_size_table)} 个 bin）；"
                  f"TF 数 {len(tfs)}，范围 {int(annotation['n_targets_mapped'].min())}–{int(annotation['n_targets_mapped'].max())}，"
                  f"中位数 {float(annotation['n_targets_mapped'].median()):.1f}。")
    conf_series = pd.to_numeric(network["confidence"], errors="coerce").fillna(1.0).to_numpy(dtype=float)
    confidence_table = _histogram_table(np.log1p(np.clip(conf_series, 0.0, None)), n_bins=20)
    confidence_table["bin_left"] = np.expm1(confidence_table["bin_left"])
    confidence_table["bin_right"] = np.expm1(confidence_table["bin_right"])
    out.add_table(confidence_table, "tf_confidence_distribution", "tf_confidence_distribution",
                  "TF-靶基因置信度分布表",
                  f"映射网络的 {len(conf_series)} 条边按原始置信度分箱（{len(confidence_table)} 个 bin，已从 log1p 逆变换回原尺度）；"
                  f"置信度范围 {float(conf_series.min()):.3g}–{float(conf_series.max()):.3g}。")

    # activity matrix and long table
    act_table = activity.copy()
    act_table.index.name = "sample"
    act_table = act_table.reset_index()
    out.add_table(act_table, "tf_activity_matrix", "tf_activity_matrix", "TF 活性矩阵表",
                  f"样本×TF ULM 活性矩阵（{len(samples)} 个样本 × {len(tfs)} 个 TF）；表达矩阵={matrix_label}；"
                  f"网络来源={network_source}。")
    long = activity.reset_index().rename(columns={activity.index.name or "index": "sample"})
    long = long.melt(id_vars="sample", var_name="tf", value_name="activity")
    p_long = activity_pvalue.reset_index().rename(columns={activity_pvalue.index.name or "index": "sample"})
    p_long = p_long.melt(id_vars="sample", var_name="tf", value_name="ulm_pvalue")
    long = long.merge(p_long, on=["sample", "tf"], how="left")
    long["group"] = long["sample"].map(lambda s: str(groups.get(s, "all")))
    long = long[["sample", "group", "tf", "activity", "ulm_pvalue"]]
    out.add_table(long, "tf_activity_long", "tf_activity_long", "TF 活性长表",
                  f"逐样本×TF 的 ULM 活性长表（{len(long)} 行），含样本分组与 ULM 单样本 t 检验 p 值。")

    pca_df, pc1_pct, pc2_pct = _pca_coordinates(activity, seed)
    pca_table = pca_df.copy()
    pca_table["group"] = pca_table["sample"].map(lambda s: str(groups.get(s, "all")))
    pca_table = pca_table[["sample", "group", "PC1", "PC2"]]
    pca_table["pc1_variance_pct"] = pc1_pct
    pca_table["pc2_variance_pct"] = pc2_pct
    out.add_table(pca_table, "tf_pca_scores", "tf_pca_scores", "TF 活性 PCA 坐标表",
                  f"{len(tfs)} 个 TF 活性标准化后的样本 PCA 坐标（n={len(samples)}）；PC1 方差 {pc1_pct:.1f}%，PC2 方差 {pc2_pct:.1f}%。")

    variances = activity.var(axis=0, ddof=1).fillna(0.0)
    degree_table = pd.DataFrame({
        "tf": tfs,
        "n_targets_mapped": [int(annotation.set_index("tf").at[t, "n_targets_mapped"]) for t in tfs],
        "n_activation": [int(annotation.set_index("tf").at[t, "n_activation"]) for t in tfs],
        "n_repression": [int(annotation.set_index("tf").at[t, "n_repression"]) for t in tfs],
        "activity_mean": [float(activity[t].mean()) for t in tfs],
        "activity_sd": [float(variances.get(t, 0.0) ** 0.5) for t in tfs],
        "confidence_mean": [float(annotation.set_index("tf").at[t, "confidence_mean"]) for t in tfs],
    })
    out.add_table(degree_table, "tf_degree_variability", "tf_degree_variability", "TF 网络度与活性变异表",
                  f"{len(tfs)} 个 TF 的映射靶基因数、激活/抑制边数、平均活性、跨 {len(samples)} 样本标准差与平均置信度；"
                  f"活性 SD 最大为 {degree_table.sort_values('activity_sd', ascending=False, kind='mergesort').iloc[0]['tf'] if len(degree_table) else 'NA'}。")

    # WME consistency
    wme = _wme_scores(network, symbol_expr, tfs)
    wme_table = wme.copy()
    wme_table.index.name = "sample"
    wme_table = wme_table.reset_index()
    out.add_table(wme_table, "tf_wme_scores", "tf_wme_scores", "WME 活性分数表",
                  f"样本×TF 的 mor 加权平均表达（WME）分数矩阵（{len(samples)}×{len(tfs)}），用于与 ULM 活性做一致性检验。")
    wme_rows = []
    for tf in tfs:
        r, p, n = _safe_corr(activity[tf], wme[tf], "pearson")
        rho, rho_p, _ = _safe_corr(activity[tf], wme[tf], "spearman")
        wme_rows.append({"tf": tf, "n_targets": int(annotation.set_index("tf").at[tf, "n_targets_mapped"]),
                         "pearson_ulm_wme": r, "pearson_pvalue": p,
                         "spearman_ulm_wme": rho, "spearman_pvalue": rho_p, "n_samples": n})
    wme_consistency = pd.DataFrame(wme_rows).sort_values(["pearson_ulm_wme", "tf"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    out.add_table(wme_consistency, "tf_wme_consistency", "tf_wme_consistency", "ULM-WME 一致性检验表",
                  f"每个 TF 跨 {len(samples)} 个样本的 ULM 活性与 WME 分数 Pearson/Spearman 相关（共 {len(wme_consistency)} 行）；"
                  f"中位 Pearson r={float(wme_consistency['pearson_ulm_wme'].median()):.3f}。")

    # differential tables
    differential, group_means, up_table, down_table = _tf_differential(activity, groups, contrasts, alpha)
    if differential.empty:
        differential = pd.DataFrame(columns=[
            "contrast_id", "variable", "reference", "target", "tf", "n_reference", "n_target",
            "mean_reference", "mean_target", "mean_difference", "t_statistic", "t_pvalue", "t_padj",
            "wilcoxon_pvalue", "wilcoxon_padj", "cohens_d", "direction",
            "significant_t", "significant_wilcox", "significant",
        ])
        group_means = pd.DataFrame(columns=[
            "contrast_id", "variable", "reference", "target", "tf", "n_reference", "n_target",
            "mean_reference", "mean_target", "sd_reference", "sd_target", "mean_difference",
        ])
        up_table = differential.copy()
        down_table = differential.copy()
    out.add_table(group_means, "tf_group_means", "tf_group_means", "分组 TF 活性均值表",
                  f"各对比×TF 的参考组/目标组均值、标准差与均值差（共 {len(group_means)} 行，对比数 {len(contrasts)}）。")
    out.add_table(differential, "tf_differential", "tf_differential", "TF 的组间差异统计表",
                  f"每个对比×TF 一行（共 {len(differential)} 行）：均值差、Welch t 统计量与 p、Wilcoxon p、"
                  f"BH q（t_padj/wilcoxon_padj）、Cohen's d 与显著性标记（alpha={alpha:g}）。")
    out.add_table(up_table, "tf_upregulated", "tf_upregulated", "上调 TF 列表",
                  f"BH q<{alpha:g} 且目标组活性更高的 TF 上调列表（共 {len(up_table)} 行）。")
    out.add_table(down_table, "tf_downregulated", "tf_downregulated", "下调 TF 列表",
                  f"BH q<{alpha:g} 且目标组活性更低的 TF 下调列表（共 {len(down_table)} 行）。")
    top_table = _tf_top_table(differential, per_contrast=20)
    if top_table.empty:
        top_table = differential.copy()
        if not top_table.empty:
            top_table.insert(0, "rank", 0)
    out.add_table(top_table, "tf_top", "tf_top", "Top TF 表",
                  f"每个对比按 BH q 与 |活性差| 排序的前 20 个 TF（共 {len(top_table)} 行，对比数 {len(contrasts)}）。")

    # pathway activity integration if gene_sets are present
    pathway_activity = None
    pathway_corr_table = None
    pathway_note = ""
    if ctx.get("gene_sets"):
        try:
            pa = compute_pathway_activity(ctx)
            pa_act = pa.get("activity") if isinstance(pa, dict) else None
            if isinstance(pa_act, pd.DataFrame) and not pa_act.empty:
                pathway_activity = pa_act
                tf_top = list(variances.sort_values(ascending=False, kind="mergesort").index[:TOP_TF_PATHWAY])
                path_top = list(pathway_activity.var(axis=0, ddof=1).fillna(0.0).sort_values(ascending=False, kind="mergesort").index[:TOP_TF_PATHWAY])
                corr_rows = []
                for tf in tf_top:
                    for path in path_top:
                        r, p, n = _safe_corr(activity[tf], pathway_activity[path], "pearson")
                        corr_rows.append({"tf": tf, "pathway": path, "pearson_r": r, "pvalue": p, "n_samples": n})
                pathway_corr_table = pd.DataFrame(corr_rows)
                out.add_table(pathway_corr_table, "tf_pathway_correlation", "tf_pathway_correlation",
                              "TF 活性与通路活性相关表",
                              f"方差最大的前 {len(tf_top)} 个 TF 与前 {len(path_top)} 条通路的跨 {len(samples)} 样本 Pearson 相关"
                              f"（共 {len(pathway_corr_table)} 行，含 p 值）。")
                pathway_note = f"TF-通路活性相关（{len(tf_top)}×{len(path_top)}）已计算"
            else:
                pathway_note = "基因集未产生可用通路活性分数，跳过 TF-通路相关图"
        except Exception as exc:  # noqa: BLE001
            pathway_note = f"TF-通路活性整合失败（{type(exc).__name__}: {exc}），已跳过"
    else:
        pathway_note = "ctx 未提供 gene_sets，跳过 TF-通路活性相关图"

    # cross contrast table
    if len(contrasts) > 1 and not differential.empty:
        cross_table = differential.pivot_table(index="tf", columns="contrast_id",
                                               values="mean_difference", aggfunc="first").reset_index()
    else:
        cross_table = differential[["tf", "contrast_id", "mean_difference"]].pivot_table(
            index="tf", columns="contrast_id", values="mean_difference", aggfunc="first").reset_index() if not differential.empty else pd.DataFrame(columns=["tf"])
    out.add_table(cross_table, "tf_cross_contrast", "tf_cross_contrast", "跨对比 TF 活性差异宽表",
                  f"TF×对比的平均 ULM 活性差宽表（{len(cross_table)} 行，{max(1, len(contrasts))} 个对比）。")

    settings = {
        "matrix": matrix_label, "seed": seed, "alpha": alpha, "organism": organism,
        "min_targets_used": int(min_targets_used), "top_heatmap": TOP_HEATMAP, "top_boxplots": TOP_BOX,
        "top_network_targets": TOP_NETWORK_TARGETS, "top_tf_pathway": TOP_TF_PATHWAY,
        "network_source": network_source, "n_network_input_edges": int(len(network_norm)),
        "n_network_mapped_edges": int(len(network)), "n_tfs": int(len(tfs)),
        "n_samples": int(len(samples)), "n_input_genes": int(expr.shape[0]),
        "n_symbol_genes": int(symbol_expr.shape[0]),
    }

    # figures: we need symbol_expr for the top TF target heatmap; draw it inside a small helper block
    with _plate() as plt:
        fig_paths = _build_figures(
            plt, out, package, activity, groups, network, annotation, differential, group_means,
            top_table, wme, wme_consistency, degree_table, pca_table, pc1_pct, pc2_pct,
            contrasts, alpha, seed, method, settings, pathway_activity, confidence_table,
            target_size_table,
        )
        # top TF target-gene expression heatmap (depends on symbol expression, kept here for clarity)
        top_tf = None
        if not top_table.empty:
            top_tf = str(top_table.iloc[0]["tf"])
        elif len(tfs):
            top_tf = str(variances.sort_values(ascending=False, kind="mergesort").index[0])
        if top_tf is not None and top_tf in activity.columns:
            net_tf = network[network["source"] == top_tf].copy()
            if not net_tf.empty:
                net_tf["_conf"] = pd.to_numeric(net_tf["confidence"], errors="coerce").fillna(1.0)
                net_tf["_absmor"] = net_tf["mor"].astype(float).abs()
                target_genes = [g for g in net_tf.sort_values(["_conf", "_absmor", "target"], ascending=[False, False, True],
                                                               kind="mergesort")["target"].astype(str).tolist()
                                if g in symbol_expr.index][:30]
                if target_genes:
                    ordered_samples = _sample_order(samples, groups, levels)
                    mat = symbol_expr.loc[target_genes, ordered_samples].to_numpy(dtype=float)
                    zmat = _zscore_rows(mat)
                    row_order = _cluster_order(zmat)
                    fig = _draw_groupbar_heatmap(
                        plt, zmat, ordered_samples, groups, levels, target_genes,
                        f"Top TF target genes - {_short_tf(top_tf, 22)} (top {len(target_genes)} targets, row z-score)",
                        "Samples (grouped)", "Target gene", "Row z-score", -2.5, 2.5, row_order,
                    )
                    table_id_by_name = {Path(tab["path"]).stem: tab["id"] for tab in out.tables}
                    group_text = ", ".join(f"{lev}=n{int((groups.astype(str) == lev).sum())}" for lev in levels)
                    caption = (
                        f"Top TF 靶基因表达热图：取排名最高的 TF {top_tf}，展示置信度/|mor| 最高的前 {len(target_genes)} 个映射靶基因"
                        f"（表达矩阵={matrix_label}，行 z 分数标准化）；样本 {len(samples)} 个按分组排列（{group_text}）；"
                        f"若 TF 为激活因子，其靶基因在目标组同步升高可支持 ULM 活性变化方向。"
                    )
                    how_to = "行是靶基因（聚类排序），列是样本，顶部色条为分组；颜色为基因跨样本 z 分数（红高蓝低），用于核对 TF 活性变化是否由靶基因协同变化驱动。"
                    rec = out.add_figure(
                        plt, fig, f"tf_target_heatmap_{_safe_token(top_tf, 40)}",
                        "tf_activity:target_heatmap",
                        f"图：Top TF 靶基因表达热图（{top_tf}）", caption, how_to, method,
                        {"tf": top_tf, "n_targets_displayed": len(target_genes), "matrix": matrix_label},
                        [table_id_by_name.get("tf_network_mapped", ""), table_id_by_name.get("tf_annotation", "")],
                    )
                    fig_paths["target_heatmap"] = rec["png"]

    n_fig = len(out.figures)
    n_tab = len(out.tables)
    if not differential.empty and contrasts:
        cand = []
        for contrast in contrasts:
            sub = differential[differential["contrast_id"] == contrast["id"]]
            if sub.empty:
                continue
            sub_sorted = sub.assign(_q=pd.to_numeric(sub["t_padj"], errors="coerce").fillna(1.0))
            sub_sorted = sub_sorted.sort_values(["_q", "tf"], ascending=[True, True], kind="mergesort")
            cand.append((float(sub_sorted.iloc[0]["_q"]), contrast, sub, sub_sorted.iloc[0]))
        cand.sort(key=lambda item: item[0])
        _, best_contrast, best_sub, best_top = cand[0]
        cid = best_contrast["id"]
        tgt = best_contrast["target"]
        ref = best_contrast["reference"]
        n_sig = int(best_sub["significant_t"].sum())
        n_up = int(((best_sub["significant_t"]) & (pd.to_numeric(best_sub["mean_difference"], errors="coerce") > 0)).sum())
        n_down = int(((best_sub["significant_t"]) & (pd.to_numeric(best_sub["mean_difference"], errors="coerce") < 0)).sum())
        top_name = str(best_top["tf"])
        top_diff = float(best_top["mean_difference"])
        top_q = float(best_top["t_padj"])
        top_d = float(best_top["cohens_d"]) if math.isfinite(float(best_top["cohens_d"])) else float("nan")
        ann_by_tf = annotation.set_index("tf") if not annotation.empty else pd.DataFrame()
        top_targets = int(ann_by_tf.at[top_name, "n_targets_mapped"]) if (not ann_by_tf.empty and top_name in ann_by_tf.index) else 0
        if n_sig > 0:
            headline = f"转录因子活性：{n_sig} 个 TF 在 {tgt} 显著变化，最强为 {top_name}"
        else:
            headline = f"转录因子活性：{tgt} 中未检出 BH 显著变化 TF，效应最强为 {top_name}"
        detail = (
            f"对比 {cid}（{tgt} vs {ref}，变量 {best_contrast['variable']}）：{len(best_sub)} 个 TF 可评分，"
            f"Welch t 检验 BH q<{alpha:g} 显著 {n_sig} 个（上调 {n_up}、下调 {n_down}）；"
            f"最强 TF {top_name} 活性差={top_diff:.3f}，q={top_q:.3g}，Cohen's d={top_d:.2f}，"
            f"映射靶基因 {top_targets} 个；共生成 {n_fig} 张图、{n_tab} 张表（9.Advanced/tf_activity/）。"
        )
        value = abs(top_diff) if math.isfinite(top_diff) else 0.0
        summary_figure = fig_paths.get(f"box:{cid}:01") or fig_paths.get(f"volcano:{cid}") or fig_paths.get("heatmap", "")
    else:
        headline = f"转录因子活性：完成 {len(tfs)} 个 TF × {len(samples)} 个样本的 ULM 评分（无组间对比统计）"
        detail = (f"共 {len(tfs)} 个 TF、{len(samples)} 个样本；网络 {len(network)} 条边；表达矩阵={matrix_label}；"
                  f"共生成 {n_fig} 张图、{n_tab} 张表。")
        value = float(np.nanmax(np.abs(activity.to_numpy(dtype=float)))) if activity.size else 0.0
        summary_figure = fig_paths.get("heatmap", "")
    summary = {
        "headline": headline, "detail": detail, "value": _jsonable(value),
        "figure": summary_figure,
        "note": f"TF 活性模块输出 {n_fig} 张图、{n_tab} 张表到 9.Advanced/tf_activity/（manifest.json）；{pathway_note}。",
        "n_figures": n_fig, "n_tables": n_tab, "status": "ok",
        "n_samples": int(len(samples)), "n_tfs": int(len(tfs)),
        "network_source": network_source, "n_network_edges": int(len(network)),
        "min_targets_used": int(min_targets_used), "matrix": matrix_label,
        "pathway_integration": pathway_note,
        "method": method,
        "borrow": ("ULM 主结果由 Python/scipy 向量化实现（公式对齐 decoupleR::run_ulm 2.17.0：零填充 mor 向量与全基因表达向量 Pearson 相关 t 统计量，df=基因数-2）；"
                   "独立 R 参考 scripts/references/tf_activity_ref.R 调用 .cache/Rlib 中的 decoupleR::run_ulm 做数值对照；"
                   "另附 WME（mor 加权平均表达）一致性检验。"),
    }
    manifest = {
        "schema": "omicsflow.tf_activity/1", "family": FAMILY,
        "n_figures": n_fig, "n_tables": n_tab,
        "figures": out.figures, "tables": out.tables, "summary": summary,
        "params": _jsonable(settings),
        "network_source": network_source,
    }
    _write_manifest(package, manifest)
    return {"family": FAMILY, "figures": out.figures, "tables": out.tables, "summary": _jsonable(summary)}