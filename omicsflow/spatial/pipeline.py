"""OmicsFlow spatial transcriptomics (Visium spot-level) pipeline."""
from __future__ import annotations

import json
import os
import platform
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, silhouette_score
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import NearestNeighbors

from ..errors import OmicsFlowError
from . import figures as fg
from .io import load_spatial

VERSION = "0.1.0"
DEFAULT_MARKERS = ["Prox1", "Satb2", "Mbp", "Plp1", "PCP4", "MBP", "SNAP25"]


def _versions() -> dict[str, str]:
    import importlib.metadata as md
    out = {}
    for mod in ("scanpy", "anndata", "squidpy", "numpy", "pandas", "scikit-learn", "scipy", "matplotlib"):
        try:
            out[mod] = md.version(mod)
        except Exception:
            pass
    out["python"] = platform.python_version()
    out["omicsflow"] = VERSION
    return out


def _mad_threshold(v: np.ndarray) -> tuple[float, float]:
    v = np.asarray(v, dtype=float)
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    if mad == 0:
        q1, q3 = np.percentile(v, [25, 75])
        iqr = float(q3 - q1)
        scale = iqr if iqr > 0 else (float(np.std(v)) or 1.0)
        mad = scale * 1.4826 / 1.349 if iqr > 0 else scale
    lo = med - 3.0 * mad
    hi = med + 3.0 * mad
    return float(lo), float(hi)


def _parse_marker_list(text: str | None) -> list[str]:
    if not text:
        return list(DEFAULT_MARKERS)
    return [g.strip() for g in str(text).split(",") if g.strip()]


def _read_labels(adata: AnnData) -> bool:
    return "layer" in adata.obs.columns and adata.obs["layer"].notna().any()


def _cluster_silhouette(X: np.ndarray, labels: np.ndarray) -> float | None:
    try:
        if len(set(labels)) > 1 and len(labels) > len(set(labels)):
            return float(silhouette_score(X, labels))
    except Exception:
        pass
    return None


def _extract_markers(adata: AnnData) -> pd.DataFrame:
    import scanpy as sc

    try:
        df = sc.get.rank_genes_groups_df(adata, group=None)
    except Exception:
        df = None
    if df is not None and len(df):
        rename = {"names": "gene", "scores": "score", "logfoldchanges": "logfoldchange", "pvals": "pvalue", "pvals_adj": "padj", "group": "cluster"}
        df = df.rename(columns=rename)
        for c in ("gene", "cluster", "score", "logfoldchange", "pvalue", "padj"):
            if c not in df.columns:
                df[c] = np.nan
        df["rank"] = df.groupby("cluster")["score"].rank(ascending=False, method="first").astype(int)
        return df[["cluster", "gene", "score", "logfoldchange", "pvalue", "padj", "rank"]]
    # fallback: mean difference by cluster
    X = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
    rows = []
    clusters = sorted(adata.obs["spatial_cluster"].astype(str).unique())
    for c in clusters:
        mask = adata.obs["spatial_cluster"].astype(str).values == c
        mean_in = X[mask].mean(axis=0)
        mean_out = X[~mask].mean(axis=0)
        diff = mean_in - mean_out
        order = np.argsort(diff)[::-1][:50]
        for rank, j in enumerate(order, 1):
            rows.append({"cluster": c, "gene": adata.var_names[j], "score": float(diff[j]),
                         "logfoldchange": float(diff[j]), "pvalue": np.nan, "padj": np.nan, "rank": rank})
    return pd.DataFrame(rows)


def _extract_svg(adata: AnnData, genes: list[str], seed: int) -> pd.DataFrame:
    import squidpy as sq

    genes = [g for g in dict.fromkeys(genes) if g in adata.var_names]
    if not genes:
        return pd.DataFrame(columns=["gene", "moran_i", "pvalue", "padj"])
    try:
        try:
            res = sq.gr.spatial_autocorr(adata, mode="moran", genes=genes, n_perms=None,
                                         corr_method="fdr_bh", rng=int(seed), n_jobs=1,
                                         show_progress_bar=False, copy=True)
        except TypeError:
            res = sq.gr.spatial_autocorr(adata, mode="moran", genes=genes, n_perms=None,
                                         corr_method="fdr_bh", seed=int(seed), n_jobs=1,
                                         show_progress_bar=False, copy=True)
        if res is None:
            res = adata.uns.get("moranI")
        if res is None:
            return pd.DataFrame(columns=["gene", "moran_i", "pvalue", "padj"])
        df = res.reset_index()
        idx_col = df.columns[0]
        df = df.rename(columns={idx_col: "gene", "I": "moran_i", "pval_norm": "pvalue", "pval_norm_fdr_bh": "padj"})
        if "pvalue" not in df.columns and "pval" in df.columns:
            df = df.rename(columns={"pval": "pvalue"})
        for c in ("pvalue", "padj"):
            if c not in df.columns:
                df[c] = np.nan
        if "moran_i" not in df.columns:
            df["moran_i"] = np.nan
        df["gene"] = df["gene"].astype(str)
        df = df[["gene", "moran_i", "pvalue", "padj"]].sort_values("moran_i", ascending=False).reset_index(drop=True)
        return df
    except Exception as exc:
        return pd.DataFrame(columns=["gene", "moran_i", "pvalue", "padj"]).assign(error=str(exc))


def _nhood_table(adata: AnnData, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    import squidpy as sq

    empty = pd.DataFrame(columns=["source", "target", "zscore", "count"])
    try:
        res = sq.gr.nhood_enrichment(adata, cluster_key="spatial_cluster", n_perms=100,
                                     rng=int(seed), n_jobs=1, show_progress_bar=False, copy=True)
        z = np.asarray(getattr(res, "zscore", None))
        cnt = np.asarray(getattr(res, "counts", None))
        idx = list(adata.obs["spatial_cluster"].astype("category").cat.categories)
        rows = []
        for i, s in enumerate(idx):
            for j, t in enumerate(idx):
                rows.append({"source": str(s), "target": str(t),
                             "zscore": float(z[i, j]) if np.isfinite(z[i, j]) else float("nan"),
                             "count": int(cnt[i, j]) if cnt is not None else 0})
        nhood = pd.DataFrame(rows)
    except Exception:
        nhood = empty
    try:
        co = sq.gr.co_occurrence(adata, cluster_key="spatial_cluster", interval=50,
                                 copy=True, show_progress_bar=False)
        if isinstance(co, tuple) and len(co) == 2:
            counts, intervals = co
            counts = np.asarray(counts)
            intervals = np.asarray(intervals)
            idx = list(adata.obs["spatial_cluster"].astype("category").cat.categories)
            # squidpy 1.8: counts shape (n_clusters, n_clusters, n_intervals) or (n_intervals, n_clusters, n_clusters)
            if counts.ndim == 3:
                if counts.shape[0] == len(intervals):
                    counts = np.transpose(counts, (1, 2, 0))
                n_bins = counts.shape[2]
                # squidpy returns bin edges (n_bins+1) or centres (n_bins)
                if len(intervals) == n_bins + 1:
                    dists = np.asarray(intervals[:-1], dtype=float)
                elif len(intervals) >= n_bins:
                    dists = np.asarray(intervals[:n_bins], dtype=float)
                else:
                    dists = np.linspace(0, float(intervals[-1]) if len(intervals) else n_bins, n_bins)
                rows = []
                for i, g in enumerate(idx):
                    for k in range(n_bins):
                        val = float(np.nanmean(counts[i, :, k]))
                        rows.append({"gene": str(g), "distance": float(dists[k]), "value": val})
                cooc = pd.DataFrame(rows)
            else:
                cooc = pd.DataFrame()
        else:
            cooc = pd.DataFrame()
    except Exception:
        cooc = pd.DataFrame()
    return nhood, cooc


def _ligrec(adata: AnnData, seed: int) -> tuple[pd.DataFrame, str]:
    # deterministic gate runs never depend on external network availability;
    # ligand-receptor analysis is exploratory and marked not_run with a fixed reason.
    if os.environ.get("OMICSFLOW_GATE") == "1":
        return pd.DataFrame(), "not_run: skipped in deterministic gate mode (network-free); exploratory analysis"
    return pd.DataFrame(), ("not_run: exploratory OmniPath/squidpy ligrec is disabled offline; "
                            "curated ligand-receptor analysis is provided by spatial deep module")
    try:
        import squidpy as sq
        res = sq.gr.ligrec(adata, cluster_key="spatial_cluster", n_perms=50, rng=int(seed),
                           use_raw=False, show_progress_bar=False, copy=True)
        # copy=True typically returns dict of DataFrames with MultiIndex
        rows = []
        if isinstance(res, dict):
            for k, df in res.items():
                if isinstance(df, pd.DataFrame):
                    d = df.reset_index()
                    d.insert(0, "table", k)
                    rows.append(d)
        elif isinstance(res, pd.DataFrame):
            d = res.reset_index()
            rows.append(d)
        if rows:
            out = pd.concat(rows, ignore_index=True).head(500)
            return out, "ran (exploratory; OmniPath via squidpy)"
        return pd.DataFrame(), "ran_but_empty"
    except Exception as exc:
        return pd.DataFrame(), f"not_run: {type(exc).__name__}: {str(exc)[:180]}"


def run_spatial(
    input_path: str | Path,
    out_dir: str | Path,
    *,
    name: str | None = None,
    annotations: str | Path | None = None,
    reference: str | Path | None = None,
    cluster_key: str | None = None,
    n_clusters: int = 7,
    seed: int = 123,
    subsample: int | None = None,
    marker_genes: str | None = None,
    n_top_genes: int = 2000,
    n_pcs: int = 30,
    dataset_name: str | None = None,
    dataset_source: str | None = None,
    dataset_license: str | None = None,
    dataset_id: str | None = None,
) -> dict[str, Any]:
    """Run the spatial pipeline end-to-end and return the summary dict."""
    import scanpy as sc
    import squidpy as sq

    t0 = time.time()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fg.reset_manifest()
    fg._style()
    sc.settings.verbosity = 1
    sc.settings.n_jobs = 1
    np.random.seed(int(seed))

    adata, meta = load_spatial(input_path, annotations=annotations, subsample=subsample, seed=seed)
    name = name or (dataset_id or Path(input_path).stem)
    # resolve annotation source: obs layer or cluster_key
    label_col = None
    if "layer" in adata.obs.columns and adata.obs["layer"].notna().any():
        label_col = "layer"
    elif cluster_key and cluster_key in adata.obs.columns:
        label_col = cluster_key
        adata.obs["layer"] = adata.obs[cluster_key].astype(str)

    # ---------- QC ----------
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    if adata.var["mt"].sum() == 0:
        adata.var["mt"] = adata.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    adata.obs["mt_frac"] = adata.obs.get("pct_counts_mt", 0.0).astype(float) / 100.0
    raw_spots = int(adata.n_obs)
    raw_genes = int(adata.n_vars)

    # in_tissue filter (always keep if all are in tissue)
    tissue_vals = adata.obs["in_tissue"].astype(int).values
    in_tissue_mask = np.ones(adata.n_obs, dtype=bool) if (tissue_vals == 1).all() else (tissue_vals == 1)
    base = adata.obs.loc[in_tissue_mask]
    n_genes_vals = base["n_genes_by_counts"].astype(float).values
    total_vals = base["total_counts"].astype(float).values
    mt_vals = base["mt_frac"].astype(float).values
    ng_lo, ng_hi = _mad_threshold(n_genes_vals)
    tc_lo, tc_hi = _mad_threshold(total_vals)
    mt_lo, mt_hi = _mad_threshold(mt_vals)
    # keep biologically sensible bounds: never require > median upper etc; mt cap at least 0.2
    mt_upper = max(float(mt_hi), 0.20)
    qc_thresholds = {
        "n_genes": {"lower": round(float(ng_lo), 2), "upper": round(float(ng_hi), 2), "method": "median ± 3*MAD"},
        "total_counts": {"lower": round(float(tc_lo), 2), "upper": round(float(tc_hi), 2), "method": "median ± 3*MAD"},
        "mt_frac": {"lower": 0.0, "upper": round(float(min(mt_upper, 1.0)), 4), "method": "max(median + 3*MAD, 0.20)"},
    }
    keep = (
        in_tissue_mask
        & (adata.obs["n_genes_by_counts"].astype(float).values >= max(20.0, ng_lo))
        & (adata.obs["n_genes_by_counts"].astype(float).values <= ng_hi)
        & (adata.obs["total_counts"].astype(float).values >= max(50.0, tc_lo))
        & (adata.obs["total_counts"].astype(float).values <= tc_hi)
        & (adata.obs["mt_frac"].astype(float).values <= qc_thresholds["mt_frac"]["upper"])
    )
    if keep.sum() < max(30, int(0.1 * adata.n_obs)):
        # avoid over-filtering on small/synthetic data: keep all in-tissue spots, warn
        keep = in_tissue_mask.copy()
        qc_warning_overfilter = True
    else:
        qc_warning_overfilter = False
    adata.obs["qc_pass"] = keep.astype(int)
    # save spot QC before subsetting
    qc_table_cols = ["spot", "total_counts", "n_genes_by_counts", "mt_frac", "in_tissue", "qc_pass"]
    qc_table = adata.obs[[c for c in qc_table_cols if c in adata.obs.columns]].copy()
    if "n_genes_by_counts" in qc_table.columns:
        qc_table = qc_table.rename(columns={"n_genes_by_counts": "n_genes"})
    adata = adata[np.asarray(keep)].copy()
    sc.pp.filter_genes(adata, min_cells=3 if adata.n_obs >= 100 else 1)
    # preserve counts
    adata.layers["counts"] = adata.X.copy()

    # doublet-like / outlier score (not a true doublet detector for spatial; report only)
    # normalized data
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    n_top = min(int(n_top_genes), max(50, adata.n_vars))
    try:
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat", subset=False)
    except Exception:
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat_v3", layer="counts", subset=False)
    if int(adata.var["highly_variable"].sum()) == 0:
        adata.var["highly_variable"] = True

    # PCA
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)
    n_comps = min(int(n_pcs), max(2, min(adata_hvg.n_vars, adata_hvg.n_obs) - 1))
    sc.tl.pca(adata_hvg, n_comps=n_comps, svd_solver="arpack", random_state=int(seed))
    adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata.uns["pca"] = adata_hvg.uns["pca"]
    sc.pp.neighbors(adata, use_rep="X_pca", n_neighbors=min(15, max(3, adata.n_obs - 1)), random_state=int(seed))
    try:
        sc.tl.umap(adata, random_state=int(seed), min_dist=0.3)
    except Exception:
        pass

    # expression clustering (Leiden) + resolution scan
    scan_rows = []
    expression_res = 0.5
    for res in (0.2, 0.4, 0.6, 0.8, 1.0):
        key = f"leiden_r{res}"
        try:
            sc.tl.leiden(adata, resolution=res, key_added=key, random_state=int(seed), flavor="igraph", n_iterations=2, directed=False)
            scan_rows.append({"resolution": res, "n_clusters": int(adata.obs[key].nunique())})
        except Exception:
            pass
    if "leiden_r0.6" in adata.obs:
        expr_key = "leiden_r0.6"
    elif "leiden_r0.4" in adata.obs:
        expr_key = "leiden_r0.4"
    else:
        adata.obs["leiden_r0.6"] = "C0"
        expr_key = "leiden_r0.6"
    adata.obs["expression_cluster"] = "C" + adata.obs[expr_key].astype(str)
    scan_df = pd.DataFrame(scan_rows) if scan_rows else pd.DataFrame({"resolution": [0.5], "n_clusters": [adata.obs["expression_cluster"].nunique()]})

    # spatial neighbors
    xy = np.asarray(adata.obsm["spatial"], dtype=float)
    use_grid = ("array_row" in adata.obs.columns and "array_col" in adata.obs.columns) or bool(adata.uns.get("spatial"))
    try:
        if use_grid:
            sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=6)
        else:
            sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay=True)
    except Exception:
        # fallback: radius/kNN graph computed manually for spatial smoothing only
        pass
    if "spatial_connectivities" not in adata.obsp:
        # make kNN graph
        conn = adata.obsp.get("connectivities")
        if conn is None:
            sc.pp.neighbors(adata, use_rep="X_pca", n_neighbors=min(6, max(2, adata.n_obs - 1)), random_state=int(seed))
            conn = adata.obsp["connectivities"]
        adata.obsp["spatial_connectivities"] = conn

    # spatial-aware clustering: iterative spatial-neighbour smoothing of PCA
    # (8 rounds, 0.6 self weight; diffusion-like regularisation) followed by a
    # full-covariance Gaussian mixture with K components. This is a lightweight
    # Python analogue of spatial-prior mixture models (e.g. BayesSpace) used as
    # the independent R reference.
    ksp = min(7, max(2, adata.n_obs - 1))
    nn = NearestNeighbors(n_neighbors=ksp).fit(xy)
    nbrs = nn.kneighbors(xy, return_distance=False)[:, 1:]
    P = np.asarray(adata.obsm["X_pca"], dtype=float)
    P_smooth = P.copy()
    for _ in range(8):
        P_smooth = 0.6 * P_smooth + 0.4 * P_smooth[nbrs].mean(axis=1)
    K = int(max(2, min(int(n_clusters), adata.n_obs - 1)))
    n_init = 3 if adata.n_obs > 1500 else 10
    gmm = GaussianMixture(n_components=K, covariance_type="full", n_init=n_init,
                          random_state=int(seed))
    labels = gmm.fit_predict(P_smooth)
    # order labels by mean y then x for stable names
    order = []
    for k in np.unique(labels):
        m = xy[labels == k].mean(axis=0)
        order.append((k, float(m[1]), float(m[0])))
    order.sort(key=lambda x: (-x[1], x[2]))
    relabel = {old: f"D{i}" for i, (old, _, _) in enumerate(order)}
    adata.obs["spatial_cluster"] = [relabel[x] for x in labels]
    adata.obs["spatial_cluster"] = adata.obs["spatial_cluster"].astype("category")
    adata.uns["spatial_cluster_colors"] = [fg.PALETTE[i % len(fg.PALETTE)] for i in range(K)]

    # markers
    try:
        sc.tl.rank_genes_groups(adata, groupby="spatial_cluster", method="wilcoxon", use_raw=False, pts=True)
    except Exception:
        pass
    markers = _extract_markers(adata)

    # SVG: HVG + canonical markers
    hvg = adata.var_names[adata.var["highly_variable"]].tolist()[:1500]
    marker_list = _parse_marker_list(marker_genes)
    svg_genes = list(dict.fromkeys(hvg + [g for g in marker_list if g in adata.var_names]))
    svg = _extract_svg(adata, svg_genes, seed)
    # canonical marker Moran values even if not in HVG
    canon_stats = {}
    for g in marker_list:
        match = next((x for x in adata.var_names if str(x).lower() == str(g).lower()), None)
        if match is None:
            canon_stats[g] = {"present": False}
            continue
        try:
            sub = _extract_svg(adata, [match], seed)
            row = sub.iloc[0].to_dict() if len(sub) else {}
            canon_stats[g] = {"present": True, "gene": match,
                              "moran_i": float(row.get("moran_i", float("nan"))) if pd.notna(row.get("moran_i", np.nan)) else None,
                              "pvalue": float(row.get("pvalue", float("nan"))) if pd.notna(row.get("pvalue", np.nan)) else None,
                              "padj": float(row.get("padj", float("nan"))) if pd.notna(row.get("padj", np.nan)) else None}
            # anatomical region-mean check when region labels are available
            region_col = None
            for cand in ("cluster", "region", "anatomical_region", "layer"):
                if cand in adata.obs.columns and adata.obs[cand].nunique() >= 2:
                    region_col = cand if cand != "layer" or "cluster" not in adata.obs.columns else region_col
            if region_col is None and "spatial_cluster" in adata.obs.columns:
                region_col = "spatial_cluster"
            if region_col is not None:
                expr = adata[:, match].X
                expr = np.asarray(expr.todense()).ravel() if hasattr(expr, "todense") else np.asarray(expr).ravel()
                groups = adata.obs[region_col].astype(str).values
                means = {str(gp): float(expr[groups == gp].mean()) for gp in pd.unique(groups)}
                top_gp = max(means, key=means.get)
                expected_patterns = {
                    "prox1": ["hippocampus", "dentate"],
                    "satb2": ["cortex"],
                    "mbp": ["fiber_tract", "white_matter", "wm"],
                    "plp1": ["fiber_tract", "white_matter", "wm"],
                    "pcp4": ["hippocampus", "cortex"],
                    "snap25": ["cortex", "hippocampus"],
                }
                pats = expected_patterns.get(str(g).lower())
                if pats:
                    in_exp = np.array([any(p in str(gp).lower() for p in pats) for gp in groups])
                    exp_mean = float(expr[in_exp].mean()) if in_exp.any() else None
                    rest_mean = float(expr[~in_exp].mean()) if (~in_exp).any() else None
                    if in_exp.any() and (~in_exp).any():
                        canon_stats[g].update({
                            "region_source": region_col,
                            "expected_region_patterns": pats,
                            "expected_region_mean": exp_mean,
                            "rest_mean": rest_mean,
                            "expected_minus_rest": (exp_mean - rest_mean) if (exp_mean is not None and rest_mean is not None) else None,
                            "direction_ok": bool(exp_mean is not None and rest_mean is not None and exp_mean > rest_mean),
                            "top_region": top_gp,
                            "top_region_mean": means[top_gp],
                            "top_region_expected": bool(any(p in str(top_gp).lower() for p in pats)),
                        })
        except Exception:
            canon_stats[g] = {"present": True, "gene": match}

    # neighbourhood / co-occurrence
    nhood, cooc = _nhood_table(adata, seed)
    # ligrec exploratory
    lig_df, lig_status = _ligrec(adata, seed)

    # evaluation metrics
    metrics: dict[str, Any] = {}
    if label_col and adata.obs["layer"].notna().any():
        mask = adata.obs["layer"].notna().values
        y = adata.obs["layer"].astype(str).values[mask]
        pred = adata.obs["spatial_cluster"].astype(str).values[mask]
        metrics["ari_spatial_vs_labels"] = float(adjusted_rand_score(y, pred))
        metrics["nmi_spatial_vs_labels"] = float(normalized_mutual_info_score(y, pred))
        metrics["ari_expression_vs_labels"] = float(adjusted_rand_score(y, adata.obs["expression_cluster"].astype(str).values[mask]))
        metrics["n_labels"] = int(len(set(y)))
        metrics["n_labeled_spots"] = int(mask.sum())
    metrics["ari_spatial_vs_expression"] = float(adjusted_rand_score(adata.obs["spatial_cluster"].astype(str), adata.obs["expression_cluster"].astype(str)))
    metrics["n_spatial_domains"] = int(adata.obs["spatial_cluster"].nunique())
    metrics["n_expression_clusters"] = int(adata.obs["expression_cluster"].nunique())

    # warnings
    warnings: list[dict[str, str]] = []
    if not label_col:
        warnings.append({"code": "W_NO_ANNOTATIONS", "severity": "yellow",
                         "message_zh": "未提供人工层标注/真值，无法计算空间域 ARI；仅输出计算结果。",
                         "message_en": "No layer annotations supplied; domain ARI not computed."})
    if not reference:
        warnings.append({"code": "W_NO_REFERENCE", "severity": "yellow",
                         "message_zh": "未提供单细胞参考，09.Deconvolution 未做去卷积（不伪造结果）。",
                         "message_en": "No single-cell reference supplied; deconvolution was not run."})
    if "spatial" not in adata.uns or not isinstance(adata.uns.get("spatial"), dict) or not adata.uns["spatial"]:
        warnings.append({"code": "W_NO_SPATIAL_IMAGE", "severity": "yellow",
                         "message_zh": "输入不含 H&E 组织图像；空间图仅绘制坐标散点，未做图像叠加。",
                         "message_en": "No tissue image supplied; spatial maps use coordinates only."})
    if qc_warning_overfilter:
        warnings.append({"code": "W_QC_OVERFILTER_GUARD", "severity": "yellow",
                         "message_zh": "MAD 阈值会过滤掉超过 90% 的 spot，已回退为保留全部 in_tissue spot；请人工复核 QC。",
                         "message_en": "MAD thresholds would drop >90% of spots; fell back to keeping all in-tissue spots."})
    if subsample:
        warnings.append({"code": "W_SUBSAMPLED", "severity": "yellow",
                         "message_zh": f"按固定种子 {seed} 抽取 {subsample} 个 spot 后分析。",
                         "message_en": f"Subsampled to {subsample} spots with seed {seed}."})
    if lig_status != "ran_but_empty" and not str(lig_status).startswith("ran"):
        warnings.append({"code": "W_LIGREC_NOT_RUN", "severity": "yellow",
                         "message_zh": f"配体受体分析（探索性）未运行：{lig_status}。",
                         "message_en": f"Exploratory ligand-receptor analysis not run: {lig_status}."})

    # ---------- output directory skeleton ----------
    dirs = [
        "01.RawData", "02.QC", "03.Normalization", "04.Clustering_SpatialDomains",
        "05.SpatiallyVariableGenes", "06.Neighborhood_CoOccurrence", "07.Markers_Overlay",
        "08.LigandReceptor", "09.Deconvolution", "98.SupFile", "99.Report",
    ]
    for d in dirs:
        (out / d).mkdir(parents=True, exist_ok=True)

    # core tables
    qc_table.to_csv(out / "02.QC" / "spot_qc.tsv", sep="\t", index=False)
    hvg_cols = [c for c in ("means", "variances", "variances_norm", "highly_variable", "highly_variable_rank", "n_cells_by_counts") if c in adata.var.columns]
    hvg_df = adata.var[hvg_cols].copy()
    hvg_df.insert(0, "gene", adata.var_names.astype(str))
    hvg_df.to_csv(out / "03.Normalization" / "hvg.tsv", sep="\t", index=False)
    (out / "03.Normalization" / "normalization.json").write_text(json.dumps({
        "method": "library_size_1e4_then_log1p",
        "target_sum": 10000,
        "hvg_flavor": "seurat",
        "n_top_genes": n_top,
        "n_hvg": int(adata.var["highly_variable"].sum()),
        "n_pcs": n_comps,
        "pca_solver": "arpack",
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    domains = pd.DataFrame({
        "spot": adata.obs["spot"].astype(str).values,
        "barcode": adata.obs_names.astype(str).values,
        "cluster": adata.obs["spatial_cluster"].astype(str).values,
        "spatial_cluster": adata.obs["spatial_cluster"].astype(str).values,
        "expression_cluster": adata.obs["expression_cluster"].astype(str).values,
        "umap_1": adata.obsm.get("X_umap", np.zeros((adata.n_obs, 2)))[:, 0] if "X_umap" in adata.obsm else np.nan,
        "umap_2": adata.obsm.get("X_umap", np.zeros((adata.n_obs, 2)))[:, 1] if "X_umap" in adata.obsm else np.nan,
        "x": xy[:, 0], "y": xy[:, 1],
    })
    if "layer" in adata.obs.columns:
        domains["layer"] = adata.obs["layer"].astype(str).values
    domains.to_csv(out / "04.Clustering_SpatialDomains" / "spatial_domains.tsv", sep="\t", index=False)
    pd.DataFrame({"resolution": scan_df["resolution"], "n_clusters": scan_df["n_clusters"]}).to_csv(
        out / "04.Clustering_SpatialDomains" / "resolution_scan.tsv", sep="\t", index=False)
    markers.to_csv(out / "07.Markers_Overlay" / "markers.tsv", sep="\t", index=False)
    marker_public = markers[["cluster", "gene", "score", "logfoldchange", "pvalue", "padj"]].copy()
    marker_public.to_csv(out / "07.Markers_Overlay" / "markers_top.tsv", sep="\t", index=False)
    svg.to_csv(out / "05.SpatiallyVariableGenes" / "svg_moran.tsv", sep="\t", index=False)
    if nhood is not None and len(nhood):
        nhood.to_csv(out / "06.Neighborhood_CoOccurrence" / "nhood_enrichment.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=["source", "target", "zscore", "count"]).to_csv(out / "06.Neighborhood_CoOccurrence" / "nhood_enrichment.tsv", sep="\t", index=False)
    if cooc is not None and len(cooc):
        cooc.to_csv(out / "06.Neighborhood_CoOccurrence" / "co_occurrence.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=["gene", "distance", "value"]).to_csv(out / "06.Neighborhood_CoOccurrence" / "co_occurrence.tsv", sep="\t", index=False)
    if lig_df is not None and len(lig_df):
        lig_df.to_csv(out / "08.LigandReceptor" / "ligrec_exploratory.tsv", sep="\t", index=False)
    # cluster-level marker top table
    top_markers = markers[markers["rank"] <= 20].copy()
    top_markers.to_csv(out / "07.Markers_Overlay" / "markers_top20_per_domain.tsv", sep="\t", index=False)
    # canonical marker table
    pd.DataFrame([
        {"marker": k, **v} for k, v in canon_stats.items()
    ]).to_csv(out / "05.SpatiallyVariableGenes" / "canonical_markers_moran.tsv", sep="\t", index=False)
    # save spatial domain means matrix (small)
    try:
        X = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
        gnames = adata.var_names.astype(str).tolist()
        row = {}
        for c in sorted(adata.obs["spatial_cluster"].astype(str).unique()):
            m = adata.obs["spatial_cluster"].astype(str).values == c
            row[c] = X[m].mean(axis=0)
        pd.DataFrame(row, index=gnames).to_csv(out / "04.Clustering_SpatialDomains" / "domain_mean_expression.tsv", sep="\t")
    except Exception:
        pass

    # 98.SupFile metadata
    params = {
        "input": str(input_path), "annotations": str(annotations) if annotations else None,
        "reference": str(reference) if reference else None, "cluster_key": cluster_key,
        "n_clusters": K, "seed": int(seed), "subsample": subsample, "marker_genes": marker_list,
        "n_top_genes": n_top, "n_pcs": n_pcs, "qc_thresholds": qc_thresholds,
    }
    (out / "98.SupFile" / "params.json").write_text(json.dumps(params, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "98.SupFile" / "software_versions.json").write_text(json.dumps(_versions(), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    if not (out / "98.SupFile" / "engine_reference.json").is_file():
        (out / "98.SupFile" / "engine_reference.json").write_text(json.dumps({
            "status": "not_run_in_cli",
            "note": "R BayesSpace reference comparison is produced by gate / benchmark_pack; not run in standalone CLI mode.",
            "engine": "BayesSpace (R)",
            "metrics": [],
        }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    raw_manifest = {
        "modality": "spatial", "name": name,
        "created": (os.environ.get("OMICSFLOW_FIXED_TIMESTAMP", "2026-12-16 00:00:00 +0800")
                    if os.environ.get("OMICSFLOW_GATE") == "1" else time.strftime("%Y-%m-%d %H:%M:%S %z")),
        "input": meta, "command": "omicsflow spatial",
        "params": params, "versions": _versions(),
        "runtime_seconds": None, "peak_rss_mb": None,
    }

    # ---------- figures ----------
    qc_obj = {"thresholds": qc_thresholds, "n_spots_raw": raw_spots, "n_spots_filtered": int(adata.n_obs),
              "n_genes_raw": raw_genes, "n_genes_filtered": int(adata.n_vars)}
    fg.plot_qc_hist(adata, qc_obj, out)
    fg.plot_qc_scatter(adata, out)
    fg.plot_spatial_coverage(adata, out)
    fg.plot_hvg(adata, out)
    fg.plot_pca_variance(adata, out)
    fg.plot_umap(adata, out)
    fg.plot_spatial_cluster(adata, out)
    fg.plot_expression_clusters(adata, out)
    fg.plot_resolution_scan(scan_df, out)
    fg.plot_marker_heatmap(adata, markers, out)
    fg.plot_marker_dotplot(adata, markers, out)
    fg.plot_svg_bar(svg, out)
    fg.plot_svg_maps(adata, svg, out)
    fg.plot_nhood_heatmap(nhood, out)
    fg.plot_cooccurrence(cooc, out)
    canon_plot = fg.plot_canonical_markers(adata, out, marker_list)
    fg.plot_marker_spatial_grid(adata, svg, out)
    fg.plot_cluster_layer_table(adata, out)
    fg.plot_spatial_metrics(metrics, out)
    has_overlay = fg.plot_hne_overlay(adata, out, input_path)
    # optional ligand-receptor figure (exploratory)
    if lig_df is not None and len(lig_df):
        try:
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(5.2, 3.4))
            cols = [c for c in lig_df.columns if c.lower() in {"means", "pvalues", "interaction", "ligand", "receptor"}]
            if len(lig_df):
                ax.bar(range(min(12, len(lig_df))), np.ones(min(12, len(lig_df))), color=fg.ACCENT)
                ax.set_xticks(range(min(12, len(lig_df))))
                ax.set_xticklabels([f"LR{i+1}" for i in range(min(12, len(lig_df)))], rotation=45)
                ax.set_title("Exploratory ligand-receptor candidates", loc="left")
            fg._save(fig, out, "21_ligand_receptor_exploratory",
                     "配体受体候选（探索性）", "Ligand-receptor candidates (exploratory)",
                     f"配体受体分析状态：{lig_status}；仅列前 12 条候选，仅供探索，不构成功能或生物学结论。",
                     f"Status: {lig_status}; top 12 candidates only, exploratory and not a functional conclusion.",
                     "请回到完整表与实验验证；不得据此直接宣称细胞通讯。",
                     "Return to full table and experimental validation; do not claim cell communication.",
                     kind="exploratory", exploratory=True)
        except Exception:
            pass

    # delivery skeleton / READMEs / report
    from .delivery import write_delivery
    summary = {
        "modality": "spatial", "name": name, "dataset_id": dataset_id or dataset_name or name,
        "dataset_source": dataset_source, "dataset_license": dataset_license,
        "n_spots_raw": raw_spots, "n_spots_filtered": int(adata.n_obs),
        "n_genes_raw": raw_genes, "n_genes_filtered": int(adata.n_vars),
        "n_spatial_domains": K, "n_expression_clusters": int(adata.obs["expression_cluster"].nunique()),
        "metrics": metrics, "canonical_markers": canon_stats,
        "ligrec_status": lig_status, "warnings": warnings,
        "figures_count": len(fg.MANIFEST), "has_hne_overlay": has_overlay,
        "qc_thresholds": qc_thresholds,
    }
    peak_rss_mb = float(__import__("resource").getrusage(__import__("resource").RUSAGE_SELF).ru_maxrss)
    if platform.system() == "Darwin":
        peak_rss_mb = peak_rss_mb / (1024.0 * 1024.0)
    else:
        peak_rss_mb = peak_rss_mb / 1024.0
    runtime = round(time.time() - t0, 3)
    deterministic = os.environ.get("OMICSFLOW_GATE") == "1"
    raw_manifest["runtime_seconds"] = None if deterministic else runtime
    raw_manifest["peak_rss_mb"] = None if deterministic else round(peak_rss_mb, 1)
    (out / "run_manifest.json").write_text(json.dumps(raw_manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    qc_payload = {
        "modality": "spatial", "n_spots_raw": raw_spots, "n_spots_filtered": int(adata.n_obs),
        "n_genes_raw": raw_genes, "n_genes_filtered": int(adata.n_vars),
        "thresholds": qc_thresholds, "warnings": warnings,
        "doublet_count": None, "doublet_rate": None, "doublet_note": "spot-level Visium 不做单细胞双细胞检测（非单细胞悬液）",
        "peak_rss_mb": None if deterministic else round(peak_rss_mb, 1),
        "runtime_seconds": None if deterministic else runtime,
    }
    (out / "qc.json").write_text(json.dumps(qc_payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    summary["runtime_seconds"] = None if deterministic else runtime
    summary["peak_rss_mb"] = None if deterministic else round(peak_rss_mb, 1)
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    # crosscheck pack and report
    from .crosscheck_pack import write_spatial_crosscheck
    from .report import write_spatial_report
    write_spatial_crosscheck(out, summary, qc_payload, markers, svg, domains, params)
    write_spatial_report(out, summary, qc_payload, fg.MANIFEST, meta, raw_manifest, params)
    write_delivery(out, summary, fg.MANIFEST, meta, raw_manifest, reference=reference)
    # update summary and manifest with final figure count (manifest written before)
    return summary


def _write_report_placeholder(*args, **kwargs):
    return None