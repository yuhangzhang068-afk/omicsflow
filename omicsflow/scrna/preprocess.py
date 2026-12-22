"""Normalization, HVG, PCA, batch integration (Harmony), clustering and mixing metrics."""

from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score, silhouette_samples
from sklearn.neighbors import NearestNeighbors

from .common import ScrnaError, set_seeds

DEFAULT_RESOLUTIONS = (0.2, 0.4, 0.6, 0.8, 1.0)
PRIMARY_RESOLUTION = 1.0


def _as_dense_float32(matrix) -> np.ndarray:
    if sp.issparse(matrix):
        return np.asarray(matrix.todense(), dtype=np.float32)
    return np.asarray(matrix, dtype=np.float32)


def mixing_metrics(embedding: np.ndarray, labels: np.ndarray, seed: int = 123,
                   max_cells: int = 5000, k: int = 15) -> dict:
    """Batch mixing score (1 - mean |batch silhouette|) and normalized iLISI (kNN k=15).

    silhouette is computed on a deterministic subsample of at most ``max_cells`` cells
    (stratified by batch) to keep memory/time bounded; iLISI uses the same subsample.
    """
    emb = np.asarray(embedding, dtype=np.float64)
    labels = np.asarray(labels).astype(str)
    n = emb.shape[0]
    uniq = np.unique(labels)
    if len(uniq) < 2:
        return {"batch_mixing_score": None, "iLISI": None, "n_batches": int(len(uniq)),
                "n_cells_used": 0, "note": "fewer than 2 batches"}
    rng = np.random.default_rng(seed)
    if n > max_cells:
        # stratified subsample across batches
        chosen = []
        per = max(1, max_cells // len(uniq))
        for b in uniq:
            idx = np.where(labels == b)[0]
            take = min(len(idx), per)
            chosen.append(rng.choice(idx, size=take, replace=False))
        sel = np.sort(np.concatenate(chosen))
        if len(sel) < min(max_cells, n):
            rest = np.setdiff1d(np.arange(n), sel)
            extra = rng.choice(rest, size=min(len(rest), max_cells - len(sel)), replace=False)
            sel = np.sort(np.concatenate([sel, extra]))
    else:
        sel = np.arange(n)
    X = emb[sel]
    lab = labels[sel]
    sil = silhouette_samples(X, lab, metric="euclidean")
    mixing = 1.0 - abs(float(np.mean(sil)))
    # iLISI-style inverse Simpson on kNN batch labels
    k_eff = min(k + 1, len(sel))
    nn = NearestNeighbors(n_neighbors=k_eff, metric="euclidean").fit(X)
    inds = nn.kneighbors(X, return_distance=False)[:, 1:]  # exclude self
    neighbor_labels = lab[inds]
    nb = len(uniq)
    codes = {b: i for i, b in enumerate(uniq)}
    inv_simpson = np.empty(len(sel))
    for i in range(len(sel)):
        counts = np.bincount([codes[x] for x in neighbor_labels[i]], minlength=nb)
        p = counts / counts.sum()
        inv_simpson[i] = 1.0 / np.sum(p ** 2)
    norm = (inv_simpson.mean() - 1.0) / (nb - 1.0) if nb > 1 else 0.0
    return {
        "batch_mixing_score": round(float(mixing), 6),
        "iLISI": round(float(norm), 6),
        "raw_iLISI": round(float(inv_simpson.mean()), 6),
        "n_batches": int(nb),
        "n_cells_used": int(len(sel)),
        "silhouette_mean_abs": round(float(abs(np.mean(sil))), 6),
    }


def batch_is_confounded(group: pd.Series, batch: pd.Series) -> bool:
    """True when every batch level belongs to a single group level (no shared batches)."""
    df = pd.DataFrame({"group": group.astype(str), "batch": batch.astype(str)})
    per_batch = df.groupby("batch")["group"].nunique()
    return bool((per_batch == 1).all())


def run_preprocess(
    adata,
    sample_col: str | None,
    group_col: str | None,
    batch_col: str | None,
    seed: int = 123,
    n_top_genes: int = 2000,
    n_pcs: int = 30,
    resolutions: tuple[float, ...] = DEFAULT_RESOLUTIONS,
    primary_resolution: float = PRIMARY_RESOLUTION,
    stability_repeats: int = 3,
    stability_frac: float = 0.8,
    max_stability_cells: int = 20000,
    do_tsne: bool = True,
) -> tuple[object, dict]:
    """Normalise, select HVGs, run PCA/Harmony/neighbors/UMAP/t-SNE/Leiden + stability."""
    import anndata as ad
    import scanpy as sc
    import harmonypy

    set_seeds(seed)
    info: dict = {"warnings": []}

    counts = adata.layers["counts"]
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    adata.X = counts.copy()

    # 1) library-size normalisation + log1p
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()

    # 2) HVG (Seurat v3 flavor on raw counts; fallback to seurat flavor on lognorm)
    n_hvg = int(min(n_top_genes, adata.n_vars))
    hvg_params = {"n_top_genes": n_hvg, "flavor": "seurat_v3"}
    hv_batch = batch_col if (batch_col and batch_col in adata.obs.columns and adata.obs[batch_col].nunique() > 1) else None
    try:
        sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat_v3",
                                    layer="counts", batch_key=hv_batch, span=0.3)
    except Exception as exc:  # noqa: BLE001 - e.g. skmisc missing
        hvg_params = {"n_top_genes": n_hvg, "flavor": "seurat", "fallback_reason": type(exc).__name__}
        sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat",
                                    layer="lognorm", batch_key=hv_batch)
        info["warnings"].append({
            "code": "W_HVG_FALLBACK", "level": "yellow",
            "zh": f"seurat_v3 HVG 失败（{type(exc).__name__}），已回退为 seurat flavor 并记录。",
            "en": f"seurat_v3 HVG failed ({type(exc).__name__}); fell back to seurat flavor.",
        })
    if "highly_variable_rank" not in adata.var.columns:
        # seurat flavor has no rank; rank by normalized dispersion (or dispersion)
        col = "dispersions_norm" if "dispersions_norm" in adata.var.columns else "dispersions"
        ranks = adata.var.loc[adata.var["highly_variable"], col]
        order = ranks.sort_values(ascending=False).index
        adata.var["highly_variable_rank"] = np.nan
        adata.var.loc[order, "highly_variable_rank"] = np.arange(len(order), dtype=float)
    hvg_mask = adata.var["highly_variable"].astype(bool).to_numpy()
    info["hvg"] = {"params": hvg_params, "n_hvg": int(hvg_mask.sum()),
                   "n_genes_tested": int(adata.n_vars)}
    # Seurat fallback reports dispersion, not variance. Compute both plotting
    # coordinates on the same raw-count scale without changing HVG selection.
    if hvg_params["flavor"] == "seurat":
        raw = counts.astype(np.float64)
        means = np.asarray(raw.mean(axis=0)).ravel()
        variances = np.maximum(np.asarray(raw.power(2).mean(axis=0)).ravel() - means**2, 0)
        if raw.shape[0] > 1:
            variances *= raw.shape[0] / (raw.shape[0] - 1)
        info["hvg"]["plot_statistics"] = "raw count mean and sample variance"
    else:
        means = adata.var["means"].to_numpy() if "means" in adata.var else np.nan
        variances = adata.var["variances"].to_numpy() if "variances" in adata.var else np.nan
    hvg_table = pd.DataFrame({
        "gene": adata.var_names.astype(str),
        "highly_variable": hvg_mask,
        "means": means,
        "variances": variances,
        "variances_norm": adata.var["variances_norm"].to_numpy() if "variances_norm" in adata.var else np.nan,
        "rank": adata.var["highly_variable_rank"].to_numpy() if "highly_variable_rank" in adata.var else np.nan,
    })
    hvg_table = hvg_table[hvg_table["highly_variable"]].sort_values("rank", kind="stable")
    hvg_table["rank"] = np.arange(1, len(hvg_table) + 1)

    # 3) PCA on scaled HVG log-normalised expression
    X_hvg = _as_dense_float32(adata[:, hvg_mask].layers["lognorm"])
    tmp = ad.AnnData(X=X_hvg)
    tmp.obs_names = adata.obs_names
    tmp.var_names = adata.var_names[hvg_mask]
    sc.pp.scale(tmp, max_value=10)
    n_comps = int(min(n_pcs, tmp.n_obs - 1, tmp.n_vars - 1))
    if n_comps < 2:
        raise ScrnaError("QC 后剩余细胞/基因太少，无法做 PCA（<2）", code="E_SCRNA_QC")
    sc.tl.pca(tmp, n_comps=n_comps, svd_solver="arpack", random_state=seed)
    adata.obsm["X_pca"] = np.asarray(tmp.obsm["X_pca"], dtype=np.float32)
    if "pca" in tmp.uns and isinstance(tmp.uns["pca"], dict) and "variance_ratio" in tmp.uns["pca"]:
        var_ratio = np.asarray(tmp.uns["pca"]["variance_ratio"], dtype=np.float64)
    else:
        var_ratio = np.asarray(tmp.uns["pca_variance_ratio"], dtype=np.float64)
    adata.uns["pca_variance_ratio"] = var_ratio
    info["pca"] = {"n_comps": n_comps,
                   "variance_ratio": [round(float(x), 6) for x in adata.uns["pca_variance_ratio"]]}

    # 4) Harmony integration when there are multiple batches and batch is not confounded with group
    integration: dict = {"performed": False, "method": "harmony", "batch_column": None,
                         "reason": None, "before": None, "after": None}
    use_rep = "X_pca"
    if batch_col and batch_col in adata.obs.columns and adata.obs[batch_col].nunique() >= 2:
        integration["batch_column"] = batch_col
        confounded = bool(group_col and group_col in adata.obs.columns
                          and batch_is_confounded(adata.obs[group_col], adata.obs[batch_col]))
        if confounded:
            integration["reason"] = "batch is perfectly confounded with group; integration skipped"
            info["warnings"].append({
                "code": "W_CONFOUNDED_BATCH", "level": "red",
                "zh": f"批次列 {batch_col} 与分组列 {group_col} 完全混杂（每个批次只属于一个分组），未做整合；组间差异可能不可区分。",
                "en": f"Batch column {batch_col} is perfectly confounded with group column {group_col}; integration skipped and group differences are not separable from batch.",
            })
        else:
            try:
                ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs[[batch_col]],
                                           [batch_col], random_state=seed, verbose=False)
                z = np.asarray(ho.Z_corr, dtype=np.float32)
                if z.shape[0] != adata.n_obs and z.shape[1] == adata.n_obs:
                    z = z.T
                adata.obsm["X_pca_harmony"] = z
                use_rep = "X_pca_harmony"
                integration["performed"] = True
                integration["n_batches"] = int(adata.obs[batch_col].nunique())
            except Exception as exc:  # noqa: BLE001
                integration["reason"] = f"harmony failed: {type(exc).__name__}: {exc}"
                info["warnings"].append({
                    "code": "W_INTEGRATION_FAILED", "level": "yellow",
                    "zh": f"Harmony 整合失败（{type(exc).__name__}），后续使用未整合 PCA。",
                    "en": f"Harmony integration failed ({type(exc).__name__}); downstream uses unintegrated PCA.",
                })
    else:
        integration["reason"] = "fewer than 2 batches or no batch column; integration not needed"

    if integration["performed"]:
        before = mixing_metrics(adata.obsm["X_pca"], adata.obs[batch_col].to_numpy(), seed=seed)
        after = mixing_metrics(adata.obsm["X_pca_harmony"], adata.obs[batch_col].to_numpy(), seed=seed)
        integration["before"] = before
        integration["after"] = after
        integration["delta"] = round((after["batch_mixing_score"] or 0.0) - (before["batch_mixing_score"] or 0.0), 6)
    info["integration"] = integration
    info["use_rep"] = use_rep

    # 5) neighbor graph, UMAP, t-SNE
    sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=15, random_state=seed)
    sc.tl.umap(adata, random_state=seed, min_dist=0.5)
    if do_tsne:
        perplexity = float(min(30.0, max(5.0, (adata.n_obs - 1) / 3.0)))
        try:
            sc.tl.tsne(adata, use_rep=use_rep, perplexity=perplexity, random_state=seed,
                       learning_rate="auto", n_jobs=4)
        except Exception as exc:  # noqa: BLE001
            info["warnings"].append({
                "code": "W_TSNE_SKIPPED", "level": "blue",
                "zh": f"t-SNE 运行失败（{type(exc).__name__}），已跳过该图。",
                "en": f"t-SNE failed ({type(exc).__name__}); skipped.",
            })
    info["embedding_keys"] = {"pca": "X_pca", "harmony": "X_pca_harmony", "umap": "X_umap",
                              "tsne": "X_tsne", "use_rep": use_rep}

    # 6) Leiden resolution scan
    scan_rows = []
    clusters_by_res: dict[str, np.ndarray] = {}
    for res in resolutions:
        key = f"leiden_{res}"
        sc.tl.leiden(adata, resolution=float(res), random_state=seed, key_added=key,
                     flavor="leidenalg", directed=False)
        labels = adata.obs[key].astype(str).to_numpy()
        clusters_by_res[str(res)] = labels
        scan_rows.append({"resolution": float(res), "n_clusters": int(len(np.unique(labels)))})

    # stability: 80% subsampling repeats, re-build neighbours in the same representation
    emb = np.asarray(adata.obsm[use_rep], dtype=np.float32)
    rng = np.random.default_rng(seed)
    n = adata.n_obs
    base_pool = np.arange(n)
    if n > max_stability_cells:
        base_pool = np.sort(rng.choice(n, size=max_stability_cells, replace=False))
    stab: dict[str, dict[str, list]] = {str(r): {"ari": [], "k": []} for r in resolutions}
    for rep in range(stability_repeats):
        take = rng.choice(base_pool, size=max(10, int(round(stability_frac * len(base_pool)))), replace=False)
        sub = ad.AnnData(X=np.zeros((len(take), 1), dtype=np.float32))
        sub.obs_names = adata.obs_names[take]
        sub.obsm[use_rep] = emb[take]
        sc.pp.neighbors(sub, use_rep=use_rep, n_neighbors=min(15, len(take) - 1), random_state=seed + 1 + rep)
        for res in resolutions:
            sc.tl.leiden(sub, resolution=float(res), random_state=seed, key_added="leiden_tmp",
                         flavor="leidenalg", directed=False)
            pred = sub.obs["leiden_tmp"].astype(str).to_numpy()
            full = clusters_by_res[str(res)][take]
            stab[str(res)]["ari"].append(float(adjusted_rand_score(full, pred)))
            stab[str(res)]["k"].append(int(len(np.unique(pred))))
    for row in scan_rows:
        s = stab[str(row["resolution"])]
        row["stability_ari_median"] = round(float(np.median(s["ari"])), 6) if s["ari"] else None
        row["stability_ari_min"] = round(float(np.min(s["ari"])), 6) if s["ari"] else None
        row["stability_n_clusters_median"] = float(np.median(s["k"])) if s["k"] else None
        row["stability_repeats"] = int(len(s["ari"]))
    resolution_scan = pd.DataFrame(scan_rows)

    if str(primary_resolution) not in clusters_by_res:
        # add primary resolution if it was not in the scan list
        sc.tl.leiden(adata, resolution=float(primary_resolution), random_state=seed,
                     key_added="leiden_primary", flavor="leidenalg", directed=False)
        adata.obs["cluster"] = adata.obs["leiden_primary"].astype(str)
    else:
        adata.obs["cluster"] = adata.obs[f"leiden_{primary_resolution}"].astype(str)
    adata.obs["cluster"] = adata.obs["cluster"].astype(str)
    info["clustering"] = {
        "algorithm": "leiden", "flavor": "leidenalg", "resolution_primary": float(primary_resolution),
        "n_clusters": int(adata.obs["cluster"].nunique()),
        "resolutions": [float(r) for r in resolutions],
        "n_neighbors": 15, "n_pcs": n_comps,
    }
    info["resolution_scan"] = resolution_scan
    info["hvg_table"] = hvg_table
    info["pca_variance_table"] = pd.DataFrame({
        "pc": np.arange(1, len(adata.uns["pca_variance_ratio"]) + 1),
        "variance_ratio": adata.uns["pca_variance_ratio"],
    })
    return adata, info