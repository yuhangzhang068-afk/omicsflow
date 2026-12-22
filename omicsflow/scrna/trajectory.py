"""Exploratory trajectory module (PAGA connectivity + diffusion pseudotime via DPT).

Only runs when the dataset is suitable (3-10 clusters and <= 10000 cells); the output is
always labelled exploratory (探索性) and is not a biological claim.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .common import set_seeds


def run_trajectory(adata, seed: int = 123) -> tuple[object, dict, dict]:
    set_seeds(seed)
    n_clusters = int(adata.obs["cluster"].nunique())
    n_obs = int(adata.n_obs)
    info = {"ran": False, "exploratory": True, "reason": None,
            "n_clusters": n_clusters, "n_cells": n_obs}
    tables: dict = {}
    if n_clusters < 3 or n_clusters > 10:
        info["reason"] = f"n_clusters={n_clusters} outside the suitable range 3-10"
        return adata, info, tables
    if n_obs > 10000:
        info["reason"] = f"n_cells={n_obs} > 10000; exploratory trajectory skipped for runtime budget"
        return adata, info, tables
    try:
        import scanpy as sc
        use_rep = adata.uns.get("scrna_use_rep", "X_pca")
        if use_rep not in adata.obsm:
            use_rep = "X_pca"
        sc.tl.paga(adata, groups="cluster")
        paga_conn = adata.uns["paga"]["connectivities"]
        import scipy.sparse as sp
        if sp.issparse(paga_conn):
            paga_conn = paga_conn.toarray()
        paga_conn = np.asarray(paga_conn, dtype=float)
        clusters = sorted(adata.obs["cluster"].astype(str).unique())
        conn_df = pd.DataFrame(paga_conn, index=[f"cluster_{c}" for c in clusters],
                               columns=[f"cluster_{c}" for c in clusters])
        conn_df.index.name = "cluster"
        tables["paga_connectivities"] = conn_df.reset_index()
        # deterministic root cell: cell closest to the centroid of cluster "0" in the embedding
        emb = np.asarray(adata.obsm[use_rep], dtype=np.float32)
        cl0 = clusters[0]
        mask = (adata.obs["cluster"].astype(str).to_numpy() == str(cl0))
        centroid = emb[mask].mean(axis=0)
        idx_in = np.where(mask)[0]
        root_idx = int(idx_in[np.argmin(np.linalg.norm(emb[idx_in] - centroid, axis=1))])
        adata.uns["iroot"] = root_idx
        sc.tl.diffmap(adata, n_comps=min(15, max(3, adata.n_obs - 1)))
        sc.tl.dpt(adata)
        dpt = adata.obs["dpt_pseudotime"].astype(float).to_numpy()
        tables["pseudotime"] = pd.DataFrame({
            "cell": adata.obs_names.astype(str),
            "cluster": adata.obs["cluster"].astype(str).to_numpy(),
            "dpt_pseudotime": dpt,
        })
        info.update({"ran": True, "root_cluster": str(cl0), "root_cell": adata.obs_names[root_idx],
                     "method": "scanpy PAGA + diffusion pseudotime (DPT)", "exploratory": True})
    except Exception as exc:  # noqa: BLE001
        info["reason"] = f"trajectory failed: {type(exc).__name__}: {exc}"
    return adata, info, tables