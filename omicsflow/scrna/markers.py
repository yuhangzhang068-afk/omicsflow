"""Wilcoxon marker genes per cluster."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .common import set_seeds


def compute_markers(adata, cluster_key: str = "cluster", seed: int = 123,
                    n_genes: int = 200) -> tuple[pd.DataFrame, dict]:
    import scanpy as sc

    set_seeds(seed)
    if not hasattr(adata.obs[cluster_key], "cat"):
        adata.obs[cluster_key] = adata.obs[cluster_key].astype("category")
    n_genes = int(min(n_genes, adata.n_vars))
    sc.tl.rank_genes_groups(
        adata, groupby=cluster_key, method="wilcoxon", use_raw=False, layer="lognorm",
        corr_method="benjamini-hochberg", n_genes=n_genes, tie_correct=True,
        key_added="rank_genes", pts=True,
    )
    df = sc.get.rank_genes_groups_df(adata, group=None, key="rank_genes")
    df = df.rename(columns={
        "group": "cluster", "names": "gene", "scores": "score",
        "logfoldchanges": "logfoldchange", "pvals": "pvalue", "pvals_adj": "padj",
        "pct_nz_group": "pct_in_group", "pct_nz_reference": "pct_in_rest",
    })
    df["cluster"] = df["cluster"].astype(str)
    for col in ("score", "logfoldchange", "pvalue", "padj"):
        if col not in df.columns:
            df[col] = np.nan
    df["rank"] = df.groupby("cluster").cumcount() + 1
    cols = ["cluster", "gene", "score", "logfoldchange", "pvalue", "padj", "rank",
            "pct_in_group", "pct_in_rest"]
    df = df[[c for c in cols if c in df.columns]]
    df["_csort"] = df["cluster"].str.extract(r"(\d+)")[0].astype(float).fillna(-1.0)
    df = df.sort_values(["_csort", "cluster", "rank"]).drop(columns=["_csort"]).reset_index(drop=True)

    top5: dict[str, list[dict]] = {}
    for cl, sub in df.groupby("cluster", sort=False):
        top5[str(cl)] = sub.head(5)[["gene", "score", "logfoldchange", "padj"]].to_dict("records")
    return df, top5