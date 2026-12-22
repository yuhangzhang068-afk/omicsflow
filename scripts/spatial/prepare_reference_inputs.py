#!/usr/bin/env python3
"""Export the QC-filtered Visium slice to Matrix Market for the independent R reference.

The R script (reference_bayesspace.R) uses the same spots/genes after OmicsFlow's
pre-registered QC so the two engines are compared on identical cells/features.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io as sio
import scipy.sparse as sp

from omicsflow.spatial.io import load_spatial
from omicsflow.spatial.pipeline import _mad_threshold


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--annotations", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    ad, meta = load_spatial(a.input, annotations=a.annotations)
    ad.var["mt"] = ad.var_names.str.upper().str.startswith("MT-")
    if ad.var["mt"].sum() == 0:
        ad.var["mt"] = ad.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    ad.obs["mt_frac"] = ad.obs.get("pct_counts_mt", 0.0).astype(float) / 100.0
    base = ad.obs[ad.obs["in_tissue"].astype(int) == 1]
    ng_lo, ng_hi = _mad_threshold(base["n_genes_by_counts"].astype(float).values)
    tc_lo, tc_hi = _mad_threshold(base["total_counts"].astype(float).values)
    mt_lo, mt_hi = _mad_threshold(base["mt_frac"].astype(float).values)
    mt_upper = max(float(mt_hi), 0.20)
    keep = ((ad.obs["in_tissue"].astype(int).values == 1)
            & (ad.obs["n_genes_by_counts"].astype(float).values >= max(20.0, ng_lo))
            & (ad.obs["n_genes_by_counts"].astype(float).values <= ng_hi)
            & (ad.obs["total_counts"].astype(float).values >= max(50.0, tc_lo))
            & (ad.obs["total_counts"].astype(float).values <= tc_hi)
            & (ad.obs["mt_frac"].astype(float).values <= mt_upper))
    ad = ad[np.asarray(keep)].copy()
    sc.pp.filter_genes(ad, min_cells=3)
    counts = ad.X.tocoo() if sp.issparse(ad.X) else sp.coo_matrix(ad.X)
    # genes x spots Matrix Market (R Matrix::readMM expects genes x spots)
    sio.mmwrite(out / "counts_genes_by_spots.mtx", counts.T.tocoo().astype(np.int64))
    pd.Series(ad.var_names).to_csv(out / "genes.tsv", index=False, header=False)
    pd.Series(ad.obs_names).to_csv(out / "barcodes.tsv", index=False, header=False)
    xy = np.asarray(ad.obsm["spatial"], dtype=float)
    coords_df = pd.DataFrame({"spot": ad.obs_names, "x": xy[:, 0], "y": xy[:, 1]})
    if "array_row" in ad.obs.columns and "array_col" in ad.obs.columns:
        coords_df["array_row"] = ad.obs["array_row"].values
        coords_df["array_col"] = ad.obs["array_col"].values
    else:
        coords_df["array_row"] = 0
        coords_df["array_col"] = 0
    coords_df.to_csv(out / "coords.tsv", sep="\t", index=False)
    labels = ad.obs.get("layer", pd.Series([None] * ad.n_obs)).astype(str)
    pd.DataFrame({"spot": ad.obs_names, "label": labels.values}).to_csv(out / "labels.tsv", sep="\t", index=False)
    # normalized log1p matrix for HVG genes, used by the independent R Moran's I implementation
    norm = ad.copy()
    sc.pp.normalize_total(norm, target_sum=1e4)
    sc.pp.log1p(norm)
    sc.pp.highly_variable_genes(norm, n_top_genes=min(a.n_top_genes, norm.n_vars), flavor="seurat", subset=False)
    hvg_mask = norm.var["highly_variable"].values
    Xh = norm[:, hvg_mask].X
    Xh = Xh.tocoo() if sp.issparse(Xh) else sp.coo_matrix(Xh)
    # spots x genes for simple R column access
    sio.mmwrite(out / "lognorm_hvg_spots_by_genes.mtx", Xh.tocoo().astype(np.float64))
    pd.Series(norm.var_names[hvg_mask]).to_csv(out / "hvg_genes.tsv", index=False, header=False)
    meta2 = {"n_spots": int(ad.n_obs), "n_genes": int(ad.n_vars), "n_hvg": int(hvg_mask.sum()),
             "input": str(a.input), "qc": {"n_genes": [ng_lo, ng_hi], "total_counts": [tc_lo, tc_hi], "mt_upper": mt_upper}}
    (out / "export_meta.json").write_text(json.dumps(meta2, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(meta2))

if __name__ == "__main__":
    main()
