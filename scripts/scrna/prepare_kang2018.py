#!/usr/bin/env python3
"""Build a single h5ad from the public GSE96583 (Kang et al. 2018) batch-2 PBMC files.

Inputs (public, downloaded to .cache/scrna/kang2018):
  raw/GSM2560248_2.1.mtx.gz + GSM2560248_barcodes.tsv.gz   (ctrl library)
  raw/GSM2560249_2.2.mtx.gz + GSM2560249_barcodes.tsv.gz   (stim library)
  GSE96583_batch2.genes.tsv.gz
  GSE96583_batch2.total.tsne.df.tsv.gz   (per-cell donor/stim/cell-type metadata)

Output: <out>.h5ad with raw integer counts and obs columns:
  barcode, library, donor, group (ctrl/stim), batch (donor), reference_cell_type, ref_multiplets, ref_cluster

The reference_cell_type column is the published annotation distributed with GSE96583;
it is ONLY used for external accuracy checks, never as an input to the pipeline.
Run with: .venv-sc/bin/python scripts/scrna/prepare_kang2018.py
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad


def read_mtx(path: Path) -> sp.csr_matrix:
    with gzip.open(path, "rb") as handle:
        mat = scipy.io.mmread(handle)
    return sp.csr_matrix(mat).T.tocsr()  # cells x genes


def main() -> int:
    root = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(root / ".cache" / "scrna" / "kang2018"))
    ap.add_argument("--out", default=str(root / ".cache" / "scrna" / "kang2018" / "kang2018_pbmc.h5ad"))
    args = ap.parse_args()
    base = Path(args.dir)
    raw = base / "raw"

    genes = pd.read_csv(base / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None,
                        names=["gene_id", "gene_symbol"])
    meta = pd.read_csv(base / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t", index_col=0)
    meta.index = meta.index.astype(str)

    parts = []
    obs_parts = []
    for lib, gsm, cond in (("2.1", "GSM2560248", "ctrl"), ("2.2", "GSM2560249", "stim")):
        mat_path = raw / f"{gsm}_{lib}.mtx.gz"
        bc_path = raw / f"{gsm}_barcodes.tsv.gz"
        with gzip.open(bc_path, "rt") as handle:
            barcodes = [line.strip() for line in handle if line.strip()]
        X = read_mtx(mat_path)
        if X.shape != (len(barcodes), len(genes)):
            raise SystemExit(f"{lib}: matrix {X.shape} != ({len(barcodes)}, {len(genes)})")
        lib_meta = meta[meta["stim"] == cond]
        if lib_meta.index.duplicated().any():
            raise SystemExit(f"{lib}: duplicated barcodes in metadata")
        # Metadata barcodes: in batch 2, 313 barcodes are shared between the ctrl and stim
        # libraries; the GSE96583 metadata disambiguates the stim copy by appending "1"
        # (e.g. barcode "-1" becomes "-11"). Map those explicitly and record how many.
        meta_ids = []
        missing = []
        suffixed = 0
        for b in barcodes:
            if b in lib_meta.index:
                meta_ids.append(b)
            elif (b + "1") in lib_meta.index and cond == "stim":
                meta_ids.append(b + "1")
                suffixed += 1
            else:
                missing.append(b)
        if missing:
            raise SystemExit(f"{lib}: {len(missing)} barcodes missing from metadata, e.g. {missing[:3]}")
        print(f"library {lib}: {len(barcodes)} cells, {suffixed} disambiguated with -11 metadata suffix")
        lib_meta = lib_meta.loc[meta_ids]
        lib_meta.index = [f"{lib}_{b}" for b in barcodes]
        pieces = []
        for col in ("ind", "stim", "cluster", "cell", "multiplets"):
            pieces.append(pd.Series(lib_meta[col].to_numpy(), index=lib_meta.index, name=col))
        obs = pd.concat(pieces, axis=1)
        obs.insert(0, "barcode", barcodes)
        obs.insert(1, "library", lib)
        obs_parts.append(obs)
        parts.append(X)

    X = sp.vstack(parts, format="csr").astype(np.float32)
    obs = pd.concat(obs_parts, axis=0)
    obs = obs.rename(columns={"ind": "donor", "stim": "group", "cell": "reference_cell_type",
                              "multiplets": "ref_multiplets", "cluster": "ref_cluster"})
    obs["donor"] = obs["donor"].astype(str)
    obs["batch"] = obs["donor"]  # donor is crossed with condition -> valid batch variable
    # a pseudobulk sample is one donor under one condition (16 samples, 8 donors x 2 conditions)
    obs["sample"] = obs["donor"] + "_" + obs["group"].astype(str)
    var = pd.DataFrame({"gene_ids": genes["gene_id"].astype(str).to_numpy()},
                       index=pd.Index(genes["gene_symbol"].astype(str).to_numpy()))
    var.index = var.index.astype(str)
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.var_names_make_unique()
    adata.obs_names = obs.index.astype(str)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out, compression="gzip")
    print(f"wrote {out} shape={adata.shape} size_mb={out.stat().st_size / 1e6:.1f}")
    print(adata.obs["group"].value_counts().to_dict())
    print(pd.crosstab(adata.obs["donor"], adata.obs["group"]).to_dict())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
