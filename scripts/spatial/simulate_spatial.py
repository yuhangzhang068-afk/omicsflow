#!/usr/bin/env python3
"""Generate a deterministic synthetic spot-level spatial dataset with known domains and SVGs.

Run with the T7 environment:
    .venv-sc/bin/python scripts/spatial/simulate_spatial.py --out .cache/datasets/spatial/simulated/sp_simulated.h5ad
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=".cache/datasets/spatial/simulated/sp_simulated.h5ad")
    ap.add_argument("--truth", default="datasets/spatial/simulated_svg_truth.tsv")
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--rows", type=int, default=48)
    ap.add_argument("--cols", type=int, default=48)
    ap.add_argument("--n-genes", type=int, default=1200)
    ap.add_argument("--n-layers", type=int, default=5)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    rows, cols = args.rows, args.cols
    coords = []
    layers = []
    for r in range(rows):
        for c in range(cols):
            x = c + (0.5 if r % 2 else 0.0)
            y = r * np.sqrt(3) / 2
            coords.append((x, y))
            # wavy vertical bands -> 5 contiguous spatial domains
            score = c + 2.5 * np.sin(r / 7.0) + 1.2 * np.cos(r / 13.0)
            layers.append(min(args.n_layers - 1, max(0, int(score / (cols / args.n_layers)))))
    coords = np.asarray(coords)
    layers = np.asarray(layers)
    n_spots = len(coords)

    n_genes = args.n_genes
    genes = [f"SIM_G{i+1:04d}" for i in range(n_genes)]
    # 4 canonical markers placed at the start (for qualitative checks)
    canon = ["Prox1", "Satb2", "Mbp", "Plp1"]
    genes[: len(canon)] = canon
    log_base = rng.normal(loc=-1.5, scale=1.0, size=n_genes)
    # 16 marker-SVGs per layer + 4 shared gradient SVGs = 84 true SVGs
    svg_truth = []
    log_mu = np.tile(log_base, (n_spots, 1)).astype(np.float64)
    per_layer = 16
    idx = len(canon)
    for k in range(args.n_layers):
        for j in range(per_layer):
            g = idx + k * per_layer + j
            if g >= n_genes:
                break
            mask = layers == k
            log_mu[mask, g] += 2.6 + rng.normal(0, 0.15)
            svg_truth.append({"gene": genes[g], "kind": f"layer_{k}", "layer": k, "logfc": 2.6})
    # canonical markers: layer-specific patterns (also true SVGs)
    for j, name in enumerate(canon):
        layer_id = [2, 1, 4, 4][j]  # Prox1 layer2, Satb2 layer1, Mbp/Plp1 layer4
        mask = layers == layer_id
        log_mu[mask, j] += 3.0
        svg_truth.append({"gene": name, "kind": f"canonical_layer_{layer_id}", "layer": layer_id, "logfc": 3.0})
    # 20 gradient SVGs along x + y
    start = idx + args.n_layers * per_layer
    for j in range(20):
        g = start + j
        if g >= n_genes:
            break
        log_mu[:, g] += 1.8 * np.sin(coords[:, 0] / 8.0 + 0.18 * j) + 0.8 * np.cos(coords[:, 1] / 10.0)
        svg_truth.append({"gene": genes[g], "kind": "gradient", "layer": "all", "logfc": 1.8})

    # spot size factor (library depth variation)
    size_factor = rng.lognormal(mean=0.0, sigma=0.25, size=n_spots)
    lam = np.exp(np.clip(log_mu, -8, 8)) * size_factor[:, None]
    counts = rng.poisson(lam).astype(np.float32)
    # make most non-marker genes lowly expressed (sparse); keep enough counts for QC
    counts[:, len(canon) + args.n_layers * per_layer + 20:] *= rng.binomial(1, 0.35, size=(n_spots, max(0, n_genes - (len(canon) + args.n_layers * per_layer + 20))))
    # ensure a minimum library size per spot
    low = counts.sum(axis=1) < 800
    if low.any():
        for _ in range(2):
            extra = rng.poisson(np.exp(log_base).clip(min=0.5) * 2.0, size=(int(low.sum()), n_genes)).astype(np.float32)
            counts[low] += extra
    obs = pd.DataFrame({
        "spot": [f"S{i:05d}" for i in range(n_spots)],
        "array_row": [r for r in range(rows) for _ in range(cols)],
        "array_col": [c for _ in range(rows) for c in range(cols)],
        "in_tissue": 1,
        "layer": [f"L{k}" for k in layers],
    }, index=[f"spot_{i:05d}" for i in range(n_spots)])
    var = pd.DataFrame(index=genes)
    adata = ad.AnnData(X=sp.csr_matrix(counts), obs=obs, var=var)
    adata.obsm["spatial"] = coords
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out)
    truth_path = Path(args.truth)
    truth_path.parent.mkdir(parents=True, exist_ok=True)
    truth = pd.DataFrame(svg_truth).drop_duplicates("gene")
    truth.to_csv(truth_path, sep="\t", index=False)
    truth.to_csv(out.with_suffix(".truth_svg.tsv"), sep="\t", index=False)
    print(f"wrote {out} shape={adata.shape} svg_truth={len(truth)} layers={pd.Series(layers).value_counts().sort_index().to_dict()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())