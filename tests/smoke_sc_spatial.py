"""Fast CI smoke test for the scrna and spatial CLIs (no network, no large cache).

Creates tiny synthetic AnnData inputs with known cluster/domain structure and runs both
pipelines end to end, asserting that delivery.json, figures_manifest.json and the numbered
delivery skeleton are produced. Target runtime < 5 minutes.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData


def _make_scrna(path: Path, seed: int = 7) -> None:
    rng = np.random.default_rng(seed)
    n_genes, per = 300, 100
    genes = [f"G{i}" for i in range(n_genes)]
    # 3 clusters with distinct marker blocks
    blocks = [np.arange(0, 40), np.arange(40, 80), np.arange(80, 120)]
    rows = []
    for k in range(3):
        lam = np.full(n_genes, 0.15)
        lam[blocks[k]] = 4.0
        rows.append(rng.poisson(lam, size=(per, n_genes)))
    X = np.vstack(rows).astype(np.float32)
    ad = AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame(index=[f"cell{i}" for i in range(X.shape[0])]),
                 var=pd.DataFrame(index=genes))
    ad.obs["group"] = "all"
    ad.write_h5ad(path)


def _make_spatial(path: Path, seed: int = 11) -> None:
    rng = np.random.default_rng(seed)
    side, per = 12, None
    coords, domain = [], []
    for y in range(side):
        for x in range(side):
            coords.append([x, y])
            domain.append(0 if x < 4 else (1 if x < 8 else 2))
    n = len(coords)
    n_genes = 180
    genes = [f"S{i}" for i in range(n_genes)]
    X = rng.poisson(0.4, size=(n, n_genes)).astype(np.float32)
    for j, d in enumerate(domain):
        X[j, d * 50:(d + 1) * 50] += rng.poisson(5.0, size=50)
    ad = AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame(index=[f"spot{i}" for i in range(n)]),
                 var=pd.DataFrame(index=genes))
    ad.obsm["spatial"] = np.asarray(coords, dtype=float)
    ad.write_h5ad(path)


def _run(argv: list[str], env: dict) -> None:
    t0 = time.time()
    p = subprocess.run(argv, capture_output=True, text=True, env=env)
    if p.returncode != 0:
        sys.stderr.write(p.stdout[-2000:] + "\n" + p.stderr[-4000:] + "\n")
        raise SystemExit(f"command failed ({p.returncode}): {' '.join(argv)}")
    print(f"ok {Path(argv[5]).name if len(argv) > 5 else 'run'} in {time.time() - t0:.1f}s")


def main() -> int:
    repo = Path(__file__).resolve().parents[1]
    env = dict(os.environ)
    env["PYTHONPATH"] = str(repo) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    with tempfile.TemporaryDirectory(prefix="omicsflow_smoke_") as td:
        tmp = Path(td)
        sc_in, sp_in = tmp / "sc.h5ad", tmp / "sp.h5ad"
        _make_scrna(sc_in)
        _make_spatial(sp_in)
        sc_out, sp_out = tmp / "sc_delivery", tmp / "sp_delivery"
        _run([sys.executable, "-m", "omicsflow", "scrna", "--input", str(sc_in), "--out", str(sc_out),
              "--name", "smoke_sc", "--no-tsne", "--no-enrichment", "--seed", "123"], env)
        _run([sys.executable, "-m", "omicsflow", "spatial", "--input", str(sp_in), "--out", str(sp_out),
              "--name", "smoke_sp", "--n-clusters", "3", "--seed", "123"], env)
        for label, out, modal in (("scrna", sc_out, "scrna"), ("spatial", sp_out, "spatial")):
            dj = json.loads((out / "delivery.json").read_text())
            assert dj["modality"] == modal, (label, dj.get("modality"))
            assert (out / "figures" / "figures_manifest.json").is_file(), label
            assert (out / "99.Report" / "report.html").is_file(), label
            assert (out / "98.SupFile" / "crosscheck_pack").is_dir(), label
            assert (out / "MD5.txt").is_file(), label
            assert (out / "00.ReadMe.html").is_file(), label
            print(f"ok {label}: delivery.json + figures_manifest + report + MD5 + ReadMe present")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
