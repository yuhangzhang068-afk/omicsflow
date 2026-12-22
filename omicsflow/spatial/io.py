"""I/O helpers for OmicsFlow spatial transcriptomics (Visium spot level + h5ad)."""
from __future__ import annotations

import csv
import gzip
import json
import os
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData

from ..errors import OmicsFlowError


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _read_tsv(path: Path) -> pd.DataFrame:
    with _open_text(path) as handle:
        return pd.read_csv(handle, sep="\t", header=None)


def _is_integer_like(x) -> bool:
    if sp.issparse(x):
        data = x.data
    else:
        data = np.asarray(x).ravel()
    if data.size == 0:
        return True
    sample = data[: min(data.size, 200000)]
    return bool(np.all(np.abs(sample - np.round(sample)) < 1e-6) and np.nanmin(sample) >= 0)


def _to_csr(x) -> sp.csr_matrix:
    if sp.issparse(x):
        return x.tocsr().astype(np.float64 if False else x.dtype)
    return sp.csr_matrix(np.asarray(x))


def _ensure_unique_var_names(adata: AnnData) -> None:
    names = pd.Index([str(v) for v in adata.var_names])
    if not names.is_unique:
        counts: dict[str, int] = {}
        new = []
        for name in names:
            counts[name] = counts.get(name, 0) + 1
            new.append(name if counts[name] == 1 else f"{name}-{counts[name]}")
        adata.var_names = pd.Index(new)


def _read_visium_outs(path: Path) -> AnnData:
    """Read 10x Visium outs directory using scanpy, with a minimal fallback."""
    import scanpy as sc

    try:
        adata = sc.read_visium(path)
        adata.var_names_make_unique()
        if "spatial" not in adata.obsm:
            raise ValueError("scanpy.read_visium returned no obsm['spatial']")
        return adata
    except Exception as exc:  # fallback for minimal outs without images
        matrix_dir = path / "filtered_feature_bc_matrix"
        if not matrix_dir.is_dir():
            matrix_dir = path
        mtx = None
        for cand in ("matrix.mtx.gz", "matrix.mtx"):
            if (matrix_dir / cand).is_file():
                mtx = matrix_dir / cand
                break
        if mtx is None:
            raise OmicsFlowError(
                f"无法从 {path} 读取 Visium 矩阵：{exc}", code="E_SPATIAL_INPUT", severity="recoverable"
            ) from exc
        X = sc.read_mtx(mtx).X.T.tocsr()
        features = None
        for cand in ("features.tsv.gz", "features.tsv", "genes.tsv"):
            if (matrix_dir / cand).is_file():
                features = _read_tsv(matrix_dir / cand)
                break
        barcodes = None
        for cand in ("barcodes.tsv.gz", "barcodes.tsv"):
            if (matrix_dir / cand).is_file():
                with _open_text(matrix_dir / cand) as handle:
                    barcodes = [line.strip() for line in handle if line.strip()]
                break
        if features is None or barcodes is None:
            raise OmicsFlowError(f"Visium 目录缺少 features/barcodes：{path}", code="E_SPATIAL_INPUT", severity="recoverable")
        genes = features.iloc[:, 1].astype(str).tolist() if features.shape[1] > 1 else features.iloc[:, 0].astype(str).tolist()
        if X.shape != (len(barcodes), len(genes)):
            raise OmicsFlowError(
                f"Visium 矩阵维度不匹配：X={X.shape}, barcodes={len(barcodes)}, genes={len(genes)}",
                code="E_SPATIAL_INPUT", severity="recoverable",
            )
        adata = AnnData(X=X, obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
        positions = None
        for cand in ("tissue_positions.csv", "tissue_positions_list.csv", "tissue_positions.parquet"):
            if (path / "spatial" / cand).is_file():
                if cand.endswith(".parquet"):
                    positions = pd.read_parquet(path / "spatial" / cand)
                    positions.index = positions.iloc[:, 0].astype(str)
                else:
                    positions = pd.read_csv(path / "spatial" / cand, header=None)
                    # headerless 10x file: barcode,in_tissue,array_row,array_col,pxl_row,pxl_col
                    if str(positions.iloc[0, 1]) not in {"0", "1", "0.0", "1.0"}:
                        positions = pd.read_csv(path / "spatial" / cand)
                    positions.index = positions.iloc[:, 0].astype(str)
                break
        if positions is not None:
            col_names = list(positions.columns)
            # normalize known column names
            if "barcode" in col_names:
                positions = positions.set_index("barcode")
            cols = list(positions.columns)
            in_tissue = None
            for c in ("in_tissue",):
                if c in cols:
                    in_tissue = positions[c].astype(int).values
            coords = None
            if "pxl_col_in_fullres" in cols and "pxl_row_in_fullres" in cols:
                coords = positions[["pxl_col_in_fullres", "pxl_row_in_fullres"]].values.astype(float)
            elif "pxl_col" in cols and "pxl_row" in cols:
                coords = positions[["pxl_col", "pxl_row"]].values.astype(float)
            elif positions.shape[1] >= 6:
                coords = positions.iloc[:, [5, 4]].values.astype(float)
            adata.obs = pd.DataFrame(index=barcodes)
            if in_tissue is not None:
                adata.obs["in_tissue"] = in_tissue
            if coords is not None and positions.shape[0] == len(barcodes):
                adata.obsm["spatial"] = coords
            else:
                # positions may contain all barcodes including outside-tissue; align by index
                pos = positions.reindex(barcodes)
                if coords is not None:
                    adata.obsm["spatial"] = pos.iloc[:, [5, 4]].values.astype(float) if positions.shape[1] >= 6 else np.zeros((len(barcodes), 2))
        if "spatial" not in adata.obsm:
            raise OmicsFlowError(f"Visium 目录缺少 spatial 坐标：{path}", code="E_SPATIAL_INPUT", severity="recoverable")
        adata.var_names_make_unique()
        return adata


def load_spatial(
    input_path: str | Path,
    annotations: str | Path | None = None,
    subsample: int | None = None,
    seed: int = 123,
) -> tuple[AnnData, dict[str, Any]]:
    """Load spatial data into an AnnData with raw counts in ``X`` and coords in ``obsm['spatial']``."""
    path = Path(input_path)
    if not path.exists():
        raise OmicsFlowError(f"空间输入不存在：{path}", code="E_SPATIAL_INPUT", severity="recoverable")
    meta: dict[str, Any] = {"input_path": str(path), "input_format": "unknown", "input_name": path.name}
    if path.is_dir():
        files = []
        for root, _dirs, names in os.walk(path):
            for n in sorted(names):
                p = Path(root) / n
                files.append((str(p.relative_to(path)), p.stat().st_size))
        meta["input_format"] = "visium_outs" if (path / "spatial").is_dir() or (path / "filtered_feature_bc_matrix").exists() else "directory"
        meta["input_files"] = [{"name": n, "bytes": b} for n, b in files[:80]]
        meta["input_bytes"] = sum(b for _, b in files)
        adata = _read_visium_outs(path)
    elif path.suffix.lower() == ".h5ad":
        meta["input_format"] = "h5ad"
        meta["input_bytes"] = path.stat().st_size
        meta["input_files"] = [{"name": path.name, "bytes": path.stat().st_size}]
        adata = ad.read_h5ad(path)
        _ensure_unique_var_names(adata)
        # prefer explicit counts layer / raw / X if integer counts
        if "counts" in adata.layers:
            adata.X = _to_csr(adata.layers["counts"]).copy()
            meta["counts_source"] = "layers['counts']"
        elif adata.raw is not None and _is_integer_like(adata.raw.X):
            raw = adata.raw.to_adata()
            raw.var_names = raw.var_names.astype(str)
            _ensure_unique_var_names(raw)
            # preserve obs/obsm from main object
            new = AnnData(X=_to_csr(raw.X), obs=adata.obs.copy(), var=raw.var.copy())
            new.obsm = {k: np.asarray(v) for k, v in adata.obsm.items()}
            new.uns = adata.uns
            adata = new
            meta["counts_source"] = "raw.X"
        elif _is_integer_like(adata.X):
            adata.X = _to_csr(adata.X).copy()
            meta["counts_source"] = "X (integer-like)"
        else:
            meta["counts_source"] = "X (non-integer; treated as counts)"
        if "spatial" not in adata.obsm:
            if "spatial_coords" in adata.obsm:
                adata.obsm["spatial"] = adata.obsm["spatial_coords"]
            else:
                raise OmicsFlowError("h5ad 缺少 obsm['spatial'] 空间坐标", code="E_SPATIAL_INPUT", severity="recoverable")
    else:
        raise OmicsFlowError(
            f"不支持的 spatial 输入格式：{path.name}（支持 Visium outs 目录或带 obsm['spatial'] 的 .h5ad）",
            code="E_SPATIAL_INPUT", severity="recoverable",
        )

    if "spatial" not in adata.obsm:
        raise OmicsFlowError("输入没有空间坐标（obsm['spatial']）", code="E_SPATIAL_INPUT", severity="recoverable")
    coords = np.asarray(adata.obsm["spatial"], dtype=float)
    if coords.ndim != 2 or coords.shape[1] < 2 or coords.shape[0] != adata.n_obs:
        raise OmicsFlowError("空间坐标形状无效（需 n_spots × 2）", code="E_SPATIAL_INPUT", severity="recoverable")
    adata.obsm["spatial"] = coords[:, :2]

    # standardize obs fields
    adata.obs["spot"] = adata.obs_names.astype(str)
    if "in_tissue" not in adata.obs.columns:
        adata.obs["in_tissue"] = 1
    else:
        adata.obs["in_tissue"] = pd.to_numeric(adata.obs["in_tissue"], errors="coerce").fillna(0).astype(int)

    # annotations (layer / domain truth)
    if annotations:
        ap = Path(annotations)
        if not ap.is_file():
            raise OmicsFlowError(f"标注文件不存在：{ap}", code="E_SPATIAL_ANNOT", severity="recoverable")
        sep = "\t" if ap.suffix.lower() in {".tsv", ".txt"} else ","
        ann = pd.read_csv(ap, sep=sep, dtype=str)
        barcode_col = next((c for c in ann.columns if c.lower() in {"barcode", "spot", "cell", "spot_id"}), ann.columns[0])
        label_col = next((c for c in ann.columns if c != barcode_col and c.lower() in {"label", "layer", "layer_guess", "layer_guess_reordered", "cluster", "domain", "annotation"}), ann.columns[1] if ann.shape[1] > 1 else None)
        if label_col is None:
            raise OmicsFlowError("标注文件缺少标签列", code="E_SPATIAL_ANNOT", severity="recoverable")
        mapping = dict(zip(ann[barcode_col].astype(str), ann[label_col].astype(str)))
        adata.obs["layer"] = adata.obs_names.astype(str).map(mapping)
        meta["annotations"] = str(ap)
        meta["annotations_matched"] = int(adata.obs["layer"].notna().sum())
        meta["annotations_labels"] = int(adata.obs["layer"].nunique(dropna=True))
    elif "layer" in adata.obs.columns:
        meta["annotations"] = "obs['layer'] already present"
        meta["annotations_matched"] = int(adata.obs["layer"].notna().sum())
        meta["annotations_labels"] = int(adata.obs["layer"].nunique(dropna=True))

    # subsample before QC (documented)
    if subsample is not None and int(subsample) < adata.n_obs:
        rng = np.random.default_rng(int(seed))
        keep = np.sort(rng.choice(adata.n_obs, size=int(subsample), replace=False))
        adata = adata[keep].copy()
        meta["subsampled_to"] = int(subsample)
        meta["subsample_seed"] = int(seed)

    # ensure counts sparse float
    adata.X = _to_csr(adata.X)
    if not adata.var_names.is_unique:
        _ensure_unique_var_names(adata)
    # drop empty genes/spots
    adata = adata[:, np.asarray(adata.X.sum(axis=0)).ravel() > 0].copy()
    meta["n_spots_input"] = int(adata.n_obs)
    meta["n_genes_input"] = int(adata.n_vars)
    return adata, meta


def write_annotations_template(path: str | Path, adata: AnnData) -> None:
    pd.DataFrame({"spot": adata.obs_names.astype(str)}).to_csv(path, sep="\t", index=False)


def read_visium_scalefactors(path: Path) -> dict:
    f = Path(path) / "spatial" / "scalefactors_json.json"
    if f.is_file():
        try:
            return json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            return {}
    return {}