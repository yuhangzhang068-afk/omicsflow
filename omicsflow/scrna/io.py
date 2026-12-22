"""Input layer: read 10x mtx/h5, h5ad and optional observations tables.

Supported inputs (docs/SC_SPATIAL_RULES.md §0):
  * 10x directory with matrix.mtx(.gz), features.tsv(.gz)/genes.tsv, barcodes.tsv(.gz)
  * 10x HDF5 (.h5)
  * AnnData (.h5ad)
  * loom (.loom)

``--observations`` may be either cell-level (has a ``barcode``/``cell`` column) or sample-level
(with ``sample`` and optional ``path``/``matrix_dir`` columns for multi-sample matrices).
Everything that is inferred (sample/group/batch columns, species) is recorded in ``info``.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from .common import ScrnaError, sha256_file


def _read_10x_mtx_dir(path: Path) -> tuple[sp.csr_matrix, list[str], list[str], list[str]]:
    matrix_candidates = ["matrix.mtx.gz", "matrix.mtx"]
    feature_candidates = ["features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"]
    barcode_candidates = ["barcodes.tsv.gz", "barcodes.tsv"]

    def pick(names):
        for name in names:
            candidate = path / name
            if candidate.is_file():
                return candidate
        return None

    mpath = pick(matrix_candidates)
    fpath = pick(feature_candidates)
    bpath = pick(barcode_candidates)
    missing = [n for n, p in (("matrix.mtx(.gz)", mpath), ("features.tsv/genes.tsv", fpath),
                              ("barcodes.tsv(.gz)", bpath)) if p is None]
    if missing:
        raise ScrnaError(
            f"10x 目录缺少文件：{', '.join(missing)}（目录：{path.name}）",
            code="E_SCRNA_INPUT",
            hint="请确认是 10x CellRanger filtered_feature_bc_matrix 目录（matrix/features/barcodes）",
        )

    def opener(p: Path):
        return gzip.open(p, "rb") if p.suffix == ".gz" else p.open("rb")

    with opener(mpath) as handle:
        try:
            mat = scipy.io.mmread(handle)
        except Exception as exc:  # noqa: BLE001
            raise ScrnaError(f"无法读取矩阵文件 {mpath.name}：{exc}", code="E_SCRNA_INPUT") from exc
    X = sp.csr_matrix(mat).T.tocsr().astype(np.float32)  # genes x cells -> cells x genes
    with opener(fpath) as handle:
        rows = [line.decode("utf-8").rstrip("\n").split("\t") for line in handle if line.strip()]
    with opener(bpath) as handle:
        barcodes = [line.decode("utf-8").strip() for line in handle if line.strip()]
    if len(rows) != X.shape[1]:
        raise ScrnaError(
            f"特征数（{len(rows)}）与矩阵基因数（{X.shape[1]}）不一致",
            code="E_SCRNA_INPUT", hint="检查 features.tsv/genes.tsv 是否与 matrix.mtx 来自同一次输出",
        )
    if len(barcodes) != X.shape[0]:
        raise ScrnaError(
            f"barcode 数（{len(barcodes)}）与矩阵细胞数（{X.shape[0]}）不一致",
            code="E_SCRNA_INPUT", hint="检查 barcodes.tsv 是否与 matrix.mtx 来自同一次输出",
        )
    gene_ids = [row[0] for row in rows]
    gene_names = [row[1] if len(row) > 1 and row[1] else row[0] for row in rows]
    return X, gene_ids, gene_names, barcodes


def _read_10x_h5(path: Path):
    import scanpy as sc
    try:
        adata = sc.read_10x_h5(str(path))
    except Exception as exc:  # noqa: BLE001
        raise ScrnaError(f"无法读取 10x h5 文件 {path.name}：{exc}", code="E_SCRNA_INPUT") from exc
    adata.var_names_make_unique()
    return adata


def _read_h5ad(path: Path):
    import anndata as ad
    try:
        adata = ad.read_h5ad(path)
    except Exception as exc:  # noqa: BLE001
        raise ScrnaError(f"无法读取 h5ad 文件 {path.name}：{exc}", code="E_SCRNA_INPUT") from exc
    adata.var_names_make_unique()
    return adata


def _read_loom(path: Path):
    import scanpy as sc
    try:
        adata = sc.read_loom(str(path), sparse=True)
    except Exception as exc:  # noqa: BLE001
        raise ScrnaError(f"无法读取 loom 文件 {path.name}：{exc}", code="E_SCRNA_INPUT") from exc
    adata.var_names_make_unique()
    return adata


def _pick_column(columns, patterns: list[str]) -> str | None:
    lower = {c.lower(): c for c in columns}
    for pat in patterns:
        if pat in lower:
            return lower[pat]
    for c in columns:
        for pat in patterns:
            if pat in c.lower():
                return c
    return None


def _read_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if df.columns.size and df.columns[0].lower().startswith("unnamed"):
        df = df.drop(columns=df.columns[0])
    return df


def _load_single(path: Path):
    if path.is_dir():
        files = {p.name for p in path.iterdir()}
        if any(n in files for n in ("matrix.mtx", "matrix.mtx.gz")):
            X, gene_ids, gene_names, barcodes = _read_10x_mtx_dir(path)
            import anndata as ad
            adata = ad.AnnData(X=X)
            adata.obs_names = pd.Index(barcodes).astype(str)
            adata.var_names = pd.Index(gene_names).astype(str)
            adata.var["gene_ids"] = gene_ids
            adata.var_names_make_unique()
            return adata
        # Visium-style or unsupported directory
        raise ScrnaError(
            f"目录 {path.name} 不是 10x mtx 目录（缺 matrix.mtx）；仅支持 10x mtx/h5/h5ad/loom",
            code="E_SCRNA_INPUT",
        )
    suffix = path.suffix.lower()
    if suffix in (".h5ad",):
        return _read_h5ad(path)
    if suffix in (".h5", ".hdf5"):
        return _read_10x_h5(path)
    if suffix in (".loom",):
        return _read_loom(path)
    if suffix in (".mtx", ".gz"):
        # a single mtx is not enough without features/barcodes
        raise ScrnaError(
            f"单独的文件 {path.name} 不足以读入：需要 10x 目录（matrix+features+barcodes）或 h5/h5ad/loom",
            code="E_SCRNA_INPUT",
        )
    raise ScrnaError(f"不支持的输入格式：{path}", code="E_SCRNA_INPUT",
                     hint="支持 10x mtx 目录、10x .h5、.h5ad、.loom")


def validate_matrix(adata) -> None:
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ScrnaError("输入矩阵为空（没有细胞或没有基因）", code="E_SCRNA_INPUT")
    X = adata.X
    if sp.issparse(X):
        data = X.data
    else:
        data = np.asarray(X).ravel()
    if data.size == 0:
        raise ScrnaError("输入矩阵没有任何非零计数", code="E_SCRNA_INPUT")
    if not np.isfinite(data).all():
        raise ScrnaError("输入矩阵包含 NaN/inf", code="E_SCRNA_INPUT", hint="请检查上游定量输出")
    if data.min() < 0:
        raise ScrnaError("输入矩阵包含负值；单细胞计数矩阵应为非负整数", code="E_SCRNA_INPUT")
    if not np.allclose(data, np.round(data)):
        raise ScrnaError("输入矩阵不是整数计数矩阵", code="E_SCRNA_INPUT",
                         hint="上游 FASTQ→矩阵不在本流程范围内，请提供原始整数计数")


def load_input(
    input_path: str | Path,
    observations: str | Path | None = None,
    group_column: str | None = None,
    sample_column: str | None = None,
    batch_column: str | None = None,
    seed: int = 123,
    subsample: int | None = None,
    organism: str = "human",
) -> tuple["object", dict]:
    """Read the input matrix and annotation columns; return (adata, info)."""
    import anndata as ad

    path = Path(input_path)
    if not path.exists():
        raise ScrnaError(f"输入路径不存在：{input_path}", code="E_SCRNA_INPUT")

    obs_table: pd.DataFrame | None = None
    info: dict = {"input": str(input_path), "input_format": None, "files": [], "subsample": None}
    paths_to_hash: list[Path] = []

    if observations is not None:
        obs_path = Path(observations)
        if not obs_path.is_file():
            raise ScrnaError(f"observations 文件不存在：{observations}", code="E_SCRNA_DESIGN")
        obs_table = _read_table(obs_path)
        paths_to_hash.append(obs_path)

    # Case A: observations is a sample manifest with per-sample matrix paths
    if obs_table is not None and "sample" in obs_table.columns and any(
        col in obs_table.columns for col in ("path", "matrix_dir", "input", "file", "h5")
    ):
        path_col = next(col for col in ("path", "matrix_dir", "input", "file", "h5") if col in obs_table.columns)
        parts = []
        for i, row in obs_table.iterrows():
            sub_path = Path(str(row[path_col]))
            if not sub_path.is_absolute():
                sub_path = (Path(observations).parent / sub_path).resolve()
            sub = _load_single(sub_path)
            sub.obs["sample"] = str(row["sample"])
            if "group" in obs_table.columns:
                sub.obs["group"] = str(row.get("group", "NA"))
            if "batch" in obs_table.columns:
                sub.obs["batch"] = str(row.get("batch", "NA"))
            sub.obs_names = [f"{row['sample']}_{bc}" for bc in sub.obs_names]
            parts.append(sub)
            paths_to_hash.append(sub_path)
        adata = ad.concat(parts, join="outer", merge="same")
        adata.obs_names_make_unique()
        info["input_format"] = "multi_10x_manifest"
    else:
        adata = _load_single(path)
        if path.is_dir():
            info["input_format"] = "10x_mtx_dir"
            for name in ("matrix.mtx.gz", "matrix.mtx", "features.tsv.gz", "features.tsv",
                         "genes.tsv.gz", "genes.tsv", "barcodes.tsv.gz", "barcodes.tsv"):
                candidate = path / name
                if candidate.is_file():
                    paths_to_hash.append(candidate)
        else:
            info["input_format"] = path.suffix.lower().lstrip(".")
            paths_to_hash.append(path)

        if obs_table is not None:
            # cell-level observations keyed by barcode/cell
            key_col = None
            for col in ("barcode", "cell", "cell_id", "obs_name", "barcodes"):
                if col in obs_table.columns:
                    key_col = col
                    break
            if key_col is not None:
                obs_table = obs_table.drop_duplicates(subset=[key_col]).set_index(key_col)
                # try exact match first, then with/without sample prefix
                obs_index = pd.Index(adata.obs_names.astype(str))
                if not obs_index.isin(obs_table.index).any() and "barcode" in adata.obs.columns:
                    obs_index = pd.Index(adata.obs["barcode"].astype(str))
                aligned = obs_table.reindex(obs_index)
                matched = int(aligned.index.isin(obs_table.index).sum())
                if matched == 0:
                    raise ScrnaError(
                        "observations 文件中的 barcode/cell 与矩阵 barcode 完全不匹配",
                        code="E_SCRNA_DESIGN",
                        hint="确认 barcode 列与矩阵 barcodes 一致；多样本时请使用 sample+path 清单或带 obs 的 h5ad",
                    )
                for col in aligned.columns:
                    if col in ("sample", "group", "batch", "donor", "condition"):
                        adata.obs[col] = aligned[col].astype(str).to_numpy()
                info["obs_matched"] = matched
            else:
                # sample-level metadata for a single-sample input
                if "sample" not in obs_table.columns:
                    raise ScrnaError(
                        "observations 文件必须包含 barcode/cell（逐细胞）或 sample（逐样本）列",
                        code="E_SCRNA_DESIGN",
                    )
                first = obs_table.iloc[0]
                adata.obs["sample"] = str(first["sample"])
                for col in ("group", "batch", "condition", "donor"):
                    if col in obs_table.columns:
                        adata.obs[col] = str(first.get(col, "NA"))

    validate_matrix(adata)
    # Ensure a raw-count copy and string obs columns
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()
    adata.obs_names = adata.obs_names.astype(str)
    for col in adata.obs.columns:
        if adata.obs[col].dtype.name in ("object", "string", "category"):
            adata.obs[col] = adata.obs[col].astype(str)

    # Discover design columns from obs (h5ad with embedded metadata)
    obs_cols = list(adata.obs.columns)
    sample_col = sample_column or _pick_column(obs_cols, ["sample", "donor", "patient", "subject", "orig.ident", "individual"])
    group_col = group_column or _pick_column(obs_cols, ["group", "condition", "stim", "treatment", "cluster_condition", "genotype", "status"])
    batch_col = batch_column or _pick_column(obs_cols, ["batch", "library", "lane", "run", "plate", "donor"])
    if batch_col == group_col:
        batch_col = None
    info["obs_columns"] = obs_cols
    info["sample_column"] = sample_col
    info["group_column"] = group_col
    info["batch_column"] = batch_col

    # Fallbacks
    if "sample" not in adata.obs.columns:
        if sample_col and sample_col in adata.obs.columns:
            adata.obs["sample"] = adata.obs[sample_col].astype(str)
        else:
            adata.obs["sample"] = "sample1"
            if sample_col in (None, "sample"):
                sample_col = "sample"
    if group_col is not None and group_col not in adata.obs.columns:
        group_col = None
    if batch_col is not None and batch_col not in adata.obs.columns:
        batch_col = None

    # Multi-sample 10x dir with no sample metadata: single sample
    info["n_samples"] = int(adata.obs["sample"].nunique())
    info["n_groups"] = int(adata.obs[group_col].nunique()) if group_col else 0
    info["n_batches"] = int(adata.obs[batch_col].nunique()) if batch_col else 0

    # Optional subsample before QC (fixed seed), recorded in info/report
    if subsample is not None and subsample > 0 and adata.n_obs > subsample:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(adata.n_obs, size=int(subsample), replace=False))
        adata = adata[idx].copy()
        info["subsample"] = {"requested": int(subsample), "used": int(adata.n_obs), "seed": int(seed)}
    info["n_cells_input"] = int(adata.n_obs)
    info["n_genes_input"] = int(adata.n_vars)
    info["files"] = [
        {"path": str(p.name), "sha256": sha256_file(p)} for p in paths_to_hash if p.is_file()
    ]
    info["organism"] = organism
    return adata, info