"""Shared helpers for the single-cell (scrna) engine.

All public functions in this package are deterministic given ``--seed``: timestamps are not
written into core outputs (elapsed time goes to ``98.SupFile/timing.json`` only).
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PACKAGE_ROOT = Path(__file__).resolve().parents[2]
REPO_ROOT = Path(__file__).resolve().parents[2]

MODALITY = "scrna"

LEVELS = [
    "01.RawData",
    "02.QC",
    "03.Normalization_HVG",
    "04.Integration",
    "05.DimReduction_Clustering",
    "06.MarkerGenes",
    "07.CellAnnotation",
    "08.DifferentialExpression",
    "09.Composition",
    "10.Enrichment",
    "11.Trajectory",
    "12.CellCellCommunication",
]
CORE_LEVELS = [lv for lv in LEVELS if lv != "11.Trajectory"]

# Bilingual description of each numbered directory (used in README.md and 00.ReadMe.html).
LEVEL_META = {
    "01.RawData": (
        "输入数据与校验：记录客户提供的矩阵/元数据路径、格式、哈希与读入后的维度。",
        "Input data and validation: matrix/metadata paths, format, hashes and dimensions.",
    ),
    "02.QC": (
        "细胞与基因质控：nFeature、nCount、线粒体/核糖体比例（MAD 自适应阈值）、双细胞检测与过滤记录。",
        "Cell and gene QC: nFeature, nCount, mitochondrial/ribosomal fraction (MAD adaptive thresholds), doublet detection and filtering.",
    ),
    "03.Normalization_HVG": (
        "标准化（library-size + log1p）与高变基因（HVG）选择。",
        "Normalization (library-size + log1p) and highly variable gene (HVG) selection.",
    ),
    "04.Integration": (
        "多样本/多批次整合（Harmony）：整合前后批次混合度指标；单样本或批次完全混杂时不做整合并说明。",
        "Multi-sample/multi-batch integration (Harmony): batch mixing before/after; skipped with an explanation for single-sample or confounded designs.",
    ),
    "05.DimReduction_Clustering": (
        "PCA、邻接图、UMAP/t-SNE、Leiden 聚类、分辨率扫描与 80% 子采样稳定性。",
        "PCA, neighbor graph, UMAP/t-SNE, Leiden clustering, resolution scan and 80% subsampling stability.",
    ),
    "06.MarkerGenes": (
        "各簇 Wilcoxon 标志基因表与热图、点图、小提琴图。",
        "Per-cluster Wilcoxon marker tables with heatmap, dot plot and violin plots.",
    ),
    "07.CellAnnotation": (
        "细胞类型注释：标志基因打分法（逐细胞置信度）+ 内置参考标志表；低置信度标为未注释。",
        "Cell type annotation: marker-score method (per-cell confidence) + built-in reference marker table; low confidence is labelled Unannotated.",
    ),
    "08.DifferentialExpression": (
        "组间差异表达：有生物重复时仅用伪批量（按样本×细胞类型聚合，PyDESeq2）；无重复不做显著性检验。",
        "Between-group differential expression: pseudobulk only when biological replicates exist (sample x cell type aggregation, PyDESeq2); no tests without replicates.",
    ),
    "09.Composition": (
        "各样本×细胞类型比例；每组重复 ≥3 时用 Beta-Binomial 样本级模型检验，否则仅描述。",
        "Sample x cell type proportions; Beta-Binomial sample-level test when >=3 replicates per group, descriptive only otherwise.",
    ),
    "10.Enrichment": (
        "富集分析：伪批量差异排序的 GSEA（本地 Hallmark GMT）与差异基因 GO 过表达（本地 GMT）。",
        "Enrichment: GSEA on pseudobulk DE rankings (local Hallmark GMT) and GO over-representation of DE genes (local GMT).",
    ),
    "11.Trajectory": (
        "探索性：PAGA 连通性与扩散拟时序（仅在适合时运行，图注标“探索性”）。",
        "Exploratory: PAGA connectivity and diffusion pseudotime (only when suitable; labelled exploratory).",
    ),
    "12.CellCellCommunication": (
        "探索性：配体-受体细胞通讯。本轮依赖未验证，标 [~] 未执行，不伪造结果。",
        "Exploratory: ligand-receptor cell communication. Not executed in this round (dependency not validated), marked [~]; no fabricated output.",
    ),
}


from ..errors import OmicsFlowError, Severity


class ScrnaError(OmicsFlowError):
    """User-facing scrna error with a stable code, severity and hint."""

    def __init__(self, message: str = "", code: str = "E_SCRNA", hint: str = ""):
        super().__init__(message, code=code, severity=Severity.NEEDS_HUMAN, hint=hint)


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path: str | Path, data) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, default=_json_default) + "\n",
                    encoding="utf-8")


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(f"not JSON serialisable: {type(obj)}")


def read_json(path: str | Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def bh_adjust(pvals) -> np.ndarray:
    """Benjamini-Hochberg FDR; NaNs stay NaN."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full(arr.shape, np.nan)
    mask = np.isfinite(arr)
    if not mask.any():
        return out
    vals = arr[mask]
    order = np.argsort(vals)
    n = len(vals)
    ranked = vals[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.clip(ranked, 0.0, 1.0)
    out[mask] = res
    return out


def pkg_version(name: str) -> str | None:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def software_versions() -> dict:
    packages = [
        "scanpy", "anndata", "numpy", "scipy", "pandas", "scikit-learn", "scrublet",
        "harmonypy", "leidenalg", "igraph", "matplotlib", "pydeseq2", "gseapy", "statsmodels",
    ]
    versions = {p: pkg_version(p) for p in packages}
    versions = {k: v for k, v in versions.items() if v}
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": versions,
    }


def r_version() -> str | None:
    import subprocess
    try:
        out = subprocess.run(["Rscript", "--version"], capture_output=True, text=True, timeout=20)
        text = (out.stdout or out.stderr).strip().splitlines()
        return text[0] if text else None
    except Exception:  # noqa: BLE001
        return None


def sanitize_paths(value, base: Path | None = None):
    """Replace local absolute paths with repository-relative / basename placeholders."""
    if isinstance(value, str):
        if "/Users/" in value or "/home/" in value:
            if base is not None:
                try:
                    return str(Path(value).resolve().relative_to(base.resolve()))
                except Exception:  # noqa: BLE001
                    pass
            return Path(value).name
        return value
    if isinstance(value, dict):
        return {k: sanitize_paths(v, base) for k, v in value.items()}
    if isinstance(value, list):
        return [sanitize_paths(v, base) for v in value]
    return value


def set_seeds(seed: int) -> None:
    import random
    import os
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


def fmt_num(x, nd=4):
    try:
        return round(float(x), nd)
    except Exception:  # noqa: BLE001
        return x


def read_tsv(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")

def write_tsv_gz(df, path, *, index_label=None) -> None:
    """Write a TSV.GZ with a fixed gzip mtime (0) so repeated runs hash identically."""
    import gzip
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    kwargs = {"sep": "\t", "index": bool(index_label)}
    if index_label:
        kwargs["index_label"] = index_label
    text = df.to_csv(**kwargs)
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(text.encode("utf-8"))
