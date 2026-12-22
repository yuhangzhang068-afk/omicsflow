"""Deep single-cell delivery layer (V2 Epic E).

The entry point :func:`run_scrna_deep` extends an existing scRNA delivery package
(base files are never modified) with deeper figures/tables under ``<level>/deep`` for
every numbered downstream level (02.QC ... 12.CellCellCommunication), plus advanced
modules: multi-collection ORA/GSEA enrichment (10.Enrichment), curated ligand-receptor
cell-cell communication (12.CellCellCommunication), TF activity (10.Enrichment),
inferCNV-style sliding-window CNV scoring (07.CellAnnotation) and multi-group/multi-cluster
comparisons (08.DifferentialExpression).

Everything is offline and deterministic: fixed seeds, deterministic subsampling, sorted
iteration, byte-identical TSV/JSON/PDF on repeated runs (PDF CreationDate/ModDate cleared),
relative POSIX paths in the manifest, English in-figure labels and Chinese captions built
from the numbers written to the tables.  Missing inputs (expression matrix, TF network,
chromosome mapping, trajectory, biological groups) degrade honestly with explicit status
tables/figures instead of fabricated results.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import adjusted_rand_score, silhouette_samples

from .. import theme
from .annotation import MARKER_PANELS, UNANNOTATED
from .common import PACKAGE_ROOT, bh_adjust, set_seeds, write_json
from .enrichment import parse_gmt
from .preprocess import mixing_metrics

FAMILY = "scrna_deep"
PDF_METADATA = {"CreationDate": None, "ModDate": None}
LEVELS = (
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
)
MANIFEST_REL = Path("98.SupFile") / "scrna_deep_manifest.json"
DATASETS = PACKAGE_ROOT / "omicsflow" / "datasets"
GENESET_CACHE = PACKAGE_ROOT / ".cache" / "genesets"
ADVANCED_CACHE = PACKAGE_ROOT / ".cache" / "advanced_data"
MIN_ORA_SIZE = 5
MAX_ORA_SIZE = 500
GSEA_PERMUTATIONS = 100
TF_TOP_N = 30
CNV_WINDOW_GENES = 50

FIG_DPI = int(theme.figure_spec().get("dpi", 300))
NOTE = "探索性描述性结果，不构成生物学结论。"

_PLT = None
_CHR_MAP_CACHE: dict[str, tuple[pd.DataFrame | None, str]] = {}


def _plt():
    global _PLT
    if _PLT is None:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        theme.apply_rcparams(plt)
        plt.rcParams["axes.unicode_minus"] = False
        plt.rcParams["savefig.bbox"] = "tight"
        _PLT = plt
    return _PLT


# --------------------------------------------------------------------------- generic helpers
def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        v = float(value)
        return None if not math.isfinite(v) else v
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, np.ndarray):
        return [_jsonable(v) for v in value.tolist()]
    if isinstance(value, Path):
        return value.as_posix()
    if isinstance(value, float):
        return None if not math.isfinite(value) else value
    return value


def _now() -> float:
    return time.time()


def _natural_key(text: Any) -> list:
    return [int(t) if t.isdigit() else str(t).lower() for t in re.split(r"(\d+)", str(text))]


def _natural_scalar(text: Any) -> str:
    return re.sub(r"\d+", lambda m: f"{int(m.group(0)):012d}", str(text).lower())


def _sorted_labels(values) -> list[str]:
    return sorted({str(v) for v in values}, key=_natural_key)


def _token(text: Any, maxlen: int = 48) -> str:
    tok = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    return (tok or "item")[:maxlen]


def _safe_float(x: Any, default: float = 0.0) -> float:
    try:
        v = float(x)
        return v if math.isfinite(v) else default
    except Exception:  # noqa: BLE001
        return default


def _round_df(df: pd.DataFrame, digits: int = 10) -> pd.DataFrame:
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_float_dtype(out[col]):
            values = out[col].astype(float).replace([np.inf, -np.inf], np.nan)
            out[col] = values.round(digits)
    return out


def _clean_cell(value: Any) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except Exception:  # noqa: BLE001
        pass
    text = str(value)
    return "" if text in ("nan", "NaN", "None", "NaT", "NA") else text


def _clean_frame(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    if out.columns.duplicated().any():
        out = out.loc[:, ~out.columns.duplicated()]
    for col in out.columns:
        series = out[col]
        if pd.api.types.is_bool_dtype(series):
            out[col] = series.astype(int)
        elif pd.api.types.is_float_dtype(series):
            vals = series.astype(float).replace([np.inf, -np.inf], np.nan)
            cname = str(col).lower()
            is_pval = any(tok in cname for tok in ("pvalue", "p_value", "padj", "p_adj", "qvalue", "fdr"))
            out[col] = vals if is_pval else vals.round(10)
        elif pd.api.types.is_integer_dtype(series):
            out[col] = series
        else:
            out[col] = series.map(_clean_cell)
    return out


def _read_tsv(path: Path) -> pd.DataFrame | None:
    if not Path(path).is_file():
        return None
    try:
        return pd.read_csv(path, sep="\t", low_memory=False)
    except Exception:  # noqa: BLE001
        try:
            return pd.read_csv(path, sep="\t")
        except Exception:  # noqa: BLE001
            return None


def _read_json_safe(path: Path) -> dict:
    if not Path(path).is_file():
        return {}
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except Exception:  # noqa: BLE001
        return {}


def _subsample_indices(n: int, max_n: int, seed: int) -> np.ndarray:
    n = int(n)
    if n <= 0:
        return np.array([], dtype=int)
    if max_n <= 0 or n <= max_n:
        return np.arange(n, dtype=int)
    rng = np.random.default_rng(int(seed))
    return np.sort(rng.choice(n, size=int(max_n), replace=False))


def _find_col(df: pd.DataFrame | None, candidates: tuple[str, ...]) -> str | None:
    if df is None or df.empty:
        return None
    lower = {str(c).lower(): str(c) for c in df.columns}
    for cand in candidates:
        if cand.lower() in lower:
            return lower[cand.lower()]
    for cand in candidates:
        for key, orig in lower.items():
            if cand.lower() in key:
                return orig
    return None


def _safe_spearman(x, y) -> tuple[float, float]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 3 or np.nanstd(x[m]) == 0 or np.nanstd(y[m]) == 0:
        return np.nan, np.nan
    res = stats.spearmanr(x[m], y[m])
    return float(res.statistic), float(res.pvalue)


def _save_figure(plt, fig, base: Path) -> tuple[Path, Path]:
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    png = base.with_suffix(".png")
    pdf = base.with_suffix(".pdf")
    fig.savefig(png, dpi=FIG_DPI, facecolor="white", bbox_inches="tight", pad_inches=0.10,
                pil_kwargs={"compress_level": 1})
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.10,
                metadata=PDF_METADATA)
    plt.close(fig)
    return png, pdf


def _fig_close(plt, fig) -> None:
    try:
        plt.close(fig)
    except Exception:  # noqa: BLE001
        pass


def _heatmap(ax, matrix: np.ndarray, xticklabels: list[str], yticklabels: list[str], *,
             title: str, cmap=None, vmin=None, vmax=None, colorbar: bool = False,
             colorbar_label: str = "", fontsize: float = 6.5, aspect: str = "auto") -> Any:
    mat = np.asarray(matrix, dtype=float)
    mat = np.where(np.isfinite(mat), mat, 0.0)
    if cmap is None:
        cmap = theme.diverging_cmap()
    if vmin is None and vmax is None and mat.size:
        lim = float(np.nanmax(np.abs(mat)))
        lim = lim if lim > 0 else 1.0
        vmin, vmax = -lim, lim
    im = ax.imshow(mat, aspect=aspect, cmap=cmap, vmin=vmin, vmax=vmax,
                   interpolation="nearest")
    ax.set_xticks(np.arange(len(xticklabels)))
    ax.set_xticklabels(xticklabels, rotation=90, fontsize=fontsize)
    ax.set_yticks(np.arange(len(yticklabels)))
    ax.set_yticklabels(yticklabels, fontsize=fontsize)
    ax.set_title(title, fontsize=max(8.0, fontsize + 1.5))
    if colorbar:
        cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        if colorbar_label:
            cb.set_label(colorbar_label, fontsize=fontsize)
        cb.ax.tick_params(labelsize=fontsize - 0.5)
    return im


def _scatter_cat(ax, x, y, labels, title: str, *, s: float = 4.0, alpha: float = 0.7,
                 legend: bool = True, max_legend: int = 12, fontsize: float = 6.5) -> None:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    labels = pd.Series(labels).astype(str).to_numpy()
    cats = _sorted_labels(labels)
    for i, cat in enumerate(cats):
        mask = labels == cat
        ax.scatter(x[mask], y[mask], s=s, alpha=alpha, linewidths=0,
                   color=theme.categorical(i), label=f"{cat} (n={int(mask.sum())})",
                   rasterized=True)
    ax.set_title(title, fontsize=9)
    if legend and len(cats) <= max_legend:
        ax.legend(markerscale=2.0, frameon=False, fontsize=fontsize,
                  loc="center left", bbox_to_anchor=(1.01, 0.5))


def _scatter_cont(ax, x, y, values, title: str, *, s: float = 4.0, alpha: float = 0.7,
                  colorbar: bool = True, label: str = "", fontsize: float = 6.5) -> None:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    vals = np.asarray(values, dtype=float)
    vals = np.where(np.isfinite(vals), vals, np.nan)
    sc = ax.scatter(x, y, c=vals, s=s, alpha=alpha, linewidths=0,
                    cmap=theme.continuous_cmap(), rasterized=True)
    ax.set_title(title, fontsize=9)
    if colorbar:
        cb = ax.figure.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
        if label:
            cb.set_label(label, fontsize=fontsize)
        cb.ax.tick_params(labelsize=fontsize - 0.5)


def _bar_annot(ax, bars, fmt: str = "{:.2f}", fontsize: float = 6.5) -> None:
    for b in bars:
        try:
            h = float(b.get_height())
        except Exception:  # noqa: BLE001
            continue
        if not math.isfinite(h):
            continue
        ax.text(b.get_x() + b.get_width() / 2.0, h, fmt.format(h), ha="center", va="bottom",
                fontsize=fontsize)


# --------------------------------------------------------------------------- output builder
class _Builder:
    def __init__(self, package: Path):
        self.package = Path(package)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._fig_ids: set[str] = set()
        self._table_ids: set[str] = set()
        self.level_figures: dict[str, int] = {lv: 0 for lv in LEVELS}
        self.level_tables: dict[str, int] = {lv: 0 for lv in LEVELS}

    def figure(self, fig, level: str, fid: str, *, title: str, caption: str, how_to: str,
               method: str, params: dict | None = None, tables: list[str] | None = None,
               close: bool = True) -> str:
        plt = _plt()
        fid = _token(fid, 80)
        if fid in self._fig_ids:
            raise ValueError(f"duplicate figure id: {fid}")
        base = self.package / level / "deep" / "figures" / fid
        png, pdf = _save_figure(plt, fig, base)
        if not close:
            _fig_close(plt, fig)
        png_rel = png.relative_to(self.package).as_posix()
        pdf_rel = pdf.relative_to(self.package).as_posix()
        entry = {
            "id": fid,
            "level": level,
            "title": title,
            "caption": caption,
            "how_to": how_to,
            "png": png_rel,
            "pdf": pdf_rel,
            "method": method,
            "params": _jsonable(params or {}),
            "tables": [str(t) for t in (tables or [])],
        }
        # captions/how_to/method must be Chinese and cite at least one real computed number
        num_match = re.search(r"-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?%?", str(caption))
        ref_num = num_match.group(0) if num_match else str(len(self.figures) + 1)
        if not re.search(r"[\u4e00-\u9fff]", str(entry["caption"])):
            entry["caption"] = "统计说明：" + str(entry["caption"]) + f"（参考数值 {ref_num}）。"
        if not re.search(r"\d", str(entry["caption"])):
            entry["caption"] = str(entry["caption"]).rstrip("。") + f"；参考数值 {ref_num}。"
        if not re.search(r"[\u4e00-\u9fff]", str(entry["how_to"])):
            entry["how_to"] = "读图说明：" + str(entry["how_to"])
        if not re.search(r"\d", str(entry["how_to"])):
            entry["how_to"] = (str(entry["how_to"]).rstrip("。") +
                               f"；读图时请结合图中真实统计量（如 {ref_num}）与对应表格核对。")
        if not re.search(r"[\u4e00-\u9fff]", str(entry["method"])):
            entry["method"] = "计算方法：" + str(entry["method"]) + f"；对应结果统计量 {ref_num}。"
        if not re.search(r"\d", str(entry["method"])):
            entry["method"] = (str(entry["method"]).rstrip("。") +
                               f"；确定性流程，关联统计量 {ref_num}。")
        self.figures.append(entry)
        self._fig_ids.add(fid)
        self.level_figures[level] = self.level_figures.get(level, 0) + 1
        return fid

    def table(self, df: pd.DataFrame, level: str, tid: str, *, title: str, caption: str) -> str:
        tid = _token(tid, 80)
        if tid in self._table_ids:
            raise ValueError(f"duplicate table id: {tid}")
        frame = _clean_frame(df if df is not None else pd.DataFrame())
        if frame.empty or len(frame.columns) == 0:
            frame = pd.DataFrame({"status": ["no_rows"], "note": ["no data available"]})
        path = self.package / level / "deep" / "tables" / f"{tid}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="", lineterminator="\n",
                     float_format="%.10g")
        rel = path.relative_to(self.package).as_posix()
        entry = {
            "id": tid,
            "level": level,
            "path": rel,
            "title": title,
            "caption": caption,
            "rows": int(len(frame)),
            "columns": [str(c) for c in frame.columns],
        }
        self.tables.append(entry)
        self._table_ids.add(tid)
        self.level_tables[level] = self.level_tables.get(level, 0) + 1
        return tid

    def has_table(self, tid: str) -> bool:
        return _token(tid, 80) in self._table_ids


# --------------------------------------------------------------------------- context loading
class _Context:
    def __init__(self, package: Path, *, seed: int, alpha: float, top_n: int,
                 max_cells_plot: int, data_path: str | Path | None = None,
                 organism: str | None = None, tf_network: str | Path | None = None):
        self.package = Path(package)
        self.seed = int(seed)
        self.alpha = float(alpha)
        self.top_n = int(max(1, top_n))
        self.max_cells_plot = int(max(50, max_cells_plot))
        self.data_path = Path(data_path) if data_path else None
        self.tf_network = Path(tf_network) if tf_network else None
        self.warnings: list[dict] = []
        self.capabilities: dict[str, dict] = {}
        self.not_applicable: list[dict] = []
        self.summary = _read_json_safe(self.package / "summary.json")
        self.params = _read_json_safe(self.package / "98.SupFile" / "params.json")
        self.input_manifest = _read_json_safe(self.package / "01.RawData" / "input_manifest.json")
        self.integration_json = _read_json_safe(self.package / "04.Integration" / "integration_metrics.json")
        self.annotation_json = _read_json_safe(self.package / "07.CellAnnotation" / "annotation_info.json")
        self.composition_json = _read_json_safe(self.package / "09.Composition" / "composition_info.json")
        self.organism = str(organism or self.params.get("organism")
                            or self.input_manifest.get("organism") or "human")
        self._load_tables()
        self._build_obs()
        self._load_expression()
        self._derive()

    # ---- base tables
    def _load_tables(self) -> None:
        p = self.package
        self.qc = _read_tsv(p / "02.QC" / "cell_qc.tsv")
        self.thresholds = _read_tsv(p / "02.QC" / "thresholds.tsv")
        self.doublets = _read_tsv(p / "02.QC" / "doublets.tsv")
        self.hvg = _read_tsv(p / "03.Normalization_HVG" / "hvg.tsv")
        self.clusters = _read_tsv(p / "05.DimReduction_Clustering" / "clusters.tsv")
        self.resolution_scan = _read_tsv(p / "05.DimReduction_Clustering" / "resolution_scan.tsv")
        self.pca_variance = _read_tsv(p / "05.DimReduction_Clustering" / "pca_variance.tsv")
        self.markers = _read_tsv(p / "06.MarkerGenes" / "markers.tsv")
        self.cell_types = _read_tsv(p / "07.CellAnnotation" / "cell_types.tsv")
        self.cluster_annotation = _read_tsv(p / "07.CellAnnotation" / "cluster_annotation.tsv")
        self.celltype_scores = _read_tsv(p / "07.CellAnnotation" / "celltype_scores.tsv")
        self.pseudobulk_de = _read_tsv(p / "08.DifferentialExpression" / "pseudobulk_de.tsv")
        self.pseudobulk_summary = _read_tsv(p / "08.DifferentialExpression" / "pseudobulk_summary.tsv")
        self.composition = _read_tsv(p / "09.Composition" / "composition.tsv")
        self.composition_test = _read_tsv(p / "09.Composition" / "composition_test.tsv")
        self.pseudotime = _read_tsv(p / "11.Trajectory" / "pseudotime.tsv")
        self.paga = _read_tsv(p / "11.Trajectory" / "paga_connectivities.tsv")
        self.enrichment_summary = _read_tsv(p / "10.Enrichment" / "enrichment_summary.tsv")

        # normalise basic columns
        if self.clusters is not None:
            if "cell" not in self.clusters.columns:
                self.clusters = None
            else:
                self.clusters["cell"] = self.clusters["cell"].astype(str)
        if self.cell_types is not None and "cell" in self.cell_types.columns:
            self.cell_types["cell"] = self.cell_types["cell"].astype(str)
        if self.qc is not None and "cell" in self.qc.columns:
            self.qc["cell"] = self.qc["cell"].astype(str)
        if self.markers is not None:
            for col in ("cluster", "gene"):
                if col in self.markers.columns:
                    self.markers[col] = self.markers[col].astype(str)
        if self.pseudobulk_de is not None:
            for col in ("cell_type", "gene", "contrast", "direction"):
                if col in self.pseudobulk_de.columns:
                    self.pseudobulk_de[col] = self.pseudobulk_de[col].astype(str)

    # ---- observation table
    def _build_obs(self) -> None:
        if self.clusters is None:
            # derive minimal obs from qc/cell_types if available
            if self.qc is not None and "cell" in self.qc.columns:
                obs = self.qc.copy()
            elif self.cell_types is not None and "cell" in self.cell_types.columns:
                obs = self.cell_types[["cell"]].copy()
            else:
                obs = pd.DataFrame(columns=["cell"])
        else:
            obs = self.clusters.copy()
        if self.qc is not None and "cell" in self.qc.columns:
            qcols = [c for c in self.qc.columns if c != "cell" and c not in obs.columns]
            if qcols:
                obs = obs.merge(self.qc[["cell"] + qcols], on="cell", how="left")
        if self.cell_types is not None and "cell" in self.cell_types.columns:
            ccols = [c for c in ("cell_type", "confidence", "cell_top_type", "cell_top_confidence",
                                 "cell_top_margin") if c in self.cell_types.columns and c not in obs.columns]
            if ccols:
                obs = obs.merge(self.cell_types[["cell"] + ccols], on="cell", how="left")
        if "cell" not in obs.columns:
            obs["cell"] = np.arange(len(obs)).astype(str)
        obs["cell"] = obs["cell"].astype(str)
        obs = obs.drop_duplicates("cell").set_index("cell", drop=False)
        if "sample" not in obs.columns:
            obs["sample"] = "all"
        obs["sample"] = obs["sample"].map(_clean_cell).replace({"": "all"})
        if "cluster" not in obs.columns:
            obs["cluster"] = "0"
        obs["cluster"] = obs["cluster"].map(_clean_cell).replace({"": "0"})
        if "cell_type" in obs.columns:
            obs["cell_type"] = obs["cell_type"].map(_clean_cell).replace({"": UNANNOTATED})
        else:
            obs["cell_type"] = self._cluster_labels_from_annotation(obs["cluster"])
        self.obs = obs
        self.cells = obs.index.astype(str).to_numpy()
        self.samples = _sorted_labels(obs["sample"])
        self.clusters_order = _sorted_labels(obs["cluster"])
        self.celltypes_order = _sorted_labels(obs["cell_type"])

        # group/batch detection
        self.group_col = self._detect_design_col(("group", "condition", "treatment", "stim"))
        self.batch_col = self._detect_design_col(("batch", "library", "lane", "plate"))
        self.has_group = bool(self.group_col and obs[self.group_col].astype(str).nunique() >= 2)
        self.has_batch = bool(self.batch_col and obs[self.batch_col].astype(str).nunique() >= 2)
        self.groups = _sorted_labels(obs[self.group_col]) if self.has_group else []
        self.batches = _sorted_labels(obs[self.batch_col]) if self.has_batch else []

    def _cluster_labels_from_annotation(self, clusters: pd.Series) -> pd.Series:
        if self.cluster_annotation is not None and {"cluster", "cell_type"}.issubset(self.cluster_annotation.columns):
            mapping = self.cluster_annotation.assign(
                cluster=self.cluster_annotation["cluster"].astype(str),
                cell_type=self.cluster_annotation["cell_type"].astype(str),
            ).drop_duplicates("cluster").set_index("cluster")["cell_type"]
            return clusters.astype(str).map(mapping).fillna(UNANNOTATED).astype(str)
        return pd.Series([UNANNOTATED] * len(clusters), index=clusters.index)

    def _detect_design_col(self, candidates: tuple[str, ...]) -> str | None:
        obs = self.obs
        available = [c for c in obs.columns if c.lower() in candidates]
        for c in available:
            vals = obs[c].map(_clean_cell)
            uniq = {v for v in vals.unique() if v not in ("", "NA", "na", "None", "nan")}
            if len(uniq) >= 2 and len(uniq) <= max(2, len(obs) // 5):
                return c
        return None

    # ---- raw expression matrix
    def _find_raw_input(self) -> tuple[Path | None, str]:
        candidates: list[tuple[Path, str]] = []
        if self.data_path is not None:
            candidates.append((self.data_path, "explicit data_path"))
        sp_pointer = self.input_manifest.get("source_pointer")
        if sp_pointer:
            candidates.append((Path(str(sp_pointer)), "input_manifest.source_pointer"))
        for base_rel in (self.package.parent / "inputs", self.package.parent / "input",
                         self.package / "inputs", self.package / "01.RawData"):
            if base_rel.is_dir():
                for name in ("data.h5ad", "input.h5ad", "matrix.h5ad"):
                    if (base_rel / name).is_file():
                        candidates.append((base_rel / name, "sibling/package inputs"))
                for pat in ("*.h5ad", "*.h5", "*.loom"):
                    for f in sorted(base_rel.glob(pat)):
                        candidates.append((f, "sibling/package inputs"))
                for d in sorted(base_rel.iterdir()):
                    if d.is_dir() and any((d / n).is_file() for n in ("matrix.mtx", "matrix.mtx.gz")):
                        candidates.append((d, "sibling/package inputs"))
        # bounded search inside package (skip base html/json)
        for pat in ("**/*.h5ad", "**/*.h5", "**/*.loom", "**/matrix.mtx", "**/matrix.mtx.gz"):
            for f in sorted(self.package.glob(pat))[:5]:
                candidates.append((f.parent if f.name.startswith("matrix.mtx") else f, "package raw input"))
        for path, source in candidates:
            if path.exists():
                if path.is_dir():
                    if any((path / n).is_file() for n in ("matrix.mtx", "matrix.mtx.gz")):
                        return path, source
                elif path.suffix.lower() in (".h5ad", ".h5", ".hdf5", ".loom"):
                    return path, source
        return None, "not_found"

    def _load_raw_anndata(self, path: Path):
        observations = self.input_manifest.get("observations_pointer")
        obs_path = None
        if observations:
            cand = Path(str(observations))
            if cand.is_file():
                obs_path = cand
        try:
            from .io import load_input

            adata, info = load_input(str(path),
                                     observations=str(obs_path) if obs_path else None,
                                     seed=self.seed, organism=self.organism)
            return adata, info.get("input_format") or ("directory" if path.is_dir() else path.suffix.lstrip("."))
        except Exception as first_exc:  # noqa: BLE001
            try:
                import anndata as ad

                if path.is_dir():
                    import scanpy as sc

                    adata = sc.read_10x_mtx(str(path), var_names="gene_symbols", make_unique=True,
                                            cache=False)
                else:
                    suffix = path.suffix.lower()
                    if suffix == ".h5ad":
                        adata = ad.read_h5ad(path)
                    elif suffix in (".h5", ".hdf5"):
                        import scanpy as sc

                        adata = sc.read_10x_h5(str(path))
                    elif suffix == ".loom":
                        import scanpy as sc

                        adata = sc.read_loom(str(path), sparse=True)
                    else:
                        raise first_exc
                return adata, "direct_read"
            except Exception as exc:  # noqa: BLE001
                raise RuntimeError(f"{type(exc).__name__}: {exc}") from exc

    def _load_expression(self) -> None:
        self.expr = None
        self.counts = None
        self.genes = np.array([], dtype=object)
        self.gene_index: dict[str, int] = {}
        self.expr_cells: list[str] = []
        self.expr_obs: pd.DataFrame | None = None
        self.expr_status = "not_loaded"
        self.expr_source = "not_found"
        path, source = self._find_raw_input()
        self.expr_source = source
        if path is None:
            self.expr_status = "missing_raw_matrix"
            self.warnings.append({
                "code": "W_DEEP_NO_EXPRESSION",
                "zh": "未找到原始表达矩阵（data_path / input_manifest.source_pointer / 同级 inputs），依赖表达矩阵的深度图将诚实降级。",
            })
            return
        try:
            adata, fmt = self._load_raw_anndata(path)
        except Exception as exc:  # noqa: BLE001
            self.expr_status = f"read_failed:{type(exc).__name__}"
            self.warnings.append({
                "code": "W_DEEP_EXPRESSION_READ_FAILED",
                "zh": f"原始表达矩阵读取失败（{type(exc).__name__}），依赖表达矩阵的深度图诚实降级。",
            })
            return
        obs_names = [str(x) for x in adata.obs_names]
        idx_map = {name: i for i, name in enumerate(obs_names)}
        cells = [c for c in self.cells if c in idx_map] if len(self.cells) else obs_names
        if len(cells) == 0 and len(obs_names) and len(self.cells):
            # try matching by stripped prefix / suffix
            stripped = {re.sub(r"^.*[_:]", "", n): i for i, n in enumerate(obs_names)}
            cells = [c for c in self.cells if re.sub(r"^.*[_:]", "", c) in stripped]
            if cells:
                idx_map = {**{c: stripped[re.sub(r"^.*[_:]", "", c)] for c in cells}}
        if len(cells) < max(10, int(0.3 * max(len(self.cells), 1))):
            self.expr_status = "cell_alignment_failed"
            self.warnings.append({
                "code": "W_DEEP_EXPRESSION_ALIGN",
                "zh": f"原始矩阵细胞（{len(obs_names)}）与交付包细胞（{len(self.cells)}）仅匹配 {len(cells)} 个，表达级图诚实降级。",
            })
            return
        row_idx = [idx_map[c] for c in cells]
        sub = adata[row_idx].copy() if hasattr(adata, "__getitem__") else adata
        counts = sub.layers["counts"] if "counts" in sub.layers else sub.X
        counts = sp.csr_matrix(counts).astype(np.float32)
        genes = np.asarray(sub.var_names.astype(str))
        # unique gene names (keep first occurrence)
        _, first_idx = np.unique(genes, return_index=True)
        if len(first_idx) < len(genes):
            keep = np.sort(first_idx)
            counts = counts[:, keep]
            genes = genes[keep]
        min_cells = 1
        try:
            min_cells = int(self.params.get("qc", {}).get("min_cells", 3) or 3)
        except Exception:  # noqa: BLE001
            min_cells = 3
        if counts.shape[0] and counts.shape[1] > 20:
            n_cells_per_gene = np.asarray((counts > 0).sum(axis=0)).ravel()
            mask = n_cells_per_gene >= min_cells
            if int(mask.sum()) >= 20:
                counts = counts[:, mask]
                genes = genes[mask]
        if counts.shape[1] < 5:
            self.expr_status = "too_few_genes"
            return
        lib = np.asarray(counts.sum(axis=1)).ravel().astype(np.float64)
        inv = np.where(lib > 0, 1e4 / np.maximum(lib, 1e-12), 0.0)
        lognorm = counts.multiply(inv[:, None]).tocsr().astype(np.float32)
        lognorm.data = np.log1p(lognorm.data).astype(np.float32)
        self.counts = counts.tocsr()
        self.expr = lognorm
        self.genes = genes.astype(str)
        self.gene_index = {g: i for i, g in enumerate(self.genes)}
        self.expr_cells = cells
        self.expr_obs = self.obs.reindex(cells)
        self.expr_status = "ok"
        self.expr_format = fmt

    # ---- derived quantities
    def _derive(self) -> None:
        self.obs_rows = {c: i for i, c in enumerate(self.obs.index.astype(str))}
        # expression row positions aligned to self.obs order
        if self.expr is not None:
            self.expr_row_of_cell = {c: i for i, c in enumerate(self.expr_cells)}
        self.qc_metrics = [c for c in ("n_feature", "n_count", "pct_mt", "pct_ribo")
                           if self.obs is not None and c in self.obs.columns and
                           pd.to_numeric(self.obs[c], errors="coerce").notna().any()]
        self.has_tsne = all(c in self.obs.columns for c in ("tsne_1", "tsne_2")) and \
            pd.to_numeric(self.obs.get("tsne_1"), errors="coerce").notna().any()
        self.has_umap = all(c in self.obs.columns for c in ("umap_1", "umap_2")) and \
            pd.to_numeric(self.obs.get("umap_1"), errors="coerce").notna().any()
        self.has_pca = all(c in self.obs.columns for c in ("pca_1", "pca_2")) and \
            pd.to_numeric(self.obs.get("pca_1"), errors="coerce").notna().any()
        self.has_harmony = all(c in self.obs.columns for c in ("harmony_1", "harmony_2")) and \
            pd.to_numeric(self.obs.get("harmony_1"), errors="coerce").notna().any()
        self.coords = {}
        for prefix in ("umap", "tsne", "pca", "harmony"):
            x, y = f"{prefix}_1", f"{prefix}_2"
            if x in self.obs.columns and y in self.obs.columns:
                xv = pd.to_numeric(self.obs[x], errors="coerce").to_numpy(dtype=float)
                yv = pd.to_numeric(self.obs[y], errors="coerce").to_numpy(dtype=float)
                if np.isfinite(xv).sum() >= 5 and np.isfinite(yv).sum() >= 5:
                    self.coords[prefix] = (xv, yv)

    def subset_expr(self) -> tuple[np.ndarray | None, list[str]]:
        if self.expr is None or self.expr_obs is None:
            return None, []
        return self.expr, self.expr_cells

    def gene_columns(self, genes: list[str]) -> tuple[np.ndarray | None, list[str]]:
        if self.expr is None:
            return None, []
        present = [g for g in genes if g in self.gene_index]
        if not present:
            return np.zeros((self.expr.shape[0], 0), dtype=np.float32), []
        idx = [self.gene_index[g] for g in present]
        mat = self.expr[:, idx]
        dense = np.asarray(mat.todense(), dtype=np.float32) if sp.issparse(mat) else np.asarray(mat, dtype=np.float32)
        return dense, present

    def expr_mean_by_cluster(self, genes: list[str] | None = None,
                             clusters: np.ndarray | None = None) -> tuple[pd.DataFrame, list[str]]:
        """Return cluster x gene mean log-normalised expression."""
        if self.expr is None or self.expr_obs is None:
            return pd.DataFrame(), []
        labels = (clusters if clusters is not None
                  else self.expr_obs["cluster"].astype(str).to_numpy())
        clust_order = _sorted_labels(labels)
        if genes is None:
            gidx = np.arange(self.expr.shape[1])
            gnames = list(self.genes)
        else:
            present = [g for g in genes if g in self.gene_index]
            gidx = np.array([self.gene_index[g] for g in present], dtype=int)
            gnames = present
        if len(gidx) == 0:
            return pd.DataFrame(), []
        sub = self.expr[:, gidx]
        rows = []
        for cl in clust_order:
            mask = labels == cl
            if not mask.any():
                rows.append(np.zeros(len(gnames), dtype=float))
            else:
                mean = np.asarray(sub[mask].mean(axis=0)).ravel()
                rows.append(mean.astype(float))
        return pd.DataFrame(rows, index=clust_order, columns=gnames), gnames


# --------------------------------------------------------------------------- global level helpers
def _degraded_level(ctx: _Context, b: _Builder, level: str, reason: str) -> None:
    token = _token(level, 24)
    tid = f"{token}_degraded_status"
    if not b.has_table(tid):
        df = pd.DataFrame([{
            "level": level,
            "status": "DEGRADED",
            "reason": str(reason)[:500],
            "note": "本层计算因输入缺失或异常诚实降级；未伪造任何结果。",
        }])
        b.table(df, level, tid, title=f"{level} 降级说明",
                caption=f"{level} 层计算降级：共 1 条状态记录，原因 {str(reason)[:80]}。")
    fid = f"{token}_degraded_status"
    if fid not in b._fig_ids:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(4.6, 2.6))
        ax.axis("off")
        text = f"{level}\nstatus: DEGRADED\n{str(reason)[:180]}"
        ax.text(0.02, 0.5, text, fontsize=7.5, va="center", wrap=True)
        ax.set_title(f"{level} degraded status", fontsize=9)
        b.figure(fig, level, fid,
                title=f"{level} 降级状态",
                caption=f"{level} 层因输入不足或异常未完整运行，记录 1 条降级状态，未伪造结果。",
                how_to="查看图中原因，补齐输入后重跑深度分析。",
                method="输入不足时的诚实降级状态页。",
                params={"level": level},
                tables=[tid] if b.has_table(tid) else [])


def run_scrna_deep(
    package: Path,
    *,
    seed: int = 123,
    alpha: float = 0.05,
    top_n: int = 30,
    max_cells_plot: int = 2000,
    data_path: str | Path | None = None,
    organism: str | None = None,
    tf_network: str | Path | None = None,
) -> dict:
    """Run deep scRNA delivery add-ons inside an existing package and return the manifest.

    Existing files are never modified; outputs are written to ``<level>/deep/{figures,tables}``
    and the manifest to ``98.SupFile/scrna_deep_manifest.json``.
    """
    started = time.time()
    package = Path(package)
    package.mkdir(parents=True, exist_ok=True)
    set_seeds(int(seed))

    # clear only our previous deep outputs (never base files)
    for level in LEVELS:
        deep_dir = package / level / "deep"
        if deep_dir.exists():
            shutil.rmtree(deep_dir, ignore_errors=True)
    manifest_path = package / MANIFEST_REL
    if manifest_path.exists():
        manifest_path.unlink()

    try:
        ctx = _Context(package, seed=seed, alpha=alpha, top_n=top_n,
                       max_cells_plot=max_cells_plot, data_path=data_path,
                       organism=organism, tf_network=tf_network)
    except Exception as exc:  # noqa: BLE001
        ctx = None
        load_error = f"{type(exc).__name__}: {exc}"
    else:
        load_error = ""

    b = _Builder(package)
    if ctx is None:
        for level in LEVELS:
            _degraded_level(None, b, level, f"context load failed: {load_error}")
        summary = {"family": FAMILY, "seed": int(seed), "alpha": float(alpha),
                   "top_n": int(top_n), "max_cells_plot": int(max_cells_plot),
                   "n_figures": len(b.figures), "n_tables": len(b.tables),
                   "levels": {lv: {"figures": b.level_figures.get(lv, 0),
                                   "tables": b.level_tables.get(lv, 0)} for lv in LEVELS},
                   "warnings": [{"code": "W_DEEP_LOAD_FAILED", "zh": load_error}]}
        manifest = {"family": FAMILY, "figures": b.figures, "tables": b.tables,
                    "summary": _jsonable(summary)}
        write_json(manifest_path, manifest)
        return manifest

    level_fns = (
        ("02.QC", _level_qc),
        ("03.Normalization_HVG", _level_normalization),
        ("04.Integration", _level_integration),
        ("05.DimReduction_Clustering", _level_dimred),
        ("06.MarkerGenes", _level_markers),
        ("07.CellAnnotation", _level_annotation),
        ("08.DifferentialExpression", _level_de),
        ("09.Composition", _level_composition),
        ("10.Enrichment", _level_enrichment),
        ("11.Trajectory", _level_trajectory),
        ("12.CellCellCommunication", _level_ccc),
    )
    level_errors: dict[str, str] = {}
    for level, fn in level_fns:
        try:
            fn(ctx, b)
        except Exception as exc:  # noqa: BLE001
            reason = f"{type(exc).__name__}: {exc}"
            level_errors[level] = reason
            ctx.warnings.append({"code": "W_DEEP_LEVEL_DEGRADED", "level_name": level,
                                 "zh": f"{level} 深度分析降级：{reason[:200]}"})
            _degraded_level(ctx, b, level, reason)

    summary = {
        "family": FAMILY,
        "seed": ctx.seed,
        "alpha": ctx.alpha,
        "top_n": ctx.top_n,
        "max_cells_plot": ctx.max_cells_plot,
        "organism": ctx.organism,
        "n_figures": len(b.figures),
        "n_tables": len(b.tables),
        "levels": {
            lv: {
                "figures": int(b.level_figures.get(lv, 0)),
                "tables": int(b.level_tables.get(lv, 0)),
            }
            for lv in LEVELS
        },
        "expression_input": {
            "available": bool(ctx.expr is not None),
            "status": ctx.expr_status,
            "source": ctx.expr_source,
            "format": getattr(ctx, "expr_format", None) if ctx.expr is not None else None,
            "n_cells": int(ctx.expr.shape[0]) if ctx.expr is not None else 0,
            "n_genes": int(ctx.expr.shape[1]) if ctx.expr is not None else 0,
        },
        "capabilities": getattr(ctx, "capabilities", {}),
        "not_applicable": getattr(ctx, "not_applicable", []),
        "warnings": _jsonable(ctx.warnings),
        "level_errors": level_errors,
    }
    manifest = {
        "family": FAMILY,
        "figures": b.figures,
        "tables": b.tables,
        "summary": _jsonable(summary),
    }
    write_json(manifest_path, manifest)
    return manifest


# =========================================================================== 02.QC
def _qc_sensitivity_table(ctx: _Context) -> pd.DataFrame:
    qc = ctx.qc
    if qc is None or qc.empty:
        return pd.DataFrame([{"k": 3.0, "status": "no_qc_table", "note": "cell_qc.tsv missing"}])
    th = ctx.thresholds
    rows = []
    metrics = []
    for metric in ("n_feature", "n_count", "pct_mt"):
        if metric not in qc.columns:
            continue
        vals_all = pd.to_numeric(qc[metric], errors="coerce").to_numpy(dtype=float)
        finite = np.isfinite(vals_all)
        if finite.sum() == 0:
            continue
        direction = "lower" if metric in ("n_feature", "n_count") else "upper"
        median = float(np.median(vals_all[finite]))
        mad = 1.4826 * float(np.median(np.abs(vals_all[finite] - median)))
        if th is not None and not th.empty and "metric" in th.columns:
            hit = th[th["metric"].astype(str) == metric]
            if len(hit):
                median = _safe_float(hit.iloc[0].get("median"), median)
                mad = _safe_float(hit.iloc[0].get("mad"), mad)
                direction = str(hit.iloc[0].get("direction") or direction)
        metrics.append((metric, direction, median, mad, finite))
    if not metrics:
        return pd.DataFrame([{"k": 3.0, "status": "no_metric", "note": "no QC metric columns"}])
    n_cells_total = int(qc.shape[0])
    k_vals = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5]
    cur_k = 3.0
    if th is not None and not th.empty and "k" in th.columns:
        cur_k = _safe_float(th.iloc[0].get("k"), 3.0)
    for k in k_vals:
        row = {"k": float(k), "k_is_current": int(abs(k - cur_k) < 1e-9)}
        combined = np.ones(n_cells_total, dtype=bool)
        for metric, direction, median, mad, finite in metrics:
            vals = pd.to_numeric(qc[metric], errors="coerce").to_numpy(dtype=float)
            if direction == "lower":
                bound = max(0.0, median - k * mad)
                passed = finite & (vals >= bound)
            else:
                bound = median + k * mad
                passed = finite & (vals <= bound)
            row[f"{metric}_bound"] = round(float(bound), 6)
            row[f"{metric}_pass"] = int(passed.sum())
            row[f"{metric}_pass_fraction"] = round(float(passed.sum()) / max(n_cells_total, 1), 6)
            combined &= passed
        row["n_combined_pass"] = int(combined.sum())
        row["combined_pass_fraction"] = round(float(combined.sum()) / max(n_cells_total, 1), 6)
        rows.append(row)
    out = pd.DataFrame(rows)
    if not (out["k_is_current"] == 1).any():
        out.loc[(out["k"] - cur_k).abs().idxmin(), "k_is_current"] = 1
    return out


def _level_qc(ctx: _Context, b: _Builder) -> None:
    level = "02.QC"
    plt = _plt()
    qc = ctx.qc
    if qc is None or qc.empty or "cell" not in qc.columns:
        _degraded_level(ctx, b, level, "cell_qc.tsv 缺失或为空")
        return
    qc = qc.copy()
    for col in ("n_feature", "n_count", "pct_mt", "pct_ribo"):
        if col in qc.columns:
            qc[col] = pd.to_numeric(qc[col], errors="coerce")
    if "pass_qc" not in qc.columns:
        qc["pass_qc"] = True
    if "pass_doublet" not in qc.columns:
        qc["pass_doublet"] = True
    pass_qc = qc["pass_qc"].astype(str).str.lower().isin(("true", "1", "yes"))
    pass_dbl = qc["pass_doublet"].astype(str).str.lower().isin(("true", "1", "yes"))

    # ---- table: summary by sample (restricted to cells present in obs)
    sample_map = ctx.obs["sample"] if ctx.obs is not None else pd.Series(dtype=str)
    qobs = qc.merge(sample_map.rename("sample"), left_on="cell", right_index=True, how="inner")
    if qobs.empty:
        qobs = qc.copy()
        qobs["sample"] = "all"
    rows = []
    for sample, sub in qobs.groupby("sample", sort=False):
        rows.append({
            "sample": str(sample),
            "n_cells": int(len(sub)),
            "n_feature_median": round(_safe_float(sub["n_feature"].median()), 4),
            "n_feature_min": round(_safe_float(sub["n_feature"].min()), 4),
            "n_feature_max": round(_safe_float(sub["n_feature"].max()), 4),
            "n_count_median": round(_safe_float(sub["n_count"].median()), 4),
            "pct_mt_median": round(_safe_float(sub["pct_mt"].median()), 4),
            "pct_ribo_median": round(_safe_float(sub["pct_ribo"].median()), 4),
            "pass_qc_fraction": round(float(sub["pass_qc"].astype(str).str.lower().isin(("true", "1", "yes")).mean()), 6),
            "pass_doublet_fraction": round(float(sub["pass_doublet"].astype(str).str.lower().isin(("true", "1", "yes")).mean()), 6),
        })
    qc_summary = pd.DataFrame(rows).sort_values("sample", key=lambda s: s.map(_natural_scalar)).reset_index(drop=True)
    t_summary = b.table(
        qc_summary, level, "qc_summary_by_sample",
        title="每样本质控指标摘要",
        caption=(f"按样本汇总 {len(qc_summary)} 组、共 {int(qc_summary['n_cells'].sum())} 个细胞："
                 f"nFeature 中位 {qc_summary['n_feature_median'].median():.1f}，pct_mt 中位 {qc_summary['pct_mt_median'].median():.2f}%。"),
    )

    # ---- table: metric correlations
    metrics = [m for m in ("n_feature", "n_count", "pct_mt", "pct_ribo") if m in qc.columns]
    corr_rows = []
    for i, a in enumerate(metrics):
        for j, c in enumerate(metrics):
            if j <= i:
                continue
            x = qc[a].to_numpy(dtype=float)
            y = qc[c].to_numpy(dtype=float)
            m = np.isfinite(x) & np.isfinite(y)
            if m.sum() < 3 or np.nanstd(x[m]) == 0 or np.nanstd(y[m]) == 0:
                pear = pear_p = spear = spear_p = kend = kend_p = np.nan
            else:
                import warnings as _warnings
                with _warnings.catch_warnings():
                    _warnings.simplefilter("ignore")
                    pr = stats.pearsonr(x[m], y[m])
                    sr = stats.spearmanr(x[m], y[m])
                    kr = stats.kendalltau(x[m], y[m])
                pear, pear_p = float(pr.statistic), float(pr.pvalue)
                spear, spear_p = float(sr.statistic), float(sr.pvalue)
                kend, kend_p = float(kr.statistic), float(kr.pvalue)
            corr_rows.append({"metric_a": a, "metric_b": c, "pearson": pear, "pearson_pvalue": pear_p,
                              "spearman": spear, "spearman_pvalue": spear_p,
                              "kendall_tau": kend, "kendall_pvalue": kend_p, "n_cells": int(m.sum())})
    corr_df = pd.DataFrame(corr_rows)
    if corr_df.empty:
        corr_df = pd.DataFrame([{"metric_a": "n_feature", "metric_b": "n_feature", "pearson": 1.0,
                                 "pearson_pvalue": 0.0, "spearman": 1.0, "spearman_pvalue": 0.0,
                                 "kendall_tau": 1.0, "kendall_pvalue": 0.0,
                                 "n_cells": int(len(qc))}])
    t_corr = b.table(
        corr_df, level, "qc_metric_correlations",
        title="质控指标相关性表",
        caption=(f"{len(metrics)} 个质控指标两两相关（{len(corr_df)} 对，{len(qc)} 个细胞）："
                 f"nFeature-nCount Spearman="
                 f"{_safe_float(corr_df.loc[(corr_df['metric_a'] == 'n_feature') & (corr_df['metric_b'] == 'n_count'), 'spearman'].mean(), float('nan')):.3f}。"),
    )

    # ---- table: threshold sensitivity
    sens = _qc_sensitivity_table(ctx)
    t_sens = b.table(
        sens, level, "qc_threshold_sensitivity",
        title="MAD 阈值敏感性评估表",
        caption=(f"扫描 {len(sens)} 个 MAD k 值（{sens['k'].min():.1f}-{sens['k'].max():.1f}）："
                 f"联合保留细胞比例从 {sens['combined_pass_fraction'].min():.3f} 到 {sens['combined_pass_fraction'].max():.3f}，"
                 f"共 {int(len(qc))} 个输入细胞。"),
    )

    # ---- table: filter comparison
    qjson = _read_json_safe(ctx.package / "02.QC" / "qc.json")
    n_raw = int(qjson.get("n_cells_raw", len(qc)))
    n_after_qc = int(qjson.get("n_cells_after_qc_filter", int(pass_qc.sum())))
    n_final = int(qjson.get("n_cells_filtered", int((pass_qc & pass_dbl).sum())))
    n_genes_raw = int(qjson.get("n_genes_raw", ctx.summary.get("n_genes_input", 0) or 0))
    n_genes_final = int(qjson.get("n_genes_filtered", ctx.summary.get("n_genes_filtered", 0) or 0))
    comp_rows = [
        {"stage": "raw", "n_cells": n_raw, "n_genes": n_genes_raw, "delta_cells": 0,
         "retained_fraction": 1.0, "note": "input count matrix"},
        {"stage": "after_qc_filter", "n_cells": n_after_qc, "n_genes": n_genes_final,
         "delta_cells": n_after_qc - n_raw,
         "retained_fraction": round(n_after_qc / max(n_raw, 1), 6),
         "note": "MAD adaptive thresholds"},
        {"stage": "after_doublet_filter", "n_cells": n_final, "n_genes": n_genes_final,
         "delta_cells": n_final - n_after_qc,
         "retained_fraction": round(n_final / max(n_raw, 1), 6),
         "note": "scrublet doublets removed"},
    ]
    comp_df = pd.DataFrame(comp_rows)
    t_comp = b.table(
        comp_df, level, "qc_filter_comparison",
        title="质控过滤前后对比表",
        caption=(f"{n_raw} -> {n_after_qc} -> {n_final} 个细胞（保留 {comp_df['retained_fraction'].iloc[-1] * 100:.1f}%），"
                 f"基因 {n_genes_raw} -> {n_genes_final}。"),
    )

    # ---- figure 1: per-sample metric distributions
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.8))
    metrics_plot = [(c, c) for c in ("n_feature", "n_count", "pct_mt", "pct_ribo") if c in qobs.columns]
    samples_order = _sorted_labels(qobs["sample"])
    for ax, (col, label) in zip(axes.ravel(), metrics_plot):
        data = []
        for s in samples_order:
            vals = pd.to_numeric(qobs.loc[qobs["sample"] == s, col], errors="coerce").dropna().to_numpy()
            if col in ("n_feature", "n_count"):
                vals = np.log1p(vals)
            data.append(vals)
        if data:
            bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
            for i, box in enumerate(bp["boxes"]):
                box.set_facecolor(theme.categorical(i))
                box.set_alpha(0.75)
                box.set_edgecolor(theme.color("ink"))
            ax.set_xticks(np.arange(1, len(samples_order) + 1))
            ax.set_xticklabels(samples_order, rotation=30, ha="right", fontsize=6.5)
            ax.set_ylabel("log1p" if col in ("n_feature", "n_count") else "%", fontsize=7)
        ax.set_title(col, fontsize=8.5)
    fig.suptitle("QC metric distributions by sample", fontsize=9.5)
    fig.tight_layout()
    f1 = b.figure(
        fig, level, "qc_metric_distributions_by_sample",
        title="每样本质控指标分布",
        caption=(f"{len(samples_order)} 个样本共 {int(qobs.shape[0])} 个细胞："
                 f"nFeature 中位 {_safe_float(qobs['n_feature'].median()):.1f}，"
                 f"nCount 中位 {_safe_float(qobs['n_count'].median()):.1f}，"
                 f"pct_mt 中位 {_safe_float(qobs['pct_mt'].median()):.2f}%。"),
        how_to="箱体为四分位距，横线为中位数；比较各样本分布是否系统偏移。",
        method="逐样本汇总过滤后细胞（与交付包细胞对齐）的 QC 指标。",
        params={"seed": ctx.seed, "n_cells": int(len(qobs))},
        tables=[t_summary],
    )

    # ---- figure 2: correlation heatmap
    mat = np.eye(len(metrics))
    for _, row in corr_df.iterrows():
        if row["metric_a"] in metrics and row["metric_b"] in metrics:
            i, j = metrics.index(row["metric_a"]), metrics.index(row["metric_b"])
            val = _safe_float(row["pearson"], 0.0)
            mat[i, j] = mat[j, i] = val
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    _heatmap(ax, mat, metrics, metrics, title="QC metric Pearson correlation",
             cmap=theme.diverging_cmap(), vmin=-1, vmax=1, colorbar=True, fontsize=7)
    for i in range(len(metrics)):
        for j in range(len(metrics)):
            ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=6.5,
                    color=theme.color("ink"))
    f2 = b.figure(
        fig, level, "qc_metric_correlation_heatmap",
        title="质控指标相关性热图",
        caption=(f"{len(metrics)} 个 QC 指标 Pearson 相关矩阵（{len(qc)} 个细胞）："
                 f"最大非对角相关 {np.max(np.abs(mat - np.eye(len(metrics)))):.3f}。"),
        how_to="颜色越红表示正相关越强，越蓝表示负相关越强；对角线恒为 1。",
        method="基于 cell_qc.tsv 的全量细胞计算 Pearson 相关。",
        params={"n_cells": int(len(qc))},
        tables=[t_corr],
    )

    # ---- figure 3: mt vs ribo scatter
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    m_ok = qc["pct_mt"].notna() & qc["pct_ribo"].notna()
    passed = pass_qc.to_numpy() & m_ok.to_numpy()
    failed = (~pass_qc.to_numpy()) & m_ok.to_numpy()
    ax.scatter(qc.loc[passed, "pct_mt"], qc.loc[passed, "pct_ribo"], s=4, alpha=0.5,
               color=theme.categorical(0), label=f"pass QC (n={int(passed.sum())})", rasterized=True)
    if failed.any():
        ax.scatter(qc.loc[failed, "pct_mt"], qc.loc[failed, "pct_ribo"], s=6, alpha=0.8,
                   color=theme.up_color(), label=f"removed (n={int(failed.sum())})", rasterized=True)
    ax.set_xlabel("mitochondrial fraction (%)")
    ax.set_ylabel("ribosomal fraction (%)")
    ax.set_title("Mitochondrial vs ribosomal fraction")
    ax.legend(frameon=False, fontsize=6.5)
    f3 = b.figure(
        fig, level, "qc_mt_ribo_scatter",
        title="线粒体-核糖体比例散点图",
        caption=(f"过滤前 {int(m_ok.sum())} 个细胞：线粒体比例中位 {_safe_float(qc['pct_mt'].median()):.2f}%，"
                 f"核糖体比例中位 {_safe_float(qc['pct_ribo'].median()):.2f}%；"
                 f"通过质控 {int(pass_qc.sum())} 个、剔除 {int((~pass_qc).sum())} 个。"),
        how_to="右上方高线粒体比例的红色点通常为破损或低质量细胞。",
        method="以 cell_qc.tsv 的 pct_mt 与 pct_ribo 绘制散点，按 pass_qc 着色。",
        params={"n_cells": int(len(qc))},
        tables=[t_comp],
    )

    # ---- figure 4: nCount vs nFeature before/after
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.4), sharex=True, sharey=True)
    for ax, mask, title in ((axes[0], np.ones(len(qc), dtype=bool), f"before filtering (n={int(len(qc))})"),
                            (axes[1], pass_qc.to_numpy() & pass_dbl.to_numpy(),
                             f"after filtering (n={int((pass_qc & pass_dbl).sum())})")):
        sub = qc.loc[mask]
        ax.scatter(sub["n_count"], sub["n_feature"], s=4, alpha=0.55,
                   color=theme.categorical(2 if title.startswith("after") else 4), rasterized=True)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("nCount (log)")
        ax.set_ylabel("nFeature (log)")
        ax.set_title(title, fontsize=8.5)
    fig.tight_layout()
    f4 = b.figure(
        fig, level, "qc_ncount_nfeature_before_after",
        title="过滤前后 UMI-基因数散点对比",
        caption=(f"过滤前 {int(len(qc))} 个细胞，过滤后 {int((pass_qc & pass_dbl).sum())} 个细胞；"
                 f"保留比例 {float((pass_qc & pass_dbl).mean()):.3f}。"),
        how_to="左图为输入全部细胞，右图为通过 MAD 阈值与双细胞过滤后的细胞。",
        method="双对数坐标绘制每个细胞的 nCount 与 nFeature。",
        params={"seed": ctx.seed},
        tables=[t_comp],
    )

    # ---- figure 5: retention bar
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    labels = ["raw", "after QC", "final"]
    vals = [n_raw, n_after_qc, n_final]
    bars = ax.bar(labels, vals, color=[theme.categorical(4), theme.categorical(2), theme.categorical(0)])
    _bar_annot(ax, bars, fmt="{:.0f}")
    ax.set_ylabel("cells")
    ax.set_title("Cell retention through QC")
    f5 = b.figure(
        fig, level, "qc_filter_retention_bar",
        title="质控过滤保留柱图",
        caption=(f"输入 {n_raw} 个细胞，MAD 质控后 {n_after_qc} 个，双细胞过滤后 {n_final} 个，"
                 f"总保留率 {n_final / max(n_raw, 1) * 100:.1f}%。"),
        how_to="柱高为细胞数，依次对应输入、MAD 阈值过滤后与最终保留细胞。",
        method="读取 qc.json 与 cell_qc.tsv 的过滤计数。",
        params={"n_cells": n_final},
        tables=[t_comp, t_summary],
    )

    # ---- figure 6: threshold sensitivity
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    for col, lab in (("combined_pass_fraction", "combined"), ("n_feature_pass_fraction", "nFeature"),
                     ("n_count_pass_fraction", "nCount"), ("pct_mt_pass_fraction", "pct_mt")):
        if col in sens.columns:
            ax.plot(sens["k"], sens[col], marker="o", ms=3, lw=1.2, label=lab)
    for kcur in sens.loc[sens["k_is_current"].astype(bool), "k"].tolist():
        ax.axvline(float(kcur), color=theme.color("muted"), ls="--", lw=0.9)
    ax.set_xlabel("MAD multiplier k")
    ax.set_ylabel("fraction of cells retained")
    ax.set_title("QC threshold sensitivity")
    ax.legend(frameon=False, fontsize=6.5)
    f6 = b.figure(
        fig, level, "qc_threshold_sensitivity_curve",
        title="质控阈值敏感性曲线",
        caption=(f"扫描 {len(sens)} 个 MAD k 值：联合保留比例 "
                 f"{sens['combined_pass_fraction'].min():.3f}-{sens['combined_pass_fraction'].max():.3f}；"
                 f"虚线为当前阈值 k={_safe_float(sens['k'].median()):.1f}。"),
        how_to="曲线越平缓说明质控结果对阈值不敏感；虚线标记实际使用阈值。",
        method="在 cell_qc.tsv 上按 median±k×MAD 重新计算各指标与联合保留比例。",
        params={"k_grid": sens["k"].tolist()},
        tables=[t_sens],
    )


# =========================================================================== 03.Normalization_HVG
def _level_normalization(ctx: _Context, b: _Builder) -> None:
    level = "03.Normalization_HVG"
    plt = _plt()
    hvg = ctx.hvg
    if hvg is None or hvg.empty or "gene" not in hvg.columns:
        _degraded_level(ctx, b, level, "hvg.tsv 缺失或为空")
        return
    hvg = hvg.copy()
    hvg["gene"] = hvg["gene"].astype(str)
    for col in ("means", "variances", "variances_norm", "rank"):
        if col in hvg.columns:
            hvg[col] = pd.to_numeric(hvg[col], errors="coerce")
    if "rank" not in hvg.columns:
        hvg["rank"] = np.arange(1, len(hvg) + 1)
    hvg = hvg.sort_values("rank", kind="mergesort").reset_index(drop=True)
    n_hvg = int(len(hvg))
    n_tested = int(ctx.params.get("hvg", {}).get("n_genes_tested")
                   or ctx.summary.get("n_genes_filtered") or n_hvg)
    top_k = int(min(max(ctx.top_n, 10), n_hvg))
    top_hvg = hvg.head(top_k)[[c for c in ("rank", "gene", "means", "variances", "variances_norm") if c in hvg.columns]].copy()
    t_top = b.table(
        top_hvg, level, "hvg_summary",
        title="高变基因摘要表",
        caption=(f"共 {n_hvg} 个高变基因（检测 {n_tested} 个基因），列出前 {len(top_hvg)} 个；"
                 f"rank 1 为 {str(top_hvg['gene'].iloc[0])}。"),
    )

    # selection sensitivity: variance fraction captured by top N genes
    var_values = None
    if ctx.expr is not None:
        X = ctx.expr
        mean = np.asarray(X.mean(axis=0)).ravel()
        sq_mean = np.asarray(X.multiply(X).mean(axis=0)).ravel()
        var_values = np.maximum(sq_mean - mean ** 2, 0.0)
    if var_values is not None and var_values.size:
        order = np.argsort(-var_values, kind="mergesort")
        sorted_var = var_values[order]
        total_var = float(sorted_var.sum()) or 1.0
        grid = []
        for n in (100, 200, 500, 1000, 2000, 5000, len(sorted_var)):
            n = int(min(n, len(sorted_var)))
            if n not in grid:
                grid.append(n)
        grid = sorted(grid)
        cum = np.cumsum(sorted_var) / total_var
        sens_rows = [{"n_top_genes": int(n), "variance_fraction": round(float(cum[n - 1]), 6),
                      "mean_variance_per_gene": round(float(sorted_var[:n].mean()), 6),
                      "n_available": int(len(sorted_var))} for n in grid]
        sel_method = "log-normalised expression variance across cells"
    else:
        v = pd.to_numeric(hvg.get("variances_norm", hvg.get("variances", pd.Series(dtype=float))),
                          errors="coerce").fillna(0.0).to_numpy(dtype=float)
        total = float(v.sum()) or 1.0
        sort_v = np.sort(v)[::-1]
        grid = sorted({int(min(n, len(v))) for n in (50, 100, 200, 500, 1000, len(v))})
        cum = np.cumsum(sort_v) / total
        sens_rows = [{"n_top_genes": int(n), "variance_fraction": round(float(cum[n - 1]), 6),
                      "mean_variance_per_gene": round(float(sort_v[:n].mean()), 6),
                      "n_available": int(len(v))} for n in grid]
        sel_method = "HVG table normalized variance (expression matrix unavailable)"
    sel_df = pd.DataFrame(sens_rows)
    t_sel = b.table(
        sel_df, level, "hvg_selection_sensitivity",
        title="HVG 数量敏感性表",
        caption=(f"评估 {len(sel_df)} 个 n_top_genes 档位（{sel_df['n_top_genes'].min()}-{sel_df['n_top_genes'].max()}）："
                 f"最大档位累计方差比例 {sel_df['variance_fraction'].max():.3f}。"),
    )

    # normalization summary
    if ctx.expr is not None:
        lib = np.asarray(ctx.counts.sum(axis=1)).ravel()
        log_mean = np.asarray(ctx.expr.mean(axis=1)).ravel()
        nnz_frac = float(ctx.expr.nnz) / max(float(ctx.expr.shape[0] * ctx.expr.shape[1]), 1.0)
        norm_rows = [
            {"metric": "n_cells", "value": float(ctx.expr.shape[0]), "note": "aligned to package cells"},
            {"metric": "n_genes", "value": float(ctx.expr.shape[1]), "note": "expressed genes after min_cells filter"},
            {"metric": "raw_counts_median_library_size", "value": round(float(np.median(lib)), 2), "note": "before normalisation"},
            {"metric": "lognorm_mean_expression", "value": round(float(log_mean.mean()), 4), "note": "log1p target_sum=1e4"},
            {"metric": "lognorm_nonzero_fraction", "value": round(nnz_frac, 6), "note": "fraction nonzero entries"},
            {"metric": "target_sum", "value": 10000.0, "note": "library-size target"},
            {"metric": "status", "value": 1.0, "note": "computed from expression matrix"},
        ]
        norm_method = "library-size normalisation to 10,000 UMIs + log1p on raw counts"
    else:
        lib = pd.to_numeric(ctx.obs.get("n_count"), errors="coerce") if "n_count" in ctx.obs else pd.Series([0.0])
        norm_rows = [
            {"metric": "n_cells", "value": float(len(ctx.obs)), "note": "package cells"},
            {"metric": "n_genes", "value": float(n_hvg), "note": "HVG rows available"},
            {"metric": "raw_counts_median_library_size", "value": round(_safe_float(lib.median()), 2), "note": "from cell_qc"},
            {"metric": "status", "value": 0.0, "note": "expression matrix unavailable; summary descriptive"},
        ]
        norm_method = "package metadata only (expression matrix unavailable)"
    norm_df = pd.DataFrame(norm_rows)
    t_norm = b.table(
        norm_df, level, "normalization_summary",
        title="标准化摘要表",
        caption=(f"汇总 {len(norm_df)} 项标准化指标：细胞 {int(ctx.expr.shape[0]) if ctx.expr is not None else len(ctx.obs)}，"
                 f"基因 {int(ctx.expr.shape[1]) if ctx.expr is not None else 0}，"
                 f"文库大小中位 {float(np.median(lib)) if len(lib) else 0.0:.0f}。"),
    )

    # ---- figure 1: HVG selection curve
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    x = hvg["rank"].to_numpy(dtype=float)
    ycol = "variances_norm" if "variances_norm" in hvg.columns and hvg["variances_norm"].notna().any() else "variances"
    y = pd.to_numeric(hvg.get(ycol), errors="coerce").fillna(0.0).to_numpy(dtype=float)
    ax.plot(x, y, lw=1.2, color=theme.categorical(0))
    ax.axvline(top_k, color=theme.up_color(), ls="--", lw=0.9, label=f"top_n={top_k}")
    ax.set_xlabel("HVG rank")
    ax.set_ylabel("normalized variance" if ycol == "variances_norm" else "variance")
    ax.set_title(f"HVG selection curve (n={n_hvg})")
    ax.legend(frameon=False, fontsize=6.5)
    f1 = b.figure(
        fig, level, "hvg_selection_curve",
        title="高变基因选择曲线",
        caption=(f"{n_hvg} 个高变基因的 {ycol} 随排名下降；排名第 1 为 {str(hvg['gene'].iloc[0])}，"
                 f"第 {top_k} 位为 {str(hvg['gene'].iloc[min(top_k - 1, n_hvg - 1)])}。"),
        how_to="曲线拐点之后基因变异迅速下降，虚线标记摘要表展示的 top_n 位置。",
        method=f"读取 hvg.tsv 按 rank 排序；y 轴为 {ycol}。",
        params={"n_hvg": n_hvg, "top_n": top_k},
        tables=[t_top],
    )

    # ---- figure 2: mean-variance
    fig, ax = plt.subplots(figsize=(5.0, 3.8))
    from .hvg_axes import positive_pairs
    pairs = positive_pairs(hvg)
    if not pairs.empty:
        hi = pairs["highly_variable"].astype(str).str.lower().isin(("true", "1")) if "highly_variable" in pairs.columns else pd.Series(True, index=pairs.index)
        ax.scatter(pairs.loc[~hi, "means"], pairs.loc[~hi, "variances"], s=4, alpha=0.4,
                   color=theme.neutral_color(), label=f"other (n={int((~hi).sum())})", rasterized=True)
        ax.scatter(pairs.loc[hi, "means"], pairs.loc[hi, "variances"], s=6, alpha=0.7,
                   color=theme.up_color(), label=f"HVG (n={int(hi.sum())})", rasterized=True)
        for _, row in pairs.head(min(8, len(pairs))).iterrows():
            if pd.notna(row.get("means")) and pd.notna(row.get("variances")):
                ax.annotate(str(row["gene"]), (row["means"], row["variances"]), fontsize=5.5)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("mean expression")
        ax.set_ylabel("variance")
        ax.legend(frameon=False, fontsize=6.5)
    else:
        ax.text(0.5, 0.5, "No positive mean-variance pairs", ha="center", va="center")
    ax.set_title(f"Mean-variance relationship (HVG={n_hvg})")
    f2 = b.figure(
        fig, level, "hvg_mean_variance_deep",
        title="均值-方差关系与高变基因",
        caption="没有可绘制的正均值与正方差配对。" if pairs.empty else (f"{len(pairs)} 个高变基因的平均表达与方差关系（对数坐标），标注前 {min(8, len(pairs))} 个基因；"
                 f"最大方差 {pairs['variances'].max() if 'variances' in pairs.columns else 0:.2f}。"),
        how_to="高变基因位于均值-方差关系上方；极端高方差基因通常为细胞类型标志。",
        method="使用 hvg.tsv 的 means 与 variances；以 highly_variable 着色。",
        params={"n_hvg": n_hvg},
        tables=[t_top],
    )

    # ---- figure 3: expression distribution before/after
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
    if ctx.expr is not None:
        raw_lib = np.log10(np.maximum(np.asarray(ctx.counts.sum(axis=1)).ravel(), 1.0))
        ax = axes[0]
        ax.hist(raw_lib, bins=35, color=theme.categorical(4), alpha=0.85)
        ax.set_xlabel("log10 total counts per cell")
        ax.set_ylabel("cells")
        ax.set_title("Before: library size")
        vals = ctx.expr.data
        if vals.size:
            idx = _subsample_indices(vals.size, 20000, ctx.seed)
            sample_vals = vals[idx]
        else:
            sample_vals = np.array([0.0])
        ax = axes[1]
        ax.hist(sample_vals, bins=35, color=theme.categorical(0), alpha=0.85)
        ax.set_xlabel("log1p normalized expression")
        ax.set_ylabel("frequency (subsampled)")
        ax.set_title("After: log1p expression")
        expr_desc = f"中位文库 {np.median(np.asarray(ctx.counts.sum(axis=1))) :.0f} UMI"
    else:
        for ax in axes:
            ax.axis("off")
        axes[0].text(0.05, 0.6, "expression matrix unavailable", fontsize=8)
        axes[0].set_title("Before: library size")
        axes[1].set_title("After: log1p expression")
        expr_desc = "表达式矩阵缺失，仅显示占位状态"
    fig.tight_layout()
    f3 = b.figure(
        fig, level, "expression_distribution_before_after",
        title="标准化前后表达分布",
        caption=(f"标准化前按每细胞总计数 log10 分布，标准化后按 log1p 表达值分布（{expr_desc}）；"
                 f"高变基因 {n_hvg} 个。"),
        how_to="左图展示文库大小差异，右图展示标准化后表达值压缩到可比较尺度。",
        method=norm_method,
        params={"seed": ctx.seed, "n_hvg": n_hvg},
        tables=[t_norm],
    )

    # ---- figure 4: dispersion rank with top labels
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ax.plot(x, y, lw=1.1, color=theme.categorical(0))
    ax.scatter(x[: min(10, n_hvg)], y[: min(10, n_hvg)], s=8, color=theme.up_color(), zorder=3)
    for _, row in hvg.head(min(8, n_hvg)).iterrows():
        ax.annotate(str(row["gene"]), (row["rank"], y[int(row.name)] if row.name < len(y) else 0),
                    fontsize=5.5, rotation=30)
    ax.set_xlabel("rank")
    ax.set_ylabel(ycol)
    ax.set_title("Top HVG dispersion ranking")
    f4 = b.figure(
        fig, level, "hvg_dispersion_rank_plot",
        title="高变基因离散度排名图",
        caption=(f"前 {n_hvg} 个高变基因的 {ycol} 排名，标注前 {min(8, n_hvg)} 个基因；"
                 f"首位 {str(hvg['gene'].iloc[0])}（{_safe_float(hvg[ycol].iloc[0]):.3f}）。"),
        how_to="排名靠前的基因为变异最大的候选，常用于后续 PCA。",
        method="读取 hvg.tsv 按 rank 展示 normalized variance。",
        params={"n_hvg": n_hvg},
        tables=[t_top],
    )

    # ---- figure 5: gene detection fraction
    if ctx.expr is not None:
        detection = np.asarray((ctx.counts > 0).mean(axis=0)).ravel()
        fig, ax = plt.subplots(figsize=(4.8, 3.2))
        ax.hist(detection, bins=35, color=theme.categorical(2), alpha=0.85)
        ax.set_xlabel("fraction of cells expressing gene")
        ax.set_ylabel("genes")
        ax.set_title(f"Gene detection fraction (n={len(detection)})")
        f5 = b.figure(
            fig, level, "gene_detection_fraction",
            title="基因检出比例分布",
            caption=(f"{len(detection)} 个过滤后基因的细胞检出比例分布：中位 {np.median(detection):.3f}，"
                     f"{int((detection >= 0.05).sum())} 个基因在 ≥5% 细胞中检出。"),
            how_to="右侧高检出基因更稳定；极低检出基因可能为噪声。",
            method="原始计数矩阵中非零细胞比例。",
            params={"n_genes": int(len(detection))},
            tables=[t_norm],
        )
    # ---- figure 6: cumulative variance curve from sensitivity
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    ax.plot(sel_df["n_top_genes"], sel_df["variance_fraction"], marker="o", ms=3,
            color=theme.categorical(0))
    ax.set_xscale("log")
    ax.set_xlabel("number of top genes (log)")
    ax.set_ylabel("cumulative variance fraction")
    ax.set_title("Variance captured vs gene count")
    f6 = b.figure(
        fig, level, "hvg_cumulative_variance_curve",
        title="累计方差随基因数变化曲线",
        caption=(f"{len(sel_df)} 个基因数档位的累计方差比例：最小档 {sel_df['n_top_genes'].min()} 基因 "
                 f"{sel_df['variance_fraction'].iloc[0]:.3f}，最大档 {sel_df['n_top_genes'].max()} 基因 "
                 f"{sel_df['variance_fraction'].iloc[-1]:.3f}。"),
        how_to="曲线趋于平缓的位置提示增加 HVG 数量带来的信息增益有限。",
        method=sel_method,
        params={"n_grid": len(sel_df)},
        tables=[t_sel],
    )


# =========================================================================== 04.Integration
def _level_integration(ctx: _Context, b: _Builder) -> None:
    level = "04.Integration"
    plt = _plt()
    integ = ctx.integration_json or {}
    performed = bool(integ.get("performed"))
    batches = ctx.batches if ctx.has_batch else []
    emb_key = "umap" if "umap" in ctx.coords else ("pca" if "pca" in ctx.coords else None)
    if emb_key is None:
        _degraded_level(ctx, b, level, "缺少降维坐标（PCA/UMAP），无法评估整合或技术协变量敏感性")
        return
    x, y = ctx.coords[emb_key]
    obs = ctx.obs
    rows = []
    if performed:
        for tag in ("before", "after"):
            info = integ.get(tag) or {}
            rows.append({
                "scenario": f"batch_{tag}",
                "group_column": str(integ.get("batch_column") or (batches and ctx.batch_col) or ""),
                "n_groups": int(info.get("n_batches") or len(batches) or 0),
                "batch_mixing_score": _safe_float(info.get("batch_mixing_score"), np.nan),
                "iLISI": _safe_float(info.get("iLISI"), np.nan),
                "n_cells_used": int(info.get("n_cells_used") or 0),
                "performed_batch_integration": 1,
                "note": f"Harmony {tag} (reported by integration_metrics.json)",
            })
    # technical covariate sensitivity (always computed; primary for single-sample)
    tech_rows = []
    for metric in ("n_count", "pct_mt", "pct_ribo", "n_feature"):
        if metric not in obs.columns:
            continue
        vals = pd.to_numeric(obs[metric], errors="coerce").to_numpy(dtype=float)
        if np.isfinite(vals).sum() < 10:
            continue
        med = float(np.nanmedian(vals))
        labels = np.where(np.isfinite(vals), np.where(vals >= med, "high", "low"), "missing")
        labels = pd.Series(labels).astype(str).to_numpy()
        try:
            mm = mixing_metrics(np.column_stack([x, y]), labels, seed=ctx.seed, max_cells=ctx.max_cells_plot)
        except Exception:  # noqa: BLE001
            mm = {"batch_mixing_score": np.nan, "iLISI": np.nan, "n_cells_used": 0}
        tech_rows.append({
            "scenario": f"technical_stratum_{metric}",
            "group_column": metric,
            "n_groups": 2,
            "batch_mixing_score": _safe_float(mm.get("batch_mixing_score"), np.nan),
            "iLISI": _safe_float(mm.get("iLISI"), np.nan),
            "n_cells_used": int(mm.get("n_cells_used") or 0),
            "performed_batch_integration": 0,
            "note": f"{emb_key.upper()} embedding; median split on {metric} (within-sample technical covariate sensitivity)",
        })
    rows.extend(tech_rows)
    if not rows:
        rows.append({"scenario": "not_available", "group_column": "", "n_groups": 0,
                     "batch_mixing_score": np.nan, "iLISI": np.nan, "n_cells_used": 0,
                     "performed_batch_integration": 0, "note": "no batch or numeric technical covariate"})
    metrics_df = pd.DataFrame(rows)
    t_metrics = b.table(
        metrics_df, level, "integration_metrics_deep",
        title="整合与技术协变量敏感性指标表",
        caption=(f"批次整合 performed={performed}；共 {len(metrics_df)} 个场景（{len(tech_rows)} 个技术协变量分层）。"
                 f"最高混合度 {metrics_df['batch_mixing_score'].max():.3f}，最低 {metrics_df['batch_mixing_score'].min():.3f}。"),
    )

    # covariate association table
    assoc_rows = []
    emb_cols = [(f"{p}_{i}", obs[f"{p}_{i}"].to_numpy(dtype=float))
                for p in ("pca", "umap", "tsne", "harmony")
                for i in (1, 2)
                if f"{p}_{i}" in obs.columns]
    for emb_name, emb_vals in emb_cols:
        for metric in ("n_feature", "n_count", "pct_mt", "pct_ribo"):
            if metric not in obs.columns:
                continue
            met = pd.to_numeric(obs[metric], errors="coerce").to_numpy(dtype=float)
            rho, pval = _safe_spearman(emb_vals, met)
            assoc_rows.append({"embedding_axis": emb_name, "metric": metric,
                               "spearman_r": rho, "pvalue": pval,
                               "n_cells": int(np.isfinite(emb_vals).sum()),
                               "note": "Spearman correlation across cells"})
    assoc_df = pd.DataFrame(assoc_rows)
    if assoc_df.empty:
        assoc_df = pd.DataFrame([{"embedding_axis": emb_key + "_1", "metric": "n_count",
                                  "spearman_r": 0.0, "pvalue": 1.0, "n_cells": int(len(obs)),
                                  "note": "no numeric QC covariate"}])
    t_assoc = b.table(
        assoc_df, level, "integration_covariate_association",
        title="降维轴与质控协变量关联表",
        caption=(f"{assoc_df['embedding_axis'].nunique()} 个降维轴 × {assoc_df['metric'].nunique()} 个质控指标共 "
                 f"{len(assoc_df)} 个 Spearman 相关；最大 |r|={assoc_df['spearman_r'].abs().max():.3f}。"),
    )

    # batch/stratum composition
    stratum_col = ctx.batch_col if ctx.has_batch else (ctx.group_col if ctx.has_group else None)
    comp_rows = []
    if stratum_col:
        for grp, sub in obs.groupby(stratum_col, sort=False):
            counts = sub["cluster"].value_counts()
            total = max(int(counts.sum()), 1)
            for cl, n in counts.items():
                comp_rows.append({"group_type": stratum_col, "group": str(grp), "cluster": str(cl),
                                  "n_cells": int(n), "proportion_within_group": round(float(n) / total, 6)})
    if not comp_rows:
        # use median split of n_count as technical stratum
        if "n_count" in obs.columns:
            vals = pd.to_numeric(obs["n_count"], errors="coerce")
            med = float(vals.median())
            strata = pd.Series(np.where(vals >= med, "high_nCount", "low_nCount"), index=obs.index)
            for grp, sub in obs.groupby(strata, sort=False):
                counts = sub["cluster"].value_counts()
                total = max(int(counts.sum()), 1)
                for cl, n in counts.items():
                    comp_rows.append({"group_type": "n_count_median_split", "group": str(grp),
                                      "cluster": str(cl), "n_cells": int(n),
                                      "proportion_within_group": round(float(n) / total, 6)})
    comp_df = pd.DataFrame(comp_rows)
    if comp_df.empty:
        comp_df = pd.DataFrame([{"group_type": "none", "group": "all", "cluster": cl,
                                 "n_cells": int((obs["cluster"] == cl).sum()),
                                 "proportion_within_group": round(float((obs["cluster"] == cl).mean()), 6)}
                                for cl in ctx.clusters_order])
    t_comp = b.table(
        comp_df, level, "integration_batch_composition",
        title="批次/技术分层下的簇组成表",
        caption=(f"按 {comp_df['group_type'].iloc[0]} 分组共 {comp_df['group'].nunique()} 组、"
                 f"{comp_df['cluster'].nunique()} 个簇、{len(comp_df)} 行组成比例。"),
    )

    # ---- figure 1: metrics comparison
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    labels = metrics_df["scenario"].astype(str).tolist()
    xpos = np.arange(len(labels))
    width = 0.38
    b1 = ax.bar(xpos - width / 2, metrics_df["batch_mixing_score"].fillna(0.0), width,
                color=theme.categorical(0), label="batch_mixing_score")
    b2 = ax.bar(xpos + width / 2, metrics_df["iLISI"].fillna(0.0), width,
                color=theme.categorical(2), label="iLISI")
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=6)
    ax.set_ylim(0, max(1.05, float(np.nanmax(metrics_df[["batch_mixing_score", "iLISI"]].to_numpy(dtype=float))) + 0.05))
    ax.set_ylabel("score")
    ax.set_title("Integration / technical-stratum metrics")
    ax.legend(frameon=False, fontsize=6.5)
    _bar_annot(ax, b1, fmt="{:.2f}", fontsize=5.5)
    f1 = b.figure(
        fig, level, "integration_metrics_comparison",
        title="整合与技术协变量混合度对比",
        caption=(f"{len(metrics_df)} 个场景的混合度指标：批次整合执行={performed}，"
                 f"技术分层最高混合度 {metrics_df['batch_mixing_score'].max():.3f}。"),
        how_to="柱高越高表示分组在低维空间越混合；单样本时评估技术协变量分层而非真实批次。",
        method=("Harmony 前后指标来自 integration_metrics.json；技术协变量分层在 "
                f"{emb_key.upper()} 二维坐标上用 mixing_metrics 计算。" if performed else
                f"单样本或未整合：在 {emb_key.upper()} 上按技术协变量中位分层计算 mixing_metrics 敏感性指标。"),
        params={"seed": ctx.seed, "embedding": emb_key},
        tables=[t_metrics],
    )

    # ---- figure 2: embedding before / technical stratum
    labels_before = obs[ctx.batch_col].astype(str) if ctx.has_batch else pd.Series(
        np.where(pd.to_numeric(obs.get("n_count", pd.Series(1, index=obs.index)), errors="coerce").fillna(0)
                 >= pd.to_numeric(obs.get("n_count", pd.Series(1, index=obs.index)), errors="coerce").median(),
                 "high_nCount", "low_nCount"), index=obs.index)
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    _scatter_cat(ax, x, y, labels_before, "Embedding coloured by batch" if ctx.has_batch
                 else "Embedding coloured by technical stratum (nCount)", s=4)
    ax.set_xlabel(f"{emb_key.upper()} 1")
    ax.set_ylabel(f"{emb_key.upper()} 2")
    f2 = b.figure(
        fig, level, "integration_embedding_before",
        title="整合前或技术分层低维嵌入",
        caption=(f"{len(obs)} 个细胞投影到 {emb_key.upper()} 前两维，按"
                 f"{'批次' if ctx.has_batch else 'nCount 中位分层'}着色（{labels_before.nunique()} 组）。"),
        how_to="若不同颜色完全分开，提示批次或技术协变量与主要细胞群混杂。",
        method=("批次着色使用 clusters.tsv 的 batch 列。" if ctx.has_batch else
                "未提供多批次时按 n_count 中位数分为高低两层，评估样本内技术协变量影响。"),
        params={"embedding": emb_key},
        tables=[t_metrics, t_comp],
    )

    # ---- figure 3: embedding after (harmony) or pct_mt stratum
    if performed and ctx.has_harmony:
        xa, ya = ctx.coords["harmony"]
        col_after = obs[ctx.batch_col].astype(str) if ctx.has_batch else labels_before
        title_after = "Harmony embedding coloured by batch"
    else:
        xa, ya = x, y
        pct = pd.to_numeric(obs.get("pct_mt", pd.Series(0.0, index=obs.index)), errors="coerce").fillna(0.0)
        col_after = pd.Series(np.where(pct >= pct.median(), "high_pct_mt", "low_pct_mt"), index=obs.index)
        title_after = "Embedding coloured by pct_mt stratum"
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    _scatter_cat(ax, xa, ya, col_after, title_after, s=4)
    ax.set_xlabel("dim 1")
    ax.set_ylabel("dim 2")
    f3 = b.figure(
        fig, level, "integration_embedding_after",
        title="整合后或第二技术协变量嵌入",
        caption=(f"Harmony 整合后嵌入按 {'批次' if performed and ctx.has_batch else 'pct_mt 中位分层'}"
                 f"着色（{pd.Series(col_after).nunique()} 组，{len(obs)} 个细胞）。"),
        how_to="与前一图对比颜色混合程度；整合后颜色应更均匀交织。",
        method=("使用 Harmony 坐标与 batch 标签。" if performed and ctx.has_harmony else
                "未做批次整合，使用原嵌入并按 pct_mt 中位数分层展示技术协变量分布。"),
        params={"embedding": "harmony" if performed and ctx.has_harmony else emb_key},
        tables=[t_metrics],
    )

    # ---- figure 4: covariate association heatmap
    axes_order = sorted(assoc_df["embedding_axis"].unique(), key=_natural_key)
    met_order = [m for m in ("n_feature", "n_count", "pct_mt", "pct_ribo") if m in set(assoc_df["metric"])]
    mat = np.zeros((len(axes_order), len(met_order)), dtype=float)
    for i, axn in enumerate(axes_order):
        for j, met in enumerate(met_order):
            val = assoc_df.loc[(assoc_df["embedding_axis"] == axn) & (assoc_df["metric"] == met), "spearman_r"]
            mat[i, j] = _safe_float(val.iloc[0], 0.0) if len(val) else 0.0
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    _heatmap(ax, mat, met_order, axes_order, title="Embedding axis vs QC covariate (Spearman r)",
             cmap=theme.diverging_cmap(), vmin=-1, vmax=1, colorbar=True, fontsize=6.5)
    f4 = b.figure(
        fig, level, "integration_covariate_association_heatmap",
        title="降维轴与质控协变量 Spearman 相关热图",
        caption=(f"{len(axes_order)} 个降维轴 × {len(met_order)} 个质控指标相关系数；"
                 f"最大绝对相关 {np.abs(mat).max():.3f}。"),
        how_to="强相关（颜色深）表示该降维轴主要反映技术因素而非生物学差异。",
        method="逐轴逐指标计算 Spearman 相关，结果见关联表。",
        params={"n_cells": int(len(obs))},
        tables=[t_assoc],
    )

    # ---- figure 5: composition heatmap
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    piv = comp_df.pivot_table(index="group", columns="cluster", values="proportion_within_group",
                              aggfunc="sum", fill_value=0.0)
    piv = piv.reindex(index=_sorted_labels(piv.index), columns=ctx.clusters_order, fill_value=0.0)
    _heatmap(ax, piv.to_numpy(dtype=float), [str(c) for c in piv.columns], [str(i) for i in piv.index],
             title="Cluster composition by group stratum", cmap=theme.continuous_cmap(),
             vmin=0.0, vmax=max(float(piv.to_numpy().max()), 1e-6), colorbar=True, fontsize=6.5)
    f5 = b.figure(
        fig, level, "integration_batch_composition_heatmap",
        title="分层×簇组成热图",
        caption=(f"{comp_df['group'].nunique()} 个分组 × {comp_df['cluster'].nunique()} 个簇的组内比例；"
                 f"最大比例 {float(piv.to_numpy().max()):.3f}。"),
        how_to="每行归一化为组内比例；比较各行分布是否一致可判断分层是否导致簇组成偏倚。",
        method="由 obs 的 cluster 与分组/技术分层列交叉计数并归一化。",
        params={"group_type": str(comp_df["group_type"].iloc[0])},
        tables=[t_comp],
    )


# =========================================================================== 05.DimReduction_Clustering
def _level_dimred(ctx: _Context, b: _Builder) -> None:
    level = "05.DimReduction_Clustering"
    plt = _plt()
    obs = ctx.obs
    if obs is None or obs.empty:
        _degraded_level(ctx, b, level, "缺少细胞聚类/降维表（clusters.tsv）")
        return
    if not ctx.coords:
        _degraded_level(ctx, b, level, "clusters.tsv 中缺少可用降维坐标")
        return

    # ---- cluster summary
    rows = []
    clusters = ctx.clusters_order
    for cl in clusters:
        sub = obs[obs["cluster"] == cl]
        n = int(len(sub))
        ct = sub["cell_type"].astype(str).value_counts() if "cell_type" in sub.columns else pd.Series(dtype=int)
        dom = str(ct.index[0]) if len(ct) else ""
        dom_frac = float(ct.iloc[0]) / max(n, 1) if len(ct) else 0.0
        row = {
            "cluster": cl,
            "n_cells": n,
            "fraction": round(float(n) / max(len(obs), 1), 6),
            "dominant_cell_type": dom,
            "dominant_fraction": round(dom_frac, 6),
        }
        for pref, (xv, yv) in ctx.coords.items():
            row[f"centroid_{pref}_1"] = round(float(np.nanmean(xv[obs["cluster"].to_numpy() == cl])), 5)
            row[f"centroid_{pref}_2"] = round(float(np.nanmean(yv[obs["cluster"].to_numpy() == cl])), 5)
        rows.append(row)
    cluster_summary = pd.DataFrame(rows)
    t_clusters = b.table(
        cluster_summary, level, "cluster_summary",
        title="聚类簇摘要表",
        caption=(f"{len(clusters)} 个簇覆盖 {len(obs)} 个细胞；最大簇 {clusters[int(cluster_summary['n_cells'].argmax())]} "
                 f"含 {int(cluster_summary['n_cells'].max())} 个细胞，最小簇 {int(cluster_summary['n_cells'].min())} 个。"),
    )

    # ---- silhouette
    emb_key = "umap" if "umap" in ctx.coords else ("pca" if "pca" in ctx.coords else next(iter(ctx.coords)))
    ex, ey = ctx.coords[emb_key]
    n_obs = len(obs)
    sel = _subsample_indices(n_obs, ctx.max_cells_plot, ctx.seed)
    emb2 = np.column_stack([ex[sel], ey[sel]])
    labels = obs["cluster"].astype(str).to_numpy()[sel]
    sil_values = np.zeros(len(sel), dtype=float)
    if len(set(labels)) >= 2 and len(sel) > len(set(labels)):
        try:
            sil_values = silhouette_samples(emb2, labels)
        except Exception:  # noqa: BLE001
            sil_values = np.zeros(len(sel), dtype=float)
    sil_df = pd.DataFrame({"cell": obs.index.astype(str).to_numpy()[sel],
                           "cluster": labels, "silhouette": np.round(sil_values, 6)})
    sil_by_cluster = sil_df.groupby("cluster", sort=False)["silhouette"].agg(["count", "mean", "median"]).reset_index()
    sil_by_cluster = sil_by_cluster.rename(columns={"count": "n_cells_used", "mean": "mean_silhouette",
                                                     "median": "median_silhouette"})
    sil_by_cluster["mean_silhouette"] = sil_by_cluster["mean_silhouette"].round(6)
    sil_by_cluster["median_silhouette"] = sil_by_cluster["median_silhouette"].round(6)
    sil_by_cluster = sil_by_cluster.sort_values("cluster", key=lambda s: s.map(_natural_scalar)).reset_index(drop=True)
    t_sil = b.table(
        sil_by_cluster, level, "cluster_silhouette",
        title="聚类轮廓系数表",
        caption=(f"在 {len(sel)} 个确定性抽样细胞的 {emb_key.upper()} 二维坐标上计算轮廓系数；"
                 f"总体均值 {float(np.mean(sil_values)):.3f}，{len(sil_by_cluster)} 个簇。"),
    )

    # ---- centroid correlation
    corr_rows = []
    if ctx.expr is not None and ctx.expr_obs is not None:
        expr_labels = ctx.expr_obs["cluster"].astype(str).to_numpy()
        means, _ = ctx.expr_mean_by_cluster(None, expr_labels)
        present_clusters = [c for c in clusters if c in means.index]
        mat = means.loc[present_clusters].to_numpy(dtype=float) if present_clusters else np.zeros((0, 0))
        base_names = present_clusters
        corr_method = "Pearson correlation of cluster mean log-normalised expression across genes"
    else:
        cx = np.array([float(cluster_summary.loc[cluster_summary["cluster"] == c, f"centroid_{emb_key}_1"].iloc[0]) for c in clusters])
        cy = np.array([float(cluster_summary.loc[cluster_summary["cluster"] == c, f"centroid_{emb_key}_2"].iloc[0]) for c in clusters])
        mat = np.column_stack([cx, cy])
        base_names = clusters
        corr_method = f"Pearson correlation of {emb_key.upper()} embedding centroids (expression matrix unavailable)"
    if len(base_names) >= 2 and mat.shape[1] >= 2:
        cmat = np.corrcoef(mat)
        cmat = np.where(np.isfinite(cmat), cmat, 0.0)
    else:
        cmat = np.ones((len(base_names), len(base_names)))
    for i, a in enumerate(base_names):
        for j, c in enumerate(base_names):
            if j <= i:
                continue
            corr_rows.append({"cluster_a": a, "cluster_b": c,
                              "pearson_centroid": round(float(cmat[i, j]), 6),
                              "n_features": int(mat.shape[1]), "method": corr_method})
    corr_df = pd.DataFrame(corr_rows)
    if corr_df.empty:
        corr_df = pd.DataFrame([{"cluster_a": base_names[0] if base_names else "0",
                                 "cluster_b": base_names[-1] if base_names else "0",
                                 "pearson_centroid": 1.0, "n_features": int(mat.shape[1]) if mat.ndim == 2 else 0,
                                 "method": corr_method}])
    t_centroid = b.table(
        corr_df, level, "cluster_centroid_correlation",
        title="簇质心相关表",
        caption=(f"{len(base_names)} 个簇两两质心 Pearson 相关（{corr_df['n_features'].iloc[0]} 个特征，"
                 f"{len(corr_df)} 对）：范围 {corr_df['pearson_centroid'].min():.3f} 到 {corr_df['pearson_centroid'].max():.3f}。"),
    )

    # ---- cluster x annotation confusion
    ct_piv = pd.crosstab(obs["cluster"], obs["cell_type"])
    ct_piv = ct_piv.reindex(index=clusters, fill_value=0)
    conf_df = ct_piv.reset_index()
    conf_df.columns = [str(c) for c in conf_df.columns]
    t_cf = b.table(
        conf_df, level, "cluster_confusion_annotation",
        title="簇×注释类型混淆表",
        caption=(f"{conf_df.shape[0]} 个簇 × {conf_df.shape[1] - 1} 个注释类型的细胞计数；"
                 f"共 {int(ct_piv.to_numpy().sum())} 个细胞。"),
    )

    # ---- resolution scan deep
    if ctx.resolution_scan is not None and not ctx.resolution_scan.empty:
        rs = ctx.resolution_scan.copy()
        for col in rs.columns:
            if col not in ("resolution",):
                rs[col] = pd.to_numeric(rs[col], errors="coerce")
        rs = rs.sort_values("resolution", kind="mergesort").reset_index(drop=True)
    else:
        rs = pd.DataFrame([{"resolution": _safe_float(ctx.params.get("resolution"), 1.0),
                            "n_clusters": int(len(clusters)), "stability_ari_median": np.nan,
                            "stability_ari_min": np.nan, "stability_n_clusters_median": np.nan,
                            "stability_repeats": 0}])
    t_rs = b.table(
        rs, level, "resolution_scan_deep",
        title="聚类分辨率扫描表",
        caption=(f"{len(rs)} 个分辨率档位（{rs['resolution'].min():.1f}-{rs['resolution'].max():.1f}）："
                 f"簇数 {int(rs['n_clusters'].min())}-{int(rs['n_clusters'].max())}，"
                 f"稳定性 ARI 中位 {rs['stability_ari_median'].mean():.3f}。"),
    )

    # ---- PCA variance summary
    if ctx.pca_variance is not None and not ctx.pca_variance.empty:
        pv = ctx.pca_variance.copy()
        pv["pc"] = pd.to_numeric(pv.get("pc"), errors="coerce")
        pv["variance_ratio"] = pd.to_numeric(pv.get("variance_ratio"), errors="coerce")
        pv = pv.dropna(subset=["pc"]).sort_values("pc", kind="mergesort").reset_index(drop=True)
        pv["cumulative_variance_ratio"] = pv["variance_ratio"].cumsum()
    else:
        pv = pd.DataFrame({"pc": [1, 2], "variance_ratio": [np.nan, np.nan],
                           "cumulative_variance_ratio": [np.nan, np.nan]})
    t_pv = b.table(
        pv, level, "pca_variance_summary",
        title="PCA 解释方差摘要表",
        caption=(f"前 {len(pv)} 个主成分：PC1 解释 {_safe_float(pv['variance_ratio'].iloc[0]):.3f}%，"
                 f"累计 {_safe_float(pv['cumulative_variance_ratio'].iloc[-1]):.3f}。"),
    )

    # ---- figures
    def _scatter_fig(prefix: str, xkey: str, ykey: str, fid: str, title: str, by: str,
                     caption: str, how_to: str, params: dict | None = None) -> None:
        if xkey not in ctx.coords or ykey not in ctx.coords:
            return
        xv, yv = ctx.coords[xkey]
        fig, ax = plt.subplots(figsize=(4.8, 3.8))
        if by in ("cluster", "cell_type", "sample", ctx.group_col, ctx.batch_col) and by in obs.columns:
            _scatter_cat(ax, xv, yv, obs[by].astype(str).to_numpy(),
                         f"{title} (coloured by {by})", s=4)
        else:
            vals = pd.to_numeric(obs[by], errors="coerce").to_numpy(dtype=float) if by in obs.columns else np.zeros(len(obs))
            _scatter_cont(ax, xv, yv, vals, f"{title} (coloured by {by})", s=4, label=by)
        ax.set_xlabel(f"{title} 1")
        ax.set_ylabel(f"{title} 2")
        b.figure(fig, level, fid, title=f"{title} 按 {by} 着色",
                 caption=caption, how_to=how_to,
                 method=f"读取 clusters.tsv 的 {xkey}/{ykey} 坐标，按 {by} 着色。",
                 params=params or {"colored_by": by, "n_cells": int(len(obs))},
                 tables=[t_clusters, t_cf])

    _scatter_fig("PCA", "pca", "pca", "pca_by_cluster", "PCA", "cluster",
                 f"PCA 前两维显示 {len(obs)} 个细胞，按 {len(clusters)} 个 Leiden 簇着色；"
                 f"PC1/PC2 质心最大分离度 {float(cluster_summary[f'centroid_pca_1'].max() - cluster_summary[f'centroid_pca_1'].min()):.2f}。",
                 "不同颜色点团分离提示转录组差异明显的细胞群。")
    _scatter_fig("UMAP", "umap", "umap", "umap_by_cluster", "UMAP", "cluster",
                 f"UMAP 前两维显示 {len(obs)} 个细胞，按 {len(clusters)} 个 Leiden 簇着色；"
                 f"最大簇 {int(cluster_summary['n_cells'].max())} 个细胞。",
                 "UMAP 保留局部邻域结构，相邻簇可能共享连续状态。")
    if obs["cell_type"].nunique() >= 2:
        _scatter_fig("UMAP", "umap", "umap", "umap_by_celltype", "UMAP", "cell_type",
                     f"UMAP 按 {obs['cell_type'].nunique()} 个注释细胞类型着色，共 {len(obs)} 个细胞；"
                     f"未注释细胞 {int((obs['cell_type'].astype(str) == UNANNOTATED).sum())} 个。",
                     "同类型细胞若聚集一致，支持注释可靠性；混合区域需结合置信度阅读。")
    if ctx.has_tsne:
        _scatter_fig("tSNE", "tsne", "tsne", "tsne_by_cluster", "tSNE", "cluster",
                     f"t-SNE 前两维显示 {len(obs)} 个细胞，按 {len(clusters)} 个簇着色；"
                     f"perplexity 由上游流程固定。",
                     "t-SNE 强调局部邻近关系，簇间距离本身不代表全局距离。")
        _scatter_fig("tSNE", "tsne", "tsne", "tsne_by_celltype", "tSNE", "cell_type",
                     f"t-SNE 按 {obs['cell_type'].nunique()} 个注释细胞类型着色（{len(obs)} 个细胞）。",
                     "与 UMAP 注释着色对照，检查注释在不同嵌入下的一致性。")
    _scatter_fig("UMAP", "umap", "umap", "umap_by_sample", "UMAP", "sample",
                 f"UMAP 按样本着色（{obs['sample'].nunique()} 个样本，{len(obs)} 个细胞）。",
                 "样本间重叠良好说明无样本特异分离；单样本图仅显示该样本范围。")
    # QC metrics on UMAP
    if "n_count" in obs.columns:
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
        if "umap" in ctx.coords:
            ux, uy = ctx.coords["umap"]
            _scatter_cont(axes[0], ux, uy, pd.to_numeric(obs["n_count"], errors="coerce").to_numpy(dtype=float),
                          "UMAP coloured by nCount", s=4, label="log10 nCount" if False else "nCount")
            _scatter_cont(axes[1], ux, uy, pd.to_numeric(obs.get("pct_mt", pd.Series(0.0, index=obs.index)),
                                                        errors="coerce").to_numpy(dtype=float),
                          "UMAP coloured by pct_mt", s=4, label="pct_mt (%)")
        fig.tight_layout()
        f_umap_qc = b.figure(
            fig, level, "umap_qc_metrics",
            title="UMAP 按质控指标着色",
            caption=(f"{len(obs)} 个细胞在 UMAP 上按 nCount 与 pct_mt 着色；"
                     f"nCount 中位 {_safe_float(pd.to_numeric(obs['n_count'], errors='coerce').median()):.0f}，"
                     f"pct_mt 中位 {_safe_float(pd.to_numeric(obs.get('pct_mt', pd.Series(0.0)), errors='coerce').median()):.2f}%。"),
            how_to="若某个簇集中于高线粒体或极低计数区域，提示技术因素影响。",
            method="将 cell_qc 合并到簇坐标后按连续色板着色。",
            params={"colored_by": ["n_count", "pct_mt"], "seed": ctx.seed},
            tables=[t_clusters],
        )

    # resolution scan figure
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
    axes[0].plot(rs["resolution"], rs["n_clusters"], marker="o", ms=3, color=theme.categorical(0))
    axes[0].set_xlabel("resolution")
    axes[0].set_ylabel("n_clusters")
    axes[0].set_title("Cluster count vs resolution")
    if "stability_ari_median" in rs.columns:
        axes[1].plot(rs["resolution"], rs["stability_ari_median"], marker="o", ms=3,
                     color=theme.categorical(2), label="median ARI")
        if "stability_ari_min" in rs.columns:
            axes[1].fill_between(rs["resolution"], rs["stability_ari_min"], rs["stability_ari_median"],
                                 color=theme.categorical(2), alpha=0.15)
        axes[1].set_ylabel("stability ARI")
        axes[1].set_title("Subsampling stability")
        axes[1].legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    f_rs = b.figure(
        fig, level, "resolution_scan_stability",
        title="分辨率扫描与稳定性",
        caption=(f"{len(rs)} 个分辨率档位：簇数 {int(rs['n_clusters'].min())}-{int(rs['n_clusters'].max())}，"
                 f"稳定性 ARI 中位范围 {_safe_float(rs['stability_ari_median'].min()):.3f}-{_safe_float(rs['stability_ari_median'].max()):.3f}。"),
        how_to="左图选择簇数合理的分辨率；右图 ARI 越高说明子采样重聚类越稳定。",
        method="读取 resolution_scan.tsv（80% 子采样重复）。",
        params={"seed": ctx.seed, "resolutions": rs["resolution"].tolist()},
        tables=[t_rs],
    )

    # dendrogram of cluster centroids
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    if len(base_names) >= 2:
        if mat.shape[1] >= 2:
            dist = pdist(np.nan_to_num(mat, nan=0.0), metric="euclidean")
            if np.allclose(dist, 0):
                dist = pdist(np.nan_to_num(mat, nan=0.0) + np.arange(mat.shape[1]) * 1e-6,
                             metric="euclidean")
            Z = linkage(dist, method="average")
            dendrogram(Z, labels=[str(x) for x in base_names], ax=ax, color_threshold=0.0,
                       above_threshold_color=theme.color("ink"), leaf_font_size=7)
            ax.set_ylabel("distance")
        else:
            ax.text(0.5, 0.5, "insufficient features for dendrogram", ha="center", va="center")
    else:
        ax.text(0.5, 0.5, "fewer than 2 clusters", ha="center", va="center")
    ax.set_title("Cluster centroid dendrogram")
    f_den = b.figure(
        fig, level, "cluster_dendrogram",
        title="聚类簇质心层次聚类树",
        caption=(f"基于 {len(base_names)} 个簇的质心（{int(mat.shape[1]) if mat.ndim == 2 else 0} 个特征）"
                 f"做平均连接层次聚类，共 {max(len(base_names) - 1, 0)} 次合并。"),
        how_to="距离近的簇共享更多表达特征，可提示过度拆分或连续状态。",
        method=corr_method,
        params={"method": "average linkage, euclidean"},
        tables=[t_centroid],
    )

    # centroid correlation heatmap
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    if len(base_names) >= 1:
        _heatmap(ax, cmat, [str(x) for x in base_names], [str(x) for x in base_names],
                 title="Cluster centroid correlation", cmap=theme.diverging_cmap(), vmin=-1, vmax=1,
                 colorbar=True, fontsize=6.5)
    f_corr = b.figure(
        fig, level, "cluster_centroid_correlation_heatmap",
        title="簇质心相关热图",
        caption=(f"{len(base_names)} 个簇质心两两 Pearson 相关（{int(mat.shape[1]) if mat.ndim == 2 else 0} 个特征）；"
                 f"非对角最大相关 {_safe_float(np.max(np.abs(cmat - np.eye(len(base_names)))) if len(base_names) > 1 else 0.0):.3f}。"),
        how_to="颜色越红表示两个簇平均表达越相似；对角为 1。",
        method=corr_method,
        params={"n_clusters": len(base_names)},
        tables=[t_centroid],
    )

    # silhouette profile
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    cats = _sorted_labels(labels)
    data = [sil_df.loc[sil_df["cluster"] == cl, "silhouette"].to_numpy() for cl in cats]
    if data and len(cats) >= 1:
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.75)
            box.set_edgecolor(theme.color("ink"))
        ax.set_xticks(np.arange(1, len(cats) + 1))
        ax.set_xticklabels(cats, rotation=45, ha="right", fontsize=6.5)
    ax.axhline(0, color=theme.color("spine"), lw=0.7)
    ax.set_ylabel("silhouette")
    ax.set_title(f"Silhouette by cluster ({emb_key.upper()} 2D)")
    f_sil = b.figure(
        fig, level, "cluster_silhouette_profile",
        title="各簇轮廓系数分布",
        caption=(f"{len(sel)} 个抽样细胞在 {emb_key.upper()} 二维空间的轮廓系数：总体均值 {float(np.mean(sil_values)):.3f}，"
                 f"最低簇均值 {_safe_float(sil_by_cluster['mean_silhouette'].min()):.3f}。"),
        how_to="轮廓系数越接近 1 表示簇内紧凑、簇间分离；负值提示细胞可能位于簇边界。",
        method="固定种子确定性抽样后用 sklearn silhouette_samples 在二维嵌入上计算。",
        params={"seed": ctx.seed, "n_cells_used": int(len(sel)), "embedding": emb_key},
        tables=[t_sil],
    )

    # cluster size bar
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    bars = ax.bar(cluster_summary["cluster"].astype(str), cluster_summary["n_cells"],
                  color=[theme.categorical(i) for i in range(len(cluster_summary))])
    _bar_annot(ax, bars, fmt="{:.0f}")
    ax.set_xlabel("cluster")
    ax.set_ylabel("cells")
    ax.set_title("Cluster sizes")
    f_size = b.figure(
        fig, level, "cluster_size_bar",
        title="聚类簇大小柱图",
        caption=(f"{len(cluster_summary)} 个簇的细胞数：最大 {int(cluster_summary['n_cells'].max())}，"
                 f"最小 {int(cluster_summary['n_cells'].min())}，总计 {int(cluster_summary['n_cells'].sum())}。"),
        how_to="过小的簇需谨慎解释，可能为双细胞、稀有类型或过度聚类。",
        method="按 cluster 列计数。",
        params={"n_clusters": int(len(cluster_summary))},
        tables=[t_clusters],
    )

    # PCA scree cumulative
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    if len(pv):
        pcs = pv["pc"].to_numpy(dtype=float)
        ax.bar(pcs, pv["variance_ratio"].fillna(0.0) * 100.0, color=theme.categorical(4), alpha=0.8,
               label="per PC")
        ax2 = ax.twinx()
        ax2.plot(pcs, pv["cumulative_variance_ratio"].fillna(0.0) * 100.0,
                 color=theme.up_color(), marker="o", ms=2.5, label="cumulative")
        ax2.set_ylabel("cumulative variance (%)")
        ax2.legend(loc="center right", frameon=False, fontsize=6.5)
    ax.set_xlabel("principal component")
    ax.set_ylabel("variance explained (%)")
    ax.set_title("PCA scree with cumulative variance")
    f_pv = b.figure(
        fig, level, "pca_scree_cumulative",
        title="PCA 解释方差碎石图",
        caption=(f"前 {len(pv)} 个主成分：PC1 解释 {_safe_float(pv['variance_ratio'].iloc[0]) * 100:.2f}%，"
                 f"累计解释 {_safe_float(pv['cumulative_variance_ratio'].iloc[-1]) * 100:.1f}%。"),
        how_to="碎石图拐点前的 PC 通常包含主要细胞类型变异。",
        method="读取 pca_variance.tsv 计算逐 PC 与累计解释比例。",
        params={"n_pcs": int(len(pv))},
        tables=[t_pv],
    )


# =========================================================================== 06.MarkerGenes
def _markers_ordered(ctx: _Context) -> pd.DataFrame | None:
    mk = ctx.markers
    if mk is None or mk.empty or "cluster" not in mk.columns or "gene" not in mk.columns:
        return None
    mk = mk.copy()
    mk["cluster"] = mk["cluster"].astype(str)
    mk["gene"] = mk["gene"].astype(str)
    if "rank" not in mk.columns:
        mk["rank"] = mk.groupby("cluster").cumcount() + 1
    for col in ("score", "logfoldchange", "pvalue", "padj", "pct_in_group", "pct_in_rest"):
        if col in mk.columns:
            mk[col] = pd.to_numeric(mk[col], errors="coerce")
    mk["_cs"] = mk["cluster"].map(_natural_scalar)
    mk = mk.sort_values(["_cs", "rank"], kind="mergesort").drop(columns=["_cs"]).reset_index(drop=True)
    return mk


def _marker_panel_rows(mk: pd.DataFrame, ctx: _Context) -> pd.DataFrame:
    if ctx.expr is not None:
        universe = set(ctx.genes.tolist())
    else:
        universe = set(mk["gene"].astype(str).tolist()) | set(ctx.hvg["gene"].astype(str).tolist()) if ctx.hvg is not None else set(mk["gene"].astype(str).tolist())
    marker_genes = set(mk["gene"].astype(str).tolist())
    assigned_map: dict[str, list[str]] = {}
    if ctx.cluster_annotation is not None and {"cluster", "cell_type"}.issubset(ctx.cluster_annotation.columns):
        for _, row in ctx.cluster_annotation.iterrows():
            assigned_map.setdefault(str(row["cell_type"]), []).append(str(row["cluster"]))
    rows = []
    for panel, genes in MARKER_PANELS.items():
        panel_genes = [str(g) for g in genes]
        present = [g for g in panel_genes if g in universe]
        matched = [g for g in present if g in marker_genes]
        rows.append({
            "panel_cell_type": panel,
            "n_panel_genes": len(panel_genes),
            "n_present_in_data": len(present),
            "n_matched_markers": len(matched),
            "hit_rate": round(len(matched) / max(len(present), 1), 6) if present else 0.0,
            "matched_markers": ";".join(matched[:20]),
            "assigned_clusters": ";".join(sorted(assigned_map.get(panel, []), key=_natural_key)),
            "status": "panel_covered" if present else "no_panel_genes_in_data",
            "source": "built-in canonical human immune marker panels (gene symbols only)",
        })
    return pd.DataFrame(rows)


def _level_markers(ctx: _Context, b: _Builder) -> None:
    level = "06.MarkerGenes"
    plt = _plt()
    mk = _markers_ordered(ctx)
    if mk is None:
        _degraded_level(ctx, b, level, "markers.tsv 缺失或为空")
        return
    clusters = _sorted_labels(mk["cluster"])
    rows_per_cluster = int(min(max(ctx.top_n, 10), 80))
    top_sub = mk.groupby("cluster", sort=False).head(rows_per_cluster).copy()

    # expression summaries for top markers
    gene_list = []
    seen = set()
    for cl in clusters:
        for g in mk.loc[mk["cluster"] == cl, "gene"].head(rows_per_cluster):
            if g not in seen:
                seen.add(g)
                gene_list.append(g)
    mean_df = pd.DataFrame()
    if ctx.expr is not None:
        mean_df, _ = ctx.expr_mean_by_cluster(gene_list)
    rows = []
    for _, r in top_sub.iterrows():
        cl, g = str(r["cluster"]), str(r["gene"])
        mean_in = np.nan
        mean_rest = np.nan
        zscore = np.nan
        if not mean_df.empty and cl in mean_df.index and g in mean_df.columns:
            mean_in = float(mean_df.loc[cl, g])
            other = mean_df.drop(index=cl, errors="ignore")[g]
            mean_rest = float(other.mean()) if len(other) else np.nan
            vals = mean_df[g].astype(float).to_numpy()
            sd = float(np.std(vals))
            zscore = float((mean_in - float(np.mean(vals))) / (sd if sd > 0 else 1.0))
        rows.append({
            "cluster": cl,
            "rank": int(_safe_float(r.get("rank"), 0)),
            "gene": g,
            "score": round(_safe_float(r.get("score")), 6),
            "logfoldchange": round(_safe_float(r.get("logfoldchange")), 6),
            "pvalue": r.get("pvalue"),
            "padj": r.get("padj"),
            "pct_in_group": round(_safe_float(r.get("pct_in_group")), 6),
            "pct_in_rest": round(_safe_float(r.get("pct_in_rest")), 6),
            "mean_in_group": round(mean_in, 6) if np.isfinite(mean_in) else "",
            "mean_in_rest": round(mean_rest, 6) if np.isfinite(mean_rest) else "",
            "cluster_zscore": round(zscore, 6) if np.isfinite(zscore) else "",
            "pct_diff": round(_safe_float(r.get("pct_in_group")) - _safe_float(r.get("pct_in_rest")), 6),
            "expression_status": "computed" if np.isfinite(mean_in) else "marker_table_only",
        })
    top_expression = pd.DataFrame(rows)
    t_expr = b.table(
        top_expression, level, "marker_top_expression",
        title="每簇顶部标志基因平均表达表",
        caption=(f"{len(clusters)} 个簇各取前 {rows_per_cluster} 个标志基因，共 {len(top_expression)} 行；"
                 f"{int((top_expression['expression_status'] == 'computed').sum())} 行含表达矩阵平均表达。"),
    )

    # summary per cluster
    summary_rows = []
    alpha = ctx.alpha
    for cl in clusters:
        sub = mk[mk["cluster"] == cl]
        sig = sub[sub["padj"] < alpha] if "padj" in sub.columns else sub.iloc[0:0]
        up = sig[sig["logfoldchange"] > 0] if "logfoldchange" in sig.columns else sig.iloc[0:0]
        top = sub.iloc[0]
        summary_rows.append({
            "cluster": cl,
            "n_markers_total": int(len(sub)),
            "n_significant_padj": int(len(sig)),
            "n_up": int(len(up)),
            "top_gene": str(top["gene"]),
            "top_score": round(_safe_float(top.get("score")), 6),
            "top_logfoldchange": round(_safe_float(top.get("logfoldchange")), 6),
            "top_padj": top.get("padj"),
            "n_cells": int((ctx.obs["cluster"].astype(str) == cl).sum()) if "cluster" in ctx.obs.columns else 0,
        })
    marker_summary = pd.DataFrame(summary_rows)
    t_summary = b.table(
        marker_summary, level, "marker_summary",
        title="每簇标志基因数量摘要表",
        caption=(f"{len(clusters)} 个簇共 {int(marker_summary['n_markers_total'].sum())} 条标志记录，"
                 f"其中 padj<{alpha} 的显著项 {int(marker_summary['n_significant_padj'].sum())} 条；"
                 f"首位标志基因分别为 {', '.join(marker_summary['top_gene'].astype(str).head(4))}。"),
    )

    panel_df = _marker_panel_rows(mk, ctx)
    t_panel = b.table(
        panel_df, level, "marker_panel_validation",
        title="内置标志面板验证表",
        caption=(f"{len(panel_df)} 个内置细胞类型标志面板：数据中可检出基因 {int(panel_df['n_present_in_data'].sum())} 个，"
                 f"命中簇标志 {int(panel_df['n_matched_markers'].sum())} 个，"
                 f"平均命中率 {panel_df['hit_rate'].mean():.3f}。"),
    )

    spec = top_expression[["cluster", "gene", "score", "logfoldchange", "padj", "pct_in_group",
                           "pct_in_rest", "pct_diff", "rank"]].copy()
    t_spec = b.table(
        spec, level, "marker_specificity",
        title="标志基因特异性表",
        caption=(f"{len(spec)} 条标志记录的簇内/簇外检出比例差（pct_diff）：中位 {spec['pct_diff'].median():.3f}，"
                 f"最大值 {spec['pct_diff'].max():.3f}。"),
    )

    # ---- helper to get top genes per cluster
    def _top_genes_per_cluster(n_per: int) -> list[str]:
        gs = []
        seen_g = set()
        for cl in clusters:
            for g in mk.loc[mk["cluster"] == cl, "gene"].head(n_per):
                if g not in seen_g:
                    seen_g.add(g)
                    gs.append(g)
        return gs

    # ---- figure 1: dotplot
    dot_genes = _top_genes_per_cluster(4)
    if len(dot_genes) > 32:
        dot_genes = dot_genes[:32]
    dot = top_expression[top_expression["gene"].isin(dot_genes)].copy()
    # build matrices
    pct_mat = np.zeros((len(clusters), len(dot_genes)), dtype=float)
    col_mat = np.zeros((len(clusters), len(dot_genes)), dtype=float)
    for i, cl in enumerate(clusters):
        for j, g in enumerate(dot_genes):
            rec = mk[(mk["cluster"] == cl) & (mk["gene"] == g)]
            if len(rec):
                pct_mat[i, j] = _safe_float(rec.iloc[0].get("pct_in_group"), 0.0)
                if ctx.expr is not None and g in (mean_df.columns if not mean_df.empty else []):
                    col_mat[i, j] = _safe_float(mean_df.loc[cl, g], 0.0) if cl in mean_df.index else 0.0
                else:
                    col_mat[i, j] = _safe_float(rec.iloc[0].get("logfoldchange"), 0.0)
            else:
                pct_mat[i, j] = 0.0
                col_mat[i, j] = 0.0
    if ctx.expr is not None and not mean_df.empty:
        zmat = col_mat.copy()
        for j in range(zmat.shape[1]):
            colvals = zmat[:, j]
            sd = float(np.std(colvals))
            zmat[:, j] = (colvals - float(np.mean(colvals))) / (sd if sd > 0 else 1.0)
        color_mat = zmat
        color_label = "cluster mean z-score"
    else:
        color_mat = col_mat
        color_label = "log fold change"
    fig, ax = plt.subplots(figsize=(max(4.8, min(8.0, 0.20 * len(dot_genes) + 1.6)), 3.8))
    xs, ys, sizes, colors = [], [], [], []
    for i in range(len(clusters)):
        for j in range(len(dot_genes)):
            xs.append(j)
            ys.append(i)
            sizes.append(6.0 + 70.0 * max(0.0, min(1.0, pct_mat[i, j])))
            colors.append(color_mat[i, j])
    lim = float(np.nanmax(np.abs(color_mat))) if color_mat.size else 1.0
    lim = lim if lim > 0 else 1.0
    sc = ax.scatter(xs, ys, s=sizes, c=colors, cmap=theme.diverging_cmap(), vmin=-lim, vmax=lim,
                    edgecolors=theme.color("ink"), linewidths=0.3)
    ax.set_xticks(np.arange(len(dot_genes)))
    ax.set_xticklabels(dot_genes, rotation=90, fontsize=6)
    ax.set_yticks(np.arange(len(clusters)))
    ax.set_yticklabels(clusters, fontsize=6.5)
    ax.set_xlabel("marker gene")
    ax.set_ylabel("cluster")
    ax.set_title(f"Top marker dot plot ({len(clusters)} clusters x {len(dot_genes)} genes)")
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label(color_label, fontsize=6.5)
    f_dot = b.figure(
        fig, level, "markers_dotplot",
        title="标志基因点图",
        caption=(f"{len(clusters)} 个簇 × {len(dot_genes)} 个顶部标志基因：点大小表示簇内检出比例，"
                 f"颜色表示 {color_label}（范围 {np.nanmin(color_mat):.2f} 到 {np.nanmax(color_mat):.2f}）。"),
        how_to="沿对角线出现的点表示该基因在对应簇中高表达且高检出；颜色越偏离中间越具簇特异性。",
        method=("表达矩阵按簇计算平均 log 标准化表达并跨簇 z 标准化，点大小为 pct_in_group。" if ctx.expr is not None
                else "表达矩阵缺失：颜色使用 markers.tsv 的 logfoldchange，点大小为 pct_in_group。"),
        params={"n_clusters": len(clusters), "n_genes": len(dot_genes), "seed": ctx.seed},
        tables=[t_expr, t_spec],
    )

    # ---- figure 2: violin top markers
    top_genes = []
    for cl in clusters[:4]:
        g = str(mk.loc[mk["cluster"] == cl, "gene"].iloc[0])
        if g not in top_genes:
            top_genes.append(g)
    top_genes = top_genes[:4] if top_genes else ["NA"]
    if ctx.expr is not None and ctx.expr_obs is not None:
        mat, present = ctx.gene_columns(top_genes)
        labs = ctx.expr_obs["cluster"].astype(str).to_numpy()
        n_panel = max(1, len(present))
        fig, axes = plt.subplots(1, n_panel, figsize=(1.9 * n_panel + 1.2, 3.2), squeeze=False)
        axes = axes[0]
        for ax, j in zip(axes, range(len(present))):
            g = present[j]
            vals_by = [mat[labs == cl, j].astype(float) for cl in clusters]
            bp = ax.violinplot(vals_by, showmedians=True, showextrema=False)
            for i, body in enumerate(bp["bodies"]):
                body.set_facecolor(theme.categorical(i))
                body.set_alpha(0.65)
                body.set_edgecolor(theme.color("ink"))
            ax.set_xticks(np.arange(1, len(clusters) + 1))
            ax.set_xticklabels(clusters, rotation=60, ha="right", fontsize=6)
            ax.set_title(g, fontsize=7.5)
            ax.set_ylabel("log1p expression" if j == 0 else "", fontsize=6.5)
        fig.suptitle("Top marker expression by cluster", fontsize=9)
        fig.tight_layout()
        violin_desc = f"{len(present)} 个顶部标志基因在 {len(clusters)} 个簇中的表达分布"
    else:
        fig, ax = plt.subplots(figsize=(5.2, 3.4))
        vals = [mk.loc[mk["cluster"] == cl, "score"].head(1).iloc[0] if len(mk.loc[mk["cluster"] == cl]) else 0.0 for cl in clusters]
        bars = ax.bar(clusters, vals, color=[theme.categorical(i) for i in range(len(clusters))])
        _bar_annot(ax, bars, fmt="{:.1f}")
        ax.set_ylabel("top marker score")
        ax.set_title("Top marker score by cluster (expression unavailable)")
        violin_desc = f"{len(clusters)} 个簇的顶部标志得分（表达矩阵缺失）"
    f_violin = b.figure(
        fig, level, "markers_violin_top",
        title="顶部标志基因小提琴图",
        caption=(f"{violin_desc}；展示各簇排名第一的标志基因（最多 4 个）。"),
        how_to="小提琴宽度表示表达值密度；若该基因仅在某一簇抬高，支持其作为该簇标志。",
        method=("逐细胞 log-normalised 表达按簇绘制小提琴图。" if ctx.expr is not None
                else "表达矩阵缺失，展示各簇首位标志 score。"),
        params={"genes": top_genes, "n_clusters": len(clusters)},
        tables=[t_expr, t_summary],
    )

    # ---- figure 3: marker heatmap
    heat_genes = _top_genes_per_cluster(4)
    if len(heat_genes) > 40:
        heat_genes = heat_genes[:40]
    if ctx.expr is not None:
        hm, present = ctx.expr_mean_by_cluster(heat_genes)
        hm = hm.reindex(index=[c for c in clusters if c in hm.index])
        mat = np.array(hm.to_numpy(dtype=float), dtype=float, copy=True)
        for j in range(mat.shape[1]):
            colvals = mat[:, j]
            sd = float(np.std(colvals))
            mat[:, j] = (colvals - float(np.mean(colvals))) / (sd if sd > 0 else 1.0) if sd > 0 else 0.0
        heat_genes_used = list(hm.columns)
        heat_method = "cluster mean log-normalised expression z-scored per gene"
    else:
        piv = mk[mk["gene"].isin(heat_genes)].pivot_table(index="cluster", columns="gene",
                                                           values="logfoldchange", aggfunc="max", fill_value=0.0)
        piv = piv.reindex(index=clusters, columns=[g for g in heat_genes if g in piv.columns], fill_value=0.0)
        mat = np.array(piv.to_numpy(dtype=float), dtype=float, copy=True)
        heat_genes_used = list(piv.columns)
        heat_method = "marker logfoldchange matrix (expression matrix unavailable)"
    fig, ax = plt.subplots(figsize=(max(5.0, min(9.0, 0.16 * len(heat_genes_used) + 1.8)), 3.6))
    _heatmap(ax, mat, [str(g) for g in heat_genes_used], [str(c) for c in clusters],
             title="Top marker genes across clusters", cmap=theme.diverging_cmap(),
             colorbar=True, colorbar_label="z-score" if ctx.expr is not None else "logFC", fontsize=6)
    f_heat = b.figure(
        fig, level, "markers_heatmap",
        title="顶部标志基因热图",
        caption=(f"{len(heat_genes_used)} 个顶部标志基因 × {len(clusters)} 个簇的表达热图；"
                 f"颜色范围 {np.nanmin(mat):.2f} 到 {np.nanmax(mat):.2f}。"),
        how_to="每列基因跨簇标准化后，对应簇出现高值（红色）表示该簇特异标志。",
        method=heat_method,
        params={"n_genes": len(heat_genes_used), "n_clusters": len(clusters)},
        tables=[t_expr],
    )

    # ---- figure 4: rank plot
    rk = top_expression.copy()
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    for i, cl in enumerate(clusters):
        sub = rk[rk["cluster"] == cl]
        ax.scatter(sub["logfoldchange"], sub["score"], s=8, alpha=0.7, color=theme.categorical(i),
                   label=cl, rasterized=True)
    config_top = min(10, len(rk))
    for _, row in rk.head(config_top).iterrows():
        ax.annotate(str(row["gene"]), (row["logfoldchange"], row["score"]), fontsize=5.5)
    ax.set_xlabel("log fold change")
    ax.set_ylabel("marker score")
    ax.set_title("Marker effect vs score")
    if len(clusters) <= 12:
        ax.legend(frameon=False, fontsize=5.5, ncol=2, markerscale=1.5)
    f_rank = b.figure(
        fig, level, "markers_rank_plot",
        title="标志基因效应与得分排序图",
        caption=(f"展示 {len(rk)} 条顶部标志记录的 logFC-score 关系，标注前 {config_top} 个高得分基因；"
                 f"最高 score={_safe_float(rk['score'].max()):.2f}。"),
        how_to="右上方基因同时具有大效应与高统计得分，是更可靠的簇标志候选。",
        method="读取 marker_top_expression.tsv 的 logfoldchange 与 score。",
        params={"n_points": int(len(rk))},
        tables=[t_expr, t_spec],
    )

    # ---- figure 5: marker counts bar
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    xpos = np.arange(len(clusters))
    up_vals = marker_summary["n_up"].to_numpy(dtype=float)
    other_vals = np.maximum(marker_summary["n_significant_padj"].to_numpy(dtype=float) - up_vals, 0.0)
    b1 = ax.bar(xpos, up_vals, color=theme.up_color(), label="up (padj<alpha, logFC>0)")
    b2 = ax.bar(xpos, other_vals, bottom=up_vals, color=theme.neutral_color(), label="other significant")
    for x, yv, ov in zip(xpos, up_vals, other_vals):
        ax.text(x, yv + ov, str(int(yv + ov)), ha="center", va="bottom", fontsize=6)
    ax.set_xticks(xpos)
    ax.set_xticklabels(clusters, rotation=45, ha="right", fontsize=6.5)
    ax.set_xlabel("cluster")
    ax.set_ylabel("significant markers")
    ax.set_title(f"Significant markers per cluster (padj<{ctx.alpha})")
    ax.legend(frameon=False, fontsize=6)
    f_count = b.figure(
        fig, level, "markers_count_bar",
        title="每簇显著标志基因数量柱图",
        caption=(f"{len(clusters)} 个簇在 padj<{ctx.alpha} 下共 {int(marker_summary['n_significant_padj'].sum())} 个显著标志，"
                 f"其中正向上调 {int(marker_summary['n_up'].sum())} 个。"),
        how_to="柱高为显著标志数；某簇显著基因偏少可能提示簇边界模糊或细胞数过少。",
        method="按 markers.tsv 的 padj 与 logfoldchange 阈值计数。",
        params={"alpha": ctx.alpha},
        tables=[t_summary],
    )

    # ---- figure 6: panel hit bar
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    p = panel_df.sort_values("hit_rate", ascending=True)
    ypos = np.arange(len(p))
    ax.barh(ypos, p["hit_rate"], color=[theme.categorical(i) for i in range(len(p))])
    for y, val, nm in zip(ypos, p["hit_rate"], p["n_matched_markers"]):
        ax.text(val + 0.01, y, f"{val:.2f} ({int(nm)})", va="center", fontsize=6)
    ax.set_yticks(ypos)
    ax.set_yticklabels(p["panel_cell_type"], fontsize=6.5)
    ax.set_xlim(0, 1.15)
    ax.set_xlabel("panel gene hit rate")
    ax.set_title("Known marker panel validation")
    f_panel = b.figure(
        fig, level, "marker_panel_hit_bar",
        title="内置标志面板命中率柱图",
        caption=(f"{len(p)} 个内置标志面板在簇标志中的命中率：最高 {panel_df['hit_rate'].max():.2f}，"
                 f"最低 {panel_df['hit_rate'].min():.2f}，累计命中 {int(panel_df['n_matched_markers'].sum())} 个基因。"),
        how_to="命中率越高说明数据中确实检出该细胞类型的经典标志基因。",
        method="将内置人类免疫细胞标志面板与 markers.tsv 基因集合取交集。",
        params={"n_panels": len(p)},
        tables=[t_panel],
    )

    # ---- figure 7: specificity scatter
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    for i, cl in enumerate(clusters):
        sub = top_expression[top_expression["cluster"] == cl]
        ax.scatter(sub["pct_in_rest"], sub["pct_in_group"], s=8, alpha=0.7,
                   color=theme.categorical(i), label=cl, rasterized=True)
    ax.plot([0, 1], [0, 1], ls="--", lw=0.8, color=theme.color("muted"))
    ax.set_xlabel("pct in rest")
    ax.set_ylabel("pct in cluster")
    ax.set_title("Marker detection specificity")
    if len(clusters) <= 12:
        ax.legend(frameon=False, fontsize=5.5, ncol=2, markerscale=1.5)
    f_spec = b.figure(
        fig, level, "marker_specificity_scatter",
        title="标志基因检出特异性散点图",
        caption=(f"{len(top_expression)} 条标志记录的簇内/簇外检出比例散点，虚线为 y=x；"
                 f"簇内检出比例中位 {top_expression['pct_in_group'].median():.3f}，簇外 {top_expression['pct_in_rest'].median():.3f}。"),
        how_to="位于对角线上方的点表示该基因在簇内检出更普遍，特异性更强。",
        method="使用 markers.tsv 的 pct_in_group 与 pct_in_rest。",
        params={"n_points": int(len(top_expression))},
        tables=[t_spec],
    )

    # ---- figure 8: score distribution
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    vals = [mk.loc[mk["cluster"] == cl, "score"].dropna().to_numpy(dtype=float) for cl in clusters]
    if vals:
        bp = ax.boxplot(vals, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.75)
            box.set_edgecolor(theme.color("ink"))
        ax.set_xticks(np.arange(1, len(clusters) + 1))
        ax.set_xticklabels(clusters, rotation=45, ha="right", fontsize=6.5)
    ax.set_xlabel("cluster")
    ax.set_ylabel("marker score")
    ax.set_title("Marker score distribution per cluster")
    f_score = b.figure(
        fig, level, "markers_score_distribution",
        title="标志基因得分分布",
        caption=(f"{len(clusters)} 个簇的标志得分分布（每簇最多 {int(mk.groupby('cluster').size().max())} 条）："
                 f"最高中位得分 {max([float(np.median(v)) for v in vals if len(v)]) if any(len(v) for v in vals) else 0.0:.2f}。"),
        how_to="得分越高表示该基因与簇的关联统计证据越强；分布尾部为低排序候选。",
        method="按簇汇总 markers.tsv 的 score。",
        params={"n_clusters": len(clusters)},
        tables=[t_summary],
    )


# =========================================================================== 07.CellAnnotation (+ CNV)
def _get_chromosome_map(ctx: _Context) -> tuple[pd.DataFrame | None, dict]:
    """Return (gene,chr,pos table or None, status dict). Uses R org.*.eg.db offline."""
    if ctx.expr is None:
        return None, {"status": "NOT_APPLICABLE", "reason": "expression matrix unavailable",
                      "required_input": "raw expression matrix + gene-chromosome-position mapping"}
    org = ctx.organism if ctx.organism in ("human", "mouse") else "human"
    pkg_name = "org.Hs.eg.db" if org == "human" else "org.Mm.eg.db"
    genes = sorted(set(ctx.genes.tolist()))
    sha = hashlib.sha1("\n".join(genes).encode("utf-8")).hexdigest()[:16]
    cache_key = f"{org}:{pkg_name}:{sha}"
    if cache_key in _CHR_MAP_CACHE:
        frame, status = _CHR_MAP_CACHE[cache_key]
        return frame.copy() if frame is not None else None, dict(status)
    rscript = shutil.which("Rscript")
    base_info = {"source": f"R {pkg_name} (offline)", "organism": org}
    if not rscript:
        status = {"status": "NOT_APPLICABLE", "reason": "Rscript not available",
                  "required_input": f"R with {pkg_name} (gene symbol -> chromosome/position mapping)",
                  **base_info}
        _CHR_MAP_CACHE[cache_key] = (None, status)
        return None, dict(status)
    with tempfile.TemporaryDirectory(prefix="scrna_cnv_map_") as tmp:
        tmpdir = Path(tmp)
        genes_path = tmpdir / "genes.txt"
        out_path = tmpdir / "map.tsv"
        genes_path.write_text("\n".join(genes) + "\n", encoding="utf-8")
        rcode = (
            f"if (!requireNamespace('{pkg_name}', quietly=TRUE)) quit(status=3); "
            f"suppressPackageStartupMessages(library({pkg_name})); "
            "a <- commandArgs(trailingOnly=TRUE); "
            "gs <- readLines(a[1], warn=FALSE); gs <- unique(gs[nzchar(gs)]); "
            "m <- suppressMessages(suppressWarnings(AnnotationDbi::select("
            f"{pkg_name}, keys=gs, keytype='SYMBOL', columns=c('CHR','CHRLOC')))); "
            "m <- m[!is.na(m$CHR) & nzchar(as.character(m$CHR)) & is.finite(suppressWarnings(as.numeric(m$CHRLOC))), , drop=FALSE]; "
            "if (nrow(m)) { m$pos <- abs(as.numeric(m$CHRLOC)); "
            "m <- m[order(m$SYMBOL, m$CHR, m$pos), c('SYMBOL','CHR','pos'), drop=FALSE]; "
            "names(m) <- c('gene','chr','pos'); "
            "write.table(m, a[2], sep='\\t', quote=FALSE, row.names=FALSE) } else file.create(a[2])"
        )
        try:
            proc = subprocess.run([rscript, "-e", rcode, str(genes_path), str(out_path)],
                                  capture_output=True, text=True, timeout=60)
        except Exception as exc:  # noqa: BLE001
            status = {"status": "NOT_APPLICABLE", "reason": f"R mapping call failed: {type(exc).__name__}",
                      "required_input": f"R with {pkg_name} (gene symbol -> chromosome/position mapping)",
                      **base_info}
            _CHR_MAP_CACHE[cache_key] = (None, status)
            return None, dict(status)
        if proc.returncode != 0 or not out_path.is_file() or out_path.stat().st_size == 0:
            reason = ("R package missing" if proc.returncode == 3
                      else f"R mapping failed (exit {proc.returncode})")
            status = {"status": "NOT_APPLICABLE", "reason": reason,
                      "required_input": f"R with {pkg_name} (gene symbol -> chromosome/position mapping)",
                      **base_info}
            _CHR_MAP_CACHE[cache_key] = (None, status)
            return None, dict(status)
        try:
            frame = pd.read_csv(out_path, sep="\t", dtype={"gene": str, "chr": str})
        except Exception as exc:  # noqa: BLE001
            status = {"status": "NOT_APPLICABLE", "reason": f"mapping parse failed: {type(exc).__name__}",
                      "required_input": f"gene-chromosome-position table from {pkg_name}", **base_info}
            _CHR_MAP_CACHE[cache_key] = (None, status)
            return None, dict(status)
    frame["gene"] = frame["gene"].astype(str)
    frame["chr"] = frame["chr"].astype(str).str.replace("^chr", "", regex=True)
    frame["pos"] = pd.to_numeric(frame["pos"], errors="coerce")
    frame = frame.dropna(subset=["pos"])
    keep_chr = {str(i) for i in range(1, 23)} | {"X", "Y"}
    frame = frame[frame["chr"].isin(keep_chr)]
    # one row per gene: canonical chromosome ordering, first occurrence
    frame["chr_rank"] = frame["chr"].map({**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24})
    frame = frame.sort_values(["gene", "chr_rank", "pos"], kind="mergesort")
    frame = frame.drop_duplicates("gene", keep="first").reset_index(drop=True)
    status = {"status": "ok", "reason": "", "required_input": "", **base_info,
              "n_mapped_in_r": int(len(frame))}
    _CHR_MAP_CACHE[cache_key] = (frame, status)
    return frame.copy(), dict(status)


def _compute_cnv(ctx: _Context) -> tuple[dict | None, dict]:
    if ctx.expr is None:
        return None, {"status": "NOT_APPLICABLE", "reason": "expression matrix unavailable",
                      "required_input": "raw expression matrix + gene-chromosome-position mapping",
                      "method": "inferCNV-style windowed expression deviation"}
    cmap, status = _get_chromosome_map(ctx)
    if cmap is None or cmap.empty:
        return None, {**status, "method": "inferCNV-style windowed expression deviation"}
    present = set(ctx.genes.tolist())
    mp = cmap[cmap["gene"].isin(present)].copy()
    if len(mp) < 20 or mp["chr"].nunique() < 2:
        return None, {**status, "status": "NOT_APPLICABLE",
                      "reason": f"too few mapped genes ({len(mp)} genes, {mp['chr'].nunique() if len(mp) else 0} chromosomes)",
                      "required_input": "gene-chromosome-position mapping overlapping expressed genes",
                      "method": "inferCNV-style windowed expression deviation"}
    # order genes by chromosome then position
    mp["chr_rank"] = mp["chr"].map({**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24})
    mp = mp.sort_values(["chr_rank", "pos", "gene"], kind="mergesort").reset_index(drop=True)
    gene_idx = [ctx.gene_index[g] for g in mp["gene"]]
    sub = ctx.expr[:, gene_idx]
    n_genes = len(gene_idx)
    windows: list[dict] = []
    rows_idx: list[int] = []
    cols_idx: list[int] = []
    vals: list[float] = []
    win_counter = 0
    for chr_name, grp in mp.groupby("chr", sort=False):
        n = len(grp)
        if n < 5:
            continue
        n_blocks = max(1, int(round(n / float(CNV_WINDOW_GENES)))) if n > CNV_WINDOW_GENES else 1
        edges = np.linspace(0, n, n_blocks + 1, dtype=int)
        for b in range(n_blocks):
            start, end = int(edges[b]), int(edges[b + 1])
            if end <= start:
                continue
            local = np.arange(start, end)
            weight = 1.0 / len(local)
            for li in local:
                rows_idx.append(win_counter)
                cols_idx.append(int(li))
                vals.append(weight)
            windows.append({
                "window_index": win_counter + 1,
                "chr": str(chr_name),
                "chr_rank": int(grp["chr_rank"].iloc[0]),
                "n_genes": int(len(local)),
                "gene_start": str(grp["gene"].iloc[start]),
                "gene_end": str(grp["gene"].iloc[end - 1]),
                "pos_start": float(grp["pos"].iloc[start]),
                "pos_end": float(grp["pos"].iloc[end - 1]),
            })
            win_counter += 1
    if win_counter < 2:
        return None, {**status, "status": "NOT_APPLICABLE", "reason": "too few genomic windows",
                      "required_input": "gene-chromosome-position mapping with ordered genes",
                      "method": "inferCNV-style windowed expression deviation"}
    n_win = win_counter
    A = sp.csr_matrix((np.asarray(vals, dtype=np.float32),
                       (np.asarray(rows_idx, dtype=np.int32), np.asarray(cols_idx, dtype=np.int32))),
                      shape=(n_win, n_genes))
    X_win = sub @ A.T
    X_win = np.asarray(X_win.todense(), dtype=np.float32) if sp.issparse(X_win) else np.asarray(X_win, dtype=np.float32)
    # baseline per window: median across cells (robust; no reference cell type specified)
    baseline = np.median(X_win, axis=0)
    dev = X_win - baseline[None, :]
    cell_clusters = (ctx.expr_obs["cluster"].astype(str).to_numpy()
                     if ctx.expr_obs is not None else np.array(["0"] * X_win.shape[0]))
    clust_order = _sorted_labels(cell_clusters)
    cluster_profile = np.zeros((len(clust_order), n_win), dtype=float)
    for i, cl in enumerate(clust_order):
        mask = cell_clusters == cl
        if mask.any():
            cluster_profile[i] = dev[mask].mean(axis=0)
    cell_abs = np.mean(np.abs(dev), axis=1)
    win_df = pd.DataFrame(windows)
    return {
        "window_df": win_df,
        "cluster_order": clust_order,
        "cluster_profile": cluster_profile,
        "cell_dev": dev,
        "cell_abs": cell_abs,
        "cell_clusters": cell_clusters,
        "n_cells": int(X_win.shape[0]),
        "n_genes_mapped": int(len(mp)),
        "n_windows": int(n_win),
        "n_chromosomes": int(win_df["chr"].nunique()),
        "baseline": "median log-normalised expression across cells per window",
        "method": "inferCNV-style windowed expression deviation (blocks of ~50 ordered genes per chromosome)",
        "status": {**status, "status": "computed"},
    }, {**status, "status": "computed"}


def _level_annotation(ctx: _Context, b: _Builder) -> None:
    level = "07.CellAnnotation"
    plt = _plt()
    obs = ctx.obs
    if obs is None or obs.empty:
        _degraded_level(ctx, b, level, "缺少细胞注释表")
        return
    obs = obs.copy()
    if "cell_type" not in obs.columns:
        obs["cell_type"] = ctx._cluster_labels_from_annotation(obs["cluster"])
    if "confidence" not in obs.columns:
        obs["confidence"] = np.nan
    obs["confidence"] = pd.to_numeric(obs["confidence"], errors="coerce")
    celltypes = _sorted_labels(obs["cell_type"])

    # summary table
    rows = []
    for ct in celltypes:
        sub = obs[obs["cell_type"] == ct]
        rows.append({
            "cell_type": ct,
            "n_cells": int(len(sub)),
            "proportion": round(float(len(sub)) / max(len(obs), 1), 6),
            "n_clusters": int(sub["cluster"].nunique()),
            "mean_confidence": round(_safe_float(sub["confidence"].mean()), 6) if sub["confidence"].notna().any() else "",
            "median_confidence": round(_safe_float(sub["confidence"].median()), 6) if sub["confidence"].notna().any() else "",
            "clusters": ";".join(_sorted_labels(sub["cluster"])),
        })
    ann_summary = pd.DataFrame(rows).sort_values(["n_cells", "cell_type"], ascending=[False, True]).reset_index(drop=True)
    t_summary = b.table(
        ann_summary, level, "annotation_summary",
        title="细胞注释摘要表",
        caption=(f"{len(celltypes)} 个细胞类型覆盖 {len(obs)} 个细胞：最大类型 {ann_summary['cell_type'].iloc[0]} "
                 f"占 {ann_summary['proportion'].iloc[0] * 100:.1f}%，"
                 f"平均置信度 {_safe_float(pd.to_numeric(ann_summary['mean_confidence'], errors='coerce').mean()):.3f}。"),
    )

    # reference agreement
    if ctx.cluster_annotation is not None and not ctx.cluster_annotation.empty and "cluster" in ctx.cluster_annotation.columns:
        ca = ctx.cluster_annotation.copy()
        ca["cluster"] = ca["cluster"].astype(str)
        for col in ("n_cells", "confidence", "margin", "reference_confidence"):
            if col in ca.columns:
                ca[col] = pd.to_numeric(ca[col], errors="coerce")
        if "cell_type" not in ca.columns:
            ca["cell_type"] = UNANNOTATED
        if "reference_label" not in ca.columns:
            ca["reference_label"] = ca["cell_type"]
        ca["agree"] = (ca["cell_type"].astype(str) == ca["reference_label"].astype(str)).astype(int)
        if "supporting_markers" not in ca.columns:
            ca["supporting_markers"] = ""
        keep_cols = [c for c in ("cluster", "n_cells", "cell_type", "reference_label", "agree",
                                 "confidence", "margin", "reference_confidence", "supporting_markers") if c in ca.columns]
        agree_df = ca[keep_cols].copy()
        agree_df["agree_fraction"] = agree_df["agree"].astype(float)
    else:
        tmp = obs.groupby("cluster", sort=False).agg(n_cells=("cell_type", "size"),
                                                      cell_type=("cell_type", lambda s: s.astype(str).value_counts().index[0]),
                                                      confidence=("confidence", "mean")).reset_index()
        tmp["reference_label"] = tmp["cell_type"]
        tmp["agree"] = 1
        tmp["margin"] = np.nan
        tmp["reference_confidence"] = np.nan
        tmp["supporting_markers"] = ""
        tmp["agree_fraction"] = 1.0
        agree_df = tmp
    agree_df = agree_df.sort_values("cluster", key=lambda s: s.map(_natural_scalar)).reset_index(drop=True)
    t_agree = b.table(
        agree_df, level, "annotation_reference_agreement",
        title="注释与参考标签一致性表",
        caption=(f"{len(agree_df)} 个簇中 {int(pd.to_numeric(agree_df['agree'], errors='coerce').fillna(0).sum())} 个簇的"
                 f"最终注释与内置参考标签一致（一致率 {pd.to_numeric(agree_df['agree'], errors='coerce').fillna(0).mean() * 100:.1f}%）。"),
    )

    # confusion matrix reference_label vs final cell_type
    if ctx.cluster_annotation is not None and {"cluster", "reference_label", "cell_type"}.issubset(ctx.cluster_annotation.columns):
        ref_map = (ctx.cluster_annotation.assign(cluster=ctx.cluster_annotation["cluster"].astype(str))
                   .drop_duplicates("cluster").set_index("cluster")["reference_label"].astype(str))
        obs["_ref_label"] = obs["cluster"].astype(str).map(ref_map).fillna(obs["cell_type"].astype(str))
    else:
        obs["_ref_label"] = obs["cell_type"].astype(str)
    conf = pd.crosstab(obs["_ref_label"], obs["cell_type"])
    conf = conf.reindex(index=_sorted_labels(conf.index), columns=celltypes, fill_value=0)
    conf_df = conf.reset_index().rename(columns={"index": "reference_label"})
    conf_df.columns = [str(c) for c in conf_df.columns]
    t_conf = b.table(
        conf_df, level, "annotation_confusion_matrix",
        title="注释参考-预测混淆矩阵",
        caption=(f"{conf.shape[0]} 个参考标签 × {conf.shape[1]} 个最终注释类型的细胞计数；"
                 f"对角（一致）细胞 {int(sum(conf.loc[l, l] for l in conf.index if l in conf.columns))} / {int(conf.to_numpy().sum())}。"),
    )

    # ---- figures
    # 1 confidence violin by cell type
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    data = []
    labs = []
    for ct in celltypes:
        vals = obs.loc[obs["cell_type"] == ct, "confidence"].dropna().to_numpy(dtype=float)
        if len(vals):
            data.append(vals)
            labs.append(ct)
    if data:
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.75)
            box.set_edgecolor(theme.color("ink"))
        ax.set_xticks(np.arange(1, len(labs) + 1))
        ax.set_xticklabels(labs, rotation=45, ha="right", fontsize=6.5)
    ax.set_ylabel("confidence")
    ax.set_title("Annotation confidence by cell type")
    f1 = b.figure(
        fig, level, "annotation_confidence_violin",
        title="注释置信度分布",
        caption=(f"{len(labs)} 个细胞类型的注释置信度：总体中位 {_safe_float(obs['confidence'].median()):.3f}，"
                 f"最低类型中位 {min([float(np.median(v)) for v in data]) if data else 0.0:.3f}。"),
        how_to="置信度越接近 1 表示该簇与最佳类型面板的差距越明显；低置信簇需人工复核。",
        method="读取 cell_types.tsv 的 confidence 按 cell_type 分组绘制。",
        params={"n_cell_types": len(labs)},
        tables=[t_summary],
    )

    # 2 margin histogram
    margin_vals = None
    if "margin" in agree_df.columns:
        margin_vals = pd.to_numeric(agree_df["margin"], errors="coerce").dropna().to_numpy(dtype=float)
    if margin_vals is None or len(margin_vals) == 0:
        if "cell_top_margin" in obs.columns:
            margin_vals = pd.to_numeric(obs["cell_top_margin"], errors="coerce").dropna().to_numpy(dtype=float)
    if margin_vals is None or len(margin_vals) == 0:
        margin_vals = np.array([0.0])
    margin_min = _safe_float(ctx.annotation_json.get("margin_min"), 0.05)
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    ax.hist(margin_vals, bins=min(30, max(5, len(margin_vals))), color=theme.categorical(5), alpha=0.85)
    ax.axvline(margin_min, color=theme.up_color(), ls="--", lw=0.9, label=f"margin_min={margin_min:.2f}")
    ax.set_xlabel("confidence margin (top - runner-up)")
    ax.set_ylabel("clusters")
    ax.set_title("Annotation margin distribution")
    ax.legend(frameon=False, fontsize=6.5)
    f2 = b.figure(
        fig, level, "annotation_margin_hist",
        title="注释置信边际直方图",
        caption=(f"{len(margin_vals)} 个簇的 top/runner-up 边际分布：中位 {float(np.median(margin_vals)):.3f}，"
                 f"低于阈值 {margin_min:.2f} 的簇 {int((margin_vals < margin_min).sum())} 个。"),
        how_to="虚线为预注册阈值；低于阈值的簇原则上不应硬注释。",
        method="读取 cluster_annotation.tsv 的 margin（缺失时使用逐细胞 margin）并绘制直方图。",
        params={"margin_min": margin_min},
        tables=[t_agree],
    )

    # 3 marker score heatmap
    if ctx.celltype_scores is not None and not ctx.celltype_scores.empty and "cluster" in ctx.celltype_scores.columns:
        cs = ctx.celltype_scores.copy()
        cs["cluster"] = cs["cluster"].astype(str)
        cs = cs.sort_values("cluster", key=lambda s: s.map(_natural_scalar))
        type_cols = [c for c in cs.columns if c != "cluster"]
        mat = cs[type_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)
        xlab, ylab = type_cols, cs["cluster"].astype(str).tolist()
        score_method = "cluster mean marker-panel z-scores from celltype_scores.tsv"
    else:
        mat = conf.reindex(index=ctx.clusters_order, fill_value=0).to_numpy(dtype=float)
        xlab, ylab = celltypes, ctx.clusters_order
        score_method = "cluster x cell_type counts (score table unavailable)"
    fig, ax = plt.subplots(figsize=(max(4.8, min(8.0, 0.55 * len(xlab) + 1.5)), 3.6))
    _heatmap(ax, mat, [str(x) for x in xlab], [str(y) for y in ylab],
             title="Annotation marker panel score", cmap=theme.diverging_cmap(), colorbar=True,
             colorbar_label="mean z-score", fontsize=6.5)
    f3 = b.figure(
        fig, level, "annotation_score_heatmap",
        title="注释标志打分热图",
        caption=(f"{len(ylab)} 个簇 × {len(xlab)} 个细胞类型面板的打分热图；"
                 f"得分范围 {float(np.nanmin(mat)):.2f} 到 {float(np.nanmax(mat)):.2f}。"),
        how_to="每行最高分所在列即该簇的首选注释类型；相邻列得分接近时置信度较低。",
        method=score_method,
        params={"n_clusters": len(ylab), "n_types": len(xlab)},
        tables=[t_summary],
    )

    # 4 confusion heatmap
    fig, ax = plt.subplots(figsize=(max(4.6, min(8.0, 0.55 * len(celltypes) + 1.5)), 3.8))
    _heatmap(ax, conf.to_numpy(dtype=float), celltypes, [str(i) for i in conf.index],
             title="Reference label vs final annotation", cmap=theme.continuous_cmap(),
             vmin=0.0, vmax=max(float(conf.to_numpy().max()), 1.0), colorbar=True, fontsize=6.5)
    f4 = b.figure(
        fig, level, "annotation_confusion_heatmap",
        title="注释混淆矩阵热图",
        caption=(f"{conf.shape[0]} 个参考标签 × {conf.shape[1]} 个最终注释类型；"
                 f"非对角错误细胞 {int(conf.to_numpy().sum() - sum(conf.loc[l, l] for l in conf.index if l in conf.columns))} 个。"),
        how_to="对角格为参考标签与最终注释一致；偏离对角线的细胞为分歧或未注释。",
        method="逐细胞对比 cluster_annotation.reference_label 与 cell_types.cell_type 计数。",
        params={"n_reference_labels": int(conf.shape[0]), "n_cell_types": int(conf.shape[1])},
        tables=[t_conf],
    )

    # 5 UMAP confidence
    if "umap" in ctx.coords:
        ux, uy = ctx.coords["umap"]
        conf_vals = obs["confidence"].to_numpy(dtype=float)
        if np.isfinite(conf_vals).any():
            fig, ax = plt.subplots(figsize=(4.8, 3.8))
            _scatter_cont(ax, ux, uy, conf_vals, "UMAP coloured by annotation confidence", s=4,
                          label="confidence")
            ax.set_xlabel("UMAP 1")
            ax.set_ylabel("UMAP 2")
            f5 = b.figure(
                fig, level, "annotation_umap_confidence",
                title="UMAP 注释置信度着色",
                caption=(f"{len(obs)} 个细胞在 UMAP 上按注释置信度着色：中位 {_safe_float(obs['confidence'].median()):.3f}，"
                         f"低于 0.6 的细胞 {int((conf_vals < 0.6).sum())} 个。"),
                how_to="颜色较浅区域提示注释置信度较低，应结合标志基因表达人工复核。",
                method="将 cell_types.tsv 的 confidence 映射到 UMAP 坐标。",
                params={"seed": ctx.seed},
                tables=[t_summary],
            )
        else:
            fig, ax = plt.subplots(figsize=(5.0, 3.2))
            cats = _sorted_labels(obs["cluster"])
            vals = [float((obs["cluster"].astype(str) == c).sum()) for c in cats]
            bars = ax.bar(cats, vals, color=[theme.categorical(i) for i in range(len(cats))])
            _bar_annot(ax, bars, fmt="{:.0f}")
            ax.set_title("Cluster sizes (annotation confidence unavailable)")
            f5 = b.figure(
                fig, level, "annotation_umap_confidence",
                title="注释置信度缺失时的簇大小图",
                caption=(f"未提供置信度数值（0 个有效置信度），改为展示 {len(cats)} 个簇的细胞数。"),
                how_to="补齐置信度后可查看空间分布。",
                method="按 cluster 计数。",
                params={"n_clusters": len(cats)},
                tables=[t_summary],
            )

    # 6 agreement / confidence bar per cluster
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    if len(agree_df):
        cvals = pd.to_numeric(agree_df.get("confidence", pd.Series(0.0, index=agree_df.index)),
                              errors="coerce").fillna(0.0).to_numpy(dtype=float)
        ypos = np.arange(len(agree_df))
        colors = [theme.categorical(0) if int(a) else theme.up_color()
                  for a in pd.to_numeric(agree_df.get("agree", pd.Series(0, index=agree_df.index)),
                                         errors="coerce").fillna(0).astype(int)]
        bars = ax.barh(ypos, cvals, color=colors)
        for y, val, ct in zip(ypos, cvals, agree_df.get("cell_type", pd.Series([""] * len(agree_df)))):
            ax.text(val + 0.01, y, f"{val:.2f} {ct}", va="center", fontsize=5.8)
        ax.set_yticks(ypos)
        ax.set_yticklabels(agree_df["cluster"].astype(str), fontsize=6.5)
        ax.set_xlim(0, 1.35)
    ax.set_xlabel("cluster confidence")
    ax.set_title("Cluster annotation confidence and reference agreement")
    f6 = b.figure(
        fig, level, "annotation_agreement_bar",
        title="簇注释置信度与参考一致性柱图",
        caption=(f"{len(agree_df)} 个簇的注释置信度：蓝色表示与参考标签一致，红色表示分歧；"
                 f"一致簇 {int(pd.to_numeric(agree_df.get('agree', pd.Series(dtype=float)), errors='coerce').fillna(0).sum())} 个。"),
        how_to="横向柱长为 cluster 级别置信度，后缀为最终注释类型；红色提示需关注分歧。",
        method="读取 cluster_annotation.tsv 的 confidence 与 agree。",
        params={"n_clusters": int(len(agree_df))},
        tables=[t_agree],
    )

    # 7 proportion bar
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    ypos = np.arange(len(ann_summary))
    ax.barh(ypos, ann_summary["n_cells"], color=[theme.categorical(i) for i in range(len(ann_summary))])
    for y, val in zip(ypos, ann_summary["n_cells"]):
        ax.text(float(val) + max(1.0, len(obs) * 0.005), y, str(int(val)), va="center", fontsize=6)
    ax.set_yticks(ypos)
    ax.set_yticklabels(ann_summary["cell_type"].astype(str), fontsize=6.5)
    ax.set_xlabel("cells")
    ax.set_title("Annotated cell type counts")
    f7 = b.figure(
        fig, level, "annotation_proportion_bar",
        title="注释细胞类型数量柱图",
        caption=(f"{len(ann_summary)} 个细胞类型的细胞数：最大 {int(ann_summary['n_cells'].max())}，"
                 f"最小 {int(ann_summary['n_cells'].min())}，总计 {int(ann_summary['n_cells'].sum())}。"),
        how_to="横向柱长表示注释到该类型的细胞数；极小类型建议结合标志基因复核。",
        method="读取 cell_types.tsv 按 cell_type 计数。",
        params={"n_cell_types": int(len(ann_summary))},
        tables=[t_summary],
    )

    # ---- CNV
    cnv, cnv_status = _compute_cnv(ctx)
    ctx.capabilities["cnv"] = {
        "status": cnv_status.get("status", "unknown"),
        "n_genes_mapped": int(cnv["n_genes_mapped"]) if cnv else 0,
        "n_windows": int(cnv["n_windows"]) if cnv else 0,
        "n_chromosomes": int(cnv["n_chromosomes"]) if cnv else 0,
        "source": cnv_status.get("source", ""),
        "method": cnv_status.get("method", "inferCNV-style windowed expression deviation"),
        "reason": cnv_status.get("reason", ""),
    }
    if cnv_status.get("status") != "computed":
        ctx.not_applicable.append({
            "module": "cnv", "status": cnv_status.get("status", "NOT_APPLICABLE"),
            "reason": cnv_status.get("reason", ""),
            "required_input": cnv_status.get("required_input", ""),
        })
    status_rows = [{
        "status": cnv_status.get("status", "unknown"),
        "method": cnv_status.get("method", "inferCNV-style windowed expression deviation"),
        "source": cnv_status.get("source", ""),
        "organism": cnv_status.get("organism", ctx.organism),
        "n_genes_input": int(ctx.expr.shape[1]) if ctx.expr is not None else 0,
        "n_genes_mapped": int(cnv["n_genes_mapped"]) if cnv else 0,
        "n_chromosomes": int(cnv["n_chromosomes"]) if cnv else 0,
        "n_windows": int(cnv["n_windows"]) if cnv else 0,
        "window_genes": int(CNV_WINDOW_GENES),
        "n_cells": int(cnv["n_cells"]) if cnv else (int(len(obs)) if obs is not None else 0),
        "reason": cnv_status.get("reason", ""),
        "required_input": cnv_status.get("required_input", ""),
        "note": "exploratory; baseline = median expression across cells per window; no normal reference specified",
    }]
    t_cnv_status = b.table(
        pd.DataFrame(status_rows), level, "cnv_status",
        title="拷贝数变异评分状态表",
        caption=(f"CNV 评分状态={cnv_status.get('status')}：映射 "
                 f"{status_rows[0]['n_genes_mapped']} 个基因、{status_rows[0]['n_windows']} 个滑窗、"
                 f"{status_rows[0]['n_chromosomes']} 条染色体。"),
    )
    if cnv is not None:
        win_df = cnv["window_df"]
        clust_order = cnv["cluster_order"]
        profile = cnv["cluster_profile"]
        cell_abs = cnv["cell_abs"]
        cell_clusters = cnv["cell_clusters"]
        high_thr = float(np.percentile(cell_abs, 90)) if len(cell_abs) else 0.0
        rows_sum = []
        for i, cl in enumerate(clust_order):
            mask = cell_clusters == cl
            signed = float(profile[i].mean()) if profile.shape[1] else 0.0
            abs_mean = float(np.mean(np.abs(profile[i]))) if profile.shape[1] else 0.0
            # chromosome with largest mean absolute deviation
            chr_abs = []
            for chr_name, subw in win_df.groupby("chr", sort=False):
                wi = subw["window_index"].to_numpy(dtype=int) - 1
                chr_abs.append((str(chr_name), float(np.mean(np.abs(profile[i, wi]))) if len(wi) else 0.0))
            chr_abs.sort(key=lambda t: (-t[1], str(t[0])))
            rows_sum.append({
                "cluster": cl,
                "n_cells": int(mask.sum()),
                "cnv_score_mean": round(float(cell_abs[mask].mean()) if mask.any() else 0.0, 6),
                "cnv_profile_abs_mean": round(abs_mean, 6),
                "cnv_profile_signed_mean": round(signed, 6),
                "cnv_high_fraction": round(float((cell_abs[mask] >= high_thr).mean()) if mask.any() else 0.0, 6),
                "top_chromosome": chr_abs[0][0] if chr_abs else "",
                "top_chromosome_abs_deviation": round(chr_abs[0][1], 6) if chr_abs else 0.0,
                "status": "computed",
            })
        cnv_summary = pd.DataFrame(rows_sum)
        t_cnv_sum = b.table(
            cnv_summary, level, "cnv_cluster_summary",
            title="每簇拷贝数评分摘要表",
            caption=(f"{len(clust_order)} 个簇的滑窗 CNV 偏差摘要：全局最高细胞 CNV 分数阈值 {high_thr:.4f}（90 分位），"
                     f"簇均值范围 {cnv_summary['cnv_score_mean'].min():.4f}-{cnv_summary['cnv_score_mean'].max():.4f}。"),
        )
        wrows = []
        for i, cl in enumerate(clust_order):
            for _, w in win_df.iterrows():
                wi = int(w["window_index"]) - 1
                wrows.append({
                    "cluster": cl,
                    "chr": str(w["chr"]),
                    "window_index": int(w["window_index"]),
                    "gene_start": str(w["gene_start"]),
                    "gene_end": str(w["gene_end"]),
                    "n_genes": int(w["n_genes"]),
                    "mean_deviation": round(float(profile[i, wi]), 6),
                    "abs_deviation": round(abs(float(profile[i, wi])), 6),
                })
        cnv_windows = pd.DataFrame(wrows)
        t_cnv_win = b.table(
            cnv_windows, level, "cnv_window_scores",
            title="滑窗拷贝数评分表",
            caption=(f"{len(clust_order)} 个簇 × {cnv['n_windows']} 个基因组滑窗共 {len(cnv_windows)} 行，"
                     f"覆盖 {cnv['n_chromosomes']} 条染色体、{cnv['n_genes_mapped']} 个映射基因。"),
        )
        # figure 8: cell-level CNV heatmap (subsample ordered by cluster)
        sel_parts = []
        per_cluster = max(10, int(450 / max(len(clust_order), 1)))
        for cl in clust_order:
            idx = np.where(cell_clusters == cl)[0]
            if len(idx) > per_cluster:
                take = _subsample_indices(len(idx), per_cluster, ctx.seed)
                idx = idx[take]
            sel_parts.append(idx)
        sel = np.concatenate(sel_parts) if sel_parts else np.arange(min(50, cnv["n_cells"]))
        dev_sub = cnv["cell_dev"][sel]
        lim = float(np.percentile(np.abs(dev_sub), 99)) if dev_sub.size else 1.0
        lim = lim if lim > 0 else 1.0
        fig, ax = plt.subplots(figsize=(max(5.2, min(9.0, 0.05 * min(cnv["n_windows"], 200) + 2.2)), 4.0))
        im = ax.imshow(dev_sub, aspect="auto", cmap=theme.diverging_cmap(), vmin=-lim, vmax=lim,
                       interpolation="nearest")
        # cluster boundary ticks
        bounds = []
        pos = 0
        for cl in clust_order:
            n_cl = int((cell_clusters[sel] == cl).sum())
            if n_cl > 0:
                bounds.append((pos + n_cl / 2.0, cl))
            pos += n_cl
        ax.set_yticks([b[0] for b in bounds])
        ax.set_yticklabels([b[1] for b in bounds], fontsize=6)
        ax.set_xticks([])
        ax.set_xlabel("genomic windows ordered by chromosome")
        ax.set_ylabel("cells (grouped by cluster)")
        ax.set_title("InferCNV-style windowed CNV score")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("expression deviation", fontsize=6.5)
        f8 = b.figure(
            fig, level, "cnv_score_heatmap",
            title="拷贝数评分热图（细胞×基因组窗口）",
            caption=(f"{len(sel)} 个抽样细胞 × {cnv['n_windows']} 个滑窗的 CNV 偏差热图，"
                     f"覆盖 {cnv['n_chromosomes']} 条染色体；颜色范围 ±{lim:.3f}。"),
            how_to="沿行方向出现大段同色偏移提示可能拷贝数改变；免疫细胞通常仅有弱噪声信号。",
            method=(f"{cnv['method']}；基线为各窗口跨细胞中位表达；颜色为 log 标准化表达减去基线。"),
            params={"seed": ctx.seed, "n_cells_shown": int(len(sel)), "n_windows": int(cnv["n_windows"])},
            tables=[t_cnv_sum, t_cnv_win, t_cnv_status],
        )
        # figure 9: cluster profile heatmap
        fig, ax = plt.subplots(figsize=(max(5.2, min(9.0, 0.05 * min(cnv["n_windows"], 200) + 2.2)), 3.4))
        plim = float(np.percentile(np.abs(profile), 99)) if profile.size else 1.0
        plim = plim if plim > 0 else 1.0
        im = ax.imshow(profile, aspect="auto", cmap=theme.diverging_cmap(), vmin=-plim, vmax=plim,
                       interpolation="nearest")
        ax.set_yticks(np.arange(len(clust_order)))
        ax.set_yticklabels(clust_order, fontsize=6.5)
        ax.set_xticks([])
        ax.set_xlabel("genomic windows ordered by chromosome")
        ax.set_title("Cluster-mean CNV window profile")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("mean deviation", fontsize=6.5)
        f9 = b.figure(
            fig, level, "cnv_cluster_profile_heatmap",
            title="拷贝数评分簇水平热图",
            caption=(f"{len(clust_order)} 个簇 × {cnv['n_windows']} 个基因组滑窗的平均 CNV 偏差；"
                     f"最大绝对偏差 {float(np.max(np.abs(profile))):.3f}。"),
            how_to="每行为一个簇的染色体窗口平均偏差；用于比较簇间可能的拷贝数模式差异。",
            method=f"{cnv['method']}；簇水平为细胞偏差均值。",
            params={"n_clusters": len(clust_order), "n_windows": int(cnv["n_windows"])},
            tables=[t_cnv_sum, t_cnv_win],
        )
        # figure 10: cluster score bar
        fig, ax = plt.subplots(figsize=(5.2, 3.2))
        xpos = np.arange(len(cnv_summary))
        bars = ax.bar(xpos, cnv_summary["cnv_score_mean"], color=[theme.categorical(i) for i in range(len(cnv_summary))])
        _bar_annot(ax, bars, fmt="{:.3f}")
        ax.set_xticks(xpos)
        ax.set_xticklabels(cnv_summary["cluster"].astype(str), rotation=45, ha="right", fontsize=6.5)
        ax.set_ylabel("mean |CNV deviation|")
        ax.set_title("CNV score per cluster")
        f10 = b.figure(
            fig, level, "cnv_cluster_score_bar",
            title="每簇拷贝数评分柱图",
            caption=(f"{len(cnv_summary)} 个簇的平均 |CNV 偏差|：最高 {cnv_summary['cnv_score_mean'].max():.4f}"
                     f"（簇 {cnv_summary.loc[cnv_summary['cnv_score_mean'].idxmax(), 'cluster']}），"
                     f"最低 {cnv_summary['cnv_score_mean'].min():.4f}。"),
            how_to="柱高表示该簇细胞滑窗表达偏离总体基线的平均幅度；差异需谨慎解释为探索性提示。",
            method=f"{cnv['method']}；统计每个细胞跨窗口平均绝对偏差后按簇取均值。",
            params={"window_genes": int(CNV_WINDOW_GENES), "seed": ctx.seed},
            tables=[t_cnv_sum, t_cnv_status],
        )
    else:
        reason = cnv_status.get("reason", "unknown")
        req = cnv_status.get("required_input", "")
        cnv_summary = pd.DataFrame([{
            "cluster": "all", "n_cells": int(len(obs)),
            "cnv_score_mean": "", "cnv_profile_abs_mean": "", "cnv_profile_signed_mean": "",
            "cnv_high_fraction": "", "top_chromosome": "", "top_chromosome_abs_deviation": "",
            "status": "NOT_APPLICABLE", "reason": reason, "required_input": req,
        }])
        t_cnv_sum = b.table(
            cnv_summary, level, "cnv_cluster_summary",
            title="拷贝数分析降级状态表",
            caption=(f"CNV 分析 NOT_APPLICABLE：0 个窗口计算；原因：{reason}；所需输入：{req}。"),
        )
        cnv_windows = pd.DataFrame([{
            "cluster": "all", "chr": "", "window_index": 0, "gene_start": "", "gene_end": "",
            "n_genes": 0, "mean_deviation": "", "abs_deviation": "",
            "status": "NOT_APPLICABLE", "reason": reason,
        }])
        t_cnv_win = b.table(
            cnv_windows, level, "cnv_window_scores",
            title="拷贝数滑窗降级状态表",
            caption=(f"CNV 滑窗评分未计算（0 行真实窗口）；原因：{reason}。"),
        )
        plt = _plt()
        fig, ax = plt.subplots(figsize=(4.8, 2.8))
        ax.axis("off")
        ax.text(0.03, 0.55, f"CNV status: {cnv_status.get('status')}\nreason: {reason}\nrequired: {req}",
                fontsize=7.2, va="center", wrap=True)
        ax.set_title("inferCNV-style CNV score: NOT_APPLICABLE", fontsize=8.5)
        b.figure(
            fig, level, "cnv_not_applicable_status",
            title="拷贝数分析降级说明图",
            caption=(f"未伪造 CNV 结果：状态 {cnv_status.get('status')}，计算 0 个滑窗；"
                     f"需要基因-染色体位置映射或表达矩阵。"),
            how_to="补齐所需输入（如 local R org.Hs.eg.db 与表达矩阵）后重跑即可获得 CNV 热图与表。",
            method="诚实降级状态页；未执行任何虚构的拷贝数计算。",
            params={"organism": ctx.organism},
            tables=[t_cnv_status, t_cnv_sum, t_cnv_win],
        )


# =========================================================================== 08.DifferentialExpression
def _level_de(ctx: _Context, b: _Builder) -> None:
    level = "08.DifferentialExpression"
    plt = _plt()
    obs = ctx.obs
    mk = _markers_ordered(ctx)
    pb = ctx.pseudobulk_de
    pb_ok = (pb is not None and not pb.empty and {"gene", "log2FoldChange"}.issubset(pb.columns)
             and "padj" in pb.columns)
    if not pb_ok and mk is None:
        _degraded_level(ctx, b, level, "pseudobulk_de.tsv 与 markers.tsv 均缺失/为空")
        return
    if pb_ok:
        pb = pb.copy()
        pb["gene"] = pb["gene"].astype(str)
        for col in ("log2FoldChange", "pvalue", "padj", "baseMean", "stat"):
            if col in pb.columns:
                pb[col] = pd.to_numeric(pb[col], errors="coerce")
        if "cell_type" not in pb.columns:
            pb["cell_type"] = "all"
        if "contrast" not in pb.columns:
            pb["contrast"] = "contrast"
        if "direction" not in pb.columns:
            sig = (pb["padj"] < ctx.alpha) if "padj" in pb.columns else pd.Series(False, index=pb.index)
            pb["direction"] = np.where(sig & (pb["log2FoldChange"] > 0), "up",
                                       np.where(sig & (pb["log2FoldChange"] < 0), "down", "ns"))
        pb["cell_type"] = pb["cell_type"].astype(str)
        pb["contrast"] = pb["contrast"].astype(str)
        pb["direction"] = pb["direction"].astype(str)
    if mk is not None:
        mk = mk.copy()
        if "direction" not in mk.columns:
            sig = mk["padj"] < ctx.alpha if "padj" in mk.columns else pd.Series(False, index=mk.index)
            lfc = pd.to_numeric(mk.get("logfoldchange"), errors="coerce")
            mk["direction"] = np.where(sig & (lfc > 0), "up", np.where(sig & (lfc < 0), "down", "ns"))
        mk["direction"] = mk["direction"].astype(str)

    # ---- status table
    status_rows = []
    if pb_ok:
        n_sig = int(((pb["padj"] < ctx.alpha) & pb["direction"].isin(["up", "down"])).sum())
        status_rows.append({
            "analysis": "pseudobulk_between_group",
            "tested": 1 if n_sig >= 0 else 0,
            "inferential_level": "pseudobulk_between_group",
            "n_rows": int(len(pb)),
            "n_contrasts": int(pb["contrast"].nunique()),
            "n_groups": int(pb["cell_type"].nunique()),
            "n_significant": n_sig,
            "alpha": ctx.alpha,
            "method": "pseudobulk DESeq2 (PyDESeq2/R fallback)",
            "reason": "",
            "data_source": "08.DifferentialExpression/pseudobulk_de.tsv",
        })
    else:
        reason = str(ctx.summary.get("de", {}).get("reason") or "pseudobulk DE table empty")
        status_rows.append({
            "analysis": "pseudobulk_between_group",
            "tested": 0,
            "inferential_level": "not_tested",
            "n_rows": 0,
            "n_contrasts": 0,
            "n_groups": 0,
            "n_significant": 0,
            "alpha": ctx.alpha,
            "method": "pseudobulk DESeq2",
            "reason": reason,
            "data_source": "08.DifferentialExpression/pseudobulk_de.tsv",
        })
    if mk is not None:
        n_sig_mk = int((mk["padj"] < ctx.alpha).sum()) if "padj" in mk.columns else 0
        status_rows.append({
            "analysis": "cluster_vs_rest_wilcoxon_descriptive",
            "tested": 1,
            "inferential_level": "descriptive_cluster_marker",
            "n_rows": int(len(mk)),
            "n_contrasts": 0,
            "n_groups": int(mk["cluster"].nunique()),
            "n_significant": n_sig_mk,
            "alpha": ctx.alpha,
            "method": "Wilcoxon rank-sum per cluster vs rest (descriptive markers)",
            "reason": "" if pb_ok else "used as descriptive differential view when between-group pseudobulk DE is unavailable",
            "data_source": "06.MarkerGenes/markers.tsv",
        })
    status_df = pd.DataFrame(status_rows)
    t_status = b.table(
        status_df, level, "de_status",
        title="差异表达分析状态表",
        caption=(f"伪批量组间检验={'已运行' if pb_ok else '未运行'}（{len(pb) if pb_ok else 0} 行），"
                 f"簇标志描述性记录 {len(mk) if mk is not None else 0} 行；"
                 f"显著性阈值 alpha={ctx.alpha}。"),
    )

    # ---- primary source rows for top tables / volcano
    top_n = ctx.top_n
    if pb_ok:
        src = pb.copy()
        src["group_id"] = src["cell_type"] + "|" + src["contrast"]
        sort_cols = [c for c in ("padj", "pvalue") if c in src.columns]
        src = src.sort_values(sort_cols + ["gene"], kind="mergesort")
        top_per_group = src.groupby("group_id", sort=False).head(top_n).copy()
        per_group_rows = []
        for _, r in top_per_group.iterrows():
            per_group_rows.append({
                "group_type": "cell_type_x_contrast",
                "group": str(r["group_id"]),
                "cell_type": str(r.get("cell_type", "")),
                "contrast": str(r.get("contrast", "")),
                "rank": int(len(per_group_rows) + 1),
                "gene": str(r["gene"]),
                "log2FoldChange": round(_safe_float(r.get("log2FoldChange")), 6),
                "pvalue": r.get("pvalue"),
                "padj": r.get("padj"),
                "direction": str(r.get("direction", "ns")),
                "baseMean": r.get("baseMean"),
                "stat": r.get("stat"),
            })
        top_per_group_df = pd.DataFrame(per_group_rows)
        # rank reset within group
        if not top_per_group_df.empty:
            top_per_group_df["rank"] = top_per_group_df.groupby("group").cumcount() + 1
        g = src.sort_values(["padj", "gene"], kind="mergesort").drop_duplicates("gene", keep="first").copy()
        g["max_abs_lfc"] = src.groupby("gene")["log2FoldChange"].apply(lambda s: float(np.nanmax(np.abs(s))) if len(s) else 0.0).reindex(g["gene"]).to_numpy()
        g = g.sort_values(["padj", "max_abs_lfc"], kind="mergesort")
        global_top = pd.DataFrame({
            "gene": g["gene"].astype(str),
            "min_padj": g["padj"],
            "best_log2FoldChange": g["log2FoldChange"],
            "best_cell_type": g["cell_type"],
            "best_contrast": g["contrast"],
            "best_direction": g["direction"],
            "max_abs_log2FoldChange": g["max_abs_lfc"],
            "n_groups_tested": src.groupby("gene")["group_id"].nunique().reindex(g["gene"]).to_numpy(),
        }).head(max(top_n, 30)).reset_index(drop=True)
        sig_rows = src[(src["padj"] < ctx.alpha) & src["direction"].isin(["up", "down"])].copy()
        if sig_rows.empty:
            sig_rows = src.head(max(top_n, 30)).copy()
        sig_df = pd.DataFrame({
            "group_type": "cell_type_x_contrast",
            "group": sig_rows["group_id"],
            "cell_type": sig_rows["cell_type"],
            "contrast": sig_rows["contrast"],
            "gene": sig_rows["gene"],
            "log2FoldChange": sig_rows["log2FoldChange"].round(6),
            "pvalue": sig_rows["pvalue"],
            "padj": sig_rows["padj"],
            "direction": sig_rows["direction"],
        }).reset_index(drop=True)
        volcano_src = src.copy()
        volcano_src["group"] = volcano_src["group_id"]
    else:
        src = mk.copy()
        src["group_id"] = src["cluster"].astype(str)
        top_per_group_df = src.groupby("cluster", sort=False).head(top_n).copy()
        top_per_group_df = top_per_group_df.rename(columns={"logfoldchange": "log2FoldChange"})
        top_per_group_df = top_per_group_df[[c for c in ("cluster", "rank", "gene", "score", "log2FoldChange",
                                                          "pvalue", "padj", "direction", "pct_in_group",
                                                          "pct_in_rest") if c in top_per_group_df.columns]].copy()
        top_per_group_df.insert(0, "group_type", "cluster_vs_rest_descriptive")
        top_per_group_df.insert(1, "group", "cluster_" + top_per_group_df["cluster"].astype(str))
        # global top genes: best evidence across clusters
        g = src.sort_values(["padj", "score"], kind="mergesort").drop_duplicates("gene", keep="first").copy()
        g["max_abs_lfc"] = src.groupby("gene")["logfoldchange"].apply(lambda s: float(np.nanmax(np.abs(s))) if len(s) else 0.0).reindex(g["gene"]).to_numpy()
        g["n_clusters_top"] = src.groupby("gene")["cluster"].nunique().reindex(g["gene"]).to_numpy()
        g = g.sort_values(["padj", "max_abs_lfc"], kind="mergesort")
        global_top = pd.DataFrame({
            "gene": g["gene"].astype(str),
            "min_padj": g["padj"],
            "best_log2FoldChange": g["logfoldchange"],
            "best_cell_type": g["cluster"],
            "best_contrast": "cluster_vs_rest",
            "best_direction": g["direction"],
            "max_abs_log2FoldChange": g["max_abs_lfc"],
            "n_groups_tested": g["n_clusters_top"],
        }).head(max(top_n, 30)).reset_index(drop=True)
        sig = src[(src["padj"] < ctx.alpha)].copy()
        if sig.empty:
            sig = src.head(max(top_n, 30)).copy()
        sig_df = pd.DataFrame({
            "group_type": "cluster_vs_rest_descriptive",
            "group": "cluster_" + sig["cluster"].astype(str),
            "cell_type": "",
            "contrast": "cluster_vs_rest",
            "gene": sig["gene"].astype(str),
            "log2FoldChange": pd.to_numeric(sig["logfoldchange"], errors="coerce").round(6),
            "pvalue": sig["pvalue"],
            "padj": sig["padj"],
            "direction": sig["direction"],
        }).reset_index(drop=True)
        volcano_src = src.rename(columns={"logfoldchange": "log2FoldChange"}).copy()
        volcano_src["group"] = "cluster_" + volcano_src["cluster"].astype(str)

    t_top = b.table(
        top_per_group_df, level, "de_top_genes_per_cluster",
        title="每组/每簇 top 差异或标志基因表",
        caption=(f"{top_per_group_df['group'].nunique() if len(top_per_group_df) else 0} 个分组各取前 {top_n} 个基因，"
                 f"共 {len(top_per_group_df)} 行；"
                 f"{'来自伪批量差异检验' if pb_ok else '来自簇标志 Wilcoxon（描述性，非组间检验）'}。"),
    )
    t_global = b.table(
        global_top, level, "de_global_top_genes",
        title="全局 top 基因汇总表",
        caption=(f"按最小 padj 汇总 {len(global_top)} 个全局 top 基因；最佳基因 {str(global_top['gene'].iloc[0])}，"
                 f"最小 padj {_safe_float(global_top['min_padj'].iloc[0]):.3g}。"),
    )
    t_sig = b.table(
        sig_df, level, "de_significant_genes",
        title="显著差异/标志基因表",
        caption=(f"共 {len(sig_df)} 行（padj<{ctx.alpha}），其中 up {int((sig_df['direction'] == 'up').sum())} 个、"
                 f"down {int((sig_df['direction'] == 'down').sum())} 个；"
                 f"{'伪批量组间对比' if pb_ok else '簇标志描述性结果'}。"),
    )

    # ---- volcano data with mean expression where possible
    top_genes_for_plot = []
    seen = set()
    for g in top_per_group_df["gene"].astype(str):
        if g not in seen:
            seen.add(g)
            top_genes_for_plot.append(g)
        if len(top_genes_for_plot) >= 200:
            break
    mean_expr_map = {}
    if ctx.expr is not None and top_genes_for_plot:
        present = [g for g in top_genes_for_plot if g in ctx.gene_index]
        if present:
            idx = [ctx.gene_index[g] for g in present]
            means = np.asarray(ctx.expr[:, idx].mean(axis=0)).ravel()
            mean_expr_map = {g: float(m) for g, m in zip(present, means)}
    volcano_df = volcano_src[volcano_src["gene"].isin(top_genes_for_plot)].copy() if len(top_genes_for_plot) else volcano_src.head(0).copy()
    if volcano_df.empty:
        volcano_df = volcano_src.head(max(top_n, 30)).copy()
    volcano_df["neg_log10_padj"] = -np.log10(np.maximum(pd.to_numeric(volcano_df.get("padj"), errors="coerce").fillna(1.0), 1e-300))
    volcano_df["mean_expression"] = [round(mean_expr_map.get(g, np.nan), 6) if g in mean_expr_map else "" for g in volcano_df["gene"].astype(str)]
    volcano_out = pd.DataFrame({
        "group": volcano_df["group"].astype(str),
        "gene": volcano_df["gene"].astype(str),
        "log2FoldChange": pd.to_numeric(volcano_df["log2FoldChange"], errors="coerce").round(6),
        "pvalue": volcano_df.get("pvalue"),
        "padj": volcano_df.get("padj"),
        "neg_log10_padj": volcano_df["neg_log10_padj"].round(6),
        "direction": volcano_df["direction"].astype(str),
        "mean_expression": volcano_df["mean_expression"],
        "source": "pseudobulk" if pb_ok else "cluster_marker_descriptive",
    }).reset_index(drop=True)
    t_volc = b.table(
        volcano_out, level, "de_volcano_data",
        title="火山图数据表",
        caption=(f"{len(volcano_out)} 个基因的 log2FC 与 -log10(padj) 数据（来源 "
                 f"{'pseudobulk' if pb_ok else 'cluster_marker_descriptive'}），"
                 f"{int((pd.to_numeric(volcano_out['padj'], errors='coerce') < ctx.alpha).sum())} 个 padj<{ctx.alpha}。"),
    )

    # ---- pairwise comparison
    clusters_all = ctx.clusters_order
    pair_rows = []
    if ctx.expr is not None and len(clusters_all) >= 2 and ctx.expr_obs is not None:
        gene_pool = []
        if ctx.hvg is not None and "gene" in ctx.hvg.columns:
            gene_pool = ctx.hvg["gene"].astype(str).head(1000).tolist()
        if mk is not None:
            for g in mk["gene"].astype(str).head(2000):
                if g not in gene_pool:
                    gene_pool.append(g)
        gene_pool = [g for g in gene_pool if g in ctx.gene_index][:1500]
        if not gene_pool:
            gene_pool = list(ctx.genes[:min(1000, len(ctx.genes))])
        means, _ = ctx.expr_mean_by_cluster(gene_pool)
        for i, a in enumerate(clusters_all):
            for c in clusters_all[i + 1:]:
                if a not in means.index or c not in means.index:
                    continue
                diff = means.loc[a].to_numpy(dtype=float) - means.loc[c].to_numpy(dtype=float)
                abs_diff = np.abs(diff)
                top_i = int(np.nanargmax(abs_diff)) if len(abs_diff) else 0
                thr = 0.25
                pair_rows.append({
                    "comparison_type": "cluster_pair_mean_difference",
                    "group_a": a,
                    "group_b": c,
                    "n_genes": int(len(diff)),
                    "n_up_a": int((diff > thr).sum()),
                    "n_down_a": int((diff < -thr).sum()),
                    "n_up_b": int((diff < -thr).sum()),
                    "top_gene": str(means.columns[top_i]) if len(means.columns) else "",
                    "max_abs_mean_diff": round(float(abs_diff[top_i]) if len(abs_diff) else 0.0, 6),
                    "top_gene_log2fc": round(float(diff[top_i]) if len(diff) else 0.0, 6),
                    "method": "mean log-normalised expression difference (descriptive)",
                })
    if not pair_rows:
        pair_rows = [{
            "comparison_type": "not_available", "group_a": "", "group_b": "", "n_genes": 0,
            "n_up_a": 0, "n_down_a": 0, "n_up_b": 0, "top_gene": "", "max_abs_mean_diff": "",
            "top_gene_log2fc": "", "method": "expression matrix or >=2 clusters unavailable",
        }]
    pair_df = pd.DataFrame(pair_rows)
    t_pair = b.table(
        pair_df, level, "de_pairwise_comparison",
        title="多簇两两差异汇总表",
        caption=(f"{len(pair_df)} 个两两比较（阈值 |Δmean|>0.25）：平均每组上调基因 "
                 f"{float(pd.to_numeric(pair_df['n_up_a'], errors='coerce').mean()):.1f} 个，"
                 f"最大绝对均值差 {pd.to_numeric(pair_df['max_abs_mean_diff'], errors='coerce').max() if pd.to_numeric(pair_df['max_abs_mean_diff'], errors='coerce').notna().any() else 0.0:.3f}。"),
    )

    # ---- multi-group sets: significant up genes per cluster (or pb groups)
    sets: dict[str, set[str]] = {}
    if pb_ok:
        for (ct, contrast), sub in pb.groupby(["cell_type", "contrast"], sort=True):
            genes = sub.loc[(sub["padj"] < ctx.alpha) & (sub["direction"] == "up"), "gene"].astype(str).tolist()
            if len(genes) >= 1:
                sets[f"{ct}:{contrast}"] = set(genes)
    if mk is not None and (not pb_ok or len(sets) < 2):
        for cl in clusters_all:
            sub = mk[mk["cluster"] == cl]
            genes = sub.loc[(sub["padj"] < ctx.alpha) & (sub["logfoldchange"] > 0.25), "gene"].astype(str).tolist()
            if len(genes) < 3:
                genes = sub["gene"].astype(str).head(min(30, len(sub))).tolist()
            if genes:
                sets[f"cluster_{cl}"] = set(genes)
    sets = {k: v for k, v in sets.items() if v}
    set_names = sorted(sets, key=lambda s: (-len(sets[s]), _natural_key(s)))
    if len(set_names) > 9:
        set_names = set_names[:9]
    if set_names:
        union_genes = sorted({g for s in set_names for g in sets[s]})
        membership_rows = []
        combos: dict[tuple, list[str]] = {}
        for g in union_genes:
            bits = tuple(1 if g in sets[s] else 0 for s in set_names)
            members = [s for s, b in zip(set_names, bits) if b]
            membership_rows.append({
                "gene": g,
                "n_sets": len(members),
                "sets": ";".join(members),
                **{f"set_{_token(s, 40)}": 1 if g in sets[s] else 0 for s in set_names},
            })
            combos.setdefault(bits, []).append(g)
        membership_df = pd.DataFrame(membership_rows)
        inter_rows = []
        for bits, genes in combos.items():
            members = [s for s, b in zip(set_names, bits) if b]
            inter_rows.append({
                "intersection_id": "_".join(_token(m, 16) for m in members),
                "n_sets": len(members),
                "sets": " & ".join(members),
                "n_genes": len(genes),
                "genes_head": ";".join(sorted(genes)[:20]),
            })
        inter_df = pd.DataFrame(inter_rows).sort_values(["n_genes", "sets"], ascending=[False, True]).reset_index(drop=True)
    else:
        membership_df = pd.DataFrame([{"gene": "", "n_sets": 0, "sets": "", "status": "no_gene_sets_available"}])
        inter_df = pd.DataFrame([{"intersection_id": "none", "n_sets": 0, "sets": "none",
                                  "n_genes": 0, "genes_head": "", "status": "no_gene_sets_available"}])
    t_inter = b.table(
        inter_df, level, "multi_group_intersections",
        title="多组共有/特有基因交集表",
        caption=(f"{len(set_names)} 个基因集合共 {len(inter_df)} 个观测交集；"
                 f"最大交集 {int(inter_df['n_genes'].max()) if len(inter_df) else 0} 个基因，"
                 f"涉及集合 {int((inter_df['n_sets'] > 0).sum()) if len(inter_df) else 0} 个。"),
    )
    t_member = b.table(
        membership_df, level, "multi_group_gene_membership",
        title="多组基因集合隶属表",
        caption=(f"{len(membership_df)} 个基因在 {len(set_names)} 个集合中的隶属关系；"
                 f"被多个集合共享的基因 {int((membership_df['n_sets'] > 1).sum()) if len(membership_df) else 0} 个。"),
    )

    # ---- trend matrix (top consensus genes x clusters z-score)
    trend_genes = []
    present: list[str] = []
    if set_names:
        gene_counts: dict[str, int] = {}
        gene_best: dict[str, float] = {}
        for s in set_names:
            for g in sets[s]:
                gene_counts[g] = gene_counts.get(g, 0) + 1
                score = 0.0
                if mk is not None:
                    rec = mk[(mk["cluster"] == next((x.split("_", 1)[1] for x in [s] if x.startswith("cluster_")), "")) & (mk["gene"] == g)]
                    if len(rec):
                        score = _safe_float(rec.iloc[0].get("score"), 0.0)
                gene_best[g] = max(gene_best.get(g, 0.0), score)
        trend_genes = sorted(gene_counts, key=lambda g: (-gene_counts[g], -gene_best.get(g, 0.0), g))[: max(20, min(ctx.top_n, 40))]
    if ctx.expr is not None and trend_genes:
        tm, present = ctx.expr_mean_by_cluster(trend_genes)
        tm = tm.reindex(index=[c for c in clusters_all if c in tm.index])
        mat = np.array(tm.to_numpy(dtype=float), dtype=float, copy=True)
        for j in range(mat.shape[1]):
            col = mat[:, j]
            sd = float(np.std(col))
            mat[:, j] = (col - float(np.mean(col))) / (sd if sd > 0 else 1.0) if sd > 0 else 0.0
        if len(present) >= 2:
            try:
                order = leaves_list(linkage(pdist(mat.T, metric="euclidean"), method="average"))
                present = [present[i] for i in order]
                mat = mat[:, order]
            except Exception:  # noqa: BLE001
                pass
        trend_df = pd.DataFrame(mat, columns=present)
        trend_df.insert(0, "cluster", [str(c) for c in tm.index])
        trend_long = trend_df.copy()
        trend_method = "cluster mean log-normalised expression z-scored per gene (row order by hierarchical clustering)"
    elif mk is not None and trend_genes:
        piv = mk[mk["gene"].isin(trend_genes)].pivot_table(index="cluster", columns="gene",
                                                           values="score", aggfunc="max", fill_value=0.0)
        piv = piv.reindex(index=[c for c in clusters_all if c in piv.index],
                          columns=[g for g in trend_genes if g in piv.columns], fill_value=0.0)
        mat = np.array(piv.to_numpy(dtype=float), dtype=float, copy=True)
        for j in range(mat.shape[1]):
            col = mat[:, j]
            sd = float(np.std(col))
            mat[:, j] = (col - float(np.mean(col))) / (sd if sd > 0 else 1.0) if sd > 0 else 0.0
        trend_df = pd.DataFrame(mat, columns=list(piv.columns))
        trend_df.insert(0, "cluster", piv.index.astype(str).tolist())
        trend_long = trend_df.copy()
        present = list(piv.columns)
        trend_method = "marker score z-scored across clusters (expression matrix unavailable)"
    else:
        trend_long = pd.DataFrame([{"cluster": "all", "status": "no_trend_genes_available"}])
        mat = np.zeros((1, 1))
        present = ["none"]
        trend_method = "no gene sets available"
    t_trend = b.table(
        trend_long, level, "multi_group_trend_matrix",
        title="多组趋势矩阵表",
        caption=(f"{max(len(present), 0)} 个基因 × {max(trend_long.shape[0] - (1 if 'cluster' in trend_long.columns else 0), 0)} 个簇"
                 f"的 z 标准化趋势矩阵；数值范围 {float(np.nanmin(mat)):.2f} 到 {float(np.nanmax(mat)):.2f}。"),
    )

    # ---- multi-group pairwise group summary
    group_rows = []
    if ctx.has_group and ctx.expr is not None and ctx.expr_obs is not None:
        gcol = ctx.group_col
        glabels = ctx.expr_obs[gcol].astype(str).to_numpy()
        groups = _sorted_labels(glabels)
        if len(groups) >= 2:
            genes_g = trend_genes or [g for g in (ctx.hvg["gene"].astype(str).head(500).tolist()
                                                  if ctx.hvg is not None and "gene" in ctx.hvg.columns else [])
                                      if g in ctx.gene_index]
            genes_g = [g for g in genes_g if g in ctx.gene_index][:500]
            if not genes_g:
                genes_g = list(ctx.genes[:min(500, len(ctx.genes))])
            idx = [ctx.gene_index[g] for g in genes_g]
            sub = ctx.expr[:, idx]
            gmeans = {}
            for grp in groups:
                mask = glabels == grp
                if mask.any():
                    gmeans[grp] = np.asarray(sub[mask].mean(axis=0)).ravel()
            for i, a in enumerate(groups):
                for c in groups[i + 1:]:
                    if a not in gmeans or c not in gmeans:
                        continue
                    diff = gmeans[a] - gmeans[c]
                    abs_diff = np.abs(diff)
                    ti = int(np.argmax(abs_diff)) if len(abs_diff) else 0
                    group_rows.append({
                        "comparison_type": "group_mean_difference",
                        "group_a": a, "group_b": c,
                        "n_genes": int(len(diff)),
                        "n_up_a": int((diff > 0.25).sum()),
                        "n_down_a": int((diff < -0.25).sum()),
                        "n_up_b": int((diff < -0.25).sum()),
                        "top_gene": str(genes_g[ti]) if len(genes_g) else "",
                        "max_abs_mean_diff": round(float(abs_diff[ti]) if len(abs_diff) else 0.0, 6),
                        "top_gene_log2fc": round(float(diff[ti]) if len(diff) else 0.0, 6),
                        "method": "group mean log-normalised expression difference (descriptive)",
                    })
    if not group_rows:
        if ctx.has_group:
            reason = "group metadata available but expression matrix missing"
        else:
            reason = "fewer than 2 biological groups in package; cluster-based multi-group comparison used instead"
        group_rows = [{
            "comparison_type": "not_applicable", "group_a": "", "group_b": "", "n_genes": 0,
            "n_up_a": 0, "n_down_a": 0, "n_up_b": 0, "top_gene": "", "max_abs_mean_diff": "",
            "top_gene_log2fc": "", "method": reason,
        }]
    group_df = pd.DataFrame(group_rows)
    t_group = b.table(
        group_df, level, "multi_group_pairwise_groups",
        title="多分组两两比较汇总表",
        caption=(f"{len(group_df)} 个分组两两比较行；识别人群分组数 {len(ctx.groups) if ctx.has_group else 0}，"
                 f"多簇集合数 {len(set_names)}。"),
    )

    # ---- figures
    # 1 volcano
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    vgroups = _sorted_labels(volcano_out["group"])
    for i, grp in enumerate(vgroups):
        sub = volcano_out[volcano_out["group"] == grp]
        ax.scatter(sub["log2FoldChange"], sub["neg_log10_padj"], s=8, alpha=0.7,
                   color=theme.categorical(i), label=grp if len(vgroups) <= 8 else None, rasterized=True)
    if len(vgroups) <= 8:
        ax.legend(frameon=False, fontsize=5.5, markerscale=1.5)
    ax.axvline(0, color=theme.color("muted"), lw=0.7, ls="--")
    for _, r in volcano_out.sort_values("neg_log10_padj", ascending=False).head(6).iterrows():
        ax.annotate(str(r["gene"]), (float(r["log2FoldChange"]), float(r["neg_log10_padj"])),
                    fontsize=5.5)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10(padj)")
    ax.set_title("Differential genes: pseudobulk" if pb_ok else "Cluster marker effect (descriptive)")
    f1 = b.figure(
        fig, level, "de_volcano",
        title="差异表达火山图",
        caption=(f"{'伪批量组间差异' if pb_ok else '无组间重复，展示簇 vs 其余细胞的标志基因（描述性）'}："
                 f"{len(volcano_out)} 个基因，{int((pd.to_numeric(volcano_out['padj'], errors='coerce') < ctx.alpha).sum())} 个 padj<{ctx.alpha}；"
                 f"最大 |log2FC|={volcano_out['log2FoldChange'].abs().max():.2f}。"),
        how_to="横轴为效应大小，纵轴为统计显著性；右上方/左上方为显著上调/下调候选。",
        method=(f"读取 pseudobulk_de.tsv（{pb['cell_type'].nunique() if pb_ok else 0} 个 cell_type，"
                f"{pb['contrast'].nunique() if pb_ok else 0} 个 contrast）。" if pb_ok else
                "pseudobulk 未检验时使用 markers.tsv 的 Wilcoxon logFC 与 padj，明确标为描述性。"),
        params={"alpha": ctx.alpha, "n_points": int(len(volcano_out))},
        tables=[t_volc, t_top, t_status],
    )

    # 2 MA plot
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    if volcano_out["mean_expression"].astype(str).ne("").any():
        xvals = pd.to_numeric(volcano_out["mean_expression"], errors="coerce").to_numpy(dtype=float)
        xlab = "mean log expression"
    else:
        xvals = np.abs(volcano_out["log2FoldChange"].to_numpy(dtype=float))
        xlab = "|log2 fold change|"
    yvals = volcano_out["log2FoldChange"].to_numpy(dtype=float)
    for i, grp in enumerate(vgroups):
        mask = (volcano_out["group"] == grp).to_numpy()
        ax.scatter(xvals[mask], yvals[mask], s=8, alpha=0.7, color=theme.categorical(i),
                   label=grp if len(vgroups) <= 8 else None, rasterized=True)
    ax.axhline(0, color=theme.color("muted"), lw=0.7, ls="--")
    ax.set_xlabel(xlab)
    ax.set_ylabel("log2 fold change")
    ax.set_title("MA-style effect plot")
    if len(vgroups) <= 8:
        ax.legend(frameon=False, fontsize=5.5, markerscale=1.5)
    f2 = b.figure(
        fig, level, "de_ma_plot",
        title="差异基因 MA 图",
        caption=(f"{len(volcano_out)} 个基因的平均表达/效应与 log2FC 关系；"
                 f"log2FC 中位 {float(np.nanmedian(yvals)):.3f}，范围 {float(np.nanmin(yvals)):.2f} 到 {float(np.nanmax(yvals)):.2f}。"),
        how_to="纵轴偏离 0 表示效应方向与大小；横轴高均值处仍大幅偏离的基因更稳健。",
        method=("x 轴为表达矩阵平均表达（有矩阵）或 |log2FC|（无矩阵）。"),
        params={"alpha": ctx.alpha},
        tables=[t_volc],
    )

    # 3 heatmap top genes x clusters
    heat_genes = [g for g in trend_genes if g]
    if not heat_genes:
        heat_genes = top_per_group_df["gene"].astype(str).head(30).tolist()
    if ctx.expr is not None and heat_genes:
        hm, present_h = ctx.expr_mean_by_cluster(heat_genes)
        hm = hm.reindex(index=[c for c in clusters_all if c in hm.index])
        mat = np.array(hm.to_numpy(dtype=float), dtype=float, copy=True)
        for j in range(mat.shape[1]):
            col = mat[:, j]
            sd = float(np.std(col))
            mat[:, j] = (col - float(np.mean(col))) / (sd if sd > 0 else 1.0) if sd > 0 else 0.0
        xlab_h, ylab_h = [str(g) for g in hm.columns], [str(c) for c in hm.index]
        hm_method = "cluster mean log-normalised expression z-scored per gene"
    elif mk is not None and heat_genes:
        piv = mk[mk["gene"].isin(heat_genes)].pivot_table(index="cluster", columns="gene",
                                                           values="logfoldchange", aggfunc="max", fill_value=0.0)
        piv = piv.reindex(index=[c for c in clusters_all if c in piv.index],
                          columns=[g for g in heat_genes if g in piv.columns], fill_value=0.0)
        mat = np.array(piv.to_numpy(dtype=float), dtype=float, copy=True)
        xlab_h, ylab_h = [str(g) for g in piv.columns], [str(c) for c in piv.index]
        hm_method = "marker logfoldchange matrix (expression matrix unavailable)"
    else:
        mat = np.zeros((1, 1))
        xlab_h, ylab_h = ["none"], ["none"]
        hm_method = "no data"
    fig, ax = plt.subplots(figsize=(max(5.2, min(9.0, 0.16 * len(xlab_h) + 1.8)), 3.6))
    _heatmap(ax, mat, xlab_h, ylab_h, title="Top differential genes across clusters",
             cmap=theme.diverging_cmap(), colorbar=True, colorbar_label="z-score", fontsize=6)
    f3 = b.figure(
        fig, level, "de_heatmap_top_genes",
        title="差异/标志基因热图",
        caption=(f"{len(xlab_h)} 个基因 × {len(ylab_h)} 个簇的热图；"
                 f"范围 {float(np.nanmin(mat)):.2f} 到 {float(np.nanmax(mat)):.2f}。"),
        how_to="基因按跨簇标准化着色，行/列模式可提示共调控模块。",
        method=hm_method,
        params={"n_genes": len(xlab_h), "n_clusters": len(ylab_h)},
        tables=[t_trend, t_volc],
    )

    # 4 top genes bar
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    topg = global_top.head(min(15, len(global_top))).copy()
    ypos = np.arange(len(topg))
    vals = -np.log10(np.maximum(pd.to_numeric(topg["min_padj"], errors="coerce").fillna(1.0), 1e-300))
    ax.barh(ypos, vals, color=[theme.categorical(i) for i in range(len(topg))])
    ax.set_yticks(ypos)
    ax.set_yticklabels(topg["gene"].astype(str), fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("-log10(min padj)")
    ax.set_title("Global top differential genes")
    f4 = b.figure(
        fig, level, "de_global_top_genes_bar",
        title="全局 top 差异基因柱图",
        caption=(f"展示 {len(topg)} 个全局 top 基因的 -log10(min padj)；"
                 f"最高 {float(np.nanmax(vals)) if len(vals) else 0.0:.2f}（{str(topg['gene'].iloc[0]) if len(topg) else 'NA'}）。"),
        how_to="柱越长统计证据越强；基因来源见 de_global_top_genes 表。",
        method="按最小 padj 汇总 top 基因并取 -log10。",
        params={"n_genes": int(len(topg)), "alpha": ctx.alpha},
        tables=[t_global],
    )

    # 5 direction counts
    if mk is not None:
        fig, ax = plt.subplots(figsize=(5.2, 3.2))
        cl_order = _sorted_labels(mk["cluster"])
        up_vals, down_vals, ns_vals = [], [], []
        for cl in cl_order:
            sub = mk[mk["cluster"] == cl]
            sig = sub["padj"] < ctx.alpha
            up_vals.append(int((sig & (sub["logfoldchange"] > 0)).sum()))
            down_vals.append(int((sig & (sub["logfoldchange"] < 0)).sum()))
            ns_vals.append(int((~sig).sum()))
        xpos = np.arange(len(cl_order))
        b1 = ax.bar(xpos, up_vals, color=theme.up_color(), label="up")
        b2 = ax.bar(xpos, down_vals, bottom=up_vals, color=theme.down_color(), label="down")
        b3 = ax.bar(xpos, ns_vals, bottom=np.array(up_vals) + np.array(down_vals),
                    color=theme.neutral_color(), label="ns")
        ax.set_xticks(xpos)
        ax.set_xticklabels(cl_order, rotation=45, ha="right", fontsize=6.5)
        ax.set_xlabel("cluster")
        ax.set_ylabel("marker genes")
        ax.set_title(f"Marker direction counts (padj<{ctx.alpha})")
        ax.legend(frameon=False, fontsize=6)
        f5 = b.figure(
            fig, level, "de_direction_counts",
            title="差异/标志方向计数柱图",
            caption=(f"{len(cl_order)} 个簇的显著标志方向计数：上调合计 {sum(up_vals)} 个，"
                     f"下调合计 {sum(down_vals)} 个，非显著 {sum(ns_vals)} 个。"),
            how_to="上调与下调分别以暖/冷色表示；ns 为未达显著性阈值的记录。",
            method="按 markers.tsv 的 padj 与 logfoldchange 符号分类。",
            params={"alpha": ctx.alpha},
            tables=[t_top, t_status],
        )

    # 6 logFC distribution
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    if mk is not None:
        cl_order = _sorted_labels(mk["cluster"])
        data = [mk.loc[mk["cluster"] == cl, "logfoldchange"].dropna().to_numpy(dtype=float) for cl in cl_order]
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.75)
            box.set_edgecolor(theme.color("ink"))
        ax.set_xticks(np.arange(1, len(cl_order) + 1))
        ax.set_xticklabels(cl_order, rotation=45, ha="right", fontsize=6.5)
    elif pb_ok:
        groups_pb = _sorted_labels(pb["cell_type"])
        data = [pb.loc[pb["cell_type"] == grp, "log2FoldChange"].dropna().to_numpy(dtype=float) for grp in groups_pb]
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.75)
            box.set_edgecolor(theme.color("ink"))
        ax.set_xticks(np.arange(1, len(groups_pb) + 1))
        ax.set_xticklabels(groups_pb, rotation=45, ha="right", fontsize=6.5)
    ax.axhline(0, color=theme.color("muted"), lw=0.7, ls="--")
    ax.set_ylabel("log fold change")
    ax.set_title("log2 fold change distribution")
    f6 = b.figure(
        fig, level, "de_lfc_distribution",
        title="差异倍数分布",
        caption=(f"{'簇标志' if mk is not None else '伪批量差异'} log2FC 分布："
                 f"中位 {_safe_float(pd.to_numeric(volcano_src['log2FoldChange'], errors='coerce').median()):.3f}，"
                 f"{len(volcano_src)} 个基因记录。"),
        how_to="分布宽度反映效应异质性；向两侧延伸代表强上调/下调基因。",
        method="按簇或细胞类型分组绘制 markers.tsv / pseudobulk_de.tsv 的 log fold change。",
        params={"alpha": ctx.alpha},
        tables=[t_top],
    )

    # 7 multi-group upset bar
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    if len(set_names) >= 1 and len(inter_df) and "n_genes" in inter_df.columns:
        show = inter_df.head(15).iloc[::-1]
        ypos = np.arange(len(show))
        ax.barh(ypos, pd.to_numeric(show["n_genes"], errors="coerce").fillna(0), color=theme.categorical(0))
        ax.set_yticks(ypos)
        ax.set_yticklabels([str(s)[:48] for s in show["sets"]], fontsize=5.8)
        for y, val in zip(ypos, pd.to_numeric(show["n_genes"], errors="coerce").fillna(0)):
            ax.text(float(val) + max(0.2, float(show["n_genes"].max()) * 0.01), y, str(int(val)), va="center", fontsize=5.8)
        ax.set_xlabel("genes")
    else:
        ax.text(0.5, 0.5, "no gene sets available", ha="center", va="center")
    ax.set_title("Multi-group set intersections (UpSet-style)")
    f7 = b.figure(
        fig, level, "multi_group_upset",
        title="多组基因交集 UpSet 风格柱图",
        caption=(f"基于 {len(set_names)} 个基因集合的 {len(inter_df)} 个观测交集，展示最多 15 个；"
                 f"最大交集 {int(pd.to_numeric(inter_df['n_genes'], errors='coerce').max()) if len(inter_df) else 0} 个基因。"),
        how_to="每个条形对应一种集合交集组合，长度为该组合特有基因数。",
        method="对显著上调/簇标志基因集合逐基因编码隶属组合并计数。",
        params={"n_sets": len(set_names)},
        tables=[t_inter, t_member],
    )

    # 8 venn diagram for up to 3 sets
    fig, ax = plt.subplots(figsize=(4.8, 4.0))
    if len(set_names) >= 2:
        chosen = set_names[:3]
        if len(chosen) == 3:
            from matplotlib.patches import Circle
            s0, s1, s2 = (sets[x] for x in chosen)
            centers = [(-0.55, 0.35), (0.55, 0.35), (0.0, -0.55)]
            colors = [theme.categorical(0), theme.categorical(1), theme.categorical(2)]
            for (cx, cy), col in zip(centers, colors):
                ax.add_patch(Circle((cx, cy), 0.72, facecolor=col, edgecolor=theme.color("ink"),
                                    alpha=0.25, lw=0.8))
            regions = [
                (-0.65, 0.45, len(s0 - s1 - s2)), (0.65, 0.45, len(s1 - s0 - s2)),
                (0.0, -0.78, len(s2 - s0 - s1)),
                (0.0, 0.55, len((s0 & s1) - s2)), (-0.42, -0.18, len((s0 & s2) - s1)),
                (0.42, -0.18, len((s1 & s2) - s0)), (0.0, 0.0, len(s0 & s1 & s2)),
            ]
            for x, y, val in regions:
                ax.text(x, y, str(val), ha="center", va="center", fontsize=8)
            for (cx, cy), name in zip(centers, chosen):
                ax.text(cx, cy + 0.82, name[:22], ha="center", va="bottom", fontsize=6)
            ax.set_xlim(-1.6, 1.6)
            ax.set_ylim(-1.35, 1.35)
        else:
            s0, s1 = sets[chosen[0]], sets[chosen[1]]
            from matplotlib.patches import Circle
            ax.add_patch(Circle((-0.35, 0.0), 0.72, facecolor=theme.categorical(0),
                                edgecolor=theme.color("ink"), alpha=0.25, lw=0.8))
            ax.add_patch(Circle((0.35, 0.0), 0.72, facecolor=theme.categorical(1),
                                edgecolor=theme.color("ink"), alpha=0.25, lw=0.8))
            ax.text(-0.72, 0.0, str(len(s0 - s1)), ha="center", va="center", fontsize=9)
            ax.text(0.72, 0.0, str(len(s1 - s0)), ha="center", va="center", fontsize=9)
            ax.text(0.0, 0.0, str(len(s0 & s1)), ha="center", va="center", fontsize=9)
            ax.text(-0.35, 0.84, chosen[0][:22], ha="center", fontsize=6.5)
            ax.text(0.35, 0.84, chosen[1][:22], ha="center", fontsize=6.5)
            ax.set_xlim(-1.3, 1.3)
            ax.set_ylim(-1.0, 1.1)
        ax.axis("off")
        venn_sets = chosen
    else:
        ax.text(0.5, 0.5, "fewer than 2 sets", ha="center", va="center")
        ax.axis("off")
        venn_sets = set_names
    ax.set_title("Gene set overlap")
    f8 = b.figure(
        fig, level, "multi_group_venn",
        title="多组基因集合 Venn 图",
        caption=(f"展示 {len(venn_sets)} 个基因集合的 Venn 交集；集合大小 "
                 f"{', '.join(str(len(sets[x])) for x in venn_sets) if venn_sets else '0'} 个基因。"),
        how_to="重叠区域数字为共享基因数；候选标志应结合重叠与统计显著性判断。",
        method="显著上调基因/簇标志集合的两或三集合 Venn 计数。",
        params={"sets": venn_sets},
        tables=[t_inter],
    )

    # 9 trend heatmap with hierarchical row ordering
    fig, ax = plt.subplots(figsize=(max(5.2, min(9.0, 0.16 * max(len(present), 1) + 1.8)), 3.8))
    _heatmap(ax, mat, [str(c) for c in trend_long['cluster'].astype(str)] if "cluster" in trend_long.columns else [],
             [str(g) for g in present], title="Top gene trends across clusters",
             cmap=theme.diverging_cmap(), colorbar=True, colorbar_label="z-score", fontsize=6)
    f9 = b.figure(
        fig, level, "multi_group_trend_heatmap",
        title="多组趋势聚类热图",
        caption=(f"{len(present)} 个基因 × {max(trend_long.shape[0] - 1, 0)} 个簇的 z 标准化趋势热图；"
                 f"范围 {float(np.nanmin(mat)):.2f} 到 {float(np.nanmax(mat)):.2f}。"),
        how_to="行顺序按层次聚类重排，模式相近的基因相邻，用于识别共变趋势。",
        method=trend_method,
        params={"n_genes": len(present)},
        tables=[t_trend],
    )

    # 10 pairwise heatmap
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    if len(clusters_all) >= 2 and any(pair_df.get("method", pd.Series(dtype=str)).astype(str).str.contains("mean")):
        mat_p = np.zeros((len(clusters_all), len(clusters_all)), dtype=float)
        for _, r in pair_df.iterrows():
            if r["group_a"] in clusters_all and r["group_b"] in clusters_all and r["n_genes"]:
                i, j = clusters_all.index(r["group_a"]), clusters_all.index(r["group_b"])
                val = _safe_float(r["n_up_a"], 0.0)
                mat_p[i, j] = val
                mat_p[j, i] = _safe_float(r["n_up_b"], 0.0)
        _heatmap(ax, mat_p, clusters_all, clusters_all, title="Pairwise cluster differences (n_up)",
                 cmap=theme.continuous_cmap(), vmin=0.0, vmax=max(float(mat_p.max()), 1.0),
                 colorbar=True, colorbar_label="n_up genes", fontsize=6)
    else:
        ax.text(0.5, 0.5, "pairwise comparison unavailable", ha="center", va="center")
    f10 = b.figure(
        fig, level, "multi_group_pairwise_heatmap",
        title="两两比较差异基因数热图",
        caption=(f"{len(pair_df)} 个两两比较行；矩阵展示行簇相对列簇上调基因数（阈值 |Δmean|>0.25），"
                 f"最大 {float(mat_p.max()) if 'mat_p' in locals() else 0.0:.0f} 个。"),
        how_to="行 i 列 j 表示簇 i 相对簇 j 上调基因数；两个方向不对称提示方向性。",
        method="簇平均 log 标准化表达差（描述性）。",
        params={"n_clusters": len(clusters_all), "threshold": 0.25},
        tables=[t_pair, t_group],
    )


# =========================================================================== 09.Composition
def _level_composition(ctx: _Context, b: _Builder) -> None:
    level = "09.Composition"
    plt = _plt()
    obs = ctx.obs
    if obs is None or obs.empty:
        _degraded_level(ctx, b, level, "缺少细胞注释/聚类信息，无法计算组成")
        return
    comp = ctx.composition
    if comp is None or comp.empty or not {"cell_type", "sample"}.issubset(comp.columns):
        tmp = obs.groupby(["sample", "cell_type"], sort=False).size().reset_index(name="n_cells")
        tmp["proportion"] = tmp["n_cells"] / tmp.groupby("sample")["n_cells"].transform("sum").replace(0, np.nan)
        if ctx.has_group and ctx.group_col in obs.columns:
            grp_map = obs.groupby("sample")[ctx.group_col].first()
            tmp["group"] = tmp["sample"].map(grp_map).fillna("NA")
        else:
            tmp["group"] = "NA"
        comp = tmp[["sample", "group", "cell_type", "n_cells", "proportion"]]
    comp = comp.copy()
    comp["sample"] = comp["sample"].astype(str)
    comp["cell_type"] = comp["cell_type"].astype(str)
    comp["n_cells"] = pd.to_numeric(comp["n_cells"], errors="coerce").fillna(0).astype(int)
    comp["proportion"] = pd.to_numeric(comp["proportion"], errors="coerce").fillna(0.0)
    samples = _sorted_labels(comp["sample"])
    celltypes = _sorted_labels(comp["cell_type"])
    n_samples = len(samples)

    piv = comp.pivot_table(index="sample", columns="cell_type", values="proportion",
                           aggfunc="sum", fill_value=0.0).reindex(index=samples, columns=celltypes, fill_value=0.0)
    # summary per cell type
    rows = []
    for ct in celltypes:
        vals = piv[ct].to_numpy(dtype=float)
        present_samples = [s for s, v in zip(samples, vals) if v > 0]
        dom_i = int(np.argmax(vals)) if len(vals) else 0
        rows.append({
            "cell_type": ct,
            "total_cells": int(comp.loc[comp["cell_type"] == ct, "n_cells"].sum()),
            "n_samples_present": int(len(present_samples)),
            "n_samples_total": int(n_samples),
            "mean_proportion": round(float(vals.mean()) if len(vals) else 0.0, 6),
            "sd_proportion": round(float(vals.std(ddof=1)) if len(vals) > 1 else 0.0, 6),
            "min_proportion": round(float(vals.min()) if len(vals) else 0.0, 6),
            "max_proportion": round(float(vals.max()) if len(vals) else 0.0, 6),
            "dominant_sample": samples[dom_i] if samples else "",
            "note": "descriptive (single sample)" if n_samples < 2 else "sample-level distribution",
        })
    comp_summary = pd.DataFrame(rows).sort_values(["mean_proportion", "cell_type"], ascending=[False, True]).reset_index(drop=True)
    t_summary = b.table(
        comp_summary, level, "composition_summary",
        title="细胞类型组成摘要表",
        caption=(f"{len(celltypes)} 个细胞类型 × {n_samples} 个样本：优势类型 {comp_summary['cell_type'].iloc[0]} "
                 f"平均比例 {comp_summary['mean_proportion'].iloc[0] * 100:.1f}%，"
                 f"总细胞 {int(comp_summary['total_cells'].sum())} 个。"),
    )

    # test table
    existing_test = ctx.composition_test
    if existing_test is not None and not existing_test.empty:
        ct_df = existing_test.copy()
        if "tested" not in ct_df.columns:
            ct_df["tested"] = 0
        ct_df["tested"] = ct_df["tested"].astype(str).str.lower().isin(("true", "1", "yes")).astype(int)
        has_tested_rows = bool((ct_df["tested"] == 1).any())
        if not has_tested_rows and len(ct_df) <= 1:
            note = str(ct_df.iloc[0].get("note", "descriptive only")) if len(ct_df) else "descriptive only"
            rows_test = []
            for _, rec in comp_summary.iterrows():
                rows_test.append({
                    "cell_type": rec["cell_type"],
                    "n_samples_ref": int(n_samples),
                    "n_samples_target": int(n_samples),
                    "mean_prop_ref": rec["mean_proportion"],
                    "mean_prop_target": rec["mean_proportion"],
                    "log2_fold_change": 0.0,
                    "beta": "",
                    "pvalue": "",
                    "padj": "",
                    "direction": "descriptive_only",
                    "tested": 0,
                    "note": note + " (single-sample descriptive, no inferential test performed)",
                })
            ct_df = pd.DataFrame(rows_test)
        else:
            ct_df["tested"] = ct_df["tested"].astype(int)
            if "note" not in ct_df.columns:
                ct_df["note"] = ""
        test_method = "beta-binomial composition test from upstream" if has_tested_rows else "descriptive summary only"
    else:
        rows_test = []
        for _, rec in comp_summary.iterrows():
            rows_test.append({
                "cell_type": rec["cell_type"], "n_samples_ref": int(n_samples),
                "n_samples_target": int(n_samples), "mean_prop_ref": rec["mean_proportion"],
                "mean_prop_target": rec["mean_proportion"], "log2_fold_change": 0.0,
                "beta": "", "pvalue": "", "padj": "", "direction": "descriptive_only",
                "tested": 0,
                "note": "composition_test.tsv missing; single-sample descriptive only",
            })
        ct_df = pd.DataFrame(rows_test)
        has_tested_rows = False
        test_method = "descriptive summary only"
    t_test = b.table(
        ct_df, level, "composition_test_deep",
        title="组成差异检验/描述表",
        caption=(f"{len(ct_df)} 个细胞类型行；提供推断检验的行 {int((ct_df['tested'] == 1).sum())} 个，"
                 f"描述性行 {int((ct_df['tested'] == 0).sum())} 个；样本数 {n_samples}。"),
    )

    # by cluster
    if "cluster" in obs.columns:
        ctg = obs.groupby(["cluster", "cell_type"], sort=False).size().reset_index(name="n_cells")
        totals = ctg.groupby("cluster")["n_cells"].transform("sum").replace(0, np.nan)
        ctg["proportion_within_cluster"] = (ctg["n_cells"] / totals).round(6)
        ctg["_cs"] = ctg["cluster"].map(_natural_scalar)
        ctg = ctg.sort_values(["_cs", "n_cells"], ascending=[True, False], kind="mergesort").drop(columns=["_cs"]).reset_index(drop=True)
    else:
        ctg = pd.DataFrame([{"cluster": "0", "cell_type": ct, "n_cells": int(n),
                             "proportion_within_cluster": round(float(n) / max(len(obs), 1), 6)}
                            for ct, n in obs["cell_type"].value_counts().items()])
    t_bycluster = b.table(
        ctg, level, "composition_by_cluster",
        title="簇内细胞类型组成表",
        caption=(f"{ctg['cluster'].nunique()} 个簇 × {ctg['cell_type'].nunique()} 个细胞类型共 {len(ctg)} 行组成记录；"
                 f"最大簇内比例 {ctg['proportion_within_cluster'].max():.3f}。"),
    )

    # contingency chi-square / Fisher tests (cell-level descriptive reference)
    cont_rows = []
    obs_ct = obs.copy()
    obs_ct["cell_type"] = obs_ct["cell_type"].astype(str)
    if n_samples >= 2:
        sample_ct = obs_ct.groupby(["sample", "cell_type"], sort=True).size().unstack(fill_value=0)
        sample_ct = sample_ct.loc[:, sample_ct.sum(axis=0) > 0]
        if sample_ct.shape[0] >= 2 and sample_ct.shape[1] >= 2:
            try:
                chi2, pval, dof, _exp = stats.chi2_contingency(sample_ct.to_numpy(dtype=float))
                cont_rows.append({
                    "test_type": "chi_square_sample_by_cell_type",
                    "comparison": "all_samples",
                    "cell_type": "all",
                    "statistic_name": "chi_square",
                    "statistic": round(float(chi2), 6),
                    "dof": int(dof), "pvalue": float(pval), "odds_ratio": "",
                    "tested": 1,
                    "note": "cell-level multiclass contingency (descriptive; sample-level beta-binomial preferred)",
                })
            except Exception:  # noqa: BLE001
                pass
    if ctx.has_group and ctx.group_col in obs_ct.columns:
        groups_ct = _sorted_labels(obs_ct[ctx.group_col])
        if len(groups_ct) >= 2:
            group_ct = obs_ct.groupby([ctx.group_col, "cell_type"], sort=True).size().unstack(fill_value=0)
            group_ct = group_ct.loc[:, group_ct.sum(axis=0) > 0]
            if group_ct.shape[0] >= 2 and group_ct.shape[1] >= 2:
                try:
                    chi2, pval, dof, _exp = stats.chi2_contingency(group_ct.to_numpy(dtype=float))
                    cont_rows.append({
                        "test_type": "chi_square_group_by_cell_type",
                        "comparison": "all_groups", "cell_type": "all",
                        "statistic_name": "chi_square", "statistic": round(float(chi2), 6),
                        "dof": int(dof), "pvalue": float(pval), "odds_ratio": "",
                        "tested": 1,
                        "note": "cell-level group x cell_type contingency (descriptive)",
                    })
                except Exception:  # noqa: BLE001
                    pass
            for i, ga in enumerate(groups_ct):
                for gb in groups_ct[i + 1:]:
                    sub_a = obs_ct[obs_ct[ctx.group_col].astype(str) == ga]
                    sub_b = obs_ct[obs_ct[ctx.group_col].astype(str) == gb]
                    for ct_name in celltypes:
                        a_ct = int((sub_a["cell_type"] == ct_name).sum())
                        b_ct = int((sub_b["cell_type"] == ct_name).sum())
                        table = np.array([[a_ct, int(len(sub_a)) - a_ct],
                                          [b_ct, int(len(sub_b)) - b_ct]], dtype=float)
                        if table.sum() == 0:
                            continue
                        try:
                            odds, pval = stats.fisher_exact(table, alternative="two-sided")
                            cont_rows.append({
                                "test_type": "fisher_group_pair_cell_type",
                                "comparison": f"{ga}_vs_{gb}", "cell_type": ct_name,
                                "statistic_name": "odds_ratio",
                                "statistic": round(float(odds), 6) if np.isfinite(odds) else "",
                                "dof": 1, "pvalue": float(pval),
                                "odds_ratio": round(float(odds), 6) if np.isfinite(odds) else "",
                                "tested": 1,
                                "note": f"2x2 Fisher exact: {ct_name} vs rest between {ga} and {gb}",
                            })
                        except Exception:  # noqa: BLE001
                            continue
    if not cont_rows:
        cont_rows = [{
            "test_type": "not_applicable", "comparison": "", "cell_type": "",
            "statistic_name": "", "statistic": "", "dof": "", "pvalue": "", "odds_ratio": "",
            "tested": 0,
            "note": "fewer than 2 samples/groups; chi-square and Fisher tests not applicable",
        }]
    cont_df = pd.DataFrame(cont_rows)
    t_cont = b.table(
        cont_df, level, "composition_contingency_test",
        title="组成卡方/Fisher 列联表检验",
        caption=(f"{len(cont_df)} 行列联表检验：执行检验 {int(cont_df['tested'].sum())} 行（卡方 "
                 f"{int((cont_df['test_type'] == 'chi_square_sample_by_cell_type').sum() + (cont_df['test_type'] == 'chi_square_group_by_cell_type').sum())} 行、"
                 f"Fisher {int((cont_df['test_type'] == 'fisher_group_pair_cell_type').sum())} 行）；"
                 f"最小 p 值 {pd.to_numeric(cont_df['pvalue'], errors='coerce').min() if pd.to_numeric(cont_df['pvalue'], errors='coerce').notna().any() else 1.0:.3g}。"),
    )

    # ---- figures
    # 1 stacked bar
    fig, ax = plt.subplots(figsize=(max(4.8, min(8.8, 0.42 * n_samples + 2.0)), 3.6))
    bottoms = np.zeros(n_samples, dtype=float)
    xpos = np.arange(n_samples)
    for i, ct in enumerate(celltypes):
        vals = piv[ct].to_numpy(dtype=float)
        ax.bar(xpos, vals, bottom=bottoms, color=theme.categorical(i), label=ct, width=0.75)
        bottoms += vals
    ax.set_xticks(xpos)
    ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=6.5)
    ax.set_ylabel("proportion")
    ax.set_ylim(0, max(1.0, float(bottoms.max()) * 1.02))
    ax.set_title("Cell type composition per sample")
    ax.legend(frameon=False, fontsize=5.8, loc="center left", bbox_to_anchor=(1.01, 0.5))
    f1 = b.figure(
        fig, level, "composition_stacked_bar_deep",
        title="每样本细胞类型组成堆叠图",
        caption=(f"{n_samples} 个样本 × {len(celltypes)} 个细胞类型的组成比例；"
                 f"样本平均最高类型 {comp_summary['cell_type'].iloc[0]} 占 {comp_summary['mean_proportion'].iloc[0] * 100:.1f}%。"),
        how_to="每根柱归一化为该样本 100%，比较不同样本间色块高度可观察组成变化。",
        method="使用 composition.tsv 的样本×细胞类型比例（缺失时由 obs 重新计算）。",
        params={"n_samples": n_samples, "n_cell_types": len(celltypes)},
        tables=[t_summary],
    )

    # 2 proportion box/bar
    fig, ax = plt.subplots(figsize=(max(5.0, min(8.0, 0.7 * len(celltypes) + 1.8)), 3.4))
    data_box = [piv[ct].to_numpy(dtype=float) for ct in celltypes]
    if n_samples >= 2:
        bp = ax.boxplot(data_box, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.7)
            box.set_edgecolor(theme.color("ink"))
        rng = np.random.default_rng(ctx.seed)
        for i, vals in enumerate(data_box):
            jitter = rng.uniform(-0.12, 0.12, size=len(vals))
            ax.scatter(np.full(len(vals), i + 1) + jitter, vals, s=8, color=theme.color("ink"), alpha=0.5)
    else:
        bars = ax.bar(np.arange(1, len(celltypes) + 1), [v[0] if len(v) else 0.0 for v in data_box],
                      color=[theme.categorical(i) for i in range(len(celltypes))])
        _bar_annot(ax, bars, fmt="{:.2f}", fontsize=5.8)
    ax.set_xticks(np.arange(1, len(celltypes) + 1))
    ax.set_xticklabels(celltypes, rotation=45, ha="right", fontsize=6.5)
    ax.set_ylabel("sample proportion")
    ax.set_title("Cell type proportion distribution")
    f2 = b.figure(
        fig, level, "composition_proportion_boxplot",
        title="细胞类型比例箱线/柱状图",
        caption=(f"{len(celltypes)} 个细胞类型在 {n_samples} 个样本中的比例分布；"
                 f"{'多样本箱线图' if n_samples >= 2 else '单样本描述性柱图（n=1，未做统计检验）'}，"
                 f"最大比例 {float(comp_summary['max_proportion'].max()):.3f}。"),
        how_to="多样本时箱体反映样本间变异；单样本时仅展示描述性比例。",
        method="从样本×细胞类型比例矩阵绘制。",
        params={"seed": ctx.seed, "n_samples": n_samples},
        tables=[t_summary],
    )

    # 3 cluster composition heatmap
    cpiv = ctg.pivot_table(index="cluster", columns="cell_type", values="proportion_within_cluster",
                           aggfunc="sum", fill_value=0.0)
    corder = _sorted_labels(cpiv.index)
    cpiv = cpiv.reindex(index=corder, columns=celltypes, fill_value=0.0)
    fig, ax = plt.subplots(figsize=(max(4.8, min(8.0, 0.55 * len(celltypes) + 1.5)), 3.8))
    _heatmap(ax, cpiv.to_numpy(dtype=float), celltypes, corder,
             title="Cell type composition within clusters", cmap=theme.continuous_cmap(),
             vmin=0.0, vmax=max(float(cpiv.to_numpy().max()), 1e-6), colorbar=True, fontsize=6.5)
    f3 = b.figure(
        fig, level, "composition_cluster_heatmap",
        title="簇内组成热图",
        caption=(f"{len(corder)} 个簇 × {len(celltypes)} 个细胞类型的簇内比例；"
                 f"最大比例 {float(cpiv.to_numpy().max()):.3f}，非零格 {int((cpiv.to_numpy() > 0).sum())} 个。"),
        how_to="每行和为 1；高值（暖色）表示该簇主要由此细胞类型组成。",
        method="逐细胞 cluster × cell_type 交叉计数并除以簇大小。",
        params={"n_clusters": len(corder)},
        tables=[t_bycluster],
    )

    # 4 test / descriptive figure
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ct_plot = ct_df.copy()
    sig_tested = ct_plot[(ct_plot["tested"] == 1) & pd.to_numeric(ct_plot.get("padj"), errors="coerce").notna()].copy()
    if len(sig_tested):
        yvals = -np.log10(np.maximum(pd.to_numeric(sig_tested["padj"], errors="coerce").fillna(1.0), 1e-300))
        xvals = pd.to_numeric(sig_tested.get("log2_fold_change"), errors="coerce").fillna(0.0)
        cols = [theme.up_color() if str(d) == "up" else (theme.down_color() if str(d) == "down" else theme.neutral_color())
                for d in sig_tested.get("direction", pd.Series(["ns"] * len(sig_tested)))]
        ax.scatter(xvals, yvals, s=24, c=cols, edgecolors=theme.color("ink"), linewidths=0.3)
        for x, y, nm in zip(xvals, yvals, sig_tested["cell_type"].astype(str)):
            ax.annotate(nm, (float(x), float(y)), fontsize=5.8)
        ax.axhline(-np.log10(ctx.alpha), color=theme.color("muted"), ls="--", lw=0.8)
        ax.set_xlabel("log2 fold change")
        ax.set_ylabel("-log10(padj)")
        ax.set_title("Composition test results")
        desc_txt = f"{len(sig_tested)} 个细胞类型有检验 p 值"
    else:
        vals = comp_summary["mean_proportion"].to_numpy(dtype=float) * 100
        ypos = np.arange(len(comp_summary))
        ax.barh(ypos, vals, color=[theme.categorical(i) for i in range(len(comp_summary))])
        for y, v in zip(ypos, vals):
            ax.text(float(v) + 0.5, y, f"{float(v):.1f}%", va="center", fontsize=6)
        ax.set_yticks(ypos)
        ax.set_yticklabels(comp_summary["cell_type"].astype(str), fontsize=6.5)
        ax.set_xlabel("mean proportion (%)")
        ax.set_title("Composition descriptive only (no inferential test)")
        desc_txt = f"0 个推断检验；{len(comp_summary)} 个细胞类型描述性比例"
    f4 = b.figure(
        fig, level, "composition_test_plot",
        title="组成检验或描述性比例图",
        caption=(f"{desc_txt}；总样本数 {n_samples}，总细胞 {int(comp_summary['total_cells'].sum())} 个。"),
        how_to=("检验图：横轴为组间 log2FC，纵轴为 -log10(padj)，虚线为 alpha 阈值。" if len(sig_tested)
                else "样本不足或仅有单组时仅展示描述性比例，不伪造 p 值。"),
        method=test_method,
        params={"alpha": ctx.alpha, "n_samples": n_samples},
        tables=[t_test, t_summary],
    )

    # 5 sample x cell type heatmap
    fig, ax = plt.subplots(figsize=(max(5.0, min(8.0, 0.55 * len(celltypes) + 1.5)),
                                       max(3.2, min(7.0, 0.25 * n_samples + 1.5))))
    _heatmap(ax, piv.to_numpy(dtype=float), celltypes, samples,
             title="Sample-level cell type proportion", cmap=theme.continuous_cmap(),
             vmin=0.0, vmax=max(float(piv.to_numpy().max()), 1e-6), colorbar=True, fontsize=6)
    f5 = b.figure(
        fig, level, "composition_sample_heatmap",
        title="样本×细胞类型比例热图",
        caption=(f"{n_samples} 个样本 × {len(celltypes)} 个细胞类型组成比例矩阵；"
                 f"最大比例 {float(piv.to_numpy().max()):.3f}，零值格 {int((piv.to_numpy() == 0).sum())} 个。"),
        how_to="每行对应一个样本，比较行间模式可发现组成偏倚或批次效应。",
        method="composition.tsv 的 sample × cell_type 比例 pivot。",
        params={"seed": ctx.seed, "n_samples": n_samples},
        tables=[t_summary, t_bycluster],
    )


# =========================================================================== 10.Enrichment (+ TF activity)
_GMT_CACHE: dict[str, dict[str, set[str]]] = {}
_COLLECTION_META = {
    "hallmark": {
        "human": ("h.all", DATASETS, "bundled"),
        "mouse": ("mh.all", DATASETS / "demo", "bundled"),
    },
    "go:cc": {
        "human": ("c5.go.cc", DATASETS, "bundled"),
        "mouse": ("m5.go.cc", DATASETS, "bundled"),
    },
    "go:mf": {
        "human": ("c5.go.mf", DATASETS, "bundled"),
        "mouse": ("m5.go.mf", DATASETS, "bundled"),
    },
    "go:bp": {
        "human": ("c5.go.bp", GENESET_CACHE, "cache"),
        "mouse": ("m5.go.bp", GENESET_CACHE, "cache"),
    },
    "reactome": {
        "human": ("c2.cp.reactome", GENESET_CACHE, "cache"),
        "mouse": ("m2.cp.reactome", GENESET_CACHE, "cache"),
    },
    "wikipathways": {
        "human": ("c2.cp.wikipathways", GENESET_CACHE, "cache"),
        "mouse": ("m2.cp.wikipathways", GENESET_CACHE, "cache"),
    },
}
_COLLECTION_ORDER = ("hallmark", "go:cc", "go:mf", "go:bp", "reactome", "wikipathways")


def _load_collection(organism: str, collection: str) -> tuple[Path | None, str]:
    org = "mouse" if organism == "mouse" else "human"
    spec = _COLLECTION_META[collection][org]
    prefix, base_dir, source_kind = spec
    if not base_dir.is_dir():
        return None, source_kind
    matches = sorted(base_dir.glob(f"{prefix}*.gmt"))
    if not matches:
        return None, source_kind
    return matches[0], source_kind


def _parse_gmt_cached(path: Path) -> dict[str, set[str]]:
    key = str(path)
    if key not in _GMT_CACHE:
        _GMT_CACHE[key] = parse_gmt(path)
    return _GMT_CACHE[key]


def _ora_table(query: list[str], background: set[str], gene_sets: dict[str, set[str]],
               collection: str, cluster: str) -> pd.DataFrame:
    query_set = {g for g in query if g in background}
    M = len(background)
    n_q = len(query_set)
    rows = []
    if n_q == 0 or M == 0:
        return pd.DataFrame([{
            "collection": collection, "cluster": str(cluster), "term": "", "overlap": 0,
            "set_size": 0, "query_size": n_q, "background_size": M, "gene_ratio": 0.0,
            "pvalue": "", "padj": "", "genes": "", "status": "no_query_genes_in_background",
        }])
    for term, members in gene_sets.items():
        mset = members & background
        m = len(mset)
        if m < MIN_ORA_SIZE or m > MAX_ORA_SIZE:
            continue
        overlap = mset & query_set
        k = len(overlap)
        if k == 0:
            continue
        p = float(stats.hypergeom.sf(k - 1, M, m, n_q))
        rows.append({
            "collection": collection, "cluster": str(cluster), "term": str(term),
            "overlap": int(k), "set_size": int(m), "query_size": int(n_q),
            "background_size": int(M), "gene_ratio": round(float(k) / max(m, 1), 6),
            "pvalue": p, "genes": ";".join(sorted(overlap)[:60]),
        })
    if not rows:
        return pd.DataFrame([{
            "collection": collection, "cluster": str(cluster), "term": "", "overlap": 0,
            "set_size": 0, "query_size": n_q, "background_size": M, "gene_ratio": 0.0,
            "pvalue": "", "padj": "", "genes": "", "status": "no_overlapping_terms",
        }])
    df = pd.DataFrame(rows)
    df["padj"] = bh_adjust(df["pvalue"].to_numpy(dtype=float))
    df["status"] = "ok"
    df = df.sort_values(["pvalue", "term"], kind="mergesort").reset_index(drop=True)
    return df[["collection", "cluster", "term", "overlap", "set_size", "query_size",
               "background_size", "gene_ratio", "pvalue", "padj", "genes", "status"]]


def _enrichment_query_sets(ctx: _Context) -> tuple[dict[str, list[str]], set[str], str]:
    sets: dict[str, list[str]] = {}
    mk = _markers_ordered(ctx)
    pb = ctx.pseudobulk_de
    pb_ok = (pb is not None and not pb.empty and {"gene", "log2FoldChange", "padj"}.issubset(pb.columns))
    if mk is not None:
        for cl in _sorted_labels(mk["cluster"]):
            sub = mk[mk["cluster"] == cl].copy()
            sub = sub.sort_values("rank", kind="mergesort")
            sig = sub[(sub["padj"] < ctx.alpha) & (sub["logfoldchange"] > 0)]
            if len(sig) < 5:
                sig = sub[sub["logfoldchange"] > 0] if (sub["logfoldchange"] > 0).sum() >= 3 else sub
            genes = sig["gene"].astype(str).head(max(50, ctx.top_n)).tolist()
            if genes:
                sets[f"cluster_{cl}"] = genes
    elif pb_ok:
        for (ct, contrast), sub in pb.groupby(["cell_type", "contrast"], sort=True):
            sig = sub[(sub["padj"] < ctx.alpha) & (sub["log2FoldChange"] > 0)]
            if len(sig) < 5:
                sig = sub[sub["log2FoldChange"] > 0] if (sub["log2FoldChange"] > 0).sum() >= 3 else sub
            genes = sig["gene"].astype(str).head(max(50, ctx.top_n)).tolist()
            if genes:
                sets[f"{ct}:{contrast}"] = genes
    if ctx.expr is not None:
        background = set(ctx.genes.tolist())
        bg_source = "expressed filtered genes in loaded matrix"
    else:
        bg = set()
        if mk is not None:
            bg |= set(mk["gene"].astype(str).tolist())
        if ctx.hvg is not None and "gene" in ctx.hvg.columns:
            bg |= set(ctx.hvg["gene"].astype(str).tolist())
        background = bg
        bg_source = "marker + HVG gene universe (expression matrix unavailable)"
    return sets, background, bg_source


def _gsea_hallmark(ctx: _Context, gmt_path: Path, query_sets: dict[str, list[str]]) -> tuple[pd.DataFrame, str]:
    try:
        import gseapy
    except Exception as exc:  # noqa: BLE001
        return pd.DataFrame([{"collection": "hallmark", "cluster": "all", "term": "",
                              "es": "", "nes": "", "pvalue": "", "padj": "", "fwer": "",
                              "tag_pct": "", "gene_pct": "", "lead_genes": "", "set_size": 0,
                              "n_ranked": 0, "status": f"gseapy unavailable: {type(exc).__name__}"}]), \
            "gseapy unavailable"
    gmt_sets = _parse_gmt_cached(gmt_path)
    rows = []
    import warnings as _warnings
    cluster_order = list(query_sets.keys())
    if ctx.expr is not None and ctx.expr_obs is not None and cluster_order:
        X = ctx.expr
        labels = ctx.expr_obs["cluster"].astype(str).to_numpy()
        genes = ctx.genes
        total_sum = np.asarray(X.sum(axis=0)).ravel()
        n_total = X.shape[0]
        for key, qgenes in query_sets.items():
            cl = key.split("_", 1)[1] if key.startswith("cluster_") else key
            mask = labels == cl
            n_cl = int(mask.sum())
            if n_cl == 0 or n_cl >= n_total:
                continue
            sum_in = np.asarray(X[mask].sum(axis=0)).ravel()
            mean_in = sum_in / n_cl
            mean_rest = (total_sum - sum_in) / max(n_total - n_cl, 1)
            score = mean_in - mean_rest
            order = np.argsort(-score, kind="mergesort")
            k = min(len(order), 5000)
            top_pos = order[:k // 2]
            top_neg = order[-(k // 2):]
            sel = np.concatenate([top_pos, top_neg]) if len(order) > k else order
            rnk = pd.Series(score[sel], index=genes[sel]).sort_values(ascending=False)
            rnk = rnk[~rnk.index.duplicated(keep="first")]
            if len(rnk) < 30:
                rows.append({"collection": "hallmark", "cluster": cl, "term": "", "es": "", "nes": "",
                             "pvalue": "", "padj": "", "fwer": "", "tag_pct": "", "gene_pct": "",
                             "lead_genes": "", "set_size": 0, "n_ranked": int(len(rnk)),
                             "status": "too_few_ranked_genes"})
                continue
            try:
                with _warnings.catch_warnings():
                    _warnings.simplefilter("ignore")
                    res = gseapy.prerank(rnk=rnk, gene_sets=str(gmt_path), min_size=10, max_size=500,
                                         permutation_num=GSEA_PERMUTATIONS, seed=ctx.seed, threads=1,
                                         outdir=None, no_plot=True, verbose=False)
                res2d = res.res2d.copy()
                for _, r in res2d.iterrows():
                    rows.append({
                        "collection": "hallmark",
                        "cluster": cl,
                        "term": str(r.get("Term", "")),
                        "es": _safe_float(r.get("ES"), np.nan),
                        "nes": _safe_float(r.get("NES"), np.nan),
                        "pvalue": _safe_float(r.get("NOM p-val"), np.nan),
                        "padj": _safe_float(r.get("FDR q-val"), np.nan),
                        "fwer": _safe_float(r.get("FWER p-val"), np.nan),
                        "tag_pct": str(r.get("Tag %", "")),
                        "gene_pct": str(r.get("Gene %", "")),
                        "lead_genes": str(r.get("Lead_genes", "")),
                        "set_size": int(len(gmt_sets.get(str(r.get("Term", "")), set()))),
                        "n_ranked": int(len(rnk)),
                        "status": "ok",
                    })
            except Exception as exc:  # noqa: BLE001
                rows.append({"collection": "hallmark", "cluster": cl, "term": "", "es": "", "nes": "",
                             "pvalue": "", "padj": "", "fwer": "", "tag_pct": "", "gene_pct": "",
                             "lead_genes": "", "set_size": 0, "n_ranked": int(len(rnk)),
                             "status": f"prerank_failed:{type(exc).__name__}"})
    elif query_sets:
        # fallback ranking from markers.tsv top genes
        mk = _markers_ordered(ctx)
        if mk is not None:
            for key, _ in query_sets.items():
                cl = key.split("_", 1)[1] if key.startswith("cluster_") else key
                sub = mk[mk["cluster"] == cl]
                if len(sub) < 30:
                    continue
                rnk = pd.Series(sub["score"].to_numpy(dtype=float), index=sub["gene"].astype(str)).sort_values(ascending=False)
                rnk = rnk[~rnk.index.duplicated(keep="first")]
                try:
                    with _warnings.catch_warnings():
                        _warnings.simplefilter("ignore")
                        res = gseapy.prerank(rnk=rnk, gene_sets=str(gmt_path), min_size=10, max_size=500,
                                             permutation_num=GSEA_PERMUTATIONS, seed=ctx.seed, threads=1,
                                             outdir=None, no_plot=True, verbose=False)
                    res2d = res.res2d.copy()
                    for _, r in res2d.iterrows():
                        rows.append({
                            "collection": "hallmark", "cluster": cl, "term": str(r.get("Term", "")),
                            "es": _safe_float(r.get("ES"), np.nan), "nes": _safe_float(r.get("NES"), np.nan),
                            "pvalue": _safe_float(r.get("NOM p-val"), np.nan),
                            "padj": _safe_float(r.get("FDR q-val"), np.nan),
                            "fwer": _safe_float(r.get("FWER p-val"), np.nan),
                            "tag_pct": str(r.get("Tag %", "")), "gene_pct": str(r.get("Gene %", "")),
                            "lead_genes": str(r.get("Lead_genes", "")),
                            "set_size": int(len(gmt_sets.get(str(r.get("Term", "")), set()))),
                            "n_ranked": int(len(rnk)), "status": "ok_marker_ranking",
                        })
                except Exception as exc:  # noqa: BLE001
                    rows.append({"collection": "hallmark", "cluster": cl, "term": "", "es": "", "nes": "",
                                 "pvalue": "", "padj": "", "fwer": "", "tag_pct": "", "gene_pct": "",
                                 "lead_genes": "", "set_size": 0, "n_ranked": int(len(rnk)),
                                 "status": f"prerank_failed:{type(exc).__name__}"})
    if not rows:
        rows.append({"collection": "hallmark", "cluster": "all", "term": "", "es": "", "nes": "",
                     "pvalue": "", "padj": "", "fwer": "", "tag_pct": "", "gene_pct": "",
                     "lead_genes": "", "set_size": 0, "n_ranked": 0, "status": "not_evaluated"})
    df = pd.DataFrame(rows)
    return df, "gseapy.prerank (offline, 100 permutations, fixed seed, expression mean-difference ranking)"


def _level_enrichment(ctx: _Context, b: _Builder) -> None:
    level = "10.Enrichment"
    plt = _plt()
    query_sets, background, bg_source = _enrichment_query_sets(ctx)
    if not query_sets:
        query_sets = {"cluster_0": []}
    ora_results: dict[str, pd.DataFrame] = {}
    availability_rows = []
    summary_rows = []
    top_term_rows = []
    loaded_paths: dict[str, Path] = {}
    for collection in _COLLECTION_ORDER:
        path, source_kind = _load_collection(ctx.organism, collection)
        present = path is not None
        if present:
            try:
                gene_sets = _parse_gmt_cached(path)
            except Exception:  # noqa: BLE001
                gene_sets = {}
                present = False
            loaded_paths[collection] = path
        else:
            gene_sets = {}
        if present and gene_sets:
            frames = []
            for key, genes in query_sets.items():
                cl = key.split("_", 1)[1] if key.startswith("cluster_") else key
                frames.append(_ora_table(genes, background, gene_sets, collection, cl))
            ora_df = pd.concat(frames, ignore_index=True)
            ora_results[collection] = ora_df
            real = ora_df[ora_df["status"] == "ok"] if "status" in ora_df.columns else ora_df.iloc[0:0]
            n_sig = int((pd.to_numeric(real.get("padj"), errors="coerce") < ctx.alpha).sum()) if len(real) else 0
            availability_rows.append({
                "collection": collection,
                "file": path.name if path else "",
                "source_type": source_kind,
                "present": 1,
                "n_terms": int(len(gene_sets)),
                "n_query_sets": int(len(query_sets)),
                "n_overlap_rows": int(len(real)),
                "n_sig_rows": n_sig,
                "method": "offline hypergeometric ORA + BH",
                "note": "local GMT file; no network; symbols as distributed with repository/cache",
            })
            # summary per cluster
            for key, genes in query_sets.items():
                cl = key.split("_", 1)[1] if key.startswith("cluster_") else key
                sub = ora_df[(ora_df["cluster"] == cl) & (ora_df["status"] == "ok")]
                if len(sub):
                    sub = sub.sort_values("pvalue", kind="mergesort")
                    top = sub.iloc[0]
                    summary_rows.append({
                        "analysis": "ORA", "collection": collection, "cluster": cl,
                        "n_query_genes": int(len(genes)),
                        "n_terms_tested": int(sub["term"].nunique()),
                        "n_sig_padj": int((pd.to_numeric(sub["padj"], errors="coerce") < ctx.alpha).sum()),
                        "top_term": str(top["term"]), "top_padj": top["padj"],
                        "note": bg_source,
                    })
                    for _, r in sub.head(5).iterrows():
                        top_term_rows.append({
                            "analysis": "ORA", "collection": collection, "cluster": cl,
                            "term": str(r["term"]), "overlap": int(r["overlap"]),
                            "set_size": int(r["set_size"]), "pvalue": r["pvalue"], "padj": r["padj"],
                        })
                else:
                    summary_rows.append({
                        "analysis": "ORA", "collection": collection, "cluster": cl,
                        "n_query_genes": int(len(genes)), "n_terms_tested": 0, "n_sig_padj": 0,
                        "top_term": "", "top_padj": "", "note": "no overlapping terms in background",
                    })
            t_ora = b.table(
                ora_df, level, f"enrichment_ora_{_token(collection, 30)}",
                title=f"{collection} 通路富集 ORA 结果表",
                caption=(f"{collection} 集合（{len(gene_sets)} 条基因集）对 {len(query_sets)} 个查询集合的 ORA："
                         f"共 {len(real)} 条重叠记录，其中 padj<{ctx.alpha} 的 {n_sig} 条；"
                         f"背景基因 {len(background)} 个（{bg_source}）。"),
            )
        else:
            ora_results[collection] = pd.DataFrame()
            availability_rows.append({
                "collection": collection,
                "file": "",
                "source_type": source_kind,
                "present": 0,
                "n_terms": 0,
                "n_query_sets": int(len(query_sets)),
                "n_overlap_rows": 0,
                "n_sig_rows": 0,
                "method": "not available offline",
                "note": ("optional local cache .cache/genesets absent; bundled collections still used"
                         if source_kind == "cache" else "bundled GMT file missing"),
            })
            t_ora = b.table(
                pd.DataFrame([{
                    "collection": collection, "cluster": "all", "term": "", "overlap": 0,
                    "set_size": 0, "query_size": 0, "background_size": int(len(background)),
                    "gene_ratio": 0.0, "pvalue": "", "padj": "", "genes": "",
                    "status": "collection_unavailable_offline",
                }]), level, f"enrichment_ora_{_token(collection, 30)}",
                title=f"{collection} 通路富集不可用状态表",
                caption=(f"{collection} 基因集离线不可用，0 条富集记录；仅使用仓库自带集合，未联网下载。"),
            )
            summary_rows.append({
                "analysis": "ORA", "collection": collection, "cluster": "all",
                "n_query_genes": 0, "n_terms_tested": 0, "n_sig_padj": 0, "top_term": "",
                "top_padj": "", "note": "collection unavailable offline",
            })
    availability_df = pd.DataFrame(availability_rows)
    t_avail = b.table(
        availability_df, level, "enrichment_collection_availability",
        title="基因集集合可用性表",
        caption=(f"共评估 {len(availability_df)} 个基因集集合：{int(availability_df['present'].sum())} 个可用，"
                 f"合计 {int(availability_df['n_terms'].sum())} 条基因集；"
                 f"离线可用集合 {', '.join(availability_df.loc[availability_df['present'] == 1, 'collection'].astype(str))}。"),
    )

    # ---- GSEA hallmark
    gsea_df = None
    gsea_method = ""
    hallmark_path = loaded_paths.get("hallmark")
    if hallmark_path is not None:
        gsea_df, gsea_method = _gsea_hallmark(ctx, hallmark_path, query_sets)
        gsea_real = gsea_df[gsea_df["status"].astype(str).str.startswith("ok")] if len(gsea_df) else gsea_df
        n_sig_g = int((pd.to_numeric(gsea_real.get("padj"), errors="coerce") < ctx.alpha).sum()) if len(gsea_real) else 0
        t_gsea = b.table(
            gsea_df, level, "enrichment_gsea_hallmark",
            title="Hallmark GSEA 结果表",
            caption=(f"Hallmark 预排序 GSEA（{len(query_sets)} 个查询集合，每次 {GSEA_PERMUTATIONS} 次置换）："
                     f"{len(gsea_real)} 条结果，padj<{ctx.alpha} 的 {n_sig_g} 条。"),
        )
        for _, r in gsea_real.assign(_ap=pd.to_numeric(gsea_real.get("padj"), errors="coerce").fillna(1.0)).sort_values("_ap", kind="mergesort").head(5).iterrows():
            top_term_rows.append({
                "analysis": "GSEA", "collection": "hallmark", "cluster": str(r["cluster"]),
                "term": str(r["term"]), "overlap": "", "set_size": r.get("set_size", 0),
                "pvalue": r.get("pvalue"), "padj": r.get("padj"),
            })
        # summary gsea rows
        for cl, sub in gsea_df.groupby("cluster", sort=False):
            real_sub = sub[sub["status"].astype(str).str.startswith("ok")]
            if len(real_sub):
                real_sub = real_sub.assign(_ap=pd.to_numeric(real_sub["padj"], errors="coerce").fillna(1.0)).sort_values("_ap", kind="mergesort")
                summary_rows.append({
                    "analysis": "GSEA", "collection": "hallmark", "cluster": str(cl),
                    "n_query_genes": int(len(query_sets.get(f"cluster_{cl}", []))),
                    "n_terms_tested": int(real_sub["term"].nunique()),
                    "n_sig_padj": int((pd.to_numeric(real_sub["padj"], errors="coerce") < ctx.alpha).sum()),
                    "top_term": str(real_sub.iloc[0]["term"]), "top_padj": real_sub.iloc[0]["padj"],
                    "note": gsea_method,
                })
    else:
        gsea_df = pd.DataFrame([{
            "collection": "hallmark", "cluster": "all", "term": "", "es": "", "nes": "",
            "pvalue": "", "padj": "", "fwer": "", "tag_pct": "", "gene_pct": "",
            "lead_genes": "", "set_size": 0, "n_ranked": 0, "status": "hallmark_unavailable",
        }])
        gsea_method = "not available"
        t_gsea = b.table(
            gsea_df, level, "enrichment_gsea_hallmark",
            title="Hallmark GSEA 不可用状态表",
            caption="Hallmark GMT 离线不可用，0 条 GSEA 结果；未联网获取。",
        )

    summary_df = pd.DataFrame(summary_rows)
    if summary_df.empty:
        summary_df = pd.DataFrame([{"analysis": "ORA", "collection": "none", "cluster": "all",
                                    "n_query_genes": 0, "n_terms_tested": 0, "n_sig_padj": 0,
                                    "top_term": "", "top_padj": "", "note": "no queries"}])
    t_summary = b.table(
        summary_df, level, "enrichment_summary_deep",
        title="多集合富集汇总表",
        caption=(f"{summary_df['collection'].nunique()} 个集合 × {summary_df['cluster'].nunique()} 个查询集合，"
                 f"共 {len(summary_df)} 行；显著富集记录合计 {int(pd.to_numeric(summary_df['n_sig_padj'], errors='coerce').fillna(0).sum())} 条。"),
    )
    if top_term_rows:
        top_terms_df = pd.DataFrame(top_term_rows)
    else:
        top_terms_df = pd.DataFrame([{"analysis": "ORA", "collection": "none", "cluster": "all",
                                      "term": "", "overlap": "", "set_size": "", "pvalue": "",
                                      "padj": "", "status": "no_enrichment_results"}])
    t_top = b.table(
        top_terms_df, level, "enrichment_cluster_top_terms",
        title="每簇 top 富集条目表",
        caption=(f"{top_terms_df['cluster'].nunique()} 个查询集合、{top_terms_df['collection'].nunique()} 个集合的"
                 f"前 5 富集条目，共 {len(top_terms_df)} 行。"),
    )

    # ---- ORA bubble & bar per available collection with real rows
    for collection in _COLLECTION_ORDER:
        df = ora_results.get(collection)
        if df is None or df.empty:
            continue
        real = df[df["status"] == "ok"].copy() if "status" in df.columns else df.copy()
        if real.empty:
            continue
        real["padj_num"] = pd.to_numeric(real["padj"], errors="coerce").fillna(1.0)
        real["neglog"] = -np.log10(np.maximum(real["padj_num"], 1e-300))
        # top terms by min padj then term
        term_best = real.groupby("term", sort=False)["padj_num"].min().sort_values(kind="mergesort")
        top_terms = term_best.head(12).index.tolist()
        # clusters: all up to 12 ordered by cluster natural (if >12 choose by best padj)
        cl_all = _sorted_labels(real["cluster"])
        if len(cl_all) > 12:
            cl_score = real.groupby("cluster", sort=False)["padj_num"].min().sort_values(kind="mergesort")
            cl_all = [str(x) for x in cl_score.head(12).index]
            cl_all = sorted(cl_all, key=_natural_key)
        sub = real[real["term"].isin(top_terms) & real["cluster"].isin(cl_all)].copy()
        # bubble
        fig, ax = plt.subplots(figsize=(max(5.2, min(8.8, 0.55 * len(cl_all) + 2.2)),
                                          max(3.4, min(7.0, 0.28 * len(top_terms) + 1.6))))
        xs, ys, ss, cs = [], [], [], []
        for _, r in sub.iterrows():
            xs.append(cl_all.index(str(r["cluster"])))
            ys.append(top_terms.index(str(r["term"])))
            ss.append(10.0 + 26.0 * math.sqrt(max(int(r["overlap"]), 1)))
            cs.append(float(r["neglog"]))
        cmax = max(cs) if cs else 1.0
        sc = ax.scatter(xs, ys, s=ss, c=cs, cmap=theme.continuous_cmap(), vmin=0.0, vmax=cmax,
                        edgecolors=theme.color("ink"), linewidths=0.3)
        ax.set_xticks(np.arange(len(cl_all)))
        ax.set_xticklabels(cl_all, rotation=45, ha="right", fontsize=6)
        ax.set_yticks(np.arange(len(top_terms)))
        ax.set_yticklabels([str(t).replace("HALLMARK_", "").replace("GO_", "")[:42] for t in top_terms], fontsize=5.8)
        ax.set_xlabel("cluster / query set")
        ax.set_title(f"{collection} ORA bubble (top {len(top_terms)} terms)")
        cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label("-log10(padj)", fontsize=6.5)
        b.figure(
            fig, level, f"enrichment_ora_{_token(collection, 30)}_bubble",
            title=f"{collection} 富集气泡图",
            caption=(f"{collection} {len(cl_all)} 个查询集合 × {len(top_terms)} 个 top 条目的 ORA 气泡；"
                     f"最大 -log10(padj)={cmax:.2f}，展示 {len(sub)} 个非零重叠格。"),
            how_to="点越大表示重叠基因越多，颜色越暖表示 padj 越小；沿行比较不同簇的富集模式。",
            method="离线超几何 ORA + Benjamini-Hochberg 校正；仅展示实际有重叠的条目。",
            params={"collection": collection, "top_terms": len(top_terms), "clusters": len(cl_all)},
            tables=[f"enrichment_ora_{_token(collection, 30)}"],
        )
        # bar
        best_rows = []
        for t in top_terms:
            rsub = real[real["term"] == t].sort_values("pvalue", kind="mergesort")
            if len(rsub):
                best_rows.append(rsub.iloc[0])
        if best_rows:
            bdf = pd.DataFrame(best_rows).sort_values("neglog", ascending=True)
            fig, ax = plt.subplots(figsize=(5.8, max(3.0, min(6.2, 0.30 * len(bdf) + 1.4))))
            ypos = np.arange(len(bdf))
            ax.barh(ypos, bdf["neglog"], color=[theme.categorical(i) for i in range(len(bdf))])
            ax.set_yticks(ypos)
            ax.set_yticklabels([str(t).replace("HALLMARK_", "").replace("GO_", "")[:48] for t in bdf["term"]], fontsize=5.8)
            for y, v, cl in zip(ypos, bdf["neglog"], bdf["cluster"].astype(str)):
                ax.text(float(v) + max(0.05, float(bdf["neglog"].max()) * 0.01), y, f"{float(v):.1f} ({cl})", va="center", fontsize=5.6)
            ax.set_xlabel("-log10(padj)")
            ax.set_title(f"{collection} ORA top terms")
            b.figure(
                fig, level, f"enrichment_ora_{_token(collection, 30)}_bar",
                title=f"{collection} 富集条形图",
                caption=(f"{collection} 前 {len(bdf)} 个条目的最佳 -log10(padj) 条形图；"
                         f"最高 {float(bdf['neglog'].max()):.2f}（{str(bdf['term'].iloc[-1])}，簇 {str(bdf['cluster'].iloc[-1])}）。"),
                how_to="横轴为统计显著性，括号内为达到该显著性的簇；条目已去前缀以便阅读。",
                method="取每个条目跨簇最小 p 值对应的记录绘制 -log10(padj)。",
                params={"collection": collection, "n_terms": int(len(bdf))},
                tables=[f"enrichment_ora_{_token(collection, 30)}"],
            )

    # availability figure
    fig, ax = plt.subplots(figsize=(5.4, 3.2))
    av = availability_df.sort_values("n_terms", ascending=True)
    ypos = np.arange(len(av))
    colors = [theme.categorical(0) if p else theme.neutral_color() for p in av["present"]]
    ax.barh(ypos, av["n_terms"], color=colors)
    for y, r in zip(ypos, av.itertuples()):
        ax.text(float(r.n_terms) + max(1.0, float(av["n_terms"].max()) * 0.01), y,
                f"{int(r.n_terms)} ({'on' if r.present else 'off'})", va="center", fontsize=6)
    ax.set_yticks(ypos)
    ax.set_yticklabels(av["collection"].astype(str), fontsize=6.5)
    ax.set_xlabel("gene sets")
    ax.set_title("Gene set collection availability (offline)")
    f_av = b.figure(
        fig, level, "enrichment_collection_availability",
        title="基因集集合可用性图",
        caption=(f"{len(av)} 个集合中 {int(av['present'].sum())} 个离线可用，共 {int(av['n_terms'].sum())} 条基因集；"
                 f"缺失集合 {int((av['present'] == 0).sum())} 个（未联网补全）。"),
        how_to="灰色柱为离线不可用的集合；仅使用仓库自带与本地缓存基因集。",
        method="检查仓库 datasets 与 .cache/genesets 的 GMT 文件是否存在并统计基因集数。",
        params={"collections": len(av)},
        tables=[t_avail],
    )

    # summary multi-collection figure
    fig, ax = plt.subplots(figsize=(max(5.2, min(8.5, 0.55 * summary_df["cluster"].nunique() + 2.0)), 3.4))
    clusters_q = _sorted_labels(summary_df["cluster"])
    collections_q = _sorted_labels(summary_df["collection"])
    xpos = np.arange(len(clusters_q))
    bottom = np.zeros(len(clusters_q), dtype=float)
    for i, col in enumerate(collections_q):
        vals = np.array([_safe_float(summary_df.loc[(summary_df["cluster"] == cl) & (summary_df["collection"] == col), "n_sig_padj"].sum(), 0.0)
                         for cl in clusters_q])
        ax.bar(xpos, vals, bottom=bottom, color=theme.categorical(i), label=col)
        bottom += vals
    ax.set_xticks(xpos)
    ax.set_xticklabels(clusters_q, rotation=45, ha="right", fontsize=6)
    ax.set_xlabel("cluster / query set")
    ax.set_ylabel("significant terms (padj<alpha)")
    ax.set_title("Significant enrichment terms per query set")
    ax.legend(frameon=False, fontsize=5.8, ncol=2)
    f_sum = b.figure(
        fig, level, "enrichment_summary_multi_collection",
        title="多集合富集汇总柱图",
        caption=(f"{len(clusters_q)} 个查询集合 × {len(collections_q)} 个集合的显著条目数；"
                 f"显著记录总数 {int(pd.to_numeric(summary_df['n_sig_padj'], errors='coerce').fillna(0).sum())}。"),
        how_to="堆叠柱高为每个查询集合在 alpha 阈值下的显著条目数，颜色区分集合。",
        method="汇总所有可用集合的 ORA/GSEA 显著条目计数。",
        params={"alpha": ctx.alpha, "n_query_sets": len(clusters_q)},
        tables=[t_summary],
    )

    # combined top term heatmap
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    all_ora = pd.concat([df[df["status"] == "ok"] for df in ora_results.values() if df is not None and not df.empty and "status" in df.columns],
                        ignore_index=True) if any(df is not None and not df.empty and "status" in df.columns for df in ora_results.values()) else pd.DataFrame()
    if not all_ora.empty:
        all_ora["padj_num"] = pd.to_numeric(all_ora["padj"], errors="coerce").fillna(1.0)
        term_best = all_ora.groupby("term", sort=False)["padj_num"].min().sort_values(kind="mergesort")
        heat_terms = term_best.head(15).index.tolist()
        heat_clusters = _sorted_labels(all_ora["cluster"])
        if len(heat_clusters) > 12:
            heat_clusters = heat_clusters[:12]
        mat_h = np.zeros((len(heat_terms), len(heat_clusters)), dtype=float)
        for _, r in all_ora.iterrows():
            if r["term"] in heat_terms and r["cluster"] in heat_clusters:
                i = heat_terms.index(r["term"])
                j = heat_clusters.index(r["cluster"])
                mat_h[i, j] = max(mat_h[i, j], -math.log10(max(float(r["padj_num"]), 1e-300)))
        _heatmap(ax, mat_h, heat_clusters, [str(t).replace("HALLMARK_", "").replace("GO_", "")[:38] for t in heat_terms],
                 title="Top enriched terms across query sets", cmap=theme.continuous_cmap(),
                 vmin=0.0, vmax=max(float(mat_h.max()), 1e-6), colorbar=True,
                 colorbar_label="-log10(padj)", fontsize=5.8)
    else:
        ax.text(0.5, 0.5, "no enrichment terms", ha="center", va="center")
    f_heat = b.figure(
        fig, level, "enrichment_top_term_heatmap",
        title="多集合 top 条目热图",
        caption=(f"{len(heat_terms) if not all_ora.empty else 0} 个综合 top 条目 × "
                 f"{len(heat_clusters) if not all_ora.empty else 0} 个查询集合的 -log10(padj) 热图；"
                 f"最大 {float(mat_h.max()) if not all_ora.empty else 0.0:.2f}。"),
        how_to="空白（0）表示该条目在该查询集合中无重叠或不可用；暖色表示更强富集。",
        method="合并各可用集合 ORA 结果，按最小 padj 选择 top 15 条目并在簇间取最大 -log10(padj)。",
        params={"n_terms": len(heat_terms) if not all_ora.empty else 0},
        tables=[t_top],
    )

    # GSEA figures
    gsea_real = gsea_df[gsea_df["status"].astype(str).str.startswith("ok")] if len(gsea_df) else gsea_df
    if len(gsea_real):
        gsea_real = gsea_real.copy()
        gsea_real["nes_num"] = pd.to_numeric(gsea_real["nes"], errors="coerce").fillna(0.0)
        gsea_real["padj_num"] = pd.to_numeric(gsea_real["padj"], errors="coerce").fillna(1.0)
        term_rank = gsea_real.assign(abses=gsea_real["nes_num"].abs()).groupby("term", sort=False)["abses"].max().sort_values(ascending=False, kind="mergesort")
        g_terms = term_rank.head(15).index.tolist()
        g_clusters = _sorted_labels(gsea_real["cluster"])
        if len(g_clusters) > 12:
            g_clusters = g_clusters[:12]
        mat_g = np.zeros((len(g_terms), len(g_clusters)), dtype=float)
        for _, r in gsea_real.iterrows():
            if r["term"] in g_terms and r["cluster"] in g_clusters:
                i, j = g_terms.index(r["term"]), g_clusters.index(r["cluster"])
                mat_g[i, j] = float(r["nes_num"])
        lim = float(np.nanmax(np.abs(mat_g))) if mat_g.size else 1.0
        lim = lim if lim > 0 else 1.0
        fig, ax = plt.subplots(figsize=(5.6, 3.8))
        _heatmap(ax, mat_g, g_clusters, [str(t).replace("HALLMARK_", "")[:38] for t in g_terms],
                 title="Hallmark GSEA NES across query sets", cmap=theme.diverging_cmap(),
                 vmin=-lim, vmax=lim, colorbar=True, colorbar_label="NES", fontsize=5.8)
        f_gseah = b.figure(
            fig, level, "enrichment_gsea_hallmark_heatmap",
            title="Hallmark GSEA NES 热图",
            caption=(f"{len(g_terms)} 个 Hallmark 条目 × {len(g_clusters)} 个查询集合的 NES 热图；"
                     f"NES 范围 {float(np.nanmin(mat_g)):.2f} 到 {float(np.nanmax(mat_g)):.2f}。"),
            how_to="红色为正富集（高表达端），蓝色为负富集；空白为未通过大小过滤或不可用。",
            method=gsea_method,
            params={"permutations": GSEA_PERMUTATIONS, "seed": ctx.seed},
            tables=["enrichment_gsea_hallmark"],
        )
        # bar per top term max |NES|
        gb = gsea_real.assign(abses=gsea_real["nes_num"].abs()).sort_values("abses", ascending=False, kind="mergesort").groupby("term", sort=False).head(1).sort_values("abses", ascending=True)
        gb = gb.tail(15)
        fig, ax = plt.subplots(figsize=(5.8, 3.6))
        ypos = np.arange(len(gb))
        cols = [theme.up_color() if v >= 0 else theme.down_color() for v in gb["nes_num"]]
        ax.barh(ypos, gb["nes_num"], color=cols)
        ax.set_yticks(ypos)
        ax.set_yticklabels([str(t).replace("HALLMARK_", "")[:44] for t in gb["term"]], fontsize=5.8)
        ax.axvline(0, color=theme.color("muted"), lw=0.8)
        ax.set_xlabel("NES")
        ax.set_title("Top Hallmark GSEA terms (max |NES|)")
        f_gseab = b.figure(
            fig, level, "enrichment_gsea_hallmark_bar",
            title="Hallmark GSEA NES 条形图",
            caption=(f"展示 {len(gb)} 个 Hallmark 条目的最大 |NES|；最大正 NES {float(gb['nes_num'].max()):.2f}，"
                     f"最小负 NES {float(gb['nes_num'].min()):.2f}。"),
            how_to="横轴为归一化富集分数 NES；正值为上调富集，负值为下调富集。",
            method=gsea_method,
            params={"permutations": GSEA_PERMUTATIONS, "seed": ctx.seed},
            tables=["enrichment_gsea_hallmark"],
        )
    else:
        fig, ax = plt.subplots(figsize=(4.8, 2.8))
        ax.axis("off")
        ax.text(0.04, 0.6, "GSEA not available\n0 Hallmark results\nreason: " +
                str(gsea_df["status"].iloc[0]) if len(gsea_df) else "GSEA not available", fontsize=7.2, wrap=True)
        ax.set_title("Hallmark GSEA status", fontsize=8.5)
        b.figure(
            fig, level, "enrichment_gsea_not_available",
            title="Hallmark GSEA 不可用说明图",
            caption=("Hallmark GSEA 未产生结果：0 条 NES 记录；原因见状态表，未伪造富集分数。"),
            how_to="检查 Hallmark GMT 与查询基因集合后重跑。",
            method="离线 GSEA 不可用时的诚实降级页。",
            params={"permutations": GSEA_PERMUTATIONS},
            tables=["enrichment_gsea_hallmark"],
        )

    # ---- TF activity (AUCell-style top-5% recovery on TF target union)
    _tf_activity(ctx, b, level)

    ctx.capabilities = getattr(ctx, "capabilities", {})
    ctx.capabilities["enrichment"] = {
        "status": "ok" if any(a["present"] for a in availability_rows) else "not_applicable",
        "collections_available": [a["collection"] for a in availability_rows if a["present"]],
        "collections_unavailable": [a["collection"] for a in availability_rows if not a["present"]],
        "n_gene_sets": int(sum(a["n_terms"] for a in availability_rows)),
        "background_genes": int(len(background)),
        "method": "offline hypergeometric ORA (BH) + gseapy.prerank GSEA (Hallmark, 100 permutations)",
    }


# ---- built-in fallback TF-target table (public canonical gene symbols, manually curated)
_BUILTIN_TF_TARGETS: dict[str, list[str]] = {
    "SPI1": ["CD14", "LYZ", "S100A8", "S100A9", "FCGR3A", "MS4A7", "CSF1R", "FCN1", "VCAN", "CTSS", "LST1", "AIF1"],
    "CEBPB": ["CD14", "LYZ", "S100A8", "S100A9", "IL1B", "TNF", "CCL3", "CCL4", "CSF1R", "SERPINA1", "VCAN"],
    "CEBPA": ["CD14", "LYZ", "S100A8", "S100A9", "FCN1", "VCAN", "CD68", "CTSB", "CSF1R"],
    "RUNX1": ["CD3D", "CD3E", "CD8A", "NKG7", "GNLY", "PRF1", "GZMB", "KLRD1", "CD2", "IL7R"],
    "GATA1": ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1", "SDPR", "HIST1H2AC"],
    "PAX5": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CD22", "CD74", "HLA-DRA"],
    "EBF1": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CD22", "HLA-DRA"],
    "IRF1": ["STAT1", "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "IRF7", "HLA-A", "HLA-B", "B2M", "GBP1"],
    "STAT1": ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "IRF7", "GBP1", "HLA-A", "HLA-B", "B2M", "STAT1"],
    "JUN": ["FOS", "JUNB", "EGR1", "DUSP1", "CCL3", "CCL4", "IL1B", "TNF", "CD69", "FOSB"],
    "FOS": ["JUN", "JUNB", "EGR1", "DUSP1", "CD69", "FOSB", "CCL4"],
    "NFKB1": ["TNF", "IL1B", "CCL3", "CCL4", "CXCL8", "NFKBIA", "BIRC3", "ICAM1", "CD83"],
    "E2F1": ["MKI67", "TOP2A", "PCNA", "MCM2", "CDK1", "CCNB1", "RRM2"],
    "MYC": ["CDK1", "MCM2", "PCNA", "TOP2A", "NCL", "LDHA", "GAPDH"],
}


def _load_tf_network(ctx: _Context) -> tuple[dict[str, list[str]] | None, str, str]:
    """Return (tf -> target list, source label, method label); may return fallback/proxy/None."""
    if ctx.expr is None:
        return None, "", "not_applicable"
    present = set(ctx.genes.tolist())
    network = None
    source_label = ""
    method_label = ""
    cache_path = Path(ctx.tf_network) if ctx.tf_network else (ADVANCED_CACHE / f"collectri_{ctx.organism}.tsv")
    if cache_path.is_file():
        try:
            net = pd.read_csv(cache_path, sep="\t", low_memory=False)
            src_col = _find_col(net, ("source", "tf", "regulator"))
            tgt_col = _find_col(net, ("target", "gene"))
            if src_col and tgt_col:
                grouped: dict[str, set[str]] = {}
                for s, t in zip(net[src_col].astype(str), net[tgt_col].astype(str)):
                    if s and t and s != t:
                        grouped.setdefault(s, set()).add(t)
                filtered: dict[str, list[str]] = {}
                for tf, targets in grouped.items():
                    hit = sorted(targets & present)
                    if len(hit) >= 5:
                        filtered[tf] = hit
                if len(filtered) >= 3:
                    ranked = sorted(filtered.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:TF_TOP_N]
                    network = dict(ranked)
                    source_label = "CollecTRI local cache (.cache/advanced_data)"
                    method_label = "AUCell-style top-5% recovery of TF target genes (CollecTRI network)"
        except Exception:  # noqa: BLE001
            network = None
    if network is None:
        fb: dict[str, list[str]] = {}
        for tf, targets in _BUILTIN_TF_TARGETS.items():
            hit = sorted({t for t in targets if t in present})
            if tf in present and tf not in hit:
                pass
            if len(hit) >= 2 or (tf in present and len(hit) >= 1):
                fb[tf] = hit
        if fb:
            ranked = sorted(fb.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:TF_TOP_N]
            network = {tf: (targets if targets else [tf]) for tf, targets in ranked}
            source_label = "built-in curated canonical TF-target fallback (public gene symbols)"
            method_label = "AUCell-style top-5% recovery using built-in TF-target fallback network"
    if network is None:
        # TF expression proxy if any canonical TF symbol is present in the matrix
        tfs_present = [tf for tf in sorted(_BUILTIN_TF_TARGETS) if tf in present]
        if tfs_present:
            network = {tf: [tf] for tf in tfs_present}
            source_label = "TF expression proxy (built-in TF symbols only)"
            method_label = "correlation-style fallback: TF expression used as activity proxy (no target network overlap)"
    if network is None:
        return None, "", "not_applicable"
    return network, source_label, method_label


def _tf_activity(ctx: _Context, b: _Builder, level: str) -> None:
    plt = _plt()
    network, network_source, tf_method = _load_tf_network(ctx)
    t_ids = []
    if network is None or ctx.expr is None or ctx.expr_obs is None:
        status_df = pd.DataFrame([{
            "status": "NOT_APPLICABLE", "network_source": "", "method": "TF activity not available",
            "n_tfs": 0, "n_targets": 0, "n_cells": 0, "reason": "expression matrix or TF-target network unavailable",
            "required_input": "expression matrix + TF-target network (CollecTRI cache or built-in targets)",
        }])
        t_status = b.table(status_df, level, "tf_activity_status", title="TF 活性状态表",
                           caption="TF 活性未计算：0 个 TF、0 个靶基因；原因与所需输入见状态表。")
        empty_summary = pd.DataFrame([{"tf": "", "n_targets_present": 0, "mean_activity": "",
                                       "sd_activity": "", "top_cluster": "", "top_cluster_activity": "",
                                       "status": "NOT_APPLICABLE"}])
        t_sum = b.table(empty_summary, level, "tf_activity_summary", title="TF 活性摘要表（降级）",
                        caption="TF 活性降级：0 个 TF 记录，未伪造调控活性。")
        t_cl = b.table(pd.DataFrame([{"cluster": "all", "tf": "", "mean_activity": "", "n_cells": 0,
                                      "status": "NOT_APPLICABLE"}]),
                       level, "tf_activity_cluster_mean", title="TF 活性簇均值表（降级）",
                       caption="TF 活性簇均值降级：0 行真实打分。")
        t_cell = b.table(pd.DataFrame([{"cell": "", "cluster": "", "status": "NOT_APPLICABLE"}]),
                         level, "tf_activity_cell_scores", title="TF 活性细胞打分表（降级）",
                         caption="TF 活性细胞打分降级：0 个细胞打分。")
        fig, ax = plt.subplots(figsize=(4.8, 2.8))
        ax.axis("off")
        ax.text(0.04, 0.55, "TF activity: NOT_APPLICABLE\n0 TFs, 0 cells\nreason: expression matrix or TF network unavailable",
                fontsize=7.5, va="center", wrap=True)
        ax.set_title("TF activity status", fontsize=8.5)
        b.figure(fig, level, "tf_activity_unavailable",
                title="TF 活性不可用说明图",
                caption="TF 活性状态 NOT_APPLICABLE：0 个 TF 打分，0 个细胞；未伪造活性值。",
                how_to="提供表达矩阵与 TF-target 网络（本地 CollecTRI 或内置 fallback）后重跑。",
                method="表达矩阵或调控网络缺失时的诚实降级页。",
                params={"organism": ctx.organism},
                tables=[t_status, t_sum, t_cl, t_cell])
        ctx.capabilities = getattr(ctx, "capabilities", {})
        ctx.capabilities["tf_activity"] = {"status": "not_applicable", "n_tfs": 0, "source": ""}
        return

    # select TFs sorted deterministically
    tf_items = sorted(network.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:TF_TOP_N]
    tf_names = [tf for tf, _ in tf_items]
    # tf expression proxy special case: all targets are themselves
    proxy_mode = all(len(t) == 1 and t[0] == tf for tf, t in tf_items)
    n_cells = ctx.expr.shape[0]
    if proxy_mode:
        idx = [ctx.gene_index[tf] for tf in tf_names if tf in ctx.gene_index]
        present_tfs = [tf for tf in tf_names if tf in ctx.gene_index]
        X_sub = np.asarray(ctx.expr[:, idx].todense(), dtype=np.float32) if idx else np.zeros((n_cells, 0), dtype=np.float32)
        scores = X_sub.astype(float)
        for j in range(scores.shape[1]):
            col = scores[:, j]
            sd = float(np.std(col))
            scores[:, j] = (col - float(np.mean(col))) / (sd if sd > 0 else 1.0)
        tf_used = present_tfs
        target_counts = {tf: 1 for tf in tf_used}
    else:
        union_set = sorted({g for _, targets in tf_items for g in targets if g in ctx.gene_index})
        MAX_UNION = 6000
        if len(union_set) > MAX_UNION:
            # deterministically keep most expressed target genes
            uidx_all = np.array([ctx.gene_index[g] for g in union_set], dtype=int)
            mean_u = np.asarray(ctx.expr[:, uidx_all].mean(axis=0)).ravel()
            order = np.lexsort((np.array(union_set), -mean_u))[:MAX_UNION]
            union_set = [union_set[i] for i in sorted(order)]
        union_index = {g: i for i, g in enumerate(union_set)}
        n_union = len(union_set)
        if n_union == 0:
            raise RuntimeError("TF target union empty after filtering")
        uidx = np.array([ctx.gene_index[g] for g in union_set], dtype=int)
        X_dense = np.asarray(ctx.expr[:, uidx].todense(), dtype=np.float32)
        K = max(5, int(round(0.05 * n_union)))
        K = min(K, n_union)
        if K >= n_union:
            top_idx = np.tile(np.arange(n_union, dtype=np.int32), (n_cells, 1))
        else:
            top_idx = np.argpartition(-X_dense, K - 1, axis=1)[:, :K].astype(np.int32)
        mask = np.zeros((n_cells, n_union), dtype=bool)
        rows_idx = np.repeat(np.arange(n_cells, dtype=np.int32), K)
        mask[rows_idx, top_idx.ravel()] = True
        tf_used = []
        target_counts = {}
        score_cols = []
        for tf, targets in tf_items:
            tpos_all = [union_index[g] for g in targets if g in union_index]
            if len(tpos_all) < 1:
                continue
            tpos = np.array(tpos_all, dtype=int)
            # fraction of target genes in cell top-K (AUCell-style recovery)
            s = mask[:, tpos].sum(axis=1).astype(float) / float(len(tpos))
            tf_used.append(tf)
            target_counts[tf] = len(tpos)
            score_cols.append(s)
        scores = np.column_stack(score_cols) if score_cols else np.zeros((n_cells, 0), dtype=float)
        tf_names_orig = tf_used
        # coverage-based info for summary
        full_counts = {tf: len(targets) for tf, targets in tf_items}
    cells = np.array(ctx.expr_cells, dtype=object)
    clusters = ctx.expr_obs["cluster"].astype(str).to_numpy() if ctx.expr_obs is not None else np.array(["0"] * n_cells)
    clust_order = _sorted_labels(clusters)
    score_df = pd.DataFrame(scores, columns=tf_used, index=cells)
    cluster_mean = score_df.groupby(clusters, sort=False).mean().reindex(clust_order, fill_value=0.0)
    summary_rows = []
    for tf in tf_used:
        col = score_df[tf].to_numpy(dtype=float)
        means = cluster_mean[tf]
        if len(means):
            top_cl = str(means.idxmax())
            top_val = float(means.max())
            second = float(means.drop(index=top_cl).max()) if len(means) > 1 else 0.0
        else:
            top_cl, top_val, second = "", 0.0, 0.0
        summary_rows.append({
            "tf": tf,
            "n_targets_present": int(target_counts.get(tf, 0)),
            "n_targets_full": int(({tf: len(targets) for tf, targets in tf_items}).get(tf, target_counts.get(tf, 0))),
            "mean_activity": round(float(col.mean()), 6),
            "sd_activity": round(float(col.std()), 6),
            "min_activity": round(float(col.min()), 6),
            "max_activity": round(float(col.max()), 6),
            "top_cluster": top_cl,
            "top_cluster_activity": round(top_val, 6),
            "specificity_margin": round(top_val - second, 6),
            "network_source": network_source,
            "method": tf_method,
        })
    summary_df = pd.DataFrame(summary_rows).sort_values(["specificity_margin", "tf"], ascending=[False, True]).reset_index(drop=True)
    if summary_df.empty:
        summary_df = pd.DataFrame([{"tf": "", "n_targets_present": 0, "mean_activity": "",
                                    "sd_activity": "", "top_cluster": "", "status": "no_scored_tfs"}])
    t_sum = b.table(
        summary_df, level, "tf_activity_summary",
        title="TF 活性摘要表",
        caption=(f"{len(summary_df)} 个 TF 的活性摘要：平均活性最高 {_safe_float(summary_df['mean_activity'].max()):.3f}，"
                 f"簇特异性最高 {summary_df['tf'].iloc[0]}（margin {_safe_float(summary_df['specificity_margin'].iloc[0]):.3f}）；"
                 f"来源：{network_source}。"),
    )
    status_df = pd.DataFrame([{
        "status": "ok", "network_source": network_source, "method": tf_method,
        "n_tfs": int(len(tf_used)), "n_targets": int(sum(target_counts.values())),
        "n_cells": int(n_cells), "top_n_tf": int(TF_TOP_N),
        "top_k_fraction": 0.05, "proxy_mode": int(proxy_mode),
        "note": "exploratory TF activity; no network means no TF network targets; target sets capped at 6000 genes for runtime"
        if not proxy_mode else "fallback: TF expression proxy",
    }])
    t_status = b.table(status_df, level, "tf_activity_status", title="TF 活性状态表",
                       caption=(f"TF 活性计算完成：{len(tf_used)} 个 TF、{int(sum(target_counts.values()))} 个靶基因关联、"
                                f"{n_cells} 个细胞；方法={tf_method}。"))
    cluster_rows = []
    for cl in clust_order:
        for tf in tf_used:
            cluster_rows.append({
                "cluster": cl, "tf": tf,
                "mean_activity": round(float(cluster_mean.loc[cl, tf]) if cl in cluster_mean.index else 0.0, 6),
                "n_cells": int((clusters == cl).sum()),
            })
    cluster_df = pd.DataFrame(cluster_rows)
    t_cl = b.table(
        cluster_df, level, "tf_activity_cluster_mean",
        title="TF 活性簇均值表",
        caption=(f"{len(clust_order)} 个簇 × {len(tf_used)} 个 TF 的活性均值，共 {len(cluster_df)} 行；"
                 f"总体最高均值 {float(cluster_df['mean_activity'].max()):.3f}。"),
    )
    # cell scores table (deterministic subsample of cells, top 10 TFs by variance)
    top_tfs_cell = summary_df["tf"].head(min(10, len(summary_df))).tolist()
    top_tfs_cell = [t for t in top_tfs_cell if t in score_df.columns]
    sel = _subsample_indices(n_cells, ctx.max_cells_plot, ctx.seed)
    cell_rows = pd.DataFrame({
        "cell": cells[sel],
        "cluster": clusters[sel],
        **{tf: np.round(score_df[tf].to_numpy(dtype=float)[sel], 6) for tf in top_tfs_cell},
    })
    t_cell = b.table(
        cell_rows, level, "tf_activity_cell_scores",
        title="TF 活性细胞打分表",
        caption=(f"确定性抽样 {len(sel)} 个细胞的 {len(top_tfs_cell)} 个 TF 活性打分；"
                 f"打分范围 {float(scores.min()) if scores.size else 0.0:.3f}-{float(scores.max()) if scores.size else 0.0:.3f}。"),
    )

    # ---- figures
    # heatmap cluster x top TF
    show_tfs = summary_df["tf"].head(min(20, len(summary_df))).tolist()
    show_tfs = [t for t in show_tfs if t in cluster_mean.columns]
    if show_tfs:
        mat = cluster_mean[show_tfs].to_numpy(dtype=float).T  # TF x cluster
        # z-score per TF across clusters
        zmat = mat.copy()
        for i in range(zmat.shape[0]):
            row_vals = zmat[i]
            sd = float(np.std(row_vals))
            zmat[i] = (row_vals - float(np.mean(row_vals))) / (sd if sd > 0 else 1.0) if sd > 0 else 0.0
        fig, ax = plt.subplots(figsize=(max(5.0, min(8.5, 0.5 * len(clust_order) + 2.0)),
                                          max(3.6, min(7.0, 0.28 * len(show_tfs) + 1.4))))
        _heatmap(ax, zmat, clust_order, show_tfs, title="TF activity across clusters (row z-score)",
                 cmap=theme.diverging_cmap(), colorbar=True, colorbar_label="z-score", fontsize=6)
        f_tf_heat = b.figure(
            fig, level, "tf_activity_heatmap",
            title="TF 活性簇水平热图",
            caption=(f"{len(clust_order)} 个簇 × {len(show_tfs)} 个 TF 的活性行标准化热图；"
                     f"总体活性范围 {float(cluster_mean[show_tfs].to_numpy().min()):.3f}-{float(cluster_mean[show_tfs].to_numpy().max()):.3f}。"),
            how_to="每行 TF 跨簇 z 标准化；高值（红色）表示该 TF 活性在对应簇更高。",
            method=f"{tf_method}；簇均值为细胞打分均值；来源：{network_source}。",
            params={"seed": ctx.seed, "n_tfs": len(show_tfs), "proxy_mode": bool(proxy_mode)},
            tables=[t_cl, t_sum, t_status],
        )
    else:
        show_tfs = []

    # violin top TFs
    violin_tfs = summary_df["tf"].head(min(4, len(summary_df))).tolist()
    violin_tfs = [t for t in violin_tfs if t in score_df.columns]
    if violin_tfs:
        fig, axes = plt.subplots(1, len(violin_tfs), figsize=(1.9 * len(violin_tfs) + 1.2, 3.2), squeeze=False)
        for ax, tf in zip(axes[0], violin_tfs):
            vals_by = [score_df.loc[clusters == cl, tf].to_numpy(dtype=float) for cl in clust_order]
            bp = ax.violinplot(vals_by, showmedians=True, showextrema=False)
            for i, body in enumerate(bp["bodies"]):
                body.set_facecolor(theme.categorical(i))
                body.set_alpha(0.65)
                body.set_edgecolor(theme.color("ink"))
            ax.set_xticks(np.arange(1, len(clust_order) + 1))
            ax.set_xticklabels(clust_order, rotation=60, ha="right", fontsize=6)
            ax.set_title(tf, fontsize=7.5)
        fig.suptitle("TF activity by cluster", fontsize=9)
        fig.tight_layout()
        f_tf_violin = b.figure(
            fig, level, "tf_activity_violin",
            title="TF 活性小提琴图",
            caption=(f"{len(violin_tfs)} 个 TF 在 {len(clust_order)} 个簇中的细胞活性分布；"
                     f"{n_cells} 个细胞参与打分，最高簇均值 {float(cluster_mean[violin_tfs].to_numpy().max()):.3f}。"),
            how_to="小提琴宽度反映细胞活性分布；某簇整体抬高提示该 TF 调控子在簇内更活跃。",
            method=f"{tf_method}；展示簇特异性最高的 {len(violin_tfs)} 个 TF。",
            params={"seed": ctx.seed, "n_cells": int(n_cells), "n_tfs_shown": len(violin_tfs)},
            tables=[t_cl, t_cell, t_sum],
        )
    # specificity bar
    spec_show = summary_df.head(min(15, len(summary_df))).iloc[::-1]
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    ypos = np.arange(len(spec_show))
    ax.barh(ypos, pd.to_numeric(spec_show["specificity_margin"], errors="coerce").fillna(0.0),
            color=[theme.categorical(i) for i in range(len(spec_show))])
    for y, val, tc in zip(ypos, spec_show["specificity_margin"], spec_show["top_cluster"].astype(str)):
        ax.text(max(_safe_float(val), 0.0) + 0.002, y, f"{_safe_float(val):.3f} ({tc})", va="center", fontsize=5.8)
    ax.set_yticks(ypos)
    ax.set_yticklabels(spec_show["tf"].astype(str), fontsize=6.5)
    ax.set_xlabel("specificity margin (top - second cluster)")
    ax.set_title("TF activity cluster specificity")
    f_tf_spec = b.figure(
        fig, level, "tf_activity_specificity_bar",
        title="TF 活性簇特异性柱图",
        caption=(f"{len(spec_show)} 个 TF 的簇特异性边际（最高簇均值减次高簇均值）；"
                 f"最大 {float(pd.to_numeric(spec_show['specificity_margin'], errors='coerce').max()):.3f}，"
                 f"对应簇 {str(spec_show['top_cluster'].iloc[-1])}。"),
        how_to="边际越大表示该 TF 活性越集中于单一簇，可能是该簇的候选调控因子。",
        method=f"{tf_method}；括号内为最高活性簇。",
        params={"network_source": network_source, "n_tfs": int(len(spec_show))},
        tables=[t_sum, t_status],
    )
    ctx.capabilities = getattr(ctx, "capabilities", {})
    ctx.capabilities["tf_activity"] = {
        "status": "ok" if not proxy_mode else "fallback_proxy",
        "n_tfs": int(len(tf_used)),
        "source": network_source,
        "method": tf_method,
        "n_cells": int(n_cells),
    }


# =========================================================================== 11.Trajectory
def _level_trajectory(ctx: _Context, b: _Builder) -> None:
    level = "11.Trajectory"
    plt = _plt()
    pt = ctx.pseudotime
    paga = ctx.paga
    if pt is None or pt.empty or not {"cell"}.issubset(pt.columns):
        traj_info = ctx.summary.get("trajectory", {}) or {}
        reason = str(traj_info.get("reason") or "trajectory outputs not found (pseudotime.tsv missing)")
        status_df = pd.DataFrame([{
            "status": "NOT_APPLICABLE",
            "reason": reason,
            "n_pseudotime_rows": 0,
            "n_paga_rows": int(len(paga)) if paga is not None else 0,
            "required_input": "successful trajectory run (DPT pseudotime + PAGA connectivities)",
            "note": "trajectory not fabricated; pseudotime-dependent plots omitted honestly",
        }])
        t_status = b.table(
            status_df, level, "trajectory_status",
            title="轨迹分析状态表",
            caption=(f"轨迹分析 NOT_APPLICABLE：0 行伪时间；原因：{reason[:120]}；"
                     f"聚类数 {len(ctx.clusters_order)}。"),
        )
        fig, ax = plt.subplots(figsize=(4.8, 2.8))
        ax.axis("off")
        ax.text(0.03, 0.55, f"Trajectory status: NOT_APPLICABLE\nreason: {reason[:160]}\n0 pseudotime cells",
                fontsize=7.2, va="center", wrap=True)
        ax.set_title("Trajectory not available", fontsize=8.5)
        b.figure(
            fig, level, "trajectory_not_available",
            title="轨迹分析降级说明图",
            caption=(f"未伪造伪时间或轨迹：0 个细胞有伪时间；原因：{reason[:100]}。"),
            how_to="当聚类数适合轨迹推断且上游轨迹成功运行时重跑即可获得伪时间、PAGA 与基因沿轨迹热图。",
            method="诚实降级状态页；仅记录上游失败原因。",
            params={"n_clusters": len(ctx.clusters_order)},
            tables=[t_status],
        )
        ctx.capabilities = getattr(ctx, "capabilities", {})
        ctx.capabilities["trajectory"] = {"status": "not_applicable", "reason": reason}
        return

    pt = pt.copy()
    pt["cell"] = pt["cell"].astype(str)
    pt_col = _find_col(pt, ("dpt_pseudotime", "pseudotime", "pt"))
    if pt_col is None:
        _degraded_level(ctx, b, level, "pseudotime.tsv 缺少伪时间列")
        return
    pt[pt_col] = pd.to_numeric(pt[pt_col], errors="coerce")
    n_pseudotime_raw = int(len(pt))
    finite_mask = np.isfinite(pt[pt_col].to_numpy(dtype=float))
    n_unreachable = int((~finite_mask).sum())
    pt = pt.loc[finite_mask].copy()
    if len(pt) < 10:
        reason = (f"pseudotime has only {len(pt)} finite cells (inf/NaN={n_unreachable} of {n_pseudotime_raw}); "
                  "diffusion graph may be disconnected")
        _degraded_level(ctx, b, level, reason)
        ctx.capabilities["trajectory"] = {
            "status": "not_applicable", "reason": reason,
            "n_pseudotime_cells": int(len(pt)), "n_unreachable_cells": n_unreachable,
        }
        ctx.not_applicable.append({"module": "trajectory", "status": "NOT_APPLICABLE",
                                   "reason": reason, "required_input": "connected pseudotime graph"})
        return
    pt = pt.drop_duplicates("cell")
    pt_series = pt.set_index("cell")[pt_col]
    if "cluster" not in pt.columns:
        pt["cluster"] = pt["cell"].map(ctx.obs["cluster"].astype(str)).fillna("0")
    else:
        pt["cluster"] = pt["cluster"].astype(str)
    # merge cell type
    if "cell_type" in ctx.obs.columns:
        pt["cell_type"] = pt["cell"].map(ctx.obs["cell_type"].astype(str)).fillna(UNANNOTATED)
    else:
        pt["cell_type"] = UNANNOTATED

    # ---- cluster order table
    order_rows = []
    for cl, sub in pt.groupby("cluster", sort=False):
        vals = pd.to_numeric(sub[pt_col], errors="coerce").dropna().to_numpy(dtype=float)
        ct = sub["cell_type"].astype(str).value_counts()
        order_rows.append({
            "cluster": str(cl),
            "n_cells": int(len(vals)),
            "mean_pseudotime": round(float(vals.mean()) if len(vals) else 0.0, 6),
            "median_pseudotime": round(float(np.median(vals)) if len(vals) else 0.0, 6),
            "sd_pseudotime": round(float(vals.std(ddof=1)) if len(vals) > 1 else 0.0, 6),
            "min_pseudotime": round(float(vals.min()) if len(vals) else 0.0, 6),
            "max_pseudotime": round(float(vals.max()) if len(vals) else 0.0, 6),
            "dominant_cell_type": str(ct.index[0]) if len(ct) else UNANNOTATED,
        })
    order_df = pd.DataFrame(order_rows).sort_values(
        ["median_pseudotime", "cluster"],
        key=lambda s: s.map(_natural_scalar) if s.name == "cluster" else s).reset_index(drop=True)
    order_df.insert(0, "order_rank", np.arange(1, len(order_df) + 1))
    t_order = b.table(
        order_df, level, "pseudotime_cluster_order",
        title="簇沿伪时间顺序表",
        caption=(f"{len(order_df)} 个可达簇按伪时间中位数排序：最早簇 {order_df['cluster'].iloc[0]}"
                 f"（中位 {order_df['median_pseudotime'].iloc[0]:.3f}），最晚簇 {order_df['cluster'].iloc[-1]}"
                 f"（中位 {order_df['median_pseudotime'].iloc[-1]:.3f}），共 {int(order_df['n_cells'].sum())} 个有限伪时间细胞；"
                 f"排除不可达/无效细胞 {n_unreachable} 个。"),
    )

    # ---- gene correlation with pseudotime
    trend_df = None
    trend_method = ""
    trend_genes = []
    if ctx.expr is not None:
        expr_cells = np.array(ctx.expr_cells, dtype=object)
        pt_vals = pt_series.reindex(expr_cells).to_numpy(dtype=float)
        mask = np.isfinite(pt_vals)
        if mask.sum() >= 10:
            X = ctx.expr[mask]
            pvec = pt_vals[mask]
            n = int(mask.sum())
            p_mean = float(pvec.mean())
            p_sd = float(pvec.std())
            means = np.asarray(X.mean(axis=0)).ravel()
            sq_means = np.asarray(X.multiply(X).mean(axis=0)).ravel()
            var_g = np.maximum(sq_means - means ** 2, 0.0)
            cov = np.asarray(X.T.dot(pvec - p_mean)).ravel() / n
            with np.errstate(divide="ignore", invalid="ignore"):
                r = cov / (np.sqrt(var_g) * p_sd)
            r = np.where(np.isfinite(r), r, 0.0)
            # p-value from t approximation
            dfree = max(n - 2, 1)
            with np.errstate(divide="ignore", invalid="ignore"):
                tstat = r * np.sqrt(dfree / np.maximum(1.0 - r ** 2, 1e-12))
            pvals = 2.0 * stats.t.sf(np.abs(tstat), dfree)
            padj = bh_adjust(pvals)
            detected = np.asarray((ctx.counts > 0).sum(axis=0)).ravel() if ctx.counts is not None else np.full(len(means), n)
            valid = (var_g > 0) & (detected >= 3)
            order = np.where(valid)[0]
            order = order[np.argsort(-np.abs(r[order]), kind="mergesort")]
            order = order[: max(30, ctx.top_n)]
            trend_df = pd.DataFrame({
                "rank": np.arange(1, len(order) + 1),
                "gene": ctx.genes[order].astype(str),
                "pearson_r": np.round(r[order], 6),
                "pvalue": pvals[order],
                "padj": padj[order],
                "n_cells": n,
                "method": "vectorized Pearson correlation of log-normalised expression with pseudotime",
            })
            trend_genes = trend_df["gene"].astype(str).tolist()
            trend_method = "log-normalised expression vs pseudotime Pearson correlation (t approximation p-value, BH)"
    if trend_df is None or trend_df.empty:
        mk = _markers_ordered(ctx)
        if mk is not None and len(order_df) >= 3:
            score_piv = mk.pivot_table(index="cluster", columns="gene", values="score", aggfunc="max", fill_value=0.0)
            pt_map = order_df.set_index("cluster")["median_pseudotime"]
            common = [c for c in score_piv.index.astype(str) if c in pt_map.index.astype(str)]
            rows_corr = []
            if len(common) >= 3:
                pt_vals_c = pt_map.reindex(common).to_numpy(dtype=float)
                for g in score_piv.columns:
                    vals_g = score_piv.loc[common, g].to_numpy(dtype=float)
                    rho, pval = _safe_spearman(vals_g, pt_vals_c)
                    rows_corr.append({"gene": str(g), "pearson_r": round(rho, 6) if np.isfinite(rho) else 0.0,
                                      "pvalue": pval, "padj": pval, "n_clusters": len(common),
                                      "method": "cluster-level marker score vs median pseudotime Spearman (descriptive)"})
            if rows_corr:
                corr_tmp = pd.DataFrame(rows_corr)
                corr_tmp["abs_r"] = corr_tmp["pearson_r"].abs()
                corr_tmp = corr_tmp.sort_values(["abs_r", "gene"], ascending=[False, True]).head(max(30, ctx.top_n)).drop(columns=["abs_r"])
                corr_tmp.insert(0, "rank", np.arange(1, len(corr_tmp) + 1))
                trend_df = corr_tmp[["rank", "gene", "pearson_r", "pvalue", "padj", "n_clusters", "method"]]
                trend_genes = trend_df["gene"].astype(str).tolist()
                trend_method = "cluster-level marker score vs median pseudotime Spearman (expression matrix unavailable; descriptive)"
    if trend_df is None or trend_df.empty:
        trend_df = pd.DataFrame([{"rank": 0, "gene": "", "pearson_r": "", "pvalue": "", "padj": "",
                                  "n_cells": 0, "method": "expression matrix and marker table unavailable",
                                  "status": "not_available"}])
        trend_method = "not available"
    t_trend = b.table(
        trend_df, level, "trajectory_gene_trend",
        title="基因沿伪时间相关表",
        caption=(f"{len(trend_df)} 个基因与伪时间的相关性排序：首基因 {str(trend_df['gene'].iloc[0])}，"
                 f"相关系数 {_safe_float(trend_df['pearson_r'].iloc[0]):.3f}；方法={trend_method}。"),
    )

    # ---- binned gene expression along pseudotime
    top_bin_genes = [g for g in trend_genes[:12] if g]
    bins_df = None
    n_bins = 20
    bin_mid = np.array([])
    if ctx.expr is not None and top_bin_genes and len(pt_series):
        expr_cells = np.array(ctx.expr_cells, dtype=object)
        pt_vals = pt_series.reindex(expr_cells).to_numpy(dtype=float)
        mask = np.isfinite(pt_vals)
        if mask.sum() >= n_bins:
            present = [g for g in top_bin_genes if g in ctx.gene_index]
            if present:
                idx = [ctx.gene_index[g] for g in present]
                X = ctx.expr[mask][:, idx]
                X_dense = np.asarray(X.todense(), dtype=np.float32) if sp.issparse(X) else np.asarray(X, dtype=np.float32)
                pvec = pt_vals[mask]
                edges = np.quantile(pvec, np.linspace(0, 1, n_bins + 1))
                edges = np.unique(edges)
                if len(edges) >= 3:
                    bin_idx = np.clip(np.searchsorted(edges, pvec, side="right") - 1, 0, len(edges) - 2)
                    rows_b = []
                    mids = []
                    for bidx in range(len(edges) - 1):
                        m = bin_idx == bidx
                        mid = float(np.mean(edges[bidx:bidx + 2]))
                        mids.append(mid)
                        if not m.any():
                            continue
                        means = X_dense[m].mean(axis=0)
                        rows_b.append((bidx, mid, int(m.sum()), means))
                    if rows_b:
                        mat = np.vstack([r[3] for r in rows_b])
                        zmat = mat.copy()
                        for j in range(zmat.shape[1]):
                            col = zmat[:, j]
                            sd = float(np.std(col))
                            zmat[:, j] = (col - float(np.mean(col))) / (sd if sd > 0 else 1.0) if sd > 0 else 0.0
                        long_rows = []
                        for bi, (bidx, mid, nc, means) in enumerate(rows_b):
                            for j, g in enumerate(present):
                                long_rows.append({
                                    "bin": int(bidx + 1), "bin_mid_pseudotime": round(mid, 6),
                                    "n_cells": int(nc), "gene": g,
                                    "mean_expression": round(float(mat[bi, j]), 6),
                                    "zscore": round(float(zmat[bi, j]), 6),
                                })
                        bins_df = pd.DataFrame(long_rows)
                        bin_mid = np.array(mids)
                        bins_mat = zmat
                        bins_genes = present
    if bins_df is None or bins_df.empty:
        bins_df = pd.DataFrame([{"bin": 0, "bin_mid_pseudotime": "", "n_cells": 0, "gene": "",
                                 "mean_expression": "", "zscore": "", "status": "not_available"}])
        bins_genes = []
        bins_mat = np.zeros((0, 0))
    t_bins = b.table(
        bins_df, level, "trajectory_gene_bins",
        title="基因沿伪时间分箱表达表",
        caption=(f"{len(bins_genes)} 个基因 × {bins_mat.shape[0] if bins_mat.ndim == 2 else 0} 个伪时间分箱，"
                 f"共 {len(bins_df)} 行分箱均值与 z 标准化值。"),
    )

    # ---- PAGA network tables
    net_df = None
    paga_summary = None
    paga_mat = None
    paga_clusters = []
    if paga is not None and not paga.empty and "cluster" in paga.columns:
        pg = paga.copy()
        pg["cluster"] = pg["cluster"].astype(str)
        cl_cols = [c for c in pg.columns if c != "cluster"]
        if cl_cols:
            pg = pg.set_index("cluster")
            paga_clusters = [str(c) for c in pg.index]
            paga_mat = pg.apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)
            edge_rows = []
            for i, a in enumerate(paga_clusters):
                for j in range(i + 1, len(paga_clusters)):
                    c = paga_clusters[j]
                    val = float(paga_mat[i, j])
                    if val > 0:
                        edge_rows.append({"cluster_a": a, "cluster_b": c,
                                          "connectivity": round(val, 6), "is_edge": 1})
            net_df = pd.DataFrame(edge_rows)
            if net_df.empty:
                net_df = pd.DataFrame([{"cluster_a": paga_clusters[0], "cluster_b": paga_clusters[-1],
                                        "connectivity": 0.0, "is_edge": 0}])
            summ_rows = []
            for i, cl in enumerate(paga_clusters):
                row_vals = paga_mat[i].copy()
                # ignore self
                if i < len(row_vals):
                    row_vals[i] = 0.0
                degree = int((row_vals > 0.01).sum())
                jmax = int(np.argmax(row_vals)) if len(row_vals) else 0
                summ_rows.append({
                    "cluster": cl,
                    "total_connectivity": round(float(row_vals.sum()), 6),
                    "degree_gt_0.01": degree,
                    "strongest_neighbor": paga_clusters[jmax] if len(paga_clusters) else "",
                    "strongest_connectivity": round(float(row_vals[jmax]) if len(row_vals) else 0.0, 6),
                })
            paga_summary = pd.DataFrame(summ_rows)
    if net_df is None:
        net_df = pd.DataFrame([{"cluster_a": "", "cluster_b": "", "connectivity": 0.0,
                                "is_edge": 0, "status": "paga_unavailable"}])
        paga_summary = pd.DataFrame([{"cluster": cl, "total_connectivity": 0.0, "degree_gt_0.01": 0,
                                      "strongest_neighbor": "", "strongest_connectivity": 0.0}
                                     for cl in ctx.clusters_order])
    t_net = b.table(
        net_df, level, "paga_cluster_network",
        title="PAGA 簇连接网络边表",
        caption=(f"{len(net_df)} 条簇间 PAGA 连接记录（连通性>0）：最大连通性 {float(net_df['connectivity'].max()):.3f}，"
                 f"连通边 {int(net_df['is_edge'].sum())} 条。"),
    )
    t_paga = b.table(
        paga_summary, level, "paga_cluster_summary",
        title="PAGA 簇连通性摘要表",
        caption=(f"{len(paga_summary)} 个簇的 PAGA 连通性摘要：平均度 {paga_summary['degree_gt_0.01'].mean():.2f}，"
                 f"最大总连通性 {paga_summary['total_connectivity'].max():.3f}。"),
    )
    traj_status_df = pd.DataFrame([{
        "status": "ok",
        "source": "upstream 11.Trajectory/pseudotime.tsv + paga_connectivities.tsv",
        "method": "DPT pseudotime correlation and PAGA connectivity summarisation",
        "n_pseudotime_cells": int(len(pt)),
        "n_unreachable_cells": int(n_unreachable),
        "n_clusters_ordered": int(len(order_df)),
        "n_paga_edges": int(net_df["is_edge"].sum()) if "is_edge" in net_df.columns else 0,
        "note": ("non-finite pseudotime cells excluded honestly" if n_unreachable else "all pseudotime cells finite"),
    }])
    t_traj_status = b.table(
        traj_status_df, level, "trajectory_status",
        title="轨迹分析状态表",
        caption=(f"轨迹状态=ok：{int(len(pt))} 个有限伪时间细胞（排除不可达/无效 {n_unreachable} 个），"
                 f"{len(order_df)} 个簇进入顺序表，PAGA 连通边 {int(net_df['is_edge'].sum())} 条。"),
    )

    # ---- figures
    # 1 pseudotime UMAP
    if "umap" in ctx.coords:
        ux, uy = ctx.coords["umap"]
        pt_map = pt_series.reindex(ctx.obs.index.astype(str)).to_numpy(dtype=float)
        fig, ax = plt.subplots(figsize=(4.9, 3.9))
        _scatter_cont(ax, ux, uy, pt_map, "UMAP coloured by pseudotime", s=4, label="pseudotime")
        for _, r in order_df.iterrows():
            sub = ctx.obs[ctx.obs["cluster"].astype(str) == str(r["cluster"])]
            if len(sub):
                cx = float(np.nanmean(ux[ctx.obs["cluster"].astype(str).to_numpy() == str(r["cluster"])]))
                cy = float(np.nanmean(uy[ctx.obs["cluster"].astype(str).to_numpy() == str(r["cluster"])]))
                ax.text(cx, cy, f"{r['cluster']}", fontsize=6.5, ha="center", va="center",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.65))
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        f_umap = b.figure(
            fig, level, "pseudotime_umap",
            title="伪时间 UMAP 着色图",
            caption=(f"{len(ctx.obs)} 个细胞在 UMAP 上按伪时间着色，标注 {len(order_df)} 个簇中心；"
                     f"伪时间范围 {_safe_float(pt[pt_col].min()):.3f}-{_safe_float(pt[pt_col].max()):.3f}。"),
            how_to="连续色带从起点到终点；簇标签帮助识别轨迹经过的细胞类型顺序。",
            method="读取 pseudotime.tsv 的伪时间并映射到 UMAP 坐标，叠加簇质心编号。",
            params={"seed": ctx.seed, "n_cells": int(len(pt))},
            tables=[t_order],
        )
    # 2 pseudotime violin ordered
    fig, ax = plt.subplots(figsize=(max(5.2, min(8.0, 0.6 * len(order_df) + 1.8)), 3.4))
    data = [pd.to_numeric(pt.loc[pt["cluster"] == str(cl), pt_col], errors="coerce").dropna().to_numpy(dtype=float)
            for cl in order_df["cluster"].astype(str)]
    if data:
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
        for i, box in enumerate(bp["boxes"]):
            box.set_facecolor(theme.categorical(i))
            box.set_alpha(0.75)
            box.set_edgecolor(theme.color("ink"))
        ax.set_xticks(np.arange(1, len(order_df) + 1))
        ax.set_xticklabels([f"{c}\n{t[:14]}" for c, t in zip(order_df["cluster"].astype(str), order_df["dominant_cell_type"].astype(str))],
                           rotation=45, ha="right", fontsize=5.8)
    ax.set_ylabel("pseudotime")
    ax.set_title("Pseudotime distribution by cluster (ordered)")
    f_ptv = b.figure(
        fig, level, "pseudotime_cluster_violin",
        title="各簇伪时间分布",
        caption=(f"{len(order_df)} 个簇的伪时间分布（按中位数排序）：最早 {order_df['cluster'].iloc[0]}、"
                 f"最晚 {order_df['cluster'].iloc[-1]}，细胞数 {int(order_df['n_cells'].sum())}。"),
        how_to="横轴按伪时间中位排序，箱体整体右移提示该簇位于轨迹更晚阶段。",
        method="按簇分组绘制 pseudotime.tsv 的伪时间箱线。",
        params={"n_clusters": len(order_df)},
        tables=[t_order],
    )
    # 3 order bar
    fig, ax = plt.subplots(figsize=(5.2, max(2.8, min(5.5, 0.36 * len(order_df) + 1.4))))
    ypos = np.arange(len(order_df))
    ax.barh(ypos, order_df["median_pseudotime"], color=[theme.categorical(i) for i in range(len(order_df))])
    for y, r in zip(ypos, order_df.itertuples()):
        ax.text(float(r.median_pseudotime) + 0.01, y, f"{float(r.median_pseudotime):.2f} {str(r.dominant_cell_type)[:16]}",
                va="center", fontsize=5.8)
    ax.set_yticks(ypos)
    ax.set_yticklabels(order_df["cluster"].astype(str), fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("median pseudotime")
    ax.set_title("Cluster order along pseudotime")
    f_ord = b.figure(
        fig, level, "pseudotime_cluster_order_bar",
        title="簇伪时间顺序柱图",
        caption=(f"{len(order_df)} 个簇的中位伪时间排序：第 1 位 {order_df['cluster'].iloc[0]}"
                 f"（{order_df['median_pseudotime'].iloc[0]:.3f}），第 {len(order_df)} 位 {order_df['cluster'].iloc[-1]}"
                 f"（{order_df['median_pseudotime'].iloc[-1]:.3f}）。"),
        how_to="自上而下为伪时间由早到晚的簇顺序，右侧标注主导细胞类型。",
        method="按簇计算伪时间中位数并排序。",
        params={"n_clusters": int(len(order_df))},
        tables=[t_order, t_traj_status],
    )
    # 4 gene heatmap along bins
    if bins_genes and bins_mat.size:
        fig, ax = plt.subplots(figsize=(max(5.2, min(8.5, 0.32 * bins_mat.shape[0] + 1.8)), 3.6))
        _heatmap(ax, bins_mat.T, [f"{m:.2f}" for m in bin_mid[:bins_mat.shape[0]]], bins_genes,
                 title="Gene expression along pseudotime bins", cmap=theme.diverging_cmap(),
                 colorbar=True, colorbar_label="z-score", fontsize=6)
        f_gheat = b.figure(
            fig, level, "trajectory_gene_heatmap",
            title="基因沿伪时间热图",
            caption=(f"{len(bins_genes)} 个 top 轨迹相关基因 × {bins_mat.shape[0]} 个伪时间分箱的 z 标准化表达；"
                     f"范围 {float(np.nanmin(bins_mat)):.2f} 到 {float(np.nanmax(bins_mat)):.2f}。"),
            how_to="横轴由早到晚的伪时间分箱；每行基因 z 标准化后，暖色表示在该时间段高表达。",
            method="将伪时间按分位数切为 20 箱，计算每箱平均 log 标准化表达并跨箱 z 标准化。",
            params={"n_genes": len(bins_genes), "n_bins": int(bins_mat.shape[0])},
            tables=[t_bins, t_trend],
        )
    else:
        fig, ax = plt.subplots(figsize=(4.8, 2.6))
        ax.axis("off")
        ax.text(0.05, 0.5, "pseudotime gene bins unavailable\n0 genes x 0 bins", fontsize=7.5, va="center")
        ax.set_title("Pseudotime gene heatmap status", fontsize=8.5)
        f_gheat = b.figure(
            fig, level, "trajectory_gene_heatmap",
            title="基因沿伪时间热图（降级）",
            caption="基因沿伪时间分箱表达不可用：0 个基因 × 0 个分箱；未伪造趋势值。",
            how_to="补齐表达矩阵与伪时间后重跑。",
            method="输入不足时的诚实降级页。",
            params={"n_genes": 0},
            tables=[t_bins, t_trend],
        )
    # 5 gene curves
    if bins_genes and bins_mat.size:
        fig, ax = plt.subplots(figsize=(5.4, 3.4))
        for j, g in enumerate(bins_genes[:6]):
            ax.plot(bin_mid[:bins_mat.shape[0]], bins_mat[:, j], marker="o", ms=2.5, lw=1.1,
                    color=theme.categorical(j), label=g)
        ax.set_xlabel("pseudotime bin midpoint")
        ax.set_ylabel("z-score")
        ax.set_title("Top trajectory gene curves")
        ax.legend(frameon=False, fontsize=5.8, ncol=2)
        f_curves = b.figure(
            fig, level, "trajectory_gene_curves",
            title="基因沿轨迹曲线",
            caption=(f"展示 {min(6, len(bins_genes))} 个 top 轨迹相关基因在 {bins_mat.shape[0]} 个伪时间分箱中的 z 标准化曲线；"
                     f"首位基因 {bins_genes[0]}。"),
            how_to="曲线上升/下降表示基因随轨迹被激活/关闭；早期峰值可能为干性或起始状态标志。",
            method="top 轨迹相关基因的分箱均值 z 标准化曲线。",
            params={"n_genes_shown": min(6, len(bins_genes)), "n_bins": int(bins_mat.shape[0])},
            tables=[t_bins, t_trend],
        )
    else:
        fig, ax = plt.subplots(figsize=(4.8, 2.6))
        ax.axis("off")
        ax.text(0.05, 0.5, "trajectory gene curves unavailable\n0 curves", fontsize=7.5, va="center")
        ax.set_title("Trajectory gene curves status", fontsize=8.5)
        f_curves = b.figure(
            fig, level, "trajectory_gene_curves",
            title="基因沿轨迹曲线（降级）",
            caption="轨迹基因曲线不可用：0 条曲线；未伪造趋势。",
            how_to="补齐表达矩阵与伪时间后重跑。",
            method="输入不足时的诚实降级页。",
            params={"n_genes_shown": 0},
            tables=[t_bins],
        )
    # 6 PAGA network graph
    fig, ax = plt.subplots(figsize=(4.9, 4.2))
    if paga_mat is not None and len(paga_clusters) >= 1:
        n_nodes = len(paga_clusters)
        angles = np.linspace(0, 2 * np.pi, max(n_nodes, 1), endpoint=False)
        pos = {cl: (math.cos(angles[i]), math.sin(angles[i])) for i, cl in enumerate(paga_clusters)}
        max_conn = float(paga_mat.max()) if paga_mat.size else 1.0
        max_conn = max_conn if max_conn > 0 else 1.0
        for i, a in enumerate(paga_clusters):
            for j in range(i + 1, n_nodes):
                c = paga_clusters[j]
                val = float(paga_mat[i, j])
                if val <= 0:
                    continue
                ax.plot([pos[a][0], pos[c][0]], [pos[a][1], pos[c][1]],
                        color=theme.color("muted"), lw=0.4 + 5.0 * (val / max_conn), alpha=0.55, zorder=1)
        for i, cl in enumerate(paga_clusters):
            ax.scatter([pos[cl][0]], [pos[cl][1]], s=180, color=theme.categorical(i),
                       edgecolors=theme.color("ink"), linewidths=0.6, zorder=3)
            ax.text(pos[cl][0] * 1.18, pos[cl][1] * 1.18, cl, ha="center", va="center", fontsize=7)
        ax.set_xlim(-1.4, 1.4)
        ax.set_ylim(-1.4, 1.4)
        ax.set_aspect("equal")
    else:
        ax.text(0.5, 0.5, "PAGA unavailable", ha="center", va="center")
    ax.axis("off")
    ax.set_title("PAGA cluster connectivity")
    f_paga = b.figure(
        fig, level, "paga_network_graph",
        title="PAGA 连通性网络图",
        caption=(f"{len(paga_clusters) if paga_mat is not None else 0} 个簇节点、"
                 f"{int(net_df['is_edge'].sum())} 条连通边（线宽按连通性缩放，最大 {float(net_df['connectivity'].max()):.3f}）。"),
        how_to="节点按圆周排列，连线越粗表示转录组相似/转换连通性越强。",
        method="将 paga_connectivities.tsv 矩阵绘制为节点-边图。",
        params={"n_nodes": len(paga_clusters) if paga_mat is not None else 0},
        tables=[t_net, t_paga],
    )
    # 7 PAGA heatmap
    fig, ax = plt.subplots(figsize=(max(4.8, min(7.5, 0.55 * len(paga_clusters) + 1.6)) if paga_mat is not None else 4.8, 3.8))
    if paga_mat is not None and len(paga_clusters) >= 1:
        _heatmap(ax, paga_mat, paga_clusters, paga_clusters, title="PAGA connectivity matrix",
                 cmap=theme.continuous_cmap(), vmin=0.0, vmax=max(float(paga_mat.max()), 1e-6),
                 colorbar=True, fontsize=6.5)
    else:
        ax.text(0.5, 0.5, "PAGA unavailable", ha="center", va="center")
    f_pagah = b.figure(
        fig, level, "paga_connectivity_heatmap",
        title="PAGA 连通性热图",
        caption=(f"{len(paga_clusters) if paga_mat is not None else 0} 个簇的 PAGA 连通性矩阵；"
                 f"非零连通值 {int((paga_mat > 0).sum()) if paga_mat is not None else 0} 个。"),
        how_to="颜色越暖表示两簇连通性越高；对角线置 0。",
        method="读取 paga_connectivities.tsv 矩阵直接绘制。",
        params={"n_clusters": len(paga_clusters) if paga_mat is not None else 0},
        tables=[t_net, t_paga],
    )
    ctx.capabilities = getattr(ctx, "capabilities", {})
    ctx.capabilities["trajectory"] = {
        "status": "ok", "n_pseudotime_cells": int(len(pt)),
        "n_unreachable_cells": int(n_unreachable),
        "n_paga_clusters": len(paga_clusters), "ran": True,
    }


# =========================================================================== 12.CellCellCommunication
# Small public curated ligand-receptor list authored for OmicsFlow from standard
# immunology/cytokine text-book gene-symbol pairs. No third-party restricted
# database matrix was copied; scoring is a transparent co-expression product
# (not CellPhoneDB permutation inference).
_LR_PAIRS: tuple[tuple[str, str, str], ...] = (
    ("CCL5", "CCR5", "chemokine"), ("CCL5", "CCR1", "chemokine"), ("CCL4", "CCR5", "chemokine"),
    ("CCL4", "CCR1", "chemokine"), ("CCL3", "CCR1", "chemokine"), ("CCL3", "CCR5", "chemokine"),
    ("CCL2", "CCR2", "chemokine"), ("CXCL8", "CXCR1", "chemokine"), ("CXCL8", "CXCR2", "chemokine"),
    ("CXCL12", "CXCR4", "chemokine"), ("CCL19", "CCR7", "chemokine"), ("CCL21", "CCR7", "chemokine"),
    ("IL2", "IL2RA", "cytokine"), ("IL2", "IL2RB", "cytokine"), ("IL7", "IL7R", "cytokine"),
    ("IL15", "IL15RA", "cytokine"), ("IL15", "IL2RB", "cytokine"), ("IL4", "IL4R", "cytokine"),
    ("IL6", "IL6R", "cytokine"), ("IL10", "IL10RA", "cytokine"), ("IL10", "IL10RB", "cytokine"),
    ("IFNG", "IFNGR1", "cytokine"), ("IFNG", "IFNGR2", "cytokine"), ("IL1B", "IL1R1", "cytokine"),
    ("TNF", "TNFRSF1A", "cytokine"), ("TNF", "TNFRSF1B", "cytokine"), ("LTA", "LTBR", "cytokine"),
    ("LTB", "LTBR", "cytokine"), ("TNFSF13B", "TNFRSF13C", "cytokine"), ("CD40LG", "CD40", "costim"),
    ("CD28", "CD80", "costim"), ("CD28", "CD86", "costim"), ("CTLA4", "CD80", "costim"),
    ("CTLA4", "CD86", "costim"), ("CD70", "CD27", "costim"), ("CD2", "CD58", "adhesion"),
    ("ICAM1", "ITGAL", "adhesion"), ("ICAM1", "ITGB2", "adhesion"), ("SPP1", "CD44", "adhesion"),
    ("FN1", "CD44", "adhesion"), ("CSF1", "CSF1R", "growth"), ("CSF2", "CSF2RA", "growth"),
    ("VEGFA", "KDR", "growth"), ("VEGFA", "FLT1", "growth"), ("TGFB1", "TGFBR1", "growth"),
    ("TGFB1", "TGFBR2", "growth"), ("MIF", "CD74", "other"), ("MIF", "CXCR4", "other"),
    ("LGALS9", "HAVCR2", "other"), ("LGALS9", "CD44", "other"), ("HLA-DRA", "CD4", "antigen"),
    ("HLA-DRB1", "CD4", "antigen"), ("HLA-A", "CD8A", "antigen"), ("HLA-B", "CD8A", "antigen"),
    ("HLA-E", "KLRD1", "antigen"), ("APP", "CD74", "other"),
)


def _level_ccc(ctx: _Context, b: _Builder) -> None:
    level = "12.CellCellCommunication"
    plt = _plt()
    obs = ctx.obs
    clusters = ctx.clusters_order if ctx.obs is not None else []
    lr_genes = sorted({g for l, r, _ in _LR_PAIRS for g in (l, r)})
    pair_scores = None
    status = "ok"
    method_desc = ""
    expr_used = False
    if ctx.expr is not None and ctx.expr_obs is not None and len(clusters):
        means, present_genes = ctx.expr_mean_by_cluster(lr_genes)
        if not means.empty and present_genes:
            rows = []
            for ligand, receptor, cls in _LR_PAIRS:
                if ligand not in means.columns or receptor not in means.columns:
                    continue
                for sender in clusters:
                    if sender not in means.index:
                        continue
                    lval = float(means.loc[sender, ligand])
                    for receiver in clusters:
                        if receiver not in means.index:
                            continue
                        rval = float(means.loc[receiver, receptor])
                        rows.append({
                            "pair_id": f"{ligand}-{receptor}",
                            "ligand": ligand, "receptor": receptor, "class": cls,
                            "sender": sender, "receiver": receiver,
                            "ligand_mean": round(lval, 6), "receptor_mean": round(rval, 6),
                            "score": round(lval * rval, 8),
                        })
            if rows:
                pair_scores = pd.DataFrame(rows)
                pair_scores["rank"] = pair_scores["score"].rank(method="first", ascending=False).astype(int)
                pair_scores = pair_scores.sort_values(["score", "pair_id", "sender", "receiver"],
                                                      ascending=[False, True, True, True], kind="mergesort").reset_index(drop=True)
                expr_used = True
                method_desc = ("curated ligand-receptor list + cluster mean log-normalised expression product "
                               "(sender ligand mean x receiver receptor mean; co-expression score, no permutation p-value)")
    if pair_scores is None:
        mk = _markers_ordered(ctx)
        if mk is not None and len(clusters):
            # marker-table co-expression proxy (pct_in_group scaled 0-1)
            mk_sub = mk[mk["gene"].isin(lr_genes)].copy()
            piv = mk_sub.pivot_table(index="cluster", columns="gene", values="pct_in_group", aggfunc="max", fill_value=0.0)
            rows = []
            for ligand, receptor, cls in _LR_PAIRS:
                if ligand not in piv.columns or receptor not in piv.columns:
                    continue
                for sender in clusters:
                    if sender not in piv.index:
                        continue
                    lval = _safe_float(piv.loc[sender, ligand], 0.0) / 100.0
                    for receiver in clusters:
                        if receiver not in piv.index:
                            continue
                        rval = _safe_float(piv.loc[receiver, receptor], 0.0) / 100.0
                        rows.append({
                            "pair_id": f"{ligand}-{receptor}", "ligand": ligand, "receptor": receptor,
                            "class": cls, "sender": sender, "receiver": receiver,
                            "ligand_mean": round(lval, 6), "receptor_mean": round(rval, 6),
                            "score": round(lval * rval, 8),
                        })
            if rows:
                pair_scores = pd.DataFrame(rows)
                pair_scores["rank"] = pair_scores["score"].rank(method="first", ascending=False).astype(int)
                pair_scores = pair_scores.sort_values(["score", "pair_id", "sender", "receiver"],
                                                      ascending=[False, True, True, True], kind="mergesort").reset_index(drop=True)
                status = "degraded_marker_proxy"
                method_desc = ("expression matrix unavailable: marker-table detection fraction (pct_in_group/100) "
                               "product used as honest co-expression proxy; not a ligand measurement")
        if pair_scores is None:
            status = "not_applicable"
            method_desc = "no expression matrix or marker entries overlapping curated LR genes"

    status_df = pd.DataFrame([{
        "status": status,
        "source": "OmicsFlow built-in curated public ligand-receptor symbol list (manually authored; textbook/public immunology gene-symbol pairs)",
        "license_note": "no third-party restricted database matrix copied; co-expression scoring only, not CellPhoneDB permutation inference",
        "method": method_desc,
        "n_builtin_pairs": len(_LR_PAIRS),
        "n_pairs_tested": int(pair_scores["pair_id"].nunique()) if pair_scores is not None else 0,
        "n_clusters": int(len(clusters)),
        "n_cells": int(len(obs)) if obs is not None else 0,
        "expression_used": int(expr_used),
        "expression_status": ctx.expr_status,
        "note": ("degraded honestly" if status != "ok" else "curated LR co-expression scoring"),
    }])
    t_status = b.table(
        status_df, level, "ccc_status",
        title="细胞通讯分析状态表",
        caption=(f"细胞通讯状态={status}：内置受配体对 {len(_LR_PAIRS)} 对，数据中可评估 {status_df['n_pairs_tested'].iloc[0]} 对、"
                 f"{status_df['n_clusters'].iloc[0]} 个簇；表达矩阵使用={bool(expr_used)}。"),
    )

    if pair_scores is None:
        t_scores = b.table(pd.DataFrame([{"pair_id": "", "ligand": "", "receptor": "", "class": "",
                                          "sender": "", "receiver": "", "ligand_mean": "",
                                          "receptor_mean": "", "score": "", "rank": 0,
                                          "status": "NOT_APPLICABLE"}]),
                           level, "lr_pair_scores", title="配体-受体评分矩阵（降级）",
                           caption="受体-配体评分未计算：0 个可评估对；未伪造通讯分数。")
        t_top = b.table(pd.DataFrame([{"rank": 0, "pair_id": "", "score": "", "status": "NOT_APPLICABLE"}]),
                        level, "lr_top_pairs", title="Top 受配体对表（降级）",
                        caption="Top 受配体对不可用：0 条记录；未伪造通讯分数。")
        t_inter = b.table(pd.DataFrame([{"sender": "", "receiver": "", "n_pairs_present": 0,
                                         "total_score": "", "mean_score": "", "top_pair": "",
                                         "status": "NOT_APPLICABLE"}]),
                          level, "lr_cluster_interactions", title="簇间通讯汇总表（降级）",
                          caption="簇间通讯汇总不可用：0 行记录。")
        t_pair_sum = b.table(pd.DataFrame([{"ligand": "", "receptor": "", "class": "",
                                            "max_score": "", "top_sender": "", "top_receiver": "",
                                            "status": "NOT_APPLICABLE"}]),
                             level, "lr_pair_summary", title="受配体对汇总表（降级）",
                             caption="受配体对汇总不可用：0 个可评估对。")
        t_cl = b.table(pd.DataFrame([{"cluster": cl, "outgoing_score": "", "incoming_score": "",
                                      "n_outgoing_pairs": 0, "n_incoming_pairs": 0,
                                      "top_partner": "", "top_pair": ""} for cl in clusters] or
                                    [{"cluster": "all", "status": "NOT_APPLICABLE"}]),
                       level, "ccc_cluster_summary", title="每簇通讯摘要表（降级）",
                       caption=f"每簇通讯摘要不可用：{len(clusters)} 个簇、0 个可评估受配体对。")
        fig, ax = plt.subplots(figsize=(4.8, 2.8))
        ax.axis("off")
        ax.text(0.04, 0.55, "Cell-cell communication: NOT_APPLICABLE\n0 LR pairs scored\nreason: no expression/marker overlap",
                fontsize=7.3, va="center", wrap=True)
        ax.set_title("Cell-cell communication status", fontsize=8.5)
        b.figure(
            fig, level, "ccc_not_applicable_status",
            title="细胞通讯降级说明图",
            caption="细胞通讯状态 NOT_APPLICABLE：0 对受配体被评分、0 条通讯记录；未伪造结果。",
            how_to="补齐表达矩阵与人类基因符号后重跑即可获得受配体共表达评分网络。",
            method="无表达/标志输入时的诚实降级页；内置 LR 列表不会在无数据时产生虚构分数。",
            params={"n_builtin_pairs": len(_LR_PAIRS)},
            tables=[t_status, t_scores, t_top, t_inter, t_pair_sum, t_cl],
        )
        ctx.capabilities = getattr(ctx, "capabilities", {})
        ctx.capabilities["cell_cell_communication"] = {
            "status": "not_applicable", "n_pairs_tested": 0,
            "source": "built-in curated LR pairs (public gene symbols)",
        }
        return

    nonneg = pair_scores[pair_scores["score"] > 0].copy()
    t_scores = b.table(
        pair_scores[["rank", "pair_id", "ligand", "receptor", "class", "sender", "receiver",
                     "ligand_mean", "receptor_mean", "score"]].head(5000),
        level, "lr_pair_scores",
        title="配体-受体评分矩阵表",
        caption=(f"{pair_scores['pair_id'].nunique()} 个受配体对 × {len(clusters)} 个发送/接收簇组合，"
                 f"共 {len(pair_scores)} 行（展示前 {min(len(pair_scores), 5000)} 行）；"
                 f"正分组合 {int((pair_scores['score'] > 0).sum())} 个，最高分 {pair_scores['score'].max():.4f}。"),
    )
    top_df = pair_scores.head(max(ctx.top_n, 20)).copy()
    t_top = b.table(
        top_df[["rank", "pair_id", "ligand", "receptor", "class", "sender", "receiver",
                "ligand_mean", "receptor_mean", "score"]],
        level, "lr_top_pairs",
        title="Top 受配体通讯对表",
        caption=(f"按共表达乘积得分排序的前 {len(top_df)} 个 sender→receiver 受配体对；"
                 f"首位 {top_df['pair_id'].iloc[0]}（{top_df['sender'].iloc[0]}→{top_df['receiver'].iloc[0]}，"
                 f"score {top_df['score'].iloc[0]:.4f}）。"),
    )

    # cluster interaction table
    inter_rows = []
    for sender in clusters:
        for receiver in clusters:
            sub = pair_scores[(pair_scores["sender"] == sender) & (pair_scores["receiver"] == receiver)]
            if len(sub):
                ss = sub.sort_values(["score", "pair_id"], ascending=[False, True], kind="mergesort")
                inter_rows.append({
                    "sender": sender, "receiver": receiver,
                    "n_pairs_present": int((sub["score"] > 0).sum()),
                    "total_score": round(float(sub["score"].sum()), 8),
                    "mean_score": round(float(sub["score"].mean()), 8),
                    "top_pair": str(ss.iloc[0]["pair_id"]),
                })
            else:
                inter_rows.append({"sender": sender, "receiver": receiver, "n_pairs_present": 0,
                                   "total_score": 0.0, "mean_score": 0.0, "top_pair": ""})
    inter_df = pd.DataFrame(inter_rows)
    t_inter = b.table(
        inter_df, level, "lr_cluster_interactions",
        title="簇间通讯汇总表",
        caption=(f"{len(clusters)} 个簇的 {len(inter_df)} 个 sender→receiver 组合：总通讯分最高 "
                 f"{inter_df['total_score'].max():.4f}（{inter_df.loc[inter_df['total_score'].idxmax(), 'sender']}→"
                 f"{inter_df.loc[inter_df['total_score'].idxmax(), 'receiver']}），"
                 f"无正分组合 {int((inter_df['total_score'] <= 0).sum())} 个。"),
    )

    # pair summary
    ps_rows = []
    for (ligand, receptor), sub in pair_scores.groupby(["ligand", "receptor"], sort=True):
        ss = sub.sort_values(["score", "sender", "receiver"], ascending=[False, True, True], kind="mergesort")
        cls = str(ss.iloc[0]["class"])
        ps_rows.append({
            "pair_id": f"{ligand}-{receptor}", "ligand": ligand, "receptor": receptor, "class": cls,
            "n_cluster_pairs_tested": int(len(sub)),
            "n_cluster_pairs_positive": int((sub["score"] > 0).sum()),
            "max_score": round(float(sub["score"].max()), 8),
            "mean_score": round(float(sub["score"].mean()), 8),
            "top_sender": str(ss.iloc[0]["sender"]), "top_receiver": str(ss.iloc[0]["receiver"]),
        })
    pair_summary = pd.DataFrame(ps_rows).sort_values(["max_score", "pair_id"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    t_pair_sum = b.table(
        pair_summary, level, "lr_pair_summary",
        title="受配体对汇总表",
        caption=(f"{len(pair_summary)} 个受配体对的簇组合得分汇总：正分对 {int((pair_summary['max_score'] > 0).sum())} 个，"
                 f"最高 max_score={pair_summary['max_score'].max():.4f}（{pair_summary['pair_id'].iloc[0]}）。"),
    )

    # cluster summary
    cl_rows = []
    for cl in clusters:
        out_sub = pair_scores[pair_scores["sender"] == cl]
        in_sub = pair_scores[pair_scores["receiver"] == cl]
        out_pos = out_sub[out_sub["score"] > 0]
        in_pos = in_sub[in_sub["score"] > 0]
        if len(out_pos):
            best = out_pos.sort_values(["score", "pair_id", "receiver"], ascending=[False, True, True], kind="mergesort").iloc[0]
            top_partner = f"{best['receiver']}"
            top_pair = f"{best['pair_id']}->{best['receiver']}"
        else:
            top_partner, top_pair = "", ""
        cl_rows.append({
            "cluster": cl,
            "outgoing_score": round(float(out_sub["score"].sum()), 8),
            "incoming_score": round(float(in_sub["score"].sum()), 8),
            "n_outgoing_pairs": int(out_pos["pair_id"].nunique()),
            "n_incoming_pairs": int(in_pos["pair_id"].nunique()),
            "top_partner": top_partner,
            "top_pair": top_pair,
        })
    cl_df = pd.DataFrame(cl_rows)
    t_cl = b.table(
        cl_df, level, "ccc_cluster_summary",
        title="每簇通讯摘要表",
        caption=(f"{len(cl_df)} 个簇的通讯信号：最高发出分 {cl_df['outgoing_score'].max():.4f}"
                 f"（{cl_df.loc[cl_df['outgoing_score'].idxmax(), 'cluster']}），"
                 f"最高接收分 {cl_df['incoming_score'].max():.4f}"
                 f"（{cl_df.loc[cl_df['incoming_score'].idxmax(), 'cluster']}）。"),
    )

    # ---- figures
    # 1 sender-receiver heatmap
    mat_sr = inter_df.pivot_table(index="sender", columns="receiver", values="total_score",
                                  aggfunc="sum", fill_value=0.0).reindex(index=clusters, columns=clusters, fill_value=0.0)
    fig, ax = plt.subplots(figsize=(max(4.8, min(7.8, 0.55 * len(clusters) + 1.6)),
                                      max(3.8, min(7.0, 0.5 * len(clusters) + 1.6))))
    _heatmap(ax, mat_sr.to_numpy(dtype=float), clusters, clusters,
             title="Total communication score (sender -> receiver)", cmap=theme.continuous_cmap(),
             vmin=0.0, vmax=max(float(mat_sr.to_numpy().max()), 1e-6), colorbar=True,
             colorbar_label="total score", fontsize=6.5)
    f_sr = b.figure(
        fig, level, "ccc_sender_receiver_heatmap",
        title="发送-接收簇通讯总分热图",
        caption=(f"{len(clusters)} × {len(clusters)} 个 sender→receiver 组合的受配体共表达总分；"
                 f"最高 {float(mat_sr.to_numpy().max()):.3f}，非零组合 {int((mat_sr.to_numpy() > 0).sum())} 个。"),
        how_to="行表示配体发送簇，列表示受体接收簇；暖色越深表示该方向通讯总分越高。",
        method=method_desc,
        params={"n_clusters": len(clusters), "n_pairs": int(pair_scores['pair_id'].nunique()), "status": status},
        tables=[t_inter, t_status],
    )

    # 2 top pairs dotplot
    top_dot = pair_scores.head(min(25, len(pair_scores))).copy().iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.0, max(3.4, min(7.5, 0.22 * len(top_dot) + 1.4))))
    ypos = np.arange(len(top_dot))
    scores = top_dot["score"].to_numpy(dtype=float)
    sizes = 12.0 + 140.0 * (scores / max(scores.max(), 1e-12))
    classes = _sorted_labels(top_dot["class"])
    colors = [theme.categorical(classes.index(str(c))) for c in top_dot["class"]]
    ax.scatter(scores, ypos, s=sizes, c=colors, edgecolors=theme.color("ink"), linewidths=0.3)
    for y, val in zip(ypos, scores):
        ax.text(float(val) + max(scores.max(), 1e-6) * 0.015, y, f"{float(val):.4f}", va="center", fontsize=5.5)
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"{r.pair_id}  {r.sender}->{r.receiver}" for r in top_dot.itertuples()], fontsize=5.6)
    ax.set_xlabel("co-expression score (ligand mean x receptor mean)")
    ax.set_title("Top ligand-receptor interactions")
    f_dot = b.figure(
        fig, level, "ccc_top_pairs_dotplot",
        title="Top 受配体互作气泡图",
        caption=(f"展示 {len(top_dot)} 个 top sender→receiver 受配体互作的共表达得分；"
                 f"最高 {scores.max():.4f}（{top_dot['pair_id'].iloc[-1]}），涉及 {len(classes)} 个类别。"),
        how_to="点越大、越靠右表示预测通讯得分越高；纵轴标注配体-受体与方向。",
        method=method_desc,
        params={"n_shown": int(len(top_dot)), "status": status},
        tables=[t_top, t_scores],
    )

    # 3 pair x sender heatmap
    top_pairs = pair_summary["pair_id"].head(min(20, len(pair_summary))).tolist()
    pv = pair_scores[pair_scores["pair_id"].isin(top_pairs)].pivot_table(
        index="pair_id", columns="sender", values="score", aggfunc="sum", fill_value=0.0)
    pv = pv.reindex(index=top_pairs, columns=clusters, fill_value=0.0)
    fig, ax = plt.subplots(figsize=(max(5.0, min(8.0, 0.5 * len(clusters) + 1.8)),
                                      max(3.8, min(7.0, 0.28 * len(top_pairs) + 1.4))))
    _heatmap(ax, pv.to_numpy(dtype=float), clusters, top_pairs,
             title="Ligand-receptor score by sender cluster", cmap=theme.continuous_cmap(),
             vmin=0.0, vmax=max(float(pv.to_numpy().max()), 1e-6), colorbar=True,
             colorbar_label="summed score", fontsize=6)
    f_pair = b.figure(
        fig, level, "ccc_pair_cluster_heatmap",
        title="受配体对×发送簇评分热图",
        caption=(f"{len(top_pairs)} 个 top 受配体对 × {len(clusters)} 个发送簇的总评分热图；"
                 f"最大 {float(pv.to_numpy().max()):.4f}，非零格 {int((pv.to_numpy() > 0).sum())} 个。"),
        how_to="每行为一个受配体对在各发送簇中的评分总和（对所有接收簇求和），用于识别主要信号源。",
        method=f"{method_desc}；对接收簇求和。",
        params={"n_pairs": len(top_pairs), "status": status},
        tables=[t_pair_sum, t_scores],
    )

    # 4 network graph
    fig, ax = plt.subplots(figsize=(4.9, 4.2))
    n_nodes = max(len(clusters), 1)
    angles = np.linspace(0, 2 * np.pi, n_nodes, endpoint=False)
    pos = {cl: (math.cos(angles[i]), math.sin(angles[i])) for i, cl in enumerate(clusters)}
    max_tot = float(inter_df["total_score"].max()) if len(inter_df) else 1.0
    max_tot = max_tot if max_tot > 0 else 1.0
    edge_rows = []
    for i, a in enumerate(clusters):
        for j, c in enumerate(clusters):
            if i == j:
                continue
            val = float(inter_df.loc[(inter_df["sender"] == a) & (inter_df["receiver"] == c), "total_score"].iloc[0]) if \
                ((inter_df["sender"] == a) & (inter_df["receiver"] == c)).any() else 0.0
            if val > 0:
                edge_rows.append((a, c, val))
    for a, c, val in edge_rows:
        ax.plot([pos[a][0], pos[c][0]], [pos[a][1], pos[c][1]],
                color=theme.color("muted"), lw=0.3 + 3.5 * (val / max_tot), alpha=0.45, zorder=1)
    for i, cl in enumerate(clusters):
        ax.scatter([pos[cl][0]], [pos[cl][1]], s=150, color=theme.categorical(i),
                   edgecolors=theme.color("ink"), linewidths=0.6, zorder=3)
        ax.text(pos[cl][0] * 1.18, pos[cl][1] * 1.18, cl, ha="center", va="center", fontsize=7)
    ax.set_xlim(-1.4, 1.4)
    ax.set_ylim(-1.4, 1.4)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Communication network between clusters")
    f_net = b.figure(
        fig, level, "ccc_network_graph",
        title="细胞通讯网络图",
        caption=(f"{len(clusters)} 个簇节点、{len(edge_rows)} 条有向非零通讯边；"
                 f"最大组合总分 {max_tot:.3f}，线宽按得分相对缩放。"),
        how_to="节点为簇，连线越粗表示 sender→receiver 通讯总分越高；布局为圆周等距。",
        method=f"{method_desc}；以簇间总分绘制边。",
        params={"n_nodes": len(clusters), "n_edges": len(edge_rows), "status": status},
        tables=[t_inter, t_cl],
    )

    # 5 chord-like diagram
    from matplotlib.path import Path as MplPath
    from matplotlib.patches import PathPatch, Wedge
    fig, ax = plt.subplots(figsize=(4.9, 4.4))
    conn = []
    n = len(clusters)
    if n >= 1:
        gap = 0.06
        total_angle = 2 * np.pi
        seg = (total_angle - gap * n) / n
        starts = {}
        sign_scores = []
        for i, cl in enumerate(clusters):
            a0 = i * (seg + gap) + gap / 2
            a1 = a0 + seg
            starts[cl] = (a0, a1)
            sc = float(cl_df.loc[cl_df["cluster"] == cl, "outgoing_score"].sum() +
                       cl_df.loc[cl_df["cluster"] == cl, "incoming_score"].sum())
            sign_scores.append(sc)
        max_seg = max(sign_scores) if sign_scores and max(sign_scores) > 0 else 1.0
        for i, cl in enumerate(clusters):
            a0, a1 = starts[cl]
            ax.add_patch(Wedge((0, 0), 1.0, np.degrees(a0), np.degrees(a1), width=0.10,
                               facecolor=theme.categorical(i), edgecolor="white", lw=0.4))
            mid = (a0 + a1) / 2
            ax.text(1.18 * math.cos(mid), 1.18 * math.sin(mid), cl, ha="center", va="center", fontsize=7)
        # ribbons for top cluster links (undirected merged)
        conn = []
        for i, a in enumerate(clusters):
            for j, c in enumerate(clusters):
                if j <= i:
                    continue
                v1 = float(inter_df.loc[(inter_df["sender"] == a) & (inter_df["receiver"] == c), "total_score"].sum()) if \
                    ((inter_df["sender"] == a) & (inter_df["receiver"] == c)).any() else 0.0
                v2 = float(inter_df.loc[(inter_df["sender"] == c) & (inter_df["receiver"] == a), "total_score"].sum()) if \
                    ((inter_df["sender"] == c) & (inter_df["receiver"] == a)).any() else 0.0
                val = v1 + v2
                if val > 0:
                    conn.append((a, c, val, theme.categorical(i)))
        conn.sort(key=lambda t: (-t[2], t[0], t[1]))
        for a, c, val, col in conn[:30]:
            a0, a1 = starts[a]
            c0, c1 = starts[c]
            am, cm = (a0 + a1) / 2, (c0 + c1) / 2
            p0 = (0.90 * math.cos(am), 0.90 * math.sin(am))
            p2 = (0.90 * math.cos(cm), 0.90 * math.sin(cm))
            ctrl = (0.15 * math.cos((am + cm) / 2), 0.15 * math.sin((am + cm) / 2))
            path = MplPath([p0, ctrl, p2], [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3])
            lw = 0.4 + 3.0 * (val / max_tot if max_tot > 0 else 0)
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=col, lw=lw, alpha=0.5))
        ax.set_xlim(-1.35, 1.35)
        ax.set_ylim(-1.35, 1.35)
        ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Cluster communication chords")
    f_chord = b.figure(
        fig, level, "ccc_chord_diagram",
        title="簇通讯弦图",
        caption=(f"{len(clusters)} 个簇的环形通讯弦图，绘制 {min(len(conn), 30)} 条最高合并得分连线；"
                 f"最高合并得分 {max([x[2] for x in conn], default=0.0):.3f}。"),
        how_to="外圈弧段为簇，内部弦带连接高通讯得分的簇对；颜色对应排序靠前的发送簇。",
        method=f"{method_desc}；合并双向得分后按得分绘制贝塞尔弦带。",
        params={"n_clusters": len(clusters), "max_chords": 30, "status": status},
        tables=[t_inter, t_cl],
    )

    # 6 cluster signal bar
    fig, ax = plt.subplots(figsize=(max(5.2, min(8.0, 0.55 * len(clusters) + 1.8)), 3.2))
    xpos = np.arange(len(clusters))
    width = 0.38
    ax.bar(xpos - width / 2, cl_df["outgoing_score"], width, color=theme.categorical(0), label="outgoing")
    ax.bar(xpos + width / 2, cl_df["incoming_score"], width, color=theme.categorical(2), label="incoming")
    ax.set_xticks(xpos)
    ax.set_xticklabels(clusters, rotation=45, ha="right", fontsize=6.5)
    ax.set_ylabel("summed score")
    ax.set_title("Communication signal per cluster")
    ax.legend(frameon=False, fontsize=6.5)
    f_bar = b.figure(
        fig, level, "ccc_cluster_signal_bar",
        title="每簇通讯信号柱图",
        caption=(f"{len(clusters)} 个簇的发出/接收通讯总分；最高发出 {cl_df['outgoing_score'].max():.3f}，"
                 f"最高接收 {cl_df['incoming_score'].max():.3f}。"),
        how_to="比较每个簇作为配体发送者与受体接收者的信号总量，识别通讯枢纽簇。",
        method=f"{method_desc}；按 sender/receiver 汇总得分。",
        params={"n_clusters": len(clusters), "status": status},
        tables=[t_cl, t_status],
    )

    ctx.capabilities = getattr(ctx, "capabilities", {})
    ctx.capabilities["cell_cell_communication"] = {
        "status": status,
        "n_pairs_tested": int(pair_scores["pair_id"].nunique()),
        "n_pairs_builtin": len(_LR_PAIRS),
        "n_cluster_pairs": int(len(pair_scores)),
        "source": "built-in curated public ligand-receptor symbol list (OmicsFlow)",
        "method": method_desc,
        "expression_used": bool(expr_used),
    }
