"""Deep metabolomics delivery (V2 Epic D): QC, annotation, multivariate, differential,
trend/stage, correlation/network, co-expression modules, ROC and pathway/GSEA layers.

The entry point :func:`run_metabolomics_deep` extends an existing metabolomics delivery
package (base files are never modified) with analysis families aligned to the NovoGene /
Majorbio metabolomics module tree:

* ``1.QC/deep`` — preprocessing/QC diagnostics, outlier samples;
* ``3.Quant/deep`` — before/after preprocessing summaries and metabolite annotation;
* ``4.Differential/deep`` — PCA, PLS-DA, OPLS-DA (true predictive + orthogonal components),
  differential statistics, volcano/VIP/heatmap/dendrogram and per-metabolite figures;
* ``5.Enrichment/deep`` — hypergeometric pathway enrichment, preranked GSEA, KEGG status;
* ``9.Advanced/metabolomics`` — K-means trends, stage-specific metabolites, correlation /
  chord / network, WGCNA-style metabolite co-expression modules, ROC and summary.

Everything is offline and deterministic: fixed seeds, sorted iterations, cleared PDF
metadata, relative POSIX paths in the manifest.  Figures use the canonical
``omicsflow_plate`` theme, English in-figure text and Chinese captions built from the
numbers written to the TSV tables.  Missing inputs (QC samples, injection order,
annotations, pathways, stage metadata) are reported honestly as ``NOT_APPLICABLE`` with
explained degradation instead of being fabricated.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import tempfile
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, fcluster, leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.cluster import KMeans
from sklearn.cross_decomposition import PLSRegression
from sklearn.feature_selection import f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    auc,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
    silhouette_samples,
    silhouette_score,
)
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from . import theme
from .metabolomics import (
    MetabolomicsError,
    _qc_mask,
    benjamini_hochberg,
    filter_missing,
    impute_matrix,
    linear_models,
    load_metabolites,
    load_observations,
    normalize_and_transform,
    pathway_enrichment,
    qc_metrics,
)

FAMILY = "metabolomics_deep"
SCHEMA = "omicsflow.metabolomics_deep/1"
LEVEL_QC = "1.QC/deep"
LEVEL_QUANT = "3.Quant/deep"
LEVEL_DIFF = "4.Differential/deep"
LEVEL_ENRICH = "5.Enrichment/deep"
LEVEL_ADV = "9.Advanced/metabolomics"
OUTPUT_LEVELS = (LEVEL_QC, LEVEL_QUANT, LEVEL_DIFF, LEVEL_ENRICH, LEVEL_ADV)
MANIFEST_REL = Path("0.SupFile") / "metabolomics_deep_manifest.json"
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}
FIGURE_EXTS = {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
TABLE_EXTS = {".tsv", ".csv", ".xls", ".xlsx"}
ALPHA_DEFAULT = 0.05
SEED_DEFAULT = 123
N_PERMUTATIONS = 200
N_GSEA_PERMUTATIONS = 200
N_BOOTSTRAP_AUC = 200
MAX_MISSING_DEFAULT = 0.5
HIGH_CV_PCT = 30.0
NETWORK_RHO_THRESHOLD = 0.50
NETWORK_Q_THRESHOLD = 0.05
STAGE_COLUMN_CANDIDATES = (
    "time", "timepoint", "time_point", "time_point_index", "stage", "phase",
    "day", "week", "age", "visit", "hour", "hours", "treatment_time",
)
INJECTION_COLUMN_CANDIDATES = (
    "injection_order", "injection", "injection_time", "run_order", "order",
)
ANNOTATION_COLUMN_ALIASES = {
    "class": "class", "category": "class", "superclass": "class", "metabolite_class": "class",
    "subclass": "subclass", "sub_class": "subclass",
    "pathway": "pathway", "pathway_name": "pathway", "pathway_id": "pathway_id",
}
_GROUP_PALETTE_CACHE: dict[str, str] = {}
_RC_CACHE: dict[str, Any] | None = None


# --------------------------------------------------------------------------- helpers


@contextmanager
def _plate():
    """Yield matplotlib pyplot with the canonical theme applied inside a fixed rc context."""
    global _RC_CACHE
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if _RC_CACHE is None:
        with plt.rc_context():
            theme.apply_rcparams(plt)
            plt.rcParams["axes.unicode_minus"] = False
            _RC_CACHE = dict(plt.rcParams)
    with plt.rc_context(_RC_CACHE):
        yield plt


def _r(value: Any, digits: int = 6) -> float | None:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(x):
        return None
    return round(x, digits)


def _fmt(value: Any, digits: int = 3) -> str:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return "NA"
    if not np.isfinite(x):
        return "NA"
    if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e4):
        return f"{x:.{max(1, digits - 1)}e}"
    return f"{x:.{digits}f}"


def _safe_token(text: Any, maxlen: int = 48) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    if not token:
        token = "item"
    if len(token) > maxlen:
        token = token[:maxlen].rstrip("._-")
    return token


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float):
        return None if (math.isnan(value) or math.isinf(value)) else value
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, Path):
        return value.as_posix()
    return value


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def _sanitize_message(text: str, package: Path, extra_paths: list[Path] | None = None) -> str:
    msg = str(text)
    candidates = [package] + list(extra_paths or [])
    for path in candidates:
        try:
            raw = str(Path(path).resolve())
            if raw:
                msg = msg.replace(raw, "<path>")
            msg = msg.replace(str(path), "<path>")
        except Exception:  # noqa: BLE001
            continue
    msg = re.sub(r"/[^\s\"',;:]+", "<path>", msg)
    return msg


def _bh(pvalues: Any) -> np.ndarray:
    vals = np.asarray(pvalues, dtype=float)
    if vals.size == 0:
        return vals.copy()
    try:
        return benjamini_hochberg(vals)
    except Exception:  # noqa: BLE001
        out = np.full(vals.shape, np.nan, dtype=float)
        mask = np.isfinite(vals)
        m = int(mask.sum())
        if m == 0:
            return out
        v = vals[mask]
        order = np.argsort(v, kind="mergesort")
        ranked = v[order] * m / np.arange(1, m + 1, dtype=float)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        tmp = np.empty(m, dtype=float)
        tmp[order] = np.clip(ranked, 0.0, 1.0)
        out[mask] = tmp
        return out


def _sanitize_frame(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_float_dtype(out[col]):
            vals = out[col].astype(float).replace([np.inf, -np.inf], np.nan)
            out[col] = vals
        elif pd.api.types.is_object_dtype(out[col]):
            out[col] = out[col].map(lambda v: None if (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else v)
    return out


def _status_table(status: str, reason: str, **extra: Any) -> pd.DataFrame:
    row = {"status": status, "reason": reason}
    row.update(extra)
    return pd.DataFrame([row])


def _jsonable_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable_safe(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float):
        return None if (math.isnan(value) or math.isinf(value)) else value
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, np.ndarray):
        return _jsonable_safe(value.tolist())
    return value


class _Builder:
    """Collects figures/tables, writes them under the package and records manifest entries."""

    def __init__(self, package: Path, plt: Any):
        self.package = Path(package)
        self.plt = plt
        self.figures: list[dict[str, Any]] = []
        self.tables: list[dict[str, Any]] = []
        self._figure_ids: set[str] = set()
        self._table_ids: set[str] = set()

    @staticmethod
    def _prefix(level: str) -> str:
        return level.replace("/", ".")

    def save_figure(self, fig, level: str, name: str, *, title: str, caption: str,
                    how_to: str, method: str, params: dict | None = None) -> str:
        fid = f"{self._prefix(level)}.{name}"
        if fid in self._figure_ids:
            raise ValueError(f"duplicate figure id: {fid}")
        self._figure_ids.add(fid)
        base = self.package / level / "figures" / name
        base.parent.mkdir(parents=True, exist_ok=True)
        try:
            fig.tight_layout()
        except Exception:  # noqa: BLE001
            pass
        png = base.parent / f"{name}.png"
        pdf = base.parent / f"{name}.pdf"
        dpi = int(theme.figure_spec()["dpi"])
        fig.savefig(png, dpi=dpi, facecolor="white")
        fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
        self.plt.close(fig)
        self.figures.append({
            "id": fid, "title": title, "caption": caption, "how_to": how_to,
            "png": png.relative_to(self.package).as_posix(),
            "pdf": pdf.relative_to(self.package).as_posix(),
            "method": method, "params": _jsonable_safe(params or {}),
        })
        return png.relative_to(self.package).as_posix()

    def write_table(self, df: pd.DataFrame, level: str, name: str, *, title: str,
                    caption: str, digits: int | None = None) -> str:
        tid = f"{self._prefix(level)}.tables.{name}"
        if tid in self._table_ids:
            raise ValueError(f"duplicate table id: {tid}")
        self._table_ids.add(tid)
        if df is None:
            df = _status_table("NOT_APPLICABLE", "no data")
        if len(df) == 0:
            raise ValueError(f"refusing to write empty table: {tid}")
        frame = _sanitize_frame(df.copy())
        if digits is not None:
            for col in frame.columns:
                if pd.api.types.is_float_dtype(frame[col]):
                    frame[col] = frame[col].astype(float).round(digits)
        path = self.package / level / "tables" / f"{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n")
        with open(path, encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
        columns = [c for c in header if c != ""]
        self.tables.append({
            "id": tid, "path": path.relative_to(self.package).as_posix(),
            "title": title, "caption": caption, "rows": int(len(frame)),
            "columns": columns,
        })
        return path.relative_to(self.package).as_posix()


def _group_color_map(levels: list[str]) -> dict[str, str]:
    palette = theme.categorical_palette()
    return {str(level): palette[i % len(palette)] for i, level in enumerate(levels)}


def _confidence_ellipse(ax, x: np.ndarray, y: np.ndarray, color: str, n_std_chi2: float = 5.991) -> None:
    from matplotlib.patches import Ellipse

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 3 or y.size < 3:
        return
    if np.std(x) < 1e-12 and np.std(y) < 1e-12:
        return
    cov = np.cov(np.vstack([x, y]))
    if not np.all(np.isfinite(cov)):
        return
    vals, vecs = np.linalg.eigh(cov)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    vals = np.clip(vals, 0.0, None)
    if vals[0] <= 1e-12:
        return
    angle = float(np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0])))
    width, height = 2.0 * np.sqrt(vals[0] * n_std_chi2), 2.0 * np.sqrt(vals[1] * n_std_chi2)
    ax.add_patch(Ellipse((float(np.mean(x)), float(np.mean(y))), width, height, angle=angle,
                         facecolor="none", edgecolor=color, lw=1.2, alpha=0.9))


def _jitter(n: int, seed: int, scale: float = 0.06) -> np.ndarray:
    rng = np.random.default_rng(int(seed))
    return rng.uniform(-scale, scale, size=int(n))


def _natural_key(text: Any) -> list[Any]:
    parts = re.split(r"(\d+(?:\.\d+)?)", str(text))
    key: list[Any] = []
    for part in parts:
        if part == "":
            continue
        try:
            key.append((0, float(part)))
        except ValueError:
            key.append((1, part.lower()))
    return key


def _ordered_levels(values: pd.Series) -> list[str]:
    vals = [str(v) for v in values.dropna().astype(str).tolist()]
    uniq = list(dict.fromkeys(vals))
    try:
        numeric = [float(v) for v in uniq]
        return [v for _, v in sorted(zip(numeric, uniq), key=lambda t: (t[0], t[1]))]
    except (TypeError, ValueError):
        return sorted(uniq, key=_natural_key)


def _fmt_group_counts(series: pd.Series) -> str:
    counts = series.astype(str).value_counts()
    levels = list(dict.fromkeys(series.astype(str).tolist()))
    return ", ".join(f"{g}=n{int(counts.get(g, 0))}" for g in levels)


# --------------------------------------------------------------------------- loading / context


def _load_table_with_annotations(table: Path) -> tuple[pd.DataFrame, dict[str, pd.Series]]:
    """Load quantitative table, extracting optional class/pathway columns from the input."""
    path = Path(table)
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            header = next(csv.reader(handle, delimiter="," if path.suffix.lower() == ".csv" else "\t"), [])
    except (OSError, UnicodeDecodeError) as exc:
        raise MetabolomicsError(f"定量表读取失败：{exc}", code="E_META_TABLE") from exc
    meta_cols: list[str] = []
    for name in header[1:]:
        key = name.strip().lower()
        if key in ANNOTATION_COLUMN_ALIASES:
            meta_cols.append(name)
    if not meta_cols:
        return load_metabolites(path), {}
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    try:
        df = pd.read_csv(path, sep=sep, dtype=str)
    except Exception as exc:  # noqa: BLE001
        raise MetabolomicsError(f"定量表读取失败：{exc}", code="E_META_TABLE") from exc
    first = df.columns[0]
    feature_ids = df[first].astype(str)
    extracted: dict[str, pd.Series] = {}
    for col in meta_cols:
        canonical = ANNOTATION_COLUMN_ALIASES[col.strip().lower()]
        if canonical in extracted:
            continue
        series = df[col].fillna("").astype(str).replace({"nan": "", "NA": ""})
        series.index = feature_ids
        extracted[canonical] = series
    keep_cols = [c for c in df.columns if c not in meta_cols]
    with tempfile.TemporaryDirectory(prefix="omicsflow_meta_") as tmp:
        clean_path = Path(tmp) / ("table_clean.csv" if sep == "," else "table_clean.tsv")
        df.loc[:, keep_cols].to_csv(clean_path, sep=sep, index=False)
        raw = load_metabolites(clean_path)
    return raw, extracted


def _load_annotation_file(path: Path | None) -> tuple[pd.DataFrame | None, dict[str, str], str]:
    if path is None:
        return None, {}, "no_annotation_input"
    p = Path(path)
    if not p.is_file():
        return None, {}, f"annotation_file_missing:{p.name}"
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    try:
        df = pd.read_csv(p, sep=sep, dtype=str)
    except Exception as exc:  # noqa: BLE001
        return None, {}, f"annotation_file_unreadable:{type(exc).__name__}"
    if df.shape[1] < 2:
        return None, {}, "annotation_file_needs_feature_id_plus_annotation_columns"
    first = df.columns[0]
    if first.strip().lower() not in {"feature_id", "feature", "metabolite", "metabolite_id", "id"}:
        df = df.rename(columns={first: "feature_id"})
    else:
        df = df.rename(columns={first: "feature_id"})
    df["feature_id"] = df["feature_id"].astype(str)
    mapping: dict[str, str] = {}
    for col in df.columns[1:]:
        canonical = ANNOTATION_COLUMN_ALIASES.get(col.strip().lower())
        if canonical and canonical not in mapping:
            mapping[col] = canonical
    if not mapping:
        return None, {}, "annotation_file_has_no_recognized_annotation_column"
    out = df[["feature_id"] + list(mapping)].rename(columns=mapping)
    out = out.drop_duplicates("feature_id").set_index("feature_id")
    return out, mapping, f"file:{p.name}"


def _prepare_annotation(annotation_path: Path | None, table_annotations: dict[str, pd.Series],
                        feature_ids: list[str]) -> dict[str, Any]:
    file_df, file_mapping, source = _load_annotation_file(annotation_path)
    frames: list[pd.DataFrame] = []
    if file_df is not None and len(file_df):
        frames.append(file_df)
    if table_annotations:
        table_df = pd.DataFrame(table_annotations)
        table_df.index = table_df.index.astype(str)
        frames.append(table_df)
        if not source.startswith("file:"):
            source = "input_table_columns"
        else:
            source = source + "+input_table_columns"
    if not frames:
        return {
            "available": False, "source": source, "required_columns": "feature_id, class "
            "(optional: subclass, pathway, pathway_id, pathway_name)",
            "accepted_inputs": "--annotations TSV/CSV or class/pathway columns in the quantitative table",
            "class": None, "subclass": None, "pathway": None, "pathway_id": None,
            "n_annotated_class": 0, "n_annotated_pathway": 0, "coverage_class_pct": 0.0,
            "coverage_any_pct": 0.0, "n_features": len(feature_ids),
            "reason": "未提供注释文件且定量表不含 class/pathway 列；不推断化学类别（NOT_APPLICABLE）",
        }
    merged = pd.concat(frames, axis=1)
    merged = merged.loc[:, ~merged.columns.duplicated()]
    idx = pd.Index([str(f) for f in feature_ids], name="feature_id")
    result: dict[str, Any] = {
        "available": True, "source": source, "n_features": len(feature_ids),
        "required_columns": "feature_id, class (optional: subclass, pathway, pathway_id, pathway_name)",
        "accepted_inputs": "--annotations TSV/CSV or class/pathway columns in the quantitative table",
    }
    for canonical in ("class", "subclass", "pathway", "pathway_id"):
        if canonical in merged.columns:
            vals = merged[canonical].reindex(idx).fillna("").astype(str).str.strip()
            vals = vals.replace({"nan": "", "NA": "", "None": ""})
            result[canonical] = vals
        else:
            result[canonical] = None
    def _present(series: pd.Series | None) -> int:
        if series is None:
            return 0
        return int((series != "").sum())
    n_cls = _present(result.get("class"))
    n_path = _present(result.get("pathway"))
    result["n_annotated_class"] = n_cls
    result["n_annotated_pathway"] = n_path
    result["coverage_class_pct"] = round(n_cls / max(len(feature_ids), 1) * 100.0, 4)
    class_series = result.get("class")
    pathway_series = result.get("pathway")
    if class_series is None:
        class_series = pd.Series("", index=idx, dtype=str)
    if pathway_series is None:
        pathway_series = pd.Series("", index=idx, dtype=str)
    any_present = (class_series != "") | (pathway_series != "")
    result["coverage_any_pct"] = round(float(any_present.sum()) / max(len(feature_ids), 1) * 100.0, 4)
    result["reason"] = ""
    if result.get("class") is None and result.get("pathway") is None:
        result["available"] = False
        result["reason"] = "注释文件缺少可识别的 class/pathway 列；NOT_APPLICABLE"
    return result


def _load_pathways_file(path: Path | None) -> tuple[pd.DataFrame | None, str]:
    if path is None:
        return None, "no_pathways_input"
    p = Path(path)
    if not p.is_file():
        return None, f"pathways_file_missing:{p.name}"
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    try:
        df = pd.read_csv(p, sep=sep, dtype=str)
    except Exception as exc:  # noqa: BLE001
        return None, f"pathways_file_unreadable:{type(exc).__name__}"
    required = {"feature_id", "pathway_id", "pathway_name"}
    if not required.issubset(set(df.columns)):
        return None, "pathways_file_missing_required_columns:feature_id,pathway_id,pathway_name"
    df = df.dropna(subset=["feature_id", "pathway_id"]).copy()
    df["feature_id"] = df["feature_id"].astype(str)
    df["pathway_id"] = df["pathway_id"].astype(str)
    df["pathway_name"] = df["pathway_name"].fillna(df["pathway_id"]).astype(str)
    if len(df) == 0:
        return None, "pathways_file_empty"
    return df, f"file:{p.name}"


def _find_optional_column(columns: list[str], candidates: tuple[str, ...]) -> str | None:
    lower = {c.lower(): c for c in columns}
    for cand in candidates:
        if cand in lower:
            return lower[cand]
    return None


def _find_stage_column(columns: list[str], meta: pd.DataFrame, samples: list[str] | None = None,
                       group_col: str | None = None) -> str | None:
    lower = {c.lower(): c for c in columns}
    order = list(STAGE_COLUMN_CANDIDATES)
    chosen: str | None = None
    for cand in order:
        if cand in lower:
            chosen = lower[cand]
            break
    if chosen is None:
        for c in columns:
            lc = c.lower()
            if c == group_col or lc in {"sample", "sample_type", "type", "group"}:
                continue
            if re.search(r"(^|[_-])(time|timepoint|stage|phase|day|week|visit|hour)($|[_-])", lc) or lc.endswith("_time"):
                chosen = c
                break
    if chosen is None:
        return None
    if samples is not None and chosen in meta.columns:
        sub = meta.loc[[s for s in samples if s in meta.index], chosen].astype(str)
        if sub.nunique(dropna=True) < 2:
            return None
    return chosen


def _pca_fit(processed: pd.DataFrame, samples: list[str], groups: pd.Series) -> dict[str, Any] | None:
    if len(samples) < 2 or processed.shape[0] < 1:
        return None
    X = processed[samples].T.to_numpy(dtype=float)  # samples x features
    n, p = X.shape
    if n < 2 or p < 1:
        return None
    if not np.all(np.isfinite(X)):
        X = np.nan_to_num(X, nan=float(np.nanmedian(X)) if np.isfinite(np.nanmedian(X)) else 0.0)
    mean = X.mean(axis=0)
    std = X.std(axis=0, ddof=0)
    safe_std = np.where((std > 1e-12) & np.isfinite(std), std, 1.0)
    Xs = (X - mean) / safe_std
    Xs = Xs - Xs.mean(axis=0)
    try:
        u, s, vt = np.linalg.svd(Xs, full_matrices=False)
    except np.linalg.LinAlgError:
        return None
    # deterministic sign: largest absolute loading in each component is positive
    for i in range(min(len(s), vt.shape[0])):
        idx = int(np.argmax(np.abs(vt[i])))
        if vt[i, idx] < 0:
            vt[i] = -vt[i]
            u[:, i] = -u[:, i]
    k = min(int(p), int(n - 1), 5)
    k = max(k, 1)
    comps = vt[:k].T  # p x k unit eigenvectors
    scores = Xs @ comps  # n x k equals u*s
    eig = (s[:k] ** 2) / max(n - 1, 1)
    total = float(np.sum(s ** 2))
    var = (s[:k] ** 2) / total if total > 0 else np.zeros(k)
    loadings = comps * s[:k] / math.sqrt(max(n - 1, 1))
    pc_names = [f"PC{i + 1}" for i in range(k)]
    scores_df = pd.DataFrame(scores, columns=pc_names)
    scores_df.insert(0, "sample", samples)
    scores_df.insert(1, "group", [str(groups.loc[s]) if s in groups.index else "" for s in samples])
    loadings_df = pd.DataFrame(loadings, index=[str(f) for f in processed.index], columns=pc_names)
    variance_df = pd.DataFrame({
        "component": pc_names,
        "eigenvalue": eig,
        "variance_explained": var * 100.0,
        "cumulative": np.cumsum(var) * 100.0,
    })
    # outlier diagnostics on the first min(3, k) PCs
    ko = min(3, k)
    score_o = scores[:, :ko]
    if ko == 1:
        d2 = (score_o[:, 0] / max(float(np.std(score_o[:, 0], ddof=1)), 1e-12)) ** 2
    else:
        cov = np.cov(score_o.T)
        try:
            inv = np.linalg.inv(cov + np.eye(ko) * 1e-8)
        except np.linalg.LinAlgError:
            inv = np.linalg.pinv(cov + np.eye(ko) * 1e-8)
        d2 = np.einsum("ij,jk,ik->i", score_o, inv, score_o)
    d2 = np.clip(np.nan_to_num(d2, nan=0.0), 0.0, None)
    dist = np.sqrt(d2)
    threshold = float(stats.chi2.ppf(0.975, df=ko)) if ko >= 1 else float("nan")
    outlier_flag = d2 > threshold
    outlier_df = pd.DataFrame({
        "sample": samples,
        "group": [str(groups.loc[s]) if s in groups.index else "" for s in samples],
        **{pc_names[i]: scores[:, i] for i in range(ko)},
        "mahalanobis_distance": dist,
        "chi2_threshold": threshold,
        "outlier_flag": outlier_flag,
    }).sort_values(["mahalanobis_distance", "sample"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    return {
        "scores": scores_df, "loadings": loadings_df, "variance": variance_df,
        "components": comps, "s": s[:k], "mean": mean, "std": safe_std,
        "outliers": outlier_df, "pc_names": pc_names, "n_samples": n, "n_features": p,
        "k": k, "samples": samples, "variance_ratio": var,
    }


def _prepare_context(package: Path, table: Path, observations: Path, *, group_column: str | None,
                     reference: str | None, target: str | None, annotations: Path | None,
                     pathways: Path | None, seed: int, alpha: float) -> dict[str, Any]:
    table = Path(table)
    observations = Path(observations)
    raw_all, table_annotations = _load_table_with_annotations(table)
    meta_all = load_observations(observations, group_column)
    group_col = str(meta_all.attrs.get("group_column") or group_column or "group")
    if group_col not in meta_all.columns:
        group_col = "group" if "group" in meta_all.columns else meta_all.columns[0]
    qc_series = pd.Series(_qc_mask(meta_all, group_col), index=meta_all.index)
    present = [s for s in meta_all.index if s in raw_all.columns]
    if not present:
        raise MetabolomicsError("样本表中的样本都不在定量表里", code="E_META_SAMPLES")
    missing_samples = [str(s) for s in meta_all.index if s not in raw_all.columns]
    raw = raw_all[present]
    meta = meta_all.loc[present]
    qc_series = qc_series.loc[present]

    proc_path = package / "3.Quant" / "processed_matrix.tsv"
    existing_json: dict[str, Any] = {}
    mj_path = package / "4.Differential" / "metabolomics.json"
    if mj_path.is_file():
        try:
            existing_json = json.loads(mj_path.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            existing_json = {}
    processed: pd.DataFrame | None = None
    processed_source = "recomputed:omicsflow.metabolomics pipeline (filter_missing -> knn -> pqn -> log2)"
    imp_info: dict[str, Any] = {}
    norm_info: dict[str, Any] = {}
    if proc_path.is_file():
        try:
            pdf = pd.read_csv(proc_path, sep="\t")
            first = pdf.columns[0]
            if first != "feature_id":
                pdf = pdf.rename(columns={first: "feature_id"})
            pdf["feature_id"] = pdf["feature_id"].astype(str)
            pdf = pdf.set_index("feature_id")
            cols = [s for s in meta.index if s in pdf.columns]
            if cols and len(pdf.index) > 0:
                candidate = pdf[cols].apply(pd.to_numeric, errors="coerce").astype(float)
                if candidate.notna().all().all() and candidate.shape[1] >= 1:
                    processed = candidate
                    processed_source = "reused:3.Quant/processed_matrix.tsv"
                    pre = existing_json.get("preprocessing") if isinstance(existing_json, dict) else None
                    if isinstance(pre, dict):
                        imp_info = pre.get("impute") or {}
                        norm_info = pre.get("normalization") or {}
        except Exception:  # noqa: BLE001
            processed = None
    filtered: pd.DataFrame | None = None
    dropped: list[str] = []
    try:
        filtered, dropped = filter_missing(raw, MAX_MISSING_DEFAULT)
    except Exception:  # noqa: BLE001
        filtered = raw.copy()
        dropped = []
    if processed is None:
        if filtered is None or filtered.shape[0] == 0:
            raise MetabolomicsError("过滤后没有 feature", code="E_META_EMPTY")
        imputed, imp_info = impute_matrix(filtered, method="knn", k=5)
        processed_all, norm_info = normalize_and_transform(imputed, meta, group_col, "pqn", "log2")
        cols = [s for s in meta.index if s in processed_all.columns]
        processed = processed_all[cols]
    if processed.isna().any().any():
        # keep the matrix usable without inventing values: fill residual NaN with feature median
        for feat in processed.index:
            row = processed.loc[feat]
            if row.isna().any():
                med = float(row.median()) if row.notna().any() else 0.0
                processed.loc[feat] = row.fillna(med)
    processed.index = pd.Index([str(f) for f in processed.index], name="feature_id")
    # unify feature order with raw when possible
    feature_ids = list(processed.index)

    inj_col = _find_optional_column(list(meta.columns), INJECTION_COLUMN_CANDIDATES)
    qc_df, qc_summary = None, {}
    qc_source = "computed:omicsflow.metabolomics.qc_metrics"
    if filtered is not None and filtered.shape[0] > 0:
        try:
            qc_df, qc_summary = qc_metrics(filtered, meta, group_col, inj_col)
        except Exception:  # noqa: BLE001
            qc_df, qc_summary = None, {}
    if not qc_summary:
        qc_summary = {
            "n_qc_samples": int(qc_series.sum()), "n_bio_samples": int((~qc_series).sum()),
            "qc_cv_median_pct": None, "n_high_qc_cv_features": 0,
            "injection_order_used": False, "drift_samples": [], "n_drift_features": 0,
        }
        qc_source = "unavailable"
    bio_samples = [s for s in meta.index if s in processed.columns and not bool(qc_series.loc[s])]
    qc_samples = [s for s in meta.index if s in processed.columns and bool(qc_series.loc[s])]
    meta_bio = meta.loc[bio_samples] if bio_samples else meta.iloc[0:0]
    bio_groups = meta_bio[group_col].astype(str) if len(bio_samples) else pd.Series(dtype=str)
    group_levels = list(dict.fromkeys(bio_groups.tolist())) if len(bio_groups) else []
    # reference / target inference
    ref, tgt = reference, target
    if ref is None and tgt is None:
        if len(group_levels) >= 2:
            ref, tgt = group_levels[0], group_levels[1]
    elif ref is not None and tgt is None:
        others = [g for g in group_levels if str(g) != str(ref)]
        if others:
            tgt = others[0]
    elif tgt is not None and ref is None:
        others = [g for g in group_levels if str(g) != str(tgt)]
        if others:
            ref = others[0]
    ref_used = str(ref) if ref is not None else None
    tgt_used = str(tgt) if tgt is not None else None
    pair_reason = ""
    pair_samples: list[str] = []
    if len(group_levels) < 2:
        pair_reason = "只有一个生物学分组；组间比较/PCA之外的监督分析不适用（NOT_APPLICABLE）"
        pair_ready = False
    elif ref_used is None or tgt_used is None or ref_used == tgt_used or ref_used not in group_levels or tgt_used not in group_levels:
        pair_reason = f"reference/target 无法在分组 {group_levels} 中确定；组间比较降级为 NOT_APPLICABLE"
        pair_ready = False
    else:
        pair_samples = [s for s in bio_samples if str(meta.at[s, group_col]) in (ref_used, tgt_used)]
        n_r = sum(1 for s in pair_samples if str(meta.at[s, group_col]) == ref_used)
        n_t = sum(1 for s in pair_samples if str(meta.at[s, group_col]) == tgt_used)
        if n_r < 2 or n_t < 2 or len(pair_samples) < 4:
            pair_reason = f"两组样本不足（{ref_used}=n{n_r}, {tgt_used}=n{n_t}，各需至少 2 个且总计至少 4 个）；组间比较降级为 NOT_APPLICABLE"
            pair_ready = False
        else:
            pair_ready = True
    pair_groups = pd.Series(
        {s: str(meta.at[s, group_col]) for s in pair_samples}, index=pair_samples, dtype=str
    ) if pair_samples else pd.Series(dtype=str)

    linear: pd.DataFrame | None = None
    linear_source = "not_computed"
    linear_info: dict[str, Any] = {}
    if pair_ready:
        lin_path = package / "4.Differential" / "differential_linear.tsv"
        if lin_path.is_file():
            try:
                cand = pd.read_csv(lin_path, sep="\t")
                need = {"feature_id", "log2FC", "pvalue", "qvalue", "significant"}
                if need.issubset(set(cand.columns)):
                    cand["feature_id"] = cand["feature_id"].astype(str)
                    cand = cand[cand["feature_id"].isin(processed.index)].reset_index(drop=True)
                    if len(cand) > 0:
                        cand["significant"] = cand["significant"].astype(str).str.lower().isin(["true", "1"])
                        linear = cand
                        linear_source = "reused:4.Differential/differential_linear.tsv"
            except Exception:  # noqa: BLE001
                linear = None
        if linear is None:
            try:
                linear, linear_info = linear_models(
                    processed[bio_samples], meta_bio, group_col, ref_used, tgt_used, None, alpha
                )
                linear["feature_id"] = linear["feature_id"].astype(str)
                linear_source = "computed:omicsflow.metabolomics.linear_models"
            except Exception as exc:  # noqa: BLE001
                linear = None
                pair_reason = f"线性模型无法拟合：{type(exc).__name__}"
                pair_ready = False
    if pair_ready and (linear is None or len(linear) == 0):
        pair_ready = False
        pair_reason = pair_reason or "线性模型结果为空；组间监督分析降级为 NOT_APPLICABLE"

    annotation = _prepare_annotation(annotations, table_annotations, feature_ids)
    pathway_df, pathway_source = _load_pathways_file(pathways)
    pca = _pca_fit(processed, bio_samples, bio_groups) if len(bio_samples) >= 2 else None
    ctx: dict[str, Any] = {
        "package": package, "table": table, "observations": observations,
        "group_col": group_col, "reference": ref_used, "target": tgt_used,
        "seed": int(seed), "alpha": float(alpha),
        "raw_all": raw_all, "raw": raw, "meta_all": meta_all, "meta": meta,
        "meta_bio": meta_bio, "qc_series": qc_series,
        "filtered": filtered, "dropped": dropped, "processed": processed,
        "processed_source": processed_source, "imp_info": imp_info or {}, "norm_info": norm_info or {},
        "existing_json": existing_json, "inj_col": inj_col,
        "qc_df": qc_df, "qc_summary": qc_summary, "qc_source": qc_source,
        "bio_samples": bio_samples, "qc_samples": qc_samples, "bio_groups": bio_groups,
        "group_levels": group_levels, "missing_samples": missing_samples,
        "pair_ready": bool(pair_ready), "pair_reason": pair_reason,
        "pair_samples": pair_samples, "pair_groups": pair_groups,
        "group_pair": pair_groups, "linear": linear, "linear_info": linear_info,
        "linear_source": linear_source, "annotation": annotation,
        "pathways": pathway_df, "pathway_source": pathway_source,
        "pca": pca, "not_applicable": [], "analyses": {}, "level_errors": {},
        "artifacts": {},
    }

    def _mark(analysis: str, applicable: bool, reason: str = "", status: str | None = None) -> None:
        state = status or ("AVAILABLE" if applicable else "NOT_APPLICABLE")
        ctx["analyses"][analysis] = state
        if not applicable or state not in ("AVAILABLE",):
            if reason:
                ctx["not_applicable"].append({"analysis": analysis, "reason": reason, "status": state})

    ctx["_mark"] = _mark
    return ctx


# --------------------------------------------------------------------------- 1.QC/deep


def _level_qc(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any]:
    level = LEVEL_QC
    raw: pd.DataFrame = ctx["raw"]
    processed: pd.DataFrame = ctx["processed"]
    meta: pd.DataFrame = ctx["meta"]
    group_col: str = ctx["group_col"]
    bio_samples: list[str] = ctx["bio_samples"]
    qc_samples: list[str] = ctx["qc_samples"]
    qc_series: pd.Series = ctx["qc_series"]
    seed = int(ctx["seed"])
    alpha = float(ctx["alpha"])
    features = list(processed.index)
    all_samples = list(processed.columns)
    mark = ctx["_mark"]

    raw_meta = raw[all_samples] if all(c in raw.columns for c in all_samples) else raw.reindex(columns=all_samples)
    log_raw = np.log2(raw_meta.where(raw_meta > 0))
    raw_feat_rows = []
    for feat in raw.index:
        row = raw.loc[feat]
        obs = row.dropna()
        log_obs = np.log2(obs[obs > 0]) if (obs > 0).any() else pd.Series(dtype=float)
        raw_feat_rows.append({
            "feature_id": str(feat),
            "n_samples": int(row.notna().sum()),
            "n_missing": int(row.isna().sum()),
            "missing_frac": float(row.isna().mean()),
            "mean_raw": float(obs.mean()) if len(obs) else np.nan,
            "sd_raw": float(obs.std(ddof=1)) if len(obs) > 1 else np.nan,
            "median_raw": float(obs.median()) if len(obs) else np.nan,
            "min_raw": float(obs.min()) if len(obs) else np.nan,
            "max_raw": float(obs.max()) if len(obs) else np.nan,
            "cv_pct_raw": float(obs.std(ddof=1) / obs.mean() * 100.0) if len(obs) > 1 and obs.mean() > 0 else np.nan,
            "mean_log2_raw": float(log_obs.mean()) if len(log_obs) else np.nan,
            "kept_after_filter": bool(str(feat) in features),
            "filter_status": "kept" if str(feat) in features else f"dropped_missing_frac>{MAX_MISSING_DEFAULT:.0%}",
        })
    raw_feature_summary = pd.DataFrame(raw_feat_rows)
    b.write_table(
        raw_feature_summary, level, "raw_feature_summary",
        title="原始定量表特征摘要",
        caption=f"原始定量表共 {raw.shape[0]} 个特征 × {raw.shape[1]} 个样本；缺失比例 > {MAX_MISSING_DEFAULT:.0%} 的特征 "
                f"{int((~raw_feature_summary['kept_after_filter']).sum())} 个被过滤，保留 {len(features)} 个；"
                f"全表缺失单元格 {int(raw.isna().sum().sum())} 个。",
    )

    proc_rows = []
    for feat in features:
        vals = processed.loc[feat, all_samples].to_numpy(dtype=float)
        proc_rows.append({
            "feature_id": str(feat),
            "n_samples": int(len(vals)),
            "mean_log2": float(np.mean(vals)),
            "sd_log2": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
            "median_log2": float(np.median(vals)),
            "min_log2": float(np.min(vals)),
            "max_log2": float(np.max(vals)),
            "range_log2": float(np.max(vals) - np.min(vals)),
            "variance_log2": float(np.var(vals, ddof=1)) if len(vals) > 1 else np.nan,
            "iqr_log2": float(np.percentile(vals, 75) - np.percentile(vals, 25)),
            "cv_pct_log2": float(np.std(vals, ddof=1) / abs(np.mean(vals)) * 100.0) if len(vals) > 1 and abs(np.mean(vals)) > 1e-12 else np.nan,
        })
    processed_feature_summary = pd.DataFrame(proc_rows)
    b.write_table(
        processed_feature_summary, level, "processed_feature_summary",
        title="预处理后矩阵特征摘要",
        caption=f"处理后矩阵 {len(features)} 个特征 × {len(all_samples)} 个样本（log2 尺度）；"
                f"均值中位数 {_fmt(processed_feature_summary['mean_log2'].median())}，"
                f"特征间方差中位数 {_fmt(processed_feature_summary['variance_log2'].median())}。",
    )

    sample_rows = []
    for sample in all_samples:
        raw_vals = raw_meta[sample] if sample in raw_meta.columns else pd.Series(dtype=float)
        log_vals = log_raw[sample] if sample in log_raw.columns else pd.Series(dtype=float)
        proc_vals = processed[sample].to_numpy(dtype=float)
        g = str(meta.at[sample, group_col]) if sample in meta.index else ""
        st = str(meta.at[sample, "sample_type"]) if "sample_type" in meta.columns and sample in meta.index else ""
        sample_rows.append({
            "sample": str(sample), "group": g, "sample_type": st,
            "is_qc": bool(qc_series.loc[sample]) if sample in qc_series.index else False,
            "n_features_raw": int(raw_vals.notna().sum()),
            "n_missing_raw": int(raw_vals.isna().sum()),
            "missing_frac_raw": float(raw_vals.isna().mean()) if len(raw_vals) else np.nan,
            "raw_mean_log2": float(log_vals.mean()) if log_vals.notna().any() else np.nan,
            "raw_median_log2": float(log_vals.median()) if log_vals.notna().any() else np.nan,
            "raw_sd_log2": float(log_vals.std(ddof=1)) if log_vals.notna().sum() > 1 else np.nan,
            "processed_mean_log2": float(np.mean(proc_vals)),
            "processed_median_log2": float(np.median(proc_vals)),
            "processed_sd_log2": float(np.std(proc_vals, ddof=1)) if len(proc_vals) > 1 else np.nan,
            "processed_min_log2": float(np.min(proc_vals)),
            "processed_max_log2": float(np.max(proc_vals)),
        })
    sample_summary = pd.DataFrame(sample_rows)
    b.write_table(
        sample_summary, level, "sample_summary",
        title="样本级别摘要（原始与处理后）",
        caption=f"{len(sample_summary)} 个样本（生物学 {len(bio_samples)}，QC {len(qc_samples)}）；"
                f"原始缺失比例中位数 {_fmt(sample_summary['missing_frac_raw'].median()*100, 2)}%；"
                f"处理后每样本 log2 中位数范围 {_fmt(sample_summary['processed_median_log2'].min())}–"
                f"{_fmt(sample_summary['processed_median_log2'].max())}。",
    )

    imp_per_feature = ctx["imp_info"].get("imputed_per_feature", {}) if isinstance(ctx["imp_info"], dict) else {}
    imp_method = str(ctx["imp_info"].get("method", "reused_or_unknown")) if isinstance(ctx["imp_info"], dict) else "reused_or_unknown"
    miss_feat_rows = []
    for feat in features:
        raw_frac = float(raw.loc[feat].isna().mean()) if feat in raw.index else np.nan
        n_raw_missing = int(raw.loc[feat].isna().sum()) if feat in raw.index else 0
        imputed = int(imp_per_feature.get(str(feat), 0)) if isinstance(imp_per_feature, dict) else 0
        miss_feat_rows.append({
            "feature_id": str(feat), "n_missing_raw": n_raw_missing,
            "missing_frac_raw": raw_frac, "imputed_cells": imputed,
            "impute_method": imp_method,
        })
    missingness_by_feature = pd.DataFrame(miss_feat_rows)
    b.write_table(
        missingness_by_feature, level, "missingness_by_feature",
        title="特征缺失与插补摘要",
        caption=f"{len(features)} 个保留特征中 {int((missingness_by_feature['n_missing_raw'] > 0).sum())} 个含缺失，"
                f"共插补 {int(missingness_by_feature['imputed_cells'].sum())} 个单元格；插补方法={imp_method}。",
    )

    missingness_by_sample = sample_summary[[
        "sample", "group", "is_qc", "n_missing_raw", "missing_frac_raw"
    ]].copy()
    b.write_table(
        missingness_by_sample, level, "missingness_by_sample",
        title="样本缺失摘要",
        caption=f"{len(missingness_by_sample)} 个样本的原始缺失单元格与缺失比例；"
                f"含缺失样本 {int((missingness_by_sample['n_missing_raw'] > 0).sum())} 个，"
                f"最大缺失比例 {_fmt(missingness_by_sample['missing_frac_raw'].max()*100, 2)}%。",
    )

    # CV summary from qc_metrics
    qc_df = ctx["qc_df"]
    if qc_df is not None and isinstance(qc_df, pd.DataFrame) and len(qc_df):
        qc_sub = qc_df.reindex(features).copy()
        qc_sub.insert(0, "feature_id", qc_sub.index.astype(str))
        qc_sub = qc_sub.reset_index(drop=True)
        cv_summary = qc_sub
    else:
        cv_summary = pd.DataFrame({
            "feature_id": features,
            "missing_frac_raw": [float(raw.loc[f].isna().mean()) if f in raw.index else np.nan for f in features],
            "qc_cv_pct": np.nan,
            "cv_all_pct": [
                float(raw.loc[f, bio_samples].dropna().std(ddof=1) / raw.loc[f, bio_samples].dropna().mean() * 100.0)
                if f in raw.index and len(bio_samples) > 1 and raw.loc[f, bio_samples].dropna().mean() > 0 else np.nan
                for f in features
            ],
            "high_qc_cv": False,
            "drift_spearman": np.nan, "drift_p": np.nan,
            "drift_slope_log2_per_order": np.nan, "drift_pct": np.nan, "drift_flag": False,
        })
    b.write_table(
        cv_summary, level, "cv_summary",
        title="特征 CV 与进样漂移指标",
        caption=f"{len(features)} 个特征的 CV："
                + (f"QC CV 中位数 {_fmt(ctx['qc_summary'].get('qc_cv_median_pct'))}%；"
                   if ctx["qc_summary"].get("qc_cv_median_pct") is not None else "无 QC 样本（QC CV 不适用）；")
                + f"高 CV(>{HIGH_CV_PCT:.0f}%) 特征 {int(ctx['qc_summary'].get('n_high_qc_cv_features', 0))} 个，"
                f"漂移 flag {int(ctx['qc_summary'].get('n_drift_features', 0))} 个。",
    )

    # preprocessing summary key/value
    proc_vals_all = processed.to_numpy(dtype=float)
    preprocessing_summary = pd.DataFrame([
        {"metric": "raw_features", "value": int(raw.shape[0])},
        {"metric": "filtered_features", "value": int(len(features))},
        {"metric": "dropped_features", "value": int(len(ctx["dropped"]))},
        {"metric": "raw_samples", "value": int(len(all_samples))},
        {"metric": "bio_samples", "value": int(len(bio_samples))},
        {"metric": "qc_samples", "value": int(len(qc_samples))},
        {"metric": "raw_missing_cells", "value": int(raw.isna().sum().sum())},
        {"metric": "raw_missing_frac", "value": float(raw.isna().sum().sum() / max(raw.size, 1))},
        {"metric": "filtered_missing_cells", "value": int(ctx["filtered"].isna().sum().sum()) if ctx["filtered"] is not None else 0},
        {"metric": "imputed_cells", "value": int(ctx["imp_info"].get("n_imputed_cells", 0)) if isinstance(ctx["imp_info"], dict) else 0},
        {"metric": "impute_method", "value": str(ctx["imp_info"].get("method", "reused_or_unknown"))},
        {"metric": "normalize_method", "value": str(ctx["norm_info"].get("normalize", "reused_or_unknown"))},
        {"metric": "transform_method", "value": str(ctx["norm_info"].get("transform", "reused_or_unknown"))},
        {"metric": "drift_corrected", "value": bool(ctx["norm_info"].get("drift_corrected", False))},
        {"metric": "processed_source", "value": str(ctx["processed_source"])},
        {"metric": "processed_min_log2", "value": float(np.min(proc_vals_all)) if proc_vals_all.size else np.nan},
        {"metric": "processed_median_log2", "value": float(np.median(proc_vals_all)) if proc_vals_all.size else np.nan},
        {"metric": "processed_max_log2", "value": float(np.max(proc_vals_all)) if proc_vals_all.size else np.nan},
    ])
    b.write_table(
        preprocessing_summary, level, "preprocessing_summary",
        title="预处理流程摘要",
        caption=f"原始 {raw.shape[0]} 特征/{len(all_samples)} 样本 → 过滤后 {len(features)} 特征；"
                f"插补方法 {ctx['imp_info'].get('method', 'NA')}，归一化 {ctx['norm_info'].get('normalize', 'NA')}，"
                f"变换 {ctx['norm_info'].get('transform', 'NA')}；来源：{ctx['processed_source']}。",
    )

    # outlier samples table
    outlier_df = pd.DataFrame()
    if ctx["pca"] is not None:
        outlier_df = ctx["pca"]["outliers"].copy()
    if len(outlier_df):
        b.write_table(
            outlier_df, level, "outlier_samples",
            title="样本离群诊断（PCA 马氏距离）",
            caption=f"对 {len(bio_samples)} 个生物学样本的 auto-scaled PCA 前 {min(3, ctx['pca']['k'])} 个主成分计算马氏距离；"
                    f"χ²(0.975) 阈值 {_fmt(outlier_df['chi2_threshold'].iloc[0], 2)}，"
                    f"离群样本 {int(outlier_df['outlier_flag'].sum())} 个。",
        )
    else:
        outlier_df = _status_table("NOT_APPLICABLE", "样本数不足，无法计算 PCA 离群诊断")
        b.write_table(outlier_df, level, "outlier_samples", title="样本离群诊断",
                      caption="样本数不足（<2），离群诊断 NOT_APPLICABLE。")

    # QC sample evaluation
    qc_eval_df = pd.DataFrame()
    if len(qc_samples) >= 2:
        qc_proc = processed[qc_samples]
        median_profile = qc_proc.median(axis=1)
        rows = []
        for sample in qc_samples:
            vals = qc_proc[sample].to_numpy(dtype=float)
            med = median_profile.to_numpy(dtype=float)
            r_p = float(stats.pearsonr(vals, med).statistic) if np.std(vals) > 0 and np.std(med) > 0 else np.nan
            r_s = float(stats.spearmanr(vals, med).statistic) if np.std(vals) > 0 and np.std(med) > 0 else np.nan
            raw_vals = raw_meta[sample] if sample in raw_meta.columns else pd.Series(dtype=float)
            rows.append({
                "sample": str(sample),
                "n_features": int(len(features)),
                "missing_frac_raw": float(raw_vals.isna().mean()) if len(raw_vals) else np.nan,
                "median_log2_intensity": float(np.median(vals)),
                "pearson_r_to_qc_median": r_p,
                "spearman_r_to_qc_median": r_s,
                "status": "AVAILABLE",
            })
        qc_eval_df = pd.DataFrame(rows)
        b.write_table(
            qc_eval_df, level, "qc_sample_evaluation",
            title="QC 样本评估",
            caption=f"{len(qc_samples)} 个 QC 样本相对 QC 中位谱的 Pearson r 范围 "
                    f"{_fmt(qc_eval_df['pearson_r_to_qc_median'].min())}–{_fmt(qc_eval_df['pearson_r_to_qc_median'].max())}；"
                    f"QC CV 中位数 {_fmt(ctx['qc_summary'].get('qc_cv_median_pct'))}%。",
        )
        mark("qc_sample_evaluation", True)
    else:
        reason = "metadata 中无 QC 样本（或不足 2 个）；QC 样本评估 NOT_APPLICABLE"
        qc_eval_df = _status_table("NOT_APPLICABLE", reason, n_qc_samples=int(len(qc_samples)))
        b.write_table(qc_eval_df, level, "qc_sample_evaluation", title="QC 样本评估",
                      caption=f"{reason}。")
        mark("qc_sample_evaluation", False, reason)

    # injection drift table
    if ctx["inj_col"] is not None and ctx["qc_summary"].get("injection_order_used"):
        if qc_df is not None and isinstance(qc_df, pd.DataFrame) and "drift_spearman" in qc_df.columns:
            drift = qc_df.reindex(features).reset_index()
            drift = drift.rename(columns={drift.columns[0]: "feature_id"})
            cols = [c for c in ("feature_id", "drift_spearman", "drift_p",
                                "drift_slope_log2_per_order", "drift_pct", "drift_flag") if c in drift.columns]
            drift = drift[cols].copy()
            drift["injection_column"] = ctx["inj_col"]
            drift["n_drift_samples"] = int(len(ctx["qc_summary"].get("drift_samples", [])))
            drift["status"] = "AVAILABLE"
            drift = drift.sort_values(
                by=[c for c in ("drift_flag", "drift_spearman") if c in drift.columns],
                ascending=[False, False] if "drift_flag" in drift.columns else [False],
                kind="mergesort",
            ).reset_index(drop=True)
            b.write_table(
                drift, level, "injection_drift",
                title="进样顺序漂移评估",
                caption=f"使用进样列 {ctx['inj_col']}（{len(ctx['qc_summary'].get('drift_samples', []))} 个漂移评估样本）；"
                        f"|rho|>={0.5:.1f} 且 p<{0.05:.2f} 的漂移特征 {int(ctx['qc_summary'].get('n_drift_features', 0))} 个。",
            )
            mark("injection_drift", True)
        else:
            drift = _status_table("NOT_APPLICABLE", "进样列存在但漂移统计不可用", injection_column=str(ctx["inj_col"]))
            b.write_table(drift, level, "injection_drift", title="进样顺序漂移评估",
                          caption="进样列存在但漂移统计不可用，NOT_APPLICABLE。")
            mark("injection_drift", False, "进样漂移统计不可用")
    else:
        reason = "metadata 无 injection_order/进样列或样本不足 3 个；进样漂移校正/评估 NOT_APPLICABLE"
        drift = _status_table("NOT_APPLICABLE", reason, injection_column=str(ctx["inj_col"] or ""))
        b.write_table(drift, level, "injection_drift", title="进样顺序漂移评估",
                      caption=f"{reason}。")
        mark("injection_drift", False, reason)

    # ---------- figures QC
    colors = _group_color_map(ctx["group_levels"] + (["QC"] if len(qc_samples) else []))
    def _sample_color(sample: str) -> str:
        if sample in qc_series.index and bool(qc_series.loc[sample]):
            return theme.color("accent")
        g = str(meta.at[sample, group_col]) if sample in meta.index else ""
        return colors.get(g, theme.color("muted"))

    qcol = "qc_cv_pct" if ("qc_cv_pct" in cv_summary.columns and cv_summary["qc_cv_pct"].notna().any()) else "cv_all_pct"
    if qcol in cv_summary.columns and cv_summary[qcol].notna().any():
        vals = cv_summary[qcol].dropna().astype(float).to_numpy()
        fig, ax = plt.subplots(figsize=(5.8, 4.2))
        ax.hist(vals, bins=min(20, max(5, int(math.sqrt(len(vals))) + 2)),
                color=theme.categorical(0), edgecolor="white", alpha=0.85)
        ax.axvline(float(np.median(vals)), color=theme.color("accent"), lw=1.4, ls="--",
                   label=f"median={np.median(vals):.2f}%")
        ax.axvline(HIGH_CV_PCT, color=theme.color("muted"), lw=0.9, ls=":",
                   label=f"high-CV line={HIGH_CV_PCT:.0f}%")
        ax.set_xlabel("CV (%)")
        ax.set_ylabel("Number of metabolites")
        ax.set_title(f"CV distribution ({qcol}, n={len(vals)} features)")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "cv_distribution",
            title="图：代谢物 CV 分布",
            caption=f"基于 {len(vals)} 个处理后代谢物的 {qcol}（"
                    f"{'QC 样本 CV' if qcol == 'qc_cv_pct' else '样本 CV'}）：中位数 {_fmt(np.median(vals), 2)}%，"
                    f"范围 {_fmt(vals.min(), 2)}%–{_fmt(vals.max(), 2)}%；高 CV 阈值 {HIGH_CV_PCT:.0f}%。",
            how_to="横轴为变异系数 CV（%），纵轴为代谢物个数；虚线为中位数与高变异阈值，越靠右表示该代谢物重复性越差。",
            method="qc_metrics 计算的 raw 强度 CV（sd/mean×100；QC≥2 时使用 QC 样本，否则生物学样本）",
            params={"cv_column": qcol, "n_features": int(len(vals)), "threshold_pct": HIGH_CV_PCT},
        )
    if log_raw.notna().any().any():
        fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(all_samples) + 3)), 4.4))
        data = [log_raw[c].dropna().to_numpy(dtype=float) for c in all_samples]
        bp = ax.boxplot(data, patch_artist=True, widths=0.6, showfliers=False,
                        medianprops={"color": theme.color("ink"), "lw": 0.8})
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(_sample_color(all_samples[i]))
            patch.set_alpha(0.45)
            patch.set_edgecolor(theme.color("spine"))
        ax.set_xticks(range(1, len(all_samples) + 1))
        ax.set_xticklabels([str(s) for s in all_samples], rotation=90, fontsize=6.5)
        ax.set_ylabel("log2 raw intensity")
        ax.set_title("Sample intensity distributions (raw, log2 scale)")
        ax.axhline(float(np.nanmedian(log_raw.to_numpy())), color=theme.color("muted"), lw=0.7, ls="--")
        b.save_figure(
            fig, level, "sample_boxplot",
            title="图：样本强度分布箱线图",
            caption=f"{len(all_samples)} 个样本的原始强度 log2 箱线图（生物学 {len(bio_samples)}，QC {len(qc_samples)}）；"
                    f"全局中位 log2={_fmt(float(np.nanmedian(log_raw.to_numpy())))}，颜色区分分组与 QC。",
            how_to="每列一个样本，箱体为四分位距；各箱体中位数应大致接近，明显偏移提示上样量/归一化问题。",
            method="原始非零强度取 log2 后按样本绘制箱线图（不剔除缺失）",
            params={"n_samples": len(all_samples), "scale": "log2"},
        )
        fig, ax = plt.subplots(figsize=(6.6, 4.2))
        for sample in all_samples:
            vals = log_raw[sample].dropna().to_numpy(dtype=float)
            if len(vals) < 3 or np.std(vals) < 1e-12:
                continue
            try:
                from scipy.stats import gaussian_kde
                grid = np.linspace(float(np.min(vals)), float(np.max(vals)), 80)
                dens = gaussian_kde(vals)(grid)
                ax.plot(grid, dens, color=_sample_color(sample), lw=0.8, alpha=0.55)
            except Exception:  # noqa: BLE001
                continue
        ax.set_xlabel("log2 raw intensity")
        ax.set_ylabel("Density")
        ax.set_title(f"Sample density curves (n={len(all_samples)}, colored by group/QC)")
        b.save_figure(
            fig, level, "sample_density",
            title="图：样本强度密度曲线",
            caption=f"全部 {len(all_samples)} 个样本的原始 log2 强度核密度曲线，按分组/QC 着色；"
                    "曲线位置和形状相近提示归一化前样本分布一致。",
            how_to="横轴为 log2 强度，纵轴为密度；多条曲线重叠良好说明样本整体分布一致，偏离的曲线可能为异常样本。",
            method="Gaussian KDE（每样本 80 点网格）",
            params={"n_samples": len(all_samples)},
        )
        # sample median intensity bar (raw)
        med_vals = [float(log_raw[s].median()) if log_raw[s].notna().any() else np.nan for s in all_samples]
        fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(all_samples) + 3)), 4.0))
        ax.bar(range(len(all_samples)), med_vals, color=[_sample_color(s) for s in all_samples], alpha=0.88)
        ax.set_xticks(range(len(all_samples)))
        ax.set_xticklabels([str(s) for s in all_samples], rotation=90, fontsize=6.5)
        ax.set_ylabel("Median log2 raw intensity")
        ax.set_title("Sample median intensity (raw)")
        b.save_figure(
            fig, level, "sample_median_intensity",
            title="图：样本中位强度柱状图",
            caption=f"{len(all_samples)} 个样本原始 log2 强度中位数，范围 {_fmt(np.nanmin(med_vals))}–{_fmt(np.nanmax(med_vals))}。",
            how_to="每根柱是一个样本的中位 log2 强度；柱高应接近，显著偏低/偏高提示上样或归一化异常。",
            method="每个样本非零原始强度取 log2 后求中位数",
            params={"n_samples": len(all_samples)},
        )
        # missingness per sample / feature
        miss_s = missingness_by_sample["missing_frac_raw"].fillna(0).to_numpy(dtype=float) * 100.0
        fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(all_samples) + 3)), 3.8))
        ax.bar(range(len(all_samples)), miss_s, color=[_sample_color(s) for s in all_samples], alpha=0.88)
        ax.set_xticks(range(len(all_samples)))
        ax.set_xticklabels([str(s) for s in all_samples], rotation=90, fontsize=6.5)
        ax.set_ylabel("Missing cells (%)")
        ax.set_title("Missing values by sample (raw table)")
        b.save_figure(
            fig, level, "missingness_by_sample",
            title="图：样本缺失比例",
            caption=f"{len(all_samples)} 个样本的原始缺失单元格比例（%）；"
                    f"最大 {_fmt(float(np.max(miss_s)), 2)}%，"
                    f"含缺失样本 {int((miss_s > 0).sum())} 个。",
            how_to="每根柱为一个样本的缺失比例；若某样本显著高于其余样本，应检查进样或定性质控。",
            method="原始定量表按样本统计 NaN/0 比例（0 视为低检测限缺失）",
            params={"n_samples": len(all_samples)},
        )
        miss_f = missingness_by_feature["missing_frac_raw"].fillna(0).to_numpy(dtype=float) * 100.0
        fig, ax = plt.subplots(figsize=(max(6.0, min(11.0, 0.22 * len(features) + 2.5)), 3.8))
        ax.bar(range(len(features)), miss_f, color=theme.categorical(0), alpha=0.85)
        ax.axhline(MAX_MISSING_DEFAULT * 100.0, color=theme.color("accent"), lw=1.0, ls="--",
                   label=f"filter threshold={MAX_MISSING_DEFAULT:.0%}")
        ax.set_xticks(range(len(features)))
        ax.set_xticklabels([str(f) for f in features], rotation=90, fontsize=6.5)
        ax.set_ylabel("Missing cells (%)")
        ax.set_title("Missing values by retained metabolite (raw table)")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "missingness_by_feature",
            title="图：代谢物缺失比例",
            caption=f"{len(features)} 个保留代谢物的原始缺失比例（%）；"
                    f"含缺失代谢物 {int((miss_f > 0).sum())} 个，虚线为过滤阈值 {MAX_MISSING_DEFAULT:.0%}。",
            how_to="每根柱为一个保留代谢物的缺失比例；低于阈值虚线表示通过过滤，超过阈值的特征已在预处理中删除。",
            method="原始定量表按特征统计缺失比例，仅展示过滤后保留的特征",
            params={"n_features": len(features), "threshold": MAX_MISSING_DEFAULT},
        )
    # sample correlation to median profile
    if processed.shape[0] >= 2 and processed.shape[1] >= 2:
        median_prof = processed.median(axis=1).to_numpy(dtype=float)
        corr_vals = []
        for sample in all_samples:
            v = processed[sample].to_numpy(dtype=float)
            r = float(stats.pearsonr(v, median_prof).statistic) if np.std(v) > 0 and np.std(median_prof) > 0 else np.nan
            corr_vals.append(r)
        fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(all_samples) + 3)), 4.0))
        ax.bar(range(len(all_samples)), corr_vals, color=[_sample_color(s) for s in all_samples], alpha=0.88)
        ax.axhline(float(np.nanmedian(corr_vals)), color=theme.color("accent"), lw=1.0, ls="--",
                   label=f"median={np.nanmedian(corr_vals):.3f}")
        ax.set_xticks(range(len(all_samples)))
        ax.set_xticklabels([str(s) for s in all_samples], rotation=90, fontsize=6.5)
        ax.set_ylabel("Pearson r to median profile")
        ax.set_title("Sample correlation to median profile")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "sample_correlation_to_median",
            title="图：样本与中位谱相关性",
            caption=f"{len(all_samples)} 个处理后样本与全样本中位谱的 Pearson r："
                    f"中位数 {_fmt(float(np.nanmedian(corr_vals)))}，"
                    f"最低 {_fmt(float(np.nanmin(corr_vals)))}（样本 {all_samples[int(np.nanargmin(corr_vals))]}）。",
            how_to="每根柱表示该样本与整体中位代谢谱的相关性；明显偏低的样本可能是离群/异常样本。",
            method="对处理后 log2 矩阵按样本与中位谱计算 Pearson 相关系数",
            params={"n_samples": len(all_samples)},
        )
    # QC sample heatmap / CV scatter if QC samples available
    if len(qc_samples) >= 2 and processed.shape[0] >= 2:
        qc_mat = processed[qc_samples].T.to_numpy(dtype=float)
        if qc_mat.shape[0] >= 2:
            corr_qc = np.corrcoef(qc_mat)
            corr_qc = np.nan_to_num(corr_qc, nan=0.0)
            fig, ax = plt.subplots(figsize=(max(3.8, 0.45 * len(qc_samples) + 2.0),
                                              max(3.4, 0.42 * len(qc_samples) + 1.8)))
            im = ax.imshow(corr_qc, cmap=theme.diverging_cmap(), vmin=-1, vmax=1, interpolation="nearest")
            ax.set_xticks(range(len(qc_samples)))
            ax.set_xticklabels([str(s) for s in qc_samples], rotation=90, fontsize=7)
            ax.set_yticks(range(len(qc_samples)))
            ax.set_yticklabels([str(s) for s in qc_samples], fontsize=7)
            ax.set_title(f"QC sample correlation (Pearson, n={len(qc_samples)})")
            fig.colorbar(im, ax=ax, shrink=0.8, label="Pearson r")
            b.save_figure(
                fig, level, "qc_sample_correlation",
                title="图：QC 样本相关性热图",
                caption=f"{len(qc_samples)} 个 QC 样本两两 Pearson 相关（{len(features)} 个代谢物）；"
                        f"非对角中位数 {_fmt(float(np.median(corr_qc[np.triu_indices(len(qc_samples), 1)])) if len(qc_samples) > 1 else np.nan)}。",
                how_to="颜色越红表示两个 QC 样本的整体代谢谱越一致；QC 样本间高度一致说明测量重复性好。",
                method="对处理后 log2 矩阵 QC 样本列计算 Pearson 相关矩阵",
                params={"n_qc_samples": len(qc_samples)},
            )
        if "cv_all_pct" in cv_summary.columns and "qc_cv_pct" in cv_summary.columns and cv_summary["qc_cv_pct"].notna().any():
            sub = cv_summary.dropna(subset=["cv_all_pct", "qc_cv_pct"])
            if len(sub):
                fig, ax = plt.subplots(figsize=(5.4, 4.4))
                ax.scatter(sub["cv_all_pct"], sub["qc_cv_pct"], s=24, color=theme.categorical(0), alpha=0.85,
                           edgecolors="white", linewidths=0.4)
                limit = float(max(sub["cv_all_pct"].max(), sub["qc_cv_pct"].max(), 1.0)) * 1.08
                ax.plot([0, limit], [0, limit], color=theme.color("muted"), lw=0.8, ls="--")
                for _, row in sub.sort_values("qc_cv_pct", ascending=False).head(5).iterrows():
                    ax.annotate(str(row["feature_id"]), (float(row["cv_all_pct"]), float(row["qc_cv_pct"])),
                                fontsize=6, color=theme.color("ink"))
                ax.set_xlabel("Biological sample CV (%)")
                ax.set_ylabel("QC sample CV (%)")
                ax.set_title(f"CV quality control (QC vs biological, n={len(sub)})")
                b.save_figure(
                    fig, level, "cv_bio_vs_qc",
                    title="图：QC 与生物样本 CV 对比",
                    caption=f"{len(sub)} 个代谢物的生物样本 CV 与 QC 样本 CV 散点；虚线为 y=x；"
                            f"QC CV 高于生物 CV 的代谢物 {int((sub['qc_cv_pct'] > sub['cv_all_pct']).sum())} 个。",
                    how_to="点在对角线下方表示 QC 重复性优于生物学变异；明显偏离的点提示测量噪声主导。",
                    method="qc_metrics 输出的 cv_all_pct 与 qc_cv_pct 逐特征散点",
                    params={"n_features": int(len(sub))},
                )
    # outlier plot
    if len(outlier_df) and "mahalanobis_distance" in outlier_df.columns:
        fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(outlier_df) + 3)), 4.0))
        xpos = np.arange(len(outlier_df))
        bar_colors = [theme.color("accent") if bool(f) else colors.get(str(g), theme.categorical(0))
                      for f, g in zip(outlier_df["outlier_flag"], outlier_df["group"])]
        ax.bar(xpos, outlier_df["mahalanobis_distance"], color=bar_colors, alpha=0.88)
        thr = float(outlier_df["chi2_threshold"].iloc[0])
        ax.axhline(math.sqrt(thr), color=theme.color("ink"), lw=1.0, ls="--",
                   label=f"chi2 threshold (distance={math.sqrt(thr):.2f})")
        for idx in xpos[:5]:
            ax.text(idx, float(outlier_df["mahalanobis_distance"].iloc[idx]), str(outlier_df["sample"].iloc[idx]),
                    rotation=90, fontsize=6, ha="center", va="bottom")
        ax.set_xticks(xpos)
        ax.set_xticklabels([str(s) for s in outlier_df["sample"]], rotation=90, fontsize=6)
        ax.set_ylabel("Mahalanobis distance (PCA)")
        ax.set_title(f"Outlier diagnostics (PCA distance, n={len(outlier_df)}, flagged={int(outlier_df['outlier_flag'].sum())})")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "outlier_distance_plot",
            title="图：样本离群诊断（PCA 马氏距离）",
            caption=f"{len(outlier_df)} 个生物学样本在 auto-scaled PCA 前 {min(3, ctx['pca']['k'])} 个主成分上的马氏距离；"
                    f"阈值 sqrt(chi2_0.975)={_fmt(math.sqrt(thr), 2)}，标记离群样本 {int(outlier_df['outlier_flag'].sum())} 个"
                    f"（{', '.join(outlier_df.loc[outlier_df['outlier_flag'], 'sample'].astype(str).head(5)) or '无'}）。",
            how_to="柱高为样本到主成分中心的马氏距离，超过虚线阈值的样本被标记为潜在离群；颜色区分分组，朱红表示离群。",
            method="auto-scaled log2 矩阵 PCA 前 3 主成分的 Mahalanobis 距离，χ²(0.975) 阈值",
            params={"n_samples": int(len(outlier_df)), "threshold": thr},
        )
    # injection drift figure
    if ctx["inj_col"] is not None and ctx["qc_summary"].get("injection_order_used") and qc_df is not None and len(qc_df):
        try:
            order = pd.to_numeric(meta[ctx["inj_col"]], errors="coerce")
            drift_sorted = qc_df.reindex(features)[["drift_spearman", "drift_flag"]].dropna(subset=["drift_spearman"])
            drift_sorted = drift_sorted.assign(abs_rho=drift_sorted["drift_spearman"].abs())
            top_drift = drift_sorted.sort_values("abs_rho", ascending=False).head(6)
            if len(top_drift):
                nrows = len(top_drift)
                fig, axes = plt.subplots(nrows, 1, figsize=(6.2, max(2.2, 1.45 * nrows)), squeeze=False)
                n_qc_order = sum(1 for s in qc_samples if pd.notna(order.get(s, np.nan)))
                for ax_i, (feat, row) in enumerate(top_drift.iterrows()):
                    ax = axes[ax_i, 0]
                    y = processed.loc[feat, all_samples].to_numpy(dtype=float)
                    x = order.reindex(all_samples).to_numpy(dtype=float)
                    valid = np.isfinite(x) & np.isfinite(y)
                    if valid.sum() >= 2:
                        is_qc = np.array([bool(qc_series.loc[s]) for s in all_samples])
                        ax.scatter(x[valid & ~is_qc], y[valid & ~is_qc], s=14, color=theme.categorical(0),
                                   alpha=0.7, linewidths=0, label="biological")
                        ax.scatter(x[valid & is_qc], y[valid & is_qc], s=26, color=theme.color("accent"),
                                   alpha=0.95, marker="D", linewidths=0, label="QC")
                        slope = float(row.get("drift_slope_log2_per_order", np.nan))
                        if np.isfinite(slope):
                            med = float(np.nanmedian(x[valid]))
                            xx = np.linspace(float(np.nanmin(x[valid])), float(np.nanmax(x[valid])), 20)
                            yy = float(np.nanmedian(y[valid])) + slope * (xx - med)
                            ax.plot(xx, yy, color=theme.color("ink"), lw=0.9, ls="--")
                    ax.set_ylabel("log2 intensity", fontsize=7.5)
                    ax.set_title(f"{feat}: Spearman rho={_fmt(row['drift_spearman'])}"
                                 + (" (drift flag)" if bool(row.get("drift_flag", False)) else ""), fontsize=8.5)
                    if ax_i == 0:
                        ax.legend(frameon=False, fontsize=7, loc="best")
                    if ax_i == nrows - 1:
                        ax.set_xlabel(f"Injection order ({ctx['inj_col']})")
                b.save_figure(
                    fig, level, "injection_drift_top",
                    title="图：进样顺序漂移示例（Δrho 最大特征）",
                    caption=f"按 |Spearman rho| 排序前 {nrows} 个特征的处理后 log2 强度随进样顺序变化；"
                            f"进样列={ctx['inj_col']}，QC 样本 {len(qc_samples)} 个；"
                            f"漂移 flag 特征 {int(ctx['qc_summary'].get('n_drift_features', 0))} 个。",
                    how_to="横轴为进样顺序，纵轴为 log2 强度；菱形 QC 点与虚线趋势用于判断信号是否随进样时间系统性漂移。",
                    method="qc_metrics 的 Spearman 漂移统计；散点按 QC/生物学样本着色",
                    params={"n_features_shown": nrows, "injection_column": str(ctx["inj_col"])},
                )
        except Exception:  # noqa: BLE001
            pass

    if len(qc_samples) >= 2:
        mark("qc_samples", True)
    else:
        mark("qc_samples", False, "无 QC 样本（QC CV / QC 样本评估不适用）")
    mark("preprocessing", True)
    return {"figures": len(b.figures), "tables": len(b.tables), "outliers": int(outlier_df["outlier_flag"].sum()) if "outlier_flag" in outlier_df.columns else 0}


# --------------------------------------------------------------------------- 3.Quant/deep + annotation


def _level_quant(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any]:
    level = LEVEL_QUANT
    raw: pd.DataFrame = ctx["raw"]
    processed: pd.DataFrame = ctx["processed"]
    meta: pd.DataFrame = ctx["meta"]
    group_col: str = ctx["group_col"]
    bio_samples: list[str] = ctx["bio_samples"]
    qc_samples: list[str] = ctx["qc_samples"]
    qc_series: pd.Series = ctx["qc_series"]
    features = list(processed.index)
    all_samples = list(processed.columns)
    annotation = ctx["annotation"]
    mark = ctx["_mark"]
    colors = _group_color_map(ctx["group_levels"] + (["QC"] if len(qc_samples) else []))

    # before/after summary
    rows = []
    for feat in features:
        raw_vals = raw.loc[feat, all_samples] if feat in raw.index else pd.Series(np.nan, index=all_samples, dtype=float)
        log_vals = np.log2(raw_vals.where(raw_vals > 0))
        proc_vals = processed.loc[feat, all_samples].to_numpy(dtype=float)
        rows.append({
            "feature_id": str(feat),
            "raw_mean_log2": float(log_vals.mean()) if log_vals.notna().any() else np.nan,
            "raw_sd_log2": float(log_vals.std(ddof=1)) if log_vals.notna().sum() > 1 else np.nan,
            "raw_missing_frac": float(raw_vals.isna().mean()) if len(raw_vals) else np.nan,
            "processed_mean": float(np.mean(proc_vals)),
            "processed_sd": float(np.std(proc_vals, ddof=1)) if len(proc_vals) > 1 else np.nan,
            "delta_mean": float(np.mean(proc_vals) - log_vals.mean()) if log_vals.notna().any() else np.nan,
            "processed_range": float(np.max(proc_vals) - np.min(proc_vals)),
        })
    before_after = pd.DataFrame(rows)
    b.write_table(
        before_after, level, "preprocessing_matrix_summary",
        title="预处理前后矩阵特征摘要",
        caption=f"{len(features)} 个保留特征在预处理前（原始 log2 观测）与预处理后（PQN+log2+插补）的均值/SD/缺失比例对比；"
                f"处理后均值中位数 {_fmt(before_after['processed_mean'].median())}。",
    )
    # normalization factors
    pqn = ctx["norm_info"].get("pqn_factors") if isinstance(ctx["norm_info"], dict) else None
    if isinstance(pqn, dict) and len(pqn):
        nf_rows = []
        for sample in all_samples:
            if sample in pqn and pqn.get(sample) is not None:
                nf_rows.append({
                    "sample": str(sample), "group": str(meta.at[sample, group_col]) if sample in meta.index else "",
                    "is_qc": bool(qc_series.loc[sample]) if sample in qc_series.index else False,
                    "pqn_factor": float(pqn[sample]), "normalize_method": "pqn",
                })
        if nf_rows:
            norm_df = pd.DataFrame(nf_rows)
            b.write_table(
                norm_df, level, "normalization_factors",
                title="PQN 归一化因子",
                caption=f"{len(norm_df)} 个样本的 PQN 商因子（归一化后整列除以该因子）；"
                        f"因子范围 {_fmt(norm_df['pqn_factor'].min())}–{_fmt(norm_df['pqn_factor'].max())}，中位数 {_fmt(norm_df['pqn_factor'].median())}。",
            )
            fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(norm_df) + 3)), 4.0))
            bar_colors = [theme.color("accent") if bool(q) else colors.get(str(g), theme.categorical(0))
                          for q, g in zip(norm_df["is_qc"], norm_df["group"])]
            ax.bar(range(len(norm_df)), norm_df["pqn_factor"], color=bar_colors, alpha=0.88)
            ax.axhline(1.0, color=theme.color("ink"), lw=0.9, ls="--")
            ax.set_xticks(range(len(norm_df)))
            ax.set_xticklabels(norm_df["sample"].astype(str), rotation=90, fontsize=6.5)
            ax.set_ylabel("PQN factor")
            ax.set_title("PQN normalization factors per sample")
            b.save_figure(
                fig, level, "normalization_factor_plot",
                title="图：PQN 归一化因子",
                caption=f"{len(norm_df)} 个样本的 PQN 商因子：中位数 {_fmt(norm_df['pqn_factor'].median())}，"
                        f"范围 {_fmt(norm_df['pqn_factor'].min())}–{_fmt(norm_df['pqn_factor'].max())}；虚线为 1。",
                how_to="每根柱为一个样本的归一化因子；偏离 1 越远表示该样本上样量/整体强度与参考谱差异越大，已在预处理中被校正。",
                method="metabolomics.normalize_and_transform 的 PQN 商因子（QC≥3 用 QC 中位谱，否则全样本中位谱）",
                params={"n_samples": int(len(norm_df)), "normalize": "pqn"},
            )
        else:
            norm_df = _status_table("NOT_APPLICABLE", "PQN 因子字典与样本不匹配")
            b.write_table(norm_df, level, "normalization_factors", title="PQN 归一化因子",
                          caption="PQN 因子不可用，NOT_APPLICABLE。")
            mark("normalization_factors", False, "PQN 因子不可用")
    else:
        reason = "复用/计算的预处理矩阵未提供 PQN 因子；归一化因子表 NOT_APPLICABLE"
        norm_df = _status_table("NOT_APPLICABLE", reason)
        b.write_table(norm_df, level, "normalization_factors", title="PQN 归一化因子",
                      caption=f"{reason}。")
        mark("normalization_factors", False, reason)

    # imputation summary
    imp_info = ctx["imp_info"] if isinstance(ctx["imp_info"], dict) else {}
    imp_per_feat = imp_info.get("imputed_per_feature", {}) if isinstance(imp_info.get("imputed_per_feature", {}), dict) else {}
    imp_rows = []
    for feat in features:
        raw_vals = raw.loc[feat] if feat in raw.index else pd.Series(dtype=float)
        imp_rows.append({
            "feature_id": str(feat),
            "n_missing_raw": int(raw_vals.isna().sum()) if len(raw_vals) else 0,
            "missing_frac_raw": float(raw_vals.isna().mean()) if len(raw_vals) else np.nan,
            "imputed_cells": int(imp_per_feat.get(str(feat), 0)),
            "impute_method": str(imp_info.get("method", "reused_or_unknown")),
            "k": imp_info.get("k") if imp_info.get("method") == "knn" else None,
        })
    imp_df = pd.DataFrame(imp_rows)
    total_imp = int(imp_df["imputed_cells"].sum())
    b.write_table(
        imp_df, level, "imputation_summary",
        title="缺失值插补摘要",
        caption=f"{len(features)} 个保留特征：原始缺失单元格 {int(imp_df['n_missing_raw'].sum())} 个，"
                f"插补 {total_imp} 个（方法 {imp_info.get('method', 'NA')}"
                + (f"，k={imp_info.get('k')}" if imp_info.get("method") == "knn" else "") + "）；"
                f"含插补的特征 {int((imp_df['imputed_cells'] > 0).sum())} 个。",
    )
    if total_imp > 0:
        sub = imp_df[imp_df["imputed_cells"] > 0].sort_values(["imputed_cells", "feature_id"], ascending=[False, True])
        fig, ax = plt.subplots(figsize=(max(5.5, 0.38 * len(sub) + 2.4), 4.0))
        ax.bar(range(len(sub)), sub["imputed_cells"], color=theme.categorical(0), alpha=0.88)
        for i, v in enumerate(sub["imputed_cells"]):
            ax.text(i, float(v), str(int(v)), ha="center", va="bottom", fontsize=7)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels(sub["feature_id"].astype(str), rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Imputed cells")
        ax.set_title(f"Imputed missing cells by metabolite (method={imp_info.get('method', 'NA')})")
        b.save_figure(
            fig, level, "imputation_counts",
            title="图：各代谢物缺失插补数量",
            caption=f"共 {len(sub)} 个特征存在缺失并插补，总插补单元格 {total_imp} 个；"
                    f"插补方法 {imp_info.get('method', 'NA')}（log2 尺度）。",
            how_to="每根柱为一个特征的插补单元格数；柱越高表示该特征缺失越多，解释其差异时需注意插补不确定性。",
            method="omicsflow.metabolomics.impute_matrix 的 imputed_per_feature 统计",
            params={"n_features": int(len(sub)), "total_imputed": total_imp, "method": imp_info.get("method", "NA")},
        )
    # sample distribution metrics processed
    dist_rows = []
    for sample in all_samples:
        vals = processed[sample].to_numpy(dtype=float)
        dist_rows.append({
            "sample": str(sample),
            "group": str(meta.at[sample, group_col]) if sample in meta.index else "",
            "is_qc": bool(qc_series.loc[sample]) if sample in qc_series.index else False,
            "mean_log2": float(np.mean(vals)),
            "median_log2": float(np.median(vals)),
            "sd_log2": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
            "min_log2": float(np.min(vals)),
            "max_log2": float(np.max(vals)),
            "iqr_log2": float(np.percentile(vals, 75) - np.percentile(vals, 25)),
            "n_features": int(len(vals)),
        })
    dist_df = pd.DataFrame(dist_rows)
    b.write_table(
        dist_df, level, "sample_distribution_metrics",
        title="处理后样本分布指标",
        caption=f"{len(all_samples)} 个样本处理后 log2 分布指标；中位数 log2 范围 "
                f"{_fmt(dist_df['median_log2'].min())}–{_fmt(dist_df['median_log2'].max())}，"
                f"SD 中位数 {_fmt(dist_df['sd_log2'].median())}。",
    )
    # feature variance summary
    var_df = processed_feature_summary_for(ctx)
    b.write_table(
        var_df, level, "feature_variance_summary",
        title="处理后特征方差汇总",
        caption=f"{len(var_df)} 个特征的 log2 方差/标准差/范围，按方差降序；"
                f"方差范围 {_fmt(var_df['variance_log2'].min())}–{_fmt(var_df['variance_log2'].max())}。",
    )
    # figures: preprocessing feature scatter, sample median processed, variance ranking
    fig, ax = plt.subplots(figsize=(5.8, 4.6))
    xv = before_after["raw_mean_log2"].to_numpy(dtype=float)
    yv = before_after["processed_mean"].to_numpy(dtype=float)
    valid = np.isfinite(xv) & np.isfinite(yv)
    if valid.any():
        ax.scatter(xv[valid], yv[valid], s=26, color=theme.categorical(0), alpha=0.85,
                   edgecolors="white", linewidths=0.4)
        lo, hi = float(np.nanmin(np.concatenate([xv[valid], yv[valid]]))), float(np.nanmax(np.concatenate([xv[valid], yv[valid]])))
        ax.plot([lo, hi], [lo, hi], color=theme.color("muted"), lw=0.8, ls="--")
        for idx in np.argsort(np.abs(yv[valid] - xv[valid]))[::-1][:5]:
            fid = before_after["feature_id"].iloc[int(np.where(valid)[0][idx])]
            ax.annotate(str(fid), (xv[valid][idx], yv[valid][idx]), fontsize=6, color=theme.color("ink"))
    ax.set_xlabel("Raw mean log2 intensity")
    ax.set_ylabel("Processed mean log2 intensity")
    ax.set_title("Feature mean intensity before vs after preprocessing")
    b.save_figure(
        fig, level, "preprocessing_feature_scatter",
        title="图：预处理前后特征均值对比",
        caption=f"{len(features)} 个特征预处理前原始 log2 均值与预处理后均值散点；虚线为 y=x；"
                f"平均绝对变化 {_fmt(float(np.nanmean(np.abs(yv - xv)))) if valid.any() else 'NA'}。",
        how_to="每个点为一个代谢物，越贴近对角线说明预处理对整体均值影响越小；偏离较大的点提示归一化/插补改变明显。",
        method="原始正强度 log2 观测均值 vs PQN+log2+插补后的均值",
        params={"n_features": len(features)},
    )
    fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(all_samples) + 3)), 4.0))
    bar_colors = [theme.color("accent") if bool(q) else colors.get(str(g), theme.categorical(0))
                  for q, g in zip(dist_df["is_qc"], dist_df["group"])]
    ax.bar(range(len(dist_df)), dist_df["median_log2"], color=bar_colors, alpha=0.88)
    ax.set_xticks(range(len(dist_df)))
    ax.set_xticklabels(dist_df["sample"].astype(str), rotation=90, fontsize=6.5)
    ax.set_ylabel("Processed median log2 intensity")
    ax.set_title("Sample median intensity after preprocessing")
    b.save_figure(
        fig, level, "sample_median_processed",
        title="图：处理后样本中位强度",
        caption=f"{len(all_samples)} 个样本处理后的中位 log2 强度：范围 "
                f"{_fmt(dist_df['median_log2'].min())}–{_fmt(dist_df['median_log2'].max())}，已去除主要上样量差异。",
        how_to="每根柱为一个样本预处理后的中位 log2 强度；各柱应较预处理前明显更齐平，残余偏移可结合离群诊断判断。",
        method="处理后 log2 矩阵按样本求中位数",
        params={"n_samples": len(all_samples)},
    )
    top_var = var_df.sort_values("variance_log2", ascending=False).head(min(20, len(var_df)))
    fig, ax = plt.subplots(figsize=(6.0, max(3.4, 0.26 * len(top_var) + 1.4)))
    ax.barh(range(len(top_var)), top_var["variance_log2"][::-1], color=theme.categorical(0), alpha=0.88)
    ax.set_yticks(range(len(top_var)))
    ax.set_yticklabels(top_var["feature_id"].astype(str)[::-1], fontsize=7)
    ax.set_xlabel("Variance (log2 scale)")
    ax.set_title(f"Top {len(top_var)} metabolite variance after preprocessing")
    b.save_figure(
        fig, level, "feature_variance_ranking",
        title="图：处理后代谢物方差排序",
        caption=f"按处理后 log2 方差取前 {len(top_var)} 个代谢物（共 {len(var_df)} 个）；"
                f"最高方差 {_fmt(top_var['variance_log2'].iloc[0])}（{top_var['feature_id'].iloc[0]}），"
                f"最低 {_fmt(var_df['variance_log2'].min())}。",
        how_to="条形越长方差越大，说明该代谢物在样本间波动越大；可作为后续降维/判别的信息量参考。",
        method="处理后 log2 矩阵逐特征样本方差（ddof=1）",
        params={"n_features_shown": int(len(top_var))},
    )

    # ---------------- annotation
    ann_status = _annotation_status_frame(annotation)
    b.write_table(
        ann_status, level, "annotation_status",
        title="代谢物注释状态",
        caption=("已提供注释：覆盖 class " + f"{_fmt(annotation.get('coverage_class_pct'), 1)}%、"
                 f"通路 {_fmt(annotation.get('coverage_any_pct'), 1)}%；来源 {annotation.get('source')}。"
                 if annotation.get("available") else
                 "未提供注释输入（annotations 文件或 class/pathway 列）：注释覆盖率 0%，"
                 "需要列 feature_id + class（可选 subclass/pathway/pathway_id/pathway_name）；"
                 "不伪造化学类别。")
    )
    ann_rows = []
    if annotation.get("available"):
        for feat in features:
            cls = annotation["class"].get(feat, "") if annotation.get("class") is not None else ""
            sub = annotation["subclass"].get(feat, "") if annotation.get("subclass") is not None else ""
            pw = annotation["pathway"].get(feat, "") if annotation.get("pathway") is not None else ""
            ann_rows.append({
                "feature_id": str(feat),
                "class": cls if cls != "" else "Unannotated",
                "subclass": sub,
                "pathway": pw,
                "annotated": bool(cls != "" or pw != ""),
            })
        ann_df = pd.DataFrame(ann_rows)
        b.write_table(
            ann_df, level, "metabolite_annotation",
            title="代谢物注释表",
            caption=f"{len(ann_df)} 个代谢物注释：有 class 注释 {int((ann_df['class'] != 'Unannotated').sum())} 个，"
                    f"有通路注释 {int((ann_df['pathway'] != '').sum())} 个；未匹配代谢物标为 Unannotated。",
        )
    else:
        ann_df = _status_table("NOT_APPLICABLE", annotation.get("reason", "未提供注释"),
                               required_columns=annotation.get("required_columns", ""),
                               accepted_inputs=annotation.get("accepted_inputs", ""),
                               n_features=len(features))
        b.write_table(
            ann_df, level, "metabolite_annotation",
            title="代谢物注释表",
            caption="未提供注释输入，代谢物注释表 NOT_APPLICABLE（需要 feature_id + class/pathway 列）。",
        )
    # class / pathway summary tables
    class_summary_df = pd.DataFrame()
    pathway_summary_df = pd.DataFrame()
    if annotation.get("available"):
        cls_series = annotation.get("class")
        if cls_series is not None and (cls_series != "").any():
            counts = cls_series[cls_series != ""].value_counts().sort_values(ascending=False, kind="mergesort")
            class_summary_df = pd.DataFrame({
                "class": counts.index.astype(str), "n_features": counts.to_numpy(dtype=int),
                "pct_features": (counts.to_numpy(dtype=float) / len(features) * 100.0),
            }).reset_index(drop=True)
            b.write_table(
                class_summary_df, level, "annotation_class_summary",
                title="代谢物类别汇总",
                caption=f"{len(class_summary_df)} 个化学/功能类别覆盖 {int(class_summary_df['n_features'].sum())} 个代谢物；"
                        f"最大类别 {class_summary_df['class'].iloc[0]}（n={int(class_summary_df['n_features'].iloc[0])}）。",
            )
        pw_series = annotation.get("pathway")
        if pw_series is not None and (pw_series != "").any():
            counts = pw_series[pw_series != ""].value_counts().sort_values(ascending=False, kind="mergesort")
            pathway_summary_df = pd.DataFrame({
                "pathway": counts.index.astype(str), "n_features": counts.to_numpy(dtype=int),
                "pct_features": (counts.to_numpy(dtype=float) / len(features) * 100.0),
            }).reset_index(drop=True)
            b.write_table(
                pathway_summary_df, level, "annotation_pathway_summary",
                title="代谢物通路分类汇总",
                caption=f"{len(pathway_summary_df)} 个注释通路覆盖 {int(pathway_summary_df['n_features'].sum())} 个代谢物；"
                        f"最大通路 {pathway_summary_df['pathway'].iloc[0]}（n={int(pathway_summary_df['n_features'].iloc[0])}）。",
            )
        if len(class_summary_df) == 0:
            class_summary_df = _status_table("NOT_APPLICABLE", "注释未包含 class 列", n_features=len(features))
            b.write_table(class_summary_df, level, "annotation_class_summary",
                          title="代谢物类别汇总", caption="注释未包含 class 列，类别汇总 NOT_APPLICABLE。")
        if len(pathway_summary_df) == 0:
            pathway_summary_df = _status_table("NOT_APPLICABLE", "注释未包含 pathway 列", n_features=len(features))
            b.write_table(pathway_summary_df, level, "annotation_pathway_summary",
                          title="代谢物通路分类汇总", caption="注释未包含 pathway 列，通路分类 NOT_APPLICABLE。")
    else:
        class_summary_df = _status_table("NOT_APPLICABLE", annotation.get("reason", "未提供注释"),
                                         required_columns=annotation.get("required_columns", ""),
                                         n_features=len(features))
        pathway_summary_df = _status_table("NOT_APPLICABLE", annotation.get("reason", "未提供注释"),
                                           required_columns=annotation.get("required_columns", ""),
                                           n_features=len(features))
        b.write_table(class_summary_df, level, "annotation_class_summary",
                      title="代谢物类别汇总", caption="未提供注释输入，类别汇总 NOT_APPLICABLE（不伪造化学类别）。")
        b.write_table(pathway_summary_df, level, "annotation_pathway_summary",
                      title="代谢物通路分类汇总", caption="未提供注释输入，通路分类汇总 NOT_APPLICABLE。")

    # annotation figures
    if annotation.get("available") and len(class_summary_df) and "class" in class_summary_df.columns:
        fig, ax = plt.subplots(figsize=(5.6, 4.8))
        top = class_summary_df.head(6)
        other_n = int(class_summary_df["n_features"].iloc[6:].sum()) if len(class_summary_df) > 6 else 0
        labels = list(top["class"].astype(str))
        vals = list(top["n_features"].astype(int))
        if other_n > 0:
            labels.append("Other")
            vals.append(other_n)
        palette = theme.categorical_palette()
        wedges, _texts, _autotexts = ax.pie(
            vals, labels=labels, autopct=lambda p: f"{p:.1f}%", startangle=90,
            colors=[palette[i % len(palette)] for i in range(len(vals))],
            wedgeprops={"width": 0.42, "edgecolor": "white", "linewidth": 1.0},
            textprops={"fontsize": 7.5},
        )
        ax.set_title(f"Metabolite class composition (n={sum(vals)} annotated)")
        b.save_figure(
            fig, level, "annotation_class_pie",
            title="图：代谢物分类环形饼图",
            caption=f"注释分类覆盖 {sum(vals)} 个代谢物、{len(labels)} 类："
                    + "、".join(f"{l}=n{v}" for l, v in zip(labels, vals)) + "。",
            how_to="环形扇区大小表示各类别代谢物占已注释代谢物的比例；颜色来自统一分类色板。",
            method="读取 --annotations 或输入表 class 列，按类别计数后绘制环形饼图",
            params={"n_classes": len(labels), "n_annotated": int(sum(vals))},
        )
        fig, ax = plt.subplots(figsize=(6.0, max(3.2, 0.34 * len(class_summary_df) + 1.4)))
        ax.barh(range(len(class_summary_df)), class_summary_df["n_features"][::-1],
                color=[theme.categorical_palette()[i % len(theme.categorical_palette())]
                       for i in range(len(class_summary_df))][::-1], alpha=0.9)
        ax.set_yticks(range(len(class_summary_df)))
        ax.set_yticklabels(class_summary_df["class"].astype(str)[::-1], fontsize=7.5)
        ax.set_xlabel("Number of metabolites")
        ax.set_title(f"Metabolite class counts (n={len(features)} features)")
        b.save_figure(
            fig, level, "annotation_class_bar",
            title="图：代谢物分类条形图",
            caption=f"{len(class_summary_df)} 个类别的代谢物数量；最大类别 {class_summary_df['class'].iloc[0]} "
                    f"n={int(class_summary_df['n_features'].iloc[0])}，最小 n={int(class_summary_df['n_features'].iloc[-1])}。",
            how_to="条形长度表示该类别包含的代谢物数量；类别按数量降序排列。",
            method="注释 class 列频数统计",
            params={"n_classes": int(len(class_summary_df))},
        )
    # coverage figure always: honest 0% when absent, real when available
    if annotation.get("available"):
        cov_labels = ["class annotated", "class unannotated", "pathway annotated", "any annotated"]
        cov_vals = [annotation["n_annotated_class"], len(features) - annotation["n_annotated_class"],
                    annotation["n_annotated_pathway"], round(annotation["coverage_any_pct"] / 100.0 * len(features))]
        title_txt = "Metabolite annotation coverage"
    else:
        cov_labels = ["annotated", "unannotated (NOT_APPLICABLE)"]
        cov_vals = [0, len(features)]
        title_txt = "Metabolite annotation coverage (NOT_APPLICABLE: no annotation input)"
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    bar_cols = [theme.color("accent"), theme.color("neutral"), theme.categorical(2), theme.categorical(0)]
    ax.bar(range(len(cov_vals)), cov_vals, color=bar_cols[:len(cov_vals)], alpha=0.9)
    for i, v in enumerate(cov_vals):
        ax.text(i, float(v), str(int(v)), ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(cov_labels)))
    ax.set_xticklabels(cov_labels, rotation=20, ha="right", fontsize=7.5)
    ax.set_ylabel("Number of metabolites")
    ax.set_title(title_txt)
    if not annotation.get("available"):
        ax.text(0.5, 0.78, "Required: feature_id + class (optional subclass/pathway)",
                transform=ax.transAxes, ha="center", fontsize=7.5, color=theme.color("muted"))
    b.save_figure(
        fig, level, "annotation_coverage_plot",
        title="图：代谢物注释覆盖率",
        caption=("注释覆盖率：" + f"class {annotation['n_annotated_class']}/{len(features)}"
                f"（{_fmt(annotation['coverage_class_pct'], 1)}%），"
                f"pathway {annotation['n_annotated_pathway']}/{len(features)}；来源 {annotation['source']}。"
                if annotation.get("available") else
                f"未提供注释输入：已注释 0/{len(features)}（0.0%）；需要的列 feature_id, class"
                "（可选 subclass/pathway/pathway_id/pathway_name）；本图诚实显示 0% 覆盖，不伪造类别。"),
        how_to="柱高为已注释/未注释代谢物数量；未提供注释时仅显示 unannotated 柱并标注 NOT_APPLICABLE 及所需列。",
        method="注释输入解析与覆盖率统计；无输入时输出诚实 0% 覆盖",
        params={"available": bool(annotation.get("available")), "n_features": len(features),
                "coverage_class_pct": annotation.get("coverage_class_pct", 0.0)},
    )
    if annotation.get("available") and len(pathway_summary_df) and "pathway" in pathway_summary_df.columns:
        fig, ax = plt.subplots(figsize=(6.2, max(3.0, 0.34 * len(pathway_summary_df) + 1.4)))
        ax.barh(range(len(pathway_summary_df)), pathway_summary_df["n_features"][::-1],
                color=theme.categorical(2), alpha=0.9)
        ax.set_yticks(range(len(pathway_summary_df)))
        ax.set_yticklabels(pathway_summary_df["pathway"].astype(str)[::-1], fontsize=7.5)
        ax.set_xlabel("Number of metabolites")
        ax.set_title("Metabolite pathway classification (annotation)")
        b.save_figure(
            fig, level, "annotation_pathway_bar",
            title="图：代谢物通路分类条形图",
            caption=f"注释通路分类：{len(pathway_summary_df)} 个通路覆盖 "
                    f"{int(pathway_summary_df['n_features'].sum())} 个代谢物；"
                    f"最大通路 {pathway_summary_df['pathway'].iloc[0]} n={int(pathway_summary_df['n_features'].iloc[0])}。",
            how_to="条形长度表示注释到该通路的代谢物数量；仅来自用户提供的注释，不推断通路。",
            method="注释 pathway 列频数统计",
            params={"n_pathways": int(len(pathway_summary_df))},
        )
    if annotation.get("available"):
        mark("annotation", True)
    else:
        mark("annotation", False, annotation.get("reason", "未提供注释"))
    mark("quant_summary", True)
    return {"figures": len(b.figures), "tables": len(b.tables)}


def processed_feature_summary_for(ctx: dict[str, Any]) -> pd.DataFrame:
    processed: pd.DataFrame = ctx["processed"]
    all_samples = list(processed.columns)
    rows = []
    for feat in processed.index:
        vals = processed.loc[feat, all_samples].to_numpy(dtype=float)
        rows.append({
            "feature_id": str(feat),
            "n_samples": int(len(vals)),
            "mean_log2": float(np.mean(vals)),
            "median_log2": float(np.median(vals)),
            "sd_log2": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
            "variance_log2": float(np.var(vals, ddof=1)) if len(vals) > 1 else np.nan,
            "min_log2": float(np.min(vals)),
            "max_log2": float(np.max(vals)),
            "range_log2": float(np.max(vals) - np.min(vals)),
            "iqr_log2": float(np.percentile(vals, 75) - np.percentile(vals, 25)),
        })
    df = pd.DataFrame(rows)
    if len(df):
        df["variance_rank"] = df["variance_log2"].rank(ascending=False, method="min").astype(int)
        df = df.sort_values(["variance_log2", "feature_id"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    return df


def _annotation_status_frame(annotation: dict[str, Any]) -> pd.DataFrame:
    if annotation.get("available"):
        return pd.DataFrame([{
            "status": "AVAILABLE", "source": annotation.get("source", ""),
            "n_features": int(annotation.get("n_features", 0)),
            "n_annotated_class": int(annotation.get("n_annotated_class", 0)),
            "n_annotated_pathway": int(annotation.get("n_annotated_pathway", 0)),
            "coverage_class_pct": float(annotation.get("coverage_class_pct", 0.0)),
            "coverage_any_pct": float(annotation.get("coverage_any_pct", 0.0)),
            "required_columns": annotation.get("required_columns", ""),
            "accepted_inputs": annotation.get("accepted_inputs", ""),
            "note": "注释来自用户提供的文件/输入列；未匹配 feature 标为 Unannotated，不推断化学类别。",
        }])
    return pd.DataFrame([{
        "status": "NOT_APPLICABLE", "source": annotation.get("source", ""),
        "n_features": int(annotation.get("n_features", 0)),
        "n_annotated_class": 0, "n_annotated_pathway": 0,
        "coverage_class_pct": 0.0, "coverage_any_pct": 0.0,
        "required_columns": annotation.get("required_columns", ""),
        "accepted_inputs": annotation.get("accepted_inputs", ""),
        "note": annotation.get("reason", "未提供注释输入；不伪造化学类别。"),
    }])


# --------------------------------------------------------------------------- multivariate compute


def _pair_matrix(ctx: dict[str, Any]) -> tuple[pd.DataFrame, np.ndarray, list[str], list[str]]:
    processed: pd.DataFrame = ctx["processed"]
    samples: list[str] = ctx["pair_samples"]
    ref, tgt = ctx["reference"], ctx["target"]
    groups = ctx["pair_groups"]
    X = processed[samples].T.to_numpy(dtype=float)
    y = np.array([1 if str(groups.loc[s]) == tgt else 0 for s in samples], dtype=int)
    return processed, X, y, samples


def _make_folds(y: np.ndarray, n_splits: int, seed: int, repeat: int = 0) -> list[tuple[np.ndarray, np.ndarray]]:
    min_class = int(min((y == 0).sum(), (y == 1).sum()))
    ns = max(2, min(int(n_splits), min_class))
    skf = StratifiedKFold(n_splits=ns, shuffle=True, random_state=int(seed) + int(repeat))
    return list(skf.split(np.zeros((len(y), 1)), y))


def _pls_select_components(X: np.ndarray, y: np.ndarray, max_comp: int, seed: int) -> int:
    min_class = int(min((y == 0).sum(), (y == 1).sum()))
    if min_class < 2:
        return 1
    max_comp = max(1, min(int(max_comp), X.shape[1], X.shape[0] - 2, min_class))
    n_splits = max(2, min(3, min_class))
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=int(seed))
    best_comp, best_score = 1, -1.0
    for comp in range(1, max_comp + 1):
        scores = []
        for tr, te in skf.split(X, y):
            scaler = StandardScaler().fit(X[tr])
            Xtr = scaler.transform(X[tr])
            Xte = scaler.transform(X[te])
            try:
                pls = PLSRegression(n_components=comp, scale=False).fit(Xtr, y[tr])
                pred = pls.predict(Xte).ravel()
                scores.append(balanced_accuracy_score(y[te], (pred >= 0.5).astype(int)))
            except Exception:  # noqa: BLE001
                scores.append(0.0)
        score = float(np.mean(scores))
        if score > best_score + 1e-12:
            best_score, best_comp = score, comp
    return int(best_comp)


def _vip_from_pls(pls: PLSRegression) -> np.ndarray:
    w = np.asarray(pls.x_weights_, dtype=float)
    t = np.asarray(pls.x_scores_, dtype=float)
    q = np.asarray(pls.y_loadings_, dtype=float)
    if w.ndim == 1:
        w = w.reshape(-1, 1)
    p = w.shape[0]
    if t.ndim == 1:
        t = t.reshape(-1, 1)
    if q.ndim == 1:
        q = q.reshape(1, -1)
    ssy = np.sum((t ** 2) * (q.reshape(-1, t.shape[1]) ** 2), axis=0) if q.shape[1] == t.shape[1] else np.sum(t ** 2, axis=0)
    norm = float(np.sum(ssy))
    if norm <= 1e-12:
        return np.zeros(p, dtype=float)
    vip = np.sqrt(p * np.sum((w ** 2) * ssy[None, :], axis=1) / norm)
    return np.asarray(vip, dtype=float)


def _plsda_cv_predict(X: np.ndarray, y: np.ndarray, n_folds: int, n_repeats: int,
                      max_components: int, seed: int, samples: list[str],
                      groups: pd.Series) -> dict[str, Any]:
    min_class = int(min((y == 0).sum(), (y == 1).sum()))
    if min_class < 2:
        return {"ok": False, "reason": "两组各至少 2 个样本才能做 PLS-DA 交叉验证"}
    max_comp = max(1, min(int(max_components), X.shape[1], X.shape[0] - 2, min_class))
    n_splits = max(2, min(int(n_folds), min_class))
    fold_rows = []
    preds_all, y_all = [], []
    oof_sum = np.zeros(len(y), dtype=float)
    oof_cnt = np.zeros(len(y), dtype=float)
    for rep in range(int(n_repeats)):
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=int(seed) + rep)
        for fold, (tr, te) in enumerate(skf.split(X, y), start=1):
            scaler = StandardScaler().fit(X[tr])
            Xtr = scaler.transform(X[tr])
            Xte = scaler.transform(X[te])
            comp = _pls_select_components(Xtr, y[tr], max_comp, int(seed) + 100 * rep + fold)
            pls = PLSRegression(n_components=comp, scale=False).fit(Xtr, y[tr])
            pred = pls.predict(Xte).ravel()
            yhat = (pred >= 0.5).astype(int)
            cm = confusion_matrix(y[te], yhat, labels=[0, 1])
            tn, fp, fn, tp = (int(cm[0, 0]), int(cm[0, 1]), int(cm[1, 0]), int(cm[1, 1]))
            sens = tp / (tp + fn) if (tp + fn) > 0 else np.nan
            spec = tn / (tn + fp) if (tn + fp) > 0 else np.nan
            fold_rows.append({
                "repeat": rep + 1, "fold": fold, "n_components": int(comp),
                "balanced_accuracy": _r(balanced_accuracy_score(y[te], yhat), 6),
                "sensitivity_target": _r(sens, 6),
                "specificity_reference": _r(spec, 6),
                "n_test": int(len(te)),
            })
            preds_all.extend(pred.tolist())
            y_all.extend(y[te].tolist())
            oof_sum[te] += pred
            oof_cnt[te] += 1.0
    folds_df = pd.DataFrame(fold_rows)
    preds_arr = np.array(preds_all, dtype=float)
    y_arr = np.array(y_all, dtype=float)
    ss_res = float(((y_arr - preds_arr) ** 2).sum())
    ss_tot = float(((y_arr - y_arr.mean()) ** 2).sum())
    cv_q2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    oof = oof_sum / np.where(oof_cnt > 0, oof_cnt, 1.0)
    oof_df = pd.DataFrame({
        "sample": samples, "group": [str(groups.loc[s]) for s in samples],
        "y_true": y.astype(int), "oof_prob": oof,
    })
    return {
        "ok": True, "folds_df": folds_df, "oof_df": oof_df, "oof_prob": oof,
        "cv_q2": float(cv_q2), "n_splits": n_splits, "n_repeats": int(n_repeats),
        "balanced_accuracy_mean": float(folds_df["balanced_accuracy"].mean()),
        "balanced_accuracy_sd": float(folds_df["balanced_accuracy"].std(ddof=1)) if len(folds_df) > 1 else float("nan"),
        "sensitivity_mean": float(folds_df["sensitivity_target"].mean()),
        "specificity_mean": float(folds_df["specificity_reference"].mean()),
        "n_components_chosen": [int(c) for c in folds_df["n_components"].tolist()],
        "max_components": int(max_comp),
    }


def _plsda_analysis(ctx: dict[str, Any]) -> dict[str, Any]:
    processed, X, y, samples = _pair_matrix(ctx)
    seed = int(ctx["seed"])
    existing_params = {}
    if isinstance(ctx.get("existing_json"), dict):
        existing_params = ctx["existing_json"].get("params") or {}
    n_folds = int(existing_params.get("cv_folds", 5))
    n_repeats = int(existing_params.get("cv_repeats", 1))
    max_components = 3
    cv = _plsda_cv_predict(X, y, n_folds, n_repeats, max_components, seed, samples, ctx["pair_groups"])
    if not cv.get("ok"):
        return {"ok": False, "reason": cv.get("reason", "PLS-DA 不适用")}
    scaler_all = StandardScaler().fit(X)
    Xs = scaler_all.transform(X)
    max_comp_full = max(1, min(max_components, Xs.shape[1], Xs.shape[0] - 2, int(min((y == 0).sum(), (y == 1).sum()))))
    comp_full = _pls_select_components(Xs, y, max_comp_full, seed + 999)
    pls = PLSRegression(n_components=comp_full, scale=False).fit(Xs, y)
    scores = np.asarray(pls.x_scores_, dtype=float)
    if scores.ndim == 1:
        scores = scores.reshape(-1, 1)
    loadings = np.asarray(pls.x_loadings_, dtype=float)
    if loadings.ndim == 1:
        loadings = loadings.reshape(-1, 1)
    weights = np.asarray(pls.x_weights_, dtype=float)
    if weights.ndim == 1:
        weights = weights.reshape(-1, 1)
    pred_full = pls.predict(Xs).ravel()
    y_hat = (pred_full >= 0.5).astype(int)
    in_sample_ba = float(balanced_accuracy_score(y, y_hat))
    ss_tot_y = float(((y - y.mean()) ** 2).sum())
    r2y = 1.0 - float(((y - pred_full) ** 2).sum()) / ss_tot_y if ss_tot_y > 0 else 0.0
    Xhat = scores @ loadings.T
    ss_tot_x = float(np.sum(Xs ** 2))
    r2x = 1.0 - float(np.sum((Xs - Xhat) ** 2)) / ss_tot_x if ss_tot_x > 0 else 0.0
    vip = _vip_from_pls(pls)
    features = list(processed.index)
    k = comp_full
    pc_names = [f"component_{i + 1}" for i in range(k)]
    scores_df = pd.DataFrame(scores, columns=pc_names)
    scores_df.insert(0, "sample", samples)
    scores_df.insert(1, "group", [str(ctx["pair_groups"].loc[s]) for s in samples])
    loadings_df = pd.DataFrame(loadings, index=features, columns=[f"loading_{i + 1}" for i in range(k)])
    weights_df = pd.DataFrame(weights, index=features, columns=[f"weight_{i + 1}" for i in range(k)])
    loadings_df.insert(0, "feature_id", loadings_df.index.astype(str))
    loadings_df = loadings_df.reset_index(drop=True)
    for i in range(k):
        loadings_df[f"weight_{i + 1}"] = weights[:, i]
    vip_df = pd.DataFrame({
        "feature_id": features, "VIP": vip,
        "rank": (-vip).argsort(kind="mergesort").argsort(kind="mergesort") + 1,
    }).sort_values(["VIP", "feature_id"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    # permutation test
    rng = np.random.default_rng(seed + 7001)
    fold_indices = _make_folds(y, n_folds, seed, repeat=0)
    scaled_folds = []
    for tr, te in fold_indices:
        sc = StandardScaler().fit(X[tr])
        scaled_folds.append((tr, te, sc.transform(X[tr]), sc.transform(X[te])))
    def _cv_q2_fixed(y_labels: np.ndarray) -> float:
        preds = np.zeros(len(y_labels), dtype=float)
        for tr, te, Xtr, Xte in scaled_folds:
            try:
                m = PLSRegression(n_components=comp_full, scale=False).fit(Xtr, y_labels[tr])
                preds[te] = m.predict(Xte).ravel()
            except Exception:  # noqa: BLE001
                preds[te] = float(np.mean(y_labels[tr]))
        ss_res = float(((y_labels - preds) ** 2).sum())
        ss_tot = float(((y_labels - y_labels.mean()) ** 2).sum())
        return 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    q2_obs_fixed = _cv_q2_fixed(y)
    perm_rows = []
    null_r2y, null_q2 = [], []
    for perm_i in range(N_PERMUTATIONS):
        yp = rng.permutation(y)
        try:
            pls_p = PLSRegression(n_components=comp_full, scale=False).fit(Xs, yp)
            pred_p = pls_p.predict(Xs).ravel()
            ss_tot = float(((yp - yp.mean()) ** 2).sum())
            r2y_p = 1.0 - float(((yp - pred_p) ** 2).sum()) / ss_tot if ss_tot > 0 else 0.0
        except Exception:  # noqa: BLE001
            r2y_p = float("nan")
        q2_p = _cv_q2_fixed(yp)
        null_r2y.append(float(r2y_p))
        null_q2.append(float(q2_p))
        perm_rows.append({"permutation": perm_i + 1, "r2y_perm": r2y_p, "q2_perm": q2_p,
                          "observed_r2y": r2y, "observed_q2": q2_obs_fixed})
    perm_df = pd.DataFrame(perm_rows)
    null_r2y_arr = np.asarray(null_r2y, dtype=float)
    null_q2_arr = np.asarray(null_q2, dtype=float)
    p_perm_r2y = float((1 + int(np.sum(null_r2y_arr >= r2y - 1e-12))) / (N_PERMUTATIONS + 1))
    p_perm_q2 = float((1 + int(np.sum(null_q2_arr >= q2_obs_fixed - 1e-12))) / (N_PERMUTATIONS + 1))
    metrics_df = pd.DataFrame([{
        "method": "PLS-DA (sklearn PLSRegression, 1 target indicator, auto-scaled)",
        "reference": ctx["reference"], "target": ctx["target"],
        "n_samples": int(len(samples)), "n_features": int(len(features)),
        "n_components": int(k), "cv_folds": int(cv["n_splits"]), "cv_repeats": int(cv["n_repeats"]),
        "balanced_accuracy_mean": _r(cv["balanced_accuracy_mean"], 6),
        "balanced_accuracy_sd": _r(cv["balanced_accuracy_sd"], 6),
        "sensitivity_target_mean": _r(cv["sensitivity_mean"], 6),
        "specificity_reference_mean": _r(cv["specificity_mean"], 6),
        "cv_q2": _r(cv["cv_q2"], 6),
        "permutation_observed_q2": _r(q2_obs_fixed, 6),
        "r2x": _r(r2x, 6), "r2y": _r(r2y, 6),
        "in_sample_balanced_accuracy": _r(in_sample_ba, 6),
        "permutation_n": int(N_PERMUTATIONS),
        "permutation_p_q2": _r(p_perm_q2, 6),
        "permutation_p_r2y": _r(p_perm_r2y, 6),
        "leakage_guard": "scaler + inner-CV component choice fitted on training folds only",
        "vip_method": "VIP = sqrt(p * sum_a(SSY_a * w_ja^2 / ||w_a||^2) / sum_a SSY_a)",
    }])
    return {
        "ok": True, "metrics_df": metrics_df, "folds_df": cv["folds_df"], "scores_df": scores_df,
        "oof_df": cv["oof_df"], "oof_prob": cv["oof_prob"], "loadings_df": loadings_df,
        "vip_df": vip_df, "perm_df": perm_df, "null_r2y": null_r2y_arr, "null_q2": null_q2_arr,
        "scores": scores, "loadings": loadings, "y": y, "comp": int(k),
        "r2y": float(r2y), "r2x": float(r2x), "cv_q2": float(cv["cv_q2"]),
        "q2_obs_fixed": float(q2_obs_fixed), "p_perm_q2": p_perm_q2, "p_perm_r2y": p_perm_r2y,
        "balanced_accuracy_mean": float(cv["balanced_accuracy_mean"]),
        "in_sample_balanced_accuracy": float(in_sample_ba),
        "vip": vip, "features": features, "samples": samples,
        "cv_folds_n": int(cv["n_splits"]), "cv_repeats": int(cv["n_repeats"]),
    }


# --------------------------------------------------------------------------- OPLS-DA (true OPLS)


def _opls_fit(X: np.ndarray, y: np.ndarray, n_ortho: int = 1) -> dict[str, Any] | None:
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    if X.ndim != 2 or X.shape[0] < 3 or X.shape[1] < 1:
        return None
    n, p = X.shape
    x_mean = X.mean(axis=0)
    y_mean = float(y.mean())
    Xc = X - x_mean
    yc = y - y_mean
    if float(np.sum(yc ** 2)) <= 1e-12:
        return None
    X_work = Xc.copy()
    M = np.eye(p)
    orth: list[dict[str, np.ndarray]] = []
    max_orth = max(0, min(int(n_ortho), p - 1, n - 2))
    for _ in range(max_orth):
        xy = X_work.T @ yc
        nw = float(np.linalg.norm(xy))
        if nw <= 1e-12:
            break
        w = xy / nw
        t = X_work @ w
        tt = float(t @ t)
        if tt <= 1e-12:
            break
        p_load = (X_work.T @ t) / tt
        w_o = p_load - (float(p_load @ w) / max(float(w @ w), 1e-12)) * w
        nwo = float(np.linalg.norm(w_o))
        if nwo <= 1e-12:
            break
        w_o = w_o / nwo
        t_o = X_work @ w_o
        tox = float(t_o @ t_o)
        if tox <= 1e-12:
            break
        p_o = (X_work.T @ t_o) / tox
        orth.append({"w_o": w_o, "t_o": t_o, "p_o": p_o})
        X_work = X_work - np.outer(t_o, p_o)
        M = M @ (np.eye(p) - np.outer(w_o, p_o))
    xy = X_work.T @ yc
    nw = float(np.linalg.norm(xy))
    if nw <= 1e-12:
        return None
    w_pred = xy / nw
    t_deflated = X_work @ w_pred
    tt = float(t_deflated @ t_deflated)
    if tt <= 1e-12:
        return None
    p_pred = (X_work.T @ t_deflated) / tt
    b = float(t_deflated @ yc) / tt
    w_transport = M @ w_pred
    t_pred = Xc @ w_transport
    Xhat = np.outer(t_deflated, p_pred) + sum((np.outer(o["t_o"], o["p_o"]) for o in orth), np.zeros_like(Xc))
    sse_x = float(np.sum((Xc - Xhat) ** 2))
    sst_x = float(np.sum(Xc ** 2))
    r2x = 1.0 - sse_x / sst_x if sst_x > 0 else 0.0
    yhat = y_mean + b * t_pred
    sse_y = float(np.sum((yc - b * t_pred) ** 2))
    sst_y = float(np.sum(yc ** 2))
    r2y = 1.0 - sse_y / sst_y if sst_y > 0 else 0.0
    wnorm = max(float(w_pred @ w_pred), 1e-12)
    vip = np.sqrt(p * (w_pred ** 2) / wnorm)
    # correlation loading p(corr) of original centered features with predictive score
    t_std = float(np.std(t_pred))
    p_corr = np.zeros(p, dtype=float)
    if t_std > 1e-12:
        x_std = Xc.std(axis=0)
        safe_xstd = np.where(x_std > 1e-12, x_std, 1.0)
        centered_t = t_pred - t_pred.mean()
        p_corr = (Xc / safe_xstd).T @ (centered_t / t_std) / max(n, 1)
        p_corr = np.asarray(p_corr, dtype=float)
    orth_scores = [o["t_o"] for o in orth]
    return {
        "x_mean": x_mean, "y_mean": y_mean, "w_pred": w_pred, "w_transport": w_transport,
        "p_pred": p_pred, "p_corr": p_corr, "t_pred": t_pred, "t_deflated": t_deflated,
        "t_o": orth_scores, "orth": orth, "b": b, "vip": vip, "r2x": float(r2x),
        "r2y": float(r2y), "n_ortho": int(len(orth)), "p": p,
    }


def _opls_predict(model: dict[str, Any], X_new: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    X_new = np.asarray(X_new, dtype=float)
    Xc = X_new - model["x_mean"]
    t_pred = Xc @ model["w_transport"]
    return model["y_mean"] + model["b"] * t_pred, t_pred


def _opls_analysis(ctx: dict[str, Any]) -> dict[str, Any]:
    processed, X, y, samples = _pair_matrix(ctx)
    features = list(processed.index)
    p = X.shape[1]
    if p < 2:
        return {"ok": False, "reason": "特征数 <2，无法提取正交成分（OPLS-DA NOT_APPLICABLE）"}
    seed = int(ctx["seed"])
    n_folds = 5
    if isinstance(ctx.get("existing_json"), dict):
        n_folds = int((ctx["existing_json"].get("params") or {}).get("cv_folds", 5))
    min_class = int(min((y == 0).sum(), (y == 1).sum()))
    n_splits = max(2, min(n_folds, min_class))
    folds = _make_folds(y, n_splits, seed, repeat=0)
    scaled_folds = []
    for tr, te in folds:
        sc = StandardScaler().fit(X[tr])
        scaled_folds.append((tr, te, sc.transform(X[tr]), sc.transform(X[te])))
    scaler_all = StandardScaler().fit(X)
    Xs = scaler_all.transform(X)
    max_orth_candidates = [k for k in (1, 2, 3) if k <= max(1, p - 1) and k <= max(1, n_splits * 4)]
    if not max_orth_candidates:
        max_orth_candidates = [1]
    candidate_rows = []
    cv_results: dict[int, dict[str, Any]] = {}
    for ao in max_orth_candidates:
        oof = np.zeros(len(y), dtype=float)
        ok = True
        for tr, te, Xtr, Xte in scaled_folds:
            model = _opls_fit(Xtr, y[tr], n_ortho=ao)
            if model is None:
                ok = False
                break
            pred, _t = _opls_predict(model, Xte)
            oof[te] = pred
        if not ok:
            continue
        ss_res = float(((y - oof) ** 2).sum())
        ss_tot = float(((y - y.mean()) ** 2).sum())
        q2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
        ba = float(balanced_accuracy_score(y, (oof >= 0.5).astype(int)))
        cv_results[ao] = {"oof": oof, "q2": q2, "ba": ba}
        candidate_rows.append({"n_orthogonal": int(ao), "balanced_accuracy": _r(ba, 6),
                               "cv_q2": _r(q2, 6), "selected": False})
    if not cv_results:
        return {"ok": False, "reason": "OPLS-DA 拟合失败（可能为常数/退化数据）"}
    # choose by balanced accuracy then Q2, tie smaller n_ortho
    best_ao = max(cv_results.keys(), key=lambda k: (round(cv_results[k]["ba"], 12), round(cv_results[k]["q2"], 12), -k))
    for row in candidate_rows:
        row["selected"] = bool(row["n_orthogonal"] == best_ao)
    model = _opls_fit(Xs, y, n_ortho=best_ao)
    if model is None:
        return {"ok": False, "reason": "OPLS-DA 全数据拟合失败"}
    n_ortho = model["n_ortho"]
    oof = cv_results[best_ao]["oof"]
    q2 = float(cv_results[best_ao]["q2"])
    ba = float(cv_results[best_ao]["ba"])
    # full fold table with chosen n_ortho and fold-level metrics
    fold_rows = []
    fold_preds = np.zeros(len(y), dtype=float)
    for fold_i, (tr, te, Xtr, Xte) in enumerate(scaled_folds, start=1):
        m_f = _opls_fit(Xtr, y[tr], n_ortho=best_ao)
        if m_f is None:
            continue
        pred, _t = _opls_predict(m_f, Xte)
        fold_preds[te] = pred
        yhat = (pred >= 0.5).astype(int)
        cm = confusion_matrix(y[te], yhat, labels=[0, 1])
        tn, fp, fn, tp = int(cm[0, 0]), int(cm[0, 1]), int(cm[1, 0]), int(cm[1, 1])
        fold_rows.append({
            "repeat": 1, "fold": fold_i, "n_orthogonal": int(n_ortho),
            "balanced_accuracy": _r(balanced_accuracy_score(y[te], yhat), 6),
            "sensitivity_target": _r(tp / (tp + fn) if (tp + fn) > 0 else np.nan, 6),
            "specificity_reference": _r(tn / (tn + fp) if (tn + fp) > 0 else np.nan, 6),
            "n_test": int(len(te)),
        })
    folds_df = pd.DataFrame(fold_rows)
    t_pred = model["t_pred"]
    t_orth = model["t_o"][0] if model["t_o"] else np.zeros_like(t_pred)
    scores_df = pd.DataFrame({
        "sample": samples, "group": [str(ctx["pair_groups"].loc[s]) for s in samples],
        "predictive_score": t_pred,
        **({f"orthogonal_score_{i + 1}": o for i, o in enumerate(model["t_o"])}),
    })
    oof_df = pd.DataFrame({
        "sample": samples, "group": [str(ctx["pair_groups"].loc[s]) for s in samples],
        "y_true": y.astype(int), "oof_prob": oof,
    })
    loadings_df = pd.DataFrame({
        "feature_id": features,
        "predictive_loading": model["p_pred"],
        "predictive_weight": model["w_pred"],
        "p_corr": model["p_corr"],
        "VIP": model["vip"],
    })
    loadings_df["rank_vip"] = (-loadings_df["VIP"]).argsort(kind="mergesort").argsort(kind="mergesort") + 1
    loadings_df = loadings_df.sort_values(["VIP", "feature_id"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    splot_df = loadings_df[["feature_id", "predictive_loading", "p_corr", "VIP"]].copy()
    vip_df = loadings_df[["feature_id", "VIP", "rank_vip"]].rename(columns={"rank_vip": "rank"}).copy()
    # permutation test (fixed model complexity n_ortho, fixed folds)
    rng = np.random.default_rng(seed + 8001)
    perm_rows = []
    null_r2y, null_q2 = [], []
    for perm_i in range(N_PERMUTATIONS):
        yp = rng.permutation(y)
        try:
            m_p = _opls_fit(Xs, yp, n_ortho=n_ortho)
            r2y_p = float(m_p["r2y"]) if m_p is not None else float("nan")
        except Exception:  # noqa: BLE001
            r2y_p = float("nan")
        oof_p = np.zeros(len(y), dtype=float)
        try:
            for tr, te, Xtr, Xte in scaled_folds:
                mf = _opls_fit(Xtr, yp[tr], n_ortho=n_ortho)
                if mf is None:
                    oof_p[te] = float(np.mean(yp[tr]))
                else:
                    pred, _t = _opls_predict(mf, Xte)
                    oof_p[te] = pred
            ss_tot = float(((yp - yp.mean()) ** 2).sum())
            q2_p = 1.0 - float(((yp - oof_p) ** 2).sum()) / ss_tot if ss_tot > 0 else float("nan")
        except Exception:  # noqa: BLE001
            q2_p = float("nan")
        null_r2y.append(r2y_p)
        null_q2.append(q2_p)
        perm_rows.append({"permutation": perm_i + 1, "r2y_perm": r2y_p, "q2_perm": q2_p,
                          "observed_r2y": model["r2y"], "observed_q2": q2})
    perm_df = pd.DataFrame(perm_rows)
    null_r2y_arr = np.asarray(null_r2y, dtype=float)
    null_q2_arr = np.asarray(null_q2, dtype=float)
    p_perm_r2y = float((1 + int(np.nansum(null_r2y_arr >= model["r2y"] - 1e-12))) / (N_PERMUTATIONS + 1))
    p_perm_q2 = float((1 + int(np.nansum(null_q2_arr >= q2 - 1e-12))) / (N_PERMUTATIONS + 1))
    metrics_df = pd.DataFrame([{
        "method": "OPLS-DA (Trygg-Wold NIPALS: 1 predictive + n orthogonal components, auto-scaled)",
        "reference": ctx["reference"], "target": ctx["target"],
        "n_samples": int(len(samples)), "n_features": int(p),
        "n_predictive": 1, "n_orthogonal": int(n_ortho),
        "n_orthogonal_candidates": ";".join(str(k) for k in max_orth_candidates),
        "cv_folds": int(n_splits), "cv_repeats": 1,
        "balanced_accuracy_mean": _r(ba, 6),
        "balanced_accuracy_sd": _r(float(folds_df["balanced_accuracy"].std(ddof=1)) if len(folds_df) > 1 else np.nan, 6),
        "sensitivity_target_mean": _r(float(folds_df["sensitivity_target"].mean()) if len(folds_df) else np.nan, 6),
        "specificity_reference_mean": _r(float(folds_df["specificity_reference"].mean()) if len(folds_df) else np.nan, 6),
        "cv_q2": _r(q2, 6),
        "r2x": _r(model["r2x"], 6), "r2y": _r(model["r2y"], 6),
        "in_sample_balanced_accuracy": _r(balanced_accuracy_score(y, (model["y_mean"] + model["b"] * t_pred >= 0.5).astype(int)), 6),
        "permutation_n": int(N_PERMUTATIONS),
        "permutation_p_q2": _r(p_perm_q2, 6),
        "permutation_p_r2y": _r(p_perm_r2y, 6),
        "vip_method": "VIP = sqrt(p * w_pred_j^2 / ||w_pred||^2) from the predictive component",
        "orthogonal_component_selection": "outer-CV balanced accuracy (tie: Q2, then smaller n_orthogonal)",
    }])
    comparison_df = pd.DataFrame(candidate_rows)
    return {
        "ok": True, "metrics_df": metrics_df, "comparison_df": comparison_df,
        "folds_df": folds_df, "scores_df": scores_df, "oof_df": oof_df,
        "oof_prob": oof, "loadings_df": loadings_df, "splot_df": splot_df,
        "vip_df": vip_df, "perm_df": perm_df, "null_r2y": null_r2y_arr,
        "null_q2": null_q2_arr, "model": model, "n_ortho": int(n_ortho),
        "r2y": float(model["r2y"]), "r2x": float(model["r2x"]), "cv_q2": float(q2),
        "p_perm_q2": p_perm_q2, "p_perm_r2y": p_perm_r2y,
        "balanced_accuracy_mean": ba, "t_pred": t_pred, "t_orth": t_orth,
        "y": y, "features": features, "samples": samples,
        "predictive_loading": model["p_pred"], "p_corr": model["p_corr"],
        "vip": model["vip"], "cv_folds_n": int(n_splits),
    }


def _scatter_groups(ax, x: np.ndarray, y: np.ndarray, labels: np.ndarray,
                    group_levels: list[str], colors: dict[str, str], *, ellipses: bool = True,
                    s: float = 28, label_names: list[str] | None = None) -> None:
    for g in group_levels:
        mask = labels == g
        if not mask.any():
            continue
        col = colors.get(str(g), theme.categorical(0))
        ax.scatter(x[mask], y[mask], s=s, color=col, alpha=0.85, linewidths=0,
                   label=f"{g} (n={int(mask.sum())})")
        if ellipses and int(mask.sum()) >= 3:
            _confidence_ellipse(ax, x[mask], y[mask], col)
        if label_names:
            for idx in np.where(mask)[0]:
                if idx < len(label_names):
                    ax.annotate(str(label_names[idx]), (x[idx], y[idx]), fontsize=5.5,
                                color=theme.color("muted"), alpha=0.8)
    ax.axhline(0, color=theme.color("grid"), lw=0.6, zorder=0)
    ax.axvline(0, color=theme.color("grid"), lw=0.6, zorder=0)


def _score_axes(scores: np.ndarray, seed: int = 123) -> tuple[np.ndarray, np.ndarray, str, str]:
    if scores.ndim == 1:
        scores = scores.reshape(-1, 1)
    if scores.shape[1] >= 2:
        return scores[:, 0], scores[:, 1], "Component 1", "Component 2"
    x = scores[:, 0]
    y = _jitter(len(x), seed, scale=0.12)
    return x, y, "Component 1", "jitter (1 component)"


def _level_diff(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any]:
    level = LEVEL_DIFF
    processed: pd.DataFrame = ctx["processed"]
    meta: pd.DataFrame = ctx["meta"]
    meta_bio: pd.DataFrame = ctx["meta_bio"]
    group_col: str = ctx["group_col"]
    bio_samples: list[str] = ctx["bio_samples"]
    pair_samples: list[str] = ctx["pair_samples"]
    pair_groups: pd.Series = ctx["pair_groups"]
    ref, tgt = ctx["reference"], ctx["target"]
    alpha = float(ctx["alpha"])
    seed = int(ctx["seed"])
    features = list(processed.index)
    mark = ctx["_mark"]
    pca = ctx["pca"]
    group_levels_bio = ctx["group_levels"]
    bio_colors = _group_color_map(group_levels_bio)

    # ------------------------------------------------ PCA
    if pca is not None:
        var_df = pca["variance"].copy()
        b.write_table(
            var_df, level, "pca_variance",
            title="PCA 方差解释",
            caption=f"auto-scaled PCA（n={pca['n_samples']} 样本，p={pca['n_features']} 代谢物）："
                    f"PC1 解释 {_fmt(var_df['variance_explained'].iloc[0], 2)}%，"
                    + (f"PC2 解释 {_fmt(var_df['variance_explained'].iloc[1], 2)}%，" if len(var_df) > 1 else "")
                    + f"前 {min(5, len(var_df))} 个主成分累计 {_fmt(var_df['cumulative'].iloc[min(4, len(var_df)-1)], 2)}%。",
        )
        scores_out = pca["scores"].copy()
        # attach outlier metrics
        out_map = pca["outliers"].set_index("sample")
        for col in ("mahalanobis_distance", "outlier_flag"):
            if col in out_map.columns:
                scores_out[col] = scores_out["sample"].map(out_map[col])
        b.write_table(
            scores_out, level, "pca_scores",
            title="PCA 样本得分表",
            caption=f"{pca['n_samples']} 个生物学样本在前 {pca['k']} 个主成分的得分；"
                    f"PC1/PC2 方差解释 {_fmt(var_df['variance_explained'].iloc[0], 2)}%/"
                    f"{_fmt(var_df['variance_explained'].iloc[1], 2) if len(var_df) > 1 else 'NA'}%。",
        )
        load_df = pca["loadings"].copy()
        load_df.insert(0, "feature_id", load_df.index.astype(str))
        load_df = load_df.reset_index(drop=True)
        b.write_table(
            load_df, level, "pca_loadings",
            title="PCA 代谢物载荷表",
            caption=f"{pca['n_features']} 个代谢物在前 {pca['k']} 个主成分上的载荷；"
                    f"PC1 最大绝对载荷 {_fmt(load_df['PC1'].abs().max())}（{load_df.loc[load_df['PC1'].abs().idxmax(), 'feature_id']}）。",
        )
        # scores 2D
        x = pca["scores"]["PC1"].to_numpy(dtype=float)
        y = pca["scores"]["PC2"].to_numpy(dtype=float) if pca["k"] >= 2 else np.zeros(len(x))
        labels = pca["scores"]["group"].astype(str).to_numpy()
        fig, ax = plt.subplots(figsize=(5.8, 4.8))
        _scatter_groups(ax, x, y, labels, group_levels_bio, bio_colors)
        xv = float(var_df["variance_explained"].iloc[0])
        yv = float(var_df["variance_explained"].iloc[1]) if len(var_df) > 1 else 0.0
        ax.set_xlabel(f"PC1 ({xv:.1f}%)")
        ax.set_ylabel(f"PC2 ({yv:.1f}%)")
        ax.set_title(f"PCA scores (auto-scaled, n={pca['n_samples']})")
        ax.legend(frameon=False, fontsize=7.5)
        b.save_figure(
            fig, level, "pca_scores_2d",
            title="图：PCA 得分图（PC1 vs PC2）",
            caption=f"auto-scaled PCA（n={pca['n_samples']} 生物学样本，p={pca['n_features']} 代谢物）；"
                    f"PC1={xv:.2f}%，PC2={yv:.2f}%；"
                    + "；".join(f"{g}=n{int((labels == g).sum())}" for g in group_levels_bio)
                    + "；椭圆为各组 95% 置信椭圆（n≥3）。",
            how_to="每个点是一个样本，颜色表示分组；点越分离说明整体代谢谱差异越大，椭圆重叠程度表示组内离散度。PCA 不使用分组信息。",
            method="processed log2 矩阵 auto-scaling（ddof=0）后 SVD；95% 置信椭圆按组协方差 χ² 缩放",
            params={"n_samples": pca["n_samples"], "n_features": pca["n_features"], "pc1_var": xv, "pc2_var": yv},
        )
        if pca["k"] >= 3:
            fig = plt.figure(figsize=(6.0, 5.2))
            ax = fig.add_subplot(111, projection="3d")
            z = pca["scores"]["PC3"].to_numpy(dtype=float)
            for g in group_levels_bio:
                mask = labels == g
                if not mask.any():
                    continue
                ax.scatter(x[mask], y[mask], z[mask], s=24, color=bio_colors.get(str(g), theme.categorical(0)),
                           alpha=0.85, linewidths=0, label=f"{g} (n={int(mask.sum())})")
            ax.set_xlabel(f"PC1 ({xv:.1f}%)", fontsize=8)
            ax.set_ylabel(f"PC2 ({yv:.1f}%)", fontsize=8)
            zv = float(var_df["variance_explained"].iloc[2])
            ax.set_zlabel(f"PC3 ({zv:.1f}%)", fontsize=8)
            ax.set_title(f"PCA 3D scores (n={pca['n_samples']})", fontsize=10)
            ax.legend(frameon=False, fontsize=7)
            b.save_figure(
                fig, level, "pca_scores_3d",
                title="图：PCA 三维得分图（PC1–PC3）",
                caption=f"auto-scaled PCA 前三个主成分：PC1 {xv:.2f}%、PC2 {yv:.2f}%、PC3 {zv:.2f}%；"
                        f"n={pca['n_samples']} 个生物学样本，按分组着色。",
                how_to="三维散点展示样本在前三个主成分空间的位置；组间沿某一主成分分开越明显，说明该方向代谢谱差异越大。",
                method="processed log2 矩阵 auto-scaling 后 SVD 前 3 主成分",
                params={"n_samples": pca["n_samples"], "pc1_var": xv, "pc2_var": yv, "pc3_var": zv},
            )
        # scree
        topv = var_df.head(min(10, len(var_df)))
        fig, ax = plt.subplots(figsize=(5.8, 4.2))
        ax.bar(range(1, len(topv) + 1), topv["variance_explained"], color=theme.categorical(0), alpha=0.88,
               label="variance explained")
        ax.plot(range(1, len(topv) + 1), topv["cumulative"], color=theme.color("accent"), marker="o",
                ms=4, lw=1.4, label="cumulative")
        ax.set_xticks(range(1, len(topv) + 1))
        ax.set_xticklabels([str(c) for c in topv["component"]], fontsize=7)
        ax.set_ylabel("Variance explained (%)")
        ax.set_title(f"PCA scree plot (top {len(topv)} components)")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "pca_scree",
            title="图：PCA 碎石图",
            caption=f"前 {len(topv)} 个主成分的方差解释（%）与累计（%）；"
                    f"PC1 {_fmt(topv['variance_explained'].iloc[0], 2)}%，"
                    f"前 5 个累计 {_fmt(topv['cumulative'].iloc[min(4, len(topv)-1)], 2)}%。",
            how_to="柱高为单个主成分解释的方差比例，折线为累计比例；用于判断保留多少主成分能代表整体变异。",
            method="auto-scaled PCA 特征值/总方差",
            params={"n_components_shown": int(len(topv))},
        )
        # loadings plot
        if pca["k"] >= 2:
            lx = pca["loadings"]["PC1"].to_numpy(dtype=float)
            ly = pca["loadings"]["PC2"].to_numpy(dtype=float)
            mag = np.sqrt(lx ** 2 + ly ** 2)
            fig, ax = plt.subplots(figsize=(5.8, 4.8))
            ax.scatter(lx, ly, s=22, color=theme.categorical(0), alpha=0.85, linewidths=0)
            for idx in np.argsort(mag)[::-1][:12]:
                ax.annotate(str(load_df["feature_id"].iloc[idx]), (lx[idx], ly[idx]), fontsize=6,
                            color=theme.color("ink"))
            ax.axhline(0, color=theme.color("grid"), lw=0.6)
            ax.axvline(0, color=theme.color("grid"), lw=0.6)
            ax.set_xlabel("PC1 loading")
            ax.set_ylabel("PC2 loading")
            ax.set_title(f"PCA loadings (PC1 vs PC2, top labels)")
            b.save_figure(
                fig, level, "pca_loadings",
                title="图：PCA 载荷图（PC1 vs PC2）",
                caption=f"{pca['n_features']} 个代谢物在 PC1/PC2 上的载荷；标注模长最大的前 12 个代谢物；"
                        f"PC1/PC2 载荷最大绝对值分别为 {_fmt(np.max(np.abs(lx)))}/{_fmt(np.max(np.abs(ly)))}。",
                how_to="每个点是一个代谢物，离原点越远表示该代谢物对相应主成分贡献越大；标注为贡献最大的代谢物名称。",
                method="auto-scaled PCA 载荷（eigenvector × sqrt(eigenvalue)）",
                params={"n_features": pca["n_features"]},
            )
            # biplot
            fig, ax = plt.subplots(figsize=(6.2, 5.2))
            _scatter_groups(ax, x, y, labels, group_levels_bio, bio_colors, s=22)
            scx = max(float(np.max(np.abs(x))), 1e-9)
            scy = max(float(np.max(np.abs(y))), 1e-9)
            lmax = max(float(np.max(np.abs(lx))), float(np.max(np.abs(ly))), 1e-9)
            top_idx = np.argsort(mag)[::-1][:8]
            for idx in top_idx:
                ax.arrow(0, 0, float(lx[idx]) / lmax * scx * 0.8, float(ly[idx]) / lmax * scy * 0.8,
                         color=theme.color("accent"), lw=0.9, head_width=scx * 0.025,
                         length_includes_head=True, alpha=0.8, zorder=5)
                ax.annotate(str(load_df["feature_id"].iloc[idx]),
                            (float(lx[idx]) / lmax * scx * 0.84, float(ly[idx]) / lmax * scy * 0.84),
                            fontsize=6.2, color=theme.color("accent"))
            ax.set_xlabel(f"PC1 ({xv:.1f}%)")
            ax.set_ylabel(f"PC2 ({yv:.1f}%)")
            ax.set_title(f"PCA biplot (scores + top {len(top_idx)} loadings)")
            ax.legend(frameon=False, fontsize=7, loc="best")
            b.save_figure(
                fig, level, "pca_biplot",
                title="图：PCA 双标图（得分 + 载荷箭头）",
                caption=f"样本得分（点，按分组着色）与载荷模长前 {len(top_idx)} 的代谢物箭头叠加；"
                        f"PC1 {xv:.2f}%、PC2 {yv:.2f}%，n={pca['n_samples']}。",
                how_to="点越靠拢箭头方向，说明该样本在该代谢物上相对更高；箭头越长表示该代谢物对 PC1/PC2 的贡献越大。",
                method="auto-scaled PCA scores 与 loadings 同图；箭头按两组坐标最大值缩放",
                params={"n_samples": pca["n_samples"], "n_arrows": int(len(top_idx))},
            )
        if len(ctx["qc_samples"]) >= 1:
            try:
                qc_samples = ctx["qc_samples"]
                Xqc = processed[qc_samples].T.to_numpy(dtype=float)
                Xqc_s = (Xqc - pca["mean"]) / pca["std"]
                scores_qc = Xqc_s @ pca["components"]
                fig, ax = plt.subplots(figsize=(5.8, 4.8))
                ax.scatter(x, y, s=18, color=theme.color("neutral"), alpha=0.6, linewidths=0,
                           label=f"biological (n={len(x)})")
                ax.scatter(scores_qc[:, 0], scores_qc[:, 1] if scores_qc.shape[1] >= 2 else np.zeros(len(scores_qc)),
                           s=42, marker="D", color=theme.color("accent"), edgecolors="white",
                           linewidths=0.5, label=f"QC (n={len(qc_samples)})")
                for idx in np.where(np.arange(len(x)) < 0)[0]:
                    pass
                ax.set_xlabel(f"PC1 ({xv:.1f}%)")
                ax.set_ylabel(f"PC2 ({yv:.1f}%)")
                ax.set_title("PCA projection of QC samples")
                ax.legend(frameon=False, fontsize=8)
                b.save_figure(
                    fig, level, "pca_qc_projection",
                    title="图：QC 样本 PCA 投影",
                    caption=f"将 {len(qc_samples)} 个 QC 样本按生物学样本 PCA 的均值/标准差参数投影到 PC1-PC2；"
                            f"生物样本 n={pca['n_samples']}。QC 点应聚集且位于生物样本附近。",
                    how_to="菱形为 QC 样本，圆点为生物学样本；QC 点紧密聚集且不偏离整体说明进样稳定性好。",
                    method="训练集（生物学样本）auto-scaling 参数投影 QC 样本到 PCA 主成分空间",
                    params={"n_qc": len(qc_samples), "n_bio": pca["n_samples"]},
                )
            except Exception:  # noqa: BLE001
                pass
        mark("pca", True)
    else:
        mark("pca", False, "样本数 <2 或特征数 <1；PCA NOT_APPLICABLE")
        for name, title in (("pca_variance", "PCA 方差解释"), ("pca_scores", "PCA 样本得分表"),
                            ("pca_loadings", "PCA 代谢物载荷表")):
            b.write_table(_status_table("NOT_APPLICABLE", "样本或特征不足，PCA 不适用"),
                          level, name, title=title, caption="样本/特征不足，PCA NOT_APPLICABLE。")

    # ------------------------------------------------ PLS-DA / OPLS-DA
    pls_res: dict[str, Any] | None = None
    opls_res: dict[str, Any] | None = None
    pair_colors = _group_color_map([ref, tgt] if ref and tgt else group_levels_bio)
    if ctx["pair_ready"]:
        try:
            pls_res = _plsda_analysis(ctx)
        except Exception as exc:  # noqa: BLE001
            pls_res = {"ok": False, "reason": f"PLS-DA 计算异常：{type(exc).__name__}"}
        if not pls_res.get("ok"):
            mark("plsda", False, pls_res.get("reason", "PLS-DA 不适用"))
            b.write_table(_status_table("NOT_APPLICABLE", pls_res.get("reason", "")), level, "plsda_metrics",
                          title="PLS-DA 指标", caption="PLS-DA 不适用：" + str(pls_res.get("reason", "")))
            for tname, ttitle in (("plsda_cv_folds", "PLS-DA 交叉验证折"), ("plsda_scores", "PLS-DA 得分"),
                                  ("plsda_oof", "PLS-DA OOF 预测"), ("plsda_loadings", "PLS-DA 载荷"),
                                  ("plsda_vip", "PLS-DA VIP"), ("plsda_permutation", "PLS-DA 置换检验")):
                b.write_table(_status_table("NOT_APPLICABLE", pls_res.get("reason", "")), level, tname,
                              title=ttitle, caption="PLS-DA 不适用。")
        else:
            mark("plsda", True)
            ctx["plsda"] = pls_res
            metrics_df = pls_res["metrics_df"]
            b.write_table(metrics_df, level, "plsda_metrics", title="PLS-DA 指标（CV / R² / Q² / 置换）",
                          caption=f"PLS-DA {ref} vs {tgt}（n={int(metrics_df['n_samples'].iloc[0])}，"
                                  f"p={int(metrics_df['n_features'].iloc[0])}，{int(metrics_df['n_components'].iloc[0])} 成分）："
                                  f"CV 平衡准确率 {_fmt(metrics_df['balanced_accuracy_mean'].iloc[0])} ± "
                                  f"{_fmt(metrics_df['balanced_accuracy_sd'].iloc[0])}，CV Q²={_fmt(metrics_df['cv_q2'].iloc[0])}，"
                                  f"R²Y={_fmt(metrics_df['r2y'].iloc[0])}，置换 p(Q²)={_fmt(metrics_df['permutation_p_q2'].iloc[0])}"
                                  f"（n={int(metrics_df['permutation_n'].iloc[0])}）。")
            b.write_table(pls_res["folds_df"], level, "plsda_cv_folds", title="PLS-DA 交叉验证折明细",
                          caption=f"{len(pls_res['folds_df'])} 个外层折；内层选成分；每折平衡准确率均值 "
                                  f"{_fmt(pls_res['folds_df']['balanced_accuracy'].mean())}，成分数 "
                                  f"{sorted(set(pls_res['folds_df']['n_components'].astype(int).tolist()))}。")
            b.write_table(pls_res["scores_df"], level, "plsda_scores", title="PLS-DA 得分表",
                          caption=f"{len(pls_res['scores_df'])} 个样本在 {pls_res['comp']} 个 PLS 成分上的得分。")
            oof = pls_res["oof_df"].copy()
            oof["model"] = "plsda"
            b.write_table(oof, level, "plsda_oof", title="PLS-DA 交叉验证 OOF 预测",
                          caption=f"{len(oof)} 个样本的外层 CV out-of-fold 预测均值；用于 ROC/AUC。")
            b.write_table(pls_res["loadings_df"], level, "plsda_loadings", title="PLS-DA 载荷与权重",
                          caption=f"{len(pls_res['loadings_df'])} 个代谢物在 {pls_res['comp']} 个 PLS 成分上的载荷与权重。")
            b.write_table(pls_res["vip_df"], level, "plsda_vip", title="PLS-DA VIP",
                          caption=f"PLS-DA VIP 排名（{len(pls_res['vip_df'])} 个代谢物）；VIP>1 的代谢物 "
                                  f"{int((pls_res['vip_df']['VIP'] > 1).sum())} 个。")
            b.write_table(pls_res["perm_df"], level, "plsda_permutation", title="PLS-DA 置换检验",
                          caption=f"{N_PERMUTATIONS} 次标签置换的 R²Y/Q² 零分布；观测 R²Y={_fmt(pls_res['r2y'])}，"
                                  f"观测固定成分 Q²={_fmt(pls_res['q2_obs_fixed'])}；"
                                  f"p(Q²)={_fmt(pls_res['p_perm_q2'])}，p(R²Y)={_fmt(pls_res['p_perm_r2y'])}。")
            # PLS figures
            sx, sy, sxl, syl = _score_axes(pls_res["scores"], seed)
            labs = np.array([str(pair_groups.loc[s]) for s in pls_res["samples"]])
            fig, ax = plt.subplots(figsize=(5.8, 4.8))
            _scatter_groups(ax, sx, sy, labs, [ref, tgt], pair_colors)
            ax.set_xlabel(sxl)
            ax.set_ylabel(syl)
            ax.set_title(f"PLS-DA scores ({ref} vs {tgt}, components={pls_res['comp']})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "plsda_scores_2d",
                title="图：PLS-DA 得分图",
                caption=f"PLS-DA（{ref} vs {tgt}，n={len(labs)}，{pls_res['comp']} 成分，自动缩放）；"
                        f"CV 平衡准确率 {_fmt(pls_res['balanced_accuracy_mean'])}，CV Q²={_fmt(pls_res['cv_q2'])}，"
                        f"R²Y={_fmt(pls_res['r2y'])}，置换 p(Q²)={_fmt(pls_res['p_perm_q2'])}（{N_PERMUTATIONS} 次）；"
                        f"椭圆为各组 95% 置信椭圆。",
                how_to="点按组着色，横纵轴为 PLS 潜在成分；两组分离越开判别越好，但需结合 CV Q² 与置换 p 判断是否过拟合。",
                method="PLSRegression（1 个 target 指示变量，训练/全数据 auto-scaling）；外层 CV 选成分",
                params={"reference": ref, "target": tgt, "n_components": pls_res["comp"],
                        "n_samples": len(labs), "n_permutations": N_PERMUTATIONS},
            )
            # loadings
            ldf = pls_res["loadings_df"]
            if pls_res["comp"] >= 2:
                lx = ldf["loading_1"].to_numpy(dtype=float)
                ly = ldf["loading_2"].to_numpy(dtype=float)
                mag = np.sqrt(lx ** 2 + ly ** 2)
                fig, ax = plt.subplots(figsize=(5.8, 4.6))
                ax.scatter(lx, ly, s=24, color=theme.categorical(0), alpha=0.85, linewidths=0)
                for idx in np.argsort(mag)[::-1][:12]:
                    ax.annotate(str(ldf["feature_id"].iloc[idx]), (lx[idx], ly[idx]), fontsize=6)
                ax.axhline(0, color=theme.color("grid"), lw=0.6)
                ax.axvline(0, color=theme.color("grid"), lw=0.6)
                ax.set_xlabel("PLS loading 1")
                ax.set_ylabel("PLS loading 2")
                ax.set_title("PLS-DA loadings (component 1 vs 2)")
            else:
                top_ld = ldf.assign(abs_l=ldf["loading_1"].abs()).sort_values("abs_l", ascending=False).head(20)
                fig, ax = plt.subplots(figsize=(5.8, max(3.2, 0.26 * len(top_ld) + 1.3)))
                ax.barh(range(len(top_ld)), top_ld["loading_1"][::-1], color=theme.categorical(0), alpha=0.88)
                ax.set_yticks(range(len(top_ld)))
                ax.set_yticklabels(top_ld["feature_id"].astype(str)[::-1], fontsize=7)
                ax.set_xlabel("PLS loading 1")
                ax.set_title("PLS-DA top loadings (component 1)")
            b.save_figure(
                fig, level, "plsda_loadings",
                title="图：PLS-DA 载荷图",
                caption=f"{len(ldf)} 个代谢物在前 {min(2, pls_res['comp'])} 个 PLS 成分上的载荷；"
                        f"标注模长最大的前 12 个代谢物。",
                how_to="离原点越远表示代谢物对该 PLS 成分贡献越大；载荷方向相反的代谢物在组间变化方向相反。",
                method="PLSRegression.x_loadings_",
                params={"n_features": int(len(ldf)), "n_components": pls_res["comp"]},
            )
            # VIP
            topvip = pls_res["vip_df"].head(min(20, len(pls_res["vip_df"])))
            fig, ax = plt.subplots(figsize=(5.8, max(3.4, 0.26 * len(topvip) + 1.4)))
            cols_vip = [theme.color("accent") if v >= 1.0 else theme.categorical(0) for v in topvip["VIP"][::-1]]
            ax.barh(range(len(topvip)), topvip["VIP"][::-1], color=cols_vip, alpha=0.9)
            ax.axvline(1.0, color=theme.color("ink"), lw=0.9, ls="--", label="VIP=1")
            ax.set_yticks(range(len(topvip)))
            ax.set_yticklabels(topvip["feature_id"].astype(str)[::-1], fontsize=7)
            ax.set_xlabel("VIP")
            ax.set_title(f"PLS-DA VIP (top {len(topvip)}, total VIP>1 = {int((pls_res['vip_df']['VIP'] > 1).sum())})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "plsda_vip_bar",
                title="图：PLS-DA VIP 条形图",
                caption=f"PLS-DA VIP 前 {len(topvip)}（共 {len(pls_res['vip_df'])} 个代谢物）；VIP>1 的代谢物 "
                        f"{int((pls_res['vip_df']['VIP'] > 1).sum())} 个；最高 VIP={_fmt(topvip['VIP'].iloc[0])}"
                        f"（{topvip['feature_id'].iloc[0]}）。",
                how_to="条形越长表示该代谢物对 PLS-DA 分组判别贡献越大；虚线 VIP=1 常作为重要变量筛选线，不等同于单变量显著性。",
                method="多成分 VIP（SSY 加权）；PLS-DA 全数据模型（成分数由外层 CV 流程选择）",
                params={"n_components": pls_res["comp"], "n_features": int(len(pls_res["vip_df"]))},
            )
            # permutation scatter
            fig, ax = plt.subplots(figsize=(5.6, 4.6))
            ax.scatter(pls_res["null_q2"], pls_res["null_r2y"], s=10, color=theme.categorical(0), alpha=0.45,
                       linewidths=0, label=f"permuted (n={N_PERMUTATIONS})")
            ax.scatter([pls_res["q2_obs_fixed"]], [pls_res["r2y"]], s=90, marker="*",
                       color=theme.color("accent"), edgecolors="white", linewidths=0.6, zorder=5, label="observed")
            if len(pls_res["null_q2"]) >= 2:
                coef = np.polyfit(pls_res["null_q2"], pls_res["null_r2y"], 1)
                xx = np.linspace(float(np.nanmin(pls_res["null_q2"])), float(np.nanmax(pls_res["null_q2"])), 20)
                ax.plot(xx, coef[0] * xx + coef[1], color=theme.color("muted"), lw=1.0, ls="--")
            ax.set_xlabel("Permuted CV Q²")
            ax.set_ylabel("Permuted R²Y")
            ax.set_title(f"PLS-DA permutation test (n={N_PERMUTATIONS}, p(Q²)={pls_res['p_perm_q2']:.3g})")
            ax.legend(frameon=False, fontsize=7.5)
            b.save_figure(
                fig, level, "plsda_permutation_scatter",
                title="图：PLS-DA 置换检验散点图（R²Y vs Q²）",
                caption=f"{N_PERMUTATIONS} 次标签置换的 R²Y–Q² 散点（灰蓝）；观测点（星号）"
                        f"Q²={_fmt(pls_res['q2_obs_fixed'])}、R²Y={_fmt(pls_res['r2y'])}；"
                        f"p(Q²)={_fmt(pls_res['p_perm_q2'])}，p(R²Y)={_fmt(pls_res['p_perm_r2y'])}。",
                how_to="置换点代表分组标签随机打乱后的过拟合基线；观测星号远离置换点右上方说明模型分离不是随机造成的。",
                method="固定成分数与固定外层折的标签置换（200 次）；固定折 Q² = 1 − PRESS/SST",
                params={"n_permutations": N_PERMUTATIONS, "observed_q2": pls_res["q2_obs_fixed"],
                        "observed_r2y": pls_res["r2y"]},
            )
            fig, ax = plt.subplots(figsize=(5.6, 4.2))
            vals = pls_res["null_q2"][np.isfinite(pls_res["null_q2"])]
            if len(vals):
                ax.hist(vals, bins=min(20, max(5, int(math.sqrt(len(vals))) + 2)),
                        color=theme.categorical(0), alpha=0.8, edgecolor="white")
            ax.axvline(pls_res["q2_obs_fixed"], color=theme.color("accent"), lw=1.5, ls="--",
                       label=f"observed Q²={pls_res['q2_obs_fixed']:.3f}")
            ax.set_xlabel("CV Q² (permuted labels)")
            ax.set_ylabel("Count")
            ax.set_title(f"PLS-DA permutation null Q² (p={pls_res['p_perm_q2']:.3g})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "plsda_permutation_hist",
                title="图：PLS-DA 置换零分布直方图",
                caption=f"{N_PERMUTATIONS} 次标签置换的 CV Q² 分布；观测 Q²={_fmt(pls_res['q2_obs_fixed'])}（虚线），"
                        f"置换 p={_fmt(pls_res['p_perm_q2'])}。",
                how_to="灰蓝柱为随机标签下 Q² 的分布；观测虚线越靠右（p 越小）说明真实模型的判别能力越不可能由偶然产生。",
                method="标签置换 × 固定外层折 PLS-DA（成分数固定）",
                params={"n_permutations": N_PERMUTATIONS, "p_value": pls_res["p_perm_q2"]},
            )
            folds = pls_res["folds_df"]
            fig, ax = plt.subplots(figsize=(max(5.0, 0.35 * len(folds) + 2.4), 4.0))
            xlab = [f"r{int(r)}f{int(f)}" for r, f in zip(folds["repeat"], folds["fold"])]
            ax.bar(range(len(folds)), folds["balanced_accuracy"], color=theme.categorical(0), alpha=0.85)
            ax.axhline(pls_res["balanced_accuracy_mean"], color=theme.color("accent"), lw=1.2, ls="--",
                       label=f"mean={pls_res['balanced_accuracy_mean']:.3f}")
            ax.set_ylim(0, 1.05)
            ax.set_xticks(range(len(folds)))
            ax.set_xticklabels(xlab, rotation=45, ha="right", fontsize=7)
            ax.set_ylabel("Balanced accuracy")
            ax.set_title(f"PLS-DA outer CV folds (mean={pls_res['balanced_accuracy_mean']:.3f})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "plsda_cv_accuracy",
                title="图：PLS-DA 外层交叉验证准确率",
                caption=f"PLS-DA 外层 {int(pls_res['cv_folds_n'])} 折 × {int(pls_res['cv_repeats'])} 次的平衡准确率："
                        f"均值 {_fmt(pls_res['balanced_accuracy_mean'])} ± {_fmt(float(folds['balanced_accuracy'].std(ddof=1)) if len(folds) > 1 else np.nan)}；"
                        f"灵敏度均值 {_fmt(float(folds['sensitivity_target'].mean()))}，特异度均值 {_fmt(float(folds['specificity_reference'].mean()))}。",
                how_to="每根柱为一个外层测试折的平衡准确率；虚线为跨折均值。折间波动大提示样本量小、模型稳定性有限。",
                method="分层 K 折外层 CV；缩放、内层选成分仅在训练折拟合",
                params={"n_folds": int(pls_res["cv_folds_n"]), "n_repeats": int(pls_res["cv_repeats"])},
            )
        # OPLS-DA
        try:
            opls_res = _opls_analysis(ctx)
        except Exception as exc:  # noqa: BLE001
            opls_res = {"ok": False, "reason": f"OPLS-DA 计算异常：{type(exc).__name__}"}
        if not opls_res.get("ok"):
            mark("oplsda", False, opls_res.get("reason", "OPLS-DA 不适用"))
            for tname, ttitle in (("oplsda_metrics", "OPLS-DA 指标"), ("oplsda_orthogonal_selection", "OPLS-DA 正交成分选择"),
                                  ("oplsda_cv_folds", "OPLS-DA 交叉验证折"), ("oplsda_scores", "OPLS-DA 得分"),
                                  ("oplsda_oof", "OPLS-DA OOF 预测"), ("oplsda_loadings", "OPLS-DA 载荷"),
                                  ("oplsda_vip", "OPLS-DA VIP"), ("oplsda_permutation", "OPLS-DA 置换检验"),
                                  ("oplsda_splot", "OPLS-DA S-plot 数据")):
                b.write_table(_status_table("NOT_APPLICABLE", opls_res.get("reason", "")), level, tname,
                              title=ttitle, caption="OPLS-DA 不适用：" + str(opls_res.get("reason", "")))
        else:
            mark("oplsda", True)
            ctx["oplsda"] = opls_res
            mdf = opls_res["metrics_df"]
            b.write_table(mdf, level, "oplsda_metrics", title="OPLS-DA 指标（R²X/R²Y/Q²/置换）",
                          caption=f"OPLS-DA（{ref} vs {tgt}，n={int(mdf['n_samples'].iloc[0])}，p={int(mdf['n_features'].iloc[0])}，"
                                  f"预测成分 1 + 正交成分 {int(mdf['n_orthogonal'].iloc[0])}）："
                                  f"R²Y={_fmt(mdf['r2y'].iloc[0])}，CV Q²={_fmt(mdf['cv_q2'].iloc[0])}，"
                                  f"CV 平衡准确率 {_fmt(mdf['balanced_accuracy_mean'].iloc[0])}，"
                                  f"置换 p(Q²)={_fmt(mdf['permutation_p_q2'].iloc[0])}（n={int(mdf['permutation_n'].iloc[0])}）。")
            b.write_table(opls_res["comparison_df"], level, "oplsda_orthogonal_selection",
                          title="OPLS-DA 正交成分数选择",
                          caption=f"候选正交成分数 {opls_res['comparison_df']['n_orthogonal'].astype(int).tolist()} 的外层 CV 平衡准确率与 Q²；"
                                  f"选定 n_orthogonal={opls_res['n_ortho']}。")
            b.write_table(opls_res["folds_df"], level, "oplsda_cv_folds", title="OPLS-DA 交叉验证折明细",
                          caption=f"{len(opls_res['folds_df'])} 个外层折（固定折）；每折平衡准确率均值 "
                                  f"{_fmt(float(opls_res['folds_df']['balanced_accuracy'].mean())) if len(opls_res['folds_df']) else 'NA'}。")
            b.write_table(opls_res["scores_df"], level, "oplsda_scores", title="OPLS-DA 得分表",
                          caption=f"{len(opls_res['scores_df'])} 个样本的预测成分得分与 {opls_res['n_ortho']} 个正交成分得分。")
            oof = opls_res["oof_df"].copy()
            oof["model"] = "oplsda"
            b.write_table(oof, level, "oplsda_oof", title="OPLS-DA 交叉验证 OOF 预测",
                          caption=f"{len(oof)} 个样本的外层 CV out-of-fold 预测（用于 ROC/AUC）；"
                                  f"Q²={_fmt(opls_res['cv_q2'])}。")
            b.write_table(opls_res["loadings_df"], level, "oplsda_loadings", title="OPLS-DA 预测载荷与 VIP",
                          caption=f"{len(opls_res['loadings_df'])} 个代谢物的预测载荷、相关载荷 p(corr) 与 VIP。")
            b.write_table(opls_res["vip_df"], level, "oplsda_vip", title="OPLS-DA VIP",
                          caption=f"OPLS-DA VIP 排名；VIP>1 的代谢物 {int((opls_res['vip_df']['VIP'] > 1).sum())} 个；"
                                  f"最高 VIP={_fmt(opls_res['vip_df']['VIP'].iloc[0])}（{opls_res['vip_df']['feature_id'].iloc[0]}）。")
            b.write_table(opls_res["perm_df"], level, "oplsda_permutation", title="OPLS-DA 置换检验",
                          caption=f"{N_PERMUTATIONS} 次标签置换的 R²Y/Q² 零分布；观测 R²Y={_fmt(opls_res['r2y'])}，"
                                  f"Q²={_fmt(opls_res['cv_q2'])}；p(Q²)={_fmt(opls_res['p_perm_q2'])}，"
                                  f"p(R²Y)={_fmt(opls_res['p_perm_r2y'])}。")
            b.write_table(opls_res["splot_df"], level, "oplsda_splot", title="OPLS-DA S-plot 数据",
                          caption=f"{len(opls_res['splot_df'])} 个代谢物的预测载荷 p(1) 与 p(corr)；"
                                  f"用于 S-plot 与候选标志物筛选。")
            # OPLS figures
            x_pred = opls_res["t_pred"]
            if opls_res["n_ortho"] >= 1 and opls_res["t_orth"].size:
                y_orth = opls_res["t_orth"]
                ylab_o = "Orthogonal score 1"
            else:
                y_orth = _jitter(len(x_pred), seed + 41, scale=0.12)
                ylab_o = "jitter"
            labs = np.array([str(pair_groups.loc[s]) for s in opls_res["samples"]])
            fig, ax = plt.subplots(figsize=(5.8, 4.8))
            _scatter_groups(ax, x_pred, y_orth, labs, [ref, tgt], pair_colors)
            ax.set_xlabel("Predictive score (t[1])")
            ax.set_ylabel(ylab_o)
            ax.set_title(f"OPLS-DA scores ({ref} vs {tgt}; 1 predictive + {opls_res['n_ortho']} orthogonal)")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "oplsda_scores",
                title="图：OPLS-DA 得分图（预测成分 vs 正交成分）",
                caption=f"OPLS-DA（{ref} vs {tgt}，n={len(labs)}）：1 个预测成分 + {opls_res['n_ortho']} 个正交成分；"
                        f"R²Y={_fmt(opls_res['r2y'])}，CV Q²={_fmt(opls_res['cv_q2'])}，"
                        f"置换 p(Q²)={_fmt(opls_res['p_perm_q2'])}；椭圆为 95% 置信椭圆。",
                how_to="横轴为预测成分（组间差异方向），纵轴为正交成分（组内变异）；两组沿横轴分开、纵轴主要体现组内波动。",
                method="Trygg-Wold OPLS：预测权重 w 与 Y-正交权重 w_o 迭代提取；外层 CV 选正交成分数",
                params={"reference": ref, "target": tgt, "n_orthogonal": opls_res["n_ortho"],
                        "n_samples": len(labs), "n_permutations": N_PERMUTATIONS},
            )
            ldf = opls_res["loadings_df"]
            # S-plot
            fig, ax = plt.subplots(figsize=(5.8, 4.8))
            px = ldf["predictive_loading"].to_numpy(dtype=float)
            py = ldf["p_corr"].to_numpy(dtype=float)
            ax.scatter(px, py, s=24, color=theme.categorical(0), alpha=0.8, linewidths=0)
            score_mag = np.abs(px) * np.abs(py)
            for idx in np.argsort(score_mag)[::-1][:12]:
                ax.annotate(str(ldf["feature_id"].iloc[idx]), (px[idx], py[idx]), fontsize=6)
            ax.axhline(0, color=theme.color("grid"), lw=0.6)
            ax.axvline(0, color=theme.color("grid"), lw=0.6)
            ax.set_xlabel("Predictive loading p(1)")
            ax.set_ylabel("Correlation loading p(corr)")
            ax.set_title("OPLS-DA S-plot (predictive loading vs p(corr))")
            b.save_figure(
                fig, level, "oplsda_splot",
                title="图：OPLS-DA S-plot",
                caption=f"{len(ldf)} 个代谢物的预测载荷 p(1) 与相关载荷 p(corr)；标注 |p(1)×p(corr)| 前 12 的代谢物；"
                        f"R²Y={_fmt(opls_res['r2y'])}，CV Q²={_fmt(opls_res['cv_q2'])}。",
                how_to="越靠近两端 S 形翅膀且 |p(corr)| 大的代谢物，对组间判别贡献越强且与预测成分相关性越高。",
                method="预测成分 p(1)=X_o^T t / t^T t；p(corr)=原始变量与预测得分的 Pearson 相关",
                params={"n_features": int(len(ldf))},
            )
            # loadings bar
            top_ld = ldf.assign(abs_p=ldf["predictive_loading"].abs()).sort_values("abs_p", ascending=False).head(min(20, len(ldf)))
            fig, ax = plt.subplots(figsize=(5.8, max(3.4, 0.26 * len(top_ld) + 1.4)))
            cols_ld = [theme.color("up") if v > 0 else theme.color("down") for v in top_ld["predictive_loading"][::-1]]
            ax.barh(range(len(top_ld)), top_ld["predictive_loading"][::-1], color=cols_ld, alpha=0.88)
            ax.axvline(0, color=theme.color("ink"), lw=0.8)
            ax.set_yticks(range(len(top_ld)))
            ax.set_yticklabels(top_ld["feature_id"].astype(str)[::-1], fontsize=7)
            ax.set_xlabel("Predictive loading p(1)")
            ax.set_title(f"OPLS-DA top loadings (top {len(top_ld)})")
            b.save_figure(
                fig, level, "oplsda_loadings",
                title="图：OPLS-DA 预测载荷条形图",
                caption=f"OPLS-DA 预测载荷绝对值前 {len(top_ld)} 的代谢物（共 {len(ldf)} 个）；"
                        f"正负方向分别表示在 {ref}/{tgt} 比较中的相对变化方向。",
                how_to="条形方向表示载荷正负，长度表示对预测成分贡献大小；与 S-plot/VIP 结合筛选候选差异代谢物。",
                method="OPLS-DA 预测载荷 p(1)（X 已去正交成分，auto-scaled）",
                params={"n_features_shown": int(len(top_ld))},
            )
            # VIP bar
            topvip = opls_res["vip_df"].head(min(20, len(opls_res["vip_df"])))
            fig, ax = plt.subplots(figsize=(5.8, max(3.4, 0.26 * len(topvip) + 1.4)))
            cols_vip = [theme.color("accent") if v >= 1.0 else theme.categorical(0) for v in topvip["VIP"][::-1]]
            ax.barh(range(len(topvip)), topvip["VIP"][::-1], color=cols_vip, alpha=0.9)
            ax.axvline(1.0, color=theme.color("ink"), lw=0.9, ls="--", label="VIP=1")
            ax.set_yticks(range(len(topvip)))
            ax.set_yticklabels(topvip["feature_id"].astype(str)[::-1], fontsize=7)
            ax.set_xlabel("VIP")
            ax.set_title(f"OPLS-DA VIP (top {len(topvip)})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "oplsda_vip_bar",
                title="图：OPLS-DA VIP 条形图",
                caption=f"OPLS-DA VIP 前 {len(topvip)}（共 {len(opls_res['vip_df'])} 个代谢物）；VIP>1 的代谢物 "
                        f"{int((opls_res['vip_df']['VIP'] > 1).sum())} 个；最高 VIP={_fmt(topvip['VIP'].iloc[0])}"
                        f"（{topvip['feature_id'].iloc[0]}）。",
                how_to="条形越长表示该代谢物对 OPLS-DA 预测成分贡献越大；VIP=1 为常用参考阈值。",
                method="OPLS-DA 预测成分 VIP = sqrt(p * w_pred_j^2 / ||w_pred||^2)",
                params={"n_orthogonal": opls_res["n_ortho"], "n_features": int(len(opls_res["vip_df"]))},
            )
            # permutation scatter/hist
            fig, ax = plt.subplots(figsize=(5.6, 4.6))
            ax.scatter(opls_res["null_q2"], opls_res["null_r2y"], s=10, color=theme.categorical(0), alpha=0.45,
                       linewidths=0, label=f"permuted (n={N_PERMUTATIONS})")
            ax.scatter([opls_res["cv_q2"]], [opls_res["r2y"]], s=90, marker="*",
                       color=theme.color("accent"), edgecolors="white", linewidths=0.6, zorder=5, label="observed")
            if len(opls_res["null_q2"]) >= 2:
                vals_q = np.asarray(opls_res["null_q2"], dtype=float)
                vals_r = np.asarray(opls_res["null_r2y"], dtype=float)
                mask = np.isfinite(vals_q) & np.isfinite(vals_r)
                if mask.sum() >= 2:
                    coef = np.polyfit(vals_q[mask], vals_r[mask], 1)
                    xx = np.linspace(float(vals_q[mask].min()), float(vals_q[mask].max()), 20)
                    ax.plot(xx, coef[0] * xx + coef[1], color=theme.color("muted"), lw=1.0, ls="--")
            ax.set_xlabel("Permuted CV Q²")
            ax.set_ylabel("Permuted R²Y")
            ax.set_title(f"OPLS-DA permutation test (n={N_PERMUTATIONS}, p(Q²)={opls_res['p_perm_q2']:.3g})")
            ax.legend(frameon=False, fontsize=7.5)
            b.save_figure(
                fig, level, "oplsda_permutation_scatter",
                title="图：OPLS-DA 置换检验散点图（R²Y vs Q²）",
                caption=f"{N_PERMUTATIONS} 次标签置换的 R²Y–Q² 散点；观测点（星号）Q²={_fmt(opls_res['cv_q2'])}、"
                        f"R²Y={_fmt(opls_res['r2y'])}；p(Q²)={_fmt(opls_res['p_perm_q2'])}，"
                        f"p(R²Y)={_fmt(opls_res['p_perm_r2y'])}（n_orthogonal={opls_res['n_ortho']} 固定）。",
                how_to="置换点越集中在左下方、观测星号越偏右上，说明模型分组分离越不可能由随机标签产生。",
                method="固定正交成分数的标签置换（200 次）；固定折 CV Q²",
                params={"n_permutations": N_PERMUTATIONS, "n_orthogonal": opls_res["n_ortho"]},
            )
            fig, ax = plt.subplots(figsize=(5.6, 4.2))
            vals = np.asarray(opls_res["null_q2"], dtype=float)
            vals = vals[np.isfinite(vals)]
            if len(vals):
                ax.hist(vals, bins=min(20, max(5, int(math.sqrt(len(vals))) + 2)),
                        color=theme.categorical(0), alpha=0.8, edgecolor="white")
            ax.axvline(opls_res["cv_q2"], color=theme.color("accent"), lw=1.5, ls="--",
                       label=f"observed Q²={opls_res['cv_q2']:.3f}")
            ax.set_xlabel("CV Q² (permuted labels)")
            ax.set_ylabel("Count")
            ax.set_title(f"OPLS-DA permutation null Q² (p={opls_res['p_perm_q2']:.3g})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "oplsda_permutation_hist",
                title="图：OPLS-DA 置换零分布直方图",
                caption=f"{N_PERMUTATIONS} 次标签置换的 OPLS-DA CV Q² 分布；观测 Q²={_fmt(opls_res['cv_q2'])}（虚线），"
                        f"置换 p={_fmt(opls_res['p_perm_q2'])}。",
                how_to="柱为随机标签下的 Q² 零分布；观测虚线显著靠右（p 小）表示 OPLS-DA 预测模型不是过拟合产物。",
                method="标签置换 × 固定外层折 OPLS-DA（固定正交成分数）",
                params={"n_permutations": N_PERMUTATIONS, "p_value": opls_res["p_perm_q2"]},
            )
            folds = opls_res["folds_df"]
            if len(folds):
                fig, ax = plt.subplots(figsize=(max(5.0, 0.45 * len(folds) + 2.4), 4.0))
                ax.bar(range(len(folds)), folds["balanced_accuracy"], color=theme.categorical(0), alpha=0.85)
                mean_ba = float(folds["balanced_accuracy"].mean())
                ax.axhline(mean_ba, color=theme.color("accent"), lw=1.2, ls="--", label=f"mean={mean_ba:.3f}")
                ax.set_ylim(0, 1.05)
                ax.set_xticks(range(len(folds)))
                ax.set_xticklabels([f"fold {int(f)}" for f in folds["fold"]], rotation=45, ha="right", fontsize=7)
                ax.set_ylabel("Balanced accuracy")
                ax.set_title(f"OPLS-DA outer CV folds (mean={mean_ba:.3f})")
                ax.legend(frameon=False, fontsize=8)
                b.save_figure(
                    fig, level, "oplsda_cv_accuracy",
                    title="图：OPLS-DA 外层交叉验证准确率",
                    caption=f"OPLS-DA 外层 {int(opls_res['cv_folds_n'])} 折平衡准确率均值 {_fmt(mean_ba)}；"
                            f"CV Q²={_fmt(opls_res['cv_q2'])}，灵敏度均值 {_fmt(float(folds['sensitivity_target'].mean()))}，"
                            f"特异度均值 {_fmt(float(folds['specificity_reference'].mean()))}。",
                    how_to="每根柱为一个外层测试折的平衡准确率；虚线为均值；结合 Q² 与置换 p 综合判断预测稳定性。",
                    method="固定分层 K 折外层 CV；OPLS 拟合仅在训练折进行",
                    params={"n_folds": int(opls_res["cv_folds_n"]), "n_orthogonal": opls_res["n_ortho"]},
                )
    else:
        mark("plsda", False, ctx["pair_reason"] or "非两组比较，PLS-DA NOT_APPLICABLE")
        mark("oplsda", False, ctx["pair_reason"] or "非两组比较，OPLS-DA NOT_APPLICABLE")
        for tname, ttitle in (("plsda_metrics", "PLS-DA 指标"), ("plsda_cv_folds", "PLS-DA 交叉验证折"),
                              ("plsda_scores", "PLS-DA 得分"), ("plsda_oof", "PLS-DA OOF 预测"),
                              ("plsda_loadings", "PLS-DA 载荷"), ("plsda_vip", "PLS-DA VIP"),
                              ("plsda_permutation", "PLS-DA 置换检验"),
                              ("oplsda_metrics", "OPLS-DA 指标"), ("oplsda_orthogonal_selection", "OPLS-DA 正交成分选择"),
                              ("oplsda_cv_folds", "OPLS-DA 交叉验证折"), ("oplsda_scores", "OPLS-DA 得分"),
                              ("oplsda_oof", "OPLS-DA OOF 预测"), ("oplsda_loadings", "OPLS-DA 载荷"),
                              ("oplsda_vip", "OPLS-DA VIP"), ("oplsda_permutation", "OPLS-DA 置换检验"),
                              ("oplsda_splot", "OPLS-DA S-plot 数据")):
            b.write_table(_status_table("NOT_APPLICABLE", ctx["pair_reason"]), level, tname,
                          title=ttitle, caption="非两组比较/样本不足，NOT_APPLICABLE：" + ctx["pair_reason"])
    # model comparison table
    comp_rows = []
    if pls_res and pls_res.get("ok"):
        comp_rows.append({
            "model": "PLS-DA", "n_components": int(pls_res["comp"]), "r2x": pls_res["r2x"],
            "r2y": pls_res["r2y"], "cv_q2": pls_res["cv_q2"],
            "balanced_accuracy": pls_res["balanced_accuracy_mean"],
            "permutation_p_q2": pls_res["p_perm_q2"], "permutation_p_r2y": pls_res["p_perm_r2y"],
            "n_permutations": N_PERMUTATIONS,
        })
    if opls_res and opls_res.get("ok"):
        comp_rows.append({
            "model": "OPLS-DA", "n_components": int(1 + opls_res["n_ortho"]), "r2x": opls_res["r2x"],
            "r2y": opls_res["r2y"], "cv_q2": opls_res["cv_q2"],
            "balanced_accuracy": opls_res["balanced_accuracy_mean"],
            "permutation_p_q2": opls_res["p_perm_q2"], "permutation_p_r2y": opls_res["p_perm_r2y"],
            "n_permutations": N_PERMUTATIONS,
        })
    if comp_rows:
        b.write_table(pd.DataFrame(comp_rows), level, "multivariate_model_comparison",
                      title="PLS-DA 与 OPLS-DA 过拟合指标对比",
                      caption="；".join(f"{r['model']} R²Y={_fmt(r['r2y'])}/Q²={_fmt(r['cv_q2'])}/"
                                      f"p(Q²)={_fmt(r['permutation_p_q2'])}" for r in comp_rows) + "。")
    else:
        b.write_table(_status_table("NOT_APPLICABLE", ctx["pair_reason"] or "监督模型不适用"),
                      level, "multivariate_model_comparison", title="PLS-DA 与 OPLS-DA 对比",
                      caption="监督模型不适用（NOT_APPLICABLE）。")

    # save multivariate artifacts for later ROC/summary
    ctx["artifacts"]["plsda"] = pls_res if (pls_res and pls_res.get("ok")) else None
    ctx["artifacts"]["oplsda"] = opls_res if (opls_res and opls_res.get("ok")) else None

    # ------------------------------------------------ differential statistics & plots
    if not ctx["pair_ready"] or ctx["linear"] is None:
        mark("differential", False, ctx["pair_reason"] or "线性模型不适用")
        for tname, ttitle in (("differential_deep", "差异代谢物完整表"),
                              ("differential_significant", "显著差异代谢物"),
                              ("per_metabolite_group_stats", "分组统计"),
                              ("differential_methods_summary", "差异方法摘要")):
            b.write_table(_status_table("NOT_APPLICABLE", ctx["pair_reason"] or "线性模型不适用"),
                          level, tname, title=ttitle, caption="差异分析 NOT_APPLICABLE：" + (ctx["pair_reason"] or "线性模型不适用"))
        ctx["artifacts"]["differential"] = None
        return {"figures": len(b.figures), "tables": len(b.tables)}

    linear = ctx["linear"].copy()
    linear["feature_id"] = linear["feature_id"].astype(str)
    linear = linear[linear["feature_id"].isin(features)].reset_index(drop=True)
    ref_samples = [s for s in pair_samples if str(meta.at[s, group_col]) == ref]
    tgt_samples = [s for s in pair_samples if str(meta.at[s, group_col]) == tgt]
    n_ref, n_tgt = len(ref_samples), len(tgt_samples)
    vip_pls_map: dict[str, float] = {}
    vip_opls_map: dict[str, float] = {}
    if pls_res and pls_res.get("ok") and "vip_df" in pls_res:
        vip_pls_map = dict(zip(pls_res["vip_df"]["feature_id"].astype(str), pls_res["vip_df"]["VIP"].astype(float)))
    if opls_res and opls_res.get("ok"):
        vip_opls_map = dict(zip(opls_res["features"], opls_res["vip"].astype(float)))
    stat_rows = []
    for _, row in linear.iterrows():
        feat = str(row["feature_id"])
        if feat not in processed.index:
            continue
        xr = processed.loc[feat, ref_samples].to_numpy(dtype=float)
        xt = processed.loc[feat, tgt_samples].to_numpy(dtype=float)
        mr, mt = float(np.mean(xr)), float(np.mean(xt))
        sr = float(np.std(xr, ddof=1)) if len(xr) > 1 else 0.0
        st = float(np.std(xt, ddof=1)) if len(xt) > 1 else 0.0
        sp2 = ((n_ref - 1) * sr ** 2 + (n_tgt - 1) * st ** 2) / max(n_ref + n_tgt - 2, 1)
        sp = math.sqrt(max(sp2, 0.0))
        se = sp * math.sqrt(1.0 / max(n_ref, 1) + 1.0 / max(n_tgt, 1))
        t_stat = (mt - mr) / se if se > 1e-12 else 0.0
        cohen_d = (mt - mr) / sp if sp > 1e-12 else 0.0
        se_d = math.sqrt((n_ref + n_tgt) / max(n_ref * n_tgt, 1) + (cohen_d ** 2) / (2 * max(n_ref + n_tgt, 2)))
        try:
            if np.std(xr) > 0 and np.std(xt) > 0:
                w_res = stats.mannwhitneyu(xt, xr, alternative="two-sided")
                wil_p = float(w_res.pvalue)
            else:
                wil_p = 1.0
        except Exception:  # noqa: BLE001
            wil_p = 1.0
        lfc = float(row["log2FC"])
        sig = bool(row["significant"])
        stat_rows.append({
            "feature_id": feat, "log2FC": lfc, "pvalue": float(row["pvalue"]),
            "qvalue": float(row["qvalue"]), "significant": sig,
            "mean_reference": mr, "mean_target": mt,
            "sd_reference": sr, "sd_target": st,
            "se_difference": se, "t_statistic": t_stat,
            "cohen_d": cohen_d, "cohen_d_ci_low": cohen_d - 1.96 * se_d,
            "cohen_d_ci_high": cohen_d + 1.96 * se_d,
            "wilcoxon_p": wil_p,
            "vip_plsda": float(vip_pls_map.get(feat, np.nan)),
            "vip_oplsda": float(vip_opls_map.get(feat, np.nan)),
            "effect_direction": "up" if lfc > 0 else ("down" if lfc < 0 else "flat"),
            "significance_direction": ("up" if lfc > 0 else "down") if sig else "not_significant",
            "n_reference": int(n_ref), "n_target": int(n_tgt),
        })
    diff_df = pd.DataFrame(stat_rows)
    diff_df["wilcoxon_q"] = _bh(diff_df["wilcoxon_p"].to_numpy(dtype=float)) if len(diff_df) else []
    diff_df["rank_by_p"] = diff_df["pvalue"].rank(ascending=True, method="min").astype(int) if len(diff_df) else []
    diff_df["rank_by_q"] = diff_df["qvalue"].rank(ascending=True, method="min").astype(int) if len(diff_df) else []
    diff_df = diff_df.sort_values(["qvalue", "pvalue", "feature_id"], ascending=[True, True, True], kind="mergesort").reset_index(drop=True)
    b.write_table(
        diff_df, level, "differential_deep",
        title="差异代谢物完整表（效应量 / p / FDR / VIP）",
        caption=f"{ref} vs {tgt}（n={n_ref}+{n_tgt}）：{len(diff_df)} 个代谢物；q<{alpha:g} 显著 {int(diff_df['significant'].sum())} 个"
                f"（上调 {int(((diff_df['significant']) & (diff_df['log2FC'] > 0)).sum())}，"
                f"下调 {int(((diff_df['significant']) & (diff_df['log2FC'] < 0)).sum())}）；"
                f"最小 p={_fmt(diff_df['pvalue'].min(), 4)}，最小 q={_fmt(diff_df['qvalue'].min(), 4)}；"
                "含 Cohen's d、Wilcoxon p/FDR 与 PLS-DA/OPLS-DA VIP。",
    )
    sig_df = diff_df[diff_df["significant"]].copy()
    if len(sig_df):
        b.write_table(
            sig_df, level, "differential_significant",
            title="显著差异代谢物子表",
            caption=f"q<{alpha:g} 的显著差异代谢物 {len(sig_df)} 个（上调 {int((sig_df['log2FC'] > 0).sum())}，"
                    f"下调 {int((sig_df['log2FC'] < 0).sum())}），按 q 值升序。",
        )
    else:
        sig_df = _status_table("NOT_APPLICABLE", f"没有代谢物通过 BH q<{alpha:g} 阈值")
        b.write_table(sig_df, level, "differential_significant",
                      title="显著差异代谢物子表",
                      caption=f"没有代谢物通过 BH q<{alpha:g} 阈值；不伪造显著结果。")
    group_stats_rows = []
    for feat in features:
        for g_label, role, samples_g in ((ref, "reference", ref_samples), (tgt, "target", tgt_samples)):
            vals = processed.loc[feat, samples_g].to_numpy(dtype=float)
            group_stats_rows.append({
                "feature_id": str(feat), "group": str(g_label), "role": role,
                "n": int(len(vals)),
                "mean_log2": float(np.mean(vals)),
                "sd_log2": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
                "median_log2": float(np.median(vals)),
                "q1_log2": float(np.percentile(vals, 25)),
                "q3_log2": float(np.percentile(vals, 75)),
                "min_log2": float(np.min(vals)),
                "max_log2": float(np.max(vals)),
            })
    group_stats_df = pd.DataFrame(group_stats_rows)
    b.write_table(
        group_stats_df, level, "per_metabolite_group_stats",
        title="每代谢物分组统计（长表）",
        caption=f"{len(features)} 个代谢物 × 2 组（{ref} n={n_ref}，{tgt} n={n_tgt}）的均值/SD/中位数/四分位距/范围，"
                "用于箱线图、小提琴图及个体代谢物图。",
    )
    counts = {
        "alpha": alpha,
        "n_features": int(len(diff_df)),
        "n_significant": int(diff_df["significant"].sum()),
        "n_up": int(((diff_df["significant"]) & (diff_df["log2FC"] > 0)).sum()),
        "n_down": int(((diff_df["significant"]) & (diff_df["log2FC"] < 0)).sum()),
        "n_not_significant": int((~diff_df["significant"]).sum()),
        "min_pvalue": float(diff_df["pvalue"].min()) if len(diff_df) else np.nan,
        "min_qvalue": float(diff_df["qvalue"].min()) if len(diff_df) else np.nan,
        "qpcr_like_vip_plsda": int((diff_df["vip_plsda"] > 1).sum()) if "vip_plsda" in diff_df else 0,
        "qpcr_like_vip_oplsda": int((diff_df["vip_oplsda"] > 1).sum()) if "vip_oplsda" in diff_df else 0,
    }
    method_rows = [
        {"metric": "method", "value": "OLS linear model on processed log2 matrix; BH family FDR; Cohen's d; Wilcoxon rank-sum"},
        {"metric": "reference", "value": str(ref)}, {"metric": "target", "value": str(tgt)},
        {"metric": "tested_feature_family", "value": int(len(diff_df))},
        {"metric": "n_reference", "value": int(n_ref)}, {"metric": "n_target", "value": int(n_tgt)},
        {"metric": "alpha", "value": float(alpha)},
        {"metric": "n_significant", "value": counts["n_significant"]},
        {"metric": "n_up", "value": counts["n_up"]}, {"metric": "n_down", "value": counts["n_down"]},
        {"metric": "min_pvalue", "value": counts["min_pvalue"]},
        {"metric": "min_qvalue", "value": counts["min_qvalue"]},
        {"metric": "vip_plsda_available", "value": bool(vip_pls_map)},
        {"metric": "vip_oplsda_available", "value": bool(vip_opls_map)},
        {"metric": "n_vip_plsda_gt1", "value": counts["qpcr_like_vip_plsda"]},
        {"metric": "n_vip_oplsda_gt1", "value": counts["qpcr_like_vip_oplsda"]},
    ]
    b.write_table(pd.DataFrame(method_rows), level, "differential_methods_summary",
                  title="差异代谢物分析方法与阈值摘要",
                  caption=f"线性模型 {ref} vs {tgt}（n={n_ref}+{n_tgt}），BH q<{alpha:g} 显著 {counts['n_significant']} 个"
                          f"（上 {counts['n_up']} / 下 {counts['n_down']}）；同时报告 Cohen's d 与 Wilcoxon 秩和检验；"
                          f"VIP>1：PLS-DA {counts['qpcr_like_vip_plsda']} 个，OPLS-DA {counts['qpcr_like_vip_oplsda']} 个。")
    mark("differential", True)
    ctx["artifacts"]["differential"] = diff_df

    # differential figures
    lfc = diff_df["log2FC"].to_numpy(dtype=float)
    pv = diff_df["pvalue"].to_numpy(dtype=float)
    qv = diff_df["qvalue"].to_numpy(dtype=float)
    sig_mask = diff_df["significant"].to_numpy(dtype=bool)
    up = sig_mask & (lfc > 0)
    down = sig_mask & (lfc < 0)
    fids = diff_df["feature_id"].astype(str).tolist()
    group_colors_pair = pair_colors

    def _vip_size(row_vals):
        vals = np.vstack([
            np.asarray([float(vip_pls_map.get(f, np.nan)) for f in fids], dtype=float),
            np.asarray([float(vip_opls_map.get(f, np.nan)) for f in fids], dtype=float),
        ])
        with np.errstate(invalid="ignore"):
            v = np.nanmax(vals, axis=0)
        v = np.where(np.isfinite(v), v, 1.0)
        return 18 + 22 * np.clip(v, 0, 3)

    # volcano by q with VIP size
    fig, ax = plt.subplots(figsize=(6.2, 5.0))
    sizes = _vip_size(diff_df)
    ax.scatter(lfc[~sig_mask], -np.log10(np.clip(qv[~sig_mask], 1e-300, 1)), s=sizes[~sig_mask],
               color=theme.color("neutral"), alpha=0.65, linewidths=0, label=f"not significant (n={int((~sig_mask).sum())})")
    ax.scatter(lfc[up], -np.log10(np.clip(qv[up], 1e-300, 1)), s=sizes[up],
               color=theme.color("up"), alpha=0.9, linewidths=0, label=f"up (n={int(up.sum())})")
    ax.scatter(lfc[down], -np.log10(np.clip(qv[down], 1e-300, 1)), s=sizes[down],
               color=theme.color("down"), alpha=0.9, linewidths=0, label=f"down (n={int(down.sum())})")
    ax.axhline(-math.log10(max(alpha, 1e-300)), color=theme.color("ink"), lw=0.8, ls="--")
    ax.axvline(0, color=theme.color("muted"), lw=0.6, ls="--")
    top_sig = diff_df.sort_values(["qvalue", "pvalue"], kind="mergesort").head(min(10, len(diff_df)))
    for _, row in top_sig.iterrows():
        ax.annotate(str(row["feature_id"]), (float(row["log2FC"]), -math.log10(max(float(row["qvalue"]), 1e-300))),
                    fontsize=6, color=theme.color("ink"))
    ax.set_xlabel("log2 fold change (target / reference)")
    ax.set_ylabel("-log10(BH q-value)")
    ax.set_title(f"Differential metabolites (q<{alpha:g}: up={int(up.sum())}, down={int(down.sum())}; point size=VIP)")
    ax.legend(frameon=False, fontsize=7.5)
    b.save_figure(
        fig, level, "volcano_q_vip",
        title="图：差异代谢物火山图（BH q 值 + VIP 点大小）",
        caption=f"{ref} vs {tgt}（n={n_ref}+{n_tgt}）{len(diff_df)} 个代谢物：BH q<{alpha:g} 显著 {int(sig_mask.sum())} 个"
                f"（上调 {int(up.sum())}，下调 {int(down.sum())}）；纵轴为 -log10(q)，点大小为 PLS-DA/OPLS-DA 的最大 VIP；"
                f"标注 q 最小的前 {len(top_sig)} 个。",
        how_to="横轴为 log2 倍数变化（target/reference），纵轴为校正后显著性；越靠左上/右上差异越大且越显著，点越大判别贡献越高。颜色按 q 值阈值判定。",
        method="OLS 线性模型 log2FC 与 BH q 值；点大小叠加 PLS-DA/OPLS-DA VIP（不可用时固定大小）",
        params={"reference": ref, "target": tgt, "alpha": alpha, "n_sig": int(sig_mask.sum()),
                "n_up": int(up.sum()), "n_down": int(down.sum())},
    )
    # fold change bar
    fc_sorted = diff_df.sort_values(["log2FC", "feature_id"], ascending=[True, True], kind="mergesort")
    fig, ax = plt.subplots(figsize=(6.0, max(3.4, 0.25 * len(fc_sorted) + 1.4)))
    cols_fc = [theme.color("up") if (s and l > 0) else (theme.color("down") if (s and l < 0) else theme.color("neutral"))
               for l, s in zip(fc_sorted["log2FC"], fc_sorted["significant"])]
    ax.barh(range(len(fc_sorted)), fc_sorted["log2FC"], color=cols_fc, alpha=0.88)
    ax.axvline(0, color=theme.color("ink"), lw=0.8)
    ax.set_yticks(range(len(fc_sorted)))
    ax.set_yticklabels(fc_sorted["feature_id"].astype(str), fontsize=6.5)
    ax.set_xlabel("log2 fold change (target / reference)")
    ax.set_title(f"Fold change per metabolite (n={len(fc_sorted)})")
    b.save_figure(
        fig, level, "fold_change_bar",
        title="图：代谢物 fold-change 条形图",
        caption=f"{len(fc_sorted)} 个代谢物的 log2 倍数变化（{tgt}/{ref}），按 log2FC 升序；"
                f"橙色=显著上调（n={int(up.sum())}），蓝色=显著下调（n={int(down.sum())}），灰色=不显著。",
        how_to="每个条形为一个代谢物的 log2FC，向右表示在 target 组升高、向左表示降低；颜色表示是否通过 BH q 阈值。",
        method="线性模型 log2FC（processed log2 均值差）",
        params={"reference": ref, "target": tgt, "alpha": alpha},
    )
    # lollipop: -log10 q sorted
    lol = diff_df.sort_values(["qvalue", "pvalue", "feature_id"], ascending=[True, True, True], kind="mergesort")
    fig, ax = plt.subplots(figsize=(6.0, max(3.4, 0.25 * len(lol) + 1.4)))
    ypos = np.arange(len(lol))
    xlol = -np.log10(np.clip(lol["qvalue"].to_numpy(dtype=float), 1e-300, 1.0))
    col_lol = [theme.color("up") if (s and l > 0) else (theme.color("down") if (s and l < 0) else theme.color("neutral"))
               for l, s in zip(lol["log2FC"], lol["significant"])]
    ax.hlines(ypos, 0, xlol, color=col_lol, lw=1.2, alpha=0.8)
    ax.scatter(xlol, ypos, color=col_lol, s=26, zorder=3, edgecolors="white", linewidths=0.3)
    ax.axvline(-math.log10(max(alpha, 1e-300)), color=theme.color("ink"), lw=0.9, ls="--",
               label=f"q={alpha:g}")
    ax.set_yticks(ypos)
    ax.set_yticklabels(lol["feature_id"].astype(str), fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("-log10(BH q-value)")
    ax.set_title("Lollipop plot of metabolite significance")
    ax.legend(frameon=False, fontsize=8)
    b.save_figure(
        fig, level, "lollipop_q",
        title="图：差异代谢物火柴杆图（-log10 q）",
        caption=f"{len(lol)} 个代谢物按 BH q 升序排列；杆长=-log10(q)，虚线 q={alpha:g}；"
                f"颜色表示显著上调/下调/不显著；显著 {int(sig_mask.sum())} 个。",
        how_to="每个点/横线代表一个代谢物，横轴越靠右 q 值越小（越显著）；颜色给出变化方向与显著性。",
        method="线性模型 BH q 值；火柴杆图按 q 排序",
        params={"alpha": alpha, "n_features": int(len(lol))},
    )
    # cohen d forest
    cd = diff_df.sort_values(["cohen_d", "feature_id"], ascending=[True, True], kind="mergesort")
    fig, ax = plt.subplots(figsize=(6.0, max(3.4, 0.25 * len(cd) + 1.4)))
    ypos = np.arange(len(cd))
    cols_cd = [theme.color("up") if (s and d > 0) else (theme.color("down") if (s and d < 0) else theme.color("neutral"))
               for d, s in zip(cd["cohen_d"], cd["significant"])]
    ax.hlines(ypos, cd["cohen_d_ci_low"], cd["cohen_d_ci_high"], color=cols_cd, lw=1.2, alpha=0.8)
    ax.scatter(cd["cohen_d"], ypos, color=cols_cd, s=22, zorder=3)
    ax.axvline(0, color=theme.color("ink"), lw=0.8, ls="--")
    ax.set_yticks(ypos)
    ax.set_yticklabels(cd["feature_id"].astype(str), fontsize=6.5)
    ax.set_xlabel("Cohen's d (target - reference, pooled SD)")
    ax.set_title("Standardized effect size (Cohen's d with 95% CI)")
    b.save_figure(
        fig, level, "cohen_d_forest",
        title="图：差异代谢物效应量森林图（Cohen's d）",
        caption=f"{len(cd)} 个代谢物的标准化均值差 Cohen's d 及 95% 置信区间（近似），按 d 排序；"
                f"最大 |d|={_fmt(float(cd['cohen_d'].abs().max()))}（{cd.loc[cd['cohen_d'].abs().idxmax(), 'feature_id']}）；"
                f"显著 {int(sig_mask.sum())} 个。",
        how_to="每个点为一个代谢物的 Cohen's d，横线为 95% CI；远离 0 虚线表示组间差异效应量大，横线跨 0 提示不确定性大。",
        method="Cohen's d=(mean_target-mean_reference)/pooled SD；95% CI 用大样本近似",
        params={"reference": ref, "target": tgt},
    )
    # VIP bars from PLS/OPLS maps (only if available)
    for model_name, vip_map, fig_name, level_label in (
        ("PLS-DA", vip_pls_map, "vip_plsda_bar", "plsda_vip_bar"),):
        pass
    # PLS VIP separate top figure in differential block (distinct from multivariate VIP? use same data; avoid duplicate)
    # Instead plot combined VIP comparison if both present
    if vip_pls_map and vip_opls_map:
        common = [f for f in features if f in vip_pls_map and f in vip_opls_map]
        if common:
            vdf = pd.DataFrame({"feature_id": common, "vip_plsda": [vip_pls_map[f] for f in common],
                                "vip_oplsda": [vip_opls_map[f] for f in common]})
            vdf = vdf.sort_values(["vip_oplsda", "feature_id"], ascending=[False, True], kind="mergesort").head(min(20, len(vdf)))
            fig, ax = plt.subplots(figsize=(6.2, max(3.4, 0.26 * len(vdf) + 1.4)))
            ypos = np.arange(len(vdf))
            ax.barh(ypos - 0.18, vdf["vip_plsda"], height=0.34, color=theme.categorical(0), alpha=0.85, label="PLS-DA VIP")
            ax.barh(ypos + 0.18, vdf["vip_oplsda"], height=0.34, color=theme.color("accent"), alpha=0.85, label="OPLS-DA VIP")
            ax.axvline(1.0, color=theme.color("ink"), lw=0.9, ls="--")
            ax.set_yticks(ypos)
            ax.set_yticklabels(vdf["feature_id"].astype(str), fontsize=6.8)
            ax.set_xlabel("VIP")
            ax.set_title("VIP comparison: PLS-DA vs OPLS-DA")
            ax.legend(frameon=False, fontsize=7.5)
            b.save_figure(
                fig, level, "vip_model_comparison",
                title="图：PLS-DA 与 OPLS-DA VIP 对比",
                caption=f"前 {len(vdf)} 个代谢物的 PLS-DA VIP（蓝）与 OPLS-DA VIP（朱红）对比；"
                        f"两种模型 VIP 均>1 的代谢物 {int(((vdf['vip_plsda'] > 1) & (vdf['vip_oplsda'] > 1)).sum())} 个；"
                        "虚线 VIP=1。",
                how_to="每个代谢物有两条并排柱；两模型都高且>1 的代谢物判别证据更一致。VIP 是多元重要性，不等同于单变量显著。",
                method="PLS-DA 多成分 VIP 与 OPLS-DA 预测成分 VIP 并排比较",
                params={"n_features_shown": int(len(vdf)), "n_common": len(common)},
            )
    # heatmaps
    def _zscore_mat(mat: np.ndarray) -> np.ndarray:
        mean = np.mean(mat, axis=1, keepdims=True)
        sd = np.std(mat, axis=1, ddof=0, keepdims=True)
        sd = np.where(sd > 1e-12, sd, 1.0)
        return (mat - mean) / sd

    def _clustered_heatmap(mat: np.ndarray, row_labels: list[str], col_labels: list[str],
                           row_cluster: bool, col_cluster: bool, title: str, cbar_label: str,
                           vmin: float = -2.5, vmax: float = 2.5):
        row_order = np.arange(mat.shape[0])
        col_order = np.arange(mat.shape[1])
        if row_cluster and mat.shape[0] > 1:
            try:
                row_order = leaves_list(linkage(mat, method="average"))
            except Exception:  # noqa: BLE001
                row_order = np.arange(mat.shape[0])
        if col_cluster and mat.shape[1] > 1:
            try:
                col_order = leaves_list(linkage(mat.T, method="average"))
            except Exception:  # noqa: BLE001
                col_order = np.arange(mat.shape[1])
        ordered = mat[row_order][:, col_order]
        fig, ax = plt.subplots(figsize=(max(6.0, min(11.0, 0.16 * mat.shape[1] + 3.0)),
                                          max(3.8, min(12.0, 0.20 * mat.shape[0] + 1.8))))
        im = ax.imshow(ordered, aspect="auto", cmap=theme.diverging_cmap(), vmin=vmin, vmax=vmax,
                       interpolation="nearest")
        ax.set_yticks(range(mat.shape[0]))
        ax.set_yticklabels([str(row_labels[i]) for i in row_order], fontsize=6.5)
        if mat.shape[1] <= 60:
            ax.set_xticks(range(mat.shape[1]))
            ax.set_xticklabels([str(col_labels[i]) for i in col_order], rotation=90, fontsize=5.8)
        else:
            ax.set_xticks([])
        ax.set_title(title)
        fig.colorbar(im, ax=ax, shrink=0.75, label=cbar_label)
        return fig, row_order, col_order

    if len(diff_df):
        sig_feats = diff_df.loc[diff_df["significant"], "feature_id"].astype(str).tolist()
        heat_feats = sig_feats if sig_feats else diff_df.head(min(10, len(diff_df)))["feature_id"].astype(str).tolist()
        mat = processed.loc[heat_feats, pair_samples].to_numpy(dtype=float)
        zmat = _zscore_mat(mat)
        fig, _ro, _co = _clustered_heatmap(
            zmat, heat_feats, pair_samples, True, True,
            f"Differential metabolites heatmap (q<{alpha:g}: {len(sig_feats)}; shown {len(heat_feats)})", "Row z-score")
        b.save_figure(
            fig, level, "heatmap_significant",
            title="图：显著差异代谢物聚类热图（z-score）",
            caption=(f"q<{alpha:g} 的显著代谢物 {len(sig_feats)} 个" if sig_feats else f"无 q<{alpha:g} 显著代谢物，展示 q 最小前 {len(heat_feats)} 个")
                    + f"；行 z-score；样本 n={len(pair_samples)}（{ref} n={n_ref}，{tgt} n={n_tgt}）；行/列按平均连接层次聚类排序。",
            how_to="红色表示该代谢物在该样本中高于其特征均值，蓝色低于均值；行按聚类排列，颜色模式相近的代谢物倾向共变化。",
            method="processed log2 矩阵按行 z-score 后双向平均连接聚类（Euclidean）",
            params={"n_features": len(heat_feats), "n_samples": len(pair_samples), "significant_only": bool(sig_feats)},
        )
        # all features heatmap ordered by group
        all_mat = processed.loc[features, pair_samples].to_numpy(dtype=float)
        all_z = _zscore_mat(all_mat)
        ordered_samples = ref_samples + tgt_samples
        col_order = [pair_samples.index(s) for s in ordered_samples]
        row_order = np.arange(len(features))
        if len(diff_df):
            qmap = dict(zip(diff_df["feature_id"].astype(str), diff_df["qvalue"]))
            row_order = np.array(sorted(range(len(features)), key=lambda i: (qmap.get(str(features[i]), 1.0), str(features[i]))))
        fig, ax = plt.subplots(figsize=(max(6.5, min(11.0, 0.18 * len(pair_samples) + 3.2)),
                                          max(3.8, min(12.0, 0.22 * len(features) + 1.8))))
        im = ax.imshow(all_z[row_order][:, col_order], aspect="auto", cmap=theme.diverging_cmap(),
                       vmin=-2.5, vmax=2.5, interpolation="nearest")
        ax.set_yticks(range(len(features)))
        ax.set_yticklabels([str(features[i]) for i in row_order], fontsize=6)
        ax.set_xticks(range(len(pair_samples)))
        ax.set_xticklabels([str(s) for s in ordered_samples], rotation=90, fontsize=5.5)
        if n_ref < len(pair_samples):
            ax.axvline(n_ref - 0.5, color=theme.color("ink"), lw=1.0, ls="--")
        ax.set_title(f"All metabolites heatmap (row z-score, group-ordered samples, n={len(pair_samples)})")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Row z-score")
        b.save_figure(
            fig, level, "heatmap_all",
            title="图：全部代谢物热图（按分组排序）",
            caption=f"全部 {len(features)} 个代谢物在 {len(pair_samples)} 个样本中的行 z-score 热图；"
                    f"列按组排列（左侧 {ref} n={n_ref}，虚线右侧 {tgt} n={n_tgt}）；行按 q 值升序。",
            how_to="红色表示相对该行均值更高、蓝色更低；同组样本颜色模式一致、组间模式不同的行即为差异代谢物候选。",
            method="processed log2 矩阵行 z-score；列按 reference 后 target 顺序，行按 q 升序",
            params={"n_features": len(features), "n_samples": len(pair_samples)},
        )
        # group mean heatmap
        gl = ctx["group_levels"]
        gm = np.vstack([processed.loc[features, [s for s in bio_samples if str(meta.at[s, group_col]) == g]].mean(axis=1).to_numpy(dtype=float)
                        if any(str(meta.at[s, group_col]) == g for s in bio_samples) else np.zeros(len(features))
                        for g in gl])
        gm = gm.T  # features x groups
        gm_z = _zscore_mat(gm)
        gm_order = np.arange(len(features))
        if len(diff_df):
            gm_order = row_order
        fig, ax = plt.subplots(figsize=(max(4.2, 1.2 * len(gl) + 2.6), max(3.8, min(12.0, 0.22 * len(features) + 1.8))))
        im = ax.imshow(gm_z[gm_order], aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.2, vmax=2.2,
                       interpolation="nearest")
        for i in range(gm_z.shape[0]):
            for j in range(gm_z.shape[1]):
                ax.text(j, i, f"{gm_z[i, j]:.2f}", ha="center", va="center", fontsize=5.0, color=theme.color("ink"))
        ax.set_yticks(range(len(features)))
        ax.set_yticklabels([str(features[i]) for i in gm_order], fontsize=6)
        ax.set_xticks(range(len(gl)))
        ax.set_xticklabels(gl, fontsize=8)
        ax.set_title("Group-mean metabolite profiles (row z-score)")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Row z-score")
        b.save_figure(
            fig, level, "heatmap_group_mean",
            title="图：分组均值代谢谱热图（z-score）",
            caption=f"{len(features)} 个代谢物在 {len(gl)} 个分组（" + "、".join(
                f"{g}=n{int((ctx['bio_groups'] == g).sum())}" for g in gl) + "）的均值 log2 表达行 z-score；"
                     "每格标注 z 值。",
            how_to="每行为一个代谢物在各分组均值上的标准化谱；红/蓝表示该组均值高于/低于该代谢物跨组均值。",
            method="processed log2 矩阵按生物学分组求均值，再按特征跨组 z-score",
            params={"n_features": len(features), "groups": gl},
        )
        # sample dendrogram
        sample_mat = _zscore_mat(processed.loc[features, pair_samples].to_numpy(dtype=float))
        try:
            zlink = linkage(pdist(sample_mat.T, metric="euclidean"), method="average")
            fig, ax = plt.subplots(figsize=(max(6.5, 0.22 * len(pair_samples) + 2.5), 4.4))
            dendrogram(zlink, labels=[str(s) for s in pair_samples], ax=ax,
                       above_threshold_color=theme.color("muted"), color_threshold=0, leaf_font_size=6)
            ax.set_ylabel("Distance")
            ax.set_title(f"Sample hierarchical clustering dendrogram (n={len(pair_samples)})")
            b.save_figure(
                fig, level, "dendrogram_samples",
                title="图：样本层次聚类树",
                caption=f"{len(pair_samples)} 个样本基于 {len(features)} 个代谢物行 z-score 的 Euclidean 距离平均连接聚类树；"
                        f"分组 {ref} n={n_ref}、{tgt} n={n_tgt}；树高代表合并距离。",
                how_to="叶节点为样本，分支越短表示样本间代谢谱越相似；同组样本若聚在同一大支说明组间整体差异明显。",
                method="行 z-score 后样本间 Euclidean 距离，average linkage 层次聚类",
                params={"n_samples": len(pair_samples), "n_features": len(features), "linkage": "average"},
            )
        except Exception:  # noqa: BLE001
            pass
    # violin top10
    topq = diff_df.sort_values(["qvalue", "pvalue", "feature_id"], kind="mergesort").head(min(10, len(diff_df)))
    if len(topq):
        ncol = min(5, len(topq))
        nrow = int(math.ceil(len(topq) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(2.05 * ncol + 1.2, 2.7 * nrow + 0.9), squeeze=False)
        for idx, (_, row) in enumerate(topq.iterrows()):
            ax = axes[idx // ncol, idx % ncol]
            feat = str(row["feature_id"])
            xr = processed.loc[feat, ref_samples].to_numpy(dtype=float)
            xt = processed.loc[feat, tgt_samples].to_numpy(dtype=float)
            parts = ax.violinplot([xr, xt], positions=[1, 2], showmeans=False, showextrema=False, widths=0.7)
            for i, body in enumerate(parts["bodies"]):
                body.set_facecolor(group_colors_pair.get(g := (ref if i == 0 else tgt), theme.categorical(i)))
                body.set_edgecolor(theme.color("spine"))
                body.set_alpha(0.35)
            bp = ax.boxplot([xr, xt], positions=[1, 2], widths=0.16, patch_artist=True, showfliers=False,
                            medianprops={"color": theme.color("ink"), "lw": 0.8})
            for i, patch in enumerate(bp["boxes"]):
                patch.set_facecolor([group_colors_pair.get(ref, theme.categorical(0)),
                                     group_colors_pair.get(tgt, theme.categorical(1))][i])
                patch.set_alpha(0.8)
            ax.set_xticks([1, 2])
            ax.set_xticklabels([ref, tgt], fontsize=7)
            ax.set_title(f"{feat}\nq={_fmt(row['qvalue'], 3)}", fontsize=7.5)
            ax.tick_params(axis="y", labelsize=6.5)
        for idx in range(len(topq), nrow * ncol):
            axes[idx // ncol, idx % ncol].axis("off")
        fig.suptitle(f"Top {len(topq)} differential metabolites by BH q (violins)", fontsize=10)
        b.save_figure(
            fig, level, "violin_top10",
            title="图：差异显著代谢物小提琴图（前 10）",
            caption=f"按 BH q 值取前 {len(topq)} 个代谢物（共 {len(diff_df)} 个）在 {ref}（n={n_ref}）与 {tgt}（n={n_tgt}）"
                    f"的分布小提琴图；每个子图标题给出 q 值；显著 {int(sig_mask.sum())} 个。",
            how_to="每个子图一个小提琴：宽度反映该组样本分布的密度，内部小箱体中位线为中位数；两组分布分离越明显差异越大。",
            method="processed log2 水平按组绘制小提琴 + 箱线；选择规则为 q 值升序前 10",
            params={"n_features": int(len(topq)), "reference": ref, "target": tgt},
        )
    # boxplot top12
    top12 = diff_df.sort_values(["qvalue", "pvalue", "feature_id"], kind="mergesort").head(min(12, len(diff_df)))
    if len(top12):
        ncol = min(4, len(top12))
        nrow = int(math.ceil(len(top12) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(2.5 * ncol + 1.0, 2.9 * nrow + 0.9), squeeze=False)
        for idx, (_, row) in enumerate(top12.iterrows()):
            ax = axes[idx // ncol, idx % ncol]
            feat = str(row["feature_id"])
            xr = processed.loc[feat, ref_samples].to_numpy(dtype=float)
            xt = processed.loc[feat, tgt_samples].to_numpy(dtype=float)
            bp = ax.boxplot([xr, xt], positions=[1, 2], widths=0.5, patch_artist=True, showfliers=False,
                            medianprops={"color": theme.color("ink"), "lw": 0.9})
            for i, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(group_colors_pair.get([ref, tgt][i], theme.categorical(i)))
                patch.set_alpha(0.38)
                patch.set_edgecolor(theme.color("spine"))
            rng = np.random.default_rng(seed + idx)
            for i, vals in enumerate([xr, xt]):
                jit = rng.uniform(-0.10, 0.10, size=len(vals))
                ax.scatter(np.full(len(vals), i + 1) + jit, vals, s=10,
                           color=group_colors_pair.get([ref, tgt][i], theme.categorical(i)),
                           alpha=0.8, linewidths=0)
            ax.set_xticks([1, 2])
            ax.set_xticklabels([ref, tgt], fontsize=7)
            ax.set_title(f"{feat}\nq={_fmt(row['qvalue'], 3)}, log2FC={_fmt(row['log2FC'], 2)}", fontsize=7.5)
            ax.tick_params(axis="y", labelsize=6.5)
        for idx in range(len(top12), nrow * ncol):
            axes[idx // ncol, idx % ncol].axis("off")
        fig.suptitle(f"Top {len(top12)} differential metabolites (box + individual points)", fontsize=10)
        b.save_figure(
            fig, level, "boxplot_top12",
            title="图：差异代谢物箱线图（前 12，含样本散点）",
            caption=f"按 q 值取前 {len(top12)} 个代谢物在 {ref}（n={n_ref}）与 {tgt}（n={n_tgt}）的箱线图与个体样本点；"
                    f"子图标注 q 与 log2FC；q<{alpha:g} 显著 {int(sig_mask.sum())} 个。",
            how_to="箱体为四分位距、中线为中位数，每个点为样本；组间箱体位置差异与点分布分离程度反映差异一致性。",
            method="processed log2 值按组箱线图 + 固定种子抖动散点",
            params={"n_features": int(len(top12)), "reference": ref, "target": tgt},
        )
    # per-metabolite figures (all features, genuinely different data each)
    for idx, feat in enumerate(features):
        xr = processed.loc[feat, ref_samples].to_numpy(dtype=float) if ref_samples else np.array([])
        xt = processed.loc[feat, tgt_samples].to_numpy(dtype=float) if tgt_samples else np.array([])
        row = diff_df.loc[diff_df["feature_id"] == str(feat)]
        q_v = float(row["qvalue"].iloc[0]) if len(row) else np.nan
        p_v = float(row["pvalue"].iloc[0]) if len(row) else np.nan
        lfc_v = float(row["log2FC"].iloc[0]) if len(row) else np.nan
        vipv = max(float(row["vip_plsda"].iloc[0]) if (len(row) and np.isfinite(row["vip_plsda"].iloc[0])) else np.nan,
                   float(row["vip_oplsda"].iloc[0]) if (len(row) and np.isfinite(row["vip_oplsda"].iloc[0])) else np.nan)
        fig, ax = plt.subplots(figsize=(4.8, 4.2))
        groups_data = [xr, xt]
        if any(len(v) for v in groups_data):
            try:
                parts = ax.violinplot([v for v in groups_data if len(v) > 0], positions=[i + 1 for i, v in enumerate(groups_data) if len(v) > 0],
                                      showmeans=False, showextrema=False, widths=0.68)
                present_idx = [i for i, v in enumerate(groups_data) if len(v) > 0]
                for k_i, body in enumerate(parts["bodies"]):
                    gi = present_idx[k_i]
                    body.set_facecolor(group_colors_pair.get([ref, tgt][gi], theme.categorical(gi)))
                    body.set_edgecolor(theme.color("spine"))
                    body.set_alpha(0.32)
            except Exception:  # noqa: BLE001
                pass
            bp = ax.boxplot([v for v in groups_data if len(v) > 0],
                            positions=[i + 1 for i, v in enumerate(groups_data) if len(v) > 0],
                            widths=0.18, patch_artist=True, showfliers=False,
                            medianprops={"color": theme.color("ink"), "lw": 0.9})
            present_idx = [i for i, v in enumerate(groups_data) if len(v) > 0]
            for k_i, patch in enumerate(bp["boxes"]):
                gi = present_idx[k_i]
                patch.set_facecolor(group_colors_pair.get([ref, tgt][gi], theme.categorical(gi)))
                patch.set_alpha(0.75)
                patch.set_edgecolor(theme.color("spine"))
            rng = np.random.default_rng(seed + 1000 + idx)
            for i, vals in enumerate(groups_data):
                if len(vals) == 0:
                    continue
                jit = rng.uniform(-0.09, 0.09, size=len(vals))
                ax.scatter(np.full(len(vals), i + 1) + jit, vals, s=13,
                           color=group_colors_pair.get([ref, tgt][i], theme.categorical(i)),
                           alpha=0.8, linewidths=0)
            ax.set_xticks([1, 2])
            ax.set_xticklabels([f"{ref} (n={n_ref})", f"{tgt} (n={n_tgt})"], fontsize=8)
        ax.set_ylabel("log2 intensity")
        ax.set_title(f"{feat} | log2FC={_fmt(lfc_v, 3)}, q={_fmt(q_v, 4)}"
                     + (f", VIP={_fmt(vipv, 2)}" if np.isfinite(vipv) else ""), fontsize=8.5)
        b.save_figure(
            fig, level, f"metabolite_{_safe_token(feat, 40)}",
            title=f"图：代谢物 {feat} 分组分布（箱线+小提琴+个体点）",
            caption=f"代谢物 {feat} 在 {ref}（n={n_ref}）与 {tgt}（n={n_tgt}）的 processed log2 强度："
                    f"log2FC={_fmt(lfc_v, 4)}，p={_fmt(p_v, 4)}，BH q={_fmt(q_v, 4)}"
                    + (f"，最大 VIP={_fmt(vipv, 3)}" if np.isfinite(vipv) else "")
                    + f"；{'显著' if (np.isfinite(q_v) and q_v < alpha) else '未达显著'}（q<{alpha:g} 阈值）。",
            how_to="左右两组分别展示箱线、小提琴与每个样本点；组间位置分离、点分布重叠少表示差异更可靠。",
            method="processed log2 矩阵逐代谢物分组箱线图 + 小提琴 + 固定种子抖动散点；统计来自线性模型/BH",
            params={"feature_id": str(feat), "log2FC": lfc_v, "pvalue": p_v, "qvalue": q_v,
                    "vip": vipv if np.isfinite(vipv) else None, "reference": ref, "target": tgt},
        )
    # pvalue histogram and QQ
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    n_p = len(pv)
    bins = min(20, max(5, int(math.sqrt(n_p)) + 2)) if n_p else 5
    ax.hist(pv, bins=bins, range=(0, 1), color=theme.categorical(0), alpha=0.82, edgecolor="white")
    ax.axhline(n_p / bins, color=theme.color("accent"), lw=1.0, ls="--", label="uniform expectation")
    ax.set_xlabel("Raw p-value")
    ax.set_ylabel("Number of metabolites")
    ax.set_title(f"P-value distribution (n={n_p} metabolites)")
    ax.legend(frameon=False, fontsize=8)
    b.save_figure(
        fig, level, "pvalue_histogram",
        title="图：差异检验 p 值分布直方图",
        caption=f"{n_p} 个代谢物线性模型原始 p 值分布（{bins} 个等宽箱）；虚线为均匀分布期望 "
                f"{_fmt(n_p / bins, 2)}/箱；p<{alpha:g} 的比例 {_fmt(float(np.mean(pv < alpha)) * 100 if n_p else 0, 1)}%。",
        how_to="若真实信号少，p 值应接近均匀分布（虚线）；若左端（p 小）明显富集，说明存在真实组间差异信号。",
        method="OLS 线性模型原始 p 值（未经多重校正）直方图",
        params={"n_features": int(n_p), "bins": int(bins)},
    )
    if n_p >= 2:
        sorted_p = np.sort(pv)
        expected = (np.arange(1, n_p + 1) - 0.5) / n_p
        fig, ax = plt.subplots(figsize=(5.0, 4.6))
        ax.scatter(-np.log10(np.clip(expected, 1e-300, 1)), -np.log10(np.clip(sorted_p, 1e-300, 1)),
                   s=22, color=theme.categorical(0), alpha=0.85, linewidths=0)
        lim = max(float(np.max(-np.log10(np.clip(sorted_p, 1e-300, 1)))), 1.0) * 1.05
        ax.plot([0, lim], [0, lim], color=theme.color("accent"), lw=1.0, ls="--", label="null expectation")
        ax.set_xlabel("Expected -log10(p) under uniform null")
        ax.set_ylabel("Observed -log10(p)")
        ax.set_title(f"P-value Q-Q plot (n={n_p} metabolites)")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "pvalue_qq",
            title="图：p 值 Q-Q 图",
            caption=f"{n_p} 个代谢物 p 值的 Q-Q 图（观测 -log10 p vs 均匀零假设期望）；"
                    f"观测最大 -log10 p={_fmt(float(-np.log10(max(float(np.min(pv)), 1e-300))), 2)}；"
                    "虚线为零假设 y=x。",
            how_to="点沿虚线表示与零假设一致；点明显向上偏离虚线说明 p 值比随机期望更小，即存在差异信号。",
            method="原始 p 值排序 vs uniform(0,1) 期望分位数",
            params={"n_features": int(n_p)},
        )
    # direction bar
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    cats = ["up", "down", "not significant"]
    vals = [int(up.sum()), int(down.sum()), int((~sig_mask).sum())]
    ax.bar(range(3), vals, color=[theme.color("up"), theme.color("down"), theme.color("neutral")], alpha=0.88)
    for i, v in enumerate(vals):
        ax.text(i, v, str(v), ha="center", va="bottom", fontsize=9)
    ax.set_xticks(range(3))
    ax.set_xticklabels(cats, fontsize=8)
    ax.set_ylabel("Number of metabolites")
    ax.set_title(f"Differential call summary (alpha={alpha:g})")
    b.save_figure(
        fig, level, "direction_summary_bar",
        title="图：差异代谢物方向汇总",
        caption=f"BH q<{alpha:g} 判定：上调 {vals[0]}、下调 {vals[1]}、不显著 {vals[2]}（总计 {sum(vals)}）。",
        how_to="柱高为代谢物数量；用于快速核对显著上调/下调与不显著的构成。",
        method="differential_deep 的 significant 与 log2FC 方向计数",
        params={"alpha": alpha, "n_up": vals[0], "n_down": vals[1], "n_not_significant": vals[2]},
    )
    return {"figures": len(b.figures), "tables": len(b.tables), "n_significant": int(sig_mask.sum())}


# --------------------------------------------------------------------------- 9.Advanced profiles / K-means / stage


def _build_profile(ctx: dict[str, Any]) -> dict[str, Any] | None:
    processed: pd.DataFrame = ctx["processed"]
    meta: pd.DataFrame = ctx["meta"]
    group_col: str = ctx["group_col"]
    bio_samples: list[str] = ctx["bio_samples"]
    if len(bio_samples) < 2 or processed.shape[0] < 1:
        return None
    stage_col = _find_stage_column(list(meta.columns), meta, samples=bio_samples, group_col=group_col)
    features = list(processed.index)
    if stage_col is not None:
        stage_series = meta.loc[bio_samples, stage_col].astype(str)
        levels = _ordered_levels(stage_series)
        cols = []
        labels = []
        for lvl in levels:
            ss = [s for s in bio_samples if str(meta.at[s, stage_col]) == lvl]
            if not ss:
                continue
            cols.append(processed.loc[features, ss].mean(axis=1).to_numpy(dtype=float))
            labels.append(str(lvl))
        mat = np.column_stack(cols) if cols else np.zeros((len(features), 0))
        return {"mode": "stage_metadata", "column": stage_col, "labels": labels,
                "matrix": mat, "features": features, "source_series": stage_series}
    levels = ctx["group_levels"]
    if len(levels) >= 2:
        cols, labels = [], []
        for lvl in levels:
            ss = [s for s in bio_samples if str(meta.at[s, group_col]) == lvl]
            if not ss:
                continue
            cols.append(processed.loc[features, ss].mean(axis=1).to_numpy(dtype=float))
            labels.append(str(lvl))
        mat = np.column_stack(cols) if cols else np.zeros((len(features), 0))
        return {"mode": "group_exploratory", "column": group_col, "labels": labels,
                "matrix": mat, "features": features, "note": "无时间/阶段列；以生物学分组均值作为探索性 profile 轴"}
    mat = processed.loc[features, bio_samples].to_numpy(dtype=float)
    return {"mode": "sample_exploratory", "column": None, "labels": [str(s) for s in bio_samples],
            "matrix": mat, "features": features, "note": "无分组/时间列；以单样本 z-score profile 作为探索性轴"}


def _zscore_rows(mat: np.ndarray) -> np.ndarray:
    mat = np.asarray(mat, dtype=float)
    if mat.size == 0:
        return mat.copy()
    mean = np.mean(mat, axis=1, keepdims=True)
    sd = np.std(mat, axis=1, ddof=0, keepdims=True)
    sd = np.where(sd > 1e-12, sd, 1.0)
    return (mat - mean) / sd


def _level_advanced(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any]:
    level = LEVEL_ADV
    processed: pd.DataFrame = ctx["processed"]
    meta: pd.DataFrame = ctx["meta"]
    meta_bio: pd.DataFrame = ctx["meta_bio"]
    group_col: str = ctx["group_col"]
    bio_samples: list[str] = ctx["bio_samples"]
    pair_samples: list[str] = ctx["pair_samples"]
    pair_groups: pd.Series = ctx["pair_groups"]
    ref, tgt = ctx["reference"], ctx["target"]
    alpha = float(ctx["alpha"])
    seed = int(ctx["seed"])
    features = list(processed.index)
    mark = ctx["_mark"]
    bio_groups: pd.Series = ctx["bio_groups"]
    group_levels = ctx["group_levels"]
    bio_colors = _group_color_map(group_levels)
    pair_colors = _group_color_map([ref, tgt] if (ref and tgt) else group_levels)

    # ------------------------------------------------ K-means trend / clustering
    profile = _build_profile(ctx)
    kmeans_info: dict[str, Any] | None = None
    km_models: dict[int, dict[str, Any]] = {}
    km_selected: dict[str, Any] | None = None
    if profile is not None and profile["matrix"].shape[1] >= 1 and profile["matrix"].shape[0] >= 3:
        X_prof = _zscore_rows(profile["matrix"])
        n_feat, n_dims = X_prof.shape
        candidate_ks = [k for k in (2, 3, 4) if 2 <= k <= n_feat - 1]
        selection_rows = []
        for k in candidate_ks:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                km = KMeans(n_clusters=k, random_state=seed, n_init=10).fit(X_prof)
                labels = km.labels_.astype(int)
                n_uniq = len(set(labels.tolist()))
                if 2 <= n_uniq <= n_feat - 1:
                    try:
                        sil = float(silhouette_score(X_prof, labels, metric="euclidean"))
                    except Exception:  # noqa: BLE001
                        sil = -1.0
                else:
                    sil = -1.0
            inertia = float(km.inertia_)
            bic_proxy = float(n_feat * math.log(max(inertia / max(n_feat, 1), 1e-12)) + k * n_dims * math.log(max(n_feat, 1)))
            km_models[k] = {"model": km, "labels": labels, "silhouette": sil, "inertia": inertia,
                            "bic_proxy": bic_proxy}
            selection_rows.append({"k": int(k), "inertia": inertia, "silhouette": sil,
                                   "bic_proxy": bic_proxy, "n_clusters": int(n_uniq), "selected": False})
        if selection_rows:
            # choose max silhouette; tie smaller k; if all <= -1 choose smallest k
            valid_rows = [r for r in selection_rows if r["silhouette"] > -0.999]
            if valid_rows:
                best = max(valid_rows, key=lambda r: (round(r["silhouette"], 12), -r["k"]))
            else:
                best = selection_rows[0]
            for row in selection_rows:
                row["selected"] = bool(row["k"] == best["k"])
            sel_k = int(best["k"])
            km_sel = km_models[sel_k]
            selection_df = pd.DataFrame(selection_rows)
            b.write_table(
                selection_df, level, "kmeans_selection",
                title="K-means 聚类 k 选择（BIC 代理 / 轮廓系数）",
                caption=f"在特征 z-score profile（{profile['mode']}，{n_feat} 特征 × {n_dims} 轴）上拟合 k=2..4："
                        + "；".join(f"k={int(r['k'])} silhouette={_fmt(r['silhouette'])} BIC_proxy={_fmt(r['bic_proxy'], 1)}"
                                    for r in selection_rows)
                        + f"；按轮廓系数选择 k={sel_k}。",
            )
            # centers tables/figures per k
            dim_labels = [str(d) for d in profile["labels"]]
            for k in candidate_ks:
                km = km_models[k]["model"]
                labels = km_models[k]["labels"]
                centers = np.asarray(km.cluster_centers_, dtype=float)
                center_rows = []
                for ci in range(centers.shape[0]):
                    row = {"cluster": f"K{ci + 1}", "n_features": int((labels == ci).sum())}
                    for j, dl in enumerate(dim_labels):
                        row[f"axis_{j + 1}_{_safe_token(dl, 16)}"] = float(centers[ci, j])
                    center_rows.append(row)
                centers_df = pd.DataFrame(center_rows)
                b.write_table(
                    centers_df, level, f"kmeans_centers_k{k}",
                    title=f"K-means 聚类中心表（k={k}）",
                    caption=f"k={k} 的 {centers.shape[0]} 个聚类中心在 {n_dims} 个 profile 轴"
                            f"（{', '.join(dim_labels[:6])}{'...' if len(dim_labels) > 6 else ''}）上的 z-score 均值；"
                            f"轮廓系数 {_fmt(km_models[k]['silhouette'])}；各簇成员数 "
                            + "、".join(f"K{ci + 1}=n{int((labels == ci).sum())}" for ci in range(centers.shape[0])).replace("、", ", ") + "。",
                )
                fig, ax = plt.subplots(figsize=(max(5.4, min(10.0, 0.45 * n_dims + 2.6)), 4.2))
                x = np.arange(n_dims)
                palette = theme.categorical_palette()
                for ci in range(centers.shape[0]):
                    col = palette[ci % len(palette)]
                    members = [i for i, lab in enumerate(labels) if lab == ci]
                    for mi in members:
                        ax.plot(x, X_prof[mi], color=col, lw=0.45, alpha=0.16)
                    ax.plot(x, centers[ci], color=col, lw=2.0, marker="o", ms=4,
                            label=f"K{ci + 1} (n={len(members)})")
                ax.axhline(0, color=theme.color("grid"), lw=0.6)
                step = max(1, int(math.ceil(n_dims / 12)))
                ax.set_xticks(x[::step])
                ax.set_xticklabels(dim_labels[::step], rotation=(0 if n_dims <= 6 else 45),
                                   ha=("center" if n_dims <= 6 else "right"), fontsize=7)
                ax.set_ylabel("Feature z-score")
                ax.set_xlabel(f"Profile axis ({profile['mode']}: {profile['column'] or 'samples'})")
                ax.set_title(f"K-means trend centers (k={k}, silhouette={km_models[k]['silhouette']:.3f})")
                ax.legend(frameon=False, fontsize=7)
                b.save_figure(
                    fig, level, f"kmeans_centers_k{k}",
                    title=f"图：K-means 聚类中心趋势（k={k}）",
                    caption=f"k={k}（{profile['mode']}，{n_feat} 个代谢物 × {n_dims} 个轴，z-score）；"
                            f"粗线为各簇中心、细线为成员代谢物；轮廓系数 {_fmt(km_models[k]['silhouette'])}；"
                            f"最优 k={sel_k}。",
                    how_to="横轴为 profile 轴（时间/阶段、分组均值或样本），纵轴为代谢物 z-score；粗线展示簇中心趋势，细线为归入该簇的代谢物。",
                    method="sklearn KMeans（n_init=10, fixed seed）对特征 z-score profile 聚类；k 由轮廓系数选择并报告 BIC 代理",
                    params={"k": int(k), "mode": profile["mode"], "silhouette": km_models[k]["silhouette"],
                            "n_features": int(n_feat), "n_axes": int(n_dims)},
                )
            # members table
            members_rows = []
            for i, feat in enumerate(features):
                row = {"feature_id": str(feat)}
                for k in candidate_ks:
                    row[f"cluster_k{k}"] = f"K{int(km_models[k]['labels'][i]) + 1}"
                row["selected_k"] = int(sel_k)
                row["selected_cluster"] = f"K{int(km_sel['labels'][i]) + 1}"
                members_rows.append(row)
            members_df = pd.DataFrame(members_rows)
            b.write_table(
                members_df, level, "kmeans_members",
                title="K-means 聚类成员表",
                caption=f"{len(members_df)} 个代谢物在 k=2..4 下的簇归属与选定 k={sel_k} 的成员关系；"
                        + "、".join(f"K{ci + 1}=n{int((km_sel['labels'] == ci).sum())}" for ci in range(sel_k)).replace("、", ", ") + "。",
            )
            # silhouette per feature for selected k
            if 2 <= sel_k <= n_feat - 1:
                try:
                    sil_vals = silhouette_samples(X_prof, km_sel["labels"])
                except Exception:  # noqa: BLE001
                    sil_vals = np.full(n_feat, np.nan)
            else:
                sil_vals = np.full(n_feat, np.nan)
            sil_df = pd.DataFrame({
                "feature_id": features,
                "cluster": [f"K{int(c) + 1}" for c in km_sel["labels"]],
                **{f"cluster_k{k}": [f"K{int(c) + 1}" for c in km_models[k]["labels"]] for k in candidate_ks},
                "silhouette": sil_vals,
            })
            b.write_table(
                sil_df, level, "kmeans_silhouette",
                title="K-means 轮廓系数（选定 k）",
                caption=f"选定 k={sel_k} 时 {n_feat} 个代谢物的轮廓系数：均值 {_fmt(float(np.nanmean(sil_vals)))}，"
                        f"负值代谢物 {int((sil_vals < 0).sum())} 个。",
            )
            # selection figure
            fig, ax = plt.subplots(figsize=(5.6, 4.2))
            ks = [int(r["k"]) for r in selection_rows]
            sils = [float(r["silhouette"]) for r in selection_rows]
            bics = [float(r["bic_proxy"]) for r in selection_rows]
            ax.bar([k - 0.16 for k in ks], sils, width=0.30, color=theme.categorical(0), alpha=0.88, label="silhouette")
            ax.set_xlabel("Number of clusters k")
            ax.set_ylabel("Silhouette score")
            ax.set_xticks(ks)
            ax2 = ax.twinx()
            ax2.plot(ks, bics, color=theme.color("accent"), marker="o", lw=1.4, label="BIC proxy")
            ax2.set_ylabel("BIC proxy (lower better)")
            ax.set_title(f"K-means k selection (selected k={sel_k})")
            for k in ks:
                if k == sel_k:
                    ax.axvline(k, color=theme.color("accent"), lw=0.8, ls=":")
            h1, l1 = ax.get_legend_handles_labels()
            h2, l2 = ax2.get_legend_handles_labels()
            ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7.5, loc="best")
            b.save_figure(
                fig, level, "kmeans_selection",
                title="图：K-means k 选择（轮廓系数 + BIC 代理）",
                caption=f"k=2..4 的轮廓系数（柱）与 BIC 代理（折线）："
                        + "；".join(f"k={r['k']}: silhouette={_fmt(r['silhouette'])}, BIC_proxy={_fmt(r['bic_proxy'], 1)}"
                                    for r in selection_rows)
                        + f"；选定 k={sel_k}。",
                how_to="柱越高轮廓系数越好（簇内紧密、簇间分离）；折线为 K-means inertia 的 BIC 近似代理（越低越好），用于交叉参考。",
                method="KMeans 多 k 拟合；轮廓系数（Euclidean）与 inertia 的 BIC 代理",
                params={"candidate_k": candidate_ks, "selected_k": int(sel_k), "mode": profile["mode"]},
            )
            # silhouette plot
            fig, ax = plt.subplots(figsize=(5.8, 4.4))
            y_lower = 5
            palette = theme.categorical_palette()
            for ci in range(sel_k):
                cid = ci + 1
                vals = np.sort(sil_vals[km_sel["labels"] == ci])
                if len(vals) == 0:
                    continue
                y_upper = y_lower + len(vals)
                ax.fill_betweenx(np.arange(y_lower, y_upper), 0, vals,
                                 facecolor=palette[ci % len(palette)], alpha=0.55, edgecolor=palette[ci % len(palette)])
                ax.text(-0.05, y_lower + 0.5 * len(vals), f"K{cid}", fontsize=8, va="center", ha="right")
                y_lower = y_upper + 4
            avg_sil = float(np.nanmean(sil_vals))
            ax.axvline(avg_sil, color=theme.color("accent"), lw=1.0, ls="--", label=f"mean={avg_sil:.3f}")
            ax.set_xlabel("Silhouette coefficient")
            ax.set_ylabel("Metabolites (grouped by cluster)")
            ax.set_title(f"Silhouette plot (k={sel_k})")
            ax.legend(frameon=False, fontsize=8)
            b.save_figure(
                fig, level, "kmeans_silhouette_plot",
                title="图：K-means 轮廓系数图",
                caption=f"选定 k={sel_k} 时 {n_feat} 个代谢物的轮廓系数（按簇着色排序）；均值 {_fmt(avg_sil)}（虚线）；"
                        f"负值 {int((sil_vals < 0).sum())} 个。",
                how_to="每个横条为一个代谢物的轮廓系数；越接近 1 说明归簇越合理，负值提示可能分错簇；虚线为总体均值。",
                method="选定 k 的 silhouette_samples（Euclidean，profile 空间）",
                params={"k": int(sel_k), "mean_silhouette": avg_sil},
            )
            # profile scatter (first two axes)
            if n_dims >= 2:
                fig, ax = plt.subplots(figsize=(5.8, 4.8))
                palette = theme.categorical_palette()
                for ci in range(sel_k):
                    mask = km_sel["labels"] == ci
                    if not mask.any():
                        continue
                    ax.scatter(X_prof[mask, 0], X_prof[mask, 1], s=30,
                               color=palette[ci % len(palette)], alpha=0.85, linewidths=0,
                               label=f"K{ci + 1} (n={int(mask.sum())})")
                    for idx in np.where(mask)[0]:
                        ax.annotate(str(features[idx]), (X_prof[idx, 0], X_prof[idx, 1]), fontsize=5,
                                    color=theme.color("muted"))
                ax.set_xlabel(f"{dim_labels[0]} (z-score)")
                ax.set_ylabel(f"{dim_labels[1]} (z-score)")
                ax.set_title(f"K-means metabolite profile map (k={sel_k}, mode={profile['mode']})")
                ax.legend(frameon=False, fontsize=7.5)
                b.save_figure(
                    fig, level, "kmeans_profile_scatter",
                    title="图：代谢物 profile 聚类散点图",
                    caption=f"代谢物在 {profile['mode']} profile 前两个轴（{dim_labels[0]} vs {dim_labels[1]}）上的 z-score 散点，"
                            f"按 k={sel_k} 聚类着色；轮廓系数 {_fmt(km_models[sel_k]['silhouette'])}。",
                    how_to="每个点为一个代谢物，颜色为 K-means 簇；距离近的代谢物具有相似的 profile 轨迹。",
                    method="特征 z-score profile 前两轴；KMeans 簇标签着色",
                    params={"k": int(sel_k), "mode": profile["mode"]},
                )
            kmeans_info = {"profile": profile, "selection_df": selection_df, "selected_k": sel_k,
                           "labels": km_sel["labels"], "silhouette": km_sel["silhouette"],
                           "X_prof": X_prof, "sil_vals": sil_vals, "members_df": members_df}
            ctx["artifacts"]["kmeans"] = kmeans_info
            mark("kmeans", True)
    else:
        mark("kmeans", False, "代谢物数 <3 或 profile 维度不足，K-means 趋势分析 NOT_APPLICABLE")
        b.write_table(_status_table("NOT_APPLICABLE", "代谢物数 <3 或 profile 维度不足"),
                      level, "kmeans_selection", title="K-means k 选择", caption="特征/profile 不足，K-means NOT_APPLICABLE。")
        b.write_table(_status_table("NOT_APPLICABLE", "代谢物数 <3 或 profile 维度不足"),
                      level, "kmeans_members", title="K-means 成员表", caption="K-means NOT_APPLICABLE。")
        b.write_table(_status_table("NOT_APPLICABLE", "代谢物数 <3 或 profile 维度不足"),
                      level, "kmeans_silhouette", title="K-means 轮廓系数", caption="K-means NOT_APPLICABLE。")
        ctx["artifacts"]["kmeans"] = None

    # ------------------------------------------------ stage-specific metabolites
    stage_mode = profile["mode"] if profile is not None else "unavailable"
    stage_res: dict[str, Any] | None = None
    if profile is not None and profile["mode"] == "stage_metadata" and len(profile["labels"]) >= 2:
        stage_col = profile["column"]
        stages = profile["labels"]
        stage_samples = {st: [s for s in bio_samples if str(meta.at[s, stage_col]) == st] for st in stages}
        X_stage = profile["matrix"]  # features x stages raw means
        Xz = _zscore_rows(X_stage)
        rows = []
        for i, feat in enumerate(features):
            groups_vals = [processed.loc[feat, stage_samples[st]].to_numpy(dtype=float)
                           for st in stages if len(stage_samples[st]) > 0]
            groups_vals = [g for g in groups_vals if len(g) >= 1]
            try:
                if len(groups_vals) >= 2 and sum(len(g) for g in groups_vals) > len(groups_vals):
                    f_res = stats.f_oneway(*groups_vals)
                    anova_f, anova_p = float(f_res.statistic), float(f_res.pvalue)
                else:
                    anova_f, anova_p = float("nan"), float("nan")
            except Exception:  # noqa: BLE001
                anova_f, anova_p = float("nan"), float("nan")
            try:
                if len(groups_vals) >= 2:
                    k_res = stats.kruskal(*groups_vals)
                    kruskal_h, kruskal_p = float(k_res.statistic), float(k_res.pvalue)
                else:
                    kruskal_h, kruskal_p = float("nan"), float("nan")
            except Exception:  # noqa: BLE001
                kruskal_h, kruskal_p = float("nan"), float("nan")
            peak_idx = int(np.argmax(X_stage[i]))
            peak_stage = stages[peak_idx] if stages else ""
            rows.append({
                "feature_id": str(feat),
                "analysis_mode": "stage_metadata",
                "stage_column": str(stage_col),
                "stage_axis": ";".join(stages),
                "n_stages": int(len(stages)),
                "peak_stage": str(peak_stage),
                "peak_stage_mean_log2": float(X_stage[i, peak_idx]),
                "overall_mean_log2": float(np.mean(X_stage[i])),
                "specificity_z": float(Xz[i, peak_idx]),
                "anova_F": anova_f, "anova_p": anova_p,
                "kruskal_H": kruskal_h, "kruskal_p": kruskal_p,
            })
        stage_df = pd.DataFrame(rows)
        stage_df["anova_q"] = _bh(stage_df["anova_p"].to_numpy(dtype=float))
        stage_df["kruskal_q"] = _bh(stage_df["kruskal_p"].to_numpy(dtype=float))
        stage_df["significant"] = stage_df["anova_q"] < alpha
        stage_df["rank_by_anova_p"] = stage_df["anova_p"].rank(ascending=True, method="min").astype(int)
        stage_df = stage_df.sort_values(["anova_q", "anova_p", "feature_id"], ascending=[True, True, True], kind="mergesort").reset_index(drop=True)
        b.write_table(
            stage_df, level, "stage_specific_metabolites",
            title="阶段特异性代谢物（真实时间/阶段列）",
            caption=f"使用 metadata 列 {stage_col}（{len(stages)} 个阶段：{', '.join(stages)}；"
                    f"样本 {len(bio_samples)}，n={', '.join(f'{st}:n{len(stage_samples[st])}' for st in stages)}）："
                    f"单因素 ANOVA + Kruskal + BH q<{alpha:g} 显著 {int(stage_df['significant'].sum())} 个；"
                    f"peak stage 分布 {', '.join(f'{k}=n{v}' for k, v in stage_df['peak_stage'].value_counts().items())}。",
        )
        summary_rows = []
        for st in stages:
            sub = stage_df[stage_df["peak_stage"] == st]
            sig_sub = sub[sub["significant"]]
            summary_rows.append({
                "peak_stage": str(st), "n_samples": int(len(stage_samples[st])),
                "n_features": int(len(sub)), "n_significant": int(len(sig_sub)),
                "mean_specificity_z": float(sub["specificity_z"].mean()) if len(sub) else np.nan,
                "top_feature": str(sig_sub.iloc[0]["feature_id"]) if len(sig_sub) else (str(sub.iloc[0]["feature_id"]) if len(sub) else ""),
            })
        b.write_table(pd.DataFrame(summary_rows), level, "stage_specific_summary",
                      title="阶段特异性汇总",
                      caption=f"{len(stages)} 个阶段的峰值代谢物数量与显著数："
                              + "；".join(f"{r['peak_stage']} n={r['n_features']} (sig {r['n_significant']})" for r in summary_rows) + "。")
        stage_res = {"mode": "stage_metadata", "stage_column": stage_col, "stages": stages,
                     "df": stage_df, "summary": pd.DataFrame(summary_rows)}
        ctx["artifacts"]["stage"] = stage_res
        mark("stage_specific", True)
        # figures
        sig_feats = stage_df.loc[stage_df["significant"], "feature_id"].astype(str).tolist()
        show_feats = sig_feats if sig_feats else stage_df.head(min(15, len(stage_df)))["feature_id"].astype(str).tolist()
        show_feats = show_feats[:min(30, len(show_feats))]
        idx_map = {f: i for i, f in enumerate(features)}
        mat = Xz[[idx_map[f] for f in show_feats], :]
        fig, ax = plt.subplots(figsize=(max(4.6, 0.6 * len(stages) + 2.8), max(3.6, min(11.0, 0.22 * len(show_feats) + 1.8))))
        im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.2, vmax=2.2, interpolation="nearest")
        ax.set_xticks(range(len(stages)))
        ax.set_xticklabels(stages, fontsize=8)
        ax.set_yticks(range(len(show_feats)))
        ax.set_yticklabels(show_feats, fontsize=6.2)
        ax.set_title(f"Stage-specific metabolite profiles ({stage_col}; {'q<' + str(alpha) if sig_feats else 'top by q/p'})")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Stage z-score")
        b.save_figure(
            fig, level, "stage_specific_heatmap",
            title="图：阶段特异性代谢物热图",
            caption=f"阶段列 {stage_col}（{', '.join(stages)}）下"
                    + (f" q<{alpha:g} 显著的 {len(sig_feats)} 个代谢物" if sig_feats else f" 无 q<{alpha:g} 显著，展示 q 最小前 {len(show_feats)} 个")
                    + f"（展示 {len(show_feats)} 个）；颜色为代谢物跨阶段均值 z-score；ANOVA 显著 {int(stage_df['significant'].sum())} 个。",
            how_to="每行为一个代谢物、每列为一个时间/阶段；红色表示该阶段均值高于跨阶段均值，蓝色低于；阶段模式不同即为阶段特异候选。",
            method="按阶段求 processed log2 均值 → 行 z-score；特征选择为 ANOVA BH q 显著（否则按 q 最小）",
            params={"stage_column": str(stage_col), "stages": stages, "n_features": len(show_feats),
                    "n_significant": int(stage_df["significant"].sum())},
        )
        fig, ax = plt.subplots(figsize=(max(5.4, 0.55 * len(stages) + 2.8), 4.2))
        x = np.arange(len(stages))
        palette = theme.categorical_palette()
        profile_feats = show_feats[:min(15, len(show_feats))]
        for k_i, feat in enumerate(profile_feats):
            ax.plot(x, Xz[idx_map[feat]], color=palette[k_i % len(palette)], lw=1.0, alpha=0.75,
                    marker="o", ms=2.5, label=str(feat) if k_i < 8 else None)
        ax.axhline(0, color=theme.color("grid"), lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels(stages, fontsize=8)
        ax.set_ylabel("Stage z-score")
        ax.set_xlabel(str(stage_col))
        ax.set_title(f"Stage-specific metabolite trajectories ({stage_col}, top {len(profile_feats)})")
        if any(str(f) in sig_feats for f in profile_feats[:8]):
            ax.legend(frameon=False, fontsize=6, ncol=2)
        b.save_figure(
            fig, level, "stage_specific_profile",
            title="图：阶段特异性代谢物趋势曲线",
            caption=f"阶段列 {stage_col} 下前 {len(profile_feats)} 个阶段特异候选代谢物的跨阶段 z-score 轨迹；"
                    f"显著 {int(stage_df['significant'].sum())} 个；阶段 {', '.join(stages)}。",
            how_to="每条折线为一个代谢物在不同阶段的均值 z-score；在某一阶段出现明显峰/谷的折线即为阶段特异模式。",
            method="按阶段均值行 z-score 绘制折线；选择规则为 ANOVA q 显著优先",
            params={"stage_column": str(stage_col), "n_features": len(profile_feats), "stages": stages},
        )
        fig, ax = plt.subplots(figsize=(max(4.8, 0.8 * len(stages) + 2.4), 3.8))
        sumdf = stage_res["summary"]
        ax.bar(range(len(sumdf)), sumdf["n_features"], color=theme.categorical(0), alpha=0.75, label="all (peak stage)")
        ax.bar(range(len(sumdf)), sumdf["n_significant"], color=theme.color("accent"), alpha=0.9, label="significant (q<alpha)")
        for i, row in sumdf.iterrows():
            ax.text(i, float(row["n_features"]), f"{int(row['n_features'])}/{int(row['n_significant'])}",
                    ha="center", va="bottom", fontsize=8)
        ax.set_xticks(range(len(sumdf)))
        ax.set_xticklabels(sumdf["peak_stage"].astype(str), fontsize=8)
        ax.set_ylabel("Number of metabolites")
        ax.set_title(f"Peak-stage distribution (ANOVA q<{alpha:g})")
        ax.legend(frameon=False, fontsize=7.5)
        b.save_figure(
            fig, level, "stage_specific_bar",
            title="图：阶段特异性代谢物峰阶段分布",
            caption=f"按峰值阶段统计："
                    + "；".join(f"{r['peak_stage']} 全部 {int(r['n_features'])}/显著 {int(r['n_significant'])}" for r in summary_rows)
                    + f"；阶段列 {stage_col}，ANOVA BH q<{alpha:g}。",
            how_to="蓝柱为该阶段达到最大均值的代谢物总数，朱红柱为其中 ANOVA 显著的数量；数量越多的阶段具有更多阶段特异代谢物。",
            method="每代谢物按阶段均值最大值定义 peak_stage；ANOVA BH q 判定显著",
            params={"stage_column": str(stage_col), "alpha": alpha},
        )
    elif kmeans_info is not None:
        # exploratory: use selected KMeans clusters as pseudo-stages
        stage_res = _stage_exploratory(ctx, b, plt, kmeans_info)
        mark("stage_specific", True, "无时间/阶段列：使用 KMeans 簇作为探索性阶段样簇（EXPLORATORY_NO_STAGE_METADATA）",
             status="AVAILABLE_EXPLORATORY")
        ctx["artifacts"]["stage"] = stage_res
    else:
        mark("stage_specific", False, "无时间/阶段列且 KMeans 不可用；阶段特异性 NOT_APPLICABLE")
        for tname, ttitle in (("stage_specific_metabolites", "阶段特异性代谢物"),
                              ("stage_specific_summary", "阶段特异性汇总")):
            b.write_table(_status_table("NOT_APPLICABLE", "无时间/阶段列且聚类不可用"),
                          level, tname, title=ttitle, caption="无法进行阶段/簇特异分析，NOT_APPLICABLE。")
        ctx["artifacts"]["stage"] = None

    # ------------------------------------------------ correlation / network / metadata association
    corr_res = _correlation_block(ctx, b, plt, kmeans_info)
    # ------------------------------------------------ WGCNA-style co-expression modules
    module_res = _modules_block(ctx, b, plt)
    # ------------------------------------------------ ROC / evaluation
    roc_res = _roc_block(ctx, b, plt)
    # ------------------------------------------------ personalized summary
    _personalized_summary(ctx, b, plt, kmeans_info, stage_res, corr_res, module_res, roc_res)
    return {"figures": len(b.figures), "tables": len(b.tables)}


def _stage_exploratory(ctx: dict[str, Any], b: _Builder, plt: Any, km: dict[str, Any]) -> dict[str, Any]:
    level = LEVEL_ADV
    processed: pd.DataFrame = ctx["processed"]
    features = list(processed.index)
    profile = km["profile"]
    labels = km["labels"]
    sel_k = int(km["selected_k"])
    X_prof = km["X_prof"]
    sil_vals = km["sil_vals"]
    dims = [str(d) for d in profile["labels"]]
    centers = np.asarray([X_prof[labels == ci].mean(axis=0) for ci in range(sel_k)], dtype=float)
    rows = []
    for i, feat in enumerate(features):
        vec = X_prof[i]
        norms = np.linalg.norm(centers, axis=1)
        sims = np.where(norms > 1e-12, (centers @ vec) / np.maximum(norms * np.linalg.norm(vec), 1e-12), 0.0)
        own = int(labels[i])
        own_sim = float(sims[own])
        other_sims = [float(sims[j]) for j in range(sel_k) if j != own]
        margin = own_sim - (max(other_sims) if other_sims else 0.0)
        peak_idx = int(np.argmax(vec))
        rows.append({
            "feature_id": str(feat),
            "analysis_mode": "EXPLORATORY_NO_STAGE_METADATA",
            "profile_mode": profile["mode"],
            "cluster": f"K{own + 1}",
            "cluster_size": int((labels == own).sum()),
            "peak_axis": dims[peak_idx] if dims else "",
            "peak_axis_z": float(vec[peak_idx]) if len(dims) else np.nan,
            "specificity_score": margin,
            "cosine_to_cluster_center": own_sim,
            "silhouette": float(sil_vals[i]) if i < len(sil_vals) else np.nan,
            "exploratory_only": True,
        })
    stage_df = pd.DataFrame(rows).sort_values(
        ["cluster", "specificity_score", "feature_id"], ascending=[True, False, True], kind="mergesort"
    ).reset_index(drop=True)
    stage_df["rank_by_specificity"] = stage_df["specificity_score"].rank(ascending=False, method="min").astype(int)
    b.write_table(
        stage_df, level, "stage_specific_metabolites",
        title="簇特异性代谢物（探索性：无时间/阶段元数据）",
        caption=f"未检测到时间/阶段列；以 KMeans 选定 k={sel_k}（{profile['mode']} profile，轮廓系数 {_fmt(km['silhouette'])}）的簇作为"
                f"探索性阶段样簇，计算 {len(features)} 个代谢物与其所属簇中心的余弦相似度余量（specificity_score）。"
                "结果仅作探索性分层，不等同于真实时间阶段统计检验。",
    )
    summary_rows = []
    for ci in range(sel_k):
        sub = stage_df[stage_df["cluster"] == f"K{ci + 1}"]
        top = sub.sort_values(["specificity_score", "feature_id"], ascending=[False, True], kind="mergesort")
        summary_rows.append({
            "cluster": f"K{ci + 1}", "n_features": int(len(sub)),
            "mean_specificity": float(sub["specificity_score"].mean()) if len(sub) else np.nan,
            "mean_silhouette": float(sub["silhouette"].mean()) if len(sub) else np.nan,
            "top_feature": str(top.iloc[0]["feature_id"]) if len(top) else "",
            "top_specificity": float(top.iloc[0]["specificity_score"]) if len(top) else np.nan,
            "analysis_mode": "EXPLORATORY_NO_STAGE_METADATA",
        })
    summary_df = pd.DataFrame(summary_rows)
    b.write_table(
        summary_df, level, "stage_specific_summary",
        title="簇特异性汇总（探索性）",
        caption=f"无时间/阶段元数据；按 KMeans k={sel_k} 探索性簇汇总："
                + "；".join(f"{r['cluster']} n={r['n_features']} (top {r['top_feature']})" for r in summary_rows) + "。",
    )
    # figures
    order = np.array([features.index(f) for f in stage_df["feature_id"].astype(str).tolist()])
    mat = X_prof[order]
    fig, ax = plt.subplots(figsize=(max(4.6, 0.55 * len(dims) + 2.8), max(3.6, min(11.0, 0.22 * len(features) + 1.8))))
    im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.2, vmax=2.2, interpolation="nearest")
    ax.set_yticks(range(len(features)))
    ax.set_yticklabels(stage_df["feature_id"].astype(str).tolist(), fontsize=5.8)
    if len(dims) <= 12:
        ax.set_xticks(range(len(dims)))
        ax.set_xticklabels(dims, rotation=(0 if len(dims) <= 6 else 45), ha=("center" if len(dims) <= 6 else "right"), fontsize=7)
    else:
        ax.set_xticks(range(0, len(dims), max(1, len(dims) // 8)))
        ax.set_xticklabels(dims[::max(1, len(dims) // 8)], rotation=45, ha="right", fontsize=6)
    ax.set_title(f"Cluster-specific profiles (EXPLORATORY: no stage metadata; k={sel_k})")
    fig.colorbar(im, ax=ax, shrink=0.75, label="Feature z-score")
    b.save_figure(
        fig, level, "stage_specific_heatmap",
        title="图：簇特异性代谢物热图（探索性，无阶段元数据）",
        caption=f"未检测到时间/阶段列；使用 KMeans k={sel_k}（{profile['mode']}）的簇作为探索性阶段样簇，"
                f"按簇与 specificity 排序展示 {len(features)} 个代谢物的 z-score profile（{len(dims)} 轴）；"
                "EXPLORATORY_NO_STAGE_METADATA，不是真实时间检验。",
        how_to="每行为一个代谢物、每列为探索性 profile 轴；行按探索性簇分组排序，红/蓝表示相对均值的升降；仅作探索性分群展示。",
        method="KMeans 簇标签 + 代谢物 profile 行 z-score（探索性；无时间元数据时明确标注）",
        params={"k": int(sel_k), "mode": profile["mode"], "exploratory": True},
    )
    fig, ax = plt.subplots(figsize=(max(5.4, 0.55 * len(dims) + 2.8), 4.2))
    x = np.arange(len(dims))
    palette = theme.categorical_palette()
    for ci in range(sel_k):
        n_m = int((labels == ci).sum())
        ax.plot(x, centers[ci], color=palette[ci % len(palette)], lw=2.0, marker="o", ms=4,
                label=f"K{ci + 1} (n={n_m})")
    ax.axhline(0, color=theme.color("grid"), lw=0.6)
    step = max(1, int(math.ceil(len(dims) / 12)))
    ax.set_xticks(x[::step])
    ax.set_xticklabels(dims[::step], rotation=(0 if len(dims) <= 6 else 45),
                       ha=("center" if len(dims) <= 6 else "right"), fontsize=7)
    ax.set_ylabel("Cluster mean z-score")
    ax.set_xlabel(f"Profile axis ({profile['mode']})")
    ax.set_title(f"Exploratory cluster centers (k={sel_k}; no stage metadata)")
    ax.legend(frameon=False, fontsize=7.5)
    b.save_figure(
        fig, level, "stage_specific_profile",
        title="图：探索性簇中心 profile（无阶段元数据）",
        caption=f"以 KMeans k={sel_k} 簇中心作为探索性阶段样 profile；{profile['mode']} 轴 {len(dims)} 个；"
                f"轮廓系数 {_fmt(km['silhouette'])}；明确标注 EXPLORATORY（无真实时间/阶段列）。",
        how_to="每条折线为一个探索性簇在 profile 轴上的平均 z-score；用于探索代谢物的分组/趋势模式，而非时间显著性结论。",
        method="KMeans 聚类中心（特征 z-score profile）；无时间列时标注探索性",
        params={"k": int(sel_k), "mode": profile["mode"], "exploratory": True},
    )
    fig, ax = plt.subplots(figsize=(max(4.8, 0.8 * sel_k + 2.4), 3.8))
    ax.bar(range(len(summary_df)), summary_df["n_features"], color=theme.categorical(0), alpha=0.85)
    for i, row in summary_df.iterrows():
        ax.text(i, float(row["n_features"]), str(int(row["n_features"])), ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(summary_df)))
    ax.set_xticklabels(summary_df["cluster"].astype(str), fontsize=8)
    ax.set_ylabel("Number of metabolites")
    ax.set_title(f"Exploratory cluster sizes (k={sel_k}; no stage metadata)")
    b.save_figure(
        fig, level, "stage_specific_bar",
        title="图：探索性簇大小（无阶段元数据）",
        caption=f"未检测到时间/阶段列；KMeans k={sel_k} 探索性簇的代谢物成员数："
                + "；".join(f"{r['cluster']}=n{r['n_features']}" for r in summary_rows) + "。",
        how_to="柱高为归入各探索性簇的代谢物数量；用于了解探索性分群规模，不代表真实阶段显著富集。",
        method="KMeans k 簇成员计数（探索性）",
        params={"k": int(sel_k), "exploratory": True},
    )
    return {"mode": "exploratory_clusters", "df": stage_df, "summary": summary_df,
            "cluster_labels": labels, "profile": profile}


def _correlation_block(ctx: dict[str, Any], b: _Builder, plt: Any,
                       kmeans_info: dict[str, Any] | None) -> dict[str, Any] | None:
    level = LEVEL_ADV
    processed: pd.DataFrame = ctx["processed"]
    meta_bio: pd.DataFrame = ctx["meta_bio"]
    bio_samples: list[str] = ctx["bio_samples"]
    group_col: str = ctx["group_col"]
    alpha = float(ctx["alpha"])
    features = list(processed.index)
    mark = ctx["_mark"]
    bio_groups: pd.Series = ctx["bio_groups"]
    group_levels = ctx["group_levels"]
    bio_colors = _group_color_map(group_levels)
    if len(bio_samples) < 3 or len(features) < 2:
        reason = "生物学样本 <3 或特征 <2；相关分析 NOT_APPLICABLE"
        mark("correlation", False, reason)
        mark("metabolite_metadata_association", False, reason)
        for tname, ttitle in (("correlation_pearson", "Pearson 相关矩阵"), ("correlation_spearman", "Spearman 相关矩阵"),
                              ("correlation_pairs", "代谢物相关对"), ("correlation_significant_pairs", "显著相关对"),
                              ("chord_pairs", "弦图相关对"), ("network_edges", "相关网络边"),
                              ("network_nodes", "相关网络节点"), ("metabolite_metadata_association", "代谢物-表型关联"),
                              ("metadata_association_summary", "代谢物-表型关联汇总")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="相关分析 NOT_APPLICABLE：" + reason)
        return None
    M = processed[bio_samples].to_numpy(dtype=float)
    n_feat, n_samples = M.shape
    pear = np.eye(n_feat, dtype=float)
    pear_p = np.zeros((n_feat, n_feat), dtype=float)
    spear = np.eye(n_feat, dtype=float)
    spear_p = np.zeros((n_feat, n_feat), dtype=float)
    pair_rows = []
    for i in range(n_feat):
        xi = M[i]
        for j in range(i + 1, n_feat):
            xj = M[j]
            if np.std(xi) <= 1e-12 or np.std(xj) <= 1e-12:
                r_p, p_p, r_s, p_s = 0.0, 1.0, 0.0, 1.0
            else:
                try:
                    rp = stats.pearsonr(xi, xj)
                    r_p, p_p = float(rp.statistic), float(rp.pvalue)
                except Exception:  # noqa: BLE001
                    r_p, p_p = 0.0, 1.0
                try:
                    rs = stats.spearmanr(xi, xj)
                    r_s, p_s = float(rs.statistic), float(rs.pvalue)
                except Exception:  # noqa: BLE001
                    r_s, p_s = 0.0, 1.0
                if not np.isfinite(r_p):
                    r_p, p_p = 0.0, 1.0
                if not np.isfinite(r_s):
                    r_s, p_s = 0.0, 1.0
            pear[i, j] = pear[j, i] = r_p
            pear_p[i, j] = pear_p[j, i] = p_p
            spear[i, j] = spear[j, i] = r_s
            spear_p[i, j] = spear_p[j, i] = p_s
            pair_rows.append({"feature_a": features[i], "feature_b": features[j],
                              "pearson_r": r_p, "pearson_p": p_p,
                              "spearman_rho": r_s, "spearman_p": p_s, "n_samples": int(n_samples)})
    pear_df = pd.DataFrame(pear, index=features, columns=features)
    pear_df.insert(0, "feature_id", [str(f) for f in features])
    pear_df = pear_df.reset_index(drop=True)
    spear_df = pd.DataFrame(spear, index=features, columns=features)
    spear_df.insert(0, "feature_id", [str(f) for f in features])
    spear_df = spear_df.reset_index(drop=True)
    b.write_table(
        pear_df, level, "correlation_pearson",
        title="代谢物-代谢物 Pearson 相关矩阵",
        caption=f"{n_feat} 个代谢物在 {n_samples} 个生物学样本上的 Pearson 相关矩阵；"
                f"非对角 |r|>0.5 的对数 {int((np.abs(pear[np.triu_indices(n_feat, 1)]) > 0.5).sum())}。",
    )
    b.write_table(
        spear_df, level, "correlation_spearman",
        title="代谢物-代谢物 Spearman 相关矩阵",
        caption=f"{n_feat} 个代谢物在 {n_samples} 个生物学样本上的 Spearman 秩相关矩阵；"
                f"非对角 |rho|>0.5 的对数 {int((np.abs(spear[np.triu_indices(n_feat, 1)]) > 0.5).sum())}。",
    )
    pair_df = pd.DataFrame(pair_rows)
    if len(pair_df):
        pair_df["pearson_q"] = _bh(pair_df["pearson_p"].to_numpy(dtype=float))
        pair_df["spearman_q"] = _bh(pair_df["spearman_p"].to_numpy(dtype=float))
        pair_df["significant_pearson"] = pair_df["pearson_q"] < alpha
        pair_df["significant_spearman"] = pair_df["spearman_q"] < alpha
        pair_df["pair"] = pair_df["feature_a"].astype(str) + "|" + pair_df["feature_b"].astype(str)
        pair_df = pair_df.sort_values(["pearson_r", "feature_a", "feature_b"], key=lambda s: s.abs() if pd.api.types.is_numeric_dtype(s) else s,
                                      ascending=[False, True, True], kind="mergesort").reset_index(drop=True)
        b.write_table(
            pair_df, level, "correlation_pairs",
            title="代谢物两两相关对（Pearson/Spearman + BH q）",
            caption=f"{len(pair_df)} 对代谢物（{n_feat} 取 2，n={n_samples}）：Pearson q<{alpha:g} 显著 "
                    f"{int(pair_df['significant_pearson'].sum())} 对，Spearman q<{alpha:g} 显著 "
                    f"{int(pair_df['significant_spearman'].sum())} 对；最大 |r|={_fmt(pair_df['pearson_r'].abs().max())}。",
        )
        sig_pairs = pair_df[pair_df["significant_pearson"] | pair_df["significant_spearman"]].copy()
        if len(sig_pairs) == 0:
            sig_pairs_out = _status_table("NOT_APPLICABLE", f"没有代谢物对通过 BH q<{alpha:g}；见 correlation_pairs 全表",
                                          n_pairs_tested=int(len(pair_df)))
            b.write_table(sig_pairs_out, level, "correlation_significant_pairs",
                          title="显著相关代谢物对", caption=f"无代谢物对通过 BH q<{alpha:g} 阈值（未伪造显著对）。")
        else:
            b.write_table(
                sig_pairs, level, "correlation_significant_pairs",
                title="显著相关代谢物对",
                caption=f"{len(sig_pairs)} 对显著相关代谢物（Pearson 或 Spearman BH q<{alpha:g}）；"
                        f"其中正相关 {int((sig_pairs['pearson_r'] > 0).sum())} 对，负相关 {int((sig_pairs['pearson_r'] < 0).sum())} 对。",
            )
        # chord pairs: top |r| with nontrivial magnitude
        chord_cand = pair_df[pair_df["pearson_r"].abs() >= 0.05].copy()
        if len(chord_cand) == 0:
            chord_cand = pair_df.head(min(1, len(pair_df))).copy()
        chord_df = chord_cand.head(min(12, len(chord_cand))).copy()
        b.write_table(
            chord_df, level, "chord_pairs",
            title="弦图展示的 top 相关对",
            caption=f"弦图展示 |Pearson r| 最大的 {len(chord_df)} 对代谢物（n={n_samples}）；"
                    f"范围 |r|={_fmt(chord_df['pearson_r'].abs().min() if len(chord_df) else np.nan)}–"
                    f"{_fmt(chord_df['pearson_r'].abs().max() if len(chord_df) else np.nan)}。",
        )
    else:
        pair_df = _status_table("NOT_APPLICABLE", "特征数不足，无法计算相关对")
        chord_df = pair_df
        b.write_table(pair_df, level, "correlation_pairs", title="代谢物两两相关对",
                      caption="特征数不足，NOT_APPLICABLE。")
        b.write_table(pair_df, level, "correlation_significant_pairs", title="显著相关对",
                      caption="特征数不足，NOT_APPLICABLE。")
        b.write_table(pair_df, level, "chord_pairs", title="弦图相关对", caption="NOT_APPLICABLE。")
    # network edges
    edge_rows = []
    threshold_rule = f"|r|>={NETWORK_RHO_THRESHOLD} & pearson_q<{NETWORK_Q_THRESHOLD}"
    if len(pair_df) and "pearson_r" in pair_df.columns:
        edges = pair_df[(pair_df["pearson_r"].abs() >= NETWORK_RHO_THRESHOLD) &
                        (pair_df["pearson_q"] < NETWORK_Q_THRESHOLD)].copy()
        if len(edges) == 0:
            edges = pair_df.assign(abs_r=lambda d: d["pearson_r"].abs()).sort_values(
                ["abs_r", "feature_a", "feature_b"], ascending=[False, True, True], kind="mergesort").head(min(15, len(pair_df))).copy()
            threshold_rule = "fallback_top15_abs_pearson_r"
        edges = edges.assign(abs_r=lambda d: d["pearson_r"].abs()).sort_values(
            ["abs_r", "feature_a", "feature_b"], ascending=[False, True, True], kind="mergesort")
        for _, r in edges.iterrows():
            edge_rows.append({
                "source": str(r["feature_a"]), "target": str(r["feature_b"]),
                "weight": float(r["pearson_r"]), "abs_weight": float(abs(float(r["pearson_r"]))),
                "pvalue": float(r["pearson_p"]), "qvalue": float(r["pearson_q"]),
                "sign": "positive" if float(r["pearson_r"]) >= 0 else "negative",
                "threshold_rule": threshold_rule,
            })
    edges_df = pd.DataFrame(edge_rows)
    if len(edges_df):
        b.write_table(
            edges_df, level, "network_edges",
            title="代谢物相关网络边表",
            caption=f"阈值规则 {threshold_rule}；共 {len(edges_df)} 条边（正相关 "
                    f"{int((edges_df['sign'] == 'positive').sum())}，负相关 {int((edges_df['sign'] == 'negative').sum())}）；"
                    f"|r| 范围 {_fmt(edges_df['abs_weight'].min())}–{_fmt(edges_df['abs_weight'].max())}。",
        )
    else:
        edges_df = _status_table("NOT_APPLICABLE", "无法构建相关网络边（相关对不足）")
        b.write_table(edges_df, level, "network_edges", title="代谢物相关网络边表",
                      caption="相关对不足，网络边 NOT_APPLICABLE。")
    # network nodes: degree etc, color cluster from kmeans
    deg = {f: 0 for f in features}
    pos_deg = {f: 0 for f in features}
    neg_deg = {f: 0 for f in features}
    strength = {f: 0.0 for f in features}
    if len(edge_rows):
        for e in edge_rows:
            for node in (e["source"], e["target"]):
                if node in deg:
                    deg[node] += 1
                    strength[node] += e["abs_weight"]
                    if e["sign"] == "positive":
                        pos_deg[node] += 1
                    else:
                        neg_deg[node] += 1
    km_cluster_map: dict[str, str] = {}
    if kmeans_info is not None:
        km_labels = kmeans_info["labels"]
        for i, f in enumerate(features):
            if i < len(km_labels):
                km_cluster_map[f] = f"K{int(km_labels[i]) + 1}"
    node_rows = []
    for f in features:
        node_rows.append({
            "feature_id": str(f), "degree": int(deg.get(f, 0)),
            "positive_degree": int(pos_deg.get(f, 0)), "negative_degree": int(neg_deg.get(f, 0)),
            "strength": float(strength.get(f, 0.0)),
            "coexpression_cluster": km_cluster_map.get(str(f), ""),
        })
    nodes_df = pd.DataFrame(node_rows).sort_values(["degree", "strength", "feature_id"], ascending=[False, False, True], kind="mergesort").reset_index(drop=True)
    b.write_table(
        nodes_df, level, "network_nodes",
        title="代谢物相关网络节点表",
        caption=f"{len(nodes_df)} 个网络节点；有边节点 {int((nodes_df['degree'] > 0).sum())} 个，"
                f"最大 degree={int(nodes_df['degree'].max())}（{nodes_df['feature_id'].iloc[0]}）；"
                f"阈值规则 {threshold_rule}。",
    )
    # metadata association
    assoc_rows = []
    skipped_cols = []
    metadata_cols = []
    for col in meta_bio.columns:
        if col not in meta_bio.columns:
            continue
        vals = meta_bio[col].astype(str)
        if vals.nunique(dropna=True) < 2:
            skipped_cols.append(f"{col}:constant")
            continue
        metadata_cols.append(col)
    group_pair_info = (ctx.get("reference"), ctx.get("target"))
    for col in metadata_cols:
        vals_str = meta_bio[col].astype(str).reindex(bio_samples)
        is_group = (col == group_col)
        numeric_vals = None
        if not is_group:
            try:
                cand = pd.to_numeric(vals_str, errors="coerce")
                if cand.notna().all() and cand.nunique() >= 2:
                    numeric_vals = cand.astype(float)
            except Exception:  # noqa: BLE001
                numeric_vals = None
        if numeric_vals is not None:
            for feat in features:
                x = processed.loc[feat, bio_samples].to_numpy(dtype=float)
                y = numeric_vals.reindex(bio_samples).to_numpy(dtype=float)
                if np.std(x) <= 1e-12 or np.std(y) <= 1e-12:
                    rp, pp, rs, ps = 0.0, 1.0, 0.0, 1.0
                else:
                    try:
                        rp = float(stats.pearsonr(x, y).statistic)
                        pp = float(stats.pearsonr(x, y).pvalue)
                    except Exception:  # noqa: BLE001
                        rp, pp = 0.0, 1.0
                    try:
                        rs_r = stats.spearmanr(x, y)
                        rs, ps = float(rs_r.statistic), float(rs_r.pvalue)
                    except Exception:  # noqa: BLE001
                        rs, ps = 0.0, 1.0
                assoc_rows.append({
                    "feature_id": str(feat), "metadata_column": str(col), "metadata_type": "numeric",
                    "n": int(len(bio_samples)), "test": "pearson",
                    "statistic": rp, "pvalue": pp, "effect_size": rp, "effect_metric": "pearson_r",
                    "secondary_test": "spearman", "secondary_statistic": rs, "secondary_pvalue": ps,
                    "direction": "positive" if rp >= 0 else "negative",
                    "direction_sign": 1.0 if rp >= 0 else -1.0,
                    "group_order": "", "note": "numeric metadata column",
                })
        else:
            levels_col = _ordered_levels(vals_str)
            for feat in features:
                x = processed.loc[feat, bio_samples].to_numpy(dtype=float)
                groups_vals = []
                for lvl in levels_col:
                    ss = [s for s in bio_samples if vals_str.get(s, "") == lvl]
                    if ss:
                        groups_vals.append((lvl, processed.loc[feat, ss].to_numpy(dtype=float)))
                arrays = [g[1] for g in groups_vals]
                try:
                    if len(arrays) >= 2 and sum(len(a) for a in arrays) > len(arrays):
                        f_res = stats.f_oneway(*arrays)
                        stat, pval = float(f_res.statistic), float(f_res.pvalue)
                    else:
                        stat, pval = float("nan"), float("nan")
                except Exception:  # noqa: BLE001
                    stat, pval = float("nan"), float("nan")
                try:
                    if len(arrays) >= 2:
                        k_res = stats.kruskal(*arrays)
                        kstat, kp = float(k_res.statistic), float(k_res.pvalue)
                    else:
                        kstat, kp = float("nan"), float("nan")
                except Exception:  # noqa: BLE001
                    kstat, kp = float("nan"), float("nan")
                all_vals = np.concatenate(arrays) if arrays else np.array([])
                ss_tot = float(np.sum((all_vals - np.mean(all_vals)) ** 2)) if len(all_vals) else 0.0
                ss_between = sum(len(a) * (float(np.mean(a)) - float(np.mean(all_vals))) ** 2 for _, a in groups_vals) if len(all_vals) else 0.0
                eta = ss_between / ss_tot if ss_tot > 1e-12 else 0.0
                means = [(lvl, float(np.mean(a))) for lvl, a in groups_vals if len(a)]
                if means:
                    max_lvl = max(means, key=lambda t: (t[1], str(t[0])))[0]
                    min_lvl = min(means, key=lambda t: (t[1], str(t[0])))[0]
                    direction = f"higher_in:{max_lvl};lower_in:{min_lvl}"
                else:
                    max_lvl, min_lvl = "", ""
                    direction = ""
                sign = 1.0
                if len(means) == 2:
                    sign = 1.0 if means[1][1] >= means[0][1] else -1.0
                if is_group and ctx["pair_ready"]:
                    rr, tt = group_pair_info
                    r_mean = float(np.nanmean(processed.loc[feat, [s for s in bio_samples if str(meta_bio.at[s, col]) == str(rr)]])) if any(str(meta_bio.at[s, col]) == str(rr) for s in bio_samples) else np.nan
                    t_mean = float(np.nanmean(processed.loc[feat, [s for s in bio_samples if str(meta_bio.at[s, col]) == str(tt)]])) if any(str(meta_bio.at[s, col]) == str(tt) for s in bio_samples) else np.nan
                    if np.isfinite(r_mean) and np.isfinite(t_mean):
                        sign = 1.0 if t_mean >= r_mean else -1.0
                assoc_rows.append({
                    "feature_id": str(feat), "metadata_column": str(col), "metadata_type": "categorical",
                    "n": int(len(bio_samples)), "test": "anova_f",
                    "statistic": stat, "pvalue": pval, "effect_size": eta, "effect_metric": "eta_squared",
                    "secondary_test": "kruskal", "secondary_statistic": kstat, "secondary_pvalue": kp,
                    "direction": direction, "direction_sign": sign,
                    "group_order": ";".join(levels_col), "note": f"levels={len(levels_col)}",
                })
    if assoc_rows:
        assoc_df = pd.DataFrame(assoc_rows)
        assoc_df["pvalue"] = pd.to_numeric(assoc_df["pvalue"], errors="coerce").fillna(1.0)
        assoc_df["qvalue"] = _bh(assoc_df["pvalue"].to_numpy(dtype=float))
        assoc_df["significant"] = assoc_df["qvalue"] < alpha
        assoc_df["signed_score"] = assoc_df["direction_sign"] * (-np.log10(np.clip(assoc_df["qvalue"].to_numpy(dtype=float), 1e-300, 1.0)))
        assoc_df = assoc_df.sort_values(["qvalue", "pvalue", "metadata_column", "feature_id"],
                                        ascending=[True, True, True, True], kind="mergesort").reset_index(drop=True)
        b.write_table(
            assoc_df, level, "metabolite_metadata_association",
            title="代谢物-表型/元数据关联表",
            caption=f"{len(features)} 个代谢物 × {len(metadata_cols)} 个可变异 metadata 列（{', '.join(metadata_cols)}）"
                    f"共 {len(assoc_df)} 个检验；数值列 Pearson/Spearman、分类列 ANOVA/Kruskal；"
                    f"BH q<{alpha:g} 显著 {int(assoc_df['significant'].sum())} 个；跳过常数列 {', '.join(skipped_cols) or '无'}。",
        )
        # summary per metadata column
        summary_rows = []
        for col in metadata_cols:
            sub = assoc_df[assoc_df["metadata_column"] == col]
            if not len(sub):
                continue
            strongest = sub.iloc[sub["effect_size"].abs().argmax()]
            summary_rows.append({
                "metadata_column": str(col),
                "metadata_type": str(sub["metadata_type"].iloc[0]),
                "n_unique": int(meta_bio[col].astype(str).nunique(dropna=True)),
                "n_features_tested": int(len(sub)),
                "n_significant": int(sub["significant"].sum()),
                "min_qvalue": float(sub["qvalue"].min()),
                "strongest_feature": str(strongest["feature_id"]),
                "strongest_abs_effect": float(abs(float(strongest["effect_size"]))),
                "test_used": "pearson/spearman" if sub["metadata_type"].iloc[0] == "numeric" else "anova_f/kruskal",
                "note": "numeric metadata" if sub["metadata_type"].iloc[0] == "numeric" else "categorical metadata",
            })
        summary_df = pd.DataFrame(summary_rows)
        b.write_table(
            summary_df, level, "metadata_association_summary",
            title="代谢物-表型关联汇总",
            caption=f"{len(summary_df)} 个 metadata 列关联汇总："
                    + "；".join(f"{r['metadata_column']} 显著 {int(r['n_significant'])}/{int(r['n_features_tested'])}"
                                f"（最强 {r['strongest_feature']}）" for r in summary_rows) + "。",
        )
        ctx["artifacts"]["metadata_association"] = assoc_df
    else:
        assoc_df = _status_table("NOT_APPLICABLE", f"无变异 metadata 列（仅存在常数列：{', '.join(skipped_cols) or '无'}）",
                                 metadata_columns=";".join(metadata_cols))
        b.write_table(assoc_df, level, "metabolite_metadata_association",
                      title="代谢物-表型/元数据关联表", caption="无变异 metadata 列，关联分析 NOT_APPLICABLE。")
        b.write_table(_status_table("NOT_APPLICABLE", "无变异 metadata 列"), level, "metadata_association_summary",
                      title="代谢物-表型关联汇总", caption="无变异 metadata 列，NOT_APPLICABLE。")
        ctx["artifacts"]["metadata_association"] = None
    # figures
    def _clustered_matrix_fig(mat: np.ndarray, labels: list[str], title: str, cbar: str):
        order = np.arange(len(labels))
        if len(labels) > 1:
            try:
                cond = squareform(np.clip(1.0 - mat, 0.0, 2.0), checks=False)
                order = leaves_list(linkage(cond, method="average"))
            except Exception:  # noqa: BLE001
                order = np.arange(len(labels))
        ordered = mat[order][:, order]
        fig, ax = plt.subplots(figsize=(max(5.2, min(10.0, 0.22 * len(labels) + 2.4)),
                                          max(4.4, min(10.0, 0.19 * len(labels) + 2.2))))
        im = ax.imshow(ordered, cmap=theme.diverging_cmap(), vmin=-1, vmax=1, interpolation="nearest")
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels([labels[i] for i in order], rotation=90, fontsize=5.8)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels([labels[i] for i in order], fontsize=5.8)
        ax.set_title(title)
        fig.colorbar(im, ax=ax, shrink=0.75, label=cbar)
        return fig, order

    fig, _ = _clustered_matrix_fig(pear, features, f"Metabolite-metabolite Pearson correlation (n={n_samples})", "Pearson r")
    b.save_figure(
        fig, level, "correlation_pearson_heatmap",
        title="图：代谢物 Pearson 相关热图",
        caption=f"{n_feat} 个代谢物在 {n_samples} 个生物学样本上的 Pearson 相关矩阵（按 1-r 平均连接聚类排序）；"
                f"非对角 |r|>0.5 的对数 {int((np.abs(pear[np.triu_indices(n_feat, 1)]) > 0.5).sum())}，"
                f"范围为 {_fmt(float(np.min(pear)), 2)}–{_fmt(float(np.max(pear)), 2)}。",
        how_to="红/蓝色代表正/负相关，颜色深浅代表相关强弱；行/列按相关距离聚类排序，相近的代谢物聚集在一起形成共表达模块。",
        method="processed log2 矩阵逐对 Pearson 相关；平均连接层次聚类重排",
        params={"n_features": n_feat, "n_samples": n_samples},
    )
    fig, _ = _clustered_matrix_fig(spear, features, f"Metabolite-metabolite Spearman correlation (n={n_samples})", "Spearman rho")
    b.save_figure(
        fig, level, "correlation_spearman_heatmap",
        title="图：代谢物 Spearman 相关热图",
        caption=f"{n_feat} 个代谢物在 {n_samples} 个生物学样本上的 Spearman 秩相关矩阵（按 1-rho 聚类排序）；"
                f"非对角 |rho|>0.5 的对数 {int((np.abs(spear[np.triu_indices(n_feat, 1)]) > 0.5).sum())}，"
                f"范围为 {_fmt(float(np.min(spear)), 2)}–{_fmt(float(np.max(spear)), 2)}。",
        how_to="基于秩次的单调相关，对极端值更稳健；红/蓝分别表示正/负相关，结构与 Pearson 热图可互相印证。",
        method="processed log2 矩阵逐对 Spearman 秩相关；平均连接层次聚类重排",
        params={"n_features": n_feat, "n_samples": n_samples},
    )
    # top pairs scatter
    if len(pair_df) and "feature_a" in pair_df.columns:
        top_pairs = pair_df.head(min(6, len(pair_df)))
        ncol = min(3, len(top_pairs))
        nrow = int(math.ceil(len(top_pairs) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(2.7 * ncol + 0.8, 2.8 * nrow + 0.8), squeeze=False)
        for idx, (_, row) in enumerate(top_pairs.iterrows()):
            ax = axes[idx // ncol, idx % ncol]
            fa, fb = str(row["feature_a"]), str(row["feature_b"])
            xa = processed.loc[fa, bio_samples].to_numpy(dtype=float)
            xb = processed.loc[fb, bio_samples].to_numpy(dtype=float)
            for g in group_levels:
                mask = bio_groups.reindex(bio_samples).astype(str).to_numpy() == g
                if mask.any():
                    ax.scatter(xa[mask], xb[mask], s=15, color=bio_colors.get(str(g), theme.categorical(0)),
                               alpha=0.8, linewidths=0, label=str(g) if idx == 0 else None)
            if np.std(xa) > 0 and np.std(xb) > 0:
                coef = np.polyfit(xa, xb, 1)
                xx = np.linspace(float(xa.min()), float(xa.max()), 20)
                ax.plot(xx, coef[0] * xx + coef[1], color=theme.color("ink"), lw=0.9, ls="--")
            ax.set_xlabel(fa, fontsize=7)
            ax.set_ylabel(fb, fontsize=7)
            ax.set_title(f"r={_fmt(row['pearson_r'], 3)}, q={_fmt(row['pearson_q'], 3)}", fontsize=7.5)
            ax.tick_params(labelsize=6)
        for idx in range(len(top_pairs), nrow * ncol):
            axes[idx // ncol, idx % ncol].axis("off")
        if idx == 0:
            pass
        handles, labels_leg = axes[0, 0].get_legend_handles_labels()
        if handles:
            fig.legend(handles, labels_leg, loc="upper right", frameon=False, fontsize=7)
        fig.suptitle(f"Top {len(top_pairs)} correlated metabolite pairs (n={n_samples})", fontsize=10)
        b.save_figure(
            fig, level, "correlation_top_pairs_scatter",
            title="图：top 相关代谢物对散点图",
            caption=f"按 |Pearson r| 排序前 {len(top_pairs)} 对代谢物的样本散点（n={n_samples}，按分组着色）；"
                    f"子图标注 Pearson r 与 BH q；最高 |r|={_fmt(float(top_pairs['pearson_r'].abs().max()))}。",
            how_to="每个子图为一对代谢物：横纵轴为两代谢物 processed log2 值，点颜色为分组；虚线为线性拟合，点沿同一方向分布表示强正/负相关。",
            method="processed log2 矩阵；Pearson 相关与线性拟合；分组着色",
            params={"n_pairs": int(len(top_pairs)), "n_samples": n_samples},
        )
    # chord diagram
    if len(chord_df) and "feature_a" in chord_df.columns:
        chord_pairs = []
        node_weight: dict[str, float] = {}
        for _, row in chord_df.iterrows():
            fa, fb = str(row["feature_a"]), str(row["feature_b"])
            r = float(row["pearson_r"])
            chord_pairs.append((fa, fb, r, float(row["pearson_q"])))
            node_weight[fa] = node_weight.get(fa, 0.0) + abs(r)
            node_weight[fb] = node_weight.get(fb, 0.0) + abs(r)
        nodes = sorted(node_weight.keys(), key=lambda f: (-node_weight[f], f))
        n_nodes = len(nodes)
        pos_map = {}
        for i, node in enumerate(nodes):
            theta = math.pi / 2 - 2.0 * math.pi * i / max(n_nodes, 1)
            pos_map[node] = (math.cos(theta), math.sin(theta), theta)
        fig, ax = plt.subplots(figsize=(6.2, 6.2))
        from matplotlib.path import Path as MplPath
        from matplotlib.patches import PathPatch, Circle
        for fa, fb, r, qv in chord_pairs:
            x1, y1, _t1 = pos_map[fa]
            x2, y2, _t2 = pos_map[fb]
            ctrl = (0.12 * (x1 + x2), 0.12 * (y1 + y2))
            verts = [(x1, y1), ctrl, (x2, y2)]
            codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
            col = theme.color("up") if r >= 0 else theme.color("down")
            path = MplPath(verts, codes)
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=col, lw=0.6 + 3.2 * abs(r), alpha=0.55, zorder=1))
        for node in nodes:
            xx, yy, theta = pos_map[node]
            ax.add_patch(Circle((xx, yy), 0.035, facecolor=theme.color("accent"), edgecolor="white", lw=0.5, zorder=3))
            lx, ly = 1.12 * xx, 1.12 * yy
            ha = "left" if xx >= 0 else "right"
            ax.text(lx, ly, node, fontsize=7, ha=ha, va="center", rotation=(math.degrees(theta) if abs(xx) > 0.3 else 0), color=theme.color("ink"))
        ax.set_xlim(-1.45, 1.45)
        ax.set_ylim(-1.45, 1.45)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"Correlation chord diagram (top {len(chord_pairs)} |r| pairs, n={n_samples}; red=+, blue=-)")
        b.save_figure(
            fig, level, "correlation_chord",
            title="图：代谢物相关弦图（top 对）",
            caption=f"展示 |Pearson r| 最大的 {len(chord_pairs)} 对代谢物（{n_nodes} 个节点，n={n_samples}）；"
                    f"线宽∝|r|，橙红=正相关、蓝=负相关；"
                    f"最大 |r|={_fmt(max(abs(cp[2]) for cp in chord_pairs))}，"
                    f"最小 q={_fmt(min(cp[3] for cp in chord_pairs), 3)}。",
            how_to="圆周上的点代表代谢物，内部连线代表一对相关关系：线越粗相关越强，颜色表示正负相关；用于概览最强的共变化关系。",
            method="matplotlib 扇形/贝塞尔弦图；选取 |Pearson r| 最大 top 12 对（见 chord_pairs.tsv）",
            params={"n_pairs": len(chord_pairs), "n_nodes": n_nodes, "n_samples": n_samples},
        )
    # network figure
    active_nodes = [f for f in features if deg.get(str(f), 0) > 0]
    if active_nodes:
        if km_cluster_map:
            cluster_order = sorted(set(km_cluster_map.values()), key=_natural_key)
            active_nodes = sorted(active_nodes, key=lambda f: (cluster_order.index(km_cluster_map.get(f, "")) if km_cluster_map.get(f, "") in cluster_order else 99, -deg.get(f, 0), f))
        else:
            active_nodes = sorted(active_nodes, key=lambda f: (-deg.get(f, 0), f))
        pos = {}
        for i, node in enumerate(active_nodes):
            theta = math.pi / 2 - 2.0 * math.pi * i / max(len(active_nodes), 1)
            pos[str(node)] = (math.cos(theta), math.sin(theta))
        fig, ax = plt.subplots(figsize=(6.4, 6.4))
        if len(edge_rows):
            for e in edge_rows:
                s, tt = str(e["source"]), str(e["target"])
                if s in pos and tt in pos:
                    col = theme.color("up") if e["sign"] == "positive" else theme.color("down")
                    ax.plot([pos[s][0], pos[tt][0]], [pos[s][1], pos[tt][1]], color=col,
                            lw=0.5 + 2.8 * float(e["abs_weight"]), alpha=0.45, zorder=1)
        palette = theme.categorical_palette()
        cluster_list = sorted(set(km_cluster_map.values()), key=_natural_key) if km_cluster_map else []
        for node in active_nodes:
            xx, yy = pos[str(node)]
            cl = km_cluster_map.get(str(node), "")
            col = palette[cluster_list.index(cl) % len(palette)] if cl in cluster_list else theme.color("accent")
            ax.scatter([xx], [yy], s=36 + 12 * int(deg.get(str(node), 0)), color=col,
                       edgecolors="white", linewidths=0.6, zorder=3)
            ha = "left" if xx >= 0 else "right"
            ax.text(1.06 * xx, 1.06 * yy, str(node), fontsize=6.5, ha=ha, va="center")
        ax.set_xlim(-1.35, 1.35)
        ax.set_ylim(-1.35, 1.35)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"Metabolite correlation network ({len(active_nodes)} nodes, {len(edge_rows)} edges; {threshold_rule})")
        b.save_figure(
            fig, level, "correlation_network",
            title="图：代谢物相关网络图",
            caption=f"{len(active_nodes)} 个有边节点、{len(edge_rows)} 条边（规则 {threshold_rule}）；"
                    f"边宽∝|Pearson r|，橙红=正相关、蓝=负相关；节点大小∝degree，颜色为 K-means 共表达簇（若可用）；"
                    f"最大 degree={int(max(deg.values())) if deg else 0}。",
            how_to="每个节点为一个代谢物，连线表示强相关（阈值见标题/表）；节点越大约连接越多，连在一起的模块提示共同调控。",
            method="圆形布局（按簇/度数确定性排序）；边来自 network_edges.tsv；节点来自 network_nodes.tsv",
            params={"n_nodes": len(active_nodes), "n_edges": len(edge_rows), "threshold_rule": threshold_rule},
        )
    # metadata association dotplot
    if assoc_rows and len(assoc_df):
        piv_q = {}
        cols_present = sorted(assoc_df["metadata_column"].astype(str).unique(), key=_natural_key)
        feature_scores = {}
        for _, row in assoc_df.iterrows():
            f = str(row["feature_id"])
            score = abs(float(row["signed_score"]))
            feature_scores[f] = max(feature_scores.get(f, 0.0), score)
        top_feats = sorted(feature_scores.keys(), key=lambda f: (-feature_scores[f], f))[:min(25, len(feature_scores))]
        fig, ax = plt.subplots(figsize=(max(4.6, 1.0 * len(cols_present) + 2.6), max(4.2, 0.25 * len(top_feats) + 1.6)))
        scores_for_color = assoc_df["signed_score"].to_numpy(dtype=float)
        vmax = max(float(np.nanmax(np.abs(scores_for_color))) if len(scores_for_color) else 1.0, 1.0)
        from matplotlib.colors import Normalize
        norm = Normalize(vmin=-vmax, vmax=vmax)
        cmap = plt.get_cmap(theme.diverging_cmap())
        max_q_mag = max(float(assoc_df["signed_score"].abs().max()), 1e-9)
        for yi, feat in enumerate(top_feats):
            for xi, col in enumerate(cols_present):
                sub = assoc_df[(assoc_df["feature_id"].astype(str) == feat) & (assoc_df["metadata_column"].astype(str) == col)]
                if not len(sub):
                    continue
                row = sub.iloc[0]
                mag = abs(float(row["signed_score"]))
                ax.scatter([xi], [len(top_feats) - 1 - yi], s=22 + 95 * (mag / max_q_mag),
                           color=cmap(norm(float(row["signed_score"]))), edgecolors=theme.color("spine"),
                           linewidths=0.4, alpha=0.9)
        ax.set_xticks(range(len(cols_present)))
        ax.set_xticklabels(cols_present, rotation=25, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(top_feats)))
        ax.set_yticklabels(top_feats[::-1], fontsize=6.2)
        ax.set_xlabel("Metadata variable")
        ax.set_ylabel("Metabolite")
        ax.set_title(f"Metabolite-metadata associations (signed -log10 q; n={len(bio_samples)})")
        ax.grid(color=theme.color("grid"), lw=0.4, alpha=0.5)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        fig.colorbar(sm, ax=ax, shrink=0.75, label="signed -log10(q) (sign = direction)")
        b.save_figure(
            fig, level, "metadata_association_dotplot",
            title="图：代谢物-表型/元数据关联点图",
            caption=f"前 {len(top_feats)} 个关联最强代谢物 × {len(cols_present)} 个 metadata 列（{', '.join(cols_present)}）；"
                    f"点大小∝|signed -log10 q|，颜色为符号化显著性（数值列符号=Pearson 方向，分类列按目标/组方向）；"
                    f"共 {len(assoc_df)} 个检验，BH q<{alpha:g} 显著 {int(assoc_df['significant'].sum())} 个。",
            how_to="行是代谢物、列是表型/元数据；点越大、颜色越深表示关联越显著，颜色方向表示正/负关联；常数列已在分析中跳过。",
            method="数值 metadata：Pearson/Spearman；分类 metadata：ANOVA F/Kruskal；BH q；signed score 见 metabolite_metadata_association.tsv",
            params={"n_features_shown": len(top_feats), "metadata_columns": cols_present, "n_samples": len(bio_samples)},
        )
    mark("correlation", True)
    mark("metabolite_metadata_association", True)
    if skipped_cols:
        ctx["notes_metadata_skipped"] = skipped_cols
    return {"pair_df": pair_df, "edges_df": edges_df if len(edge_rows) else pd.DataFrame(),
            "nodes_df": nodes_df, "assoc_df": assoc_df if assoc_rows else None}


def _modules_block(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any] | None:
    level = LEVEL_ADV
    processed: pd.DataFrame = ctx["processed"]
    meta_bio: pd.DataFrame = ctx["meta_bio"]
    bio_samples: list[str] = ctx["bio_samples"]
    group_col: str = ctx["group_col"]
    alpha = float(ctx["alpha"])
    seed = int(ctx["seed"])
    features = list(processed.index)
    mark = ctx["_mark"]
    bio_groups: pd.Series = ctx["bio_groups"]
    group_levels = ctx["group_levels"]
    bio_colors = _group_color_map(group_levels)
    if len(features) < 3 or len(bio_samples) < 3:
        reason = "代谢物 <3 或生物学样本 <3；共表达模块 NOT_APPLICABLE"
        mark("coexpression_modules", False, reason)
        for tname, ttitle in (("wgcna_module_selection", "共表达模块选择"), ("wgcna_module_members", "模块成员"),
                              ("wgcna_module_trait_correlation", "模块-表型相关"),
                              ("wgcna_module_summary", "模块汇总"), ("wgcna_module_eigengenes", "模块特征基因")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="共表达模块 NOT_APPLICABLE：" + reason)
        return None
    M = processed.loc[features, bio_samples].to_numpy(dtype=float)
    Zfeat = _zscore_rows(M)
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = np.corrcoef(Zfeat)
    corr = np.nan_to_num(corr, nan=0.0)
    np.fill_diagonal(corr, 1.0)
    corr = np.clip(corr, -1.0, 1.0)
    dist = np.clip(1.0 - corr, 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    dist = (dist + dist.T) / 2.0
    try:
        cond = squareform(dist, checks=False)
        Z = linkage(cond, method="average")
    except Exception:  # noqa: BLE001
        reason = "距离矩阵退化，无法层次聚类"
        mark("coexpression_modules", False, reason)
        for tname, ttitle in (("wgcna_module_selection", "共表达模块选择"), ("wgcna_module_members", "模块成员"),
                              ("wgcna_module_trait_correlation", "模块-表型相关"),
                              ("wgcna_module_summary", "模块汇总"), ("wgcna_module_eigengenes", "模块特征基因")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="共表达模块 NOT_APPLICABLE：" + reason)
        return None
    candidate_ks = [k for k in range(2, min(4, len(features) - 1) + 1)]
    selection_rows = []
    labels_by_k = {}
    if not candidate_ks:
        candidate_ks = [2]
    for k in candidate_ks:
        try:
            labels = fcluster(Z, k, criterion="maxclust")
        except Exception:  # noqa: BLE001
            labels = np.ones(len(features), dtype=int)
        n_uniq = len(set(labels.tolist()))
        if 2 <= n_uniq <= len(features) - 1:
            try:
                sil = float(silhouette_score(dist, labels, metric="precomputed"))
            except Exception:  # noqa: BLE001
                sil = -1.0
        else:
            sil = -1.0
        labels_by_k[k] = labels
        selection_rows.append({"k": int(k), "silhouette": sil, "n_modules": int(n_uniq), "selected": False})
    valid_rows = [r for r in selection_rows if r["silhouette"] > -0.999]
    best = max(valid_rows, key=lambda r: (round(r["silhouette"], 12), -r["k"])) if valid_rows else selection_rows[0]
    for row in selection_rows:
        row["selected"] = bool(row["k"] == best["k"])
    best_k = int(best["k"])
    raw_labels = labels_by_k[best_k]
    unique_labels = sorted(set(int(x) for x in raw_labels.tolist()))
    # deterministic module renumbering: larger modules first, then by smallest feature index
    sizes = {lab: int(np.sum(raw_labels == lab)) for lab in unique_labels}
    first_idx = {lab: int(np.where(raw_labels == lab)[0][0]) for lab in unique_labels}
    ordered_labs = sorted(unique_labels, key=lambda lab: (-sizes[lab], first_idx[lab]))
    module_map = {lab: f"M{i + 1}" for i, lab in enumerate(ordered_labs)}
    module_labels = [module_map[int(lab)] for lab in raw_labels]
    module_names = [module_map[lab] for lab in ordered_labs]
    module_colors = {m: theme.categorical_palette()[i % len(theme.categorical_palette())] for i, m in enumerate(module_names)}
    selection_df = pd.DataFrame(selection_rows)
    b.write_table(
        selection_df, level, "wgcna_module_selection",
        title="代谢物共表达模块选择（层次聚类）",
        caption=f"以 {len(features)} 个代谢物的 1-Pearson 相关距离做平均连接层次聚类，k=2..{max(candidate_ks)} 中按 silhouette 选择 k={best_k}"
                f"（silhouette={_fmt(float(best['silhouette']))}）；共 {len(module_names)} 个模块："
                + ", ".join(f"{m}=n{int(np.sum(np.array(module_labels) == m))}" for m in module_names) + "。",
    )
    # module eigengenes & membership
    member_rows = []
    eigengenes = {}
    module_summary_rows = []
    for m in module_names:
        idxs = [i for i, lab in enumerate(module_labels) if lab == m]
        mod_mat = Zfeat[idxs]  # m x n_samples
        if mod_mat.shape[0] == 1:
            eg = mod_mat[0].copy()
            var_exp = 1.0
        else:
            X_m = mod_mat.T  # n_samples x m
            try:
                u, s, vt = np.linalg.svd(X_m - X_m.mean(axis=0), full_matrices=False)
                eg = u[:, 0] * s[0] + X_m.mean(axis=0) @ vt[0] * 0  # centered scores
                total = float(np.sum(s ** 2))
                var_exp = float(s[0] ** 2 / total) if total > 1e-12 else 0.0
            except Exception:  # noqa: BLE001
                eg = mod_mat.mean(axis=0)
                var_exp = float("nan")
            mean_expr = mod_mat.mean(axis=0)
            if np.std(eg) > 1e-12 and np.std(mean_expr) > 1e-12:
                if float(np.corrcoef(eg, mean_expr)[0, 1]) < 0:
                    eg = -eg
        eigengenes[m] = eg
        # membership kME
        for i in idxs:
            if np.std(eg) > 1e-12 and np.std(Zfeat[i]) > 1e-12:
                kme = float(np.corrcoef(Zfeat[i], eg)[0, 1])
            else:
                kme = 0.0
            member_rows.append({
                "feature_id": features[i], "module": m, "kME": kme,
                "module_size": int(len(idxs)), "within_module_rank": 0,
            })
        sub = [r for r in member_rows if r["module"] == m]
        sub_sorted = sorted(sub, key=lambda r: (-abs(float(r["kME"])), r["feature_id"]))
        for rank, r in enumerate(sub_sorted, start=1):
            r["within_module_rank"] = rank
    members_df = pd.DataFrame(member_rows)
    members_df = members_df.sort_values(["module", "within_module_rank", "feature_id"], kind="mergesort").reset_index(drop=True)
    b.write_table(
        members_df, level, "wgcna_module_members",
        title="代谢物共表达模块成员表（WGCNA 风格）",
        caption=f"{len(features)} 个代谢物分为 {len(module_names)} 个共表达模块（{best_k} 个簇）："
                + "；".join(f"{m} n={int((members_df['module'] == m).sum())}" for m in module_names)
                + f"；kME=代谢物与模块特征基因的 Pearson 相关；模块内平均 |kME|={_fmt(float(members_df['kME'].abs().mean()))}。",
    )
    eig_df = pd.DataFrame({
        "sample": bio_samples,
        "group": [str(bio_groups.loc[s]) for s in bio_samples],
        **{m: eigengenes[m] for m in module_names},
    })
    b.write_table(
        eig_df, level, "wgcna_module_eigengenes",
        title="代谢物共表达模块特征基因（eigengene）",
        caption=f"{len(bio_samples)} 个生物学样本 × {len(module_names)} 个模块特征基因（每个模块为成员 z-score 的第一主成分，符号对齐模块均值表达）；"
                f"模块 {', '.join(module_names)}。",
    )
    # traits
    traits: list[tuple[str, np.ndarray]] = []
    if len(group_levels) >= 2:
        if len(group_levels) == 2:
            second = ctx["target"] if (ctx["pair_ready"] and ctx["target"] in group_levels) else group_levels[1]
            vals_g = np.array([1.0 if str(bio_groups.loc[s]) == str(second) else 0.0 for s in bio_samples])
            traits.append((f"{group_col}:{second}", vals_g))
        else:
            for lvl in group_levels:
                vals_g = np.array([1.0 if str(bio_groups.loc[s]) == str(lvl) else 0.0 for s in bio_samples])
                traits.append((f"{group_col}:{lvl}", vals_g))
    for col in meta_bio.columns:
        if col == group_col:
            continue
        series = meta_bio[col].astype(str).reindex(bio_samples)
        if series.nunique(dropna=True) < 2:
            continue
        if series.nunique(dropna=True) > 6:
            continue
        try:
            num = pd.to_numeric(series, errors="coerce")
            if num.notna().all() and num.nunique() >= 2:
                traits.append((str(col), num.astype(float).to_numpy(dtype=float)))
                continue
        except Exception:  # noqa: BLE001
            pass
        levels_col = _ordered_levels(series)
        for lvl in levels_col:
            vals_t = np.array([1.0 if str(series.get(s, "")) == str(lvl) else 0.0 for s in bio_samples])
            if 0 < float(vals_t.sum()) < len(vals_t):
                traits.append((f"{col}:{lvl}", vals_t))
    # dedupe trait names
    seen_names = set()
    traits_unique = []
    for name, arr in traits:
        if name in seen_names:
            continue
        seen_names.add(name)
        if float(np.std(arr)) > 1e-12:
            traits_unique.append((name, arr))
    traits = traits_unique
    trait_rows = []
    if traits and module_names:
        for m in module_names:
            eg = eigengenes[m]
            for trait_name, tvals in traits:
                if np.std(eg) <= 1e-12 or np.std(tvals) <= 1e-12:
                    rp, pp, rs, ps = 0.0, 1.0, 0.0, 1.0
                else:
                    try:
                        rp = float(stats.pearsonr(eg, tvals).statistic)
                        pp = float(stats.pearsonr(eg, tvals).pvalue)
                    except Exception:  # noqa: BLE001
                        rp, pp = 0.0, 1.0
                    try:
                        rs_r = stats.spearmanr(eg, tvals)
                        rs, ps = float(rs_r.statistic), float(rs_r.pvalue)
                    except Exception:  # noqa: BLE001
                        rs, ps = 0.0, 1.0
                trait_rows.append({
                    "module": m, "trait": trait_name, "n": int(len(bio_samples)),
                    "pearson_r": rp, "pearson_p": pp, "spearman_rho": rs, "spearman_p": ps,
                })
        trait_df = pd.DataFrame(trait_rows)
        trait_df["qvalue"] = _bh(trait_df["pearson_p"].to_numpy(dtype=float))
        trait_df["significant"] = trait_df["qvalue"] < alpha
        trait_df["abs_r"] = trait_df["pearson_r"].abs()
        for m in module_names:
            sub = trait_df[trait_df["module"] == m]
            if len(sub):
                best_t = sub.sort_values(["abs_r", "pearson_p", "trait"], ascending=[False, True, True], kind="mergesort").iloc[0]
                top_trait, top_abs_r, top_p, top_q = str(best_t["trait"]), float(best_t["abs_r"]), float(best_t["pearson_p"]), float(best_t["qvalue"])
            else:
                top_trait, top_abs_r, top_p, top_q = "", np.nan, np.nan, np.nan
            sub_members = members_df[members_df["module"] == m]
            module_summary_rows.append({
                "module": m, "n_features": int(len(sub_members)),
                "mean_abs_kME": float(sub_members["kME"].abs().mean()) if len(sub_members) else np.nan,
                "top_trait": top_trait, "top_abs_r": top_abs_r,
                "top_trait_p": top_p, "top_trait_q": top_q,
                "member_ids": ";".join(sub_members["feature_id"].astype(str).tolist()),
                "method": "metabolite co-expression modules (WGCNA-style): hierarchical average linkage on 1-Pearson correlation; eigengene=PC1; no soft thresholding",
            })
        trait_df = trait_df.sort_values(["module", "qvalue", "abs_r", "trait"], ascending=[True, True, False, True], kind="mergesort").reset_index(drop=True)
        b.write_table(
            trait_df, level, "wgcna_module_trait_correlation",
            title="模块-表型相关（metabolite co-expression modules）",
            caption=f"WGCNA 风格代谢物共表达模块（{len(module_names)} 个）× {len(traits)} 个表型/元数据 trait 的 Pearson/Spearman 相关；"
                    f"BH q<{alpha:g} 显著 {int(trait_df['significant'].sum())} 个；最大 |r|={_fmt(float(trait_df['abs_r'].max()))}。",
        )
        trait_for_plot = trait_df
    else:
        trait_df = _status_table("NOT_APPLICABLE", "无可用表型/metadata trait（所有列恒定或缺失）")
        b.write_table(trait_df, level, "wgcna_module_trait_correlation",
                      title="模块-表型相关", caption="无可用表型 trait，模块-表型相关 NOT_APPLICABLE。")
        trait_for_plot = None
        for m in module_names:
            sub_members = members_df[members_df["module"] == m]
            module_summary_rows.append({
                "module": m, "n_features": int(len(sub_members)),
                "mean_abs_kME": float(sub_members["kME"].abs().mean()) if len(sub_members) else np.nan,
                "top_trait": "", "top_abs_r": np.nan, "top_trait_p": np.nan, "top_trait_q": np.nan,
                "member_ids": ";".join(sub_members["feature_id"].astype(str).tolist()),
                "method": "metabolite co-expression modules (WGCNA-style): hierarchical average linkage on 1-Pearson correlation; eigengene=PC1; no soft thresholding",
            })
    summary_df = pd.DataFrame(module_summary_rows)
    b.write_table(
        summary_df, level, "wgcna_module_summary",
        title="代谢物共表达模块汇总",
        caption=f"{len(module_names)} 个共表达模块："
                + "；".join(f"{r['module']}(n={int(r['n_features'])}, mean|kME|={_fmt(r['mean_abs_kME'])})"
                            for r in module_summary_rows) + "；方法为相关距离层次聚类 + 模块 PC1 特征基因（非 R WGCNA 软阈值）。",
    )
    # figures
    try:
        fig, ax = plt.subplots(figsize=(max(7.0, min(13.0, 0.22 * len(features) + 2.4)), 4.8))
        dendro = dendrogram(Z, ax=ax, labels=[str(f) for f in features], color_threshold=0,
                            above_threshold_color=theme.color("muted"), leaf_font_size=6)
        leaves = dendro.get("ivl", [str(f) for f in features])
        for tick in ax.get_xticklabels():
            fid = tick.get_text()
            if fid in features:
                mod = module_labels[features.index(fid)]
                tick.set_color(module_colors.get(mod, theme.color("ink")))
        from matplotlib.patches import Patch
        handles = [Patch(facecolor=module_colors[m], label=f"{m} (n={int((members_df['module'] == m).sum())})") for m in module_names]
        ax.legend(handles=handles, frameon=False, fontsize=7, ncol=min(4, len(handles)), loc="upper right")
        ax.set_ylabel("1 - Pearson correlation distance")
        ax.set_title(f"Metabolite co-expression module dendrogram (k={best_k}, silhouette={best['silhouette']:.3f})")
        b.save_figure(
            fig, level, "module_dendrogram",
            title="图：代谢物共表达模块聚类树（WGCNA 风格）",
            caption=f"{len(features)} 个代谢物基于 1-Pearson 相关距离的平均连接层次聚类树；叶标签按模块着色；"
                    f"选定 k={best_k}（silhouette={_fmt(float(best['silhouette']))}），{len(module_names)} 个模块："
                    + ", ".join(f"{m}=n{int((members_df['module'] == m).sum())}" for m in module_names) + "。",
            how_to="叶节点为代谢物，分支高度代表相关距离（1-r）；同色叶节点属于同一共表达模块，用于识别共同变化的代谢物簇。",
            method="1-Pearson 相关距离 + average linkage 层次聚类；fcluster 按 silhouette 选 k；WGCNA 风格简化实现",
            params={"k": int(best_k), "n_modules": len(module_names), "silhouette": float(best["silhouette"])},
        )
    except Exception:  # noqa: BLE001
        pass
    # eigengene heatmap
    eg_mat = np.vstack([eigengenes[m] for m in module_names])
    eg_z = _zscore_rows(eg_mat)
    sample_order = []
    for g in group_levels:
        sample_order.extend([i for i, s in enumerate(bio_samples) if str(bio_groups.loc[s]) == g])
    for i in range(len(bio_samples)):
        if i not in sample_order:
            sample_order.append(i)
    fig, ax = plt.subplots(figsize=(max(6.0, min(11.0, 0.17 * len(bio_samples) + 3.0)), max(2.8, 0.55 * len(module_names) + 1.9)))
    im = ax.imshow(eg_z[:, sample_order], aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.2, vmax=2.2, interpolation="nearest")
    ax.set_yticks(range(len(module_names)))
    ax.set_yticklabels(module_names, fontsize=8)
    if len(bio_samples) <= 60:
        ax.set_xticks(range(len(bio_samples)))
        ax.set_xticklabels([str(bio_samples[i]) for i in sample_order], rotation=90, fontsize=5)
    else:
        ax.set_xticks([])
    ax.set_title(f"Module eigengenes across biological samples (n={len(bio_samples)}, row z-score)")
    fig.colorbar(im, ax=ax, shrink=0.75, label="Eigengene z-score")
    b.save_figure(
        fig, level, "module_eigengene_heatmap",
        title="图：模块特征基因热图",
        caption=f"{len(module_names)} 个共表达模块特征基因在 {len(bio_samples)} 个生物学样本中的行 z-score；"
                f"列按分组排列（{', '.join(f'{g}=n{int((bio_groups.astype(str) == g).sum())}' for g in group_levels)}）。",
        how_to="每行为一个模块的特征基因（成员 PC1），每列为一个样本；同色块表示该模块在对应样本整体偏高/偏低，可看出模块是否随分组变化。",
        method="模块成员 z-score 的 PC1（符号对齐模块均值），跨样本行 z-score；列按分组排列",
        params={"n_modules": len(module_names), "n_samples": len(bio_samples)},
    )
    if trait_for_plot is not None and len(trait_for_plot):
        trait_names = sorted(trait_for_plot["trait"].astype(str).unique(), key=_natural_key)
        mat_r = np.zeros((len(module_names), len(trait_names)))
        mat_q = np.ones((len(module_names), len(trait_names)))
        for mi, m in enumerate(module_names):
            for ti, tn in enumerate(trait_names):
                sub = trait_for_plot[(trait_for_plot["module"] == m) & (trait_for_plot["trait"].astype(str) == tn)]
                if len(sub):
                    mat_r[mi, ti] = float(sub["pearson_r"].iloc[0])
                    mat_q[mi, ti] = float(sub["qvalue"].iloc[0])
        fig, ax = plt.subplots(figsize=(max(4.8, 0.75 * len(trait_names) + 2.8), max(3.0, 0.55 * len(module_names) + 1.9)))
        im = ax.imshow(mat_r, aspect="auto", cmap=theme.diverging_cmap(), vmin=-1, vmax=1, interpolation="nearest")
        for mi in range(len(module_names)):
            for ti in range(len(trait_names)):
                star = "*" if mat_q[mi, ti] < alpha else ""
                ax.text(ti, mi, f"{mat_r[mi, ti]:.2f}{star}", ha="center", va="center", fontsize=7, color=theme.color("ink"))
        ax.set_yticks(range(len(module_names)))
        ax.set_yticklabels(module_names, fontsize=8)
        ax.set_xticks(range(len(trait_names)))
        ax.set_xticklabels(trait_names, rotation=30, ha="right", fontsize=7)
        ax.set_title(f"Module-trait correlation (Pearson r; * q<{alpha:g})")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Pearson r")
        b.save_figure(
            fig, level, "module_trait_heatmap",
            title="图：模块-表型相关热图",
            caption=f"{len(module_names)} 个共表达模块 × {len(trait_names)} 个表型/元数据 trait 的 Pearson r；"
                    f"* 表示 BH q<{alpha:g}（显著 {int(trait_for_plot['significant'].sum())} 个）；"
                    f"最大 |r|={_fmt(float(trait_for_plot['abs_r'].max()))}。",
            how_to="每格颜色表示模块特征基因与 trait 的 Pearson 相关（红正/蓝负），数字为 r，* 为显著；用于发现与分组/表型相关的模块。",
            method="模块特征基因 vs trait 编码（分组为 0/1 指示、数值列保持数值、分类列展开为指示）；Pearson/Spearman + BH q",
            params={"n_modules": len(module_names), "traits": trait_names, "alpha": alpha},
        )
        # module eigengene by group boxplot
        if len(group_levels) >= 2:
            show_modules = module_names[:min(6, len(module_names))]
            ncol = min(2, len(show_modules))
            nrow = int(math.ceil(len(show_modules) / ncol))
            fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol + 0.8, 2.9 * nrow + 0.8), squeeze=False)
            for mi, m in enumerate(show_modules):
                ax = axes[mi // ncol, mi % ncol]
                eg = eigengenes[m]
                data = [eg[np.array([str(bio_groups.loc[s]) == g for s in bio_samples])] for g in group_levels]
                data = [d for d in data if len(d)]
                if data:
                    bp = ax.boxplot(data, positions=list(range(1, len(data) + 1)), widths=0.5, patch_artist=True,
                                    showfliers=False, medianprops={"color": theme.color("ink"), "lw": 0.8})
                    for gi, patch in enumerate(bp["boxes"]):
                        patch.set_facecolor(bio_colors.get(str(group_levels[gi]), theme.categorical(gi)))
                        patch.set_alpha(0.5)
                    rng = np.random.default_rng(seed + 200 + mi)
                    for gi, d in enumerate(data):
                        ax.scatter(gi + 1 + rng.uniform(-0.08, 0.08, size=len(d)), d, s=12,
                                   color=bio_colors.get(str(group_levels[gi]), theme.categorical(gi)), alpha=0.8, linewidths=0)
                    ax.set_xticks(range(1, len(data) + 1))
                    ax.set_xticklabels(group_levels[:len(data)], fontsize=7)
                ax.set_ylabel("Eigengene", fontsize=7)
                ax.set_title(f"{m} (n={int((members_df['module'] == m).sum())})", fontsize=8)
            for mi in range(len(show_modules), nrow * ncol):
                axes[mi // ncol, mi % ncol].axis("off")
            fig.suptitle("Module eigengenes by group", fontsize=10)
            b.save_figure(
                fig, level, "module_eigengene_group_boxplot",
                title="图：模块特征基因按组分布",
                caption=f"前 {len(show_modules)} 个共表达模块的特征基因按分组（{', '.join(group_levels)}）箱线+样本点；"
                        f"n={len(bio_samples)}；模块总数为 {len(module_names)}。",
                how_to="每个子图为一个模块，横轴为分组、纵轴为模块特征基因取值；组间箱体分离提示该模块与分组相关。",
                method="模块 PC1 特征基因按 group 分组箱线图 + 固定种子散点",
                params={"n_modules_shown": len(show_modules), "groups": group_levels},
            )
        # module-trait scatter
        strongest = trait_for_plot.sort_values(["abs_r", "qvalue", "trait"], ascending=[False, True, True], kind="mergesort").iloc[0]
        m_best = str(strongest["module"])
        t_best = str(strongest["trait"])
        t_entry = next((arr for name, arr in traits if name == t_best), None)
        if t_entry is not None:
            fig, ax = plt.subplots(figsize=(5.4, 4.4))
            eg = eigengenes[m_best]
            tvals = np.asarray(t_entry, dtype=float)
            unique_t = len(set(np.round(tvals, 12).tolist()))
            if unique_t <= 3:
                tvals_plot = tvals + _jitter(len(tvals), seed + 555, scale=0.04)
            else:
                tvals_plot = tvals
            ax.scatter(tvals_plot, eg, s=26, color=theme.color("accent"), alpha=0.85, linewidths=0)
            if np.std(tvals) > 0 and np.std(eg) > 0:
                coef = np.polyfit(tvals, eg, 1)
                xx = np.linspace(float(tvals.min()), float(tvals.max()), 20)
                ax.plot(xx, coef[0] * xx + coef[1], color=theme.color("ink"), lw=1.0, ls="--")
            ax.set_xlabel(t_best, fontsize=8)
            ax.set_ylabel(f"Module {m_best} eigengene", fontsize=8)
            ax.set_title(f"Module-trait scatter: {m_best} vs {t_best}\n"
                         f"r={float(strongest['pearson_r']):.3f}, q={float(strongest['qvalue']):.3g}", fontsize=8.5)
            b.save_figure(
                fig, level, "module_trait_scatter",
                title="图：最强模块-表型相关散点图",
                caption=f"最强模块-表型关联：{m_best} 特征基因 vs {t_best}（n={len(bio_samples)}）；"
                        f"Pearson r={_fmt(float(strongest['pearson_r']))}，p={_fmt(float(strongest['pearson_p']))}，"
                        f"BH q={_fmt(float(strongest['qvalue']))}；虚线为线性拟合。",
                how_to="横轴为 trait 编码（分类 trait 加轻微抖动），纵轴为模块特征基因；点沿拟合线分布表示该模块随 trait 协同变化。",
                method="模块 PC1 特征基因与 trait 编码的 Pearson 散点 + 线性拟合",
                params={"module": m_best, "trait": t_best, "pearson_r": float(strongest["pearson_r"]),
                        "qvalue": float(strongest["qvalue"])},
            )
    # membership bar top 20
    top_mem = members_df.assign(abs_kme=lambda d: d["kME"].abs()).sort_values(
        ["abs_kme", "feature_id"], ascending=[False, True], kind="mergesort").head(min(20, len(members_df)))
    fig, ax = plt.subplots(figsize=(6.0, max(3.4, 0.27 * len(top_mem) + 1.5)))
    cols_mem = [module_colors.get(m, theme.categorical(0)) for m in top_mem["module"][::-1]]
    vals_mem = (top_mem["kME"].abs()[::-1]).to_numpy(dtype=float)
    ax.barh(range(len(top_mem)), vals_mem, color=cols_mem, alpha=0.9)
    ax.set_yticks(range(len(top_mem)))
    ax.set_yticklabels([f"{f} ({m})" for f, m in zip(top_mem["feature_id"].astype(str)[::-1], top_mem["module"].astype(str)[::-1])], fontsize=6.5)
    ax.set_xlabel("|kME| (module membership, |Pearson r| to eigengene)")
    ax.set_title(f"Top {len(top_mem)} module members by |kME|")
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=module_colors[m], label=m) for m in module_names]
    if len(handles) <= 8:
        ax.legend(handles=handles, frameon=False, fontsize=7, loc="lower right")
    b.save_figure(
        fig, level, "module_membership_bar",
        title="图：共表达模块成员 kME 条形图",
        caption=f"|kME| 前 {len(top_mem)} 的代谢物模块成员关系（共 {len(members_df)} 个代谢物，{len(module_names)} 个模块）；"
                f"最高 |kME|={_fmt(float(top_mem['abs_kme'].iloc[0]))}（{top_mem['feature_id'].iloc[0]}, {top_mem['module'].iloc[0]}）。",
        how_to="每个条形为一个代谢物与其所属模块特征基因的相关强度 |kME|；越高说明该代谢物越能代表该模块。",
        method="模块成员 kME=feature z-score 与模块 PC1 特征基因的 Pearson 相关绝对值",
        params={"n_features_shown": int(len(top_mem)), "n_modules": len(module_names)},
    )
    mark("coexpression_modules", True)
    out = {"module_names": module_names, "module_labels": module_labels, "members_df": members_df,
           "trait_df": trait_df if trait_for_plot is not None else None, "summary_df": summary_df,
           "eigengenes": eigengenes, "selection_df": selection_df,
           "module_colors": module_colors, "coexpression_modules": True}
    ctx["artifacts"]["modules"] = out
    return out


# --------------------------------------------------------------------------- ROC / evaluation


def _roc_block(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any] | None:
    level = LEVEL_ADV
    processed: pd.DataFrame = ctx["processed"]
    pair_samples: list[str] = ctx["pair_samples"]
    pair_groups: pd.Series = ctx["pair_groups"]
    ref, tgt = ctx["reference"], ctx["target"]
    alpha = float(ctx["alpha"])
    seed = int(ctx["seed"])
    mark = ctx["_mark"]
    features = list(processed.index)
    if not ctx["pair_ready"] or len(pair_samples) < 4:
        reason = ctx["pair_reason"] or "非两组比较，ROC/评估 NOT_APPLICABLE"
        mark("roc", False, reason)
        for tname, ttitle in (("roc_metrics", "ROC 指标"), ("roc_curve_data", "ROC 曲线数据"),
                              ("precision_recall_data", "PR 曲线数据"), ("roc_oof_predictions", "OOF 预测")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="ROC 评估 NOT_APPLICABLE：" + reason)
        return None
    y = np.array([1 if str(pair_groups.loc[s]) == tgt else 0 for s in pair_samples], dtype=int)
    n_pos, n_neg = int((y == 1).sum()), int((y == 0).sum())
    min_class = min(n_pos, n_neg)
    if min_class < 2:
        reason = f"两组样本不足（{ref}={n_neg}, {tgt}={n_pos}，各需至少 2 个）；ROC 评估 NOT_APPLICABLE"
        mark("roc", False, reason)
        for tname, ttitle in (("roc_metrics", "ROC 指标"), ("roc_curve_data", "ROC 曲线数据"),
                              ("precision_recall_data", "PR 曲线数据"), ("roc_oof_predictions", "OOF 预测")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="ROC 评估 NOT_APPLICABLE：" + reason)
        return None
    n_splits = max(2, min(5, min_class))
    try:
        folds = _make_folds(y, n_splits, seed, repeat=0)
    except Exception:  # noqa: BLE001
        folds = []
    if not folds:
        reason = "无法生成固定分层折，ROC 评估 NOT_APPLICABLE"
        mark("roc", False, reason)
        for tname, ttitle in (("roc_metrics", "ROC 指标"), ("roc_curve_data", "ROC 曲线数据"),
                              ("precision_recall_data", "PR 曲线数据"), ("roc_oof_predictions", "OOF 预测")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="ROC 评估 NOT_APPLICABLE：" + reason)
        return None
    models: dict[str, dict[str, Any]] = {}
    oof_columns: dict[str, np.ndarray] = {}
    pls = ctx["artifacts"].get("plsda")
    if pls is not None and pls.get("ok") and len(pls.get("oof_prob", [])) == len(pair_samples):
        models["PLS-DA"] = {"scores": np.asarray(pls["oof_prob"], dtype=float),
                            "description": "PLS-DA outer-CV out-of-fold predicted probability",
                            "note": "same folds/parameters as PLS-DA section"}
        oof_columns["plsda_oof"] = np.asarray(pls["oof_prob"], dtype=float)
    opls = ctx["artifacts"].get("oplsda")
    if opls is not None and opls.get("ok") and len(opls.get("oof_prob", [])) == len(pair_samples):
        models["OPLS-DA"] = {"scores": np.asarray(opls["oof_prob"], dtype=float),
                             "description": "OPLS-DA outer-CV out-of-fold predicted decision value",
                             "note": f"1 predictive + {opls.get('n_ortho', 1)} orthogonal components"}
        oof_columns["oplsda_oof"] = np.asarray(opls["oof_prob"], dtype=float)
    diff_df = ctx["artifacts"].get("differential")
    top_feat = None
    if isinstance(diff_df, pd.DataFrame) and len(diff_df):
        top_row = diff_df.sort_values(["qvalue", "pvalue", "feature_id"], kind="mergesort").iloc[0]
        top_feat = str(top_row["feature_id"])
        if top_feat in processed.index:
            x = processed.loc[top_feat, pair_samples].to_numpy(dtype=float)
            oof_top = np.zeros(len(y), dtype=float)
            for tr, te in folds:
                xr, xt = x[tr][y[tr] == 0], x[tr][y[tr] == 1]
                sign = 1.0 if (len(xr) == 0 or len(xt) == 0 or float(np.mean(xt)) >= float(np.mean(xr))) else -1.0
                mu = float(np.mean(x[tr])) if len(tr) else 0.0
                sd = float(np.std(x[tr], ddof=1)) if len(tr) > 1 else 1.0
                if not np.isfinite(sd) or sd <= 1e-12:
                    sd = 1.0
                oof_top[te] = sign * (x[te] - mu) / sd
            models["Top metabolite"] = {
                "scores": oof_top,
                "description": f"single top differential metabolite ({top_feat}) OOF standardized score; orientation fitted on training folds",
                "note": "orientation and scaling learned within each training fold",
            }
            oof_columns["top_metabolite_oof"] = oof_top
    # logistic top-5 combination
    try:
        k_top = min(5, len(features))
        oof_log = np.zeros(len(y), dtype=float)
        ok_log = True
        X_pair = processed.loc[features, pair_samples].T.to_numpy(dtype=float)
        for tr, te in folds:
            if len(tr) < 2 or len(te) == 0:
                ok_log = False
                break
            try:
                fvals, _pvals = f_classif(X_pair[tr], y[tr])
                fvals = np.nan_to_num(fvals, nan=-1.0, posinf=-1.0, neginf=-1.0)
                top_idx = np.argsort(-fvals, kind="mergesort")[:k_top]
                scaler = StandardScaler().fit(X_pair[tr][:, top_idx])
                Xtr = scaler.transform(X_pair[tr][:, top_idx])
                Xte = scaler.transform(X_pair[te][:, top_idx])
                if len(set(y[tr].tolist())) < 2:
                    ok_log = False
                    break
                try:
                    clf = LogisticRegression(alpha=1.0, solver="lbfgs", max_iter=1000)
                except TypeError:
                    clf = LogisticRegression(C=1.0, solver="lbfgs", max_iter=1000)
                clf.fit(Xtr, y[tr])
                oof_log[te] = clf.predict_proba(Xte)[:, 1] if hasattr(clf, "predict_proba") else clf.decision_function(Xte)
            except Exception:  # noqa: BLE001
                ok_log = False
                break
        if ok_log and np.all(np.isfinite(oof_log)):
            models["Logistic top5"] = {
                "scores": oof_log,
                "description": f"L2 logistic regression on top-{k_top} metabolites selected by f_classif inside each training fold",
                "note": "feature selection + scaling + model fitted on training folds only",
            }
            oof_columns["logistic_top5_oof"] = oof_log
        else:
            oof_columns["logistic_top5_oof"] = np.full(len(y), np.nan)
    except Exception:  # noqa: BLE001
        oof_columns["logistic_top5_oof"] = np.full(len(y), np.nan)
    if not models:
        reason = "所有预测模型均不可用，ROC 评估 NOT_APPLICABLE"
        mark("roc", False, reason)
        for tname, ttitle in (("roc_metrics", "ROC 指标"), ("roc_curve_data", "ROC 曲线数据"),
                              ("precision_recall_data", "PR 曲线数据"), ("roc_oof_predictions", "OOF 预测")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="ROC 评估 NOT_APPLICABLE：" + reason)
        return None
    # compute curves/metrics
    model_order = [m for m in ("PLS-DA", "OPLS-DA", "Top metabolite", "Logistic top5") if m in models]
    curve_rows, pr_rows, metric_rows = [], [], []
    for mi, m in enumerate(model_order):
        scores = np.asarray(models[m]["scores"], dtype=float)
        mask = np.isfinite(scores)
        if mask.sum() < 4 or len(set(y[mask].tolist())) < 2:
            continue
        try:
            fpr, tpr, thr = roc_curve(y[mask], scores[mask])
            roc_auc = float(auc(fpr, tpr))
        except Exception:  # noqa: BLE001
            continue
        try:
            ap = float(average_precision_score(y[mask], scores[mask]))
        except Exception:  # noqa: BLE001
            ap = float("nan")
        try:
            prec, rec, pr_thr = precision_recall_curve(y[mask], scores[mask])
        except Exception:  # noqa: BLE001
            prec = rec = pr_thr = np.array([])
        rng = np.random.default_rng(seed + 9000 + mi)
        boot = []
        n_m = int(mask.sum())
        for _ in range(N_BOOTSTRAP_AUC):
            idx = rng.integers(0, n_m, size=n_m)
            yy = y[mask][idx]
            if len(set(yy.tolist())) < 2:
                continue
            ss = scores[mask][idx]
            try:
                boot.append(float(roc_auc_score(yy, ss)))
            except Exception:  # noqa: BLE001
                continue
        ci_lo = float(np.percentile(boot, 2.5)) if len(boot) >= 20 else float("nan")
        ci_hi = float(np.percentile(boot, 97.5)) if len(boot) >= 20 else float("nan")
        models[m]["auc"] = roc_auc
        models[m]["ci_low"] = ci_lo
        models[m]["ci_high"] = ci_hi
        models[m]["ap"] = ap
        models[m]["fpr"] = fpr
        models[m]["tpr"] = tpr
        models[m]["precision"] = prec
        models[m]["recall"] = rec
        metric_rows.append({
            "model": m, "description": models[m]["description"],
            "auc": roc_auc, "auc_ci_low": ci_lo, "auc_ci_high": ci_hi,
            "average_precision": ap, "n_samples": n_m, "n_positive": n_pos, "n_negative": n_neg,
            "cv_folds": int(n_splits), "bootstrap_n": int(N_BOOTSTRAP_AUC),
            "note": models[m]["note"] + "; exploratory small-sample CV-OOF estimate",
        })
        for f, t, th in zip(fpr, tpr, thr):
            curve_rows.append({"model": m, "fpr": float(f), "tpr": float(t), "threshold": float(th)})
        if len(prec):
            # precision_recall_curve outputs recall descending; keep as is with thresholds padded
            thr_list = list(pr_thr) + [float("nan")] * (len(prec) - len(pr_thr))
            for p, r, th in zip(prec, rec, thr_list):
                pr_rows.append({"model": m, "recall": float(r), "precision": float(p), "threshold": float(th)})
    if not metric_rows:
        reason = "AUC 计算失败（OOF 分值无效）"
        mark("roc", False, reason)
        for tname, ttitle in (("roc_metrics", "ROC 指标"), ("roc_curve_data", "ROC 曲线数据"),
                              ("precision_recall_data", "PR 曲线数据"), ("roc_oof_predictions", "OOF 预测")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="ROC 评估 NOT_APPLICABLE：" + reason)
        return None
    metrics_df = pd.DataFrame(metric_rows).sort_values(["auc", "model"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    b.write_table(
        metrics_df, level, "roc_metrics",
        title="ROC / AUC 评估指标",
        caption=f"固定 {int(n_splits)} 折 CV OOF 评分预测 {ref} vs {tgt}（n={len(pair_samples)}，正类 {tgt} n={n_pos}，"
                f"负类 {ref} n={n_neg}，小样本探索性）："
                + "；".join(f"{r['model']} AUC={_fmt(r['auc'], 3)}"
                            f" (95%CI {_fmt(r['auc_ci_low'], 2)}–{_fmt(r['auc_ci_high'], 2)})" for r in metric_rows)
                + f"；AUC bootstrap n={N_BOOTSTRAP_AUC}。",
    )
    b.write_table(pd.DataFrame(curve_rows), level, "roc_curve_data", title="ROC 曲线数据（FPR/TPR/阈值）",
                  caption=f"{len(model_order)} 个模型的 ROC 曲线点（共 {len(curve_rows)} 行），用于 roc_curves 图；固定 {int(n_splits)} 折 OOF。")
    b.write_table(pd.DataFrame(pr_rows) if pr_rows else _status_table("NOT_APPLICABLE", "PR 曲线无数据"),
                  level, "precision_recall_data", title="PR 曲线数据（Recall/Precision/阈值）",
                  caption=f"{len(model_order)} 个模型的 Precision-Recall 曲线点（共 {len(pr_rows)} 行）。")
    oof_table = pd.DataFrame({
        "sample": pair_samples, "group": [str(pair_groups.loc[s]) for s in pair_samples], "y_true": y.astype(int),
    })
    for col_name in ("plsda_oof", "oplsda_oof", "top_metabolite_oof", "logistic_top5_oof"):
        oof_table[col_name] = oof_columns.get(col_name, np.full(len(y), np.nan))
    b.write_table(
        oof_table, level, "roc_oof_predictions",
        title="各模型交叉验证 OOF 预测表",
        caption=f"{len(pair_samples)} 个样本在固定 {int(n_splits)} 折下的 OOF 预测分值；"
                f"列包含 PLS-DA/OPLS-DA、单一 top 代谢物与 top-5 logistic 组合；用于 ROC/AUC 与个体评估。",
    )
    # figures
    palette = theme.categorical_palette()
    fig, ax = plt.subplots(figsize=(5.6, 5.0))
    for i, row in metrics_df.iterrows():
        m = str(row["model"])
        col = palette[i % len(palette)]
        ax.plot(models[m]["fpr"], models[m]["tpr"], color=col, lw=1.6,
                label=f"{m} (AUC={float(row['auc']):.3f})")
    ax.plot([0, 1], [0, 1], color=theme.color("muted"), lw=0.8, ls="--", label="chance")
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.set_xlim(0, 1.02)
    ax.set_ylim(0, 1.02)
    ax.set_title(f"ROC curves from fixed {int(n_splits)}-fold CV OOF scores ({ref} vs {tgt})")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    ax.text(0.02, 0.97, f"n={len(pair_samples)} ({ref}={n_neg}, {tgt}={n_pos})\nexploratory small-sample CV-OOF",
            transform=ax.transAxes, fontsize=6.5, va="top", color=theme.color("muted"))
    b.save_figure(
        fig, level, "roc_curves",
        title="图：多模型 ROC 曲线（固定折 OOF）",
        caption=f"固定 {int(n_splits)} 折交叉验证 OOF 评分预测 {ref} vs {tgt}（n={len(pair_samples)}，正类 {tgt}={n_pos}，"
                f"负类 {ref}={n_neg}）；" + "；".join(f"{r['model']} AUC={_fmt(r['auc'], 3)}" for r in metric_rows)
                + "；小样本探索性估计，非外部验证。",
        how_to="横轴为假阳性率、纵轴为真阳性率；曲线越靠左上 AUC 越高，对角线为随机猜测。所有分值均为外层 CV OOF，避免用训练集评估。",
        method="固定分层 K 折 OOF：PLS-DA、OPLS-DA、单一 top 差异代谢物（训练折定向/标准化）、top-5 logistic 组合；AUC 用梯形法",
        params={"reference": ref, "target": tgt, "n_samples": len(pair_samples),
                "n_folds": int(n_splits), "models": model_order, "exploratory": True},
    )
    fig, ax = plt.subplots(figsize=(max(5.2, 0.8 * len(metrics_df) + 2.4), 4.2))
    xpos = np.arange(len(metrics_df))
    aucs = metrics_df["auc"].to_numpy(dtype=float)
    lo = metrics_df["auc_ci_low"].to_numpy(dtype=float)
    hi = metrics_df["auc_ci_high"].to_numpy(dtype=float)
    err_low = np.where(np.isfinite(lo), np.clip(aucs - lo, 0, None), 0.0)
    err_high = np.where(np.isfinite(hi), np.clip(hi - aucs, 0, None), 0.0)
    ax.bar(xpos, aucs, color=[palette[i % len(palette)] for i in range(len(metrics_df))], alpha=0.88)
    ax.errorbar(xpos, aucs, yerr=[err_low, err_high], fmt="none", ecolor=theme.color("ink"), capsize=3, lw=0.9)
    for i, v in enumerate(aucs):
        ax.text(i, min(v + 0.02, 1.02), f"{v:.3f}", ha="center", va="bottom", fontsize=8)
    ax.axhline(0.5, color=theme.color("muted"), lw=0.9, ls="--", label="chance=0.5")
    ax.set_xticks(xpos)
    ax.set_xticklabels(metrics_df["model"].astype(str), rotation=20, ha="right", fontsize=8)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("AUC")
    ax.set_title(f"AUC comparison (bootstrap n={N_BOOTSTRAP_AUC}, 95% CI)")
    ax.legend(frameon=False, fontsize=8)
    b.save_figure(
        fig, level, "roc_auc_bar",
        title="图：模型 AUC 对比（bootstrap 95% CI）",
        caption=f"{len(metrics_df)} 个 OOF 模型的 AUC：" + "；".join(f"{r['model']}={_fmt(r['auc'], 3)}" for r in metric_rows)
                + f"；误差线为 {N_BOOTSTRAP_AUC} 次 bootstrap 95% CI；虚线=0.5；小样本探索性。",
        how_to="柱高为 AUC，误差线为 bootstrap 95% 置信区间；高于 0.5 虚线越多说明判别越好，区间宽提示样本量有限。",
        method="固定折 OOF 评分 AUC；bootstrap（样本有放回，固定 seed）95% 分位 CI",
        params={"n_bootstrap": N_BOOTSTRAP_AUC, "n_folds": int(n_splits)},
    )
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    prev_rate = float(n_pos / max(n_pos + n_neg, 1))
    for i, row in metrics_df.iterrows():
        m = str(row["model"])
        rec = models[m]["recall"]
        prec = models[m]["precision"]
        if len(rec):
            ax.plot(rec, prec, color=palette[i % len(palette)], lw=1.5,
                    label=f"{m} (AP={float(row['average_precision']):.3f})")
    ax.axhline(prev_rate, color=theme.color("muted"), lw=0.8, ls="--", label=f"prevalence={prev_rate:.2f}")
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.set_xlim(0, 1.02)
    ax.set_ylim(0, 1.02)
    ax.set_title("Precision-Recall curves (fixed-fold OOF)")
    ax.legend(frameon=False, fontsize=7.5, loc="lower left")
    b.save_figure(
        fig, level, "precision_recall_curves",
        title="图：Precision-Recall 曲线",
        caption=f"{len(metrics_df)} 个 OOF 模型的 Precision-Recall 曲线；平均精度 AP："
                + "；".join(f"{r['model']}={_fmt(r['average_precision'], 3)}" for r in metric_rows)
                + f"；虚线为正类比例 {prev_rate:.2f}。",
        how_to="横轴为召回率、纵轴为精确率；曲线越靠右上越好，AP 为曲线下面积；在类别不平衡时比 ROC 更敏感。",
        method="固定折 OOF 评分；sklearn precision_recall_curve / average_precision_score",
        params={"n_folds": int(n_splits), "positive_rate": prev_rate},
    )
    best_model = str(metrics_df.iloc[0]["model"])
    best_scores = np.asarray(models[best_model]["scores"], dtype=float)
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    group_vals = [best_scores[y == 0], best_scores[y == 1]]
    present = [i for i, v in enumerate(group_vals) if len(v) > 0]
    if present:
        try:
            parts = ax.violinplot([group_vals[i] for i in present], positions=[i + 1 for i in present],
                                  showmeans=False, showextrema=False, widths=0.65)
            for k_i, body in enumerate(parts["bodies"]):
                gi = present[k_i]
                body.set_facecolor([theme.color("down"), theme.color("up")][gi])
                body.set_edgecolor(theme.color("spine"))
                body.set_alpha(0.35)
        except Exception:  # noqa: BLE001
            pass
        bp = ax.boxplot([group_vals[i] for i in present], positions=[i + 1 for i in present],
                        widths=0.18, patch_artist=True, showfliers=False,
                        medianprops={"color": theme.color("ink"), "lw": 0.8})
        for k_i, patch in enumerate(bp["boxes"]):
            gi = present[k_i]
            patch.set_facecolor([theme.color("down"), theme.color("up")][gi])
            patch.set_alpha(0.75)
        rng = np.random.default_rng(seed + 444)
        for i in present:
            vals = group_vals[i]
            ax.scatter(i + 1 + rng.uniform(-0.08, 0.08, size=len(vals)), vals, s=16,
                       color=[theme.color("down"), theme.color("up")][i], alpha=0.8, linewidths=0)
        ax.set_xticks([i + 1 for i in present])
        ax.set_xticklabels([[f"{ref} (y=0, n={n_neg})", f"{tgt} (y=1, n={n_pos})"][i] for i in present], fontsize=8)
    ax.set_ylabel(f"{best_model} OOF score")
    best_row = metrics_df.iloc[0]
    ax.set_title(f"Best model OOF score distribution: {best_model} (AUC={float(best_row['auc']):.3f})")
    b.save_figure(
        fig, level, "roc_oof_score_distribution",
        title="图：最佳模型 OOF 分值分布",
        caption=f"最高 AUC 模型 {best_model}（AUC={_fmt(float(best_row['auc']), 3)}，AP={_fmt(float(best_row['average_precision']), 3)}）"
                f"在真实 {ref}（y=0，n={n_neg}）与 {tgt}（y=1，n={n_pos}）中的固定折 OOF 分值小提琴+箱线+样本点；小样本探索性。",
        how_to="每个点为一个样本的 CV OOF 预测分值；两组分布分离越明显判别越好，重叠区域代表易混淆样本。",
        method="最佳 AUC 模型的固定折 OOF 分值按真实标签分组绘制小提琴/箱线/散点",
        params={"model": best_model, "auc": float(best_row["auc"]), "n_folds": int(n_splits)},
    )
    fig, ax = plt.subplots(figsize=(max(6.0, min(11.0, 0.18 * len(pair_samples) + 3.0)), 4.0))
    order = np.argsort(best_scores, kind="mergesort")
    vals = best_scores[order]
    cols = [theme.color("up") if y[i] == 1 else theme.color("down") for i in order]
    ax.bar(range(len(vals)), vals, color=cols, alpha=0.85)
    if float(np.min(vals)) < 0 < float(np.max(vals)) or best_model not in ("PLS-DA", "Logistic top5"):
        ax.axhline(0.0, color=theme.color("ink"), lw=0.8, ls="--")
    else:
        ax.axhline(0.5, color=theme.color("ink"), lw=0.8, ls="--", label="0.5 threshold")
        ax.legend(frameon=False, fontsize=8)
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels([str(pair_samples[i]) for i in order], rotation=90, fontsize=6)
    ax.set_ylabel(f"{best_model} OOF score")
    ax.set_title(f"Per-sample OOF scores sorted (color = true group; {ref} vs {tgt})")
    b.save_figure(
        fig, level, "oof_probability_bar",
        title="图：逐样本 OOF 判别分值（个体评估）",
        caption=f"{len(pair_samples)} 个样本按 {best_model} OOF 分值排序（AUC={_fmt(float(best_row['auc']), 3)}）；"
                f"颜色为真实分组（橙={tgt} n={n_pos}，蓝={ref} n={n_neg}）；"
                f"排序后颜色越集中说明个体判别越清晰；小样本探索性。",
        how_to="每根柱为一个样本的 OOF 判别分值，按分值从低到高排序；柱颜色为真实分组，颜色若分成两段说明分开良好，混杂区域为不确定样本。",
        method="最佳模型固定折 OOF 分值排序条形图；按真实标签着色",
        params={"model": best_model, "auc": float(best_row["auc"]), "n_samples": len(pair_samples)},
    )
    mark("roc", True)
    out = {"metrics_df": metrics_df, "models": models, "best_model": best_model,
           "oof_table": oof_table, "folds": folds}
    ctx["artifacts"]["roc"] = out
    return out


# --------------------------------------------------------------------------- personalized summary


def _personalized_summary(ctx: dict[str, Any], b: _Builder, plt: Any,
                          kmeans_info: dict[str, Any] | None,
                          stage_res: dict[str, Any] | None,
                          corr_res: dict[str, Any] | None,
                          module_res: dict[str, Any] | None,
                          roc_res: dict[str, Any] | None) -> None:
    level = LEVEL_ADV
    rows: list[dict[str, Any]] = []

    def add(section: str, metric: str, value: Any, note: str = "") -> None:
        rows.append({"section": section, "metric": metric, "value": value, "note": note})

    processed = ctx["processed"]
    add("input", "n_features_processed", int(processed.shape[0]), ctx["processed_source"])
    add("input", "n_bio_samples", int(len(ctx["bio_samples"])), "")
    add("input", "n_qc_samples", int(len(ctx["qc_samples"])), "")
    add("input", "groups", ";".join(f"{g}:n{int((ctx['bio_groups'] == g).sum())}" for g in ctx["group_levels"]), "")
    add("input", "reference", str(ctx["reference"] or ""), "")
    add("input", "target", str(ctx["target"] or ""), "")
    diff_df = ctx["artifacts"].get("differential")
    if isinstance(diff_df, pd.DataFrame) and len(diff_df):
        sig = diff_df[diff_df["significant"]]
        add("differential", "n_significant", int(len(sig)), f"BH q<{ctx['alpha']:g}")
        add("differential", "n_up", int((sig["log2FC"] > 0).sum()), "")
        add("differential", "n_down", int((sig["log2FC"] < 0).sum()), "")
        top = diff_df.sort_values(["qvalue", "pvalue", "feature_id"], kind="mergesort").iloc[0]
        add("differential", "top_feature", str(top["feature_id"]),
            f"log2FC={_fmt(top['log2FC'])}, q={_fmt(top['qvalue'], 4)}, VIP_pls={_fmt(top['vip_plsda'])}, VIP_opls={_fmt(top['vip_oplsda'])}")
    else:
        add("differential", "status", "NOT_APPLICABLE", "no two-group differential model")
    pls = ctx["artifacts"].get("plsda")
    if pls and pls.get("ok"):
        add("multivariate", "plsda_balanced_accuracy", _fmt(pls["balanced_accuracy_mean"]), f"folds={pls['cv_folds_n']}, repeats={pls['cv_repeats']}")
        add("multivariate", "plsda_cv_q2", _fmt(pls["cv_q2"]), f"R2Y={_fmt(pls['r2y'])}, p_perm_q2={_fmt(pls['p_perm_q2'])}")
    else:
        add("multivariate", "plsda_status", "NOT_APPLICABLE", ctx["pair_reason"])
    opls = ctx["artifacts"].get("oplsda")
    if opls and opls.get("ok"):
        add("multivariate", "oplsda_r2y", _fmt(opls["r2y"]), f"n_orthogonal={opls['n_ortho']}")
        add("multivariate", "oplsda_cv_q2", _fmt(opls["cv_q2"]), f"p_perm_q2={_fmt(opls['p_perm_q2'])}")
        add("multivariate", "oplsda_balanced_accuracy", _fmt(opls["balanced_accuracy_mean"]), "")
    else:
        add("multivariate", "oplsda_status", "NOT_APPLICABLE", str(pls.get("reason", "") if isinstance(pls, dict) else "not available"))
    if roc_res is not None:
        for _, r in roc_res["metrics_df"].iterrows():
            add("roc", f"auc_{_safe_token(r['model'], 24)}", _fmt(r["auc"]),
                f"95%CI {_fmt(r['auc_ci_low'])}-{_fmt(r['auc_ci_high'])}, AP={_fmt(r['average_precision'])}, exploratory small-sample OOF")
        add("roc", "best_model", str(roc_res["best_model"]), "")
    else:
        add("roc", "status", "NOT_APPLICABLE", ctx["pair_reason"])
    if kmeans_info is not None:
        add("kmeans", "profile_mode", str(kmeans_info["profile"]["mode"]), str(kmeans_info["profile"].get("note", "")))
        add("kmeans", "selected_k", int(kmeans_info["selected_k"]), f"silhouette={_fmt(kmeans_info['silhouette'])}")
    else:
        add("kmeans", "status", "NOT_APPLICABLE", "fewer than 3 metabolites or profile axes")
    if isinstance(stage_res, dict):
        add("stage_specific", "analysis_mode", str(stage_res.get("mode", "")),
            "real stage metadata" if stage_res.get("mode") == "stage_metadata" else "EXPLORATORY_NO_STAGE_METADATA")
        sdf = stage_res.get("df")
        if isinstance(sdf, pd.DataFrame) and len(sdf):
            if stage_res.get("mode") == "stage_metadata":
                add("stage_specific", "n_significant", int(sdf["significant"].sum()), f"ANOVA BH q<{ctx['alpha']:g}")
            add("stage_specific", "top_feature", str(sdf.iloc[0]["feature_id"]), f"specificity={_fmt(sdf.iloc[0].get('specificity_score', sdf.iloc[0].get('specificity_z')))}")
    else:
        add("stage_specific", "status", "NOT_APPLICABLE", "no stage metadata and no KMeans clusters")
    mods = module_res if isinstance(module_res, dict) else None
    if mods:
        add("coexpression_modules", "n_modules", int(len(mods["module_names"])), "WGCNA-style metabolite co-expression modules (not R WGCNA soft-thresholding)")
        add("coexpression_modules", "module_sizes", ";".join(f"{m}:n{int((mods['members_df']['module'] == m).sum())}" for m in mods["module_names"]), "")
        if mods.get("trait_df") is not None and len(mods["trait_df"]):
            top_t = mods["trait_df"].sort_values(["abs_r", "qvalue"], ascending=[False, True], kind="mergesort").iloc[0]
            add("coexpression_modules", "top_module_trait", f"{top_t['module']}~{top_t['trait']}",
                f"r={_fmt(top_t['pearson_r'])}, q={_fmt(top_t['qvalue'], 4)}")
    else:
        add("coexpression_modules", "status", "NOT_APPLICABLE", "fewer than 3 metabolites/samples")
    assoc = ctx["artifacts"].get("metadata_association")
    if isinstance(assoc, pd.DataFrame) and len(assoc) and "qvalue" in assoc.columns:
        add("metadata_association", "n_significant", int(assoc["significant"].sum()), f"tests={len(assoc)}")
    else:
        add("metadata_association", "status", "NOT_APPLICABLE", "no variable metadata columns")
    add("annotation", "status", "AVAILABLE" if ctx["annotation"].get("available") else "NOT_APPLICABLE",
        ctx["annotation"].get("source", ""))
    add("pathways", "status", "AVAILABLE" if ctx["pathways"] is not None else "NOT_APPLICABLE", ctx["pathway_source"])
    add("kegg_network", "status", "DISABLED_LICENSING", "KEGG maps require commercial licensing; not generated by default")
    add("outliers", "n_outlier_samples", int(ctx["artifacts"].get("n_outliers", 0)), "PCA Mahalanobis chi2 0.975")
    add("qc", "n_qc_samples", int(len(ctx["qc_samples"])), "QC evaluation available" if len(ctx["qc_samples"]) >= 2 else "QC sample evaluation NOT_APPLICABLE")
    add("injection", "status", "AVAILABLE" if ctx["qc_summary"].get("injection_order_used") else "NOT_APPLICABLE",
        f"column={ctx['inj_col'] or ''}")
    add("roc", "note", "small sample exploratory CV-OOF", "not an external validation cohort")
    add("modules", "method_note", "hierarchical 1-Pearson average linkage + PC1 eigengene", "no WGCNA soft thresholding; honest naming 'metabolite co-expression modules'")
    summary_df = pd.DataFrame(rows)
    b.write_table(
        summary_df, level, "personalized_summary",
        title="个性化/评估总结",
        caption=f"汇总 {len(rows)} 项关键结果：差异显著 {int(diff_df['significant'].sum()) if isinstance(diff_df, pd.DataFrame) and 'significant' in diff_df else 0} 个"
                + (f"，PLS-DA 平衡准确率 {_fmt(pls['balanced_accuracy_mean'])}" if pls and pls.get("ok") else "")
                + (f"，OPLS-DA Q²={_fmt(opls['cv_q2'])}" if opls and opls.get("ok") else "")
                + (f"，最佳 ROC 模型 {roc_res['best_model']} AUC={_fmt(float(roc_res['metrics_df'].iloc[0]['auc']), 3)}" if roc_res is not None and len(roc_res["metrics_df"]) else "")
                + "；含探索性/小样本及缺失输入 NOT_APPLICABLE 标注。",
    )


# --------------------------------------------------------------------------- 5.Enrichment/deep


def _level_enrichment(ctx: dict[str, Any], b: _Builder, plt: Any) -> dict[str, Any]:
    level = LEVEL_ENRICH
    alpha = float(ctx["alpha"])
    seed = int(ctx["seed"])
    mark = ctx["_mark"]
    pathways: pd.DataFrame | None = ctx["pathways"]
    diff_df = ctx["artifacts"].get("differential")
    features = list(ctx["processed"].index)
    enrichment_results: dict[str, Any] = {"pathway": None, "gsea": None}
    kegg_df = pd.DataFrame([{
        "status": "DISABLED_LICENSING_RISK",
        "reason": "KEGG pathway regulatory/network maps require commercial licensing; not generated by default",
        "generated": False,
        "action": "Use user-provided pathway annotations or a licensed pathway map; KEGG network generation is intentionally off.",
    }])
    b.write_table(kegg_df, level, "kegg_network_status",
                  title="KEGG 调控网络状态",
                  caption="KEGG 调控网络图默认关闭（KEGG 商业授权限制），不生成任何 KEGG 网络图；仅保留状态说明。")
    mark("kegg_network", False, "KEGG 商业授权限制；默认不生成（DISABLED_LICENSING_RISK）", status="DISABLED_LICENSING_RISK")
    if pathways is None:
        reason = f"未提供 --pathways 文件（{ctx['pathway_source']}）；通路富集与 GSEA NOT_APPLICABLE"
        for tname, ttitle in (("pathway_enrichment", "通路富集"), ("gsea_results", "GSEA 结果"),
                              ("gsea_running_scores", "GSEA running 分数")):
            b.write_table(_status_table("NOT_APPLICABLE", reason,
                                        required_columns="feature_id, pathway_id, pathway_name"),
                          level, tname, title=ttitle,
                          caption=f"通路富集/GSEA NOT_APPLICABLE：{reason}；需要列 feature_id, pathway_id, pathway_name。")
        b.write_table(pd.DataFrame([
            {"analysis": "pathway_enrichment", "status": "NOT_APPLICABLE", "reason": reason, "n_results": 0, "figures": 0},
            {"analysis": "gsea", "status": "NOT_APPLICABLE", "reason": reason, "n_results": 0, "figures": 0},
            {"analysis": "kegg_network", "status": "DISABLED_LICENSING_RISK",
             "reason": "KEGG commercial licensing; disabled by default", "n_results": 0, "figures": 0},
        ]), level, "enrichment_status", title="富集分析状态",
            caption="无通路文件：通路富集/GSEA = NOT_APPLICABLE；KEGG 网络 = DISABLED_LICENSING_RISK（商业授权）；未生成虚假富集图。")
        mark("pathway_enrichment", False, reason)
        mark("gsea", False, reason)
        ctx["artifacts"]["enrichment"] = enrichment_results
        return {"figures": len(b.figures), "tables": len(b.tables)}

    linear = ctx["linear"]
    if not ctx["pair_ready"] or linear is None or diff_df is None or len(diff_df) == 0:
        reason = ctx["pair_reason"] or "差异结果不可用，无法进行通路富集/GSEA；NOT_APPLICABLE"
        for tname, ttitle in (("pathway_enrichment", "通路富集"), ("gsea_results", "GSEA 结果"),
                              ("gsea_running_scores", "GSEA running 分数")):
            b.write_table(_status_table("NOT_APPLICABLE", reason), level, tname, title=ttitle,
                          caption="富集分析 NOT_APPLICABLE：" + reason)
        b.write_table(pd.DataFrame([
            {"analysis": "pathway_enrichment", "status": "NOT_APPLICABLE", "reason": reason, "n_results": 0, "figures": 0},
            {"analysis": "gsea", "status": "NOT_APPLICABLE", "reason": reason, "n_results": 0, "figures": 0},
            {"analysis": "kegg_network", "status": "DISABLED_LICENSING_RISK",
             "reason": "KEGG commercial licensing; disabled by default", "n_results": 0, "figures": 0},
        ]), level, "enrichment_status", title="富集分析状态", caption="无两组差异结果，富集 NOT_APPLICABLE。")
        mark("pathway_enrichment", False, reason)
        mark("gsea", False, reason)
        ctx["artifacts"]["enrichment"] = enrichment_results
        return {"figures": len(b.figures), "tables": len(b.tables)}

    # pathway hypergeometric using existing omicsflow.metabolomics.pathway_enrichment
    enrich_df = None
    try:
        linear_in = diff_df[["feature_id", "log2FC", "pvalue", "qvalue", "significant"]].copy()
        enrich_df, enrich_info = pathway_enrichment(linear_in, pathways, alpha)
        need_cols = {"pathway_id", "pathway_name", "n_pathway_features", "n_significant_in_pathway",
                     "pvalue", "qvalue", "significant"}
        if not need_cols.issubset(set(enrich_df.columns)):
            enrich_df = None
    except Exception:  # noqa: BLE001
        enrich_df = None
    if enrich_df is None or len(enrich_df) == 0:
        # local hypergeometric mirror (same formula) if existing helper produced nothing
        from scipy.stats import hypergeom
        universe = set(features)
        sig = set(diff_df.loc[diff_df["significant"], "feature_id"].astype(str))
        N, n = len(universe), len(sig)
        rows = []
        for (pid, pname), group in pathways.groupby(["pathway_id", "pathway_name"], sort=True):
            members = set(group["feature_id"].astype(str)) & universe
            M = len(members)
            if M == 0:
                continue
            k = len(members & sig)
            pv = float(hypergeom.sf(k - 1, N, M, n)) if n > 0 else 1.0
            rows.append({"pathway_id": str(pid), "pathway_name": str(pname), "n_pathway_features": int(M),
                         "n_significant_in_pathway": int(k), "pvalue": pv,
                         "overlap_features": ";".join(sorted(members & sig))})
        if rows:
            enrich_df = pd.DataFrame(rows)
            enrich_df["qvalue"] = _bh(enrich_df["pvalue"].to_numpy(dtype=float))
            enrich_df["significant"] = enrich_df["qvalue"] < alpha
            enrich_df = enrich_df.sort_values(["qvalue", "pvalue", "pathway_id"], kind="mergesort").reset_index(drop=True)
        else:
            enrich_df = _status_table("NOT_APPLICABLE", "通路文件中的 feature 与当前代谢物 universe 无交集",
                                      required_columns="feature_id, pathway_id, pathway_name")
    if "status" in enrich_df.columns and "pathway_id" not in enrich_df.columns:
        b.write_table(enrich_df, level, "pathway_enrichment", title="通路富集结果",
                      caption="通路文件与代谢物无交集，通路富集 NOT_APPLICABLE。")
        mark("pathway_enrichment", False, "通路与代谢物无交集")
    else:
        enrich_df = enrich_df.copy()
        enrich_df["gene_ratio"] = enrich_df["n_significant_in_pathway"] / enrich_df["n_pathway_features"].replace(0, np.nan)
        enrich_df["fold_enrichment"] = enrich_df["gene_ratio"] / max(len(set(diff_df.loc[diff_df["significant"], "feature_id"].astype(str))) / max(len(features), 1), 1e-12)
        b.write_table(
            enrich_df, level, "pathway_enrichment",
            title="通路超几何富集结果",
            caption=f"{len(enrich_df)} 个通路、universe={len(features)} 个代谢物、显著代谢物 {int(diff_df['significant'].sum())} 个"
                    f"（BH q<{alpha:g}）；通路显著 {int(enrich_df['significant'].sum())} 个；"
                    f"最小 p={_fmt(enrich_df['pvalue'].min(), 4)}，最小 q={_fmt(enrich_df['qvalue'].min(), 4)}。",
        )
        mark("pathway_enrichment", True)
        # pathway figures
        top_pw = enrich_df.head(min(15, len(enrich_df)))
        fig, ax = plt.subplots(figsize=(6.4, max(3.4, 0.34 * len(top_pw) + 1.4)))
        neglogq = -np.log10(np.clip(top_pw["qvalue"].to_numpy(dtype=float), 1e-300, 1.0))
        cols_pw = [theme.color("accent") if bool(s) else theme.categorical(0) for s in top_pw["significant"]]
        ax.barh(range(len(top_pw)), neglogq[::-1], color=cols_pw[::-1], alpha=0.9)
        ax.axvline(-math.log10(max(alpha, 1e-300)), color=theme.color("ink"), lw=0.9, ls="--", label=f"q={alpha:g}")
        ax.set_yticks(range(len(top_pw)))
        ax.set_yticklabels(top_pw["pathway_name"].astype(str)[::-1], fontsize=7)
        ax.set_xlabel("-log10(BH q-value)")
        ax.set_title(f"Pathway enrichment (top {len(top_pw)}, hypergeometric + BH)")
        ax.legend(frameon=False, fontsize=8)
        b.save_figure(
            fig, level, "pathway_enrichment_bar",
            title="图：通路富集条形图（-log10 q）",
            caption=f"超几何富集前 {len(top_pw)} 个通路（共 {len(enrich_df)} 个）；显著通路 "
                    f"{int(enrich_df['significant'].sum())} 个（q<{alpha:g}，虚线）；"
                    f"最显著通路 {enrich_df['pathway_name'].iloc[0]} q={_fmt(enrich_df['qvalue'].iloc[0], 4)}，"
                    f"含显著代谢物 {int(enrich_df['n_significant_in_pathway'].iloc[0])}/{int(enrich_df['n_pathway_features'].iloc[0])} 个。",
            how_to="纵轴为通路名称，横轴为 -log10(q)；柱越靠右富集越显著，虚线为 q 阈值，朱红表示显著通路。",
            method="scipy hypergeom.sf(k-1, N, M, n) 超几何检验；BH 校正；输入为差异代谢物显著集合",
            params={"n_pathways": int(len(enrich_df)), "n_significant_features": int(diff_df["significant"].sum()),
                    "alpha": alpha},
        )
        fig, ax = plt.subplots(figsize=(6.2, max(3.4, 0.34 * len(top_pw) + 1.4)))
        sizes = 24 + 18 * top_pw["n_significant_in_pathway"].astype(float)
        sc = ax.scatter(top_pw["gene_ratio"], range(len(top_pw)), s=sizes,
                        c=-np.log10(np.clip(top_pw["qvalue"].to_numpy(dtype=float), 1e-300, 1.0)),
                        cmap=plt.get_cmap(theme.continuous_cmap()), edgecolors=theme.color("spine"), linewidths=0.4)
        ax.set_yticks(range(len(top_pw)))
        ax.set_yticklabels(top_pw["pathway_name"].astype(str), fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel("Gene ratio (n significant in pathway / n pathway features)")
        ax.set_title(f"Pathway enrichment bubble plot (top {len(top_pw)})")
        fig.colorbar(sc, ax=ax, shrink=0.75, label="-log10(BH q)")
        b.save_figure(
            fig, level, "pathway_enrichment_bubble",
            title="图：通路富集气泡图",
            caption=f"前 {len(top_pw)} 个通路的 gene ratio 与显著性：气泡大小∝通路中显著代谢物数，颜色∝-log10(q)；"
                    f"最大 gene ratio={_fmt(float(top_pw['gene_ratio'].max()))}；显著通路 {int(enrich_df['significant'].sum())} 个。",
            how_to="横轴为显著代谢物占通路成员比例，纵轴为通路；气泡越大命中显著代谢物越多、颜色越亮越显著。",
            method="超几何富集结果：gene_ratio、n_significant_in_pathway、-log10(q)",
            params={"n_pathways_shown": int(len(top_pw)), "alpha": alpha},
        )
        # pathway-feature membership heatmap
        pw_members = {}
        for pid, group in pathways.groupby("pathway_id", sort=True):
            members = sorted(set(group["feature_id"].astype(str)) & set(features))
            if members:
                pw_members[str(group["pathway_name"].iloc[0])] = members
        if pw_members:
            union_feats = sorted({f for ms in pw_members.values() for f in ms},
                                 key=lambda f: (-abs(float(diff_df.loc[diff_df["feature_id"] == f, "log2FC"].iloc[0]))
                                                if (diff_df["feature_id"] == f).any() else 0.0, f))[:min(60, len(set(f for ms in pw_members.values() for f in ms)))]
            pw_names = sorted(pw_members.keys(), key=_natural_key)[:min(12, len(pw_members))]
            mat = np.zeros((len(pw_names), len(union_feats)), dtype=float)
            lfc_map = dict(zip(diff_df["feature_id"].astype(str), diff_df["log2FC"].astype(float)))
            for pi, pn in enumerate(pw_names):
                for fi, feat in enumerate(union_feats):
                    if feat in pw_members[pn]:
                        mat[pi, fi] = float(lfc_map.get(feat, 0.0))
            vmax = max(float(np.max(np.abs(mat))), 0.5)
            fig, ax = plt.subplots(figsize=(max(6.0, min(12.0, 0.18 * len(union_feats) + 2.8)),
                                              max(3.2, 0.35 * len(pw_names) + 1.6)))
            im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax, interpolation="nearest")
            ax.set_xticks(range(len(union_feats)))
            ax.set_xticklabels(union_feats, rotation=90, fontsize=5.2)
            ax.set_yticks(range(len(pw_names)))
            ax.set_yticklabels(pw_names, fontsize=7)
            ax.set_title("Pathway-metabolite membership (color = log2FC of member features)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="log2FC (0 = not in pathway)")
            b.save_figure(
                fig, level, "pathway_feature_map",
                title="图：通路-代谢物成员关系热图",
                caption=f"前 {len(pw_names)} 个通路 × {len(union_feats)} 个成员代谢物（按 |log2FC| 取前）；"
                        f"格颜色为成员代谢物的 log2FC（{ctx['target']}/{ctx['reference']}），0/浅色表示不在该通路；"
                        f"通路来自用户提供文件。",
                how_to="每行为一个通路、每列为一个代谢物；有色格表示该代谢物属于该通路且颜色给出其 log2FC 方向与大小，空白为不属于。",
                method="paths file feature-pathway 映射 + 差异 log2FC 着色",
                params={"n_pathways_shown": len(pw_names), "n_features_shown": len(union_feats)},
            )
    # GSEA
    gsea_df, running_df = _run_gsea(ctx, pathways, diff_df, features, alpha, seed)
    if gsea_df is None or (isinstance(gsea_df, pd.DataFrame) and "status" in gsea_df.columns):
        gsea_out = gsea_df if isinstance(gsea_df, pd.DataFrame) else _status_table("NOT_APPLICABLE", "GSEA 无法运行")
        b.write_table(gsea_out, level, "gsea_results", title="GSEA 结果", caption="GSEA 不适用或通路集合不足。")
        b.write_table(running_df if isinstance(running_df, pd.DataFrame) and len(running_df) else
                      _status_table("NOT_APPLICABLE", "无 running score 数据"),
                      level, "gsea_running_scores", title="GSEA running 分数", caption="GSEA 不适用。")
        mark("gsea", False, "通路集合与 universe 交集不足或差异排序不可用")
    else:
        b.write_table(
            gsea_df, level, "gsea_results",
            title="GSEA（pre-ranked，按 t 统计排序）结果",
            caption=f"{len(gsea_df)} 个通路（成员数≥2 且 <universe）在 {len(features)} 个代谢物按 t 统计排序上的加权 GSEA；"
                    f"{N_GSEA_PERMUTATIONS} 次基因集置换；BH q<{alpha:g} 显著 {int(gsea_df['significant'].sum())} 个；"
                    f"NES 范围 {_fmt(float(gsea_df['nes'].min()))}–{_fmt(float(gsea_df['nes'].max()))}；"
                    f"正向富集 {int((gsea_df['direction'] == 'enriched_up').sum())}，负向富集 {int((gsea_df['direction'] == 'enriched_down').sum())}。",
        )
        b.write_table(
            running_df, level, "gsea_running_scores",
            title="GSEA running enrichment 分数表",
            caption=f"按 p 值取前 {running_df['pathway_id'].nunique() if len(running_df) else 0} 个通路的 running enrichment 曲线数据"
                    f"（{len(running_df)} 行），用于 gsea_running_plot 与复现。",
        )
        mark("gsea", True)
        top_g = gsea_df.head(min(2, len(gsea_df)))
        fig, axes = plt.subplots(len(top_g), 1, figsize=(6.4, 2.9 * len(top_g) + 0.9), squeeze=False)
        for gi, (_, row) in enumerate(top_g.iterrows()):
            ax = axes[gi, 0]
            sub_run = running_df[running_df["pathway_id"].astype(str) == str(row["pathway_id"])].sort_values("rank_position")
            if len(sub_run):
                ax.plot(sub_run["rank_position"], sub_run["running_es"], color=theme.categorical(0), lw=1.4)
                ax.fill_between(sub_run["rank_position"], 0, sub_run["running_es"], color=theme.categorical(0), alpha=0.18)
                hit_pos = sub_run.loc[sub_run["hit"] == 1, "rank_position"].to_numpy(dtype=float)
                ymin = float(sub_run["running_es"].min())
                for hp in hit_pos:
                    ax.plot([hp, hp], [ymin, ymin - 0.06 * max(1.0, abs(ymin))], color=theme.color("accent"), lw=0.7, alpha=0.8)
            ax.axhline(0, color=theme.color("muted"), lw=0.7, ls="--")
            ax.set_ylabel("Running ES")
            ax.set_title(f"{row['pathway_name']} (NES={_fmt(row['nes'], 2)}, p={_fmt(row['pvalue'], 3)}, q={_fmt(row['qvalue'], 3)})",
                         fontsize=8.5)
            if gi == len(top_g) - 1:
                ax.set_xlabel("Rank position (metabolites ordered by t statistic, high → low)")
        b.save_figure(
            fig, level, "gsea_running_plot",
            title="图：GSEA running enrichment 曲线",
            caption=f"按 p 值取前 {len(top_g)} 个通路的 running enrichment 曲线（{N_GSEA_PERMUTATIONS} 次基因集置换）；"
                    + "；".join(f"{r['pathway_name']} NES={_fmt(r['nes'])} p={_fmt(r['pvalue'], 3)}" for _, r in top_g.iterrows())
                    + f"；显著 q<{alpha:g} 通路共 {int(gsea_df['significant'].sum())} 个。",
            how_to="横轴为按 t 统计从高到低排序的代谢物位置，纵轴为 running enrichment score；曲线峰值偏离 0 越大表示该通路成员集中在排序顶部（正）或底部（负），下方竖线为成员命中位置。",
            method="预排序加权 GSEA（权重=|t|）：hit 累加/ miss 累减；200 次基因集标签置换计算 NES、p 与 BH q",
            params={"n_permutations": N_GSEA_PERMUTATIONS, "alpha": alpha,
                    "rank_metric": "t_statistic", "top_pathways_shown": int(len(top_g))},
        )
        fig, ax = plt.subplots(figsize=(6.2, max(3.4, 0.32 * len(gsea_df.head(min(15, len(gsea_df)))) + 1.4)))
        topg = gsea_df.head(min(15, len(gsea_df))).copy()
        vals_nes = topg["nes"].to_numpy(dtype=float)
        cols_g = [theme.color("up") if v >= 0 else theme.color("down") for v in vals_nes][::-1]
        ax.barh(range(len(topg)), vals_nes[::-1], color=cols_g, alpha=0.9)
        ax.axvline(0, color=theme.color("ink"), lw=0.8)
        for i, (q, nes) in enumerate(zip(topg["qvalue"].to_numpy(dtype=float)[::-1], vals_nes[::-1])):
            ax.text(nes + (0.05 if nes >= 0 else -0.05), i, f"q={_fmt(q, 2)}", va="center",
                    ha="left" if nes >= 0 else "right", fontsize=6.5)
        ax.set_yticks(range(len(topg)))
        ax.set_yticklabels(topg["pathway_name"].astype(str)[::-1], fontsize=7)
        ax.set_xlabel("Normalized enrichment score (NES)")
        ax.set_title(f"GSEA NES (top {len(topg)} by p; up orange / down blue)")
        b.save_figure(
            fig, level, "gsea_nes_bar",
            title="图：GSEA NES 条形图",
            caption=f"按 p 值取前 {len(topg)} 个通路的 NES（正向富集橙/负向蓝）；"
                    f"NES 范围 {_fmt(float(gsea_df['nes'].min()))}–{_fmt(float(gsea_df['nes'].max()))}，"
                    f"显著 q<{alpha:g} 共 {int(gsea_df['significant'].sum())} 个。",
            how_to="横轴为 NES（正值=成员集中在高排序端，负值=集中在低排序端），柱标签为 BH q 值；柱越长富集方向越强。",
            method="预排序 GSEA（|t| 权重），200 次置换归一化 NES，BH q",
            params={"n_pathways_shown": int(len(topg)), "alpha": alpha},
        )
        fig, ax = plt.subplots(figsize=(5.8, 4.4))
        sc = ax.scatter(gsea_df["set_size"], gsea_df["nes"], s=24 + 30 * (-np.log10(np.clip(gsea_df["qvalue"].to_numpy(dtype=float), 1e-300, 1.0))),
                        c=gsea_df["nes"], cmap=plt.get_cmap(theme.diverging_cmap()), vmin=-max(abs(float(gsea_df["nes"].min())), abs(float(gsea_df["nes"].max())), 0.1),
                        vmax=max(abs(float(gsea_df["nes"].min())), abs(float(gsea_df["nes"].max())), 0.1),
                        edgecolors=theme.color("spine"), linewidths=0.4)
        ax.axhline(0, color=theme.color("muted"), lw=0.7, ls="--")
        ax.set_xlabel("Pathway set size (metabolites)")
        ax.set_ylabel("NES")
        ax.set_title(f"GSEA overview ({len(gsea_df)} pathways, {N_GSEA_PERMUTATIONS} permutations)")
        fig.colorbar(sc, ax=ax, shrink=0.75, label="NES")
        b.save_figure(
            fig, level, "gsea_bubble",
            title="图：GSEA 通路气泡总览",
            caption=f"{len(gsea_df)} 个通路的 set size 与 NES；气泡大小∝-log10(q)，颜色为 NES 方向；"
                    f"{N_GSEA_PERMUTATIONS} 次基因集置换；显著通路 {int(gsea_df['significant'].sum())} 个。",
            how_to="横轴为通路包含的代谢物数量，纵轴为 NES；气泡越大越显著，正值偏上为正向富集、负值偏下为负向富集。",
            method="预排序 GSEA（按 t 统计，|t| 权重，200 次置换）",
            params={"n_pathways": int(len(gsea_df)), "n_permutations": N_GSEA_PERMUTATIONS},
        )
    # status table
    pw_status = "AVAILABLE" if ctx["analyses"].get("pathway_enrichment") == "AVAILABLE" else "NOT_APPLICABLE"
    gs_status = "AVAILABLE" if ctx["analyses"].get("gsea") == "AVAILABLE" else "NOT_APPLICABLE"
    b.write_table(pd.DataFrame([
        {"analysis": "pathway_enrichment", "status": pw_status, "reason": ctx["pathway_source"],
         "n_results": int(len(enrich_df)) if ("pathway_id" in enrich_df.columns) else 0,
         "figures": 3 if pw_status == "AVAILABLE" else 0},
        {"analysis": "gsea", "status": gs_status, "reason": "rank metric=t_statistic; pathway set permutations",
         "n_results": int(len(gsea_df)) if (isinstance(gsea_df, pd.DataFrame) and "nes" in gsea_df.columns) else 0,
         "figures": 3 if gs_status == "AVAILABLE" else 0},
        {"analysis": "kegg_network", "status": "DISABLED_LICENSING_RISK",
         "reason": "KEGG commercial licensing; disabled by default", "n_results": 0, "figures": 0},
    ]), level, "enrichment_status", title="富集分析状态汇总",
        caption=f"通路富集={pw_status}，GSEA={gs_status}，KEGG 网络=DISABLED_LICENSING_RISK；"
                f"通路来源 {ctx['pathway_source']}。")
    enrichment_results = {"pathway": enrich_df, "gsea": gsea_df, "gsea_running": running_df}
    ctx["artifacts"]["enrichment"] = enrichment_results
    return {"figures": len(b.figures), "tables": len(b.tables)}


def _run_gsea(ctx: dict[str, Any], pathways: pd.DataFrame, diff_df: pd.DataFrame,
              features: list[str], alpha: float, seed: int) -> tuple[pd.DataFrame | None, pd.DataFrame | None]:
    try:
        rank_df = diff_df[["feature_id", "t_statistic", "log2FC", "pvalue", "qvalue"]].copy()
        rank_df["feature_id"] = rank_df["feature_id"].astype(str)
        rank_df["rank_stat"] = pd.to_numeric(rank_df["t_statistic"], errors="coerce")
        if rank_df["rank_stat"].notna().sum() < 2 or float(rank_df["rank_stat"].abs().sum()) < 1e-12:
            rank_df["rank_stat"] = pd.to_numeric(rank_df["log2FC"], errors="coerce")
        if rank_df["rank_stat"].notna().sum() < 2 or float(rank_df["rank_stat"].abs().sum()) < 1e-12:
            sign = np.sign(pd.to_numeric(rank_df["log2FC"], errors="coerce").fillna(0.0))
            rank_df["rank_stat"] = sign * (-np.log10(np.clip(rank_df["qvalue"].astype(float).fillna(1.0), 1e-300, 1.0)))
        rank_df["rank_stat"] = rank_df["rank_stat"].fillna(0.0).astype(float)
        rank_df = rank_df.sort_values(["rank_stat", "feature_id"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
        n = len(rank_df)
        if n < 4:
            return _status_table("NOT_APPLICABLE", "universe 代谢物 <4，GSEA 不适用"), None
        stats = rank_df["rank_stat"].to_numpy(dtype=float)
        feat_order = rank_df["feature_id"].astype(str).tolist()
        feat_idx = {f: i for i, f in enumerate(feat_order)}
        universe = set(feat_order)
        pw_sets = []
        for (pid, pname), group in pathways.groupby(["pathway_id", "pathway_name"], sort=True):
            members = sorted(set(group["feature_id"].astype(str)) & universe, key=lambda f: feat_idx[f])
            if 2 <= len(members) <= n - 1:
                pw_sets.append((str(pid), str(pname), members))
        if not pw_sets:
            return _status_table("NOT_APPLICABLE", "通路交集成员数不足（需 2 ≤ 成员数 ≤ universe-1）"), None
        rng = np.random.default_rng(seed + 9101)
        abs_stats = np.abs(stats)
        if float(abs_stats.sum()) <= 1e-12:
            abs_stats = np.ones(n, dtype=float)
        n_perm = N_GSEA_PERMUTATIONS

        def _es_from_hits(hit_mask: np.ndarray) -> tuple[float, int]:
            k = int(hit_mask.sum())
            if k == 0 or k >= n:
                return 0.0, 0
            hit_w = abs_stats * hit_mask
            sum_hit = float(hit_w.sum())
            if sum_hit <= 1e-12:
                hit_w = hit_mask.astype(float)
                sum_hit = float(hit_w.sum())
            miss = (~hit_mask).astype(float)
            sum_miss = float(miss.sum())
            run = np.cumsum(hit_w) / sum_hit - np.cumsum(miss) / sum_miss
            max_i = int(np.argmax(run))
            min_i = int(np.argmin(run))
            if float(run[max_i]) >= -float(run[min_i]):
                return float(run[max_i]), max_i
            return float(run[min_i]), min_i

        rows = []
        for pid, pname, members in pw_sets:
            hit = np.zeros(n, dtype=bool)
            for m in members:
                hit[feat_idx[m]] = True
            es, peak = _es_from_hits(hit)
            null = np.empty(n_perm, dtype=float)
            k_hits = len(members)
            for pi in range(n_perm):
                perm_hit = np.zeros(n, dtype=bool)
                perm_hit[rng.choice(n, size=k_hits, replace=False)] = True
                null[pi], _ = _es_from_hits(perm_hit)
            if es >= 0:
                pval = float((1 + int(np.sum(null >= es - 1e-12))) / (n_perm + 1))
                pos = null[null > 0]
                denom = float(np.mean(pos)) if len(pos) else (float(np.mean(np.abs(null))) if len(null) else 1.0)
                nes = float(es / denom) if denom > 1e-12 else 0.0
                direction = "enriched_up"
                hit_idx = np.where(hit)[0]
                lead = [feat_order[i] for i in hit_idx if i <= peak]
            else:
                pval = float((1 + int(np.sum(null <= es + 1e-12))) / (n_perm + 1))
                neg = null[null < 0]
                denom = float(abs(np.mean(neg))) if len(neg) else (float(np.mean(np.abs(null))) if len(null) else 1.0)
                nes = float(es / denom) if denom > 1e-12 else 0.0
                direction = "enriched_down"
                hit_idx = np.where(hit)[0]
                lead = [feat_order[i] for i in hit_idx if i >= peak]
            rows.append({
                "pathway_id": pid, "pathway_name": pname, "set_size": int(len(members)),
                "es": es, "nes": nes, "pvalue": pval, "direction": direction,
                "leading_edge": ";".join(lead) if lead else ";".join(members[:5]),
                "n_permutations": int(n_perm), "rank_metric": "t_statistic",
            })
        gsea_df = pd.DataFrame(rows)
        if len(gsea_df) == 0:
            return _status_table("NOT_APPLICABLE", "GSEA 无可评估通路"), None
        gsea_df["qvalue"] = _bh(gsea_df["pvalue"].to_numpy(dtype=float))
        gsea_df["significant"] = gsea_df["qvalue"] < alpha
        gsea_df["abs_nes"] = gsea_df["nes"].abs()
        gsea_df = gsea_df.sort_values(["pvalue", "qvalue", "pathway_id"], ascending=[True, True, True], kind="mergesort").reset_index(drop=True)
        # running score table for top 5 pathways by p
        top_ids = gsea_df.head(min(5, len(gsea_df)))["pathway_id"].astype(str).tolist()
        run_rows = []
        for pid in top_ids:
            sub = gsea_df[gsea_df["pathway_id"].astype(str) == pid]
            pname = str(sub["pathway_name"].iloc[0])
            members = next((ms for p, _n, ms in pw_sets if p == pid), [])
            hit = np.zeros(n, dtype=bool)
            for m in members:
                hit[feat_idx[m]] = True
            k = int(hit.sum())
            hit_w = abs_stats * hit
            sum_hit = float(hit_w.sum()) if float(hit_w.sum()) > 1e-12 else float(hit.sum())
            if float((abs_stats * hit).sum()) <= 1e-12:
                hit_w = hit.astype(float)
            run = np.cumsum(hit_w) / max(sum_hit, 1e-12) - np.cumsum((~hit).astype(float)) / max(float((~hit).sum()), 1.0)
            for i in range(n):
                run_rows.append({
                    "pathway_id": pid, "pathway_name": pname, "rank_position": i + 1,
                    "feature_id": feat_order[i], "rank_stat": float(stats[i]),
                    "hit": int(1 if hit[i] else 0), "running_es": float(run[i]),
                })
        running_df = pd.DataFrame(run_rows)
        return gsea_df, running_df
    except Exception:  # noqa: BLE001
        return _status_table("NOT_APPLICABLE", "GSEA 计算异常；降级为 NOT_APPLICABLE"), None


# --------------------------------------------------------------------------- orchestration / manifest / readme


_LEVEL_ANALYSES = {
    LEVEL_QC: ("qc_samples", "injection_drift", "preprocessing"),
    LEVEL_QUANT: ("annotation", "normalization_factors", "quant_summary"),
    LEVEL_DIFF: ("pca", "plsda", "oplsda", "differential"),
    LEVEL_ENRICH: ("pathway_enrichment", "gsea", "kegg_network"),
    LEVEL_ADV: ("kmeans", "stage_specific", "correlation", "metabolite_metadata_association",
                "coexpression_modules", "roc"),
}


def _prepare_output_dirs(package: Path) -> None:
    for lvl in OUTPUT_LEVELS:
        (package / lvl / "figures").mkdir(parents=True, exist_ok=True)
        (package / lvl / "tables").mkdir(parents=True, exist_ok=True)


def _write_readmes(ctx: dict[str, Any] | None, b: _Builder, package: Path) -> None:
    analyses = ctx.get("analyses", {}) if ctx else {}
    na_items = ctx.get("not_applicable", []) if ctx else []
    # dedupe NA entries
    seen = set()
    dedup_na = []
    for item in na_items:
        key = (item.get("analysis"), item.get("status"), item.get("reason"))
        if key in seen:
            continue
        seen.add(key)
        dedup_na.append(item)
    for lvl in OUTPUT_LEVELS:
        lines = [f"{lvl} — deep metabolomics outputs", "=" * 60, ""]
        figs = [f for f in b.figures if str(f["png"]).startswith(lvl + "/")]
        tabs = [t for t in b.tables if str(t["path"]).startswith(lvl + "/")]
        lines.append(f"figures: {len(figs)} distinct stems (PNG+PDF per stem); tables: {len(tabs)}")
        lines.append("")
        for f in figs:
            lines.append(f"Figure: {f['id']}")
            lines.append(f"  title: {f['title']}")
            lines.append(f"  files: {f['png']}, {f['pdf']}")
            lines.append(f"  caption: {f['caption']}")
            lines.append(f"  how_to: {f['how_to']}")
            lines.append(f"  method: {f['method']}")
            lines.append("")
        for t in tabs:
            lines.append(f"Table: {t['id']}")
            lines.append(f"  title: {t['title']}")
            lines.append(f"  file: {t['path']} (rows={t['rows']}, columns={len(t['columns'])})")
            lines.append(f"  caption: {t['caption']}")
            lines.append("")
        level_analyses = _LEVEL_ANALYSES.get(lvl, ())
        if level_analyses:
            lines.append("Analysis status:")
            for name in level_analyses:
                lines.append(f"  - {name}: {analyses.get(name, 'NOT_APPLICABLE')}")
            lines.append("")
        if ctx is not None:
            lines.append("Parameters: " + ", ".join(
                f"{k}={ctx.get(k)}" for k in ("group_col", "reference", "target", "seed", "alpha")))
            lines.append(f"Processed matrix source: {ctx.get('processed_source', 'NA')}")
            lines.append(f"Differential source: {ctx.get('linear_source', 'NA')}")
            lines.append("")
        lines.append("Notes:")
        lines.append("- All figures use the canonical omicsflow_plate theme (warm paper/vermilion, controlled palette); in-figure text is English, captions/methods are Chinese.")
        lines.append("- Figures with 0 values or missing inputs are reported as NOT_APPLICABLE in tables/readme; no fabricated classes, pathways or KEGG maps.")
        lines.append("- PLS-DA/OPLS-DA permutation tests use 200 label permutations; ROC uses fixed-fold OOF scores and is exploratory for small cohorts.")
        lines.append("- WGCNA-style co-expression modules use 1-Pearson hierarchical clustering + PC1 eigengene (not R WGCNA soft-thresholding).")
        _write_text(package / lvl / "readme.txt", "\n".join(lines).strip() + "\n")
        level_na = [item for item in dedup_na if item.get("analysis") in level_analyses]
        if level_na:
            na_lines = [f"{lvl} — NOT_APPLICABLE / degraded analyses", "=" * 60, ""]
            for item in level_na:
                na_lines.append(f"- {item.get('analysis')}: {item.get('status', 'NOT_APPLICABLE')}")
                na_lines.append(f"  reason: {item.get('reason', '')}")
            _write_text(package / lvl / "NOT_APPLICABLE.txt", "\n".join(na_lines) + "\n")
        elif (package / lvl / "NOT_APPLICABLE.txt").exists():
            try:
                (package / lvl / "NOT_APPLICABLE.txt").unlink()
            except OSError:
                pass


def _level_files(package: Path) -> dict[str, int]:
    counts = {}
    for lvl in OUTPUT_LEVELS:
        root = package / lvl
        counts[lvl] = sum(1 for p in root.rglob("*") if p.is_file()) if root.exists() else 0
    return counts


def _minimal_failure_manifest(package: Path, reason: str, *, table: Path | None = None,
                              observations: Path | None = None) -> dict[str, Any]:
    b = _Builder(package, None)
    ctx = {"analyses": {}, "not_applicable": [], "processed_source": "not_processed",
           "linear_source": "not_computed", "group_col": None, "reference": None, "target": None,
           "seed": SEED_DEFAULT, "alpha": ALPHA_DEFAULT}
    for name in ("qc_samples", "injection_drift", "preprocessing", "annotation", "pca", "plsda",
                 "oplsda", "differential", "kmeans", "stage_specific", "correlation",
                 "metabolite_metadata_association", "coexpression_modules", "roc",
                 "pathway_enrichment", "gsea", "kegg_network"):
        ctx["analyses"][name] = "NOT_APPLICABLE"
    ctx["not_applicable"].append({"analysis": "all", "status": "NOT_APPLICABLE", "reason": reason})
    _prepare_output_dirs(package)
    _write_readmes(ctx, b, package)
    manifest_rel = MANIFEST_REL.as_posix()
    summary = {
        "schema": SCHEMA, "family": FAMILY, "status": "NOT_APPLICABLE", "reason": reason,
        "n_figures": 0, "n_tables": 0,
        "counts": {"figures": 0, "tables": 0, "files": sum(_level_files(package).values()) + 1},
        "levels": {lvl: {"figures": 0, "tables": 0, "files": _level_files(package).get(lvl, 0)} for lvl in OUTPUT_LEVELS},
        "parameters": {"seed": SEED_DEFAULT, "alpha": ALPHA_DEFAULT},
        "input": {"table_name": table.name if table else "", "observations_name": observations.name if observations else ""},
        "sources": {}, "analyses": ctx["analyses"], "not_applicable": ctx["not_applicable"],
        "notes": ["输入为空或无法读取，所有深层分析降级为 NOT_APPLICABLE；未生成任何伪造图/表数据。"],
    }
    manifest = {"family": FAMILY, "figures": [], "tables": [], "summary": _jsonable_safe(summary)}
    manifest_path = package / MANIFEST_REL
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    _write_text(manifest_path, json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    return manifest


def _build_summary(ctx: dict[str, Any], b: _Builder, package: Path, level_errors: dict[str, str]) -> dict[str, Any]:
    analyses = dict(ctx.get("analyses", {}))
    # dedupe not applicable
    na_seen = set()
    na_list = []
    for item in ctx.get("not_applicable", []):
        key = (item.get("analysis"), item.get("status"), item.get("reason"))
        if key in na_seen:
            continue
        na_seen.add(key)
        na_list.append(item)
    files_by_level = _level_files(package)
    total_files = sum(files_by_level.values()) + 1  # include manifest itself
    source = ctx.get("processed_source", "")
    lin_source = ctx.get("linear_source", "")
    existing_plsda = {}
    if isinstance(ctx.get("existing_json"), dict):
        ex = ctx["existing_json"].get("plsda")
        if isinstance(ex, dict):
            existing_plsda = {k: _jsonable_safe(ex.get(k)) for k in
                              ("balanced_accuracy_mean", "balanced_accuracy_sd", "cv_q2", "r2x", "r2y") if k in ex}
    pls = ctx["artifacts"].get("plsda")
    consistency: dict[str, Any] = {
        "processed_matrix_reused": source.startswith("reused:"),
        "differential_linear_reused": lin_source.startswith("reused:"),
        "existing_plsda": existing_plsda,
    }
    if existing_plsda and pls and pls.get("ok"):
        try:
            ba_old = float(existing_plsda.get("balanced_accuracy_mean"))
            q2_old = float(existing_plsda.get("cv_q2"))
            consistency["plsda_balanced_accuracy_deep"] = _r(pls["balanced_accuracy_mean"], 6)
            consistency["plsda_cv_q2_deep"] = _r(pls["cv_q2"], 6)
            consistency["plsda_abs_diff_balanced_accuracy"] = _r(abs(ba_old - float(pls["balanced_accuracy_mean"])), 6)
            consistency["plsda_abs_diff_cv_q2"] = _r(abs(q2_old - float(pls["cv_q2"])), 6)
            consistency["plsda_consistent_with_existing"] = bool(
                abs(ba_old - float(pls["balanced_accuracy_mean"])) < 1e-4 and abs(q2_old - float(pls["cv_q2"])) < 1e-4)
        except Exception:  # noqa: BLE001
            pass
    notes = [
        "PLS-DA/OPLS-DA 置换检验均执行 200 次标签置换；OPLS-DA 为真正的 1 预测成分 + 正交成分（Trygg-Wold NIPALS）。",
        "PLS-DA/OPLS-DA 观察到的交叉验证使用固定分层 K 折（外层），缩放/成分选择仅在训练折拟合，避免泄漏。",
        "ROC/AUC 基于固定折 OOF 预测，属于小样本探索性评估，不等同于外部验证。",
        "WGCNA 风格共表达模块采用 1-Pearson 相关距离层次聚类 + 模块 PC1 特征基因，诚实命名为 metabolite co-expression modules，非 R WGCNA 软阈值实现。",
        "KEGG 调控网络默认关闭（KEGG 商业授权限制），未生成任何 KEGG 图。",
    ]
    if not ctx["annotation"].get("available"):
        notes.append("未提供注释输入：注释覆盖率 0%，class/pathway 分类标为 NOT_APPLICABLE；未推断化学类别。")
    if ctx["pathways"] is None:
        notes.append("未提供 pathways 文件：通路超几何富集与 pre-ranked GSEA 标为 NOT_APPLICABLE；需要列 feature_id, pathway_id, pathway_name。")
    stage_info = ctx["artifacts"].get("stage")
    if isinstance(stage_info, dict) and stage_info.get("mode") == "exploratory_clusters":
        notes.append("未检测到时间/阶段 metadata 列：阶段特异分析使用 KMeans 簇作为探索性阶段样簇，明确标注 EXPLORATORY_NO_STAGE_METADATA。")
    if len(ctx["qc_samples"]) < 2:
        notes.append("metadata 无 QC 样本或不足 2 个：QC 样本评估/CV 对比标为 NOT_APPLICABLE。")
    if not ctx["qc_summary"].get("injection_order_used"):
        notes.append("metadata 无 injection/进样顺序列：进样漂移评估标为 NOT_APPLICABLE。")
    if level_errors:
        notes.append("部分层级计算异常已降级（见 level_errors）；对应表格/readme 标注 NOT_APPLICABLE。")
    summary = {
        "schema": SCHEMA,
        "family": FAMILY,
        "status": "ok" if not level_errors else "degraded",
        "n_figures": len(b.figures),
        "n_tables": len(b.tables),
        "counts": {
            "figures": len(b.figures),
            "tables": len(b.tables),
            "files": int(total_files),
            "by_level": files_by_level,
        },
        "levels": {
            lvl: {
                "figures": sum(1 for f in b.figures if str(f["png"]).startswith(lvl + "/")),
                "tables": sum(1 for t in b.tables if str(t["path"]).startswith(lvl + "/")),
                "files": files_by_level.get(lvl, 0),
            } for lvl in OUTPUT_LEVELS
        },
        "parameters": {
            "group_column": ctx["group_col"],
            "reference": ctx["reference"],
            "target": ctx["target"],
            "seed": int(ctx["seed"]),
            "alpha": float(ctx["alpha"]),
            "permutations": N_PERMUTATIONS,
            "gsea_permutations": N_GSEA_PERMUTATIONS,
            "bootstrap_auc": N_BOOTSTRAP_AUC,
            "max_missing": MAX_MISSING_DEFAULT,
            "network_rho_threshold": NETWORK_RHO_THRESHOLD,
            "network_q_threshold": NETWORK_Q_THRESHOLD,
            "cv_folds": int(pls.get("cv_folds_n", 5)) if isinstance(pls, dict) and pls.get("ok") else 5,
            "cv_repeats": int(pls.get("cv_repeats", 1)) if isinstance(pls, dict) and pls.get("ok") else 1,
        },
        "input": {
            "n_samples_raw": int(ctx["raw"].shape[1]),
            "n_features_raw": int(ctx["raw"].shape[0]),
            "n_features_processed": int(ctx["processed"].shape[0]),
            "n_dropped_features": int(len(ctx["dropped"])),
            "n_bio_samples": int(len(ctx["bio_samples"])),
            "n_qc_samples": int(len(ctx["qc_samples"])),
            "missing_samples_in_table": int(len(ctx["missing_samples"])),
            "groups": {str(g): int((ctx["bio_groups"] == g).sum()) for g in ctx["group_levels"]},
            "n_pair_samples": int(len(ctx["pair_samples"])),
            "metadata_columns": [str(c) for c in ctx["meta_bio"].columns],
            "stage_column": (ctx["artifacts"].get("stage") or {}).get("stage_column") if isinstance(ctx["artifacts"].get("stage"), dict) else None,
            "injection_column": ctx["inj_col"],
            "annotation_source": ctx["annotation"].get("source", ""),
            "pathway_source": ctx["pathway_source"],
        },
        "sources": {
            "processed_matrix": source,
            "differential_linear": lin_source,
            "qc_metrics": ctx["qc_source"],
        },
        "analyses": analyses,
        "not_applicable": na_list,
        "notes": notes,
        "consistency": consistency,
        "level_errors": {k: _sanitize_message(v, package) for k, v in level_errors.items()},
    }
    return _jsonable_safe(summary)


def run_metabolomics_deep(
    package: Path,
    table: Path,
    observations: Path,
    *,
    group_column: str = "group",
    reference: str | None = None,
    target: str | None = None,
    annotations: Path | None = None,
    pathways: Path | None = None,
    seed: int = 123,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Run deep metabolomics analyses into an existing delivery package and return the manifest.

    Parameters mirror the base metabolomics entry point.  Raw ``table`` / ``observations`` are
    always read; existing ``3.Quant/processed_matrix.tsv``, ``4.Differential/differential_linear.tsv``
    and ``4.Differential/metabolomics.json`` are reused when present.  Outputs are written to
    ``1.QC/deep``, ``3.Quant/deep``, ``4.Differential/deep``, ``5.Enrichment/deep`` and
    ``9.Advanced/metabolomics`` plus ``0.SupFile/metabolomics_deep_manifest.json``.
    """
    package = Path(package)
    table = Path(table)
    observations = Path(observations)
    alpha = float(alpha)
    seed = int(seed)
    package.mkdir(parents=True, exist_ok=True)
    for lvl in OUTPUT_LEVELS:
        root = package / lvl
        if root.exists():
            shutil.rmtree(root)
    manifest_path = package / MANIFEST_REL
    if manifest_path.exists():
        manifest_path.unlink()
    _prepare_output_dirs(package)
    try:
        ctx = _prepare_context(
            package, table, observations, group_column=group_column, reference=reference,
            target=target, annotations=annotations, pathways=pathways, seed=seed, alpha=alpha,
        )
    except Exception as exc:  # noqa: BLE001
        reason = _sanitize_message(f"{type(exc).__name__}: {exc}", package, [table, observations])
        return _minimal_failure_manifest(package, reason, table=table, observations=observations)
    level_errors: dict[str, str] = {}
    with _plate() as plt:
        b = _Builder(package, plt)
        for lvl, fn in (
            (LEVEL_QC, _level_qc), (LEVEL_QUANT, _level_quant), (LEVEL_DIFF, _level_diff),
            (LEVEL_ENRICH, _level_enrichment), (LEVEL_ADV, _level_advanced),
        ):
            try:
                result = fn(ctx, b, plt)
                if lvl == LEVEL_QC and isinstance(result, dict):
                    ctx["artifacts"]["n_outliers"] = int(result.get("outliers", 0))
            except Exception as exc:  # noqa: BLE001
                level_errors[lvl] = _sanitize_message(f"{type(exc).__name__}: {exc}", package)
                # mark analyses of failed level as not applicable in summary
                for name in _LEVEL_ANALYSES.get(lvl, ()):
                    ctx["analyses"].setdefault(name, "NOT_APPLICABLE")
                    ctx["not_applicable"].append({
                        "analysis": name, "status": "NOT_APPLICABLE",
                        "reason": f"level {lvl} computation degraded: {type(exc).__name__}",
                    })
        if "n_outliers" not in ctx["artifacts"]:
            ctx["artifacts"]["n_outliers"] = 0
        _write_readmes(ctx, b, package)
        summary = _build_summary(ctx, b, package, level_errors)
        manifest = {
            "family": FAMILY,
            "figures": b.figures,
            "tables": b.tables,
            "summary": summary,
        }
        manifest = _jsonable_safe(manifest)
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        _write_text(manifest_path, json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    return manifest
