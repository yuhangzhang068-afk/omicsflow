"""Deep bulk RNA-seq sample/count QC and differential-expression figures and tables.

Entry point :func:`run_qc_diff_deep` consumes the in-memory context assembled by the
pipeline and writes a deep layer under ``<package>/3.Quant/deep`` and
``<package>/4.Differential/deep``: PNG + vector PDF figures (shared ``omicsflow_plate``
theme, English labels inside the canvas, Chinese captions/how-to-read whose numbers come
from the plotted tables) and TSV tables, plus ``qc_diff_manifest.json``.

Everything is deterministic: fixed seeds for t-SNE/UMAP/k-means/jitter, full SVD for PCA,
no timestamps in figures or manifest, PDF CreationDate/ModDate cleared. Two runs with the
same context produce byte-identical files.
"""

from __future__ import annotations

import json
import math
import re
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import theme

QC_SECTION = "qc"
DE_SECTION = "de"
QC_REL = Path("3.Quant") / "deep"
DE_REL = Path("4.Differential") / "deep"
MANIFEST_REL = DE_REL / "qc_diff_manifest.json"
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}
PALETTE = theme.categorical_palette()
UP, DOWN, NEUTRAL = theme.up_color(), theme.down_color(), theme.neutral_color()
_MUTED = theme.color("muted")
_INK = theme.color("ink")
_GRID = theme.color("grid")


# ---------------------------------------------------------------------------
# generic helpers
# ---------------------------------------------------------------------------
def _jsonable(value):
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
    if isinstance(value, (np.ndarray,)):
        return _jsonable(value.tolist())
    return value


def _safe_id(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(text)).strip("_")
    return cleaned or "x"


def _fmt_int(value) -> str:
    return f"{int(round(float(value))):,}"


def _fmt_num(value, digits: int = 3) -> str:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return "NA"
    if math.isnan(v) or math.isinf(v):
        return "NA"
    return f"{v:.{digits}g}"


def _label_series(gene_ids, gene_names: pd.Series) -> pd.Series:
    ids = pd.Index([str(g) for g in gene_ids])
    names = gene_names.reindex(ids)
    labels = names.where(~names.isna(), pd.Series(ids, index=ids))
    labels = labels.astype(str).str.strip()
    labels = labels.where(~labels.isin(["", "nan", "None", "NA"]), pd.Series(ids, index=ids))
    return labels


def _group_levels(groups: pd.Series, preferred: list[str] | None = None) -> list[str]:
    levels: list[str] = []
    for item in preferred or []:
        item = str(item)
        if item not in levels:
            levels.append(item)
    for item in sorted({str(g) for g in groups.dropna().tolist()}):
        if item not in levels:
            levels.append(item)
    return levels or ["all"]


_RC_CACHE: dict | None = None


@contextmanager
def _plate():
    """matplotlib + shared theme inside rc_context so global state is restored.

    The theme rcParams are computed once (font registration happens once) and reused;
    re-registering bundled fonts for every figure would dominate the runtime.
    """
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


class _Registry:
    """Collects figure/table manifests and writes files relative to the package root."""

    def __init__(self, package: Path):
        self.package = Path(package)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._fig_ids: set[str] = set()
        self._table_ids: set[str] = set()
        self.fig_dirs = {
            QC_SECTION: self.package / QC_REL / "figures",
            DE_SECTION: self.package / DE_REL / "figures",
        }
        self.table_dirs = {
            QC_SECTION: self.package / QC_REL / "tables",
            DE_SECTION: self.package / DE_REL / "tables",
        }
        for directory in list(self.fig_dirs.values()) + list(self.table_dirs.values()):
            directory.mkdir(parents=True, exist_ok=True)

    def figure(self, section: str, fid: str, fig, title: str, caption: str, how_to: str,
               method: str, params: dict) -> dict:
        if fid in self._fig_ids:
            raise ValueError(f"duplicate figure id: {fid}")
        self._fig_ids.add(fid)
        stem = self.fig_dirs[section] / fid
        import warnings

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fig.tight_layout()
        except Exception:  # noqa: BLE001 - layout fallback never blocks output
            fig.subplots_adjust(left=0.12, bottom=0.18, right=0.95, top=0.88)
        png = stem.with_suffix(".png")
        pdf = stem.with_suffix(".pdf")
        with _plate() as plt:
            fig.savefig(png, dpi=int(theme.figure_spec()["dpi"]), facecolor="white")
            fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
            plt.close(fig)
        entry = {
            "id": fid,
            "title": title,
            "caption": caption,
            "how_to": how_to,
            "png": png.relative_to(self.package).as_posix(),
            "pdf": pdf.relative_to(self.package).as_posix(),
            "method": method,
            "params": _jsonable(params),
        }
        self.figures.append(entry)
        return entry

    def table(self, section: str, tid: str, frame: pd.DataFrame, title: str,
              caption: str, method: str, params=None, extra=None) -> dict:
        how_to = ""
        if isinstance(params, str) and isinstance(extra, dict):
            # QC call style: (title, caption, how_to, method, params)
            how_to, method, params = method, params, extra
        elif not isinstance(params, dict):
            params = {}
        if tid in self._table_ids:
            raise ValueError(f"duplicate table id: {tid}")
        self._table_ids.add(tid)
        out = self.table_dirs[section] / f"{tid}.tsv"
        frame.to_csv(out, sep="\t", index=False)
        entry = {
            "id": tid,
            "path": out.relative_to(self.package).as_posix(),
            "title": title,
            "caption": caption,
            "how_to": how_to,
            "rows": int(len(frame)),
            "columns": int(len(frame.columns)),
            "method": method,
            "params": _jsonable(params),
        }
        self.tables.append(entry)
        return entry


# ---------------------------------------------------------------------------
# context preparation
# ---------------------------------------------------------------------------
def _prepare(ctx: dict) -> dict:
    counts = ctx.get("counts")
    if not isinstance(counts, pd.DataFrame) or counts.empty:
        raise ValueError("ctx['counts'] must be a non-empty gene x sample DataFrame")
    counts = counts.copy()
    counts.index = counts.index.astype(str)
    if counts.index.name is None:
        counts.index.name = "gene_id"

    groups_raw = ctx.get("groups")
    if isinstance(groups_raw, pd.Series):
        groups = groups_raw.copy()
        groups.index = groups.index.astype(str)
        groups = groups.astype(str)
    else:
        groups = pd.Series({str(c): "all" for c in counts.columns}, dtype=object)

    sample_order = [str(s) for s in groups.index if str(s) in {str(c) for c in counts.columns}]
    sample_order += [str(c) for c in counts.columns if str(c) not in sample_order]
    counts.columns = [str(c) for c in counts.columns]
    counts = counts.reindex(columns=sample_order)
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0.0).astype(float)
    groups = groups.reindex(sample_order).fillna("all").astype(str)

    gene_names = ctx.get("gene_names")
    if not isinstance(gene_names, pd.Series):
        gene_names = pd.Series(dtype=object)
    gene_names = gene_names.copy()
    gene_names.index = gene_names.index.astype(str)
    gene_names = gene_names.reindex(counts.index)

    lib = counts.sum(axis=0).to_numpy(dtype=float)
    lib_safe = np.where(lib > 0, lib, np.nan)
    cpm = counts.div(lib_safe, axis=1) * 1e6
    cpm = cpm.fillna(0.0)
    logcpm = np.log2(cpm + 1.0)

    normalised = ctx.get("normalised")
    if isinstance(normalised, pd.DataFrame) and not normalised.empty:
        normalised = normalised.copy()
        normalised.index = normalised.index.astype(str)
        normalised.columns = [str(c) for c in normalised.columns]
        normalised = normalised.reindex(index=counts.index, columns=sample_order)
        normalised = normalised.apply(pd.to_numeric, errors="coerce").fillna(0.0).astype(float)
    else:
        normalised = counts.div(lib_safe, axis=1) * float(np.nanmedian(lib_safe)) if np.any(
            np.isfinite(lib_safe)) else counts.copy()
        normalised = normalised.fillna(0.0)

    vst = ctx.get("vst")
    if isinstance(vst, pd.DataFrame) and not vst.empty:
        vst = vst.copy()
        vst.index = vst.index.astype(str)
        vst.columns = [str(c) for c in vst.columns]
        vst = vst.reindex(index=counts.index, columns=sample_order)
        vst = vst.apply(pd.to_numeric, errors="coerce").fillna(0.0).astype(float)
    else:
        vst = logcpm.copy()

    differential = ctx.get("differential") or {}
    contrasts = list(ctx.get("contrasts") or [])
    if not contrasts and differential:
        contrasts = [{"id": str(k), "reference": "reference", "target": "target",
                      "variable": "group"} for k in differential]
    contrasts_norm = []
    for item in contrasts:
        if not isinstance(item, dict):
            continue
        cid = str(item.get("id") or item.get("contrast_id") or "")
        if not cid:
            continue
        contrasts_norm.append({
            "id": cid,
            "reference": str(item.get("reference") or item.get("ref") or "reference"),
            "target": str(item.get("target") or item.get("case") or "target"),
            "variable": str(item.get("variable") or "group"),
        })
    if not contrasts_norm:
        contrasts_norm = [{"id": str(k), "reference": "reference", "target": "target",
                           "variable": "group"} for k in differential]

    standard = ["gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE",
                "stat", "pvalue", "padj"]
    differential_norm: dict[str, pd.DataFrame] = {}
    for cid, raw in differential.items():
        if not isinstance(raw, pd.DataFrame):
            continue
        frame = raw.copy()
        if "gene_id" not in frame.columns:
            frame = frame.reset_index()
            frame = frame.rename(columns={frame.columns[0]: "gene_id"})
        frame["gene_id"] = frame["gene_id"].astype(str)
        if "gene_name" not in frame.columns:
            frame["gene_name"] = gene_names.reindex(frame["gene_id"]).to_numpy()
        for col in standard:
            if col not in frame.columns:
                frame[col] = np.nan
        frame = frame[standard + [c for c in frame.columns if c not in standard]]
        frame["gene_name"] = frame["gene_name"].astype(str).replace(
            {"nan": "", "None": "", "NA": ""})
        differential_norm[str(cid)] = frame

    return {
        "counts": counts,
        "normalised": normalised,
        "cpm": cpm,
        "logcpm": logcpm,
        "vst": vst,
        "gene_names": gene_names,
        "labels": _label_series(counts.index, gene_names),
        "samples": sample_order,
        "groups": groups,
        "differential": differential_norm,
        "contrasts": contrasts_norm,
        "alpha": float(ctx.get("alpha", 0.1)),
        "lfc_threshold": float(ctx.get("lfc_threshold", 1.0)),
        "seed": int(ctx.get("seed", 123)),
        "organism": ctx.get("organism") or "",
        "reproducible": bool(ctx.get("reproducible", True)),
        "gene_sets": ctx.get("gene_sets") or {},
    }


# ---------------------------------------------------------------------------
# QC: metrics, tables, figures
# ---------------------------------------------------------------------------
def _robust_z(values) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    med = float(np.nanmedian(arr)) if np.any(np.isfinite(arr)) else 0.0
    mad = float(np.nanmedian(np.abs(arr - med))) if np.any(np.isfinite(arr)) else 0.0
    if not np.isfinite(mad) or mad <= 0:
        std = float(np.nanstd(arr)) if np.any(np.isfinite(arr)) else 0.0
        scale = std if std > 0 else 1.0
    else:
        scale = 1.4826 * mad
    z = (arr - med) / scale
    return np.nan_to_num(z, nan=0.0, posinf=0.0, neginf=0.0)


def _gini(values) -> float:
    arr = np.sort(np.asarray(values, dtype=float))
    arr = arr[arr >= 0]
    n = len(arr)
    total = float(arr.sum())
    if n == 0 or total <= 0:
        return 0.0
    idx = np.arange(1, n + 1, dtype=float)
    return float((2.0 * (idx * arr).sum() / (n * total)) - (n + 1.0) / n)


def _binned_trend(x: np.ndarray, y: np.ndarray, n_bins: int | None = None):
    order = np.argsort(x, kind="mergesort")
    xs, ys = x[order], y[order]
    n = len(xs)
    if n == 0:
        return np.zeros(0)
    if n_bins is None:
        n_bins = int(min(25, max(3, n // 60)))
    n_bins = max(2, min(n_bins, n))
    edges = np.linspace(0, n, n_bins + 1, dtype=int)
    centers, medians = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b <= a:
            continue
        centers.append(float(np.median(xs[a:b])))
        medians.append(float(np.median(ys[a:b])))
    if not centers:
        return np.full(n, float(np.median(ys)))
    fitted_sorted = np.interp(xs, centers, medians)
    out = np.empty(n)
    out[order] = fitted_sorted
    return out


def _compute_pca(vst: pd.DataFrame) -> dict:
    x = vst.T.to_numpy(dtype=float)
    n_samples, n_genes = x.shape
    variances = x.var(axis=0) if n_samples > 1 else np.zeros(n_genes)
    keep_n = int(min(2000, n_genes))
    keep = np.sort(np.argsort(-variances, kind="mergesort")[:keep_n])
    x = x[:, keep]
    x_centered = x - x.mean(axis=0, keepdims=True)
    n_comp = int(min(n_samples, x.shape[1]))
    if n_comp < 1 or (not np.any(np.isfinite(x_centered))) or float(np.abs(x_centered).max()) == 0:
        zeros = np.zeros((n_samples, 1))
        return {"coords": zeros, "explained": np.zeros(1), "eigenvalues": np.zeros(1),
                "loadings": pd.DataFrame(), "n_genes_used": int(len(keep)),
                "components": zeros, "genes": vst.index[keep]}
    from sklearn.decomposition import PCA

    model = PCA(n_components=n_comp, svd_solver="full")
    coords = model.fit_transform(x_centered)
    components = model.components_.copy()
    for k in range(components.shape[0]):
        pivot = int(np.argmax(np.abs(components[k])))
        if components[k, pivot] < 0:
            components[k] *= -1.0
            coords[:, k] *= -1.0
    explained = model.explained_variance_ratio_.astype(float)
    eigenvalues = model.explained_variance_.astype(float)
    genes_used = vst.index[keep]
    loadings = pd.DataFrame(components[: min(2, n_comp)].T, index=genes_used,
                            columns=[f"PC{k + 1}" for k in range(min(2, n_comp))])
    return {"coords": coords, "explained": explained, "eigenvalues": eigenvalues,
            "loadings": loadings, "n_genes_used": int(len(keep)),
            "components": coords[:, : min(10, coords.shape[1])], "genes": genes_used}


def _spectral_embedding(basis: np.ndarray) -> np.ndarray:
    """Two-dimensional Laplacian eigenmap that gives the same bytes on every run.

    A nearest-neighbour graph on a handful of samples is disconnected, which leaves the
    eigenvectors undetermined and makes ARPACK results differ between runs (seen on Linux CI).
    A fully connected Gaussian affinity, a dense eigen-solver and a fixed sign avoid that.
    """
    d2 = ((basis[:, None, :] - basis[None, :, :]) ** 2).sum(axis=2)
    scale = float(np.median(d2[d2 > 0]))
    weights = np.exp(-d2 / scale)
    np.fill_diagonal(weights, 0.0)
    inv_sqrt = 1.0 / np.sqrt(weights.sum(axis=1))
    laplacian = np.eye(len(basis)) - inv_sqrt[:, None] * weights * inv_sqrt[None, :]
    _, vectors = np.linalg.eigh(laplacian)
    emb = vectors[:, 1:3] * inv_sqrt[:, None]
    for k in range(emb.shape[1]):
        if emb[int(np.argmax(np.abs(emb[:, k]))), k] < 0:
            emb[:, k] *= -1.0
    return emb


def _embed_samples(vst: pd.DataFrame, pca: dict, seed: int) -> dict:
    n = vst.shape[1]
    coords = pca["coords"]
    basis = coords[:, : min(10, coords.shape[1])]
    if basis.shape[1] < 2:
        basis = np.pad(basis, ((0, 0), (0, 2 - basis.shape[1])))
    result: dict = {"tsne": None, "umap": None, "tsne_method": "", "umap_method": ""}
    if n < 3 or float(np.abs(basis).max()) == 0:
        fallback = basis[:, :2].copy()
        result["tsne"] = fallback
        result["umap"] = fallback.copy()
        result["tsne_method"] = "fallback: PCA coordinates (n<3)"
        result["umap_method"] = "fallback: PCA coordinates (n<3)"
        return result
    from sklearn.manifold import TSNE

    perp = float(min(5.0, max(1.0, (n - 1) / 2.0)))
    perp = min(perp, float(n) - 0.5)
    try:
        tsne = TSNE(n_components=2, perplexity=perp, learning_rate="auto",
                    init="random", method="exact", random_state=seed,
                    max_iter=1000)
        result["tsne"] = tsne.fit_transform(basis)
        result["tsne_method"] = (f"sklearn TSNE (exact, init=random, perplexity={perp:g}, "
                                 f"random_state={seed}) on top-10 PCA coordinates")
    except Exception:  # noqa: BLE001 - fallback keeps figure output
        result["tsne"] = basis[:, :2].copy()
        result["tsne_method"] = "fallback: PCA coordinates (TSNE failed)"
    try:
        import umap  # type: ignore

        n_neighbors = int(min(15, max(2, n - 1)))
        reducer = umap.UMAP(n_components=2, n_neighbors=n_neighbors, min_dist=0.1,
                            n_epochs=200, init="random", random_state=seed,
                            transform_seed=seed, n_jobs=1)
        result["umap"] = reducer.fit_transform(basis)
        result["umap_method"] = (f"umap-learn UMAP (n_neighbors={n_neighbors}, min_dist=0.1, "
                                 f"n_epochs=200, init=random, random_state={seed}) on top-10 PCA coordinates")
    except Exception:  # noqa: BLE001
        result["umap"] = _spectral_embedding(basis)
        result["umap_method"] = "fallback: spectral embedding, dense Gaussian affinity (umap unavailable)"
    return result


def _qc_deep(reg: _Registry, data: dict) -> dict:
    counts, samples = data["counts"], data["samples"]
    groups, vst, logcpm, cpm = data["groups"], data["vst"], data["logcpm"], data["cpm"]
    labels, gene_names = data["labels"], data["gene_names"]
    seed = data["seed"]
    n_genes, n_samples = counts.shape

    lib = counts.sum(axis=0).to_numpy(dtype=float)
    detected = (counts > 0).sum(axis=0).to_numpy(dtype=int)
    detected10 = (counts >= 10).sum(axis=0).to_numpy(dtype=int)
    detected_frac = detected / max(n_genes, 1)
    zero_frac = 1.0 - detected_frac
    count_vals = counts.to_numpy(dtype=float)
    top100_share = np.zeros(n_samples)
    for j in range(n_samples):
        col = np.sort(count_vals[:, j])[::-1]
        total = col.sum()
        top100_share[j] = float(col[: min(100, len(col))].sum() / total) if total > 0 else 0.0
    logcpm_mean = logcpm.mean(axis=0).to_numpy(dtype=float)
    logcpm_median = logcpm.median(axis=0).to_numpy(dtype=float)
    logcpm_std = logcpm.std(axis=0, ddof=1 if n_samples > 1 else 0).to_numpy(dtype=float)
    logcpm_q25 = logcpm.quantile(0.25, axis=0).to_numpy(dtype=float)
    logcpm_q75 = logcpm.quantile(0.75, axis=0).to_numpy(dtype=float)
    mean_count = counts.mean(axis=0).to_numpy(dtype=float)
    median_count = counts.median(axis=0).to_numpy(dtype=float)
    max_count = counts.max(axis=0).to_numpy(dtype=float)

    # --- matrices / embeddings ------------------------------------------------
    corr_pearson = vst.corr(method="pearson").reindex(index=samples, columns=samples)
    corr_spearman = vst.corr(method="spearman").reindex(index=samples, columns=samples)
    cp_arr = corr_pearson.fillna(0.0).to_numpy(dtype=float, copy=True)
    cs_arr = corr_spearman.fillna(0.0).to_numpy(dtype=float, copy=True)
    np.fill_diagonal(cp_arr, 1.0)
    np.fill_diagonal(cs_arr, 1.0)
    corr_pearson = pd.DataFrame(cp_arr, index=samples, columns=samples)
    corr_spearman = pd.DataFrame(cs_arr, index=samples, columns=samples)
    from scipy.spatial.distance import pdist, squareform

    if n_samples > 1:
        euclid = squareform(pdist(vst.T.to_numpy(dtype=float), metric="euclidean"))
        corr_dist = 1.0 - corr_pearson.to_numpy(dtype=float)
        corr_dist = np.clip(corr_dist, 0.0, None)
        np.fill_diagonal(corr_dist, 0.0)
    else:
        euclid = np.zeros((1, 1))
        corr_dist = np.zeros((1, 1))
    dist_euclid = pd.DataFrame(euclid, index=samples, columns=samples)
    dist_corr = pd.DataFrame(corr_dist, index=samples, columns=samples)
    pca = _compute_pca(vst)
    emb = _embed_samples(vst, pca, seed)

    # --- outlier detection ----------------------------------------------------
    pearson_np = corr_pearson.to_numpy(dtype=float)
    off_mask = ~np.eye(n_samples, dtype=bool)
    corr_mean = np.array([float(np.mean(pearson_np[i, off_mask[i]])) if n_samples > 1 else 1.0
                          for i in range(n_samples)])
    dist_mean = np.array([float(np.mean(euclid[i, off_mask[i]])) if n_samples > 1 else 0.0
                          for i in range(n_samples)])
    pc_space = pca["coords"][:, : min(3, pca["coords"].shape[1])]
    centroid = pc_space.mean(axis=0)
    pca_dist = np.sqrt(((pc_space - centroid) ** 2).sum(axis=1))
    corr_z = _robust_z(corr_mean)
    dist_z = _robust_z(dist_mean)
    pca_z = _robust_z(pca_dist)
    lib_z = _robust_z(np.log10(np.maximum(lib, 1.0)))
    med_lib = float(np.median(lib)) if n_samples else 0.0
    med_det = float(np.median(detected)) if n_samples else 0.0
    flag_low_depth = lib < 0.5 * med_lib if med_lib > 0 else np.zeros(n_samples, dtype=bool)
    flag_low_detection = (detected < 0.7 * med_det) if med_det > 0 else np.zeros(
        n_samples, dtype=bool)
    flag_outlier = ((corr_z < -3.0) | (dist_z > 3.0) | (pca_z > 3.0)
                    | flag_low_depth | flag_low_detection)
    reasons = []
    for i in range(n_samples):
        items = []
        if flag_low_depth[i]:
            items.append("low_library_size(<0.5x median)")
        if flag_low_detection[i]:
            items.append("low_detected_genes(<0.7x median)")
        if corr_z[i] < -3:
            items.append("correlation_z<-3")
        if dist_z[i] > 3:
            items.append("distance_z>3")
        if pca_z[i] > 3:
            items.append("pca_distance_z>3")
        reasons.append("; ".join(items) if items else "none")

    # --- gene-level mean / variance / HVG ------------------------------------
    mean_log = logcpm.mean(axis=1).to_numpy(dtype=float)
    var_log = logcpm.var(axis=1, ddof=1 if n_samples > 1 else 0).to_numpy(dtype=float)
    gene_mean_count = counts.mean(axis=1).to_numpy(dtype=float)
    gene_var_count = counts.var(axis=1, ddof=1 if n_samples > 1 else 0).to_numpy(dtype=float)
    gene_mean_cpm = cpm.mean(axis=1).to_numpy(dtype=float)
    trend_var = _binned_trend(mean_log, var_log)
    residual_var = var_log - trend_var
    dispersion_log = var_log / np.maximum(mean_log, 1e-9)
    dispersion_count = gene_var_count / np.maximum(gene_mean_count, 1e-9)
    gene_table = pd.DataFrame({
        "gene_id": counts.index.astype(str),
        "gene_name": labels.reindex(counts.index).to_numpy(),
        "mean_log2cpm": mean_log,
        "variance_log2cpm": var_log,
        "dispersion_log2cpm": dispersion_log,
        "trend_variance": trend_var,
        "residual_variance": residual_var,
        "mean_count": gene_mean_count,
        "variance_count": gene_var_count,
        "dispersion_count": dispersion_count,
        "mean_cpm": gene_mean_cpm,
        "samples_detected": (counts > 0).sum(axis=1).to_numpy(dtype=int),
        "samples_detected_ge10": (counts >= 10).sum(axis=1).to_numpy(dtype=int),
        "total_count": counts.sum(axis=1).to_numpy(dtype=float),
    })
    gene_table["rank_by_variance"] = gene_table["variance_log2cpm"].rank(
        method="first", ascending=False).astype(int)
    gene_table["rank_by_mean"] = gene_table["mean_log2cpm"].rank(
        method="first", ascending=False).astype(int)
    gene_table = gene_table.sort_values("mean_log2cpm", ascending=True, kind="mergesort")
    gene_table = gene_table.reset_index(drop=True)

    n_hvg = int(min(2000, max(50, int(round(0.1 * n_genes))), n_genes))
    hvg_source = gene_table.sort_values(
        ["variance_log2cpm", "gene_id"], ascending=[False, True], kind="mergesort").head(n_hvg)
    hvg = hvg_source.copy().reset_index(drop=True)
    hvg.insert(0, "hvg_rank", np.arange(1, len(hvg) + 1))
    group_levels = _group_levels(groups)
    for group in group_levels:
        idx = [s for s in samples if groups.get(s) == group]
        if len(idx) >= 2:
            hvg[f"variance_{_safe_id(group)}"] = logcpm.loc[hvg["gene_id"], idx].var(
                axis=1, ddof=1).to_numpy(dtype=float)

    group_hvg_sets: dict[str, set[str]] = {}
    for group in group_levels:
        idx = [s for s in samples if groups.get(s) == group]
        if len(idx) >= 2:
            gv = logcpm[idx].var(axis=1, ddof=1).sort_values(ascending=False, kind="mergesort")
            group_hvg_sets[group] = set(gv.head(n_hvg).index.astype(str).tolist())

    membership_ids = sorted(set().union(*group_hvg_sets.values())) if group_hvg_sets else []
    membership_rows = []
    for gid in membership_ids:
        row = {"gene_id": gid, "gene_name": str(labels.get(gid, gid))}
        for group in group_levels:
            row[f"hvg_{_safe_id(group)}"] = gid in group_hvg_sets.get(group, set())
        membership_rows.append(row)
    membership = pd.DataFrame(membership_rows, columns=["gene_id", "gene_name"]
                              + [f"hvg_{_safe_id(g)}" for g in group_levels])
    venn_rows = []
    if len(group_hvg_sets) == 2:
        g1, g2 = list(group_hvg_sets.keys())
        s1, s2 = group_hvg_sets[g1], group_hvg_sets[g2]
        venn_rows = [
            {"region": f"{g1}_only", "n_genes": len(s1 - s2)},
            {"region": f"{g2}_only", "n_genes": len(s2 - s1)},
            {"region": "shared", "n_genes": len(s1 & s2)},
            {"region": "union", "n_genes": len(s1 | s2)},
        ]
    elif len(group_hvg_sets) > 0:
        for g in group_levels:
            venn_rows.append({"region": f"{g}_hvg", "n_genes": len(group_hvg_sets.get(g, set()))})
        shared = set.intersection(*group_hvg_sets.values()) if group_hvg_sets else set()
        venn_rows.append({"region": "shared_all_groups", "n_genes": len(shared)})
        venn_rows.append({"region": "union", "n_genes": len(set().union(*group_hvg_sets.values()))})
    elif len(group_hvg_sets) == 1:
        g = list(group_hvg_sets)[0]
        venn_rows = [{"region": f"{g}_hvg", "n_genes": len(group_hvg_sets[g])}]
    venn_counts = pd.DataFrame(venn_rows or [{"region": "none", "n_genes": 0}],
                               columns=["region", "n_genes"])

    # --- PCA tables -----------------------------------------------------------
    n_pc = pca["coords"].shape[1]
    pc_cols = [f"PC{k + 1}" for k in range(min(n_pc, 10))]
    pca_coords = pd.DataFrame({"sample": samples, "group": [groups.get(s, "all") for s in samples]})
    for k, col in enumerate(pc_cols):
        pca_coords[col] = pca["coords"][:, k]
    total_var = float(np.sum(pca["eigenvalues"])) if len(pca["eigenvalues"]) else 0.0
    cumulative = np.cumsum(pca["explained"]) * 100.0
    pca_variance = pd.DataFrame({
        "component": [f"PC{k + 1}" for k in range(n_pc)],
        "eigenvalue": pca["eigenvalues"],
        "variance_explained": pca["explained"],
        "variance_explained_pct": pca["explained"] * 100.0,
        "cumulative_pct": cumulative,
    })
    loading_rows = []
    for col in pca["loadings"].columns:
        series = pca["loadings"][col]
        ordered = series.reindex(series.abs().sort_values(ascending=False, kind="mergesort").index)
        for rank, (gid, val) in enumerate(ordered.head(min(20, len(ordered))).items(), start=1):
            loading_rows.append({"component": col, "rank": rank, "gene_id": str(gid),
                                 "gene_name": str(labels.get(str(gid), gid)),
                                 "loading": float(val)})
    pca_loadings = pd.DataFrame(loading_rows, columns=[
        "component", "rank", "gene_id", "gene_name", "loading"])

    # --- library composition / cumulative / lorenz --------------------------
    top_n = int(min(10, n_genes))
    top_idx = np.argsort(-gene_mean_cpm, kind="mergesort")[:top_n]
    top_ids = counts.index[top_idx].astype(str).tolist()
    comp_rows = []
    comp_wide = {}
    for sample in samples:
        total = float(counts[sample].sum())
        used = 0.0
        for gid in top_ids:
            frac = float(counts.at[gid, sample]) / total if total > 0 else 0.0
            used += float(counts.at[gid, sample])
            comp_rows.append({"sample": sample, "group": groups.get(sample, "all"),
                              "category": str(labels.get(gid, gid)), "gene_id": gid,
                              "fraction": frac,
                              "count": float(counts.at[gid, sample])})
        other = total - used
        comp_rows.append({"sample": sample, "group": groups.get(sample, "all"),
                          "category": "Other", "gene_id": "Other",
                          "fraction": float(other / total) if total > 0 else 0.0,
                          "count": float(other)})
    composition = pd.DataFrame(comp_rows, columns=[
        "sample", "group", "category", "gene_id", "fraction", "count"])

    rank_grid_base = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]
    cumulative_rows = []
    concentration_rows = []
    lorenz_grid = np.linspace(0.0, 1.0, 101)
    lorenz_cols = {}
    curve_cache: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for sample in samples:
        vals = np.sort(counts[sample].to_numpy(dtype=float))[::-1]
        total = float(vals.sum())
        cum = np.cumsum(vals) / total if total > 0 else np.zeros(len(vals))
        curve_cache[sample] = (np.arange(1, len(vals) + 1), cum)
        for rank in rank_grid_base:
            if rank <= len(vals):
                cumulative_rows.append({
                    "sample": sample, "group": groups.get(sample, "all"), "rank": int(rank),
                    "cumulative_fraction": float(cum[rank - 1]),
                    "fraction_of_genes": float(rank / len(vals)),
                })
        rank50 = int(np.searchsorted(cum, 0.5) + 1) if total > 0 else 0
        rank90 = int(np.searchsorted(cum, 0.9) + 1) if total > 0 else 0
        concentration_rows.append({
            "sample": sample, "group": groups.get(sample, "all"),
            "rank_50pct_genes": rank50, "rank_90pct_genes": rank90,
            "top10_share": float(cum[9]) if len(cum) >= 10 else float(cum[-1] if len(cum) else 0),
            "top50_share": float(cum[49]) if len(cum) >= 50 else float(cum[-1] if len(cum) else 0),
            "top100_share": float(cum[99]) if len(cum) >= 100 else float(cum[-1] if len(cum) else 0),
            "gini": _gini(vals),
        })
        # Lorenz: descending expression cumulative share vs gene fraction
        x_genes = np.linspace(0.0, 1.0, len(vals) + 1)
        y_cum = np.concatenate([[0.0], cum])
        lorenz_cols[sample] = np.interp(lorenz_grid, x_genes, y_cum)
    cumulative_curve = pd.DataFrame(cumulative_rows, columns=[
        "sample", "group", "rank", "cumulative_fraction", "fraction_of_genes"])
    concentration = pd.DataFrame(concentration_rows, columns=[
        "sample", "group", "rank_50pct_genes", "rank_90pct_genes", "top10_share",
        "top50_share", "top100_share", "gini"])
    lorenz = pd.DataFrame({"gene_fraction": lorenz_grid})
    for sample in samples:
        lorenz[sample] = lorenz_cols[sample]
    lorenz["mean_cumulative_fraction"] = lorenz[samples].mean(axis=1) if samples else 0.0

    # --- detection curve / top expressed / pairs ----------------------------
    thresholds = sorted({1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000,
                         int(max(3, np.ceil(np.log10(max(float(counts.to_numpy().max()), 10.0)) * 10)))})
    thresholds = [t for t in thresholds if t <= max(float(counts.to_numpy().max()), 1.0)]
    if not thresholds:
        thresholds = [1]
    detect_rows = []
    for sample in samples:
        col = counts[sample].to_numpy(dtype=float)
        for thr in thresholds:
            n_det = int((col >= thr).sum())
            detect_rows.append({"sample": sample, "group": groups.get(sample, "all"),
                                "threshold": int(thr), "detected_genes": n_det,
                                "detected_fraction": float(n_det / max(n_genes, 1))})
    detection_curve = pd.DataFrame(detect_rows, columns=[
        "sample", "group", "threshold", "detected_genes", "detected_fraction"])

    top_expr_df = gene_table.sort_values("mean_cpm", ascending=False, kind="mergesort").head(
        min(50, n_genes)).copy()
    top_expr_df.insert(0, "rank", np.arange(1, len(top_expr_df) + 1))
    top_expr_df = top_expr_df[["rank", "gene_id", "gene_name", "mean_cpm", "mean_count",
                               "total_count", "mean_log2cpm", "samples_detected"]]

    pair_rows = []
    for i, a in enumerate(samples):
        for j in range(i + 1, len(samples)):
            b = samples[j]
            pair_rows.append({
                "sample_a": a, "sample_b": b,
                "same_group": bool(groups.get(a, "all") == groups.get(b, "all")),
                "group_a": groups.get(a, "all"), "group_b": groups.get(b, "all"),
                "pearson_vst": float(corr_pearson.at[a, b]),
                "spearman_vst": float(corr_spearman.at[a, b]),
                "euclidean_distance": float(dist_euclid.at[a, b]),
                "corr_distance": float(dist_corr.at[a, b]),
            })
    pair_table = pd.DataFrame(pair_rows, columns=[
        "sample_a", "sample_b", "same_group", "group_a", "group_b",
        "pearson_vst", "spearman_vst", "euclidean_distance", "corr_distance"])

    # --- group summary -------------------------------------------------------
    group_rows = []
    for group in group_levels:
        idx = [i for i, s in enumerate(samples) if groups.get(s) == group]
        if not idx:
            continue
        group_rows.append({
            "group": group, "n_samples": int(len(idx)),
            "library_size_mean": float(np.mean(lib[idx])),
            "library_size_sd": float(np.std(lib[idx], ddof=1 if len(idx) > 1 else 0)),
            "library_size_median": float(np.median(lib[idx])),
            "library_size_min": float(np.min(lib[idx])),
            "library_size_max": float(np.max(lib[idx])),
            "detected_genes_mean": float(np.mean(detected[idx])),
            "detected_fraction_mean": float(np.mean(detected_frac[idx])),
            "top100_share_mean": float(np.mean(top100_share[idx])),
            "log2cpm_mean_mean": float(np.mean(logcpm_mean[idx])),
        })
    group_summary = pd.DataFrame(group_rows, columns=[
        "group", "n_samples", "library_size_mean", "library_size_sd", "library_size_median",
        "library_size_min", "library_size_max", "detected_genes_mean",
        "detected_fraction_mean", "top100_share_mean", "log2cpm_mean_mean"])

    # --- QC tables -----------------------------------------------------------
    sample_summary = pd.DataFrame({
        "sample": samples,
        "group": [groups.get(s, "all") for s in samples],
        "library_size": lib,
        "log10_library_size": np.log10(np.maximum(lib, 1.0)),
        "total_genes": int(n_genes),
        "detected_genes": detected,
        "detected_genes_ge10": detected10,
        "detected_fraction": detected_frac,
        "zero_fraction": zero_frac,
        "mean_count_per_gene": mean_count,
        "median_count_per_gene": median_count,
        "max_count": max_count,
        "top100_share": top100_share,
        "log2cpm_mean": logcpm_mean,
        "log2cpm_median": logcpm_median,
        "flag_outlier": flag_outlier,
        "flag_low_depth": flag_low_depth,
        "flag_low_detection": flag_low_detection,
        "outlier_reason": reasons,
    })
    reg.table(QC_SECTION, "qc_sample_summary", sample_summary,
              "样本 QC 汇总表",
              f"共 {n_samples} 个样本、{n_genes} 个基因；汇总文库大小、检测基因数、count 分布、"
              f"top100 基因占比与离群/低深度标记；标记为离群的样本 {int(flag_outlier.sum())} 个"
              + (f"（{', '.join([samples[i] for i in range(n_samples) if flag_outlier[i]])}）"
                 if flag_outlier.any() else "") + "。",
              "按样本一行；library_size 为总计数，detected_genes 为 count>0 的基因数，"
              "flag_outlier 综合相关/距离/PCA/文库深度判定。",
              "descriptive QC from raw counts", {"n_samples": n_samples, "n_genes": n_genes,
                                                 "thresholds": {"low_depth_ratio": 0.5,
                                                                "low_detection_ratio": 0.7,
                                                                "z_cutoff": 3.0}})
    reg.table(QC_SECTION, "qc_library_size",
              pd.DataFrame({"sample": samples, "group": [groups.get(s, "all") for s in samples],
                            "library_size": lib, "mean_count_per_gene": mean_count,
                            "median_count_per_gene": median_count,
                            "log2cpm_mean": logcpm_mean}),
              "文库大小表", f"每个样本的总计数（{n_genes} 个基因求和）；中位文库大小 "
              f"{_fmt_int(np.median(lib))}，范围 {_fmt_int(np.min(lib))}–{_fmt_int(np.max(lib))}。",
              "按样本一行；library_size 越大表示测序深度越高。",
              "sum of raw counts per sample", {"n_samples": n_samples, "n_genes": n_genes})
    reg.table(QC_SECTION, "qc_detected_genes",
              pd.DataFrame({"sample": samples, "group": [groups.get(s, "all") for s in samples],
                            "detected_genes": detected, "detected_genes_ge10": detected10,
                            "detected_fraction": detected_frac, "zero_fraction": zero_frac}),
              "基因检测表", f"每样本检测到的基因数（count>0 与 count≥10）及占比；"
              f"count>0 检测数范围 {int(detected.min())}–{int(detected.max())}（总基因 {n_genes}）。",
              "按样本一行；detected_fraction 为 count>0 基因占全部基因的比例。",
              "count > 0 and count >= 10 per sample", {"n_samples": n_samples, "n_genes": n_genes})
    reg.table(QC_SECTION, "qc_gene_detection", gene_table[[
        "gene_id", "gene_name", "total_count", "mean_count", "samples_detected",
        "samples_detected_ge10", "mean_log2cpm", "variance_log2cpm", "rank_by_mean"]],
        "基因检测与表达表",
        f"逐基因汇总 {n_genes} 个基因的总计数、平均计数、检出样本数与 log2(CPM+1) 均值/方差。",
        "按 gene_id 一行；samples_detected 为 count>0 的样本数。",
        "per-gene summary across samples", {"n_genes": n_genes, "n_samples": n_samples})
    reg.table(QC_SECTION, "qc_mean_variance",
              gene_table[["gene_id", "gene_name", "mean_log2cpm", "variance_log2cpm",
                          "dispersion_log2cpm", "trend_variance", "residual_variance",
                          "mean_count", "variance_count", "dispersion_count", "mean_cpm"]],
              "均值–方差表",
              f"逐基因 log2(CPM+1) 均值与方差，以及按均值分箱的趋势方差与残差；"
              f"均值分箱数 {int(min(25, max(3, n_genes // 60))) if n_genes else 0}；"
              f"方差中位数 {_fmt_num(float(np.median(var_log)))}。",
              "按均值升序排列；trend_variance 为分箱中位数趋势，residual_variance = 方差 − 趋势。",
              "binned median trend of log2(CPM+1) variance over mean",
              {"n_genes": n_genes, "n_samples": n_samples,
               "dispersion_definition": "variance_log2cpm / mean_log2cpm"})
    reg.table(QC_SECTION, "qc_hvg", hvg, "高变基因表",
              f"按 log2(CPM+1) 方差排序取前 {len(hvg)} 个高变基因（占全部 {n_genes} 个基因的 "
              f"{100.0 * len(hvg) / max(n_genes, 1):.1f}%）；并给出各组内方差列。",
              "hvg_rank=1 为方差最大；variance_<group> 为该组样本内的表达方差（组内样本≥2 时）。",
              "top variance genes on log2(CPM+1)",
              {"n_hvg": int(len(hvg)), "n_genes": n_genes, "groups": group_levels})
    reg.table(QC_SECTION, "qc_hvg_group_membership", membership, "分组高变基因成员表",
              f"各组高变基因（每组方差前 {n_hvg}）的并集共 {len(membership)} 个基因；"
              f"列 hvg_<group> 表示该基因是否属于该组高变集合。",
              "按 gene_id 一行；布尔列用于重建 Venn/UpSet 交集。",
              "within-group variance top-N selection",
              {"n_hvg_per_group": n_hvg, "n_union": int(len(membership)),
               "groups": group_levels})
    reg.table(QC_SECTION, "qc_hvg_venn_counts", venn_counts, "高变基因分组重叠计数表",
              f"分组高变基因的重叠区域计数：" + "；".join(
                  f"{r['region']}={int(r['n_genes'])}" for _, r in venn_counts.iterrows()) + "。",
              "按 region 一行；shared 为所有组共有，union 为并集。",
              "set intersection of per-group HVG sets",
              {"n_hvg_per_group": n_hvg, "groups": group_levels})
    reg.table(QC_SECTION, "qc_pca_coordinates", pca_coords, "PCA 样本坐标表",
              f"基于 VST 表达量（选方差前 {pca['n_genes_used']} 个基因）的样本 PCA 坐标，"
              f"展示 {len(pc_cols)} 个主成分；PC1 解释 {pca_variance.iloc[0]['variance_explained_pct']:.2f}%，"
              f"PC2 解释 {pca_variance.iloc[1]['variance_explained_pct'] if len(pca_variance) > 1 else 0:.2f}%。",
              "按样本一行；PC 列数值为投影坐标，group 为分组。",
              "PCA (sklearn, full SVD) on VST expression",
              {"n_samples": n_samples, "n_genes_used": pca["n_genes_used"],
               "n_components": int(n_pc)})
    reg.table(QC_SECTION, "qc_pca_variance", pca_variance, "PCA 解释方差表",
              f"PCA 各主成分的特征值与解释方差；PC1={pca_variance.iloc[0]['variance_explained_pct']:.2f}%，"
              f"累计前 2 个主成分解释 {cumulative[min(1, len(cumulative) - 1)]:.2f}%。",
              "按主成分一行；cumulative_pct 为累计解释方差百分比。",
              "PCA eigenvalues from sklearn full SVD",
              {"n_components": int(n_pc), "total_variance": total_var})
    reg.table(QC_SECTION, "qc_pca_loadings", pca_loadings, "PCA 载荷表",
              f"PC1/PC2 绝对值最大的前 20 个基因载荷（共 {len(pca['genes'])} 个入选基因）。",
              "按主成分与载荷绝对值排序；正负载荷表示贡献方向。",
              "PCA loadings (sklearn components_)",
              {"top_n_per_component": 20, "n_genes_used": pca["n_genes_used"]})
    for tid, matrix, title, meth in (
        ("qc_correlation_pearson", corr_pearson, "样本 Pearson 相关矩阵表",
         "Pearson correlation on VST expression"),
        ("qc_correlation_spearman", corr_spearman, "样本 Spearman 相关矩阵表",
         "Spearman rank correlation on VST expression"),
    ):
        tab = matrix.copy()
        tab.insert(0, "sample", tab.index.astype(str))
        values = matrix.to_numpy(dtype=float)
        off = values[~np.eye(n_samples, dtype=bool)] if n_samples > 1 else values.ravel()
        reg.table(QC_SECTION, tid, tab, title,
                  f"基于 VST 表达量的样本间 {title.split()[-2]} 相关系数矩阵（{n_samples}×{n_samples}）；"
                  f"非对角元素范围 {_fmt_num(float(np.min(off)))}–{_fmt_num(float(np.max(off)))}，"
                  f"中位数 {_fmt_num(float(np.median(off)))}。",
                  "行列均为样本；对角为 1，越接近 1 表示样本表达谱越相似。",
                  meth, {"n_samples": n_samples, "metric": title.split()[-2].lower()})
    for tid, matrix, title, meth, unit in (
        ("qc_distance_euclidean", dist_euclid, "样本欧氏距离矩阵表",
         "Euclidean distance on VST expression", "Euclidean"),
        ("qc_distance_correlation", dist_corr, "样本相关距离矩阵表",
         "1 - Pearson correlation distance on VST expression", "1-r"),
    ):
        tab = matrix.copy()
        tab.insert(0, "sample", tab.index.astype(str))
        values = matrix.to_numpy(dtype=float)
        off = values[~np.eye(n_samples, dtype=bool)] if n_samples > 1 else values.ravel()
        reg.table(QC_SECTION, tid, tab, title,
                  f"基于 VST 表达量的样本间距离矩阵（{unit}，{n_samples}×{n_samples}）；"
                  f"非对角范围 {_fmt_num(float(np.min(off)))}–{_fmt_num(float(np.max(off)))}。",
                  "行列均为样本；对角为 0，数值越小表示样本越相似。",
                  meth, {"n_samples": n_samples, "distance": unit})
    outlier_table = pd.DataFrame({
        "sample": samples,
        "group": [groups.get(s, "all") for s in samples],
        "library_size": lib,
        "detected_genes": detected,
        "corr_mean": corr_mean,
        "corr_z": corr_z,
        "distance_mean": dist_mean,
        "distance_z": dist_z,
        "pca_distance": pca_dist,
        "pca_distance_z": pca_z,
        "log10_library_z": lib_z,
        "flag_outlier": flag_outlier,
        "flag_low_depth": flag_low_depth,
        "flag_low_detection": flag_low_detection,
        "reason": reasons,
    })
    flagged_samples = [samples[i] for i in range(n_samples) if flag_outlier[i]]
    reg.table(QC_SECTION, "qc_outlier_detection", outlier_table, "离群样本检测表",
              f"综合相关（z 分数）、距离、PCA 质心距离与文库深度判定离群样本；"
              f"阈值相关 z<-3、距离/PCA 距离 z>3、文库低于中位数 0.5 倍或检测基因低于中位数 0.7 倍；"
              f"共标记 {len(flagged_samples)} 个样本"
              + (f"（{', '.join(flagged_samples)}）" if flagged_samples else "") + "。",
              "按样本一行；flag_outlier 为最终标记，reason 说明触发规则。",
              "robust z-score (median/MAD) of correlation, distance, PCA distance and library size",
              {"z_cutoff": 3.0, "low_depth_ratio": 0.5, "low_detection_ratio": 0.7,
               "n_flagged": len(flagged_samples), "flagged_samples": flagged_samples})
    reg.table(QC_SECTION, "qc_group_summary", group_summary, "分组汇总表",
              f"按分组汇总样本数、文库大小、检测基因数与 top100 占比；共 {len(group_summary)} 组。",
              "每组一行；library_size_mean/sd 为组内均值与标准差。",
              "group-level descriptive statistics",
              {"groups": group_levels, "n_samples": n_samples})
    reg.table(QC_SECTION, "qc_library_composition", composition, "文库组成表",
              f"按样本列出平均 CPM 最高的 {top_n} 个基因的计数占比与其余（Other）占比；"
              f"共 {len(composition)} 行（{n_samples} 个样本 × {top_n + 1} 类）。",
              "按样本×类别一行；fraction 为该类计数占样本总计数比例，合计为 1。",
              "top expressed genes composition of library",
              {"top_n": top_n, "n_samples": n_samples, "n_categories": top_n + 1})
    reg.table(QC_SECTION, "qc_top_genes_cumulative", cumulative_curve, "Top 基因累计占比表",
              f"各样本按表达量降序累计的基因占比；覆盖率在 rank=50 时中位数 "
              f"{cumulative_curve.loc[cumulative_curve['rank'] == 50, 'cumulative_fraction'].median():.3f}"
              if (cumulative_curve["rank"] == 50).any() else "各样本按表达量降序累计的基因占比。",
              "按样本×rank 一行；cumulative_fraction 为前 rank 个基因占总计数比例。",
              "cumulative expression fraction by top-ranked genes",
              {"ranks": rank_grid_base, "n_samples": n_samples})
    reg.table(QC_SECTION, "qc_library_concentration", concentration, "文库集中度表",
              f"每样本 top10/top50/top100 基因累计占比、达到 50%/90% 累计占比所需基因数及 Gini；"
              f"平均 Gini={concentration['gini'].mean():.3f}。",
              "按样本一行；rank_50pct_genes 越小表示文库越集中于少数基因。",
              "library concentration and Gini index",
              {"n_samples": n_samples, "top_checks": [10, 50, 100]})
    reg.table(QC_SECTION, "qc_lorenz_curve", lorenz, "基因表达洛伦兹曲线表",
              f"每样本按基因表达量降序的洛伦兹曲线（101 个基因比例网格）；"
              f"平均 Gini={concentration['gini'].mean():.3f}，曲线越向下弯曲表示表达越集中。",
              "按 gene_fraction 一行；各样本列为其累计表达占比，对角线为完全均匀。",
              "Lorenz curve of per-sample gene counts",
              {"grid_points": len(lorenz_grid), "n_samples": n_samples})
    reg.table(QC_SECTION, "qc_gene_detection_curve", detection_curve, "基因检出曲线表",
              f"不同 count 阈值（{len(thresholds)} 个，范围 {min(thresholds)}–{max(thresholds)}）下"
              f"每样本检出基因数；阈值=1 时检出基因数范围 {int(detected.min())}–{int(detected.max())}。",
              "按样本×阈值一行；detected_genes 为 count ≥ threshold 的基因数。",
              "detected genes across count thresholds",
              {"thresholds": thresholds, "n_samples": n_samples})
    reg.table(QC_SECTION, "qc_top_expressed", top_expr_df, "高表达基因表",
              f"按平均 CPM 取前 {len(top_expr_df)} 个基因；首位 {top_expr_df.iloc[0]['gene_name'] or top_expr_df.iloc[0]['gene_id']}"
              f"（平均 CPM={top_expr_df.iloc[0]['mean_cpm']:.1f}）。",
              "按 rank 一行；mean_cpm 为样本平均 CPM，mean_count 为样本平均计数。",
              "top expressed genes by mean CPM",
              {"n_top": int(len(top_expr_df)), "n_samples": n_samples})
    reg.table(QC_SECTION, "qc_sample_pair_correlation", pair_table, "样本对相关与距离表",
              f"所有 {len(pair_table)} 个样本对的两两 Pearson/Spearman 相关与欧氏/相关距离；"
              f"同组样本对 {int(pair_table['same_group'].sum()) if len(pair_table) else 0} 个，"
              f"异组样本对 {int((~pair_table['same_group']).sum()) if len(pair_table) else 0} 个。",
              "按样本对一行；same_group 表示两样本是否同组。",
              "pairwise sample correlation and distance",
              {"n_samples": n_samples, "n_pairs": int(len(pair_table))})

    # === QC_FIGURES ===
    group_color = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(group_levels)}
    sample_colors = [group_color.get(groups.get(s, "all"), PALETTE[0]) for s in samples]

    # 1. library size bar
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(6.4, 0.48 * n_samples + 2.6), 4.4))
        ax.bar(np.arange(n_samples), lib, color=sample_colors, width=0.72)
        for i in range(n_samples):
            if flag_low_depth[i]:
                ax.annotate("low depth", (i, lib[i]), textcoords="offset points",
                            xytext=(0, 4), ha="center", fontsize=7, color=UP)
        ax.set_xticks(np.arange(n_samples))
        ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("Library size (total counts)")
        ax.set_title(f"Library size per sample (n={n_samples})")
        ax.grid(axis="y", alpha=0.35)
        reg.figure(QC_SECTION, "qc_library_size_bar", fig, "文库大小条形图",
                   f"每样本总计数（{n_genes} 个基因求和）；中位 {_fmt_int(np.median(lib))}，"
                   f"范围 {_fmt_int(np.min(lib))}–{_fmt_int(np.max(lib))}"
                   + (f"；低深度样本：{', '.join([samples[i] for i in range(n_samples) if flag_low_depth[i]])}"
                      if flag_low_depth.any() else "") + "。",
                   "横轴为样本、纵轴为总计数；柱高明显偏低的样本测序深度不足，需结合检测基因数判断。",
                   "sum of raw counts per sample", {"n_samples": n_samples, "n_genes": n_genes})

    # 2. detected genes bar
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(6.4, 0.48 * n_samples + 2.6), 4.4))
        ax.bar(np.arange(n_samples), detected, color=sample_colors, width=0.72)
        ax.set_xticks(np.arange(n_samples))
        ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("Detected genes (count > 0)")
        ax.set_title(f"Detected genes per sample (total genes={n_genes})")
        ax.grid(axis="y", alpha=0.35)
        reg.figure(QC_SECTION, "qc_detected_genes_bar", fig, "检测基因数条形图",
                   f"每样本 count>0 的基因数；中位 {_fmt_int(np.median(detected))}，"
                   f"范围 {int(detected.min())}–{int(detected.max())}（总基因 {n_genes}）；"
                   f"count≥10 的基因数中位 {_fmt_int(np.median(detected10))}。",
                   "横轴为样本、纵轴为检出基因数；检出数明显偏低常提示低深度或 RNA 质量下降。",
                   "count > 0 per sample", {"n_samples": n_samples, "n_genes": n_genes})

    # 3. count distribution violin + box
    with _plate() as plt:
        data_log = [np.log10(counts[s].to_numpy(dtype=float) + 1.0) for s in samples]
        fig, ax = plt.subplots(figsize=(max(6.0, 0.42 * n_samples + 2.4), 4.3))
        vp = ax.violinplot(data_log, positions=np.arange(1, n_samples + 1), widths=0.78,
                           showextrema=False)
        for body, col in zip(vp["bodies"], sample_colors):
            body.set_facecolor(col)
            body.set_edgecolor(col)
            body.set_alpha(0.30)
        bp = ax.boxplot(data_log, positions=np.arange(1, n_samples + 1), widths=0.16,
                        patch_artist=True, showfliers=False)
        for patch in bp["boxes"]:
            patch.set_facecolor("white")
            patch.set_edgecolor(_INK)
            patch.set_linewidth(0.7)
        for median in bp["medians"]:
            median.set_color(_INK)
        ax.set_xticks(np.arange(1, n_samples + 1))
        ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("log10(count + 1)")
        ax.set_title(f"Per-sample count distribution (n={n_samples})")
        ax.grid(axis="y", alpha=0.35)
        reg.figure(QC_SECTION, "qc_count_violin_box", fig, "每样本 count 分布小提琴/箱线图",
                   f"各样本 log10(count+1) 的小提琴与箱线图，样本 n={n_samples}，基因 n={n_genes}；"
                   f"中位 log10(count+1) 范围 {_fmt_num(float(np.min([np.median(v) for v in data_log])))}–"
                   f"{_fmt_num(float(np.max([np.median(v) for v in data_log])))}。",
                   "每个小提琴是一个样本的分布，内部箱体为四分位范围；分布形状明显不同的样本提示批次或质量差异。",
                   "violin + boxplot of log10(count + 1)",
                   {"n_samples": n_samples, "n_genes": n_genes})

    # 4. log2(CPM) density
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(7.4, 4.6))
        all_vals = logcpm.to_numpy(dtype=float).ravel()
        lo, hi = float(np.min(all_vals)), float(np.max(all_vals))
        bins = np.linspace(lo, hi if hi > lo else lo + 1.0, 65)
        for s, col in zip(samples, sample_colors):
            ax.hist(logcpm[s].to_numpy(dtype=float), bins=bins, density=True,
                    histtype="step", linewidth=1.15, color=col, alpha=0.85)
        ax.set_xlabel("log2(CPM + 1)")
        ax.set_ylabel("Density")
        ax.set_title(f"log2(CPM+1) density per sample (n={n_samples})")
        ax.grid(alpha=0.3)
        reg.figure(QC_SECTION, "qc_logcpm_density", fig, "log2(CPM) 密度分布图",
                   f"各样本 log2(CPM+1) 的密度分布，样本 n={n_samples}，基因 n={n_genes}；"
                   f"均值范围 {_fmt_num(float(np.min(logcpm_mean)))}–{_fmt_num(float(np.max(logcpm_mean)))}。",
                   "每条曲线为一个样本；曲线形态与峰位应大体一致，明显平移提示标准化或批次问题。",
                   "density histogram of log2(CPM + 1)",
                   {"n_samples": n_samples, "n_genes": n_genes})

    # 5. mean-variance scatter + trend
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        y_var = np.log10(var_log + 1e-3)
        ax.scatter(mean_log, y_var, s=7, color=PALETTE[0], alpha=0.45, linewidths=0,
                   rasterized=bool(n_genes > 3000))
        order = np.argsort(mean_log, kind="mergesort")
        step = max(1, len(order) // 250)
        ax.plot(mean_log[order][::step], np.log10(trend_var[order][::step] + 1e-3),
                color=PALETTE[1], linewidth=1.8, label="binned median trend")
        ax.set_xlabel("Mean log2(CPM + 1)")
        ax.set_ylabel("log10(variance + 1e-3)")
        ax.set_title(f"Mean-variance relationship (n={n_genes} genes)")
        ax.legend(frameon=False)
        ax.grid(alpha=0.3)
        reg.figure(QC_SECTION, "qc_mean_variance", fig, "表达均值–方差关系图",
                   f"逐基因 log2(CPM+1) 均值与方差（log10 尺度）及按均值分箱的中位数趋势；"
                   f"基因 n={n_genes}，样本 n={n_samples}；残差方差中位数 "
                   f"{_fmt_num(float(np.median(residual_var)))}。",
                   "每个点是一个基因；红线为分箱中位数趋势，用于检查方差随表达量的增长及高变基因。",
                   "scatter + binned median trend of log2(CPM+1) mean and variance",
                   {"n_genes": n_genes, "n_samples": n_samples,
                    "trend_bins": int(min(25, max(3, n_genes // 60)))})

    # 6. dispersion trend
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        disp_log_y = np.log10(dispersion_log + 1e-6)
        ax.scatter(mean_log, disp_log_y, s=7, color=NEUTRAL, alpha=0.4, linewidths=0,
                   rasterized=bool(n_genes > 3000), label="all genes")
        if len(hvg):
            ax.scatter(mean_log[np.isin(counts.index.astype(str), hvg["gene_id"].astype(str))],
                       disp_log_y[np.isin(counts.index.astype(str), hvg["gene_id"].astype(str))],
                       s=10, color=PALETTE[1], alpha=0.8, linewidths=0,
                       label=f"top {len(hvg)} HVG")
        order = np.argsort(mean_log, kind="mergesort")
        step = max(1, len(order) // 250)
        ax.plot(mean_log[order][::step], disp_log_y[order][::step],
                color=PALETTE[0], linewidth=0.8, alpha=0.7)
        ax.set_xlabel("Mean log2(CPM + 1)")
        ax.set_ylabel("log10(dispersion + 1e-6)")
        ax.set_title("Dispersion trend over mean expression")
        ax.legend(frameon=False, fontsize=8)
        ax.grid(alpha=0.3)
        reg.figure(QC_SECTION, "qc_dispersion_trend", fig, "离散度趋势图",
                   f"逐基因离散度（方差/均值，log10 尺度）随表达均值变化；基因 n={n_genes}，"
                   f"高变基因 {len(hvg)} 个（方差前 {len(hvg)}）以强调色标出；"
                   f"离散度中位数 {_fmt_num(float(np.median(dispersion_log)))}。",
                   "横轴为平均表达，纵轴为离散度；高表达基因离散度应趋于稳定，异常高离散点常为高变基因。",
                   "dispersion = variance_log2cpm / mean_log2cpm; top-variance HVG highlighted",
                   {"n_genes": n_genes, "n_hvg": int(len(hvg))})

    # 7. PCA scatter
    pc1 = pca["coords"][:, 0]
    pc2 = pca["coords"][:, 1] if pca["coords"].shape[1] > 1 else np.zeros(n_samples)
    exp1 = float(pca["explained"][0] * 100.0) if len(pca["explained"]) else 0.0
    exp2 = float(pca["explained"][1] * 100.0) if len(pca["explained"]) > 1 else 0.0
    with _plate() as plt:
        from matplotlib.patches import Ellipse

        fig, ax = plt.subplots(figsize=(6.2, 4.9))
        for group in group_levels:
            mask = np.array([groups.get(s, "all") == group for s in samples])
            if not mask.any():
                continue
            col = group_color[group]
            pts = np.column_stack([pc1[mask], pc2[mask]])
            ax.scatter(pts[:, 0], pts[:, 1], s=42, color=col, edgecolor="white",
                       linewidth=0.6, label=f"{group} (n={int(mask.sum())})", zorder=3)
            if mask.sum() >= 3 and np.linalg.matrix_rank(np.cov(pts.T)) >= 2:
                cov = np.cov(pts.T)
                vals, vecs = np.linalg.eigh(cov)
                order_e = vals.argsort()[::-1]
                vals, vecs = vals[order_e], vecs[:, order_e]
                angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
                w, h = 2.0 * np.sqrt(np.maximum(vals, 0.0) * 5.991)
                ax.add_patch(Ellipse(pts.mean(axis=0), w, h, angle=angle, fill=False,
                                     edgecolor=col, linewidth=1.0, alpha=0.85))
        ax.margins(0.12)
        for i, s in enumerate(samples):
            ax.annotate(s, (pc1[i], pc2[i]), textcoords="offset points", xytext=(5, 4),
                        fontsize=6.5, color=_INK)
        ax.set_xlabel(f"PC1 ({exp1:.1f}%)")
        ax.set_ylabel(f"PC2 ({exp2:.1f}%)")
        ax.set_title(f"PCA of VST expression (n={n_samples})")
        ax.legend(frameon=False, fontsize=7.5)
        ax.grid(alpha=0.25)
        reg.figure(QC_SECTION, "qc_pca_scatter", fig, "PCA 样本散点图",
                   f"基于 VST 表达量、方差前 {pca['n_genes_used']} 个基因的 PCA（样本 n={n_samples}）；"
                   f"PC1 解释 {exp1:.2f}%，PC2 解释 {exp2:.2f}%；"
                   f"分组：{', '.join(f'{g}=n{int((groups == g).sum())}' for g in group_levels)}；"
                   f"PC1 与 PC2 优于首组/首两组分离检查。",
                   "每个点为一个样本，按组分色并标注样本名；椭圆为组内 95% 置信椭圆（组内 n≥3）；"
                   "同组越聚拢、组间越分离说明组间差异越主导。",
                   "PCA (sklearn, full SVD) on VST expression",
                   {"n_samples": n_samples, "n_genes_used": pca["n_genes_used"],
                    "pc1_variance_pct": exp1, "pc2_variance_pct": exp2})

    # 8. PCA scree
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.0, 4.2))
        comps = np.arange(1, len(pca["explained"]) + 1)
        ax.bar(comps, pca["explained"] * 100.0, color=PALETTE[0], alpha=0.8, width=0.65,
               label="explained variance")
        ax.set_xlabel("Principal component")
        ax.set_ylabel("Explained variance (%)")
        ax.set_title("PCA scree plot")
        ax2 = ax.twinx()
        ax2.plot(comps, cumulative, color=PALETTE[1], marker="o", markersize=3.5,
                 linewidth=1.4, label="cumulative")
        ax2.set_ylabel("Cumulative variance (%)")
        ax2.set_ylim(0, 105)
        ax.grid(axis="y", alpha=0.3)
        reg.figure(QC_SECTION, "qc_pca_scree", fig, "PCA 碎石图",
                   f"PCA 各主成分解释方差与累计解释方差；共 {len(comps)} 个主成分，"
                   f"PC1={exp1:.2f}%，前 2 个累计 {cumulative[min(1, len(cumulative) - 1)]:.2f}%，"
                   f"前 3 个累计 {cumulative[min(2, len(cumulative) - 1)]:.2f}%。",
                   "柱状为单个主成分解释的方差百分比，折线为累计百分比；拐点提示保留多少主成分。",
                   "PCA explained variance (sklearn full SVD)",
                   {"n_components": int(len(comps)), "pc1_variance_pct": exp1})

    # 9. t-SNE
    for key, fid, title, method in (
        ("tsne", "qc_tsne", "t-SNE 样本嵌入图", emb["tsne_method"]),
        ("umap", "qc_umap", "UMAP 样本嵌入图", emb["umap_method"]),
    ):
        spectral = emb[f"{key}_method"].startswith("fallback: spectral")
        if spectral:
            title = "谱嵌入样本图"
        coords_emb = np.asarray(emb[key], dtype=float)
        if coords_emb.ndim != 2 or coords_emb.shape[1] < 2:
            coords_emb = np.column_stack([pc1, pc2])
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.0, 4.8))
            for group in group_levels:
                mask = np.array([groups.get(s, "all") == group for s in samples])
                if mask.any():
                    ax.scatter(coords_emb[mask, 0], coords_emb[mask, 1], s=42,
                               color=group_color[group], edgecolor="white", linewidth=0.6,
                               label=f"{group} (n={int(mask.sum())})", zorder=3)
            ax.margins(0.12)
            for i, s in enumerate(samples):
                ax.annotate(s, (coords_emb[i, 0], coords_emb[i, 1]), textcoords="offset points",
                            xytext=(5, 4), fontsize=6.5, color=_INK)
            label_short = "t-SNE" if key == "tsne" else ("Spectral" if spectral else "UMAP")
            ax.set_xlabel(f"{label_short} 1")
            ax.set_ylabel(f"{label_short} 2")
            ax.set_title(f"{label_short} embedding of samples (n={n_samples})")
            ax.legend(frameon=False, fontsize=7.5)
            ax.grid(alpha=0.25)
            reg.figure(QC_SECTION, fid, fig, title,
                       f"基于 PCA 前 {min(10, pca['coords'].shape[1])} 个主成分的 {label_short} 二维嵌入，"
                       f"样本 n={n_samples}；方法：{method}；"
                       f"同组样本在嵌入空间中的聚集程度用于辅助判断离群样本。",
                       "每个点一个样本、按组分色并标注样本名；邻近点表示整体表达谱相似；"
                       "该图为探索性降维，小样本时坐标仅作参考。",
                       method, {"n_samples": n_samples,
                                "input_components": int(min(10, pca["coords"].shape[1])),
                                "seed": seed})

    # 11/12. correlation heatmaps
    def _cluster_order(matrix: pd.DataFrame) -> list[int]:
        if matrix.shape[0] < 3:
            return list(range(matrix.shape[0]))
        from scipy.cluster.hierarchy import leaves_list, linkage

        a = matrix.to_numpy(dtype=float)
        if np.allclose(a, a.T):
            d = np.maximum(0.0, 1.0 - a) if np.all(a <= 1.000001) else np.abs(a)
            try:
                return leaves_list(linkage(squareform(d, checks=False), method="average")).tolist()
            except Exception:  # noqa: BLE001
                return list(range(matrix.shape[0]))
        return list(range(matrix.shape[0]))

    def _draw_matrix_heatmap(matrix, order, title, cmap, cbar_label, annotate, vmin=None,
                             vmax=None):
        with _plate() as plt:
            n_m = len(matrix)
            fig, ax = plt.subplots(figsize=(max(4.8, min(8.0, 0.32 * n_m + 2.4)),
                                             max(4.0, min(7.2, 0.3 * n_m + 2.0))))
            vals = matrix.to_numpy(dtype=float)[np.ix_(order, order)]
            im = ax.imshow(vals, cmap=cmap, aspect="auto", interpolation="nearest",
                           vmin=vmin, vmax=vmax)
            labels_ord = [matrix.index[i] for i in order]
            ax.set_xticks(np.arange(n_m))
            ax.set_yticks(np.arange(n_m))
            ax.set_xticklabels(labels_ord, rotation=90, fontsize=6.5)
            ax.set_yticklabels(labels_ord, fontsize=6.5)
            if annotate and n_m <= 10:
                finite = vals[np.isfinite(vals)]
                mid = float(np.median(finite)) if len(finite) else 0.0
                for i in range(n_m):
                    for j in range(n_m):
                        val = vals[i, j]
                        ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=5.5,
                                color="white" if val > mid else _INK)
            ax.set_title(title)
            fig.colorbar(im, ax=ax, shrink=0.78, label=cbar_label)
            return fig, ax

    order_p = _cluster_order(corr_pearson)
    fig, _ = _draw_matrix_heatmap(corr_pearson, order_p,
                                  f"Sample Pearson correlation (VST, n={n_samples})",
                                  theme.continuous_cmap(), "Pearson r", True, vmin=0.0, vmax=1.0)
    reg.figure(QC_SECTION, "qc_correlation_pearson", fig, "样本 Pearson 相关性热图",
               f"基于 VST 表达量的样本间 Pearson 相关矩阵，样本 n={n_samples}；行/列按平均连接聚类排序；"
               f"非对角相关范围 {_fmt_num(float(np.min(corr_pearson.values[off_mask])))}–"
               f"{_fmt_num(float(np.max(corr_pearson.values[off_mask])))}，"
               f"中位 {_fmt_num(float(np.median(corr_pearson.values[off_mask])))}。",
               "颜色越接近连续色板高端表示相关性越高，对角线为 1；网格内数字为相关系数；"
               "同组样本应形成高相关方块。",
               "Pearson correlation on VST expression; average-linkage clustering",
               {"n_samples": n_samples, "metric": "pearson", "n_genes": n_genes})

    order_s = _cluster_order(corr_spearman)
    fig, _ = _draw_matrix_heatmap(corr_spearman, order_s,
                                  f"Sample Spearman correlation (VST, n={n_samples})",
                                  theme.continuous_cmap(), "Spearman rho", True, vmin=0.0, vmax=1.0)
    reg.figure(QC_SECTION, "qc_correlation_spearman", fig, "样本 Spearman 相关性热图",
               f"基于 VST 表达量的样本间 Spearman 秩相关矩阵，样本 n={n_samples}；聚类排序；"
               f"非对角秩相关中位数 {_fmt_num(float(np.median(corr_spearman.values[off_mask])))}，"
               f"最小 {_fmt_num(float(np.min(corr_spearman.values[off_mask])))}。",
               "对秩次相关不敏感于极端值；颜色越接近连续色板高端相关性越高，对角线为 1。",
               "Spearman correlation on VST expression; average-linkage clustering",
               {"n_samples": n_samples, "metric": "spearman", "n_genes": n_genes})

    # 13/14. distance heatmaps
    def _distance_order(matrix_df):
        from scipy.cluster.hierarchy import leaves_list, linkage

        if matrix_df.shape[0] < 3:
            return list(range(matrix_df.shape[0]))
        try:
            return leaves_list(linkage(squareform(matrix_df.to_numpy(dtype=float),
                                                  checks=False), method="average")).tolist()
        except Exception:  # noqa: BLE001
            return list(range(matrix_df.shape[0]))

    order_de = _distance_order(dist_euclid)
    fig, _ = _draw_matrix_heatmap(dist_euclid, order_de,
                                  f"Sample Euclidean distance (VST, n={n_samples})",
                                  theme.continuous_cmap(), "Euclidean distance", True)
    reg.figure(QC_SECTION, "qc_distance_euclidean", fig, "样本欧氏距离热图",
               f"基于 VST 表达量的样本间欧氏距离矩阵，样本 n={n_samples}；聚类排序；"
               f"非对角距离中位数 {_fmt_num(float(np.median(dist_euclid.values[off_mask])))}，"
               f"最大 {_fmt_num(float(np.max(dist_euclid.values[off_mask])))}。",
               "颜色越深（连续色板高端）距离越远；对角线为 0；同组样本距离应较小。",
               "Euclidean distance on VST expression; average-linkage clustering",
               {"n_samples": n_samples, "metric": "euclidean"})

    order_dc = _distance_order(dist_corr)
    fig, _ = _draw_matrix_heatmap(dist_corr, order_dc,
                                  f"Sample correlation distance (1 - r, n={n_samples})",
                                  theme.continuous_cmap(), "1 - Pearson r", True)
    reg.figure(QC_SECTION, "qc_distance_correlation", fig, "样本相关距离热图",
               f"样本间相关距离（1 − Pearson r，VST），样本 n={n_samples}；聚类排序；"
               f"非对角距离中位数 {_fmt_num(float(np.median(dist_corr.values[off_mask])))}，"
               f"最大 {_fmt_num(float(np.max(dist_corr.values[off_mask])))}。",
               "距离越接近 0 表示表达谱越相似；对角线为 0；用于识别偏离群体的样本。",
               "correlation distance = 1 - Pearson r on VST expression",
               {"n_samples": n_samples, "metric": "1-correlation"})

    # 15. dendrogram
    with _plate() as plt:
        from scipy.cluster.hierarchy import dendrogram, linkage

        fig, ax = plt.subplots(figsize=(max(6.6, 0.45 * n_samples + 2.4), 4.6))
        if n_samples > 1:
            zlink = linkage(pdist(vst.T.to_numpy(dtype=float), metric="euclidean"),
                            method="average")
            dendrogram(zlink, ax=ax, labels=samples, leaf_rotation=90, leaf_font_size=8,
                       color_threshold=0, above_threshold_color=_INK)
            for tick in ax.get_xticklabels():
                group = groups.get(tick.get_text(), "all")
                tick.set_color(group_color.get(group, _INK))
        else:
            ax.text(0.5, 0.5, "n=1 sample", ha="center", va="center")
        ax.set_ylabel("Euclidean distance (VST)")
        ax.set_title(f"Hierarchical clustering of samples (n={n_samples})")
        ax.grid(axis="y", alpha=0.3)
        reg.figure(QC_SECTION, "qc_dendrogram", fig, "样本层次聚类树状图",
                   f"基于 VST 表达量欧氏距离、平均连接（average linkage）的样本层次聚类树，"
                   f"样本 n={n_samples}；叶标签颜色对应分组（{', '.join(group_levels)}）；"
                   f"与离群检测联动的离群样本数 {len(flagged_samples)}。",
                   "树枝越低合并的两个样本/簇越相似；同一组样本应优先聚在一起，"
                   "个别样本单独早分支提示离群。",
                   "hierarchical clustering (Euclidean, average linkage) on VST expression",
                   {"n_samples": n_samples, "linkage": "average", "metric": "euclidean"})

    # 16. outlier detection plot
    with _plate() as plt:
        fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0]})
        ax = axes[0]
        x_idx = np.arange(n_samples)
        for vals_z, col, marker, label in (
            (corr_z, PALETTE[0], "o", "corr z"),
            (dist_z, PALETTE[1], "s", "distance z"),
            (pca_z, PALETTE[2], "^", "PCA distance z"),
            (lib_z, PALETTE[3], "D", "library size z"),
        ):
            ax.plot(x_idx, vals_z, marker=marker, markersize=4.5, linewidth=1.0,
                    color=col, label=label)
        ax.axhline(3.0, color=UP, linestyle="--", linewidth=0.8)
        ax.axhline(-3.0, color=UP, linestyle="--", linewidth=0.8)
        for i in range(n_samples):
            if flag_outlier[i]:
                ax.axvspan(i - 0.35, i + 0.35, color=UP, alpha=0.10)
        ax.set_xticks(x_idx)
        ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=7.5)
        ax.set_ylabel("Robust z-score")
        ax.set_title("QC metric z-scores (cutoff = 3)")
        ax.legend(frameon=False, fontsize=7, ncol=2)
        ax.grid(alpha=0.25)
        ax2 = axes[1]
        flag_cols = [UP if f else PALETTE[0] for f in flag_outlier]
        ax2.scatter(corr_z, dist_z, s=46, c=flag_cols, edgecolor="white", linewidth=0.5, zorder=3)
        for i, s in enumerate(samples):
            if flag_outlier[i] or n_samples <= 14:
                ax2.annotate(s, (corr_z[i], dist_z[i]), textcoords="offset points",
                             xytext=(3, 4), fontsize=6.5, color=_INK)
        ax2.axvline(3.0, color=_MUTED, linestyle="--", linewidth=0.7)
        ax2.axhline(3.0, color=_MUTED, linestyle="--", linewidth=0.7)
        ax2.set_xlabel("Correlation z-score")
        ax2.set_ylabel("Distance z-score")
        ax2.set_title("Outlier score map")
        ax2.grid(alpha=0.25)
        reg.figure(QC_SECTION, "qc_outlier_detection", fig, "离群样本检测图",
                   f"左：相关、距离、PCA 距离与文库大小的稳健 z 分数（阈值 ±3），阴影为被标记样本；"
                   f"右：相关 z 与距离 z 的散点，橙色点为离群/低深度样本。共标记 {len(flagged_samples)} 个样本"
                   + (f"：{', '.join(flagged_samples)}" if flagged_samples else "") + "；"
                   f"其中低深度 {int(flag_low_depth.sum())} 个、低检测数 {int(flag_low_detection.sum())} 个。",
                   "z 分数超过 ±3 或文库/检出基因显著低于中位数即标记；右图右上方的点表示"
                   "既偏离群体（相关性低）又距离远，优先排查。",
                   "robust z-score (median/MAD) of correlation, distance, PCA distance, library size",
                   {"z_cutoff": 3.0, "n_flagged": len(flagged_samples),
                    "flagged_samples": flagged_samples,
                    "low_depth_ratio": 0.5, "low_detection_ratio": 0.7,
                    "z_rules": "corr_z < -3 OR dist_z > 3 OR pca_z > 3 OR low depth OR low detection"})

    # 17. stacked library composition
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(7.0, 0.5 * n_samples + 3.6), 4.6))
        categories = list(dict.fromkeys(composition["category"].tolist()))
        pivot = composition.pivot_table(index="category", columns="sample", values="fraction",
                                        aggfunc="sum", fill_value=0.0)
        pivot = pivot.reindex(index=categories, columns=samples).fillna(0.0)
        bottom = np.zeros(n_samples)
        for idx_c, cat in enumerate(categories):
            vals_c = pivot.loc[cat].to_numpy(dtype=float)
            ax.bar(np.arange(n_samples), vals_c, bottom=bottom, width=0.78,
                   color=PALETTE[idx_c % len(PALETTE)], label=str(cat))
            bottom += vals_c
        ax.set_xticks(np.arange(n_samples))
        ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=7.5)
        ax.set_ylabel("Fraction of library")
        ax.set_ylim(0, 1.02)
        ax.set_title(f"Library composition (top {top_n} genes + Other)")
        ax.legend(frameon=False, fontsize=6.5, bbox_to_anchor=(1.01, 1.0), loc="upper left")
        reg.figure(QC_SECTION, "qc_library_composition", fig, "文库组成堆叠条形图",
                   f"每样本中平均 CPM 最高的 {top_n} 个基因与其余（Other）的计数占比堆叠图；"
                   f"样本 n={n_samples}；首位基因 {top_expr_df.iloc[0]['gene_name'] or top_expr_df.iloc[0]['gene_id']}"
                   f" 平均 CPM={top_expr_df.iloc[0]['mean_cpm']:.1f}。",
                   "横轴为样本、纵轴为占样本总计数比例（合计 1）；颜色代表基因或 Other；"
                   "组成异常的样本可能存在 rDNA/线粒体等高丰度污染。",
                   "stacked proportions of top expressed genes and remaining counts",
                   {"top_n": top_n, "n_samples": n_samples, "n_categories": len(categories)})

    # 18. cumulative top genes curve
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.8, 4.6))
        for s, col in zip(samples, sample_colors):
            ranks_s, cum_s = curve_cache[s]
            if len(ranks_s) > 300:
                idx = np.unique(np.linspace(0, len(ranks_s) - 1, 300).astype(int))
                ax.plot(ranks_s[idx], cum_s[idx], color=col, linewidth=0.9, alpha=0.8)
            else:
                ax.plot(ranks_s, cum_s, color=col, linewidth=0.9, alpha=0.8)
        ax.axhline(0.5, color=_MUTED, linestyle=":", linewidth=0.8)
        ax.axhline(0.9, color=_MUTED, linestyle=":", linewidth=0.8)
        if n_genes > 50:
            ax.set_xscale("log")
        ax.set_xlabel("Gene rank (sorted by count, descending)")
        ax.set_ylabel("Cumulative fraction of counts")
        ax.set_title("Cumulative contribution of top-ranked genes")
        ax.set_ylim(0, 1.02)
        ax.grid(alpha=0.25)
        reg.figure(QC_SECTION, "qc_top_genes_cumulative", fig, "Top 基因累计占比曲线",
                   f"各样本按 count 降序的累计贡献曲线（样本 n={n_samples}，基因 n={n_genes}）；"
                   f"虚线为 50% 与 90% 累计占比；达到 50% 所需基因数中位 "
                   f"{_fmt_int(concentration['rank_50pct_genes'].median())}，"
                   f"达到 90% 中位 {_fmt_int(concentration['rank_90pct_genes'].median())}。",
                   "横轴为基因排名（对数刻度）、纵轴为累计计数比例；曲线上升越快表示表达越集中于少数基因。",
                   "cumulative count fraction over rank-sorted genes",
                   {"n_samples": n_samples, "n_genes": n_genes})

    # 19. HVG Venn / bar
    with _plate() as plt:
        if len(group_hvg_sets) == 2:
            g1, g2 = list(group_hvg_sets.keys())
            s1, s2 = group_hvg_sets[g1], group_hvg_sets[g2]
            fig, ax = plt.subplots(figsize=(5.8, 4.8))
            from matplotlib.patches import Circle

            c1 = Circle((0.40, 0.5), 0.27, facecolor=PALETTE[0], alpha=0.35, edgecolor=PALETTE[0], lw=1.2)
            c2 = Circle((0.60, 0.5), 0.27, facecolor=PALETTE[1], alpha=0.35, edgecolor=PALETTE[1], lw=1.2)
            ax.add_patch(c1)
            ax.add_patch(c2)
            ax.text(0.29, 0.5, str(len(s1 - s2)), ha="center", va="center", fontsize=13, color=_INK)
            ax.text(0.71, 0.5, str(len(s2 - s1)), ha="center", va="center", fontsize=13, color=_INK)
            ax.text(0.50, 0.5, str(len(s1 & s2)), ha="center", va="center", fontsize=13, color=_INK)
            ax.text(0.30, 0.82, f"{g1} HVG (n={len(s1)})", ha="center", fontsize=9, color=PALETTE[0])
            ax.text(0.70, 0.82, f"{g2} HVG (n={len(s2)})", ha="center", fontsize=9, color=PALETTE[1])
            ax.set_xlim(0, 1)
            ax.set_ylim(0.1, 0.95)
            ax.axis("off")
            ax.set_title(f"High-variable genes overlap (top {n_hvg} per group)")
            reg.figure(QC_SECTION, "qc_hvg_venn", fig, "分组高变基因 Venn 图",
                       f"按组内 log2(CPM+1) 方差各取前 {n_hvg} 个高变基因："
                       f"{g1} 独有 {len(s1 - s2)}、{g2} 独有 {len(s2 - s1)}、共享 {len(s1 & s2)}，"
                       f"并集 {len(s1 | s2)}；Jaccard="
                       f"{_fmt_num(len(s1 & s2) / max(len(s1 | s2), 1))}。",
                       "两个圆分别代表两组的高变基因集合，圆内数字为独有/交集基因数；"
                       "交集越大表示两组高变程序越相似。",
                       "Venn of within-group variance top-N genes",
                       {"n_hvg_per_group": n_hvg, "groups": [g1, g2],
                        "shared": len(s1 & s2), "union": len(s1 | s2)})
        else:
            fig, ax = plt.subplots(figsize=(6.2, 4.4))
            names_bar = [r["region"] for _, r in venn_counts.iterrows()]
            vals_bar = [int(r["n_genes"]) for _, r in venn_counts.iterrows()]
            ax.bar(np.arange(len(names_bar)), vals_bar,
                   color=[PALETTE[i % len(PALETTE)] for i in range(len(names_bar))], width=0.65)
            ax.set_xticks(np.arange(len(names_bar)))
            ax.set_xticklabels(names_bar, rotation=30, ha="right", fontsize=8)
            ax.set_ylabel("Number of genes")
            ax.set_title(f"High-variable gene sets (top {n_hvg} per group)")
            ax.grid(axis="y", alpha=0.3)
            reg.figure(QC_SECTION, "qc_hvg_venn", fig, "分组高变基因集合图",
                       f"各组内取方差前 {n_hvg} 的高变基因并按区域计数："
                       + "；".join(f"{n}={v}" for n, v in zip(names_bar, vals_bar)) + "。",
                       "横轴为区域，纵轴为基因数；用于比较不同组的高变基因重叠。",
                       "within-group variance top-N gene sets",
                       {"n_hvg_per_group": n_hvg, "groups": group_levels})

    # 20. Lorenz curve
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.0, 4.8))
        for s, col in zip(samples, sample_colors):
            ax.plot(lorenz["gene_fraction"], lorenz[s], color=col, linewidth=0.9, alpha=0.75)
        ax.plot(lorenz["gene_fraction"], lorenz["mean_cumulative_fraction"],
                color=_INK, linewidth=1.8, label="mean")
        ax.plot([0, 1], [0, 1], color=_MUTED, linestyle="--", linewidth=0.9, label="equality")
        ax.set_xlabel("Gene fraction (sorted by expression, descending)")
        ax.set_ylabel("Cumulative expression fraction")
        ax.set_title(f"Lorenz curve of gene expression (mean Gini={concentration['gini'].mean():.3f})")
        ax.legend(frameon=False, fontsize=8)
        ax.grid(alpha=0.25)
        reg.figure(QC_SECTION, "qc_lorenz_curve", fig, "基因表达洛伦兹曲线",
                   f"各样本基因表达洛伦兹曲线（样本 n={n_samples}，基因 n={n_genes}）；"
                   f"平均 Gini={concentration['gini'].mean():.3f}，范围 "
                   f"{_fmt_num(concentration['gini'].min())}–{_fmt_num(concentration['gini'].max())}；"
                   f"曲线越向下弯表示表达集中于少数基因。",
                   "横轴为按表达降序的基因比例，纵轴为累计表达比例；对角线为完全均匀，"
                   "Gini 越接近 1 表示集中度越高。",
                   "Lorenz curve and Gini index of per-sample gene counts",
                   {"n_samples": n_samples, "n_genes": n_genes,
                    "mean_gini": float(concentration["gini"].mean())})

    # 21. sample scatter matrix summary
    top_var_genes = gene_table.sort_values(
        "variance_log2cpm", ascending=False, kind="mergesort")["gene_id"].head(
            min(300, n_genes)).tolist()
    selected: list[str] = []
    for group in group_levels:
        members = [s for s in samples if groups.get(s) == group]
        if members:
            selected.append(members[0])
    selected.append(samples[int(np.argmin(lib))])
    selected.append(samples[int(np.argmax(lib))])
    selected = list(dict.fromkeys(selected))
    if len(selected) < 2:
        selected = samples[: min(2, n_samples)]
    selected = selected[:4]
    n_sel = len(selected)
    with _plate() as plt:
        fig, axes = plt.subplots(max(1, n_sel), max(1, n_sel), squeeze=False,
                                 figsize=(2.5 * max(1, n_sel) + 1.0, 2.4 * max(1, n_sel) + 0.8))
        for i in range(n_sel):
            for j in range(n_sel):
                ax = axes[i][j]
                if i == j:
                    vals_i = logcpm.loc[top_var_genes, selected[i]].to_numpy(dtype=float)
                    ax.hist(vals_i, bins=24, color=group_color.get(groups.get(selected[i], "all"), PALETTE[0]),
                            alpha=0.7)
                    ax.set_title(selected[i], fontsize=8)
                elif j < i:
                    xv = logcpm.loc[top_var_genes, selected[j]].to_numpy(dtype=float)
                    yv = logcpm.loc[top_var_genes, selected[i]].to_numpy(dtype=float)
                    ax.scatter(xv, yv, s=5, color=PALETTE[0], alpha=0.35, linewidths=0,
                               rasterized=bool(len(top_var_genes) > 1000))
                    r = float(np.corrcoef(xv, yv)[0, 1]) if len(xv) > 2 else 0.0
                    ax.text(0.04, 0.94, f"r={r:.2f}", transform=ax.transAxes, va="top", fontsize=7)
                else:
                    ax.axis("off")
                ax.set_xticks([])
                ax.set_yticks([])
        fig.suptitle(f"Pairwise log2(CPM+1) scatter of selected samples (top {len(top_var_genes)} variable genes)",
                     fontsize=10)
        reg.figure(QC_SECTION, "qc_sample_scatter_matrix", fig, "样本间散点矩阵摘要图",
                   f"选取 {n_sel} 个代表样本（{', '.join(selected)}）在方差前 "
                   f"{len(top_var_genes)} 个基因上的 log2(CPM+1) 两两散点；对角线为各样本分布直方图，"
                   f"左下角为两两散点并标注 Pearson r。",
                   "每个面板对应一对样本；点围绕对角线紧密分布且 r 接近 1 表示样本一致，"
                   "离散或 r 偏低提示差异/离群。",
                   "pairwise scatter matrix of log2(CPM+1) on top variable genes",
                   {"n_samples_shown": n_sel, "samples": selected,
                    "n_genes_shown": len(top_var_genes)})

    # 22. gene detection curve
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.4, 4.6))
        for s, col in zip(samples, sample_colors):
            sub = detection_curve[detection_curve["sample"] == s].sort_values("threshold")
            ax.plot(sub["threshold"], sub["detected_genes"], marker="o", markersize=3,
                    linewidth=1.0, color=col, alpha=0.8)
        ax.set_xscale("log")
        ax.set_xlabel("Minimum count threshold")
        ax.set_ylabel("Detected genes")
        ax.set_title(f"Detected genes vs count threshold (n={n_samples})")
        ax.grid(alpha=0.25)
        reg.figure(QC_SECTION, "qc_gene_detection_curve", fig, "基因检出曲线图",
                   f"不同 count 阈值下各样本检出基因数（阈值 {min(thresholds)}–{max(thresholds)}，"
                   f"共 {len(thresholds)} 档；样本 n={n_samples}，基因 n={n_genes}）；"
                   f"阈值=1 时检出中位 {_fmt_int(np.median(detected))}，阈值={max(thresholds)} 时中位 "
                   f"{_fmt_int(detection_curve.loc[detection_curve['threshold'] == max(thresholds), 'detected_genes'].median())}。",
                   "横轴为最低 count 阈值（对数刻度），纵轴为该阈值下检出的基因数；"
                   "曲线整体偏低提示测序深度或 RNA 完整性不足。",
                   "detected genes (count >= threshold) per sample",
                   {"thresholds": thresholds, "n_samples": n_samples})

    # 23. top expressed genes bar
    with _plate() as plt:
        n_top_bar = int(min(20, len(top_expr_df)))
        sub_top = top_expr_df.head(n_top_bar).iloc[::-1]
        fig, ax = plt.subplots(figsize=(6.4, max(3.8, 0.28 * n_top_bar + 1.6)))
        names_top = [str(n) if str(n) else str(g) for n, g in zip(sub_top["gene_name"], sub_top["gene_id"])]
        ax.barh(np.arange(n_top_bar), sub_top["mean_cpm"], color=PALETTE[0], height=0.7)
        ax.set_yticks(np.arange(n_top_bar))
        ax.set_yticklabels(names_top, fontsize=7)
        ax.set_xlabel("Mean CPM")
        ax.set_title(f"Top {n_top_bar} expressed genes")
        ax.grid(axis="x", alpha=0.25)
        reg.figure(QC_SECTION, "qc_top_expressed_genes", fig, "高表达基因条形图",
                   f"按样本平均 CPM 排序的前 {n_top_bar} 个基因；首位 "
                   f"{top_expr_df.iloc[0]['gene_name'] or top_expr_df.iloc[0]['gene_id']}"
                   f"（平均 CPM={top_expr_df.iloc[0]['mean_cpm']:.1f}），"
                   f"第 {n_top_bar} 位平均 CPM={sub_top.iloc[0]['mean_cpm']:.1f}；样本 n={n_samples}。",
                   "条形长度为平均 CPM；高表达基因通常主导文库组成，需结合文库组成图检查异常高丰度基因。",
                   "top expressed genes by mean CPM",
                   {"n_top": n_top_bar, "n_samples": n_samples})

    # 24. group QC boxes
    with _plate() as plt:
        fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.2))
        for panel, (values, ylabel_p, title_p) in enumerate((
            (np.log10(np.maximum(lib, 1.0)), "log10(library size)", "Library size by group"),
            (detected_frac, "Detected fraction (count > 0)", "Detected genes fraction by group"),
        )):
            ax = axes[panel]
            data_by_group = []
            for gi, group in enumerate(group_levels):
                idx = [k for k, s in enumerate(samples) if groups.get(s) == group]
                vals_g = [values[k] for k in idx]
                data_by_group.append(vals_g)
                if vals_g:
                    jitter = np.random.default_rng(seed + gi + 10 * panel).uniform(-0.08, 0.08, len(vals_g))
                    ax.scatter(np.full(len(vals_g), gi + 1) + jitter, vals_g, s=18,
                               color=group_color[group], alpha=0.8, linewidths=0, zorder=3)
            if any(len(v) for v in data_by_group):
                bp = ax.boxplot(data_by_group, patch_artist=True, widths=0.5, showfliers=False)
                for gi, patch in enumerate(bp["boxes"]):
                    patch.set_facecolor("white")
                    patch.set_edgecolor(group_color[group_levels[gi]])
                    patch.set_linewidth(1.0)
                for median in bp["medians"]:
                    median.set_color(_INK)
            ax.set_xticks(np.arange(1, len(group_levels) + 1))
            ax.set_xticklabels([f"{g}\n(n={len(data_by_group[i])})"
                                for i, g in enumerate(group_levels)], fontsize=8)
            ax.set_ylabel(ylabel_p)
            ax.set_title(title_p)
            ax.grid(axis="y", alpha=0.25)
        reg.figure(QC_SECTION, "qc_group_qc_box", fig, "分组 QC 指标箱线图",
                   f"按分组展示 log10(文库大小) 与检测基因比例，样本 n={n_samples}；"
                   f"分组：{', '.join(f'{g}=n{int((groups == g).sum())}' for g in group_levels)}。",
                   "每个点是一个样本，箱体为四分位范围；组内离散度大或某组整体偏低提示批次/质量差异。",
                   "group-level boxplot + jitter of QC metrics",
                   {"groups": group_levels, "n_samples": n_samples})

    # 25. pairwise correlation distribution
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.2, 4.4))
        if len(pair_table):
            within = pair_table.loc[pair_table["same_group"], "pearson_vst"].to_numpy(dtype=float)
            between = pair_table.loc[~pair_table["same_group"], "pearson_vst"].to_numpy(dtype=float)
            bins_c = np.linspace(float(pair_table["pearson_vst"].min()),
                                 float(pair_table["pearson_vst"].max()), 30)
            if len(within):
                ax.hist(within, bins=bins_c, alpha=0.55, color=PALETTE[0], label=f"within group (n={len(within)})")
            if len(between):
                ax.hist(between, bins=bins_c, alpha=0.55, color=PALETTE[1], label=f"between group (n={len(between)})")
            ax.set_xlabel("Pairwise Pearson r (VST)")
            ax.set_ylabel("Number of sample pairs")
            ax.set_title("Distribution of pairwise sample correlations")
            ax.legend(frameon=False, fontsize=8)
            ax.grid(axis="y", alpha=0.25)
            caption_corr = (f"样本对 Pearson 相关分布（VST）：同组 {len(within)} 对（中位 "
                            f"{_fmt_num(float(np.median(within)) if len(within) else 0)}），"
                            f"异组 {len(between)} 对（中位 {_fmt_num(float(np.median(between)) if len(between) else 0)}）。")
        else:
            ax.text(0.5, 0.5, "n<2: no sample pairs", ha="center", va="center")
            caption_corr = "样本数 <2，无样本对相关分布。"
        reg.figure(QC_SECTION, "qc_corr_distribution", fig, "样本对相关性分布图", caption_corr,
                   "横轴为样本对 Pearson r，纵轴为样本对数；同组分布通常高于异组，"
                   "若异组与同组重叠过多提示分组效应弱或批次混杂。",
                   "histogram of pairwise Pearson correlations on VST",
                   {"n_pairs": int(len(pair_table))})

    # 26. library vs detected scatter
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.2, 4.6))
        ax.scatter(lib, detected, s=48, c=sample_colors, edgecolor="white", linewidth=0.5, zorder=3)
        for i, s in enumerate(samples):
            ax.annotate(s, (lib[i], detected[i]), textcoords="offset points", xytext=(4, 3),
                        fontsize=6.5, color=_INK)
        if n_samples > 2:
            try:
                slope, intercept = np.polyfit(np.log10(np.maximum(lib, 1.0)), detected, 1)
                xs = np.linspace(float(np.min(lib)), float(np.max(lib)), 50)
                ax.plot(xs, slope * np.log10(np.maximum(xs, 1.0)) + intercept,
                        color=_MUTED, linestyle="--", linewidth=0.9)
            except Exception:  # noqa: BLE001
                pass
        ax.set_xlabel("Library size (total counts)")
        ax.set_ylabel("Detected genes (count > 0)")
        ax.set_title("Library size vs detected genes")
        ax.grid(alpha=0.25)
        reg.figure(QC_SECTION, "qc_library_vs_detected", fig, "文库大小–检出基因数关系图",
                   f"每样本总计数与 count>0 检出基因数散点，样本 n={n_samples}；"
                   f"文库大小中位 {_fmt_int(np.median(lib))}，检出基因中位 {_fmt_int(np.median(detected))}；"
                   f"低深度样本 {int(flag_low_depth.sum())} 个。",
                   "每个点为一个样本并标注名称；正常情况下检出基因数随文库增大而增加并在高深度趋缓，"
                   "偏离趋势的点提示质量异常。",
                   "scatter of library size vs detected genes",
                   {"n_samples": n_samples, "low_depth_count": int(flag_low_depth.sum())})

    return {
        "outlier_samples": flagged_samples,
        "low_depth_samples": [samples[i] for i in range(n_samples) if flag_low_depth[i]],
        "low_detection_samples": [samples[i] for i in range(n_samples) if flag_low_detection[i]],
        "n_hvg": int(len(hvg)),
        "mean_gini": float(concentration["gini"].mean()),
        "pca_pc1_variance_pct": exp1,
        "pca_pc2_variance_pct": exp2,
        "n_samples": int(n_samples),
        "n_genes": int(n_genes),
        "group_levels": group_levels,
        "max_abs_correlation": float(np.max(corr_pearson.values[off_mask])) if n_samples > 1 else 1.0,
    }


# ---------------------------------------------------------------------------
# differential-expression helpers
# ---------------------------------------------------------------------------
def _gene_family(name: str, gene_id: str) -> str:
    name = str(name or "").strip()
    gid = str(gene_id or "").strip()
    if not name or name == gid or name in ("nan", "None", "NA"):
        return "Ensembl_ID_only"
    if name.startswith("mt-"):
        return "mitochondrial"
    if re.search(r"-ps\d*$", name):
        return "pseudogene"
    if re.match(r"^Gm\d+", name) or name.endswith("Rik"):
        return "predicted_or_lncRNA"
    base = re.match(r"^([A-Za-z]+)", name)
    if base and base.group(1):
        return base.group(1)
    return "Other"


def _pvalue_lambda(pvals: np.ndarray) -> float:
    p = np.asarray(pvals, dtype=float)
    p = p[np.isfinite(p)]
    p = p[(p > 0) & (p <= 1)]
    if len(p) < 5:
        return 1.0
    try:
        chi2_vals = stats.chi2.isf(p, 1)
        lam = float(np.median(chi2_vals) / stats.chi2.ppf(0.5, 1))
        return lam if math.isfinite(lam) and lam > 0 else 1.0
    except Exception:  # noqa: BLE001
        return 1.0


def _row_z(matrix: np.ndarray) -> np.ndarray:
    arr = np.asarray(matrix, dtype=float)
    mean = arr.mean(axis=1, keepdims=True)
    std = arr.std(axis=1, keepdims=True)
    return (arr - mean) / np.where(std == 0, 1.0, std)


def _gene_heatmap(plt, matrix: pd.DataFrame, row_labels: list[str], title: str,
                  cluster_rows: bool = True, vmin: float = -2.5, vmax: float = 2.5,
                  sample_group_colors: list[str] | None = None):
    """Draw a row-z-scored gene x sample heatmap (English title)."""
    n_rows, n_cols = matrix.shape
    values = matrix.to_numpy(dtype=float)
    z = _row_z(values)
    order = np.arange(n_rows)
    if cluster_rows and n_rows >= 2 and n_rows <= 4000:
        from scipy.cluster.hierarchy import leaves_list, linkage

        try:
            order = leaves_list(linkage(z, method="average", metric="euclidean"))
        except Exception:  # noqa: BLE001
            order = np.arange(n_rows)
    z_ord = z[order]
    fig_height = max(3.4, min(7.8, 0.13 * n_rows + 1.8))
    fig, ax = plt.subplots(figsize=(max(5.6, 0.34 * n_cols + 2.7), fig_height))
    im = ax.imshow(z_ord, aspect="auto", cmap=theme.diverging_cmap(), vmin=vmin, vmax=vmax,
                   interpolation="nearest")
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels(list(matrix.columns), rotation=90, fontsize=6.5)
    if n_rows <= 70:
        ax.set_yticks(np.arange(n_rows))
        ax.set_yticklabels([row_labels[i] for i in order], fontsize=max(4.0, min(6.5, 240.0 / max(n_rows, 1))))
    else:
        ax.set_yticks([])
        ax.set_ylabel(f"{n_rows} genes (labels suppressed)")
    if sample_group_colors:
        for tick, col in zip(ax.get_xticklabels(), sample_group_colors):
            tick.set_color(col)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.78, label="row z-score")
    return fig, z, order, ax


def _upset_figure(plt, sets: dict[str, set], title: str, max_intersections: int = 15):
    """Custom UpSet-like plot (no external upsetplot dependency)."""
    set_names = list(sets.keys())
    n_sets = len(set_names)
    if n_sets == 0:
        fig, ax = plt.subplots(figsize=(5.0, 3.0))
        ax.text(0.5, 0.5, "no sets", ha="center", va="center")
        ax.axis("off")
        return fig
    universe = sorted(set().union(*[sets[n] for n in set_names])) if set_names else []
    masks: dict[int, int] = {}
    for gene in universe:
        mask = 0
        for i, name in enumerate(set_names):
            if gene in sets[name]:
                mask |= 1 << i
        masks[mask] = masks.get(mask, 0) + 1
    entries = sorted(masks.items(), key=lambda kv: (-kv[1], -kv[0]))[:max_intersections]
    if not entries:
        entries = [(0, 0)]
    n_int = len(entries)
    fig_width = max(6.4, 0.52 * n_int + 3.2)
    fig_height = max(3.8, 0.36 * n_sets + 2.7)
    fig = plt.figure(figsize=(fig_width, fig_height))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, max(2.8, 0.5 * n_int)],
                          height_ratios=[1.9, max(1.0, 0.34 * n_sets)],
                          wspace=0.06, hspace=0.10)
    ax_left = fig.add_subplot(gs[1, 0])
    ax_matrix = fig.add_subplot(gs[1, 1])
    ax_top = fig.add_subplot(gs[0, 1])
    sizes = [len(sets[n]) for n in set_names]
    y_positions = np.arange(n_sets)[::-1]
    ax_left.barh(y_positions, sizes, color=PALETTE[0], height=0.62)
    ax_left.set_yticks(y_positions)
    ax_left.set_yticklabels(set_names, fontsize=7.5)
    ax_left.set_xlabel("Set size")
    ax_left.set_ylim(-0.7, n_sets - 0.3)
    ax_left.grid(axis="x", alpha=0.25)
    for y, size in zip(y_positions, sizes):
        ax_left.text(size, y, f" {int(size)}", va="center", fontsize=6.5)
    ax_top.set_xlim(-0.6, n_int - 0.4)
    counts = [c for _, c in entries]
    ax_top.bar(np.arange(n_int), counts, color=PALETTE[1], width=0.62)
    for x, c in enumerate(counts):
        ax_top.text(x, c, str(int(c)), ha="center", va="bottom", fontsize=6.5)
    ax_top.set_ylabel("Intersection size")
    ax_top.set_xticks([])
    ax_top.grid(axis="y", alpha=0.25)
    ax_matrix.set_xlim(-0.6, n_int - 0.4)
    ax_matrix.set_ylim(-0.7, n_sets - 0.3)
    ax_matrix.set_yticks([])
    ax_matrix.set_xticks(np.arange(n_int))
    ax_matrix.set_xticklabels([f"I{i + 1}" for i in range(n_int)], fontsize=6.5)
    ax_matrix.set_xlabel("Intersection")
    for x, (mask, _count) in enumerate(entries):
        active = [y_positions[i] for i in range(n_sets) if mask & (1 << i)]
        if active:
            if len(active) > 1:
                ax_matrix.plot([x, x], [min(active), max(active)], color=_MUTED, linewidth=1.0, zorder=1)
            ax_matrix.scatter([x] * len(active), active, s=26, color=_INK, zorder=3)
    for spine in ("top", "right", "left", "bottom"):
        ax_matrix.spines[spine].set_visible(False)
    ax_matrix.tick_params(axis="y", left=False)
    fig.suptitle(title, fontsize=theme.type_scale("title"))
    return fig


def _venn2_figure(plt, set1: set, set2: set, name1: str, name2: str, title: str):
    fig, ax = plt.subplots(figsize=(5.8, 4.7))
    from matplotlib.patches import Circle

    ax.add_patch(Circle((0.40, 0.5), 0.27, facecolor=PALETTE[0], alpha=0.35,
                        edgecolor=PALETTE[0], lw=1.2))
    ax.add_patch(Circle((0.60, 0.5), 0.27, facecolor=PALETTE[1], alpha=0.35,
                        edgecolor=PALETTE[1], lw=1.2))
    ax.text(0.29, 0.5, str(len(set1 - set2)), ha="center", va="center", fontsize=13, color=_INK)
    ax.text(0.71, 0.5, str(len(set2 - set1)), ha="center", va="center", fontsize=13, color=_INK)
    ax.text(0.50, 0.5, str(len(set1 & set2)), ha="center", va="center", fontsize=13, color=_INK)
    ax.text(0.30, 0.82, f"{name1} (n={len(set1)})", ha="center", fontsize=9, color=PALETTE[0])
    ax.text(0.70, 0.82, f"{name2} (n={len(set2)})", ha="center", fontsize=9, color=PALETTE[1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0.1, 0.95)
    ax.axis("off")
    ax.set_title(title)
    return fig


def _top_ranked(tested: pd.DataFrame, n: int, direction: int | None = None) -> pd.DataFrame:
    sub = tested
    if direction is not None and "lfc_num" in sub.columns:
        sub = sub[sub["lfc_num"] > 0] if direction > 0 else sub[sub["lfc_num"] < 0]
        sub = sub.sort_values(["lfc_num"], ascending=(direction < 0), kind="mergesort")
        return sub.head(n)
    return sub.sort_values(["padj_num", "pvalue_num", "abs_lfc", "gene_id"],
                           ascending=[True, True, False, True], kind="mergesort").head(n)


def _diff_deep(reg: _Registry, data: dict) -> dict:
    alpha, lfc_threshold, seed = data["alpha"], data["lfc_threshold"], data["seed"]
    labels, gene_names = data["labels"], data["gene_names"]
    groups, samples, vst = data["groups"], data["samples"], data["vst"]
    base_group_levels = _group_levels(groups)
    contrast_summaries: dict[str, dict] = {}
    contrast_primary_sets: dict[str, set] = {}
    contrast_up_sets: dict[str, set] = {}
    contrast_down_sets: dict[str, set] = {}
    all_sig_union: dict[str, dict] = {}

    def _group_means(ids: list[str], sample_order: list[str], group_order: list[str]) -> pd.DataFrame:
        sub = vst.reindex(index=ids, columns=sample_order).fillna(0.0)
        out = pd.DataFrame(index=ids)
        for g in group_order:
            cols = [s for s in sample_order if groups.get(s) == g]
            out[g] = sub[cols].mean(axis=1).to_numpy(dtype=float) if cols else np.nan
        out.index.name = "gene_id"
        return out

    def _standard_cols(frame: pd.DataFrame) -> pd.DataFrame:
        cols = ["rank", "gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE",
                "stat", "pvalue", "padj", "family", "passes_lfc", "direction", "class"]
        out = frame.copy()
        for col in cols:
            if col not in out.columns:
                out[col] = np.nan
        return out[cols]

    for contrast in data["contrasts"]:
        cid = contrast["id"]
        raw = data["differential"].get(cid)
        if raw is None or raw.empty:
            continue
        ref, target = contrast["reference"], contrast["target"]
        csid = _safe_id(cid)
        pair_label = f"{target} vs {ref}"

        tab = raw.copy().reset_index(drop=True)
        tab["gene_id"] = tab["gene_id"].astype(str)
        fallback_names = labels.reindex(tab["gene_id"]).fillna(tab["gene_id"]).to_numpy()
        current_names = tab["gene_name"].astype(str).str.strip() if "gene_name" in tab.columns else pd.Series(
            [""] * len(tab))
        tab["gene_name"] = np.where(current_names.isin(["", "nan", "None", "NA"]).to_numpy(),
                                    fallback_names, current_names.to_numpy())
        for col in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
            tab[col] = pd.to_numeric(tab[col], errors="coerce")
        tab["padj_num"] = tab["padj"].fillna(1.0)
        tab["pvalue_num"] = tab["pvalue"].fillna(1.0)
        tab["lfc_num"] = tab["log2FoldChange"].fillna(0.0)
        tab["baseMean_num"] = tab["baseMean"].fillna(0.0)
        tab["stat_num"] = tab["stat"].fillna(0.0)
        tab["abs_lfc"] = tab["lfc_num"].abs()
        tab["family"] = [_gene_family(n, g) for n, g in zip(tab["gene_name"], tab["gene_id"])]
        tested_mask = tab["pvalue"].notna() | tab["padj"].notna()
        if not tested_mask.any():
            tested_mask = pd.Series(True, index=tab.index)
        tested = tab.loc[tested_mask].copy()
        tested = tested.sort_values(["padj_num", "pvalue_num", "abs_lfc", "gene_id"],
                                    ascending=[True, True, False, True], kind="mergesort").reset_index(drop=True)
        tested.insert(0, "rank", np.arange(1, len(tested) + 1))
        n_tested = int(len(tested))
        padj_arr = tested["padj_num"].to_numpy(dtype=float)
        lfc_arr = tested["lfc_num"].to_numpy(dtype=float)
        abs_lfc_arr = tested["abs_lfc"].to_numpy(dtype=float)
        pval_arr = tested["pvalue_num"].to_numpy(dtype=float)

        sig_mask = padj_arr < alpha
        fc_mask = abs_lfc_arr >= lfc_threshold
        both_mask = sig_mask & fc_mask
        up_mask = sig_mask & (lfc_arr > 0)
        down_mask = sig_mask & (lfc_arr < 0)
        n_sig = int(sig_mask.sum())
        n_both = int(both_mask.sum())
        n_up = int(up_mask.sum())
        n_down = int(down_mask.sum())
        n_up_both = int((up_mask & fc_mask).sum())
        n_down_both = int((down_mask & fc_mask).sum())
        n_lfc_only = int((~sig_mask & fc_mask).sum())

        def _annotate(frame: pd.DataFrame) -> pd.DataFrame:
            out = frame.copy()
            pm = out["padj_num"].to_numpy(dtype=float) < alpha
            fm = out["abs_lfc"].to_numpy(dtype=float) >= lfc_threshold
            lm = out["lfc_num"].to_numpy(dtype=float)
            cls = np.full(len(out), "ns", dtype=object)
            cls[pm & fm & (lm > 0)] = "up_both"
            cls[pm & fm & (lm < 0)] = "down_both"
            cls[pm & ~fm & (lm > 0)] = "up_padj_only"
            cls[pm & ~fm & (lm < 0)] = "down_padj_only"
            cls[~pm & fm & (lm > 0)] = "up_lfc_only"
            cls[~pm & fm & (lm < 0)] = "down_lfc_only"
            out["passes_lfc"] = fm
            out["direction"] = np.where(lm > 0, "up", np.where(lm < 0, "down", "none"))
            out["class"] = cls
            return out

        sig_df = _annotate(tested.loc[sig_mask].copy())
        both_df = _annotate(tested.loc[both_mask].copy())
        up_df = _annotate(tested.loc[up_mask].copy()).sort_values(
            ["lfc_num", "gene_id"], ascending=[False, True], kind="mergesort")
        down_df = _annotate(tested.loc[down_mask].copy()).sort_values(
            ["lfc_num", "gene_id"], ascending=[True, True], kind="mergesort")
        top_df = _annotate(tested.head(min(100, n_tested)).copy())

        # effective visualisation set (documented rule)
        if len(both_df) >= 3:
            vis_df = both_df.sort_values(["padj_num", "pvalue_num", "abs_lfc", "gene_id"],
                                         ascending=[True, True, False, True],
                                         kind="mergesort").reset_index(drop=True)
            vis_rule = "dual_threshold"
        elif n_sig >= 3:
            vis_df = sig_df.sort_values(["padj_num", "pvalue_num", "abs_lfc", "gene_id"],
                                        ascending=[True, True, False, True],
                                        kind="mergesort").reset_index(drop=True)
            vis_rule = "padj_only_fallback"
        else:
            vis_df = tested.head(min(30, n_tested)).copy().reset_index(drop=True)
            vis_rule = "top_ranked_fallback"
        vis_ids = vis_df["gene_id"].astype(str).tolist()
        if not vis_ids:
            continue

        group_order = [g for g in [ref, target] if g in base_group_levels]
        group_order += [g for g in base_group_levels if g not in group_order]
        sample_order_de = [s for g in group_order for s in samples if groups.get(s, g) == g]
        sample_order_de += [s for s in samples if s not in sample_order_de]
        group_color = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(group_order)}
        group_colors_de = [PALETTE[group_order.index(groups.get(s, "all")) % len(PALETTE)]
                           if groups.get(s, "all") in group_order else PALETTE[0]
                           for s in sample_order_de]

        # per-contrast tables: significant lists
        reg.table(DE_SECTION, f"{csid}_significant_all", _standard_cols(sig_df),
                  f"显著差异基因总表：{pair_label}",
                  f"{pair_label}；检验基因 {n_tested} 个；padj < {alpha:g} 的显著基因 {n_sig} 个"
                  f"（上调 {n_up}、下调 {n_down}），其中同时满足 |log2FC| ≥ {lfc_threshold:g} 的 "
                  f"{n_both} 个（上调 {n_up_both}、下调 {n_down_both}）；passes_lfc 列标记是否通过倍数阈值。",
                  "按检验校正后 P 值（padj）升序排列，包含标准差异列、方向与分类。",
                  "input differential model (padj < alpha; direction by log2FoldChange sign)",
                  {"contrast": cid, "reference": ref, "target": target, "alpha": alpha,
                   "lfc_threshold": lfc_threshold, "n_tested": n_tested, "n_significant": n_sig,
                   "n_up": n_up, "n_down": n_down, "n_both": n_both})
        reg.table(DE_SECTION, f"{csid}_significant_up", _standard_cols(up_df),
                  f"显著上调基因表：{pair_label}",
                  f"{pair_label}；padj < {alpha:g} 且 log2FoldChange > 0 的上调基因 {n_up} 个，"
                  f"其中 |log2FC| ≥ {lfc_threshold:g} 的 {n_up_both} 个；按 log2FC 降序。",
                  "按 log2FoldChange 从高到低排序；包含标准列与是否通过倍数阈值。",
                  "input differential model: padj < alpha and log2FoldChange > 0",
                  {"contrast": cid, "alpha": alpha, "lfc_threshold": lfc_threshold,
                   "n_up": n_up, "n_up_both": n_up_both})
        reg.table(DE_SECTION, f"{csid}_significant_down", _standard_cols(down_df),
                  f"显著下调基因表：{pair_label}",
                  f"{pair_label}；padj < {alpha:g} 且 log2FoldChange < 0 的下调基因 {n_down} 个，"
                  f"其中 |log2FC| ≥ {lfc_threshold:g} 的 {n_down_both} 个；按 log2FC 升序。",
                  "按 log2FoldChange 从低到高排序；包含标准列与是否通过倍数阈值。",
                  "input differential model: padj < alpha and log2FoldChange < 0",
                  {"contrast": cid, "alpha": alpha, "lfc_threshold": lfc_threshold,
                   "n_down": n_down, "n_down_both": n_down_both})
        reg.table(DE_SECTION, f"{csid}_double_threshold", _standard_cols(both_df),
                  f"双阈值差异基因表：{pair_label}",
                  f"{pair_label}；同时满足 padj < {alpha:g} 且 |log2FC| ≥ {lfc_threshold:g} 的基因 "
                  f"{n_both} 个（上调 {n_up_both}、下调 {n_down_both}）。",
                  "按 padj 升序排列；该表为严格双阈值口径。",
                  "input differential model: padj < alpha AND |log2FC| >= lfc_threshold",
                  {"contrast": cid, "alpha": alpha, "lfc_threshold": lfc_threshold,
                   "n_both": n_both, "n_up_both": n_up_both, "n_down_both": n_down_both})
        reg.table(DE_SECTION, f"{csid}_top_genes", _standard_cols(top_df),
                  f"Top 差异基因排序表：{pair_label}",
                  f"{pair_label}；按 padj、pvalue 与 |log2FC| 排序取前 {len(top_df)} 个基因"
                  f"（检验基因总数 {n_tested}）；首个基因 "
                  f"{top_df.iloc[0]['gene_name'] or top_df.iloc[0]['gene_id']}（padj="
                  f"{_fmt_num(float(top_df.iloc[0]['padj_num']))}，log2FC="
                  f"{_fmt_num(float(top_df.iloc[0]['lfc_num']))}）。",
                  "rank=1 为最显著基因；direction 为 log2FC 方向，class 为阈值分区。",
                  "ranked by (padj, pvalue, |log2FC|, gene_id)",
                  {"contrast": cid, "n_top": int(len(top_df)), "n_tested": n_tested,
                   "alpha": alpha, "lfc_threshold": lfc_threshold})

        # threshold sensitivity table
        alpha_levels = sorted(set([0.01, 0.05, 0.1, 0.25, float(alpha)]))
        lfc_levels = sorted(set([0.0, 0.5, 1.0, 1.5, 2.0, float(lfc_threshold)]))
        sens_rows = []
        for a_level in alpha_levels:
            a_sig = padj_arr < a_level
            for lf in lfc_levels:
                m = a_sig & (abs_lfc_arr >= lf)
                sens_rows.append({
                    "alpha": float(a_level), "lfc_threshold": float(lf),
                    "n_tested": n_tested, "n_padj": int(a_sig.sum()),
                    "n_significant": int(m.sum()),
                    "n_up": int((m & (lfc_arr > 0)).sum()),
                    "n_down": int((m & (lfc_arr < 0)).sum()),
                    "n_lfc_only": int((~a_sig & (abs_lfc_arr >= lf)).sum()),
                    "fraction_tested": float(m.sum() / max(n_tested, 1)),
                })
        sensitivity = pd.DataFrame(sens_rows, columns=[
            "alpha", "lfc_threshold", "n_tested", "n_padj", "n_significant", "n_up",
            "n_down", "n_lfc_only", "fraction_tested"])
        reg.table(DE_SECTION, f"{csid}_threshold_sensitivity", sensitivity,
                  f"阈值敏感性表：{pair_label}",
                  f"{pair_label}；{len(alpha_levels)} 个 padj 阈值 × {len(lfc_levels)} 个 "
                  f"|log2FC| 阈值组合下的显著基因数（检验基因 {n_tested} 个）；"
                  f"当前阈值（padj<{alpha:g} 且 |log2FC|≥{lfc_threshold:g}）为 {n_both} 个。",
                  "每行一个阈值组合；n_significant 为 padj<alpha 且 |log2FC|≥lfc_threshold 的基因数。",
                  "threshold grid sensitivity on input differential table",
                  {"contrast": cid, "alpha_levels": alpha_levels, "lfc_levels": lfc_levels,
                   "n_tested": n_tested})

        # k-means clustering on effective visualisation set
        vst_vis = vst.reindex(index=vis_ids, columns=sample_order_de).fillna(0.0)
        z_vis = _row_z(vst_vis.to_numpy(dtype=float))
        n_clusters = int(min(6, len(vis_ids)))
        if n_clusters >= 2 and z_vis.shape[1] >= 1:
            from sklearn.cluster import KMeans

            try:
                km = KMeans(n_clusters=n_clusters, n_init=10, random_state=seed, algorithm="lloyd")
                raw_clusters = km.fit_predict(z_vis)
            except Exception:  # noqa: BLE001
                raw_clusters = np.arange(len(vis_ids)) % n_clusters
            mean_lfc_by_cluster = [float(vis_df.loc[raw_clusters == c, "lfc_num"].mean())
                                   for c in range(n_clusters)]
            cluster_order = sorted(range(n_clusters),
                                   key=lambda c: (-mean_lfc_by_cluster[c], c))
            remap = {old: idx + 1 for idx, old in enumerate(cluster_order)}
            cluster_ids = np.array([remap[int(c)] for c in raw_clusters], dtype=int)
        else:
            cluster_ids = np.ones(len(vis_ids), dtype=int)
        vis_df = vis_df.copy()
        vis_df["cluster"] = cluster_ids
        vis_z = pd.DataFrame(z_vis, index=vis_ids, columns=sample_order_de)
        gmeans_vis = _group_means(vis_ids, sample_order_de, group_order)
        vis_df["mean_row_z"] = vis_z.mean(axis=1).reindex(vis_df["gene_id"]).to_numpy(dtype=float)
        for g in group_order:
            vis_df[f"mean_{_safe_id(g)}"] = gmeans_vis[g].reindex(vis_df["gene_id"]).to_numpy(dtype=float)
        cluster_df = vis_df[[
            "rank", "gene_id", "gene_name", "cluster", "baseMean", "log2FoldChange",
            "lfcSE", "stat", "pvalue", "padj", "family", "mean_row_z"]].copy()
        for g in group_order:
            cluster_df[f"mean_{_safe_id(g)}"] = vis_df[f"mean_{_safe_id(g)}"]
        cluster_df = cluster_df.sort_values(["cluster", "rank"], ascending=[True, True],
                                            kind="mergesort")
        reg.table(DE_SECTION, f"{csid}_kmeans_clusters", cluster_df.reset_index(drop=True),
                  f"K-means 聚类基因表：{pair_label}",
                  f"{pair_label}；在有效差异基因集合（{len(vis_ids)} 个基因，规则={vis_rule}）上"
                  f"对行 z 分数做 k-means（k={n_clusters}，seed={seed}）；各簇基因数："
                  + "，".join(f"C{c}={int((cluster_ids == c).sum())}" for c in range(1, n_clusters + 1)) + "。",
                  "按 cluster 与 rank 排序；mean_<group> 为该基因在组内的平均 VST 表达，mean_row_z 为行 z 均值。",
                  "k-means (k=min(6, n_genes), n_init=10, Lloyd) on row z-scored VST expression",
                  {"contrast": cid, "n_genes": len(vis_ids), "n_clusters": n_clusters,
                   "seed": seed, "visualisation_set_rule": vis_rule, "alpha": alpha,
                   "lfc_threshold": lfc_threshold})
        center_rows = []
        cluster_color_profiles = {}
        for c in range(1, n_clusters + 1):
            ids_c = vis_df["gene_id"].to_numpy()[cluster_ids == c]
            prof_c = vis_z.loc[ids_c].mean(axis=0).to_numpy(dtype=float) if len(ids_c) else np.zeros(
                len(sample_order_de))
            cluster_color_profiles[c] = prof_c
            sub_c = vis_df.loc[cluster_ids == c]
            center = {
                "cluster": c, "n_genes": int(len(ids_c)),
                "mean_log2FoldChange": float(sub_c["lfc_num"].mean()) if len(sub_c) else 0.0,
                "n_up": int((sub_c["lfc_num"] > 0).sum()), "n_down": int((sub_c["lfc_num"] < 0).sum()),
                "mean_row_z": float(sub_c["mean_row_z"].mean()) if len(sub_c) else 0.0,
            }
            for g in group_order:
                center[f"mean_{_safe_id(g)}"] = float(gmeans_vis.loc[ids_c, g].mean()) if len(ids_c) else 0.0
            top_names = sub_c.sort_values(["lfc_num"], ascending=False, key=lambda s: s.abs(),
                                          kind="mergesort")["gene_name"].fillna("").astype(str).head(5).tolist()
            center["top_genes"] = ",".join([x for x in top_names if x])
            center_rows.append(center)
        centers_df = pd.DataFrame(center_rows)
        base_center_cols = ["cluster", "n_genes", "mean_log2FoldChange", "n_up", "n_down",
                            "mean_row_z"] + [f"mean_{_safe_id(g)}" for g in group_order] + ["top_genes"]
        centers_df = centers_df.reindex(columns=base_center_cols)
        reg.table(DE_SECTION, f"{csid}_kmeans_centers", centers_df,
                  f"K-means 聚类中心汇总表：{pair_label}",
                  f"{pair_label}；{n_clusters} 个 k-means 簇的基因数、平均 log2FC、上/下调基因数与组均值。",
                  "每簇一行；top_genes 为该簇 |log2FC| 前 5 的基因名。",
                  "cluster summary of k-means on row z-scored VST expression",
                  {"contrast": cid, "n_clusters": n_clusters, "seed": seed})

        # family classification
        fam_source_ids = tested.loc[sig_mask, "gene_id"].astype(str)
        if len(fam_source_ids) == 0:
            fam_source_ids = vis_df["gene_id"].astype(str)
        fam_source_mask = tested["gene_id"].astype(str).isin(set(fam_source_ids))
        family_tab = tested[["gene_id", "family", "lfc_num"]].copy()
        family_tab["is_sig"] = fam_source_mask
        family_tab["is_up"] = family_tab["is_sig"] & (family_tab["lfc_num"] > 0)
        family_tab["is_down"] = family_tab["is_sig"] & (family_tab["lfc_num"] < 0)
        fam_agg = family_tab.groupby("family", dropna=False).agg(
            n_genes_bg=("gene_id", "size"), n_sig=("is_sig", "sum"),
            n_up=("is_up", "sum"), n_down=("is_down", "sum")).reset_index()
        fam_agg["n_sig"] = fam_agg["n_sig"].astype(int)
        fam_agg["n_up"] = fam_agg["n_up"].astype(int)
        fam_agg["n_down"] = fam_agg["n_down"].astype(int)
        total_sig_class = max(int(fam_agg["n_sig"].sum()), 1)
        total_bg = max(int(fam_agg["n_genes_bg"].sum()), 1)
        fam_agg["frac_of_sig"] = fam_agg["n_sig"] / total_sig_class
        fam_agg["frac_of_bg"] = fam_agg["n_genes_bg"] / total_bg
        fam_agg["enrichment_ratio"] = fam_agg["frac_of_sig"] / np.maximum(fam_agg["frac_of_bg"], 1e-12)
        fam_agg = fam_agg.sort_values(["n_sig", "family"], ascending=[False, True], kind="mergesort")
        top_fams = fam_agg.head(14)
        rest_fams = fam_agg.iloc[14:]
        if len(rest_fams):
            other_row = {
                "family": "Other", "n_genes_bg": int(rest_fams["n_genes_bg"].sum()),
                "n_sig": int(rest_fams["n_sig"].sum()), "n_up": int(rest_fams["n_up"].sum()),
                "n_down": int(rest_fams["n_down"].sum()),
                "frac_of_sig": float(rest_fams["n_sig"].sum() / total_sig_class),
                "frac_of_bg": float(rest_fams["n_genes_bg"].sum() / total_bg),
                "enrichment_ratio": float((rest_fams["n_sig"].sum() / total_sig_class)
                                          / max(rest_fams["n_genes_bg"].sum() / total_bg, 1e-12)),
            }
            fam_agg_display = pd.concat([top_fams, pd.DataFrame([other_row])], ignore_index=True)
        else:
            fam_agg_display = top_fams.reset_index(drop=True)
        reg.table(DE_SECTION, f"{csid}_family_classification", fam_agg_display,
                  f"差异基因家族分类表：{pair_label}",
                  f"{pair_label}；按基因名家族/类型对显著基因（{int(fam_source_mask.sum())} 个）"
                  f"与全部检验基因（{n_tested} 个）分类，展示前 {min(14, len(fam_agg))} 个家族"
                  + (" + Other" if len(rest_fams) else "") + "；未注释 ID 归为 Ensembl_ID_only。",
                  "每行一个基因家族；n_sig 为该家族显著基因数，enrichment_ratio=(n_sig/总显著)/(背景占比)。",
                  "gene family inferred from gene symbol prefix / type; background all tested genes",
                  {"contrast": cid, "n_families_total": int(len(fam_agg)),
                   "n_significant_used": int(fam_source_mask.sum()), "n_tested": n_tested})

        # partitions
        partition_defs = [
            ("up_both", f"padj < {alpha:g} & log2FC >= {lfc_threshold:g}",
             int((up_mask & fc_mask).sum())),
            ("down_both", f"padj < {alpha:g} & log2FC <= -{lfc_threshold:g}",
             int((down_mask & fc_mask).sum())),
            ("up_padj_only", f"padj < {alpha:g} & 0 < log2FC < {lfc_threshold:g}",
             int((up_mask & ~fc_mask).sum())),
            ("down_padj_only", f"padj < {alpha:g} & -{lfc_threshold:g} < log2FC < 0",
             int((down_mask & ~fc_mask).sum())),
            ("lfc_only", f"padj >= {alpha:g} & |log2FC| >= {lfc_threshold:g}", n_lfc_only),
            ("ns", f"padj >= {alpha:g} & |log2FC| < {lfc_threshold:g}",
             int((~sig_mask & ~fc_mask).sum())),
        ]
        partition_df = pd.DataFrame([
            {"partition": name, "definition": definition, "n_genes": int(cnt),
             "percent_of_tested": float(100.0 * cnt / max(n_tested, 1))}
            for name, definition, cnt in partition_defs
        ], columns=["partition", "definition", "n_genes", "percent_of_tested"])
        reg.table(DE_SECTION, f"{csid}_partition_counts", partition_df,
                  f"火山图分区统计表：{pair_label}",
                  f"{pair_label}；按 padj<{alpha:g} 与 |log2FC|≥{lfc_threshold:g} 将 {n_tested} 个"
                  f"检验基因分为 6 区：上/下调双阈值各 {n_up_both}/{n_down_both}，"
                  f"仅 padj 显著各 {int((up_mask & ~fc_mask).sum())}/{int((down_mask & ~fc_mask).sum())}，"
                  f"仅倍数 {n_lfc_only}，不显著 {int((~sig_mask & ~fc_mask).sum())}。",
                  "按分区一行；n_genes 为基因数，percent_of_tested 为占检验基因百分比。",
                  "volcano threshold partition counts",
                  {"contrast": cid, "alpha": alpha, "lfc_threshold": lfc_threshold,
                   "n_tested": n_tested})

        # p-value summary
        lam = _pvalue_lambda(pval_arr)
        n_p005 = int((pval_arr < 0.05).sum())
        pval_summary = pd.DataFrame([
            {"metric": "n_tested", "value": float(n_tested)},
            {"metric": "n_padj_significant", "value": float(n_sig)},
            {"metric": "n_p_below_0.05", "value": float(n_p005)},
            {"metric": "expected_p_below_0.05", "value": float(0.05 * n_tested)},
            {"metric": "lambda_genomic_inflation", "value": float(lam)},
            {"metric": "min_padj", "value": float(np.min(padj_arr)) if n_tested else 1.0},
            {"metric": "min_pvalue", "value": float(np.min(pval_arr)) if n_tested else 1.0},
            {"metric": "alpha", "value": float(alpha)},
            {"metric": "lfc_threshold", "value": float(lfc_threshold)},
        ])
        reg.table(DE_SECTION, f"{csid}_pvalue_summary", pval_summary,
                  f"P 值分布摘要表：{pair_label}",
                  f"{pair_label}；检验基因 {n_tested} 个，p<0.05 的 {n_p005} 个"
                  f"（均匀零假设期望 {0.05 * n_tested:.1f} 个），基因组膨胀因子 lambda={lam:.3f}，"
                  f"padj<{alpha:g} 的显著基因 {n_sig} 个。",
                  "按指标一行；lambda 为卡方中位数与期望中位数之比，接近 1 表示无明显膨胀。",
                  "p-value diagnostics: chi-square median inflation factor",
                  {"contrast": cid, "n_tested": n_tested, "lambda": lam})

        # DEG correlation matrix (top effective genes)
        corr_ids = vis_df["gene_id"].astype(str).head(min(30, len(vis_df))).tolist()
        vst_corr_sub = vst.reindex(index=corr_ids, columns=sample_order_de).fillna(0.0)
        deg_corr_arr = vst_corr_sub.T.corr(method="pearson").reindex(
            index=corr_ids, columns=corr_ids).fillna(0.0).to_numpy(dtype=float, copy=True)
        np.fill_diagonal(deg_corr_arr, 1.0)
        deg_corr = pd.DataFrame(deg_corr_arr, index=corr_ids, columns=corr_ids)
        deg_corr_tab = deg_corr.copy()
        deg_corr_tab.insert(0, "gene_id", deg_corr_tab.index.astype(str))
        reg.table(DE_SECTION, f"{csid}_deg_correlation", deg_corr_tab.reset_index(drop=True),
                  f"差异基因相关性矩阵表：{pair_label}",
                  f"{pair_label}；取有效差异基因集前 {len(corr_ids)} 个基因，基于 {len(sample_order_de)} 个"
                  f"样本的 VST 表达计算基因间 Pearson 相关；非对角相关中位 "
                  f"{_fmt_num(float(np.median(deg_corr.values[~np.eye(len(corr_ids), dtype=bool)])) if len(corr_ids) > 1 else 1.0)}。",
                  "行列均为基因 ID；对角为 1，颜色越暖相关越高；用于识别共调控模块。",
                  "pairwise Pearson correlation of genes across samples (VST)",
                  {"contrast": cid, "n_genes": len(corr_ids), "n_samples": len(sample_order_de)})

        # core gene box statistics (top 40 effective differential genes)
        core_n = int(min(40, len(vis_df)))
        core_df = vis_df.head(core_n).copy().reset_index(drop=True)
        ref_samples = [s for s in sample_order_de if groups.get(s) == ref]
        target_samples = [s for s in sample_order_de if groups.get(s) == target]
        if not ref_samples and group_order:
            ref_samples = [s for s in sample_order_de if groups.get(s) == group_order[0]]
        if not target_samples:
            second = group_order[1] if len(group_order) > 1 else (group_order[0] if group_order else None)
            target_samples = [s for s in sample_order_de if groups.get(s) == second]
        box_rows = []
        for rank_i, row in core_df.iterrows():
            gid = str(row["gene_id"])
            values_ref = vst.loc[gid, ref_samples].to_numpy(dtype=float) if gid in vst.index else np.zeros(len(ref_samples))
            values_tgt = vst.loc[gid, target_samples].to_numpy(dtype=float) if gid in vst.index else np.zeros(len(target_samples))
            t_stat, t_p = 0.0, 1.0
            if len(values_ref) >= 2 and len(values_tgt) >= 2:
                if float(np.var(values_ref, ddof=1) + np.var(values_tgt, ddof=1)) > 0:
                    tt = stats.ttest_ind(values_tgt, values_ref, equal_var=False)
                    t_stat = float(tt.statistic) if np.isfinite(tt.statistic) else 0.0
                    t_p = float(tt.pvalue) if np.isfinite(tt.pvalue) else 1.0
                else:
                    t_stat, t_p = 0.0, 1.0
            box_row = {
                "rank": int(rank_i + 1), "gene_id": gid,
                "gene_name": str(row["gene_name"]),
                "cluster": int(row["cluster"]),
                "log2FoldChange": float(row["lfc_num"]),
                "padj": float(row["padj_num"]),
                "pvalue": float(row["pvalue_num"]),
                "baseMean": float(row["baseMean_num"]),
                "n_reference": int(len(values_ref)), "n_target": int(len(values_tgt)),
                "reference_mean_vst": float(np.mean(values_ref)) if len(values_ref) else 0.0,
                "reference_median_vst": float(np.median(values_ref)) if len(values_ref) else 0.0,
                "target_mean_vst": float(np.mean(values_tgt)) if len(values_tgt) else 0.0,
                "target_median_vst": float(np.median(values_tgt)) if len(values_tgt) else 0.0,
                "ttest_stat": t_stat, "ttest_pvalue": t_p,
                "direction": str(row["direction"]),
            }
            for g in group_order:
                cols_g = [s for s in sample_order_de if groups.get(s) == g]
                box_row[f"mean_{_safe_id(g)}"] = float(
                    vst.loc[gid, cols_g].mean()) if cols_g and gid in vst.index else 0.0
            box_rows.append(box_row)
        box_stats = pd.DataFrame(box_rows)
        reg.table(DE_SECTION, f"{csid}_core_gene_box_stats", box_stats,
                  f"核心差异基因单基因统计表：{pair_label}",
                  f"{pair_label}；取有效差异基因集（{vis_rule}）前 {core_n} 个基因，"
                  f"给出 {ref} 与 {target} 两组 VST 均值/中位数及 Welch t 检验（双尾）；"
                  f"参考组 n={len(ref_samples)}，目标组 n={len(target_samples)}；"
                  f"其中 t 检验 p<0.05 的基因 {int((box_stats['ttest_pvalue'] < 0.05).sum()) if len(box_stats) else 0} 个。",
                  "每行一个基因，对应同序号的单基因箱线图；ttest_pvalue 为两组 VST 表达 Welch t 检验 p 值，"
                  "model_padj 为输入差异模型的校正 P 值。",
                  "Welch t-test on VST expression between target and reference; input model padj",
                  {"contrast": cid, "reference": ref, "target": target, "n_core_genes": core_n,
                   "n_reference": len(ref_samples), "n_target": len(target_samples),
                   "test": "Welch t-test (two-sided) on VST"})

        # single-gene summary table (all genes)
        rank_map = tested.set_index("gene_id")["rank"]
        tested_ids = set(tested["gene_id"].astype(str))
        sig_set = set(tested.loc[sig_mask, "gene_id"].astype(str))
        both_set = set(tested.loc[both_mask, "gene_id"].astype(str))
        up_set = set(tested.loc[up_mask, "gene_id"].astype(str))
        down_set = set(tested.loc[down_mask, "gene_id"].astype(str))
        all_ids = tab["gene_id"].astype(str).tolist()
        gmeans_all = _group_means(all_ids, sample_order_de, group_order)
        tested_bool = tab["gene_id"].astype(str).isin(tested_ids).to_numpy()
        sig_bool = tab["gene_id"].astype(str).isin(sig_set).to_numpy()
        both_bool = tab["gene_id"].astype(str).isin(both_set).to_numpy()
        lfc_all = tab["lfc_num"].to_numpy(dtype=float)
        padj_all = tab["padj"].to_numpy(dtype=float)
        pval_all = tab["pvalue"].to_numpy(dtype=float)
        cls_all = np.where(~tested_bool, "untested", "ns").astype(object)
        pm_a = padj_all < alpha
        fm_a = np.abs(lfc_all) >= lfc_threshold
        cls_all[tested_bool & pm_a & fm_a & (lfc_all > 0)] = "up_both"
        cls_all[tested_bool & pm_a & fm_a & (lfc_all < 0)] = "down_both"
        cls_all[tested_bool & pm_a & ~fm_a & (lfc_all > 0)] = "up_padj_only"
        cls_all[tested_bool & pm_a & ~fm_a & (lfc_all < 0)] = "down_padj_only"
        cls_all[tested_bool & ~pm_a & fm_a & (lfc_all > 0)] = "up_lfc_only"
        cls_all[tested_bool & ~pm_a & fm_a & (lfc_all < 0)] = "down_lfc_only"
        dir_all = np.where(sig_bool & (lfc_all > 0), "up",
                           np.where(sig_bool & (lfc_all < 0), "down", "none"))
        summary_frame = pd.DataFrame({
            "rank": tab["gene_id"].astype(str).map(rank_map),
            "gene_id": all_ids,
            "gene_name": tab["gene_name"].astype(str),
            "baseMean": tab["baseMean"], "log2FoldChange": tab["log2FoldChange"],
            "lfcSE": tab["lfcSE"], "stat": tab["stat"], "pvalue": tab["pvalue"],
            "padj": tab["padj"],
            "tested": tested_bool,
            "significant_padj": sig_bool,
            "passes_lfc": fm_a,
            "significant_both": both_bool,
            "direction": dir_all,
            "class": cls_all,
            "family": tab["family"],
        })
        for g in group_order:
            summary_frame[f"mean_{_safe_id(g)}"] = gmeans_all[g].reindex(all_ids).to_numpy(dtype=float)
        fill_rank = pd.Series(len(tested) + 1 + np.arange(len(summary_frame)),
                              index=summary_frame.index, dtype=float)
        summary_frame["_sort_rank"] = summary_frame["rank"].fillna(fill_rank)
        summary_frame = summary_frame.sort_values(
            ["_sort_rank", "gene_id"], ascending=[True, True], kind="mergesort").drop(
                columns=["_sort_rank"]).reset_index(drop=True)
        reg.table(DE_SECTION, f"{csid}_gene_summary", summary_frame,
                  f"单基因汇总表：{pair_label}",
                  f"{pair_label}；全部 {len(summary_frame)} 个基因（其中进入检验 {n_tested} 个，"
                  f"padj<{alpha:g} 的 {n_sig} 个；上调 {n_up}、下调 {n_down}）；"
                  f"包含差异统计、阈值标记、方向/分区与组平均 VST 表达。",
                  "按检验排名排序；tested 表示进入差异检验；significant_padj=padj<alpha，"
                  "passes_lfc=|log2FC|≥阈值，significant_both 为两者同时满足。",
                  "per-gene summary of input differential model",
                  {"contrast": cid, "n_genes": int(len(summary_frame)), "n_tested": n_tested,
                   "alpha": alpha, "lfc_threshold": lfc_threshold})

        # threshold / direction sets and pairwise overlaps
        threshold_levels = sorted(set([0.05, 0.1, 0.25, float(alpha)]))
        set_defs: dict[str, tuple[str, set[str]]] = {
            "up_padj": (f"padj < {alpha:g} & log2FC > 0", up_set),
            "down_padj": (f"padj < {alpha:g} & log2FC < 0", down_set),
        }
        for t_level in threshold_levels:
            set_defs[f"padj<{t_level:g}"] = (
                f"padj < {t_level:g}",
                set(tested.loc[padj_arr < t_level, "gene_id"].astype(str)))
        if n_both > 0:
            set_defs[f"both_padj{lfc_threshold:g}"] = (
                f"padj < {alpha:g} & |log2FC| >= {lfc_threshold:g}", both_set)
        set_names_ordered = list(set_defs.keys())
        sets_table = pd.DataFrame([
            {"set_name": name, "definition": set_defs[name][0], "n_genes": len(set_defs[name][1])}
            for name in set_names_ordered
        ], columns=["set_name", "definition", "n_genes"])
        reg.table(DE_SECTION, f"{csid}_threshold_sets", sets_table,
                  f"阈值/方向基因集合表：{pair_label}",
                  f"{pair_label}；定义 up/down 与多阈值 padj 集合，共 {len(set_names_ordered)} 个集合："
                  + "；".join(f"{r['set_name']}={int(r['n_genes'])}" for _, r in sets_table.iterrows()) + "。",
                  "每行一个集合；definition 给出集合定义，n_genes 为集合大小。",
                  "threshold and direction gene sets from input differential table",
                  {"contrast": cid, "set_names": set_names_ordered, "alpha": alpha,
                   "thresholds": threshold_levels, "lfc_threshold": lfc_threshold})
        overlap_rows = []
        for i, name_a in enumerate(set_names_ordered):
            for name_b in set_names_ordered[i + 1:]:
                sa, sb = set_defs[name_a][1], set_defs[name_b][1]
                inter = len(sa & sb)
                union = len(sa | sb)
                overlap_rows.append({
                    "set_a": name_a, "set_b": name_b, "size_a": len(sa), "size_b": len(sb),
                    "intersection": inter, "union": union,
                    "jaccard": float(inter / union) if union > 0 else 0.0,
                })
        set_overlaps = pd.DataFrame(overlap_rows, columns=[
            "set_a", "set_b", "size_a", "size_b", "intersection", "union", "jaccard"])
        reg.table(DE_SECTION, f"{csid}_set_overlaps", set_overlaps,
                  f"基因集合两两重叠表：{pair_label}",
                  f"{pair_label}；{len(set_names_ordered)} 个集合的 {len(set_overlaps)} 个两两比较，"
                  f"最大交集 {int(set_overlaps['intersection'].max()) if len(set_overlaps) else 0}，"
                  f"最大 Jaccard={_fmt_num(float(set_overlaps['jaccard'].max()) if len(set_overlaps) else 0.0)}。",
                  "每行一对集合；intersection 为交集基因数，jaccard=交集/并集。",
                  "pairwise set overlaps of threshold/direction gene sets",
                  {"contrast": cid, "n_sets": len(set_names_ordered),
                   "n_pairs": int(len(set_overlaps))})

        # group-mean expression table for top effective differential genes
        top_gene_n = int(min(60, len(vis_df)))
        gm_ids = vis_df["gene_id"].astype(str).head(top_gene_n).tolist()
        gm_mean = _group_means(gm_ids, sample_order_de, group_order)
        gm_rows = []
        gm_matrix = gm_mean.reindex(index=gm_ids, columns=group_order).to_numpy(dtype=float)
        if gm_matrix.shape[1] > 1:
            gm_z = _row_z(gm_matrix)
        else:
            gm_z = np.zeros_like(gm_matrix)
        for i, row in vis_df.head(top_gene_n).reset_index(drop=True).iterrows():
            rec = {"rank": int(i + 1), "gene_id": str(row["gene_id"]),
                   "gene_name": str(row["gene_name"]), "cluster": int(row["cluster"]),
                   "log2FoldChange": float(row["lfc_num"]), "padj": float(row["padj_num"])}
            for gi, g in enumerate(group_order):
                rec[f"mean_{_safe_id(g)}"] = float(gm_matrix[i, gi])
                rec[f"z_{_safe_id(g)}"] = float(gm_z[i, gi])
            gm_rows.append(rec)
        gm_table = pd.DataFrame(gm_rows)
        reg.table(DE_SECTION, f"{csid}_group_mean_expression", gm_table,
                  f"多组均值表达表：{pair_label}",
                  f"{pair_label}；有效差异基因前 {top_gene_n} 个在 {len(group_order)} 个分组"
                  f"（{', '.join(group_order)}）的 VST 平均表达及组间行 z 分数。",
                  "每行一个基因；mean_<group> 为组内 VST 均值，z_<group> 为跨组行 z 分数。",
                  "group mean VST expression and across-group z-score",
                  {"contrast": cid, "n_genes": top_gene_n, "groups": group_order})

        contrast_summaries[cid] = {
            "reference": ref, "target": target, "variable": contrast.get("variable", ""),
            "n_tested": n_tested, "n_significant": n_sig, "n_up": n_up, "n_down": n_down,
            "n_both": n_both, "n_up_both": n_up_both, "n_down_both": n_down_both,
            "n_lfc_only": n_lfc_only, "min_padj": float(np.min(padj_arr)) if n_tested else 1.0,
            "max_abs_log2fc": float(np.max(abs_lfc_arr)) if n_tested else 0.0,
            "lambda": lam, "visualisation_set_rule": vis_rule, "n_vis_genes": int(len(vis_df)),
            "n_kmeans_clusters": n_clusters, "n_core_boxplots": core_n,
            "groups": group_order, "core_gene_ids": core_df["gene_id"].astype(str).tolist(),
        }
        contrast_primary_sets[cid] = set(up_set | down_set) if (up_set or down_set) else set(vis_ids)
        contrast_up_sets[cid] = up_set
        contrast_down_sets[cid] = down_set

        # === DE_FIGURES_ONE ===
        # 1. annotated volcano
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(7.4, 5.2))
            yv = -np.log10(np.clip(padj_arr, 1e-300, None))
            xv = lfc_arr
            ns_mask = ~sig_mask
            ax.scatter(xv[ns_mask], yv[ns_mask], s=8, color=NEUTRAL, alpha=0.5, linewidths=0,
                       rasterized=bool(n_tested > 5000),
                       label=f"padj >= {alpha:g} (n={int(ns_mask.sum())})")
            ax.scatter(xv[down_mask & ~fc_mask], yv[down_mask & ~fc_mask], s=22,
                       facecolors="none", edgecolors=DOWN, linewidths=0.9,
                       label=f"padj<{alpha:g}, down (n={int((down_mask & ~fc_mask).sum())})")
            ax.scatter(xv[up_mask & ~fc_mask], yv[up_mask & ~fc_mask], s=22,
                       facecolors="none", edgecolors=UP, linewidths=0.9,
                       label=f"padj<{alpha:g}, up (n={int((up_mask & ~fc_mask).sum())})")
            ax.scatter(xv[down_mask & fc_mask], yv[down_mask & fc_mask], s=30, color=DOWN,
                       edgecolor="white", linewidth=0.35,
                       label=f"down both (n={n_down_both})", zorder=4)
            ax.scatter(xv[up_mask & fc_mask], yv[up_mask & fc_mask], s=30, color=UP,
                       edgecolor="white", linewidth=0.35,
                       label=f"up both (n={n_up_both})", zorder=4)
            ax.axhline(-np.log10(max(alpha, 1e-300)), color=_MUTED, linestyle="--", linewidth=0.8)
            for sign in (-1, 1):
                ax.axvline(sign * lfc_threshold, color=_MUTED, linestyle="--", linewidth=0.8)
            n_labels = int(min(12, n_tested))
            labels_pool = sig_df.head(n_labels) if len(sig_df) else tested.head(min(6, n_tested))
            for k, (_, row) in enumerate(labels_pool.iterrows()):
                idx = int(row["rank"]) - 1
                if not (0 <= idx < n_tested):
                    continue
                dx, dy = (5, 4) if k % 2 == 0 else (5, -10)
                ax.annotate(str(row["gene_name"] or row["gene_id"]),
                            (xv[idx], yv[idx]), textcoords="offset points", xytext=(dx, dy),
                            fontsize=6.5, color=_INK)
            ax.set_xlabel("log2 fold change")
            ax.set_ylabel("-log10(adjusted p-value)")
            ax.set_title(f"{pair_label} volcano (padj<{alpha:g}, |log2FC|>={lfc_threshold:g})")
            ax.legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))
            ax.grid(alpha=0.22)
            reg.figure(DE_SECTION, f"{csid}_volcano_annotated", fig, f"火山图（标注版）：{pair_label}",
                       f"{pair_label}；检验基因 {n_tested} 个；padj < {alpha:g} 的显著基因 {n_sig} 个"
                       f"（上调 {n_up}、下调 {n_down}），双阈值（|log2FC| ≥ {lfc_threshold:g}）基因 "
                       f"{n_both} 个（上调 {n_up_both}、下调 {n_down_both}）；仅倍数超阈值但 padj 不显著 "
                       f"{n_lfc_only} 个；标注 padj 最小的 {len(labels_pool)} 个基因。",
                       "横轴为 log2 倍数变化，纵轴为 -log10(padj)；虚线与竖线为阈值；"
                       "实心点同时通过 padj 与倍数双阈值，空心点为仅 padj 显著。",
                       f"input differential table; alpha={alpha:g}, |log2FC|>={lfc_threshold:g}",
                       {"contrast": cid, "reference": ref, "target": target, "n_tested": n_tested,
                        "n_significant": n_sig, "n_both": n_both, "n_up": n_up, "n_down": n_down,
                        "alpha": alpha, "lfc_threshold": lfc_threshold})

        # 2. MA plot
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(8.0, 5.4))
            bm = tested["baseMean_num"].to_numpy(dtype=float)
            xm = np.log10(np.maximum(bm, 1e-9))
            ax.scatter(xm[~sig_mask], lfc_arr[~sig_mask], s=8, color=NEUTRAL, alpha=0.5,
                       linewidths=0, rasterized=bool(n_tested > 5000),
                       label=f"padj >= {alpha:g} (n={int((~sig_mask).sum())})")
            ax.scatter(xm[down_mask & ~fc_mask], lfc_arr[down_mask & ~fc_mask], s=22,
                       facecolors="none", edgecolors=DOWN, linewidths=0.9,
                       label=f"padj<{alpha:g}, down (n={int((down_mask & ~fc_mask).sum())})")
            ax.scatter(xm[up_mask & ~fc_mask], lfc_arr[up_mask & ~fc_mask], s=22,
                       facecolors="none", edgecolors=UP, linewidths=0.9,
                       label=f"padj<{alpha:g}, up (n={int((up_mask & ~fc_mask).sum())})")
            ax.scatter(xm[down_mask & fc_mask], lfc_arr[down_mask & fc_mask], s=30, color=DOWN,
                       edgecolor="white", linewidth=0.35, label=f"down both (n={n_down_both})", zorder=4)
            ax.scatter(xm[up_mask & fc_mask], lfc_arr[up_mask & fc_mask], s=30, color=UP,
                       edgecolor="white", linewidth=0.35, label=f"up both (n={n_up_both})", zorder=4)
            ax.axhline(0, color=_MUTED, linewidth=0.8)
            for sign in (-1, 1):
                ax.axhline(sign * lfc_threshold, color=_MUTED, linestyle="--", linewidth=0.7)
            labels_pool_ma = sig_df.head(min(10, len(sig_df))) if len(sig_df) else tested.head(min(5, n_tested))
            for k, (_, row) in enumerate(labels_pool_ma.iterrows()):
                idx = int(row["rank"]) - 1
                if 0 <= idx < n_tested:
                    ax.annotate(str(row["gene_name"] or row["gene_id"]), (xm[idx], lfc_arr[idx]),
                                textcoords="offset points", xytext=(5, 4 if k % 2 == 0 else -10),
                                fontsize=6.5, color=_INK)
            ax.set_xlabel("log10(mean normalised count)")
            ax.set_ylabel("log2 fold change")
            ax.set_title(f"{pair_label} MA plot (n={n_tested})")
            ax.legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))
            ax.grid(alpha=0.22)
            reg.figure(DE_SECTION, f"{csid}_ma_deep", fig, f"MA 图（深度版）：{pair_label}",
                       f"{pair_label}；横轴为 log10 平均表达量，纵轴为 log2 倍数变化；检验基因 {n_tested} 个；"
                       f"padj < {alpha:g} 的 {n_sig} 个（上调 {n_up}、下调 {n_down}），双阈值 {n_both} 个。",
                       "每个点一个基因；低表达区若出现大量显著点需谨慎，可能是低计数噪声；"
                       "显著点应主要分布在平均表达较高的区域。",
                       f"MA plot of input differential result; alpha={alpha:g}, |log2FC|>={lfc_threshold:g}",
                       {"contrast": cid, "n_tested": n_tested, "n_significant": n_sig,
                        "n_both": n_both, "alpha": alpha, "lfc_threshold": lfc_threshold})

        # 3-6. heatmaps with distinct gene sets
        def _matrix_for(ids: list[str]) -> pd.DataFrame:
            return vst.reindex(index=ids, columns=sample_order_de).fillna(0.0)

        spec_heat = [
            ("heatmap_all_sig", vis_ids, f"All differential genes ({len(vis_ids)}; rule={vis_rule})",
             f"有效差异基因集合热图（{pair_label}，规则={vis_rule}）",
             f"{pair_label}；有效差异基因集 {len(vis_ids)} 个基因（选择规则：{vis_rule}），"
             f"严格双阈值 padj<{alpha:g} 且 |log2FC|≥{lfc_threshold:g} 的基因 {n_both} 个、"
             f"padj<{alpha:g} 的显著基因 {n_sig} 个；行 z 分数、行聚类，样本 n={len(sample_order_de)}。"),
        ]
        up_pool = up_df.head(min(30, len(up_df)))
        up_fallback = False
        if len(up_pool) == 0:
            up_pool = tested[tested["lfc_num"] > 0].sort_values(
                ["lfc_num", "gene_id"], ascending=[False, True], kind="mergesort").head(min(30, n_tested))
            up_fallback = True
        down_pool = down_df.head(min(30, len(down_df)))
        down_fallback = False
        if len(down_pool) == 0:
            down_pool = tested[tested["lfc_num"] < 0].sort_values(
                ["lfc_num", "gene_id"], ascending=[True, True], kind="mergesort").head(min(30, n_tested))
            down_fallback = True
        pool50 = tested[tested["padj_num"] < 0.5]
        if len(pool50) < 5:
            pool50 = tested
        top50 = pool50.sort_values(["abs_lfc", "padj_num", "gene_id"],
                                   ascending=[False, True, True], kind="mergesort").head(min(50, len(pool50)))
        if set(top50["gene_id"].astype(str)) == set(vis_ids) and len(tested) > len(vis_ids):
            extra = tested[~tested["gene_id"].isin(vis_ids)].sort_values(
                ["abs_lfc", "padj_num", "gene_id"], ascending=[False, True, True], kind="mergesort")
            top50 = pd.concat([top50, extra], ignore_index=True).drop_duplicates("gene_id").head(50)
        spec_heat.append((
            "heatmap_top_up", up_pool["gene_id"].astype(str).tolist(),
            f"Top up-regulated genes ({len(up_pool)})",
            f"Top 上调基因热图（{pair_label}）",
            f"{pair_label}；按 padj<{alpha:g} 且 log2FC>0 的上调基因取前 {len(up_pool)} 个"
            + ("（无显著上调基因，回退为 log2FC 最大的基因）" if up_fallback else "")
            + f"；按 log2FC 降序展示，行 z 分数，样本 n={len(sample_order_de)}。"))
        spec_heat.append((
            "heatmap_top_down", down_pool["gene_id"].astype(str).tolist(),
            f"Top down-regulated genes ({len(down_pool)})",
            f"Top 下调基因热图（{pair_label}）",
            f"{pair_label}；按 padj<{alpha:g} 且 log2FC<0 的下调基因取前 {len(down_pool)} 个"
            + ("（无显著下调基因，回退为 log2FC 最小的基因）" if down_fallback else "")
            + f"；按 log2FC 升序展示，行 z 分数，样本 n={len(sample_order_de)}。"))
        spec_heat.append((
            "heatmap_top50", top50["gene_id"].astype(str).tolist(),
            f"Top 50 genes by |log2FC| (padj<0.5 pool, n={min(50, len(pool50))})",
            f"Top 50 倍数变化基因热图（{pair_label}）",
            f"{pair_label}；在 padj<0.5 的基因池（{len(pool50)} 个）中按 |log2FC| 取前 {len(top50)} 个"
            f"（与全显著集不同的效应量导向集合）；行 z 分数、行聚类，样本 n={len(sample_order_de)}。"))
        for heat_key, ids_h, title_heat, title_zh, cap_heat in spec_heat:
            if not ids_h:
                continue
            mat_h = _matrix_for(ids_h)
            row_labels_h = [str(labels.get(g, g)) for g in ids_h]
            with _plate() as plt:
                fig, _z_h, _ord_h, _ax_h = _gene_heatmap(
                    plt, mat_h, row_labels_h, title_heat, cluster_rows=True)
                reg.figure(DE_SECTION, f"{csid}_{heat_key}", fig, title_zh, cap_heat,
                           "每行一个基因（行 z 分数，红高蓝低），列为样本（按参考组→目标组排序）；"
                           "行聚类展示共表达模块；顶部/底部色条用于定位分组样本。",
                           "row z-scored gene x sample heatmap (VST expression)",
                           {"contrast": cid, "n_genes": len(ids_h), "n_samples": len(sample_order_de),
                            "alpha": alpha, "lfc_threshold": lfc_threshold,
                            "gene_selection": heat_key, "visualisation_set_rule": vis_rule})

        # 7. ranked bar top up/down
        bar_candidates = pd.concat([
            up_df.head(min(20, len(up_df))).assign(_dir="up"),
            down_df.head(min(20, len(down_df))).assign(_dir="down"),
        ]) if (len(up_df) or len(down_df)) else vis_df.head(min(40, len(vis_df))).assign(
            _dir=np.where(vis_df["lfc_num"] > 0, "up", "down"))
        if len(bar_candidates):
            bar_candidates = bar_candidates.sort_values(
                ["lfc_num", "gene_id"], ascending=[True, True], kind="mergesort")
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(6.8, max(4.2, 0.24 * len(bar_candidates) + 1.7)))
                yb = np.arange(len(bar_candidates))
                cols_b = [UP if d == "up" else DOWN for d in bar_candidates["_dir"]]
                ax.barh(yb, bar_candidates["lfc_num"], color=cols_b, height=0.68)
                ax.set_yticks(yb)
                ax.set_yticklabels(
                    [str(n or g) for n, g in zip(bar_candidates["gene_name"], bar_candidates["gene_id"])],
                    fontsize=6.5)
                ax.axvline(0, color=_MUTED, linewidth=0.7)
                for sign in (-1, 1):
                    ax.axvline(sign * lfc_threshold, color=_MUTED, linestyle="--", linewidth=0.7)
                ax.set_xlabel("log2 fold change")
                ax.set_title(f"Top up/down regulated genes ({pair_label})")
                ax.grid(axis="x", alpha=0.22)
                reg.figure(DE_SECTION, f"{csid}_ranked_bar", fig, f"差异基因排序条形图：{pair_label}",
                           f"{pair_label}；展示 padj<{alpha:g} 中 |log2FC| 最大的上调 {min(20, len(up_df))} 个"
                           f"与下调 {min(20, len(down_df))} 个基因（橙色上调、蓝色下调）；"
                           f"双阈值基因 {n_both} 个；虚线为 |log2FC|={lfc_threshold:g}。",
                           "每条横条一个基因，长度为其 log2FC；按倍数变化从大到小排列，"
                           "超过虚线表示达到倍数阈值。",
                           "top up/down genes ranked by log2FoldChange (padj < alpha)",
                           {"contrast": cid, "n_up_shown": min(20, len(up_df)),
                            "n_down_shown": min(20, len(down_df)), "alpha": alpha,
                            "lfc_threshold": lfc_threshold})

        # 8. log2FC histogram
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            bins_lfc = np.linspace(float(np.min(lfc_arr)) if n_tested else -1.0,
                                   float(np.max(lfc_arr)) if n_tested else 1.0, 61)
            if bins_lfc[-1] <= bins_lfc[0]:
                bins_lfc = np.linspace(-1, 1, 41)
            ax.hist(lfc_arr, bins=bins_lfc, color=PALETTE[0], alpha=0.8, edgecolor="white")
            ax.axvline(0, color=_MUTED, linewidth=0.8)
            for sign in (-1, 1):
                ax.axvline(sign * lfc_threshold, color=UP, linestyle="--", linewidth=0.9)
            ax.set_xlabel("log2 fold change")
            ax.set_ylabel("Number of genes")
            ax.set_title(f"log2 fold change distribution ({pair_label})")
            ax.grid(axis="y", alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_lfc_histogram", fig, f"log2FC 分布直方图：{pair_label}",
                       f"{pair_label}；检验基因 {n_tested} 个的 log2FC 分布；|log2FC| ≥ {lfc_threshold:g} 的"
                       f"基因 {int((abs_lfc_arr >= lfc_threshold).sum())} 个（其中显著 {n_both} 个）；"
                       f"中位 log2FC={_fmt_num(float(np.median(lfc_arr)) if n_tested else 0.0)}。",
                       "横轴为 log2FC，纵轴为基因数；虚线为 ±倍数阈值；分布对称性用于判断"
                       "是否存在全局偏移或单向调控偏倚。",
                       "histogram of log2FoldChange over tested genes",
                       {"contrast": cid, "n_tested": n_tested, "lfc_threshold": lfc_threshold,
                        "n_abs_lfc_pass": int((abs_lfc_arr >= lfc_threshold).sum())})

        # 9. log2FC density split by significance
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            bins_d = bins_lfc
            if np.any(sig_mask):
                ax.hist(lfc_arr[sig_mask], bins=bins_d, density=True, histtype="step",
                        linewidth=1.5, color=UP, label=f"padj < {alpha:g} (n={n_sig})")
            ax.hist(lfc_arr[~sig_mask], bins=bins_d, density=True, histtype="step",
                    linewidth=1.3, color=NEUTRAL, label=f"not significant (n={int((~sig_mask).sum())})")
            ax.axvline(0, color=_MUTED, linewidth=0.8)
            for sign in (-1, 1):
                ax.axvline(sign * lfc_threshold, color=_MUTED, linestyle="--", linewidth=0.8)
            ax.set_xlabel("log2 fold change")
            ax.set_ylabel("Density")
            ax.set_title(f"log2FC density by significance ({pair_label})")
            ax.legend(frameon=False, fontsize=8)
            ax.grid(axis="y", alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_lfc_density", fig, f"log2FC 密度分布（按显著性）：{pair_label}",
                       f"{pair_label}；显著（padj<{alpha:g}，n={n_sig}）与不显著（n={n_tested - n_sig}）"
                       f"基因的 log2FC 密度分布对比；显著基因中上调 {n_up}、下调 {n_down}。",
                       "两条阶梯曲线分别为显著与不显著基因的密度；显著基因应偏离 0 向两侧"
                       "（或偏向一侧，若为单向调控）。",
                       "density histogram of log2FoldChange split by padj < alpha",
                       {"contrast": cid, "n_significant": n_sig, "n_not_significant": n_tested - n_sig})

        # 10. pvalue + padj diagnostic (2 panels)
        with _plate() as plt:
            fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
            ax = axes[0]
            ax.hist(pval_arr, bins=np.linspace(0, 1, 21), color=PALETTE[0], alpha=0.8,
                    edgecolor="white")
            ax.axhline(n_tested / 20.0, color=UP, linestyle="--", linewidth=1.0,
                       label="uniform expectation")
            ax.set_xlabel("p-value")
            ax.set_ylabel("Number of genes")
            ax.set_title(f"p-value histogram (lambda={lam:.3f})")
            ax.legend(frameon=False, fontsize=7.5)
            ax.grid(axis="y", alpha=0.22)
            ax2 = axes[1]
            neglog = -np.log10(np.clip(padj_arr, 1e-300, None))
            ax2.hist(neglog, bins=40, color=PALETTE[1], alpha=0.8, edgecolor="white")
            ax2.axvline(-np.log10(max(alpha, 1e-300)), color=UP, linestyle="--", linewidth=0.9)
            ax2.set_xlabel("-log10(adjusted p-value)")
            ax2.set_ylabel("Number of genes")
            ax2.set_title(f"padj distribution (padj<{alpha:g}: n={n_sig})")
            ax2.grid(axis="y", alpha=0.22)
            reg.figure(DE_SECTION, f"{csid}_pvalue_padj_diagnostic", fig,
                       f"P 值/padj 分布诊断图：{pair_label}",
                       f"{pair_label}；左：{n_tested} 个检验基因的 p 值直方图（虚线为均匀零假设期望 "
                       f"{n_tested / 20.0:.1f} 个/箱），基因组膨胀因子 lambda={lam:.3f}；"
                       f"右：-log10(padj) 分布，padj<{alpha:g} 的显著基因 {n_sig} 个；"
                       f"p<0.05 的基因 {n_p005} 个（期望 {0.05 * n_tested:.1f} 个）。",
                       "左图 p 值应接近均匀并在靠近 0 处出现显著峰；右图虚线右侧为显著基因；"
                       "若 p 值整体偏小（lambda 明显大于 1）提示统计膨胀或混杂。",
                       "p-value histogram and -log10(padj) distribution; genomic inflation lambda",
                       {"contrast": cid, "n_tested": n_tested, "lambda": lam,
                        "n_p_below_0.05": n_p005, "n_significant": n_sig, "alpha": alpha})

        # 11. volcano partition stats bar
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(7.0, 4.4))
            part_names = partition_df["partition"].tolist()
            part_counts = partition_df["n_genes"].to_numpy(dtype=int)
            part_cols = [UP, DOWN, PALETTE[0], PALETTE[5], PALETTE[4], NEUTRAL]
            ax.bar(np.arange(len(part_names)), np.log10(part_counts + 1), width=0.65,
                   color=[part_cols[i % len(part_cols)] for i in range(len(part_names))])
            for i, cnt in enumerate(part_counts):
                ax.text(i, np.log10(cnt + 1), str(int(cnt)), ha="center", va="bottom", fontsize=7)
            ax.set_xticks(np.arange(len(part_names)))
            ax.set_xticklabels(part_names, rotation=25, ha="right", fontsize=8)
            ax.set_ylabel("log10(number of genes + 1)")
            ax.set_title(f"Volcano threshold partitions ({pair_label})")
            ax.grid(axis="y", alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_volcano_partition_bar", fig,
                       f"火山图分区统计图：{pair_label}",
                       f"{pair_label}；按双阈值划分 6 个分区："
                       + "，".join(f"{r['partition']}={int(r['n_genes'])}" for _, r in partition_df.iterrows())
                       + f"；总计 {n_tested} 个检验基因。",
                       "横轴为阈值分区，纵轴为 log10(基因数+1) 并标注真实基因数；"
                       "用于快速查看双阈值与单阈值分区规模。",
                       "bar chart of volcano threshold partition counts (log10 y-axis)",
                       {"contrast": cid, "partitions": {r["partition"]: int(r["n_genes"])
                                                        for _, r in partition_df.iterrows()},
                        "alpha": alpha, "lfc_threshold": lfc_threshold})

        # 12. differential gene family classification bar
        with _plate() as plt:
            fam_disp = fam_agg_display.iloc[::-1].reset_index(drop=True)
            fig, ax = plt.subplots(figsize=(7.2, max(4.0, 0.34 * len(fam_disp) + 1.7)))
            yf = np.arange(len(fam_disp))
            ax.barh(yf, fam_disp["n_up"], color=UP, height=0.68,
                    label=f"up (total {int(fam_disp['n_up'].sum())})")
            ax.barh(yf, -fam_disp["n_down"], color=DOWN, height=0.68,
                    label=f"down (total {int(fam_disp['n_down'].sum())})")
            ax.axvline(0, color=_MUTED, linewidth=0.7)
            ax.set_yticks(yf)
            ax.set_yticklabels(fam_disp["family"].astype(str), fontsize=7.5)
            ax.set_xlabel("Number of significant genes (up positive, down negative)")
            ax.set_title(f"Gene family distribution of differential genes ({pair_label})")
            ax.legend(frameon=False, fontsize=8)
            ax.grid(axis="x", alpha=0.22)
            reg.figure(DE_SECTION, f"{csid}_deg_family_bar", fig,
                       f"差异基因家族分类条形图：{pair_label}",
                       f"{pair_label}；按基因名家族/类型对显著基因"
                       f"（{int(fam_source_mask.sum())} 个）分类，展示前 {min(14, len(fam_agg))} 个家族"
                       + (" + Other" if len(rest_fams) else "") + "；"
                       f"上调总数 {int(fam_disp['n_up'].sum())}、下调总数 {int(fam_disp['n_down'].sum())}。",
                       "纵轴为基因家族，横轴向右为上调基因数、向左为下调基因数；"
                       "家族命名来自基因符号前缀/类型，ID-only 为无 symbol 注释的基因。",
                       "gene family classification by symbol prefix/type; stacked up/down counts",
                       {"contrast": cid, "n_families_shown": int(len(fam_disp)),
                        "n_significant_used": int(fam_source_mask.sum())})

        # === DE_FIGURES_TWO ===
        # 13. k-means combined heatmap
        cluster_order_idx = np.lexsort((vis_df["rank"].to_numpy(dtype=int),
                                        vis_df["cluster"].to_numpy(dtype=int)))
        vis_mat_all = vst_vis.to_numpy(dtype=float)[cluster_order_idx]
        vis_labels_all = vis_df["gene_name"].astype(str).to_numpy()[cluster_order_idx]
        vis_clusters_ordered = vis_df["cluster"].to_numpy(dtype=int)[cluster_order_idx]
        with _plate() as plt:
            from matplotlib.colors import ListedColormap
            from matplotlib.patches import Patch

            fig = plt.figure(figsize=(max(5.8, 0.34 * len(sample_order_de) + 2.8),
                                       max(3.8, min(8.0, 0.14 * len(vis_ids) + 1.9))))
            gs = fig.add_gridspec(1, 3, width_ratios=[0.16, 4.0, 0.18], wspace=0.03)
            ax_strip = fig.add_subplot(gs[0, 0])
            ax_main = fig.add_subplot(gs[0, 1])
            ax_cb = fig.add_subplot(gs[0, 2])
            cmap_cluster = ListedColormap([PALETTE[(c - 1) % len(PALETTE)] for c in range(1, n_clusters + 1)])
            strip = vis_clusters_ordered.reshape(-1, 1)
            ax_strip.imshow(strip, aspect="auto", interpolation="nearest", cmap=cmap_cluster,
                            vmin=0.5, vmax=n_clusters + 0.5)
            ax_strip.set_xticks([])
            ax_strip.set_yticks([])
            ax_strip.set_title("C", fontsize=7)
            z_comb = _row_z(vis_mat_all)
            im = ax_main.imshow(z_comb, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5,
                                vmax=2.5, interpolation="nearest")
            ax_main.set_xticks(np.arange(len(sample_order_de)))
            ax_main.set_xticklabels(sample_order_de, rotation=90, fontsize=7)
            for tick, col in zip(ax_main.get_xticklabels(), group_colors_de):
                tick.set_color(col)
            if len(vis_ids) <= 70:
                ax_main.set_yticks(np.arange(len(vis_ids)))
                ax_main.set_yticklabels(vis_labels_all, fontsize=max(4.0, min(7.0, 300.0 / max(len(vis_ids), 1))))
            else:
                ax_main.set_yticks([])
            ax_main.set_title(f"K-means clusters of differential genes (k={n_clusters}, n={len(vis_ids)})")
            fig.colorbar(im, cax=ax_cb, label="row z-score")
            handles = [Patch(facecolor=PALETTE[(c - 1) % len(PALETTE)],
                             label=f"C{c} (n={int((vis_clusters_ordered == c).sum())})")
                       for c in range(1, n_clusters + 1)]
            ax_main.legend(handles=handles, frameon=False, fontsize=6.5, loc="center left",
                           bbox_to_anchor=(1.02, 0.5))
            reg.figure(DE_SECTION, f"{csid}_kmeans_heatmap", fig,
                       f"K-means 聚类热图：{pair_label}",
                       f"{pair_label}；在有效差异基因集（{len(vis_ids)} 个，规则={vis_rule}）上做行 z 分数"
                       f"k-means（k={n_clusters}，seed={seed}）；各簇基因数："
                       + "，".join(f"C{c}={int((vis_clusters_ordered == c).sum())}"
                                   for c in range(1, n_clusters + 1))
                       + f"；样本 n={len(sample_order_de)}，按参考组→目标组排列。",
                       "左侧色条为 k-means 簇编号，热图颜色为基因行 z 分数；同一簇内基因表达模式相似，"
                       "可用于挑选模块代表基因。",
                       "k-means clustering on row z-scored VST expression (Lloyd, n_init=10)",
                       {"contrast": cid, "n_genes": len(vis_ids), "n_clusters": n_clusters,
                        "seed": seed, "visualisation_set_rule": vis_rule})

        # 14.. clusters individually
        for c in range(1, n_clusters + 1):
            sub_c = vis_df.loc[cluster_ids == c].copy()
            if len(sub_c) == 0:
                continue
            sub_c = sub_c.sort_values(["lfc_num", "gene_id"], ascending=[False, True], kind="mergesort")
            ids_c = sub_c["gene_id"].astype(str).tolist()
            mat_c = vst.reindex(index=ids_c, columns=sample_order_de).fillna(0.0)
            labels_c = [str(labels.get(g, g)) for g in ids_c]
            zc = _row_z(mat_c.to_numpy(dtype=float))
            profile_c = cluster_color_profiles.get(c, np.zeros(len(sample_order_de)))
            with _plate() as plt:
                fig = plt.figure(figsize=(max(6.2, 0.34 * len(sample_order_de) + 3.0),
                                           max(3.4, min(9.0, 0.17 * len(ids_c) + 2.0))))
                gs = fig.add_gridspec(1, 3, width_ratios=[4.0, 0.16, 1.35], wspace=0.06)
                ax_h = fig.add_subplot(gs[0, 0])
                ax_cb = fig.add_subplot(gs[0, 1])
                ax_p = fig.add_subplot(gs[0, 2])
                im = ax_h.imshow(zc, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5,
                                 vmax=2.5, interpolation="nearest")
                ax_h.set_xticks(np.arange(len(sample_order_de)))
                ax_h.set_xticklabels(sample_order_de, rotation=90, fontsize=7)
                for tick, col in zip(ax_h.get_xticklabels(), group_colors_de):
                    tick.set_color(col)
                if len(ids_c) <= 50:
                    ax_h.set_yticks(np.arange(len(ids_c)))
                    ax_h.set_yticklabels(labels_c, fontsize=max(4.5, min(7.0, 260.0 / max(len(ids_c), 1))))
                else:
                    ax_h.set_yticks([])
                ax_h.set_title(f"K-means cluster C{c} (n={len(ids_c)}) - {pair_label}")
                fig.colorbar(im, cax=ax_cb, label="row z-score")
                ax_p.plot(np.arange(len(sample_order_de)), profile_c, marker="o", markersize=3.5,
                          linewidth=1.4, color=PALETTE[(c - 1) % len(PALETTE)])
                ax_p.axhline(0, color=_MUTED, linewidth=0.7)
                ax_p.set_xticks(np.arange(len(sample_order_de)))
                ax_p.set_xticklabels(sample_order_de, rotation=90, fontsize=6)
                for tick, col in zip(ax_p.get_xticklabels(), group_colors_de):
                    tick.set_color(col)
                ax_p.set_ylabel("Mean row z-score")
                ax_p.set_title("Cluster profile")
                ax_p.grid(axis="y", alpha=0.22)
                reg.figure(DE_SECTION, f"{csid}_kmeans_cluster_{c}", fig,
                           f"K-means 簇 C{c} 热图与均值曲线：{pair_label}",
                           f"{pair_label}；k-means 簇 C{c} 共 {len(ids_c)} 个基因（平均 log2FC="
                           f"{_fmt_num(float(sub_c['lfc_num'].mean()))}，上调 "
                           f"{int((sub_c['lfc_num'] > 0).sum())}、下调 {int((sub_c['lfc_num'] < 0).sum())}）；"
                           f"左侧热图为行 z 分数，右侧曲线为该簇在 {len(sample_order_de)} 个样本上的平均行 z。",
                           "热图每行一个基因、每列一个样本（列按分组排列）；右侧折线展示簇整体在样本间"
                           "的表达变化趋势，峰值所在组即该簇高表达组。",
                           "k-means cluster heatmap + mean row z profile",
                           {"contrast": cid, "cluster": c, "n_genes": len(ids_c),
                            "seed": seed, "n_clusters": n_clusters})

        # 15. differential gene correlation heatmap
        if len(corr_ids) >= 2:
            from scipy.cluster.hierarchy import leaves_list, linkage

            try:
                corr_order = leaves_list(linkage(
                    squareform(np.clip(1.0 - deg_corr.to_numpy(dtype=float), 0, None), checks=False),
                    method="average"))
            except Exception:  # noqa: BLE001
                corr_order = np.arange(len(corr_ids))
            corr_labels = [str(labels.get(g, g)) for g in corr_ids]
            with _plate() as plt:
                n_c = len(corr_ids)
                fig, ax = plt.subplots(figsize=(max(5.2, min(8.2, 0.22 * n_c + 2.5)),
                                                 max(4.6, min(7.6, 0.2 * n_c + 2.2))))
                vals_corr = deg_corr.to_numpy(dtype=float)[np.ix_(corr_order, corr_order)]
                im = ax.imshow(vals_corr, cmap=theme.continuous_cmap(), aspect="auto",
                               interpolation="nearest", vmin=float(np.nanmin(vals_corr)),
                               vmax=1.0)
                ord_labels = [corr_labels[i] for i in corr_order]
                ax.set_xticks(np.arange(n_c))
                ax.set_yticks(np.arange(n_c))
                ax.set_xticklabels(ord_labels, rotation=90, fontsize=6)
                ax.set_yticklabels(ord_labels, fontsize=6)
                if n_c <= 14:
                    for i in range(n_c):
                        for j in range(n_c):
                            ax.text(j, i, f"{vals_corr[i, j]:.2f}", ha="center", va="center",
                                    fontsize=5.0,
                                    color="white" if vals_corr[i, j] > 0.6 else _INK)
                ax.set_title(f"Differential gene correlation ({pair_label}, n={n_c})")
                fig.colorbar(im, ax=ax, shrink=0.78, label="Pearson r")
                reg.figure(DE_SECTION, f"{csid}_deg_correlation_heatmap", fig,
                           f"差异基因相关性热图：{pair_label}",
                           f"{pair_label}；取有效差异基因前 {n_c} 个基因，基于 {len(sample_order_de)} 个样本的"
                           f" VST 表达计算基因间 Pearson 相关并按平均连接聚类排序；相关中位 "
                           f"{_fmt_num(float(np.median(deg_corr.values[~np.eye(n_c, dtype=bool)])))}。",
                           "行列均为基因名；越接近连续色板高端相关越高；成块的高相关区域提示共调控基因模块。",
                           "gene-gene Pearson correlation across samples (VST); average-linkage ordering",
                           {"contrast": cid, "n_genes": n_c, "n_samples": len(sample_order_de)})

        # 16. core gene boxplots (one figure per top differential gene)
        for _, b_row in box_stats.iterrows():
            gid = str(b_row["gene_id"])
            gname = str(b_row["gene_name"] or gid)
            rank_i = int(b_row["rank"])
            groups_box = []
            for gi, g in enumerate(group_order):
                cols_g = [s for s in sample_order_de if groups.get(s) == g]
                if gid in vst.index and cols_g:
                    vals_g = vst.loc[gid, cols_g].to_numpy(dtype=float)
                else:
                    vals_g = np.zeros(0)
                groups_box.append(vals_g)
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(4.9, 3.8))
                positions = np.arange(1, len(group_order) + 1)
                if any(len(v) for v in groups_box):
                    bp = ax.boxplot(groups_box, positions=positions, widths=0.52,
                                    patch_artist=True, showfliers=False)
                    for gi, patch in enumerate(bp["boxes"]):
                        col_g = group_color.get(group_order[gi], PALETTE[gi % len(PALETTE)])
                        patch.set_facecolor(col_g)
                        patch.set_alpha(0.32)
                        patch.set_edgecolor(col_g)
                    for median in bp["medians"]:
                        median.set_color(_INK)
                    rng_core = np.random.default_rng(seed + 1000 + rank_i)
                    for gi, vals_g in enumerate(groups_box):
                        if len(vals_g):
                            xj = positions[gi] + rng_core.uniform(-0.11, 0.11, len(vals_g))
                            col_g = group_color.get(group_order[gi], PALETTE[gi % len(PALETTE)])
                            ax.scatter(xj, vals_g, s=18, color=col_g, edgecolor="white",
                                       linewidth=0.35, alpha=0.9, zorder=3)
                ax.set_xticks(positions)
                ax.set_xticklabels([f"{g}\n(n={len(groups_box[gi])})"
                                    for gi, g in enumerate(group_order)], fontsize=8)
                ax.set_ylabel("VST expression")
                ax.set_title(f"{gname} | log2FC={float(b_row['log2FoldChange']):.2f}, "
                             f"padj={float(b_row['padj']):.2g}")
                ax.grid(axis="y", alpha=0.25)
                ref_label = group_order[0] if group_order else "reference"
                tgt_label = group_order[1] if len(group_order) > 1 else "target"
                reg.figure(
                    DE_SECTION, f"{csid}_core_gene_{rank_i:02d}", fig,
                    f"核心差异基因表达箱线图 #{rank_i:02d}：{gname}（{pair_label}）",
                    f"{pair_label}；基因 {gname}（{gid}）；输入模型 log2FC="
                    f"{_fmt_num(float(b_row['log2FoldChange']))}，padj={_fmt_num(float(b_row['padj']))}；"
                    f"{ref_label} 平均 VST={_fmt_num(float(b_row['reference_mean_vst']))}（n={int(b_row['n_reference'])}），"
                    f"{tgt_label} 平均 VST={_fmt_num(float(b_row['target_mean_vst']))}（n={int(b_row['n_target'])}）；"
                    f"Welch t 检验 p={_fmt_num(float(b_row['ttest_pvalue']))}。",
                    "每个点为一个样本的 VST 表达值，箱体为组内四分位范围与中位数；"
                    "两组箱体不重叠且 t 检验 p 小表示该基因在两组间差异稳定。",
                    "boxplot + jittered sample points of VST expression by group; Welch t-test",
                    {"contrast": cid, "gene_id": gid, "gene_name": gname, "rank": rank_i,
                     "groups": group_order, "n_reference": int(b_row["n_reference"]),
                     "n_target": int(b_row["n_target"]), "model_padj": float(b_row["padj"]),
                     "ttest": "Welch t-test (two-sided) on VST"})

        # 17. single-contrast Venn (up vs down) + threshold comparison
        venn_up = set(up_set)
        venn_down = set(down_set)
        thr_cmp = sorted(set([0.05, 0.1, 0.25]))
        thr_counts_up = [int(((padj_arr < t) & (lfc_arr > 0)).sum()) for t in thr_cmp]
        thr_counts_down = [int(((padj_arr < t) & (lfc_arr < 0)).sum()) for t in thr_cmp]

        with _plate() as plt:
            from matplotlib.patches import Circle

            fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.4),
                                     gridspec_kw={"width_ratios": [1.0, 1.25]})
            ax = axes[0]
            ax.add_patch(Circle((0.40, 0.5), 0.27, facecolor=UP, alpha=0.32, edgecolor=UP, lw=1.2))
            ax.add_patch(Circle((0.60, 0.5), 0.27, facecolor=DOWN, alpha=0.32, edgecolor=DOWN, lw=1.2))
            ax.text(0.29, 0.5, str(len(venn_up - venn_down)), ha="center", va="center", fontsize=13)
            ax.text(0.71, 0.5, str(len(venn_down - venn_up)), ha="center", va="center", fontsize=13)
            ax.text(0.50, 0.5, str(len(venn_up & venn_down)), ha="center", va="center", fontsize=13)
            ax.text(0.30, 0.82, f"up (n={len(venn_up)})", ha="center", fontsize=9, color=UP)
            ax.text(0.70, 0.82, f"down (n={len(venn_down)})", ha="center", fontsize=9, color=DOWN)
            ax.set_xlim(0, 1)
            ax.set_ylim(0.1, 0.95)
            ax.axis("off")
            ax.set_title(f"Up vs down at padj<{alpha:g}")
            ax2 = axes[1]
            x_thr = np.arange(len(thr_cmp))
            width_t = 0.36
            ax2.bar(x_thr - width_t / 2, thr_counts_up, width=width_t, color=UP, label="up")
            ax2.bar(x_thr + width_t / 2, thr_counts_down, width=width_t, color=DOWN, label="down")
            for i in range(len(thr_cmp)):
                ax2.text(x_thr[i] - width_t / 2, thr_counts_up[i], str(thr_counts_up[i]),
                         ha="center", va="bottom", fontsize=7)
                ax2.text(x_thr[i] + width_t / 2, thr_counts_down[i], str(thr_counts_down[i]),
                         ha="center", va="bottom", fontsize=7)
            ax2.set_xticks(x_thr)
            ax2.set_xticklabels([f"padj<{t:g}" for t in thr_cmp])
            ax2.set_ylabel("Number of genes")
            ax2.set_title("Threshold comparison (up vs down)")
            ax2.legend(frameon=False, fontsize=8)
            ax2.grid(axis="y", alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_venn_thresholds", fig,
                       f"差异基因 Venn 与阈值比较图：{pair_label}",
                       f"{pair_label}；左：padj<{alpha:g} 的上调（{len(venn_up)} 个）与下调"
                       f"（{len(venn_down)} 个）基因集 Venn，交集 {len(venn_up & venn_down)} 个；"
                       f"右：padj<0.05/0.1/0.25 阈值下上调 {thr_counts_up}、下调 {thr_counts_down} 的基因数比较。",
                       "左图两个圆分别为上/下调显著基因集合；右图柱子为不同 padj 阈值下上/下调基因数，"
                       "用于评估阈值变化对显著基因规模的影响。",
                       "2-set Venn (up vs down) and threshold-wise up/down counts",
                       {"contrast": cid, "alpha": alpha, "n_up": len(venn_up),
                        "n_down": len(venn_down), "thresholds": thr_cmp,
                        "up_counts": thr_counts_up, "down_counts": thr_counts_down})

        # 18. threshold/direction sets UpSet
        upset_sets = {name: set_defs[name][1] for name in set_names_ordered}
        with _plate() as plt:
            fig = _upset_figure(plt, upset_sets,
                                f"Overlap of threshold/direction gene sets - {pair_label}",
                                max_intersections=15)
            top_inter_vals = []
            universe_sets = sorted(set().union(*upset_sets.values())) if upset_sets else []
            mask_counts: dict[int, int] = {}
            names_u = list(upset_sets.keys())
            for g in universe_sets:
                mask = 0
                for i, nme in enumerate(names_u):
                    if g in upset_sets[nme]:
                        mask |= 1 << i
                mask_counts[mask] = mask_counts.get(mask, 0) + 1
            top_inter_vals = sorted(mask_counts.values(), reverse=True)[:5]
            reg.figure(DE_SECTION, f"{csid}_set_overlap_upset", fig,
                       f"阈值/方向基因集合 UpSet 图：{pair_label}",
                       f"{pair_label}；{len(upset_sets)} 个集合（up/down 与 padj<0.05/0.1/0.25 等）的"
                       f"交集规模；最大的 5 个交集大小：{', '.join(str(v) for v in top_inter_vals)}；"
                       f"集合大小：" + "，".join(f"{n}={len(upset_sets[n])}" for n in names_u) + "。",
                       "左侧条形为各集合大小，顶部条形为交集大小，下方点阵表示交集包含哪些集合；"
                       "用于读取多阈值/方向集合之间的重叠。",
                       "UpSet-style intersection matrix of threshold/direction gene sets",
                       {"contrast": cid, "set_names": names_u,
                        "set_sizes": {n: len(upset_sets[n]) for n in names_u}})

        # 19. threshold sensitivity curve
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            for ai, a_level in enumerate(alpha_levels):
                sub_a = sensitivity[sensitivity["alpha"] == a_level].sort_values("lfc_threshold")
                ax.plot(sub_a["lfc_threshold"], sub_a["n_significant"], marker="o",
                        markersize=3.8, linewidth=1.35, color=PALETTE[ai % len(PALETTE)],
                        label=f"padj<{a_level:g}")
            ax.set_xlabel("|log2FC| threshold")
            ax.set_ylabel("Number of significant genes")
            ax.set_title(f"Threshold sensitivity ({pair_label})")
            ax.legend(frameon=False, fontsize=7.5)
            ax.grid(alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_threshold_sensitivity_curve", fig,
                       f"阈值敏感性曲线：{pair_label}",
                       f"{pair_label}；不同 padj 阈值（{', '.join(f'{x:g}' for x in alpha_levels)}）下，"
                       f"显著基因数随 |log2FC| 阈值（{', '.join(f'{x:g}' for x in lfc_levels)}）变化的曲线；"
                       f"当前阈值 padj<{alpha:g} 且 |log2FC|≥{lfc_threshold:g} 时显著 {n_both} 个。",
                       "横轴为倍数阈值，纵轴为显著基因数，每条线对应一个 padj 阈值；"
                       "曲线下降越陡说明结果对倍数阈值越敏感。",
                       "threshold grid sensitivity of significant gene counts",
                       {"contrast": cid, "alpha_levels": alpha_levels, "lfc_levels": lfc_levels,
                        "alpha": alpha, "lfc_threshold": lfc_threshold})

        # 20. group mean heatmap
        gm_matrix_df = pd.DataFrame(
            gm_matrix, index=gm_ids, columns=group_order)
        gm_labels_ordered = [str(labels.get(g, g)) for g in gm_ids]
        with _plate() as plt:
            fig_gm, _z_gm, _o_gm, _ax_gm = _gene_heatmap(
                plt, gm_matrix_df, gm_labels_ordered,
                f"Group mean expression of top differential genes ({pair_label})",
                cluster_rows=True, vmin=-2.0, vmax=2.0)
            reg.figure(DE_SECTION, f"{csid}_group_mean_heatmap", fig_gm,
                       f"多组均值热图：{pair_label}",
                       f"{pair_label}；有效差异基因前 {top_gene_n} 个在 {len(group_order)} 个分组"
                       f"（{', '.join(group_order)}）的平均 VST 表达，按基因跨组行 z 分数并聚类；"
                       f"分组样本数：" + "，".join(f"{g}=n{int((groups == g).sum())}" for g in group_order) + "。",
                       "每行一个基因、每列一个分组；颜色为跨组行 z 分数（红高蓝低），"
                       "用于查看显著基因在组间的平均表达方向与模式。",
                       "row z-score of group mean VST expression",
                       {"contrast": cid, "n_genes": top_gene_n, "groups": group_order})

        # 21. QQ plot of p-values
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(5.6, 5.0))
            p_sorted = np.sort(pval_arr[np.isfinite(pval_arr)])
            n_p = len(p_sorted)
            if n_p > 0:
                exp = -np.log10((np.arange(1, n_p + 1) - 0.5) / n_p)
                obs = -np.log10(np.clip(p_sorted, 1e-300, None))
                step = max(1, n_p // 4000)
                ax.scatter(exp[::step], obs[::step], s=6, color=PALETTE[0], alpha=0.5,
                           linewidths=0)
                lim = float(max(exp.max(), obs.max())) * 1.05
                ax.plot([0, lim], [0, lim], color=UP, linestyle="--", linewidth=0.9)
                ax.set_xlim(0, lim)
                ax.set_ylim(0, lim)
            ax.set_xlabel("Expected -log10(p)")
            ax.set_ylabel("Observed -log10(p)")
            ax.set_title(f"QQ plot of p-values ({pair_label}, lambda={lam:.3f})")
            ax.grid(alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_qq_plot", fig, f"P 值 QQ 图：{pair_label}",
                       f"{pair_label}；{n_tested} 个检验基因的 p 值分位数与均匀分布期望对比，"
                       f"基因组膨胀因子 lambda={lam:.3f}，padj<{alpha:g} 的显著基因 {n_sig} 个。",
                       "横轴为均匀分布期望的 -log10(p)，纵轴为观测 -log10(p)；"
                       "点沿对角线表示符合零假设，尾部上翘表示富集真实差异信号。",
                       "QQ plot of observed vs expected uniform p-values",
                       {"contrast": cid, "n_tested": n_tested, "lambda": lam})

        # 22. ranked statistic plot
        stat_arr = tested["stat_num"].to_numpy(dtype=float)
        stat_order = np.argsort(-stat_arr, kind="mergesort")
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            x_rank = np.arange(1, n_tested + 1)
            ax.scatter(x_rank, stat_arr[stat_order], s=6, color=NEUTRAL, alpha=0.5,
                       linewidths=0, rasterized=bool(n_tested > 5000))
            if np.any(sig_mask):
                sig_ranks = [int(tested.at[i, "rank"]) for i in np.where(sig_mask)[0]]
                # positions in the sorted-by-stat array
                rank_to_pos = {int(tested.at[i, "rank"]): pos for pos, i in enumerate(stat_order)}
                sig_pos = [rank_to_pos[r] + 1 for r in sig_ranks if r in rank_to_pos]
                sig_cols = [UP if tested.at[i, "lfc_num"] > 0 else DOWN for i in np.where(sig_mask)[0]]
                ax.scatter(sig_pos, stat_arr[np.array([rank_to_pos[int(tested.at[i, "rank"])] for i in np.where(sig_mask)[0]])],
                           s=16, c=sig_cols, linewidths=0, zorder=3,
                           label=f"padj < {alpha:g} (n={n_sig})")
            ax.axhline(0, color=_MUTED, linewidth=0.8)
            ax.set_xlabel("Gene rank (by test statistic, descending)")
            ax.set_ylabel("Test statistic")
            ax.set_title(f"Ranked test statistic ({pair_label})")
            ax.legend(frameon=False, fontsize=7.5)
            ax.grid(alpha=0.25)
            reg.figure(DE_SECTION, f"{csid}_rank_stat", fig, f"差异基因统计量排序图：{pair_label}",
                       f"{pair_label}；将 {n_tested} 个检验基因按统计量降序排列，显示统计量分布；"
                       f"padj<{alpha:g} 的显著基因 {n_sig} 个（橙色上调 {n_up}、蓝色下调 {n_down}）；"
                       f"统计量范围 {_fmt_num(float(stat_arr.min()))} 至 {_fmt_num(float(stat_arr.max()))}。",
                       "横轴为按统计量降序的基因排名，纵轴为检验统计量；显著基因集中在两端，"
                       "用于判断信号强度与是否存在大量弱显著噪声。",
                       "test statistic ranked across tested genes",
                       {"contrast": cid, "n_tested": n_tested, "n_significant": n_sig})

        # 23. multi-group trend (3+ groups only)
        if len(group_order) >= 3:
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(6.4, 4.4))
                for c in range(1, n_clusters + 1):
                    sub_c = vis_df.loc[cluster_ids == c]
                    ids_c = sub_c["gene_id"].astype(str).tolist()
                    if not ids_c:
                        continue
                    group_prof = []
                    for g in group_order:
                        cols_g = [s for s in sample_order_de if groups.get(s) == g]
                        if cols_g:
                            mat_g = vis_z.loc[ids_c, cols_g].to_numpy(dtype=float)
                            group_prof.append(float(np.mean(mat_g)))
                        else:
                            group_prof.append(0.0)
                    ax.plot(np.arange(len(group_order)), group_prof, marker="o", markersize=4,
                            linewidth=1.4, color=PALETTE[(c - 1) % len(PALETTE)], label=f"C{c}")
                ax.set_xticks(np.arange(len(group_order)))
                ax.set_xticklabels(group_order, fontsize=8)
                ax.axhline(0, color=_MUTED, linewidth=0.7)
                ax.set_ylabel("Mean row z-score")
                ax.set_title(f"Cluster expression trend across groups ({pair_label})")
                ax.legend(frameon=False, fontsize=7, ncol=2)
                ax.grid(axis="y", alpha=0.22)
                reg.figure(DE_SECTION, f"{csid}_group_trend", fig,
                           f"多组表达趋势图：{pair_label}",
                           f"{pair_label}；{len(group_order)} 个分组（{', '.join(group_order)}）上各"
                           f" k-means 簇（k={n_clusters}）的平均行 z 分数趋势；样本 n={len(sample_order_de)}。",
                           "横轴为分组、纵轴为簇内基因平均行 z 分数；每条线为一个 k-means 簇，"
                           "用于观察多组设计下的表达变化模式。",
                           "cluster mean row z-score across groups",
                           {"contrast": cid, "groups": group_order, "n_clusters": n_clusters})
    # === DE_FIGURES ===
    summary_rows = []
    for cid, cs in contrast_summaries.items():
        summary_rows.append({
            "contrast_id": cid, "reference": cs["reference"], "target": cs["target"],
            "variable": cs["variable"], "n_tested": cs["n_tested"],
            "n_significant": cs["n_significant"], "n_up": cs["n_up"], "n_down": cs["n_down"],
            "n_both": cs["n_both"], "n_up_both": cs["n_up_both"], "n_down_both": cs["n_down_both"],
            "n_lfc_only": cs["n_lfc_only"], "min_padj": cs["min_padj"],
            "max_abs_log2fc": cs["max_abs_log2fc"], "lambda": cs["lambda"],
            "visualisation_set_rule": cs["visualisation_set_rule"],
            "n_vis_genes": cs["n_vis_genes"], "n_kmeans_clusters": cs["n_kmeans_clusters"],
            "n_core_boxplots": cs["n_core_boxplots"],
        })
    cross_summary = pd.DataFrame(summary_rows)
    reg.table(DE_SECTION, "cross_contrast_summary", cross_summary,
              "跨对比汇总表",
              f"共 {len(cross_summary)} 个对比；每个对比的检验基因数、显著基因数、上/下调数、"
              f"双阈值数、最小 padj、最大 |log2FC| 与聚类/核心基因图数量；"
              + "；".join(f"{r['contrast_id']}: n_sig={int(r['n_significant'])} (up={int(r['n_up'])}, down={int(r['n_down'])})"
                          for _, r in cross_summary.iterrows()) + "。",
              "每个对比一行；n_significant 为 padj<alpha 的基因数，n_both 为同时满足倍数阈值的基因数。",
              "per-contrast differential summary",
              {"n_contrasts": int(len(cross_summary)), "alpha": alpha,
               "lfc_threshold": lfc_threshold})

    primary_rows = []
    for cid, cs in contrast_summaries.items():
        csid = _safe_id(cid)
        up_s, down_s = contrast_up_sets.get(cid, set()), contrast_down_sets.get(cid, set())
        for gid in sorted(contrast_primary_sets.get(cid, set())):
            direction = "up" if gid in up_s else ("down" if gid in down_s else "none")
            primary_rows.append({
                "contrast_id": cid, "reference": cs["reference"], "target": cs["target"],
                "gene_id": gid, "gene_name": str(labels.get(gid, gid)), "direction": direction,
            })
    primary_table = pd.DataFrame(primary_rows, columns=[
        "contrast_id", "reference", "target", "gene_id", "gene_name", "direction"])
    reg.table(DE_SECTION, "cross_contrast_primary_sets", primary_table,
              "跨对比主显著基因归属表",
              f"各对比 padj<{alpha:g} 主显著基因集合的长表，共 {len(primary_table)} 行、"
              f"{len(contrast_summaries)} 个对比；用于跨对比重叠统计与 UpSet 图。",
              "按对比×基因一行；direction 为上调/下调方向（基于 log2FC 符号）。",
              "long table of significant genes per contrast (padj < alpha)",
              {"n_contrasts": len(contrast_summaries), "n_rows": int(len(primary_table)),
               "alpha": alpha})

    union_ids = sorted(set().union(*contrast_primary_sets.values())) if contrast_primary_sets else []
    status_rows = []
    contrast_raw_lookup: dict[str, pd.DataFrame] = {}
    for cid in contrast_summaries:
        raw_c = data["differential"].get(cid)
        if isinstance(raw_c, pd.DataFrame) and not raw_c.empty:
            frame_c = raw_c.copy()
            frame_c["gene_id"] = frame_c["gene_id"].astype(str)
            frame_c["lfc_c"] = pd.to_numeric(frame_c["log2FoldChange"], errors="coerce").fillna(0.0)
            frame_c["padj_c"] = pd.to_numeric(frame_c["padj"], errors="coerce").fillna(1.0)
            frame_c = frame_c.drop_duplicates("gene_id").set_index("gene_id")
            contrast_raw_lookup[cid] = frame_c
    for gid in union_ids:
        row = {"gene_id": gid, "gene_name": str(labels.get(gid, gid)),
               "n_significant_contrasts": 0}
        for cid in contrast_summaries:
            csid = _safe_id(cid)
            up_s, down_s = contrast_up_sets.get(cid, set()), contrast_down_sets.get(cid, set())
            sig_here = gid in contrast_primary_sets.get(cid, set())
            direction = "up" if gid in up_s else ("down" if gid in down_s else "none")
            lkp = contrast_raw_lookup.get(cid)
            lfc_val = float(lkp.at[gid, "lfc_c"]) if lkp is not None and gid in lkp.index else 0.0
            padj_val = float(lkp.at[gid, "padj_c"]) if lkp is not None and gid in lkp.index else 1.0
            row[f"sig_{csid}"] = bool(sig_here)
            row[f"direction_{csid}"] = direction
            row[f"log2FC_{csid}"] = lfc_val
            row[f"padj_{csid}"] = padj_val
            row["n_significant_contrasts"] += int(sig_here)
        status_rows.append(row)
    if status_rows:
        status_table = pd.DataFrame(status_rows)
        status_table = status_table.sort_values(
            ["n_significant_contrasts", "gene_id"], ascending=[False, True], kind="mergesort"
        ).reset_index(drop=True)
    else:
        status_table = pd.DataFrame(columns=["gene_id", "gene_name", "n_significant_contrasts"])
    reg.table(DE_SECTION, "cross_contrast_gene_status", status_table,
              "跨对比基因状态表",
              f"所有对比显著基因并集共 {len(status_table)} 个基因，给出每个对比下的显著标记、"
              f"方向、log2FC 与 padj；至少在 2 个对比显著的基因 "
              f"{int((status_table['n_significant_contrasts'] >= 2).sum()) if len(status_table) else 0} 个。",
              "按基因一行；sig_<contrast>/direction_<contrast>/log2FC_<contrast>/padj_<contrast> 为各对比结果。",
              "gene-level status across contrasts (union of significant genes)",
              {"n_contrasts": len(contrast_summaries), "n_genes_union": int(len(status_table)),
               "alpha": alpha})

    if len(contrast_summaries) >= 2:
        contrast_ids = list(contrast_summaries.keys())
        overlap_rows = []
        for i, cid_a in enumerate(contrast_ids):
            for cid_b in contrast_ids[i + 1:]:
                sa = contrast_primary_sets.get(cid_a, set())
                sb = contrast_primary_sets.get(cid_b, set())
                inter = len(sa & sb)
                union_n = len(sa | sb)
                ua, ub = contrast_up_sets.get(cid_a, set()), contrast_up_sets.get(cid_b, set())
                da, db = contrast_down_sets.get(cid_a, set()), contrast_down_sets.get(cid_b, set())
                iu = len(ua & ub)
                idd = len(da & db)
                overlap_rows.append({
                    "contrast_a": cid_a, "contrast_b": cid_b,
                    "n_sig_a": len(sa), "n_sig_b": len(sb),
                    "intersection": inter, "union": union_n,
                    "jaccard": float(inter / union_n) if union_n else 0.0,
                    "up_up_intersection": iu,
                    "down_down_intersection": idd,
                    "up_jaccard": float(iu / len(ua | ub)) if (ua | ub) else 0.0,
                    "down_jaccard": float(idd / len(da | db)) if (da | db) else 0.0,
                })
        overlap_df = pd.DataFrame(overlap_rows, columns=[
            "contrast_a", "contrast_b", "n_sig_a", "n_sig_b", "intersection", "union",
            "jaccard", "up_up_intersection", "down_down_intersection", "up_jaccard",
            "down_jaccard"])
        reg.table(DE_SECTION, "cross_contrast_overlap", overlap_df, "跨对比重叠表",
                  f"{len(contrast_ids)} 个对比两两显著基因集合的 {len(overlap_df)} 个比较；"
                  f"最大交集 {int(overlap_df['intersection'].max())}，"
                  f"最大 Jaccard={_fmt_num(float(overlap_df['jaccard'].max()))}。",
                  "每行一对对比；intersection 为共同显著基因数，jaccard=交集/并集。",
                  "pairwise overlap of significant gene sets across contrasts",
                  {"n_contrasts": len(contrast_ids), "n_pairs": int(len(overlap_df))})

        # cross-contrast summary bar
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(max(6.4, 1.1 * len(contrast_ids) + 2.6), 4.4))
            x_c = np.arange(len(contrast_ids))
            ups = [contrast_summaries[c]["n_up"] for c in contrast_ids]
            downs = [contrast_summaries[c]["n_down"] for c in contrast_ids]
            w = 0.36
            ax.bar(x_c - w / 2, ups, width=w, color=UP, label="up (padj<alpha)")
            ax.bar(x_c + w / 2, downs, width=w, color=DOWN, label="down (padj<alpha)")
            for i in range(len(contrast_ids)):
                ax.text(x_c[i] - w / 2, ups[i], str(int(ups[i])), ha="center", va="bottom", fontsize=7)
                ax.text(x_c[i] + w / 2, downs[i], str(int(downs[i])), ha="center", va="bottom", fontsize=7)
            ax.set_xticks(x_c)
            ax.set_xticklabels(contrast_ids, rotation=20, ha="right", fontsize=7.5)
            ax.set_ylabel("Number of genes")
            ax.set_title(f"Differential gene counts across contrasts (alpha={alpha:g})")
            ax.legend(frameon=False, fontsize=8)
            ax.grid(axis="y", alpha=0.25)
            reg.figure(DE_SECTION, "cross_contrast_summary_bar", fig, "跨对比差异基因数汇总图",
                       f"{len(contrast_ids)} 个对比在 padj<{alpha:g} 下的上调与下调基因数："
                       + "；".join(f"{c}: up={int(ups[i])}, down={int(downs[i])}"
                                   for i, c in enumerate(contrast_ids)) + "。",
                       "横轴为对比 ID，纵轴为显著基因数；橙色为上调、蓝色为下调；用于比较各对比的效应规模。",
                       "grouped bar chart of up/down gene counts per contrast",
                       {"n_contrasts": len(contrast_ids), "alpha": alpha,
                        "up_counts": [int(v) for v in ups], "down_counts": [int(v) for v in downs]})

        # cross-contrast UpSet
        with _plate() as plt:
            cross_sets = {cid: set(contrast_primary_sets.get(cid, set())) for cid in contrast_ids}
            fig = _upset_figure(plt, cross_sets,
                                f"Overlap of significant genes across contrasts (padj<{alpha:g})",
                                max_intersections=20)
            reg.figure(DE_SECTION, "cross_contrast_upset", fig, "跨对比显著基因 UpSet 图",
                       f"{len(contrast_ids)} 个对比在 padj<{alpha:g} 下的显著基因集合大小为："
                       + "，".join(f"{cid}={len(cross_sets[cid])}" for cid in contrast_ids)
                       + f"；并集 {len(set().union(*cross_sets.values())) if cross_sets else 0} 个基因。",
                       "左侧为各对比显著基因集合大小，顶部为交集大小，下方点阵表示交集组成；"
                       "用于识别多个对比共有的核心差异基因。",
                       "UpSet-style intersection matrix of cross-contrast significant gene sets",
                       {"n_contrasts": len(contrast_ids), "alpha": alpha,
                        "set_sizes": {cid: len(cross_sets[cid]) for cid in contrast_ids}})

        # cross-contrast Jaccard heatmap
        with _plate() as plt:
            n_con = len(contrast_ids)
            jac = np.eye(n_con)
            for i in range(n_con):
                for j in range(n_con):
                    if i != j:
                        sa = contrast_primary_sets.get(contrast_ids[i], set())
                        sb = contrast_primary_sets.get(contrast_ids[j], set())
                        jac[i, j] = float(len(sa & sb) / len(sa | sb)) if (sa | sb) else 0.0
            fig, ax = plt.subplots(figsize=(max(5.2, 0.65 * n_con + 2.2), max(4.4, 0.6 * n_con + 2.0)))
            im = ax.imshow(jac, cmap=theme.continuous_cmap(), vmin=0.0, vmax=1.0,
                           interpolation="nearest")
            ax.set_xticks(np.arange(n_con))
            ax.set_yticks(np.arange(n_con))
            ax.set_xticklabels(contrast_ids, rotation=45, ha="right", fontsize=7)
            ax.set_yticklabels(contrast_ids, fontsize=7)
            for i in range(n_con):
                for j in range(n_con):
                    ax.text(j, i, f"{jac[i, j]:.2f}", ha="center", va="center", fontsize=7,
                            color="white" if jac[i, j] > 0.55 else _INK)
            ax.set_title(f"Jaccard similarity of significant gene sets (alpha={alpha:g})")
            fig.colorbar(im, ax=ax, shrink=0.78, label="Jaccard index")
            reg.figure(DE_SECTION, "cross_contrast_jaccard_heatmap", fig,
                       "跨对比 Jaccard 相似性热图",
                       f"{len(contrast_ids)} 个对比显著基因集合的 Jaccard 指数矩阵（{n_con}×{n_con}）；"
                       f"非对角最大 Jaccard={_fmt_num(float(np.max(jac[~np.eye(n_con, dtype=bool)])) if n_con > 1 else 1.0)}。",
                       "行列均为对比 ID；数值为交集/并集，越接近 1 表示两个对比的显著基因集合越相似。",
                       "Jaccard index matrix of cross-contrast significant gene sets",
                       {"n_contrasts": n_con, "alpha": alpha})

    return {"contrasts": contrast_summaries}


# ---------------------------------------------------------------------------
# public entry point
# ---------------------------------------------------------------------------
def run_qc_diff_deep(package: Path, ctx: dict) -> dict:
    """Run the deep QC and differential layers and write figures, tables and manifest.

    ``package`` is the delivery package root (``ctx['out_dir']``); every returned path is
    relative to it (POSIX). Figures are PNG + PDF with the same stem; tables are TSV.
    """
    package = Path(package)
    package.mkdir(parents=True, exist_ok=True)
    data = _prepare(ctx)
    reg = _Registry(package)
    qc_summary = _qc_deep(reg, data)
    de_summary = _diff_deep(reg, data)

    n_qc_fig = sum(1 for f in reg.figures if f["id"].startswith("qc_"))
    n_de_fig = len(reg.figures) - n_qc_fig
    n_qc_tab = sum(1 for t in reg.tables if t["id"].startswith("qc_"))
    n_de_tab = len(reg.tables) - n_qc_tab
    group_counts = {g: int((data["groups"] == g).sum()) for g in _group_levels(data["groups"])}
    summary = {
        "family": "qc_diff",
        "n_figures": int(len(reg.figures)),
        "n_tables": int(len(reg.tables)),
        "n_qc_figures": int(n_qc_fig),
        "n_qc_tables": int(n_qc_tab),
        "n_differential_figures": int(n_de_fig),
        "n_differential_tables": int(n_de_tab),
        "n_samples": int(len(data["samples"])),
        "n_genes": int(data["counts"].shape[0]),
        "samples": data["samples"],
        "groups": group_counts,
        "thresholds": {"alpha": data["alpha"], "lfc_threshold": data["lfc_threshold"]},
        "seed": data["seed"],
        "organism": data["organism"],
        "qc": _jsonable(qc_summary),
        "differential": {
            "n_contrasts": int(len(de_summary["contrasts"])),
            "by_contrast": _jsonable(de_summary["contrasts"]),
        },
        "manifest": MANIFEST_REL.as_posix(),
    }
    manifest = {
        "schema": "omicsflow.qc_diff_deep/1",
        "family": "qc_diff",
        "summary": _jsonable(summary),
        "figures": _jsonable(reg.figures),
        "tables": _jsonable(reg.tables),
    }
    manifest_path = package / MANIFEST_REL
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                             encoding="utf-8")
    return {
        "family": "qc_diff",
        "figures": _jsonable(reg.figures),
        "tables": _jsonable(reg.tables),
        "summary": _jsonable(summary),
    }


