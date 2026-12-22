"""Multi-view / multi-omics integration family for bulk RNA-seq delivery (Epic V2-B).

Views
-----
* ``expression`` — top variable genes from ``ctx["vst"]``/``ctx["normalised"]``;
* ``pathway`` — functional layer from ``ctx["gene_sets"]`` using the same deterministic
  ssGSEA scoring as the pathway-activity family (with a deterministic mean z-score
  fallback when symbol mapping or gseapy is unavailable);
* optional ``additional:*`` — extra omics matrices from ``ctx["additional_omics"]``
  (``dict[name -> sample x feature DataFrame]``), e.g. protein / metabolite / methylation.

Method
------
Each view is standardised per feature and analysed with PCA (SVD).  A joint multi-view
PCA (concatenated block-scaled standardised views, equal total variance per view; a
JIVE-style shared-factor decomposition) gives joint sample factors, per-view loadings
and view contributions.  Consensus clustering is computed on the average cross-view
sample Pearson similarity matrix with subsampling stability.  Cross-view feature
correlations, canonical correlation analysis (CCA on per-view PCA scores) and
cluster-phenotype association complete the framework.

Outputs land under ``<package>/9.Advanced/integration/`` (PNG 300 dpi + PDF with cleared
dates, TSV tables and ``manifest.json``).  When only transcriptomics is supplied the
summary explicitly notes that no independent second omics layer was provided and that
the transcriptome-internal (expression + pathway) integration framework ran.  An
independent R reference (base SVD / cancor) is kept in
``scripts/references/integration_ref.R``.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import theme

FAMILY = "integration"
BASE_REL = Path("9.Advanced") / "integration"
MIN_SAMPLES = 5
MAX_EXPR_FEATURES = 80
MAX_PATHWAY_FEATURES = 60
MAX_ADDITIONAL_FEATURES = 60
MAX_CROSS_FEATURES = 15
N_COMPONENTS = 3
N_JOINT = 3
CONSENSUS_B_SMALL = 20
CONSENSUS_B = 30
PDF_METADATA = {"CreationDate": None, "ModDate": None}
SINGLE_OMICS_NOTE = "未提供独立第二组学层；执行转录组内多视图（表达+通路）整合框架，additional_omics 可供扩展"


# --------------------------------------------------------------------------- generic helpers
def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        value = float(value)
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return value
    return value


def _safe_token(text: Any, maxlen: int = 60) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    return (token[:maxlen].rstrip("._-") if len(token) > maxlen else token) or "view"


def _rel(path: Path, package: Path) -> str:
    return Path(path).resolve().relative_to(Path(package).resolve()).as_posix()


def _sanitize_pdf(path: Path) -> None:
    try:
        data = path.read_bytes()
    except OSError:
        return
    cleaned = re.sub(rb"/(CreationDate|ModDate)\s*\([^)]*\)", b"", data)
    if cleaned != data:
        try:
            path.write_bytes(cleaned)
        except OSError:
            pass


@contextmanager
def _plate():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with plt.rc_context():
        theme.apply_rcparams(plt)
        plt.rcParams["axes.unicode_minus"] = False
        yield plt


def _save_fig(plt, fig, base: Path) -> dict[str, Path]:
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    png = base.with_suffix(".png")
    pdf = base.with_suffix(".pdf")
    dpi = int(theme.figure_spec()["dpi"])
    fig.savefig(png, dpi=dpi, facecolor="white")
    fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
    plt.close(fig)
    _sanitize_pdf(pdf)
    return {"png": png, "pdf": pdf}


def _empty(message: str) -> dict[str, Any]:
    summary = {
        "status": "skipped", "headline": "多组学整合：已跳过", "detail": str(message),
        "note": str(message), "value": 0.0, "figure": "", "n_figures": 0, "n_tables": 0,
    }
    return {"family": FAMILY, "figures": [], "tables": [], "summary": summary,
            "skipped": True, "status": "skipped", "error": str(message)}


def _pca_svd(Z: np.ndarray, n_components: int = N_COMPONENTS) -> dict[str, Any]:
    """Deterministic SVD PCA on a samples x features matrix (already standardised)."""
    Z = np.asarray(Z, dtype=float)
    n_samples, n_features = Z.shape
    if n_samples == 0 or n_features == 0:
        return {"scores": np.zeros((n_samples, 0)), "loadings": np.zeros((n_features, 0)),
                "variance": np.zeros(0), "singular_values": np.zeros(0)}
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    total = float(np.sum(S ** 2))
    k = int(min(n_components, len(S), n_samples, n_features))
    U, S, Vt = U[:, :k], S[:k], Vt[:k]
    for comp in range(k):
        idx = int(np.argmax(np.abs(Vt[comp])))
        if Vt[comp, idx] < 0:
            Vt[comp] *= -1.0
            U[:, comp] *= -1.0
    variance = (S ** 2) / total * 100.0 if total > 0 else np.zeros(k)
    scores = U * S[None, :]
    loadings = Vt.T  # features x components (unit norm columns)
    return {"scores": scores, "loadings": loadings, "variance": variance, "singular_values": S}


def _standardize(df: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    X = df.to_numpy(dtype=float)
    mean = X.mean(axis=0) if X.size else np.zeros(X.shape[1])
    sd = X.std(axis=0, ddof=1) if X.shape[0] > 1 else np.zeros(X.shape[1])
    sd = np.where((~np.isfinite(sd)) | (sd <= 0), 1.0, sd)
    mean = np.where(np.isfinite(mean), mean, 0.0)
    Z = (X - mean) / sd
    Z = np.nan_to_num(Z, nan=0.0, posinf=0.0, neginf=0.0)
    return pd.DataFrame(Z, index=df.index, columns=df.columns), mean, sd


# --------------------------------------------------------------------------- input handling
def _expression_input(ctx: dict) -> tuple[pd.DataFrame, str]:
    for key, label in (("vst", "vst"), ("normalised", "normalised")):
        frame = ctx.get(key)
        if isinstance(frame, pd.DataFrame) and frame.size:
            data = frame.copy()
            data.index = data.index.astype(str)
            data.columns = data.columns.astype(str)
            data = data.apply(pd.to_numeric, errors="coerce").dropna(how="all")
            if data.empty:
                continue
            data = data.fillna(data.mean(axis=1)).dropna(axis=0, how="any")
            return data, label
    return pd.DataFrame(), "none"


def _gene_name_map(ctx: dict, genes: list[str]) -> pd.Series:
    raw = ctx.get("gene_names")
    if isinstance(raw, pd.Series):
        series = raw.copy()
        series.index = series.index.astype(str)
        mapped = series.reindex(genes)
    elif isinstance(raw, dict):
        mapped = pd.Series(raw).reindex(genes)
    else:
        mapped = pd.Series(index=genes, dtype=object)
    mapped = mapped.astype(object)
    missing = mapped.isna() | mapped.astype(str).str.strip().isin(["", "nan", "None", "NA"])
    mapped[missing] = pd.Series(genes, index=genes)[missing]
    return mapped.astype(str)


def _align_series(obj: Any, samples: list[str]) -> pd.Series | None:
    if obj is None:
        return None
    if isinstance(obj, pd.Series):
        series = obj.copy()
        series.index = series.index.astype(str)
        if len(set(samples) & set(series.index)) > 0:
            return series.reindex(samples)
        if len(series) == len(samples):
            return pd.Series(series.to_numpy(), index=samples)
        return None
    if isinstance(obj, dict):
        return pd.Series(obj).reindex(samples)
    try:
        series = pd.Series(obj)
    except Exception:  # noqa: BLE001
        return None
    if len(series) == len(samples):
        series.index = samples
        return series
    return None


def _resolve_groups(ctx: dict, samples: list[str]) -> tuple[pd.Series, str]:
    groups = _align_series(ctx.get("groups"), samples)
    if groups is not None:
        cleaned = groups.astype(str).str.strip()
        cleaned = cleaned.where(~cleaned.isin(["", "nan", "None", "NA"]))
        if cleaned.notna().sum() >= 2 and len(set(cleaned.dropna().tolist())) >= 1:
            name = str(groups.name) if groups.name is not None else "group"
            missing = cleaned.isna()
            if missing.any():
                cleaned = cleaned.where(~missing, "unassigned")
            return pd.Series(cleaned.to_numpy(), index=samples, name=name), name
    preferred: list[str] = []
    design = ctx.get("design")
    if isinstance(design, dict) and design.get("group_column"):
        preferred.append(str(design["group_column"]))
    for contrast in ctx.get("contrasts") or []:
        if isinstance(contrast, dict) and contrast.get("variable"):
            preferred.append(str(contrast["variable"]))
    preferred += ["group", "treatment", "condition", "phenotype", "class"]
    for frame in (ctx.get("samplesheet"), ctx.get("observations")):
        if not isinstance(frame, pd.DataFrame) or frame.empty:
            continue
        data = frame.copy()
        sample_col = None
        for col in data.columns:
            if str(col).strip().lower() in {"sample", "sample_id", "sampleid"}:
                sample_col = col
                break
        if sample_col is not None:
            data[sample_col] = data[sample_col].astype(str)
            data = data.drop_duplicates(subset=[sample_col], keep="first").set_index(sample_col)
        else:
            data.index = data.index.astype(str)
        ordered = [c for c in preferred if c in data.columns] + [c for c in data.columns if c not in preferred]
        for col in ordered:
            if str(col).strip().lower() in {"sample", "sample_id", "sampleid", "id", "bam", "fastq_1", "fastq_2"}:
                continue
            series = data[col].reindex(samples).astype(str).str.strip()
            series = series.where(~series.isin(["", "nan", "None", "NA"]))
            uniq = sorted(set(series.dropna().tolist()))
            if series.notna().all() and 1 <= len(uniq) <= 12:
                return pd.Series(series.to_numpy(), index=samples, name=str(col)), str(col)
    return pd.Series(["all"] * len(samples), index=samples, name="group"), "group"


# --------------------------------------------------------------------------- pathway view
def _read_gmt_sets(path: Path) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    try:
        lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return sets
    for line in lines:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        term = parts[0].strip()
        genes = [g.strip() for g in parts[2:] if g.strip()]
        if term and genes:
            sets[term] = genes
    return sets


def _pathway_scores(ctx: dict, expr: pd.DataFrame, gene_names: pd.Series) -> tuple[pd.DataFrame, list[dict], list[str], str]:
    """Return samples x pathways score matrix using ssGSEA (or deterministic fallback)."""
    notes: list[str] = []
    samples = [str(s) for s in expr.columns]
    if not ctx.get("gene_sets"):
        return pd.DataFrame(index=samples), [], ["ctx 未提供 gene_sets，通路视图不可用。"], "none"
    try:
        from .rnaseq_pathway_activity import compute_pathway_activity

        ctx2 = dict(ctx)
        if not isinstance(ctx2.get("vst"), pd.DataFrame) or ctx2["vst"].empty:
            ctx2["vst"] = expr
        ctx2["gene_names"] = gene_names
        res = compute_pathway_activity(ctx2, max_sets_per_collection=20)
        activity = res.get("activity")
        notes.extend([str(w) for w in (res.get("warnings") or [])])
        if isinstance(activity, pd.DataFrame) and not activity.empty and activity.shape[1] > 0:
            common = [s for s in samples if s in activity.index.astype(str)]
            if len(common) >= MIN_SAMPLES:
                act = activity.copy()
                act.index = act.index.astype(str)
                act = act.reindex(common).fillna(0.0).astype(float)
                sets = res.get("sets") or []
                return act, sets, notes, "ssgsea"
    except Exception as exc:  # noqa: BLE001
        notes.append(f"ssGSEA 视图计算失败：{type(exc).__name__}: {exc}")

    # deterministic fallback: mean z-score of mapped member genes per gene set
    symbol_expr = expr.copy()
    symbols = gene_names.reindex([str(g) for g in expr.index]).astype(str)
    symbol_expr.index = symbols.to_numpy()
    symbol_expr = symbol_expr.groupby(level=0, sort=True).mean()
    z = symbol_expr.sub(symbol_expr.mean(axis=1), axis=0)
    sd = symbol_expr.std(axis=1, ddof=1).replace(0, np.nan)
    z = z.div(sd, axis=0).fillna(0.0)
    available = set(z.index.astype(str))
    rows: dict[str, pd.Series] = {}
    sets_meta: list[dict] = []
    raw_paths = ctx.get("gene_sets") or {}
    items: list[tuple[str, Any]] = []
    if isinstance(raw_paths, dict):
        items = [(str(k), v) for k, v in raw_paths.items()]
    elif isinstance(raw_paths, (list, tuple)):
        items = [(f"set_{i}", v) for i, v in enumerate(raw_paths)]
    elif isinstance(raw_paths, (str, Path)):
        items = [("gene_sets", raw_paths)]
    for collection, value in items:
        if isinstance(value, (str, Path)):
            sets = _read_gmt_sets(Path(value))
        elif isinstance(value, dict):
            sets = {str(k): (v.split() if isinstance(v, str) else list(v)) for k, v in value.items()}
        else:
            continue
        for term, genes in sorted(sets.items()):
            mapped = sorted(set(str(g) for g in genes) & available)
            if len(mapped) < 3:
                continue
            rows[term] = z.loc[mapped].mean(axis=0)
            sets_meta.append({"term": term, "collection": collection, "n_genes_in_set": len(genes),
                              "n_genes_mapped": len(mapped), "mapped_genes": mapped})
    if not rows:
        notes.append("基因集无法映射到表达矩阵（可能缺少基因符号映射），通路视图为空。")
        return pd.DataFrame(index=samples), [], notes, "empty"
    act = pd.DataFrame(rows).T
    act = act.reindex(columns=samples).fillna(0.0).astype(float)
    notes.append("使用确定性平均 z 分数作为通路评分回退方案。")
    return act, sets_meta, notes, "mean_zscore"


# --------------------------------------------------------------------------- view construction
def _build_views(ctx: dict, expr: pd.DataFrame, gene_names: pd.Series) -> tuple[list[dict], dict[str, Any], list[str]]:
    samples = [str(s) for s in expr.columns]
    views: list[dict] = []
    info: dict[str, Any] = {}
    warnings_list: list[str] = []

    # view 1: expression top variable genes
    var = expr.var(axis=1, ddof=1).fillna(0.0)
    order = np.lexsort((np.asarray([str(g) for g in expr.index]), -var.to_numpy(dtype=float)))
    expr_genes = [str(expr.index[i]) for i in order[:min(MAX_EXPR_FEATURES, len(order))]]
    if expr_genes:
        mat = expr.loc[expr_genes].T.reindex(samples)
        mat.index.name = "sample"
        labels = {g: str(gene_names.get(g, g)) for g in expr_genes}
        views.append({"key": "expression", "name": "Expression", "type": "expression",
                      "matrix": mat.astype(float), "features": expr_genes,
                      "labels": labels, "meta": {"source_genes": int(expr.shape[0])}})

    # view 2: pathway activity from gene_sets
    act, sets_meta, path_notes, path_method = _pathway_scores(ctx, expr, gene_names)
    warnings_list.extend(path_notes)
    info["pathway_method"] = path_method
    info["pathway_sets"] = sets_meta
    path_features: list[str] = []
    path_df = pd.DataFrame()
    if not act.empty and act.shape[1] > 0:
        pvar = act.var(axis=0, ddof=1).fillna(0.0)
        p_order = np.lexsort((np.asarray([str(c) for c in act.columns]), -pvar.to_numpy(dtype=float)))
        path_features = [str(act.columns[i]) for i in p_order[:min(MAX_PATHWAY_FEATURES, len(p_order))]]
        path_df = act.loc[:, path_features].reindex(samples).fillna(0.0).astype(float)
        path_df.index.name = "sample"
        labels = {p: str(p) for p in path_features}
        views.append({"key": "pathway", "name": "Pathway activity", "type": "pathway",
                      "matrix": path_df, "features": path_features, "labels": labels,
                      "meta": {"n_pathway_input": int(act.shape[1]), "method": path_method}})
    if path_df.empty:
        # transcriptome-only fallback second view: co-expression module scores
        fallback = _module_score_view(expr, expr_genes, seed=int(ctx.get("seed", 123) or 123))
        if fallback is not None:
            views.append(fallback)
            warnings_list.append("通路视图不可用，使用基因模块得分视图作为转录组内第二视图回退。")
            info["pathway_method"] = "module_fallback"

    # optional additional omics views
    additional_raw = ctx.get("additional_omics")
    if isinstance(additional_raw, dict):
        for name in sorted(additional_raw.keys(), key=str):
            frame = additional_raw.get(name)
            if not isinstance(frame, pd.DataFrame) or frame.empty:
                warnings_list.append(f"additional_omics[{name}] 为空或非 DataFrame，已跳过。")
                continue
            aligned = _align_additional(frame, samples)
            if aligned is None:
                warnings_list.append(f"additional_omics[{name}] 无法与表达样本对齐，已跳过。")
                continue
            if aligned.shape[1] == 0:
                warnings_list.append(f"additional_omics[{name}] 没有可用数值特征，已跳过。")
                continue
            avar = aligned.var(axis=0, ddof=1).fillna(0.0)
            a_order = np.lexsort((np.asarray([str(c) for c in aligned.columns]), -avar.to_numpy(dtype=float)))
            a_feats = [str(aligned.columns[i]) for i in a_order[:min(MAX_ADDITIONAL_FEATURES, len(a_order))]]
            mat = aligned.loc[:, a_feats].astype(float)
            mat.index.name = "sample"
            labels = {f: str(f) for f in a_feats}
            views.append({"key": f"additional:{name}", "name": str(name), "type": "additional",
                          "matrix": mat, "features": a_feats, "labels": labels,
                          "meta": {"n_input_features": int(aligned.shape[1])}})
    return views, info, warnings_list


def _align_additional(frame: pd.DataFrame, samples: list[str]) -> pd.DataFrame | None:
    data = frame.copy()
    data.index = data.index.astype(str)
    data.columns = [str(c) for c in data.columns]
    sample_set = set(samples)
    if len(sample_set & set(data.index)) >= max(2, len(samples) // 2):
        aligned = data.reindex(samples)
    elif len(sample_set & set(data.columns)) >= max(2, len(samples) // 2):
        aligned = data.T.reindex(samples)
    else:
        return None
    aligned = aligned.apply(pd.to_numeric, errors="coerce")
    aligned = aligned.dropna(axis=1, how="all")
    if aligned.shape[1] == 0:
        return None
    aligned = aligned.fillna(aligned.mean(axis=0)).fillna(0.0)
    var = aligned.var(axis=0, ddof=1).fillna(0.0)
    return aligned.loc[:, var > 0]


def _module_score_view(expr: pd.DataFrame, genes: list[str], seed: int) -> dict | None:
    samples = [str(s) for s in expr.columns]
    genes = [g for g in genes if g in expr.index]
    if len(genes) < 4:
        return None
    data = expr.loc[genes]
    z, _, _ = _standardize(data.T)
    z = z.T  # genes x samples
    try:
        from scipy.cluster.hierarchy import fcluster, linkage

        gene_corr = np.corrcoef(z.to_numpy(dtype=float))
        gene_corr = np.nan_to_num(gene_corr, nan=0.0)
        dist = np.clip(1.0 - gene_corr, 0.0, 2.0)
        np.fill_diagonal(dist, 0.0)
        condensed = dist[np.triu_indices_from(dist, k=1)]
        link = linkage(condensed, method="average")
        n_modules = int(min(3, max(2, len(genes) // 10)))
        assign = fcluster(link, t=n_modules, criterion="maxclust")
    except Exception:  # noqa: BLE001
        n_modules = 2
        assign = np.array([(i % n_modules) + 1 for i in range(len(genes))])
    rows = {}
    for m in sorted(set(int(a) for a in assign)):
        members = [genes[i] for i, a in enumerate(assign) if int(a) == m]
        if not members:
            continue
        rows[f"Module_{m}"] = z.loc[members].mean(axis=0)
    if not rows:
        return None
    mat = pd.DataFrame(rows).T.reindex(columns=samples)
    mat.index.name = "sample"
    mat = mat.T  # samples x modules
    mat.index.name = "sample"
    feats = list(rows.keys())
    return {"key": "expression_modules", "name": "Expression modules", "type": "expression_modules",
            "matrix": mat.astype(float), "features": feats,
            "labels": {f: f for f in feats}, "meta": {"n_modules": len(feats)}}


# --------------------------------------------------------------------------- statistics helpers
def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    mask = np.isfinite(p)
    vals = p[mask]
    n = len(vals)
    if n == 0:
        return out
    order = np.argsort(vals, kind="mergesort")
    ranked = vals[order] * n / np.arange(1, n + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    tmp = np.empty(n, dtype=float)
    tmp[order] = np.clip(ranked, 0.0, 1.0)
    out[mask] = tmp
    return out


def _view_similarity(Z: np.ndarray) -> np.ndarray:
    n = Z.shape[0]
    if Z.shape[1] < 2:
        return np.eye(n, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = np.corrcoef(Z)
    corr = np.nan_to_num(corr, nan=0.0, posinf=0.0, neginf=0.0)
    corr = (corr + corr.T) / 2.0
    np.fill_diagonal(corr, 1.0)
    return np.clip(corr, -1.0, 1.0)


def _cluster_on_distance(dist: np.ndarray, k: int) -> np.ndarray:
    from sklearn.cluster import AgglomerativeClustering

    n = dist.shape[0]
    k = int(max(2, min(k, n - 1 if n > 2 else n)))
    if k >= n:
        return np.arange(n, dtype=int)
    d = np.asarray(dist, dtype=float).copy()
    d = np.nan_to_num(d, nan=0.0)
    d = np.maximum(d, d.T)
    np.fill_diagonal(d, 0.0)
    try:
        model = AgglomerativeClustering(n_clusters=k, metric="precomputed", linkage="average")
        labels = model.fit_predict(d)
    except Exception:  # noqa: BLE001 - deterministic fallback
        from scipy.cluster.hierarchy import fcluster, linkage

        condensed = d[np.triu_indices_from(d, k=1)]
        link = linkage(np.maximum(condensed, 0.0), method="average")
        labels = fcluster(link, t=k, criterion="maxclust") - 1
    return np.asarray(labels, dtype=int)


def _silhouette(dist: np.ndarray, labels: np.ndarray) -> float:
    try:
        from sklearn.metrics import silhouette_score

        if len(set(labels.tolist())) < 2 or len(set(labels.tolist())) >= len(labels):
            return float("nan")
        return float(silhouette_score(dist, labels, metric="precomputed"))
    except Exception:  # noqa: BLE001
        return float("nan")


def _consensus_for_k(dist: np.ndarray, labels: np.ndarray, k: int, seed: int, n_boot: int) -> tuple[np.ndarray, dict[str, float]]:
    n = dist.shape[0]
    rng = np.random.default_rng(int(seed) + 4241 + int(k) * 17)
    m = int(max(k + 1, min(n, int(round(0.8 * n)))))
    co_count = np.zeros((n, n), dtype=float)
    co_total = np.zeros((n, n), dtype=float)
    for _ in range(int(n_boot)):
        idx = np.sort(rng.choice(n, size=m, replace=False))
        sub_dist = dist[np.ix_(idx, idx)]
        sub_labels = _cluster_on_distance(sub_dist, k)
        for a_local in range(len(idx)):
            a = int(idx[a_local])
            for b_local in range(len(idx)):
                b = int(idx[b_local])
                co_total[a, b] += 1.0
                if sub_labels[a_local] == sub_labels[b_local]:
                    co_count[a, b] += 1.0
    consensus = np.divide(co_count, co_total, out=np.zeros_like(co_count), where=co_total > 0)
    np.fill_diagonal(consensus, 1.0)
    upper = np.triu_indices(n, k=1)
    cons_vals = consensus[upper]
    valid = co_total[upper] > 0
    cons_vals = cons_vals[valid]
    if len(cons_vals) == 0:
        pac, mean_within, mean_between = float("nan"), float("nan"), float("nan")
    else:
        pac = float(np.mean((cons_vals > 0.1) & (cons_vals < 0.9)))
        same_mask = labels[upper[0]] == labels[upper[1]]
        within = cons_vals[same_mask]
        between = cons_vals[~same_mask]
        mean_within = float(np.mean(within)) if len(within) else float("nan")
        mean_between = float(np.mean(between)) if len(between) else float("nan")
    return consensus, {
        "pac": pac, "mean_within_consensus": mean_within,
        "mean_between_consensus": mean_between,
        "stability_score": (mean_within - mean_between) if math.isfinite(mean_within) and math.isfinite(mean_between) else float("nan"),
    }


def _choose_k_and_consensus(
    dist: np.ndarray, dist_views: list[np.ndarray], n_samples: int, seed: int,
) -> tuple[int, np.ndarray, np.ndarray, pd.DataFrame]:
    max_k = int(min(5, n_samples - 1))
    if max_k < 2:
        labels = np.zeros(n_samples, dtype=int)
        return 1, labels, np.ones((n_samples, n_samples), dtype=float), pd.DataFrame(
            [{"k": 1, "silhouette": np.nan, "consensus_pac": 1.0,
              "mean_within_consensus": 1.0, "mean_between_consensus": np.nan,
              "stability_score": np.nan, "n_clusters": 1, "selected": True}])
    n_boot = CONSENSUS_B_SMALL if n_samples <= 20 else CONSENSUS_B
    rows = []
    for k in range(2, max_k + 1):
        labels = _cluster_on_distance(dist, k)
        sil = _silhouette(dist, labels)
        _, stats = _consensus_for_k(dist, labels, k, seed, n_boot=n_boot)
        rows.append({"k": k, "silhouette": sil, "consensus_pac": stats["pac"],
                     "mean_within_consensus": stats["mean_within_consensus"],
                     "mean_between_consensus": stats["mean_between_consensus"],
                     "stability_score": stats["stability_score"],
                     "n_clusters": int(len(set(labels.tolist()))), "selected": False})
    table = pd.DataFrame(rows)
    sort_col = table["silhouette"].map(lambda v: -float(v) if math.isfinite(float(v)) else float("inf"))
    order = sorted(range(len(table)), key=lambda i: (float(sort_col.iloc[i]), int(table.iloc[i]["k"])))
    best_idx = order[0]
    best_k = int(table.iloc[best_idx]["k"])
    table.loc[best_idx, "selected"] = True
    best_labels = _cluster_on_distance(dist, best_k)
    consensus, _ = _consensus_for_k(dist, best_labels, best_k, seed, n_boot=n_boot)
    return best_k, best_labels, consensus, table


def _cca_pair(X: np.ndarray, Y: np.ndarray, n_components: int = 2) -> dict[str, Any]:
    """Deterministic canonical correlation analysis via whitened SVD (matches stats::cancor)."""
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    n = X.shape[0]
    if n < 3 or X.shape[1] == 0 or Y.shape[1] == 0:
        return {"corr": [], "x_scores": np.zeros((n, 0)), "y_scores": np.zeros((n, 0))}
    Xs, _, _ = _standardize(pd.DataFrame(X))
    Ys, _, _ = _standardize(pd.DataFrame(Y))
    Xs = np.nan_to_num(Xs.to_numpy(dtype=float), nan=0.0)
    Ys = np.nan_to_num(Ys.to_numpy(dtype=float), nan=0.0)
    Ux, Sx, _ = np.linalg.svd(Xs, full_matrices=False)
    Uy, Sy, _ = np.linalg.svd(Ys, full_matrices=False)
    tol_x = max(1e-10, (Sx[0] if len(Sx) else 0.0) * 1e-8)
    tol_y = max(1e-10, (Sy[0] if len(Sy) else 0.0) * 1e-8)
    rx = int(np.sum(Sx > tol_x))
    ry = int(np.sum(Sy > tol_y))
    if rx == 0 or ry == 0:
        return {"corr": [], "x_scores": np.zeros((n, 0)), "y_scores": np.zeros((n, 0))}
    Ux = Ux[:, :rx]
    Uy = Uy[:, :ry]
    cross = Ux.T @ Uy
    A, S, Bt = np.linalg.svd(cross, full_matrices=False)
    r = int(min(n_components, len(S)))
    for comp in range(r):
        idx = int(np.argmax(np.abs(Bt[comp])))
        if Bt[comp, idx] < 0:
            Bt[comp] *= -1.0
            A[:, comp] *= -1.0
    x_scores = np.sqrt(max(n - 1, 1)) * (Ux @ A[:, :r])
    y_scores = np.sqrt(max(n - 1, 1)) * (Uy @ Bt[:r].T)
    corr = []
    for comp in range(r):
        if np.std(x_scores[:, comp]) == 0 or np.std(y_scores[:, comp]) == 0:
            corr.append(float("nan"))
        else:
            corr.append(float(np.corrcoef(x_scores[:, comp], y_scores[:, comp])[0, 1]))
    return {"corr": corr, "x_scores": x_scores, "y_scores": y_scores}


def _chi_square_association(clusters: pd.Series, groups: pd.Series) -> dict[str, float]:
    from scipy import stats as _stats

    table = pd.crosstab(clusters, groups)
    out = {"chi2": float("nan"), "p_value": float("nan"), "dof": float("nan"), "cramers_v": float("nan")}
    if table.shape[0] >= 1 and table.shape[1] >= 2 and table.size > 0:
        try:
            chi2, p, dof, expected = _stats.chi2_contingency(table.to_numpy(dtype=float))
            out.update({"chi2": float(chi2), "p_value": float(p), "dof": float(dof),
                        "cramers_v": float(math.sqrt(chi2 / (table.to_numpy(dtype=float).sum() * (min(table.shape) - 1))))
                        if min(table.shape) > 1 and table.to_numpy(dtype=float).sum() > 0 else float("nan")})
        except Exception:  # noqa: BLE001
            pass
    try:
        from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

        out["ari"] = float(adjusted_rand_score(groups.astype(str).to_numpy(), clusters.astype(str).to_numpy()))
        out["nmi"] = float(normalized_mutual_info_score(groups.astype(str).to_numpy(), clusters.astype(str).to_numpy()))
    except Exception:  # noqa: BLE001
        out["ari"], out["nmi"] = float("nan"), float("nan")
    out["n_clusters"] = int(clusters.nunique())
    out["n_groups"] = int(groups.nunique())
    return out


# --------------------------------------------------------------------------- output registry
class _Output:
    def __init__(self, package: Path):
        self.package = Path(package)
        self.base_dir = self.package / BASE_REL
        self.base_dir.mkdir(parents=True, exist_ok=True)
        (self.base_dir / "tables").mkdir(parents=True, exist_ok=True)
        (self.base_dir / "figures").mkdir(parents=True, exist_ok=True)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._fig_ids: set[str] = set()
        self._table_ids: set[str] = set()

    def add_table(self, frame: pd.DataFrame, name: str, table_id: str, title: str, caption: str) -> dict:
        if table_id in self._table_ids:
            raise ValueError(f"duplicate table id: {table_id}")
        self._table_ids.add(table_id)
        path = self.base_dir / "tables" / f"{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA")
        record = {"id": table_id, "path": _rel(path, self.package), "title": title,
                  "caption": caption, "rows": int(len(frame)), "columns": int(len(frame.columns))}
        self.tables.append(record)
        return record

    def add_figure(self, plt, fig, name: str, figure_id: str, title: str, caption: str, how_to: str,
                   method: str, params: dict, table_ids: list[str]) -> dict:
        if figure_id in self._fig_ids:
            raise ValueError(f"duplicate figure id: {figure_id}")
        self._fig_ids.add(figure_id)
        saved = _save_fig(plt, fig, self.base_dir / "figures" / name)
        record = {"id": figure_id, "title": title, "caption": caption, "how_to": how_to,
                  "png": _rel(saved["png"], self.package), "pdf": _rel(saved["pdf"], self.package),
                  "method": method, "params": _jsonable(params), "tables": list(table_ids)}
        self.figures.append(record)
        return record


# --------------------------------------------------------------------------- figure helpers
def _short_label(text: str, width: int = 22) -> str:
    text = str(text)
    return text if len(text) <= width else text[: width - 1] + "…"


def _cluster_palette(n_clusters: int) -> dict[int, str]:
    return {c: theme.categorical(c % 8) for c in range(n_clusters)}


def _group_marker_styles(levels: list[str]) -> dict[str, str]:
    markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
    return {lev: markers[i % len(markers)] for i, lev in enumerate(levels)}


def _imshow_matrix(plt, matrix: np.ndarray, row_labels: list[str], col_labels: list[str], *,
                   title: str, xlabel: str, ylabel: str, cmap: Any, vmin: float, vmax: float,
                   cbar_label: str, figsize: tuple[float, float] | None = None,
                   rotate_xticks: float = 90.0, annotate: bool = False) -> Any:
    n_rows, n_cols = matrix.shape
    if figsize is None:
        figsize = (max(6.4, min(16.0, 0.28 * n_cols + 3.0)),
                   max(4.6, min(13.0, 0.24 * n_rows + 2.6)))
    fig, ax = plt.subplots(figsize=figsize)
    im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap,
                   vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks(np.arange(n_cols))
    ax.set_yticks(np.arange(n_rows))
    ax.set_xticklabels(col_labels, rotation=rotate_xticks, ha="right" if rotate_xticks else "center",
                       fontsize=theme.type_scale("note"))
    ax.set_yticklabels(row_labels, fontsize=theme.type_scale("note"))
    if annotate and n_rows * n_cols <= 400:
        for i in range(n_rows):
            for j in range(n_cols):
                val = matrix[i, j]
                if np.isfinite(val):
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                            fontsize=max(5.0, theme.type_scale("note") - 1.0), color=theme.color("ink"))
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.78, label=cbar_label)
    fig.subplots_adjust(left=0.24, right=0.90, top=0.88, bottom=0.26)
    return fig


def _dendrogram_colors(linkage_matrix: np.ndarray, leaf_clusters: list[int], palette: dict[int, str]) -> Any:
    n = len(leaf_clusters)
    children: dict[int, tuple[int, int]] = {}
    for i, row in enumerate(linkage_matrix):
        children[n + i] = (int(row[0]), int(row[1]))
    memo: dict[int, set[int]] = {}

    def leaves(node: int) -> set[int]:
        if node in memo:
            return memo[node]
        if node < n:
            res = {node}
        else:
            a, b = children[node]
            res = leaves(a) | leaves(b)
        memo[node] = res
        return res

    color_map: dict[int, str] = {}
    for node in range(2 * n - 1):
        cl = {leaf_clusters[i] for i in leaves(node)} if node < n or node in children else set()
        color_map[node] = palette.get(next(iter(cl)), theme.color("muted")) if len(cl) == 1 else theme.color("muted")

    def fn(node: int) -> str:
        return color_map.get(node, theme.color("muted"))

    return fn


# --------------------------------------------------------------------------- figures
def _build_figures(plt, out: _Output, state: dict[str, Any], method: str) -> dict[str, str]:
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    samples: list[str] = state["samples"]
    n_samples = len(samples)
    groups: pd.Series = state["groups"]
    group_levels: list[str] = state["group_levels"]
    views: list[dict] = state["views"]
    view_data: dict[str, dict] = state["view_data"]
    joint_scores: np.ndarray = state["joint_scores"]
    joint_variance: np.ndarray = state["joint_variance"]
    cluster_labels: np.ndarray = state["cluster_labels"]
    cluster_names: list[str] = state["cluster_names"]
    consensus: np.ndarray = state["consensus"]
    similarity: np.ndarray = state["similarity"]
    stability_table: pd.DataFrame = state["stability_table"]
    loadings_table: pd.DataFrame = state["loadings_table"]
    contributions: pd.DataFrame = state["contributions"]
    cross_table: pd.DataFrame = state["cross_table"]
    cca_table: pd.DataFrame = state["cca_table"]
    cca_scores: pd.DataFrame = state["cca_scores"]
    best_k: int = state["best_k"]
    n_consensus_boot: int = state["n_consensus_boot"]
    seed: int = state["seed"]
    fig_paths: dict[str, str] = {}

    cluster_ids = cluster_labels.astype(int)
    palette = _cluster_palette(best_k)
    markers = _group_marker_styles(group_levels)
    group_colors = {lev: theme.categorical(i) for i, lev in enumerate(group_levels)}
    cluster_order = sorted(range(n_samples), key=lambda i: (int(cluster_ids[i]), samples[i]))
    ordered_samples = [samples[i] for i in cluster_order]

    def order_mat(mat: np.ndarray) -> np.ndarray:
        return mat[np.ix_(cluster_order, cluster_order)]

    # 1. sample similarity heatmap
    sim_ordered = order_mat(similarity)
    fig = _imshow_matrix(
        plt, sim_ordered, ordered_samples, ordered_samples,
        title=f"Multi-view sample similarity (average Pearson r, n={n_samples})",
        xlabel="Samples (ordered by cluster)", ylabel="Samples (ordered by cluster)",
        cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, cbar_label="Similarity (Pearson r)",
        figsize=(max(6.4, 0.30 * n_samples + 3.0), max(5.2, 0.30 * n_samples + 2.4)),
        annotate=n_samples <= 20,
    )
    upper_vals = similarity[np.triu_indices(n_samples, k=1)]
    mean_sim = float(np.nanmean(upper_vals)) if len(upper_vals) else float("nan")
    rec = out.add_figure(
        plt, fig, "sample_similarity_heatmap", "integration_sample_similarity",
        "图：多视图样本相似性热图",
        f"多视图样本相似性热图：对 {len(views)} 个视图（{'、'.join(v['name'] for v in views)}）分别计算跨样本 "
        f"Pearson 相关并按视图平均，共 {n_samples} 个样本；非对角平均相似度={mean_sim:.3f}；"
        f"样本按共识聚类（K={best_k}）排序，数值见 integration_sample_similarity.tsv。",
        "行列均为样本且按聚类排序，颜色红表示样本在各视图上越相似、蓝表示相反；"
        "沿对角线的方块结构反映聚类簇内一致性，块外高值提示簇边界不清晰。",
        method, {"n_views": len(views), "n_samples": n_samples, "best_k": best_k},
        ["integration_sample_similarity"])
    fig_paths["similarity"] = rec["png"]

    # 2. consensus matrix heatmap
    cons_ordered = order_mat(consensus)
    fig = _imshow_matrix(
        plt, cons_ordered, ordered_samples, ordered_samples,
        title=f"Consensus clustering matrix (K={best_k}, B={n_consensus_boot})",
        xlabel="Samples (ordered by cluster)", ylabel="Samples (ordered by cluster)",
        cmap=theme.continuous_cmap(), vmin=0.0, vmax=1.0, cbar_label="Consensus index",
        figsize=(max(6.4, 0.30 * n_samples + 3.0), max(5.2, 0.30 * n_samples + 2.4)),
        annotate=n_samples <= 20,
    )
    best_row = stability_table[stability_table["k"] == best_k]
    pac = float(best_row["consensus_pac"].iloc[0]) if len(best_row) else float("nan")
    rec = out.add_figure(
        plt, fig, "consensus_matrix_heatmap", "integration_consensus_matrix",
        "图：共识聚类矩阵热图",
        f"共识聚类稳定性矩阵：对 {n_samples} 个样本做 {n_consensus_boot} 次 80% 子采样重聚类（K={best_k}），"
        f"颜色为两样本被分到同一簇的频率（0-1）；模糊聚类比例 PAC={pac:.3f}，"
        f"簇内平均共识度与簇间差异见 integration_cluster_stability.tsv。",
        "行列均为样本并按最终聚类排序；深色（接近 1）表示两样本在重抽样中几乎总在同一簇，"
        "浅色（接近 0）表示几乎从不在一起；清晰的深色对角块说明聚类稳定。",
        method, {"best_k": best_k, "n_boot": n_consensus_boot, "pac": pac},
        ["integration_consensus_matrix", "integration_cluster_stability"])
    fig_paths["consensus"] = rec["png"]

    # 3. joint factor heatmap (factors x ordered samples, row z-score)
    if joint_scores.size:
        k_show = joint_scores.shape[1]
        z_scores = joint_scores.copy()
        for j in range(k_show):
            col = z_scores[:, j]
            sd = float(np.std(col, ddof=1)) if len(col) > 1 else 0.0
            sd = sd if sd > 0 else 1.0
            z_scores[:, j] = (col - float(np.mean(col))) / sd
        mat = z_scores[cluster_order, :].T
        fig = _imshow_matrix(
            plt, mat, [f"Joint factor {j + 1}" for j in range(k_show)], ordered_samples,
            title=f"Joint multi-view factors (row z-score, K={best_k} clusters)",
            xlabel="Samples (ordered by cluster)", ylabel="Joint factor",
            cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5, cbar_label="Joint factor z-score",
            figsize=(max(6.4, min(15.0, 0.30 * n_samples + 3.0)), max(3.8, 0.55 * k_show + 2.6)),
            rotate_xticks=90.0,
        )
        rec = out.add_figure(
            plt, fig, "joint_factor_heatmap", "integration_joint_factor_heatmap",
            "图：样本联合因子热图",
            f"联合多视图因子热图：对 {len(views)} 个视图分别标准化特征并按 1/sqrt(特征数) 等方差拼接后做联合 SVD，"
            f"展示前 {k_show} 个联合因子在 {n_samples} 个样本中的 z 分数（样本按聚类 K={best_k} 排序）；"
            f"联合因子方差解释见 integration_joint_variance.tsv。",
            "行是联合因子、列是样本（按聚类排序）；颜色红表示该样本在该因子上得分高、蓝表示低；"
            "同一簇样本若在某因子行颜色一致，说明该因子驱动了该聚类。",
            method, {"n_joint_factors": k_show, "best_k": best_k},
            ["integration_joint_factors", "integration_joint_variance"])
        fig_paths["joint_heatmap"] = rec["png"]

    # 4. joint factor scatter
    fig, ax = plt.subplots(figsize=(6.6, 5.4))
    x = joint_scores[:, 0] if joint_scores.shape[1] >= 1 else np.zeros(n_samples)
    y = joint_scores[:, 1] if joint_scores.shape[1] >= 2 else np.zeros(n_samples)
    for ci in range(best_k):
        mask = cluster_ids == ci
        if not mask.any():
            continue
        for lev in group_levels:
            m2 = mask & (groups.reindex(samples).astype(str).to_numpy() == lev)
            if m2.any():
                ax.scatter(x[m2], y[m2], color=palette[ci], marker=markers[lev], s=theme.marker("point_large") * 1.2,
                           alpha=0.88, edgecolors="white", linewidths=0.4, zorder=3)
    if n_samples <= 24:
        rng = np.random.default_rng(int(seed) + 77)
        for i in range(n_samples):
            ax.annotate(samples[i], (x[i], y[i]), xytext=(3, 2), textcoords="offset points",
                        fontsize=theme.type_scale("note"), color=theme.color("ink"))
    cluster_handles = [Patch(facecolor=palette[ci], label=cluster_names[ci]) for ci in range(best_k)]
    group_handles = [Line2D([0], [0], marker=markers[lev], color="none", markerfacecolor=theme.color("muted"),
                            markeredgecolor=theme.color("muted"), markersize=6, label=str(lev))
                     for lev in group_levels]
    legend1 = ax.legend(handles=cluster_handles, loc="upper left", bbox_to_anchor=(1.01, 1.0),
                        frameon=False, fontsize=theme.type_scale("legend"), title="Cluster")
    ax.add_artist(legend1)
    ax.legend(handles=group_handles, loc="upper left", bbox_to_anchor=(1.01, 0.45),
              frameon=False, fontsize=theme.type_scale("legend"), title="Group")
    ax.set_xlabel("Joint factor 1")
    ax.set_ylabel("Joint factor 2")
    ax.set_title(f"Joint multi-view factor space (n={n_samples}, K={best_k})")
    ax.axhline(0, color=theme.color("grid"), linewidth=theme.line_width("grid"), zorder=0)
    ax.axvline(0, color=theme.color("grid"), linewidth=theme.line_width("grid"), zorder=0)
    ax.grid(True, alpha=0.25, linewidth=theme.line_width("grid"))
    fig.subplots_adjust(left=0.12, right=0.72, top=0.90, bottom=0.12)
    jv_text = ", ".join(f"JF{i + 1}={float(v):.1f}%" for i, v in enumerate(joint_variance[:min(2, len(joint_variance))]))
    rec = out.add_figure(
        plt, fig, "joint_factor_scatter", "integration_joint_factor_scatter",
        "图：联合因子散点图",
        f"联合多视图因子散点图：横轴/纵轴为联合因子 1/2（方差解释 {jv_text}），"
        f"颜色表示共识聚类（K={best_k}），点形表示分组（{len(group_levels)} 组），共 {n_samples} 个样本；"
        f"聚类与分组 ARI={state['group_metrics'].get('ari', float('nan')):.3f}。",
        "每个点为一个样本；颜色相同表示被分到同一共识簇，形状相同表示同一实验分组；"
        "空间上聚集且颜色一致的点说明多视图联合因子捕捉到了该簇结构。",
        method, {"n_samples": n_samples, "best_k": best_k, "n_joint_factors": int(joint_scores.shape[1])},
        ["integration_joint_factors", "integration_cluster_assignments"])
    fig_paths["joint_scatter"] = rec["png"]

    # 5. per-view PCA scatter
    show_views = views[:4]
    n_panels = len(show_views)
    n_cols = min(2, n_panels)
    n_rows = int(math.ceil(n_panels / n_cols)) if n_panels else 1
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(max(6.4, 4.8 * n_cols), max(4.2, 4.2 * n_rows)),
                             squeeze=False)
    for idx, view in enumerate(show_views):
        ax = axes[idx // n_cols][idx % n_cols]
        pca = view_data[view["key"]]["pca"]
        scores = pca["scores"]
        pc1 = scores[:, 0] if scores.shape[1] >= 1 else np.zeros(n_samples)
        pc2 = scores[:, 1] if scores.shape[1] >= 2 else np.zeros(n_samples)
        for ci in range(best_k):
            mask = cluster_ids == ci
            for lev in group_levels:
                m2 = mask & (groups.reindex(samples).astype(str).to_numpy() == lev)
                if m2.any():
                    ax.scatter(pc1[m2], pc2[m2], color=palette[ci], marker=markers[lev], s=32,
                               alpha=0.88, edgecolors="white", linewidths=0.35, zorder=3)
        var = pca["variance"]
        v1 = float(var[0]) if len(var) >= 1 else 0.0
        v2 = float(var[1]) if len(var) >= 2 else 0.0
        ax.set_xlabel(f"PC1 ({v1:.1f}%)")
        ax.set_ylabel(f"PC2 ({v2:.1f}%)")
        ax.set_title(f"{view['name']} view (p={len(view['features'])})")
        ax.grid(True, alpha=0.25, linewidth=theme.line_width("grid"))
    for idx in range(n_panels, n_rows * n_cols):
        axes[idx // n_cols][idx % n_cols].axis("off")
    fig.suptitle("Per-view PCA of samples (colour: cluster, shape: group)", fontsize=theme.type_scale("title"))
    fig.tight_layout(rect=(0, 0, 0.88, 0.95))
    rec = out.add_figure(
        plt, fig, "view_pca_scatter", "integration_view_pca_scatter",
        "图：各视图样本 PCA 散点图",
        f"各视图样本 PCA 散点图：展示 {len(show_views)} 个视图（{'、'.join(v['name'] for v in show_views)}）"
        f"的前两个主成分，样本按共识聚类（K={best_k}）着色、按分组（{len(group_levels)} 组）改变点形；"
        f"每个视图变量解释见 integration_view_pca_variance.tsv。",
        "每个面板为一个视图；点颜色为共识聚类、形状为实验分组；若各视图面板中同色样本均聚集，"
        "说明样本簇在多个视图间具有一致性。",
        method, {"n_views_shown": len(show_views), "best_k": best_k},
        ["integration_view_pca_scores", "integration_view_pca_variance"])
    fig_paths["view_pca"] = rec["png"]

    # 6. scree variance
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    if joint_variance.size:
        jx = np.arange(1, len(joint_variance) + 1)
        ax.bar(jx, joint_variance, color=theme.color("accent"), alpha=0.75, width=0.55,
               label="Joint factors")
    for i, view in enumerate(views):
        var = view_data[view["key"]]["pca"]["variance"]
        if len(var):
            ax.plot(np.arange(1, len(var) + 1), var, marker="o", color=theme.categorical(i + 1),
                    linewidth=theme.line_width("series"), markersize=4.5, label=view["name"])
    ax.set_xticks(np.arange(1, max(N_JOINT, N_COMPONENTS) + 1))
    ax.set_xlabel("Component")
    ax.set_ylabel("Variance explained (%)")
    ax.set_title("Variance explained: joint factors and per-view PCA")
    ax.grid(True, axis="y", alpha=0.3, linewidth=theme.line_width("grid"))
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=theme.type_scale("legend"))
    fig.subplots_adjust(left=0.13, right=0.70, top=0.90, bottom=0.13)
    jv1 = float(joint_variance[0]) if joint_variance.size else float("nan")
    rec = out.add_figure(
        plt, fig, "scree_variance", "integration_scree_variance",
        "图：因子方差解释图",
        f"联合因子与各视图 PCA 的方差解释比例：联合因子 1 解释 {jv1:.1f}% 的联合方差；"
        f"共 {len(views)} 个视图（{'、'.join(v['name'] for v in views)}），"
        f"数值见 integration_joint_variance.tsv 与 integration_view_pca_variance.tsv。",
        "横轴为主成分/联合因子序号，纵轴为方差解释百分比；柱为联合因子，折线为各视图内部 PCA；"
        "折线快速下降说明该视图结构可由少数主成分概括。",
        method, {"n_joint_factors": int(len(joint_variance)), "n_views": len(views)},
        ["integration_joint_variance", "integration_view_pca_variance"])
    fig_paths["scree"] = rec["png"]

    # 7. view loadings heatmap (top features per view x joint factors)
    if joint_scores.size and not loadings_table.empty:
        k_joint = int(joint_scores.shape[1])
        joint_cols = [f"joint_factor{j + 1}" for j in range(k_joint)]
        top_parts = []
        for view in views:
            sub = loadings_table[loadings_table["view"] == view["key"]].copy()
            sub = sub.sort_values(["joint_loading_norm", "feature_id"], ascending=[False, True], kind="mergesort")
            top_parts.append(sub.head(8))
        top_load = pd.concat(top_parts, ignore_index=True) if top_parts else pd.DataFrame()
        if not top_load.empty:
            mat = top_load[joint_cols].to_numpy(dtype=float)
            row_labels = [f"[{_short_label(_view_short(lv), 8)}] {_short_label(fn, 20)}"
                          for lv, fn in zip(top_load["view"], top_load["feature_name"])]
            vmax = float(np.nanmax(np.abs(mat))) if mat.size else 1.0
            vmax = vmax if vmax > 0 else 1.0
            fig = _imshow_matrix(
                plt, mat, row_labels, [f"JF{j + 1}" for j in range(k_joint)],
                title="Joint factor loadings (top features per view)",
                xlabel="Joint factor", ylabel="Feature (view)",
                cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax, cbar_label="Joint loading",
                figsize=(max(6.4, 0.55 * k_joint + 4.4), max(4.6, 0.26 * len(row_labels) + 2.6)),
                rotate_xticks=0.0,
            )
            rec = out.add_figure(
                plt, fig, "view_loadings_heatmap", "integration_view_loadings_heatmap",
                "图：联合因子载荷热图",
                f"联合因子载荷热图：每个视图按 |联合载荷| 取前 8 个特征（共 {len(row_labels)} 个特征），"
                f"展示其在 {k_joint} 个联合因子上的载荷；红色为正载荷、蓝色为负载荷，"
                f"完整特征载荷见 integration_view_loadings.tsv。",
                "行是来自各视图的代表特征（方括号为视图缩写），列是联合因子；同一因子列中多个视图特征"
                "具有同号大载荷时，提示这些特征共同定义该共享因子。",
                method, {"n_features_shown": int(len(row_labels)), "n_joint_factors": k_joint},
                ["integration_view_loadings"])
            fig_paths["loadings"] = rec["png"]

    # 8. view contributions stacked bar
    if not contributions.empty:
        factors = sorted(contributions["joint_factor"].unique().tolist())
        fig, ax = plt.subplots(figsize=(6.6, 4.8))
        bottom = np.zeros(len(factors), dtype=float)
        x_pos = np.arange(len(factors))
        for i, view in enumerate(views):
            vals = []
            for f in factors:
                sub = contributions[(contributions["joint_factor"] == f) & (contributions["view"] == view["key"])]
                vals.append(float(sub["contribution_fraction"].iloc[0]) if len(sub) else 0.0)
            ax.bar(x_pos, vals, bottom=bottom, color=theme.categorical(i), alpha=0.88,
                   width=0.58, label=view["name"])
            bottom += np.asarray(vals)
        ax.set_xticks(x_pos)
        ax.set_xticklabels([str(f) for f in factors])
        ax.set_ylim(0, 1.05)
        ax.set_xlabel("Joint factor")
        ax.set_ylabel("Contribution fraction")
        ax.set_title("View contributions to joint factors")
        ax.grid(True, axis="y", alpha=0.3, linewidth=theme.line_width("grid"))
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
                  fontsize=theme.type_scale("legend"))
        fig.subplots_adjust(left=0.12, right=0.70, top=0.90, bottom=0.13)
        top_view = contributions.sort_values(["joint_factor", "contribution_fraction"],
                                             ascending=[True, False], kind="mergesort").groupby("joint_factor").head(1)
        dom_text = "; ".join(f"JF{int(r.joint_factor)}={r.view} ({float(r.contribution_fraction):.2f})"
                             for r in top_view.itertuples())
        rec = out.add_figure(
            plt, fig, "view_contributions_bar", "integration_view_contributions",
            "图：各视图对联合因子的贡献",
            f"各视图对联合因子的贡献比例（堆叠条形图）：按等方差拼接后，统计每个联合因子在各视图上的"
            f"载荷平方贡献占比；主导视图：{dom_text}；数值见 integration_view_contributions.tsv。",
            "横轴为联合因子，纵轴为贡献比例（各视图相加为 1）；颜色代表视图；某颜色占比高说明该视图"
            "主导相应联合因子的结构。",
            method, {"n_views": len(views), "n_joint_factors": len(factors)},
            ["integration_view_contributions"])
        fig_paths["contributions"] = rec["png"]

    # 9. cross-view feature correlation heatmap (top features across views)
    if not cross_table.empty:
        top_feats_by_view = state["top_cross_features"]
        row_entries: list[tuple[str, str, str]] = []
        for view in views:
            for fid, label in top_feats_by_view.get(view["key"], [])[:6]:
                row_entries.append((view["key"], fid, label))
        row_entries = row_entries[:24]
        if len(row_entries) >= 2:
            mat = np.zeros((len(row_entries), len(row_entries)), dtype=float)
            for i, (vk, fid, _) in enumerate(row_entries):
                zi = view_data[vk]["Z"][fid].to_numpy(dtype=float)
                for j, (vk2, fid2, _) in enumerate(row_entries):
                    zj = view_data[vk2]["Z"][fid2].to_numpy(dtype=float)
                    if np.std(zi) == 0 or np.std(zj) == 0:
                        mat[i, j] = 0.0
                    else:
                        mat[i, j] = float(np.corrcoef(zi, zj)[0, 1])
            fig = _imshow_matrix(
                plt, mat,
                [f"[{_short_label(_view_short(vk), 6)}] {_short_label(lbl, 16)}" for vk, _, lbl in row_entries],
                [f"[{_short_label(_view_short(vk), 6)}] {_short_label(lbl, 16)}" for vk, _, lbl in row_entries],
                title="Cross-view feature correlation (top features per view)",
                xlabel="Feature", ylabel="Feature",
                cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, cbar_label="Pearson r",
                figsize=(max(6.4, 0.36 * len(row_entries) + 3.2), max(4.8, 0.34 * len(row_entries) + 2.8)),
                rotate_xticks=90.0,
            )
            max_abs = float(cross_table["correlation"].abs().max())
            rec = out.add_figure(
                plt, fig, "cross_view_correlation_heatmap", "integration_cross_view_correlation_heatmap",
                "图：跨视图特征相关热图",
                f"跨视图特征相关热图：从每个视图取联合载荷最高的特征（共 {len(row_entries)} 个，"
                f"每视图最多 6 个），计算跨 {n_samples} 个样本的 Pearson 相关系数；"
                f"最强跨视图 |r|={max_abs:.3f}，全部特征对见 integration_cross_view_correlation.tsv。",
                "行列均为各视图代表特征（方括号为视图缩写）；颜色红为正相关、蓝为负相关；"
                "跨视图区块中的强相关（尤其同号）提示特征共定位或受同一潜在因子驱动。",
                method, {"n_features_shown": len(row_entries), "n_samples": n_samples},
                ["integration_cross_view_correlation", "integration_cross_view_summary"])
            fig_paths["cross_heatmap"] = rec["png"]

    # 10. representative cross-view scatter
    if not cross_table.empty:
        top_row = cross_table.iloc[0]
        va, fa = str(top_row["view_a"]), str(top_row["feature_a"])
        vb, fb = str(top_row["view_b"]), str(top_row["feature_b"])
        if fa in view_data[va]["Z"].columns and fb in view_data[vb]["Z"].columns:
            xv = view_data[va]["Z"][fa].to_numpy(dtype=float)
            yv = view_data[vb]["Z"][fb].to_numpy(dtype=float)
            fig, ax = plt.subplots(figsize=(6.2, 5.2))
            for ci in range(best_k):
                mask = cluster_ids == ci
                if mask.any():
                    ax.scatter(xv[mask], yv[mask], color=palette[ci], s=theme.marker("point_large") * 1.2,
                               alpha=0.88, edgecolors="white", linewidths=0.4, label=cluster_names[ci])
            if np.std(xv) > 0 and np.std(yv) > 0:
                slope, intercept = np.polyfit(xv, yv, 1)
                grid_x = np.linspace(float(np.min(xv)), float(np.max(xv)), 50)
                ax.plot(grid_x, slope * grid_x + intercept, color=theme.color("ink"),
                        linewidth=theme.line_width("series"), linestyle="-")
            r_val = float(top_row["correlation"])
            p_val = float(top_row["p_value"]) if np.isfinite(float(top_row["p_value"])) else float("nan")
            ax.set_xlabel(f"{_view_short(va)}: {_short_label(str(top_row['label_a']), 24)} (z-score)")
            ax.set_ylabel(f"{_view_short(vb)}: {_short_label(str(top_row['label_b']), 24)} (z-score)")
            ax.set_title(f"Representative cross-view pair (r={r_val:.2f}, p={p_val:.2g})")
            ax.grid(True, alpha=0.25, linewidth=theme.line_width("grid"))
            ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
                      fontsize=theme.type_scale("legend"))
            fig.subplots_adjust(left=0.13, right=0.72, top=0.90, bottom=0.13)
            rec = out.add_figure(
                plt, fig, "representative_cross_view_scatter", "integration_representative_scatter",
                "图：代表性跨视图特征对散点图",
                f"代表性跨视图特征对散点图：选取跨视图相关表（integration_cross_view_correlation.tsv）中"
                f"|r| 最大的特征对 {va}:{top_row['label_a']} 与 {vb}:{top_row['label_b']}，"
                f"Pearson r={r_val:.3f}（p={p_val:.3g}，n={n_samples}）；点为样本并按聚类着色，实线为线性回归。",
                "横纵轴分别为两个视图特征的标准分数（z-score）；每个点为一个样本，颜色为共识聚类；"
                "点沿回归线同向排列表示两个特征跨样本同向变化（共定位/共享调控）。",
                method, {"view_a": va, "view_b": vb, "correlation": r_val, "n_samples": n_samples},
                ["integration_cross_view_correlation", "integration_cross_view_summary"])
            fig_paths["rep_scatter"] = rec["png"]

    # 11. CCA scatter (first pair, component 1)
    if not cca_scores.empty:
        first_pair = str(cca_scores["view_pair"].iloc[0])
        sub = cca_scores[cca_scores["view_pair"] == first_pair].copy()
        if "component" in sub.columns:
            sub = sub[sub["component"] == 1]
        if "sample" in sub.columns:
            sub = sub.drop_duplicates(subset=["sample"], keep="first").set_index("sample")
        sub = sub.reindex(samples)
        xv = pd.to_numeric(sub["x_score"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
        yv = pd.to_numeric(sub["y_score"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
        fig, ax = plt.subplots(figsize=(6.2, 5.2))
        for ci in range(best_k):
            mask = cluster_ids == ci
            if mask.any():
                ax.scatter(xv[mask], yv[mask], color=palette[ci], s=theme.marker("point_large") * 1.2,
                           alpha=0.88, edgecolors="white", linewidths=0.4, label=cluster_names[ci])
        if np.std(xv) > 0 and np.std(yv) > 0:
            slope, intercept = np.polyfit(xv, yv, 1)
            grid_x = np.linspace(float(np.min(xv)), float(np.max(xv)), 50)
            ax.plot(grid_x, slope * grid_x + intercept, color=theme.color("ink"),
                    linewidth=theme.line_width("series"))
        cca_row = cca_table[(cca_table["view_pair"] == first_pair) & (cca_table["component"] == 1)]
        canon = float(cca_row["canonical_correlation"].iloc[0]) if len(cca_row) else float("nan")
        va, vb = first_pair.split("|", 1) if "|" in first_pair else (first_pair, "")
        ax.set_xlabel(f"Canonical variate 1 ({_view_short(va)})")
        ax.set_ylabel(f"Canonical variate 1 ({_view_short(vb)})")
        ax.set_title(f"Canonical correlation scatter (r={canon:.2f})")
        ax.grid(True, alpha=0.25, linewidth=theme.line_width("grid"))
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
                  fontsize=theme.type_scale("legend"))
        fig.subplots_adjust(left=0.13, right=0.72, top=0.90, bottom=0.13)
        rec = out.add_figure(
            plt, fig, "cca_scatter", "integration_cca_scatter",
            "图：视图间典型相关散点图",
            f"视图间典型相关分析（CCA）散点图：配对 {first_pair} 的第 1 典型变量，"
            f"典型相关系数={canon:.3f}（n={n_samples}）；点为样本并按聚类着色；"
            f"各视图对典型相关系数见 integration_cca.tsv。",
            "横纵轴分别为两个视图 PCA 得分的第 1 典型变量；点沿对角线聚集说明两个视图共享"
            "线性相关的多维结构（共享因子）。",
            method, {"view_pair": first_pair, "canonical_correlation": canon, "n_samples": n_samples},
            ["integration_cca", "integration_cca_scores"])
        fig_paths["cca"] = rec["png"]

    # 12. cluster composition by group
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    x_pos = np.arange(best_k)
    bottom = np.zeros(best_k, dtype=float)
    for gi, lev in enumerate(group_levels):
        frac = []
        for ci in range(best_k):
            mask = cluster_ids == ci
            n_c = int(mask.sum())
            n_g = int((mask & (groups.reindex(samples).astype(str).to_numpy() == lev)).sum())
            frac.append((n_g / n_c) if n_c > 0 else 0.0)
        ax.bar(x_pos, frac, bottom=bottom, color=group_colors[lev], alpha=0.88, width=0.58, label=str(lev))
        bottom += np.asarray(frac)
    for ci in range(best_k):
        n_c = int((cluster_ids == ci).sum())
        ax.text(ci, 1.02, f"n={n_c}", ha="center", va="bottom", fontsize=theme.type_scale("annotation"))
    ax.set_xticks(x_pos)
    ax.set_xticklabels(cluster_names[:best_k])
    ax.set_ylim(0, 1.12)
    ax.set_xlabel("Consensus cluster")
    ax.set_ylabel("Fraction of samples")
    ax.set_title("Cluster composition by group")
    ax.grid(True, axis="y", alpha=0.25, linewidth=theme.line_width("grid"))
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=theme.type_scale("legend"))
    fig.subplots_adjust(left=0.13, right=0.72, top=0.90, bottom=0.14)
    gm = state["group_metrics"]
    rec = out.add_figure(
        plt, fig, "cluster_group_bar", "integration_cluster_group_bar",
        "图：聚类与分组构成比例图",
        f"共识聚类（K={best_k}）与实验分组（{len(group_levels)} 组）的构成比例：每根柱为一个聚类，"
        f"颜色为分组占比；聚类-分组列联表卡方 p={gm.get('p_value', float('nan')):.3g}，"
        f"ARI={gm.get('ari', float('nan')):.3f}，NMI={gm.get('nmi', float('nan')):.3f}。",
        "横轴为聚类编号、纵轴为该聚类内各分组样本所占比例（每根柱合计 1）；柱顶标注该聚类样本数；"
        "若某聚类几乎被一个分组占据，说明聚类结构与该表型分组高度一致。",
        method, {"best_k": best_k, "n_groups": len(group_levels)},
        ["integration_cluster_group", "integration_cluster_group_metrics"])
    fig_paths["group_bar"] = rec["png"]

    # 13. dendrogram
    try:
        from scipy.cluster.hierarchy import dendrogram, linkage

        sim_ordered_full = order_mat(similarity)
        d = np.clip(1.0 - sim_ordered_full, 0.0, 2.0)
        np.fill_diagonal(d, 0.0)
        condensed = d[np.triu_indices_from(d, k=1)]
        link = linkage(np.maximum(condensed, 0.0), method="average")
        link_colors = _dendrogram_colors(link, [int(cluster_ids[i]) for i in cluster_order], palette)
        fig, ax = plt.subplots(figsize=(max(6.4, min(14.0, 0.30 * n_samples + 3.2)),
                                         max(4.4, min(8.0, 0.14 * n_samples + 3.0))))
        dendrogram(link, labels=ordered_samples if n_samples <= 40 else None,
                   ax=ax, color_threshold=0.0, link_color_func=link_colors,
                   leaf_font_size=theme.type_scale("note"))
        ax.set_ylabel("Multi-view distance (1 - mean similarity)")
        ax.set_title(f"Hierarchical clustering dendrogram (K={best_k})")
        if n_samples > 40:
            ax.set_xticks([])
        fig.subplots_adjust(left=0.12, right=0.96, top=0.90, bottom=0.22 if n_samples <= 40 else 0.08)
        rec = out.add_figure(
            plt, fig, "dendrogram", "integration_dendrogram",
            "图：多视图层次聚类树",
            f"多视图层次聚类树：对平均跨视图样本相似性距离（1 - 平均 Pearson r）用 average linkage 聚类，"
            f"共 {n_samples} 个样本、划分为 K={best_k} 个簇；分支颜色对应最终聚类分配，"
            f"横向距离反映样本在多视图下的不相似度。",
            "叶节点为样本（样本数 >40 时隐藏标签），分支高度为合并距离；颜色块对应共识聚类簇；"
            "分支较短且同色的样本群表示在多视图空间中彼此接近。",
            method, {"n_samples": n_samples, "best_k": best_k, "linkage": "average"},
            ["integration_cluster_assignments", "integration_sample_similarity"])
        fig_paths["dendrogram"] = rec["png"]
    except Exception:  # noqa: BLE001 - dendrogram is optional; keep other figures
        pass

    return fig_paths


def dist_ordered(similarity: np.ndarray) -> np.ndarray:
    # similarity here is already ordered; distance = 1 - similarity
    return 1.0 - np.asarray(similarity, dtype=float)


def _view_short(view_name: str) -> str:
    text = str(view_name)
    mapping = {
        "expression": "expr", "pathway": "path",
        "expression_modules": "module", "Expression": "expr",
        "Pathway activity": "path", "Expression modules": "module",
    }
    if text in mapping:
        return mapping[text]
    if text.startswith("additional:"):
        return text.split(":", 1)[1][:8]
    return text[:8]


# --------------------------------------------------------------------------- entry point
def _write_manifest(package: Path, manifest: dict[str, Any]) -> None:
    base_dir = Path(package) / BASE_REL
    base_dir.mkdir(parents=True, exist_ok=True)
    (base_dir / "manifest.json").write_text(
        json.dumps(_jsonable(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def run_integration(package: Path, ctx: dict[str, Any]) -> dict[str, Any]:
    """Run multi-view integration on ``ctx`` and write outputs under 9.Advanced/integration."""
    package = Path(package)
    expr, matrix_label = _expression_input(ctx)
    if expr.empty or expr.shape[0] < 2 or expr.shape[1] < MIN_SAMPLES:
        return _empty(
            f"表达矩阵缺失或样本/基因不足（genes={int(expr.shape[0])}, samples={int(expr.shape[1])}, "
            f"至少需要 {MIN_SAMPLES} 个样本），跳过多组学整合。")
    samples = [str(s) for s in expr.columns]
    n_samples = len(samples)
    seed = int(ctx.get("seed", 123) or 123)
    groups, group_name = _resolve_groups(ctx, samples)
    groups = groups.reindex(samples).astype(str)
    group_levels = sorted(set(groups.tolist()))
    if len(group_levels) < 2:
        return _empty(f"仅有一个分组（{group_levels[0] if group_levels else 'NA'}），跳过多组学整合。")
    gene_names = _gene_name_map(ctx, [str(g) for g in expr.index])

    views_raw, view_info, warnings_list = _build_views(ctx, expr, gene_names)
    if not views_raw:
        return _empty("未能从 ctx 构建任何可用视图（表达/通路/附加组学均为空），跳过多组学整合。")

    base_dir = package / BASE_REL
    if base_dir.exists():
        shutil.rmtree(base_dir)
    out = _Output(package)

    # ---- standardise features and run per-view PCA
    views: list[dict] = []
    view_data: dict[str, dict] = {}
    for view in views_raw:
        key = view["key"]
        mat = view["matrix"].reindex(samples)
        mat = mat.apply(pd.to_numeric, errors="coerce")
        mat = mat.fillna(mat.mean(axis=0)).fillna(0.0)
        var = mat.var(axis=0, ddof=1).fillna(0.0)
        keep = var > 0
        if int(keep.sum()) < 1:
            warnings_list.append(f"视图 {view['name']} 没有变异特征，已跳过。")
            continue
        features = [str(f) for f, k in zip(view["features"], keep.to_numpy()) if bool(k)]
        labels = {f: str(view["labels"].get(f, f)) for f in features}
        mat = mat.loc[:, features]
        mat.index.name = "sample"
        Z, mean, sd = _standardize(mat)
        pca = _pca_svd(Z.to_numpy(dtype=float), N_COMPONENTS)
        updated = dict(view)
        updated["features"] = features
        updated["labels"] = labels
        updated["matrix"] = mat
        views.append(updated)
        view_data[key] = {"view": updated, "matrix": mat, "Z": Z, "mean": mean, "sd": sd,
                          "pca": pca, "features": features, "labels": labels}
    if not views:
        return _empty("所有视图在去除零方差特征后均不可用，跳过多组学整合。")

    # ---- joint block-scaled SVD (multi-view PCA / JIVE-style shared factors)
    blocks: list[np.ndarray] = []
    offsets: dict[str, tuple[int, int, float]] = {}
    cursor = 0
    for view in views:
        key = view["key"]
        Z_arr = view_data[key]["Z"].to_numpy(dtype=float)
        p = int(Z_arr.shape[1])
        weight = 1.0 / math.sqrt(p) if p > 0 else 0.0
        block = Z_arr * weight
        blocks.append(block)
        offsets[key] = (cursor, cursor + p, weight)
        cursor += p
    joint_matrix = np.hstack(blocks) if blocks else np.zeros((n_samples, 0), dtype=float)
    joint = _pca_svd(joint_matrix, N_JOINT)
    joint_scores = joint["scores"]
    joint_variance = joint["variance"]
    k_joint = int(joint_scores.shape[1])
    if k_joint == 0:
        return _empty("联合多视图矩阵奇异值分解未得到可用因子，跳过多组学整合。")

    # loadings table (per-view PC loadings + joint factor loadings)
    loading_rows: list[dict[str, Any]] = []
    for view in views:
        key = view["key"]
        start, end, weight = offsets[key]
        pca = view_data[key]["pca"]
        pc_load = pca["loadings"]
        joint_load = joint["loadings"][start:end, :] * weight
        for i, fid in enumerate(view["features"]):
            row: dict[str, Any] = {
                "view": key, "view_name": view["name"], "view_type": view["type"],
                "feature_id": fid, "feature_name": str(view["labels"].get(fid, fid)),
            }
            for c in range(N_COMPONENTS):
                row[f"pc{c + 1}"] = float(pc_load[i, c]) if c < pc_load.shape[1] else float("nan")
            for c in range(k_joint):
                row[f"joint_factor{c + 1}"] = float(joint_load[i, c]) if c < joint_load.shape[1] else float("nan")
            row["joint_loading_norm"] = float(np.sqrt(np.sum(joint_load[i, :] ** 2))) if k_joint else 0.0
            loading_rows.append(row)
    loadings_table = pd.DataFrame(loading_rows)

    # view contributions to each joint factor
    contribution_rows: list[dict[str, Any]] = []
    for comp in range(k_joint):
        raw_sq: dict[str, float] = {}
        for view in views:
            key = view["key"]
            start, end, weight = offsets[key]
            joint_load = joint["loadings"][start:end, :] * weight
            raw_sq[key] = float(np.sum(joint_load[:, comp] ** 2)) if joint_load.size else 0.0
        total_sq = float(sum(raw_sq.values()))
        for view in views:
            key = view["key"]
            sq = raw_sq[key]
            contribution_rows.append({
                "joint_factor": comp + 1, "view": key, "view_name": view["name"],
                "sum_squared_loading": sq,
                "contribution_fraction": (sq / total_sq) if total_sq > 0 else float("nan"),
            })
    contributions = pd.DataFrame(contribution_rows, columns=["joint_factor", "view", "view_name",
                                                              "sum_squared_loading", "contribution_fraction"])
    if not contributions.empty and (contributions["contribution_fraction"].notna().any()):
        contributions["rank"] = contributions.groupby("joint_factor")["contribution_fraction"].rank(
            ascending=False, method="min").astype(int)
        contributions = contributions[["joint_factor", "view", "view_name", "sum_squared_loading",
                                       "contribution_fraction", "rank"]]
    else:
        contributions["rank"] = 0

    # ---- cross-view sample similarity and consensus clustering
    sim_list = [_view_similarity(view_data[v["key"]]["Z"].to_numpy(dtype=float)) for v in views]
    similarity = np.mean(np.stack(sim_list, axis=0), axis=0) if sim_list else np.eye(n_samples)
    similarity = (similarity + similarity.T) / 2.0
    similarity = np.nan_to_num(similarity, nan=0.0, posinf=0.0, neginf=0.0)
    similarity = np.clip(similarity, -1.0, 1.0)
    np.fill_diagonal(similarity, 1.0)
    dist = np.clip(1.0 - similarity, 0.0, 2.0)
    dist = (dist + dist.T) / 2.0
    np.fill_diagonal(dist, 0.0)
    best_k, cluster_labels_raw, consensus, stability_table = _choose_k_and_consensus(
        dist, sim_list, n_samples, seed)
    cluster_names = [f"Cluster_{i + 1}" for i in range(best_k)]
    cluster_labels_raw = np.asarray(cluster_labels_raw, dtype=int)
    cluster_series = pd.Series([cluster_names[int(c)] if int(c) < best_k else cluster_names[0]
                                for c in cluster_labels_raw], index=samples, name="cluster")
    silhouette_values = np.full(n_samples, float("nan"))
    try:
        from sklearn.metrics import silhouette_samples

        if best_k > 1 and best_k < n_samples:
            silhouette_values = silhouette_samples(dist, cluster_labels_raw, metric="precomputed")
    except Exception:  # noqa: BLE001
        pass
    group_metrics = _chi_square_association(cluster_series, groups)
    n_consensus_boot = CONSENSUS_B_SMALL if n_samples <= 20 else CONSENSUS_B

    # ---- cross-view feature correlations
    top_cross_features: dict[str, list[tuple[str, str]]] = {}
    for view in views:
        key = view["key"]
        sub = loadings_table[loadings_table["view"] == key].sort_values(
            ["joint_loading_norm", "feature_id"], ascending=[False, True], kind="mergesort")
        top_cross_features[key] = [
            (str(r.feature_id), str(r.feature_name)) for r in sub.head(MAX_CROSS_FEATURES).itertuples()
        ]
    from scipy import stats as _scipy_stats

    cross_rows: list[dict[str, Any]] = []
    for i in range(len(views)):
        for j in range(i + 1, len(views)):
            va, vb = views[i]["key"], views[j]["key"]
            fa_list = [f for f, _ in top_cross_features.get(va, [])]
            fb_list = [f for f, _ in top_cross_features.get(vb, [])]
            if not fa_list or not fb_list:
                continue
            Za = view_data[va]["Z"]
            Zb = view_data[vb]["Z"]
            block_rows: list[dict[str, Any]] = []
            pvals: list[float] = []
            for fa in fa_list:
                if fa not in Za.columns:
                    continue
                xa = Za[fa].to_numpy(dtype=float)
                for fb in fb_list:
                    if fb not in Zb.columns:
                        continue
                    xb = Zb[fb].to_numpy(dtype=float)
                    if np.std(xa) == 0 or np.std(xb) == 0:
                        corr_val, p_val = float("nan"), float("nan")
                    else:
                        try:
                            res = _scipy_stats.pearsonr(xa, xb)
                            corr_val, p_val = float(res.statistic), float(res.pvalue)
                        except Exception:  # noqa: BLE001
                            corr_val = float(np.corrcoef(xa, xb)[0, 1])
                            p_val = float("nan")
                    block_rows.append({
                        "view_pair": f"{va}|{vb}", "view_a": va, "view_b": vb,
                        "feature_a": fa, "label_a": str(view_data[va]["labels"].get(fa, fa)),
                        "feature_b": fb, "label_b": str(view_data[vb]["labels"].get(fb, fb)),
                        "n_samples": int(n_samples), "correlation": corr_val, "p_value": p_val,
                    })
                    pvals.append(p_val)
            if block_rows:
                padj = _bh_adjust(np.asarray(pvals, dtype=float))
                for idx, row in enumerate(block_rows):
                    row["padj"] = float(padj[idx]) if idx < len(padj) else float("nan")
                    corr_val = row["correlation"]
                    row["direction"] = "positive" if (math.isfinite(corr_val) and corr_val >= 0) else (
                        "negative" if math.isfinite(corr_val) else "unknown")
                    row["significant"] = bool(math.isfinite(row["padj"]) and row["padj"] < 0.05)
                    cross_rows.append(row)
    cross_df = pd.DataFrame(cross_rows, columns=[
        "view_pair", "view_a", "view_b", "feature_a", "label_a", "feature_b", "label_b",
        "n_samples", "correlation", "p_value", "padj", "direction", "significant"])
    if not cross_df.empty:
        cross_df["_abs_corr"] = cross_df["correlation"].abs().fillna(-1.0)
        cross_df = cross_df.sort_values(
            ["_abs_corr", "view_pair", "feature_a", "feature_b"],
            ascending=[False, True, True, True], kind="mergesort").drop(columns=["_abs_corr"])
        cross_df = cross_df.reset_index(drop=True)
    cross_summary_rows: list[dict[str, Any]] = []
    for i in range(len(views)):
        for j in range(i + 1, len(views)):
            va, vb = views[i]["key"], views[j]["key"]
            pair = f"{va}|{vb}"
            sub = cross_df[cross_df["view_pair"] == pair] if not cross_df.empty else pd.DataFrame()
            tested = sub[np.isfinite(pd.to_numeric(sub["correlation"], errors="coerce"))] if not sub.empty else sub
            if len(tested):
                top_i = int(pd.to_numeric(tested["correlation"], errors="coerce").abs().idxmax())
                top_row = tested.loc[top_i]
                max_abs = float(abs(float(top_row["correlation"])))
                n_sig = int(pd.to_numeric(sub["padj"], errors="coerce").lt(0.05).sum())
                positive_frac = float((pd.to_numeric(tested["correlation"], errors="coerce") > 0).mean())
                cross_summary_rows.append({
                    "view_pair": pair, "view_a": va, "view_b": vb,
                    "view_a_name": views[i]["name"], "view_b_name": views[j]["name"],
                    "n_pairs_tested": int(len(tested)), "n_significant_padj05": n_sig,
                    "max_abs_correlation": max_abs,
                    "top_correlation": float(top_row["correlation"]),
                    "top_direction": str(top_row["direction"]),
                    "top_feature_a": str(top_row["feature_a"]),
                    "top_label_a": str(top_row["label_a"]),
                    "top_feature_b": str(top_row["feature_b"]),
                    "top_label_b": str(top_row["label_b"]),
                    "positive_fraction": positive_frac,
                })
            else:
                cross_summary_rows.append({
                    "view_pair": pair, "view_a": va, "view_b": vb,
                    "view_a_name": views[i]["name"], "view_b_name": views[j]["name"],
                    "n_pairs_tested": 0, "n_significant_padj05": 0,
                    "max_abs_correlation": float("nan"), "top_correlation": float("nan"),
                    "top_direction": "unknown", "top_feature_a": "", "top_label_a": "",
                    "top_feature_b": "", "top_label_b": "", "positive_fraction": float("nan"),
                })
    cross_summary = pd.DataFrame(cross_summary_rows, columns=[
        "view_pair", "view_a", "view_b", "view_a_name", "view_b_name", "n_pairs_tested",
        "n_significant_padj05", "max_abs_correlation", "top_correlation", "top_direction",
        "top_feature_a", "top_label_a", "top_feature_b", "top_label_b", "positive_fraction"])
    max_abs_cross = float(pd.to_numeric(cross_df["correlation"], errors="coerce").abs().max()) \
        if not cross_df.empty else float("nan")

    # ---- canonical correlation between per-view PCA scores
    cca_rows: list[dict[str, Any]] = []
    cca_score_rows: list[dict[str, Any]] = []
    for i in range(len(views)):
        for j in range(i + 1, len(views)):
            va, vb = views[i]["key"], views[j]["key"]
            pair = f"{va}|{vb}"
            sa = view_data[va]["pca"]["scores"]
            sb = view_data[vb]["pca"]["scores"]
            ka = min(2, sa.shape[1])
            kb = min(2, sb.shape[1])
            if ka < 1 or kb < 1:
                continue
            cca = _cca_pair(sa[:, :ka], sb[:, :kb], n_components=min(2, ka, kb))
            for comp_idx, corr_val in enumerate(cca["corr"], 1):
                x_score = cca["x_scores"][:, comp_idx - 1]
                y_score = cca["y_scores"][:, comp_idx - 1]
                p_val = float("nan")
                if np.std(x_score) > 0 and np.std(y_score) > 0:
                    try:
                        p_val = float(_scipy_stats.pearsonr(x_score, y_score).pvalue)
                    except Exception:  # noqa: BLE001
                        p_val = float("nan")
                corr_clipped = float(max(-1.0, min(1.0, corr_val))) if math.isfinite(corr_val) else float("nan")
                cca_rows.append({
                    "view_pair": pair, "view_a": va, "view_b": vb,
                    "view_a_name": views[i]["name"], "view_b_name": views[j]["name"],
                    "component": int(comp_idx), "canonical_correlation": corr_clipped,
                    "p_value": p_val,
                    "shared_variance_pct": (corr_clipped ** 2 * 100.0) if math.isfinite(corr_clipped) else float("nan"),
                })
                for si, sample in enumerate(samples):
                    cca_score_rows.append({
                        "view_pair": pair, "view_a": va, "view_b": vb,
                        "component": int(comp_idx), "sample": sample,
                        "x_score": float(x_score[si]), "y_score": float(y_score[si]),
                    })
    cca_df = pd.DataFrame(cca_rows, columns=[
        "view_pair", "view_a", "view_b", "view_a_name", "view_b_name", "component",
        "canonical_correlation", "p_value", "shared_variance_pct"])
    cca_scores_df = pd.DataFrame(cca_score_rows, columns=[
        "view_pair", "view_a", "view_b", "component", "sample", "x_score", "y_score"])

    # ---- tables
    # settings
    settings_rows = [
        ("seed", str(seed)), ("expression_matrix", matrix_label),
        ("n_samples", str(n_samples)), ("n_input_genes", str(int(expr.shape[0]))),
        ("n_views", str(len(views))),
        ("views", ";".join(f"{v['key']}:{v['type']}:{len(v['features'])}" for v in views)),
        ("n_joint_factors", str(k_joint)), ("n_clusters", str(best_k)),
        ("consensus_subsamples", str(n_consensus_boot)),
        ("pathway_method", str(view_info.get("pathway_method", "none"))),
        ("additional_omics", str(bool(any(v["type"] == "additional" for v in views))).lower()),
        ("single_omics_note", SINGLE_OMICS_NOTE),
    ]
    settings_df = pd.DataFrame(settings_rows, columns=["parameter", "value"])
    out.add_table(settings_df, "settings", "integration_settings", "整合分析参数表",
                  f"多组学整合模块固定参数（共 {len(settings_df)} 行）：seed={seed}、{len(views)} 个视图、"
                  f"联合因子 {k_joint} 个、共识聚类 K={best_k}、子采样 {n_consensus_boot} 次。")

    # view summary
    view_rows = []
    for view in views:
        key = view["key"]
        vd = view_data[key]
        var = vd["pca"]["variance"]
        view_rows.append({
            "view": key, "view_name": view["name"], "view_type": view["type"],
            "n_samples": int(n_samples), "n_features_selected": int(len(view["features"])),
            "n_components": int(vd["pca"]["scores"].shape[1]),
            "pc1_variance_pct": float(var[0]) if len(var) > 0 else float("nan"),
            "pc2_variance_pct": float(var[1]) if len(var) > 1 else float("nan"),
            "pc3_variance_pct": float(var[2]) if len(var) > 2 else float("nan"),
            "n_input_features": int(view.get("meta", {}).get("n_input_features",
                                                           view.get("meta", {}).get("n_pathway_input",
                                                                                    len(view["features"])))),
        })
    view_summary = pd.DataFrame(view_rows)
    out.add_table(view_summary, "view_summary", "integration_view_summary", "多视图汇总表",
                  f"参与整合的 {len(views)} 个视图（{'、'.join(v['name'] for v in views)}）及其样本数、"
                  f"入选特征数与 PCA 方差解释；路径评分方法={view_info.get('pathway_method', 'none')}。")

    # per-view PCA variance
    pvar_rows = []
    for view in views:
        key = view["key"]
        pca = view_data[key]["pca"]
        cum = np.cumsum(pca["variance"])
        for c in range(len(pca["variance"])):
            pvar_rows.append({
                "view": key, "view_name": view["name"], "component": c + 1,
                "singular_value": float(pca["singular_values"][c]),
                "variance_explained_pct": float(pca["variance"][c]),
                "cumulative_pct": float(cum[c]),
            })
    pvar_df = pd.DataFrame(pvar_rows, columns=["view", "view_name", "component", "singular_value",
                                               "variance_explained_pct", "cumulative_pct"])
    out.add_table(pvar_df, "view_pca_variance", "integration_view_pca_variance", "各视图 PCA 方差解释表",
                  f"各视图前 {N_COMPONENTS} 个主成分的奇异值、方差解释百分比与累计百分比"
                  f"（共 {len(pvar_df)} 行，{len(views)} 个视图）。")

    # per-view PCA scores
    pscore_rows = []
    for view in views:
        key = view["key"]
        scores = view_data[key]["pca"]["scores"]
        for si, sample in enumerate(samples):
            row = {"sample": sample, "view": key, "view_name": view["name"],
                   "cluster": str(cluster_series.get(sample, "")), "group": str(groups.get(sample, ""))}
            for c in range(N_COMPONENTS):
                row[f"PC{c + 1}"] = float(scores[si, c]) if c < scores.shape[1] else float("nan")
            pscore_rows.append(row)
    pscore_df = pd.DataFrame(pscore_rows, columns=["sample", "view", "view_name", "cluster", "group",
                                                    "PC1", "PC2", "PC3"])
    out.add_table(pscore_df, "view_pca_scores", "integration_view_pca_scores", "各视图 PCA 样本坐标表",
                  f"每个视图×样本的 PCA 坐标（共 {len(pscore_df)} 行，{len(views)} 个视图 × {n_samples} 个样本），"
                  f"含共识聚类与分组标签。")

    out.add_table(loadings_table, "view_loadings", "integration_view_loadings", "视图特征载荷表",
                  f"各视图入选特征（共 {len(loadings_table)} 行）的视图内 PCA 载荷与前 {k_joint} 个联合因子载荷，"
                  f"joint_loading_norm 为联合载荷范数。")

    joint_factor_rows = []
    for si, sample in enumerate(samples):
        row = {"sample": sample, "group": str(groups.get(sample, "")),
               "cluster": str(cluster_series.get(sample, ""))}
        for c in range(k_joint):
            row[f"joint_factor{c + 1}"] = float(joint_scores[si, c])
        joint_factor_rows.append(row)
    joint_factors_df = pd.DataFrame(joint_factor_rows)
    out.add_table(joint_factors_df, "joint_factors", "integration_joint_factors", "样本联合因子得分表",
                  f"每个样本在前 {k_joint} 个联合多视图因子上的得分（共 {len(joint_factors_df)} 行），"
                  f"联合因子由等方差拼接的多视图标准化矩阵 SVD 得到。")

    cum_j = np.cumsum(joint_variance)
    joint_var_df = pd.DataFrame({
        "factor": np.arange(1, k_joint + 1),
        "singular_value": joint["singular_values"],
        "variance_explained_pct": joint_variance,
        "cumulative_pct": cum_j,
    })
    out.add_table(joint_var_df, "joint_variance", "integration_joint_variance", "联合因子方差解释表",
                  f"前 {k_joint} 个联合因子的奇异值与方差解释比例（共 {k_joint} 行）；"
                  f"联合因子 1 解释 {float(joint_variance[0]):.1f}%，累计前 {k_joint} 个解释 {float(cum_j[-1]):.1f}%。")

    out.add_table(contributions, "view_contributions", "integration_view_contributions", "视图贡献表",
                  f"各视图对每个联合因子的载荷平方贡献及占比（共 {len(contributions)} 行，"
                  f"{len(views)} 个视图 × {k_joint} 个联合因子）。")

    # pathway activity matrix (wide)
    pathway_present = "pathway" in view_data
    if pathway_present:
        path_mat = view_data["pathway"]["matrix"].copy()
        path_mat.index.name = "sample"
        path_wide = path_mat.reset_index()
    else:
        path_wide = pd.DataFrame({"sample": samples})
    out.add_table(path_wide, "pathway_activity", "integration_pathway_activity", "通路视图评分矩阵表",
                  f"通路视图的样本×通路评分矩阵（{len(path_wide)} 行 × {max(0, len(path_wide.columns) - 1)} 条通路）；"
                  f"评分方法={view_info.get('pathway_method', 'none')}。")

    # similarity & consensus matrices
    sim_df = pd.DataFrame(similarity, index=samples, columns=samples)
    sim_df.index.name = "sample"
    sim_out = sim_df.reset_index()
    out.add_table(sim_out, "sample_similarity", "integration_sample_similarity", "多视图样本相似性矩阵表",
                  f"{n_samples}×{n_samples} 样本相似性矩阵（跨 {len(views)} 个视图的 Pearson 相关平均）；"
                  f"对角线为 1，非对角均值={float(np.nanmean(similarity[np.triu_indices(n_samples, k=1)])):.3f}。")
    cons_df = pd.DataFrame(consensus, index=samples, columns=samples)
    cons_df.index.name = "sample"
    cons_out = cons_df.reset_index()
    out.add_table(cons_out, "consensus_matrix", "integration_consensus_matrix", "共识聚类矩阵表",
                  f"{n_samples}×{n_samples} 共识聚类共聚频率矩阵（{n_consensus_boot} 次 80% 子采样，K={best_k}）；"
                  f"对角线为 1。")

    # cluster assignments
    assign_rows = []
    for si, sample in enumerate(samples):
        row = {"sample": sample, "group": str(groups.get(sample, "")),
               "cluster": str(cluster_series.get(sample, "")),
               "silhouette": float(silhouette_values[si])}
        for c in range(k_joint):
            row[f"joint_factor{c + 1}"] = float(joint_scores[si, c])
        assign_rows.append(row)
    assign_df = pd.DataFrame(assign_rows)
    out.add_table(assign_df, "cluster_assignments", "integration_cluster_assignments", "样本聚类分配表",
                  f"每个样本的共识聚类标签、轮廓系数、分组与前 {k_joint} 个联合因子得分"
                  f"（共 {len(assign_df)} 行，K={best_k}）。")

    out.add_table(stability_table, "cluster_stability", "integration_cluster_stability", "聚类数与共识稳定性表",
                  f"候选聚类数 K=2..{int(stability_table['k'].max())} 的轮廓系数、模糊聚类比例 PAC、"
                  f"簇内/簇间平均共识度与稳定性得分（共 {len(stability_table)} 行，选中 K={best_k}）。")

    # cluster-group contingency
    cg_rows = []
    cluster_sizes = cluster_series.value_counts().to_dict()
    group_sizes = groups.value_counts().to_dict()
    for cname in cluster_names[:best_k]:
        for lev in group_levels:
            count = int(((cluster_series == cname) & (groups == lev)).sum())
            cg_rows.append({
                "cluster": cname, "group": str(lev), "count": count,
                "cluster_size": int(cluster_sizes.get(cname, 0)),
                "group_size": int(group_sizes.get(lev, 0)),
                "fraction_of_cluster": (count / cluster_sizes.get(cname, 1)) if cluster_sizes.get(cname, 0) else float("nan"),
                "fraction_of_group": (count / group_sizes.get(lev, 1)) if group_sizes.get(lev, 0) else float("nan"),
            })
    cg_df = pd.DataFrame(cg_rows, columns=["cluster", "group", "count", "cluster_size", "group_size",
                                            "fraction_of_cluster", "fraction_of_group"])
    out.add_table(cg_df, "cluster_group", "integration_cluster_group", "聚类-分组列联表",
                  f"共识聚类（K={best_k}）与分组（{len(group_levels)} 组）的样本计数与比例（共 {len(cg_df)} 行）。")
    cg_metrics_df = pd.DataFrame([group_metrics])
    out.add_table(cg_metrics_df, "cluster_group_metrics", "integration_cluster_group_metrics", "聚类-分组关联指标表",
                  f"聚类与分组关联统计（1 行）：卡方 p={group_metrics.get('p_value', float('nan')):.3g}、"
                  f"Cramér's V={group_metrics.get('cramers_v', float('nan')):.3f}、"
                  f"ARI={group_metrics.get('ari', float('nan')):.3f}、NMI={group_metrics.get('nmi', float('nan')):.3f}。")

    out.add_table(cross_df, "cross_view_correlation", "integration_cross_view_correlation", "跨视图特征相关表",
                  f"各视图对之间 Top 特征的 Pearson 相关（共 {len(cross_df)} 行，含 r、原始 p、BH padj 与方向）；"
                  f"最强 |r|={max_abs_cross:.3f}。" if not cross_df.empty else "无跨视图特征对（视图数量不足）。")
    out.add_table(cross_summary, "cross_view_summary", "integration_cross_view_summary", "跨视图相关汇总表",
                  f"每个视图对一行（共 {len(cross_summary)} 行）：检验对数、显著对数、最大 |r| 与对应特征对及方向。")
    out.add_table(cca_df, "cca", "integration_cca", "视图间典型相关分析表",
                  f"各视图对基于 PCA 得分的典型相关分析（共 {len(cca_df)} 行）：典型相关系数、p 值与共享方差比例。")
    out.add_table(cca_scores_df, "cca_scores", "integration_cca_scores", "典型相关样本得分表",
                  f"典型相关分析中各样本的典型变量得分（共 {len(cca_scores_df)} 行，含视图对与成分编号）。")

    # ---- figures
    method = (
        "多视图整合：各视图特征标准化后做 SVD PCA；联合分析将各视图标准化矩阵按 1/sqrt(特征数) 等方差拼接"
        "后执行联合 SVD（多视图 PCA/JIVE 风格共享因子），载荷平方占比给出视图贡献；样本相似性为各视图内"
        "跨样本 Pearson 相关的平均，基于 1-相似性距离用 average linkage 层次聚类选择轮廓系数最优 K，"
        "并以 80% 子采样重复聚类构建共识矩阵与 PAC 稳定性；跨视图特征相关用 Pearson 相关 + BH 校正，"
        "视图间典型相关用白化 SVD 计算；通路视图沿用 ssGSEA 确定性评分（缺失时回退平均 z 分数）。"
    )
    state = {
        "samples": samples, "groups": groups, "group_levels": group_levels, "views": views,
        "view_data": view_data, "joint_scores": joint_scores, "joint_variance": joint_variance,
        "cluster_labels": cluster_labels_raw, "cluster_names": cluster_names,
        "consensus": consensus, "similarity": similarity, "stability_table": stability_table,
        "loadings_table": loadings_table, "contributions": contributions,
        "cross_table": cross_df, "cca_table": cca_df, "cca_scores": cca_scores_df,
        "best_k": best_k, "n_consensus_boot": n_consensus_boot, "seed": seed,
        "group_metrics": group_metrics, "top_cross_features": top_cross_features,
    }
    with _plate() as plt:
        fig_paths = _build_figures(plt, out, state, method)

    # ---- summary
    n_fig = len(out.figures)
    n_tab = len(out.tables)
    has_additional = bool(any(v["type"] == "additional" for v in views))
    additional_names = [v["name"] for v in views if v["type"] == "additional"]
    if has_additional:
        omics_note = (f"已纳入附加组学视图（{', '.join(additional_names)}），执行跨组学多视图整合。")
    else:
        omics_note = SINGLE_OMICS_NOTE
    best_sil = stability_table.loc[stability_table["selected"], "silhouette"]
    best_sil_val = float(best_sil.iloc[0]) if len(best_sil) and pd.notna(best_sil.iloc[0]) else float("nan")
    best_pac = stability_table.loc[stability_table["selected"], "consensus_pac"]
    best_pac_val = float(best_pac.iloc[0]) if len(best_pac) and pd.notna(best_pac.iloc[0]) else float("nan")
    top_cca = float(pd.to_numeric(cca_df["canonical_correlation"], errors="coerce").abs().max()) \
        if not cca_df.empty else float("nan")
    view_names = [v["name"] for v in views]
    headline = (
        f"多组学整合：{len(views)} 个视图（{', '.join(view_names)}）共识聚类 K={best_k}"
        f"（n={n_samples}），跨视图最强 |r|={max_abs_cross:.3f}"
    )
    detail = (
        f"整合 {len(views)} 个视图（{'、'.join(f'{v['name']}[{v['type']}, {len(v['features'])} 特征]' for v in views)}），"
        f"共 {n_samples} 个样本；联合 SVD 前 {k_joint} 个因子累计解释 {float(np.sum(joint_variance)):.1f}% 联合方差；"
        f"共识聚类 K={best_k}（轮廓系数={best_sil_val:.3f}，PAC={best_pac_val:.3f}）；"
        f"聚类与分组 ARI={group_metrics.get('ari', float('nan')):.3f}、NMI={group_metrics.get('nmi', float('nan')):.3f}；"
        f"跨视图特征对最强 |r|={max_abs_cross:.3f}，视图间最大典型相关={top_cca:.3f}；"
        f"共 {n_fig} 张图、{n_tab} 张表（9.Advanced/integration/）。{omics_note}"
    )
    summary = {
        "status": "ok", "headline": headline, "detail": detail, "note": omics_note,
        "value": _jsonable(max_abs_cross if math.isfinite(max_abs_cross) else best_sil_val),
        "figure": fig_paths.get("joint_scatter", fig_paths.get("consensus", "")),
        "n_figures": n_fig, "n_tables": n_tab,
        "n_samples": int(n_samples), "n_views": int(len(views)),
        "views": [{"key": v["key"], "name": v["name"], "type": v["type"],
                   "n_features": int(len(v["features"]))} for v in views],
        "has_additional_omics": bool(has_additional),
        "transcriptome_only": bool(not has_additional),
        "omics_note": omics_note, "single_omics_note": SINGLE_OMICS_NOTE,
        "n_clusters": int(best_k), "best_k": int(best_k),
        "best_silhouette": _jsonable(best_sil_val), "consensus_pac": _jsonable(best_pac_val),
        "group_association": _jsonable(group_metrics),
        "group_metrics": _jsonable(group_metrics),
        "max_abs_cross_view_correlation": _jsonable(max_abs_cross),
        "max_canonical_correlation": _jsonable(top_cca),
        "pathway_method": str(view_info.get("pathway_method", "none")),
        "joint_factors": int(k_joint),
        "method": method,
        "warnings": list(warnings_list),
    }
    manifest = {
        "schema": "omicsflow.integration/1", "family": FAMILY,
        "n_figures": n_fig, "n_tables": n_tab,
        "figures": out.figures, "tables": out.tables, "summary": summary,
        "params": {k: v for k, v in settings_rows}, "warnings": list(warnings_list),
    }
    _write_manifest(package, manifest)
    return {"family": FAMILY, "figures": out.figures, "tables": out.tables,
            "summary": _jsonable(summary), "skipped": False, "status": "ok"}
