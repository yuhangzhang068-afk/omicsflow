"""Pathway activity family (ssGSEA / GSVA) for bulk RNA-seq (Epic V2-B6).

The primary score is computed with the already-installed ``gseapy.ssgsea``
(single-sample GSEA rank-weighted enrichment, ``sample_norm_method="rank"``,
``weight=0.25``); the returned normalised score (``NES``) is numerically
equivalent to ``GSVA::gsva(GSVA::ssgseaParam(normalize = TRUE))`` and is used
as the sample x pathway activity score.  An independent R reference is kept in
``scripts/references/pathway_activity_ref.R`` for numerical cross-checks.

Outputs are written under ``<package>/9.Advanced/pathway_activity/``: PNG +
vector PDF figures (shared ``omicsflow_plate`` theme, English in-figure text,
Chinese captions/how-to-read whose numbers come from the written tables), TSV
tables and ``manifest.json``.  All sampling/UMAP/jitter seeds are fixed and
PDF CreationDate/ModDate are cleared, so repeated runs are byte-identical.
"""

from __future__ import annotations

import json
import math
import re
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats

from . import theme

FAMILY = "pathway_activity"
BASE_REL = Path("9.Advanced") / "pathway_activity"
COLLECTION_ORDER = ("hallmark", "go:cc", "go:mf")
COLLECTION_LABELS = {"hallmark": "Hallmark", "go:cc": "GO CC", "go:mf": "GO MF"}
MAX_SETS_PER_COLLECTION = 50
MIN_SET_SIZE = 5
MAX_SET_SIZE = 500
TOP_HEATMAP = 25
TOP_BOX = 20
TOP_CORE_GENES = 60
TOP_CORR = 25
PDF_METADATA = {"CreationDate": None, "ModDate": None}


# --------------------------------------------------------------------------- generic helpers
def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return value
    return value


def _safe_token(text: str, maxlen: int = 80) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    if not token:
        token = "item"
    if len(token) > maxlen:
        token = token[:maxlen].rstrip("._-")
    return token


def _pretty_term(term: str) -> str:
    text = str(term)
    for prefix in ("HALLMARK_", "GOBP_", "GOMF_", "GOCC_", "REACTOME_", "WP_", "KEGG_"):
        if text.startswith(prefix):
            text = text[len(prefix):]
            break
    return text.replace("_", " ")


def _short_label(term: str, width: int = 38) -> str:
    text = _pretty_term(term)
    return text if len(text) <= width else text[: width - 1] + "…"


def _r(value: Any, digits: int = 4) -> float:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return float("nan")
    if not math.isfinite(v):
        return float("nan")
    return round(v, digits)


def _bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    mask = np.isfinite(p)
    vals = p[mask]
    n = len(vals)
    if n == 0:
        return out
    order = np.argsort(vals, kind="mergesort")
    ranked = vals[order] * n / np.arange(1, n + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.clip(ranked, 0.0, 1.0)
    tmp = np.empty(n, dtype=float)
    tmp[order] = adjusted
    out[mask] = tmp
    return out


def _read_gmt(path: Path) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        term = parts[0].strip()
        genes = {g.strip() for g in parts[2:] if g.strip()}
        if term and genes:
            sets[term] = genes
    return sets


def _cluster_order(matrix: np.ndarray) -> np.ndarray:
    n = matrix.shape[0]
    if n <= 1:
        return np.arange(n)
    try:
        from scipy.cluster.hierarchy import leaves_list, linkage

        if matrix.shape[1] == 0:
            return np.arange(n)
        data = np.nan_to_num(matrix, nan=0.0, posinf=0.0, neginf=0.0)
        return leaves_list(linkage(data, method="average", metric="euclidean"))
    except Exception:  # noqa: BLE001 - deterministic fallback ordering
        return np.arange(n)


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
    return {"png": png, "pdf": pdf}


def _rel(path: Path, package: Path) -> str:
    return Path(path).resolve().relative_to(Path(package).resolve()).as_posix()


# --------------------------------------------------------------------------- input handling
def _expression_input(ctx: dict) -> tuple[pd.DataFrame, str]:
    for key, label in (("vst", "vst"), ("normalised", "normalised"), ("counts", "counts")):
        frame = ctx.get(key)
        if isinstance(frame, pd.DataFrame) and frame.size:
            data = frame.copy()
            data.index = data.index.astype(str)
            data.columns = data.columns.astype(str)
            data = data.apply(pd.to_numeric, errors="coerce")
            if label == "counts":
                data = np.log2(data.clip(lower=0) + 1.0)
            return data.fillna(0.0), label
    return pd.DataFrame(), "none"


def _symbol_expression(expr: pd.DataFrame, gene_names: Any) -> pd.DataFrame:
    if expr.empty:
        return pd.DataFrame()
    gene_ids = expr.index.astype(str)
    names: pd.Series
    if isinstance(gene_names, pd.Series):
        names = gene_names.copy()
        names.index = names.index.astype(str)
        names = names.reindex(gene_ids)
    elif isinstance(gene_names, dict):
        names = pd.Series(gene_names, dtype=object).reindex(gene_ids)
    else:
        names = pd.Series(index=gene_ids, dtype=object)
    symbols = names.astype(str).str.strip()
    missing = names.isna() | symbols.isin(["", "nan", "None", "NA"])
    symbols = symbols.where(~missing, pd.Series(gene_ids, index=gene_ids))
    frame = expr.copy()
    frame["__symbol"] = symbols.to_numpy()
    grouped = frame.groupby("__symbol", sort=True).mean(numeric_only=True)
    grouped = grouped.reindex(sorted(grouped.index))
    grouped.index.name = "gene_symbol"
    return grouped.fillna(0.0)


def _groups_series(ctx: dict, samples: list[str]) -> pd.Series:
    groups = ctx.get("groups")
    if isinstance(groups, pd.Series):
        series = groups.copy()
        series.index = series.index.astype(str)
        series = series.reindex(samples)
    elif isinstance(groups, dict):
        series = pd.Series(groups, dtype=object).reindex(samples)
    else:
        series = pd.Series(index=samples, dtype=object)
        obs = ctx.get("observations")
        if isinstance(obs, pd.DataFrame) and len(obs.columns) >= 2:
            obs = obs.copy()
            sample_col = "sample" if "sample" in obs.columns else obs.columns[0]
            group_col = "group" if "group" in obs.columns else obs.columns[1]
            mapping = dict(zip(obs[sample_col].astype(str), obs[group_col].astype(str)))
            series = pd.Series({s: mapping.get(s, "all") for s in samples})
    series = series.where(series.notna(), "all").astype(str)
    return series.reindex(samples)


def _get_contrasts(ctx: dict, groups: pd.Series) -> list[dict]:
    contrasts = ctx.get("contrasts") or []
    levels = sorted(set(groups.astype(str).tolist()))
    out: list[dict] = []
    for idx, item in enumerate(contrasts):
        if not isinstance(item, dict):
            continue
        cid = str(item.get("id") or f"contrast_{idx + 1}")
        ref = item.get("reference")
        tgt = item.get("target")
        if ref is None and len(levels) >= 2:
            ref = levels[0]
        if tgt is None and len(levels) >= 2:
            tgt = levels[-1]
        out.append({
            "id": cid,
            "variable": str(item.get("variable") or "group"),
            "reference": None if ref is None else str(ref),
            "target": None if tgt is None else str(tgt),
        })
    if not out and len(levels) >= 2:
        out.append({
            "id": f"{levels[1]}_vs_{levels[0]}",
            "variable": "group",
            "reference": levels[0],
            "target": levels[1],
        })
    return out


def _select_gene_sets(ctx: dict, symbol_expr: pd.DataFrame) -> tuple[list[dict], dict[str, str], int, int]:
    available = set(symbol_expr.index.astype(str))
    gene_var = symbol_expr.var(axis=1, ddof=1).fillna(0.0).to_dict() if not symbol_expr.empty else {}
    paths = ctx.get("gene_sets") or {}
    collections: list[tuple[str, Path]] = []
    if isinstance(paths, dict):
        for collection in COLLECTION_ORDER:
            value = paths.get(collection)
            if value:
                collections.append((collection, Path(value)))
        if not collections:
            for collection, value in sorted(paths.items(), key=lambda kv: str(kv[0])):
                if value:
                    collections.append((str(collection), Path(value)))
    if not collections:
        try:
            from .genesets import resolve_gene_set

            organism = str(ctx.get("organism") or "human")
            collections = [("hallmark", Path(resolve_gene_set("hallmark", organism)["path"]))]
        except Exception:  # noqa: BLE001
            collections = []
    files_used: dict[str, str] = {}
    chosen: list[dict] = []
    seen: set[str] = set()
    used_min = MIN_SET_SIZE
    for min_size in (MIN_SET_SIZE, 2, 1):
        chosen = []
        seen = set()
        files_used = {}
        for collection, path in collections:
            if not path.is_file():
                continue
            files_used[collection] = path.name
            sets = _read_gmt(path)
            candidates = []
            for term, genes in sorted(sets.items()):
                if term in seen:
                    continue
                mapped = genes & available
                size = len(mapped)
                if size < min_size or size > MAX_SET_SIZE:
                    continue
                score = float(np.mean([gene_var.get(g, 0.0) for g in mapped])) if mapped else 0.0
                candidates.append((term, len(genes), mapped, score))
            candidates.sort(key=lambda item: (-item[3], item[0]))
            for term, n_total, mapped, _ in candidates[:MAX_SETS_PER_COLLECTION]:
                if term in seen:
                    continue
                seen.add(term)
                chosen.append({
                    "term": term,
                    "collection": collection,
                    "n_genes_in_set": int(n_total),
                    "mapped_genes": sorted(mapped),
                    "n_genes_mapped": int(len(mapped)),
                })
        if chosen:
            used_min = min_size
            break
    return chosen, files_used, used_min, len(available)


def compute_pathway_activity(
    ctx: dict,
    *,
    collections: tuple[str, ...] | None = None,
    max_sets_per_collection: int | None = None,
) -> dict[str, Any]:
    """Compute sample x pathway ssGSEA activity without writing files.

    Returns a dict with ``activity`` (samples x pathways, normalised ssGSEA score),
    ``raw`` (samples x pathways, raw ES), ``sets`` (annotation), ``symbol_expression``
    (symbols x samples), ``groups`` and run metadata.  Reused by the TF activity
    family when ``ctx["gene_sets"]`` is present.
    """
    expr, matrix_label = _expression_input(ctx)
    if expr.empty:
        return {"activity": pd.DataFrame(), "raw": pd.DataFrame(), "sets": [], "symbol_expression": pd.DataFrame(),
                "groups": pd.Series(dtype=object), "files_used": {}, "matrix_label": matrix_label,
                "n_input_genes": 0, "n_symbol_genes": 0, "n_samples": 0, "min_size_used": MIN_SET_SIZE,
                "n_collections": 0, "warnings": ["no expression matrix in context"]}
    symbol_expr = _symbol_expression(expr, ctx.get("gene_names"))
    samples = list(symbol_expr.columns.astype(str))
    groups = _groups_series(ctx, samples)
    if symbol_expr.empty or len(samples) < 1:
        return {"activity": pd.DataFrame(), "raw": pd.DataFrame(), "sets": [], "symbol_expression": symbol_expr,
                "groups": groups, "files_used": {}, "matrix_label": matrix_label,
                "n_input_genes": int(expr.shape[0]), "n_symbol_genes": int(symbol_expr.shape[0]),
                "n_samples": len(samples), "min_size_used": MIN_SET_SIZE, "n_collections": 0,
                "warnings": ["empty expression matrix after gene-symbol mapping"]}
    # Optional collection restriction (used by the TF module if requested).
    if collections is not None:
        ctx_for_sets = dict(ctx)
        paths = ctx.get("gene_sets") or {}
        if isinstance(paths, dict):
            ctx_for_sets["gene_sets"] = {k: v for k, v in paths.items() if k in set(collections)}
        ctx = ctx_for_sets
    old_cap = MAX_SETS_PER_COLLECTION
    sets, files_used, used_min, n_avail = _select_gene_sets(ctx, symbol_expr)
    if max_sets_per_collection is not None and max_sets_per_collection != old_cap:
        # Re-apply a stricter cap deterministically by collection.
        keep: list[dict] = []
        counts: dict[str, int] = {}
        for item in sets:
            coll = item["collection"]
            counts[coll] = counts.get(coll, 0) + 1
            if counts[coll] <= int(max_sets_per_collection):
                keep.append(item)
        sets = keep
    warnings_list: list[str] = []
    terms = [item["term"] for item in sets]
    if not terms or symbol_expr.shape[0] < 2 or len(samples) < 2:
        warnings_list.append("not enough pathways/genes/samples for ssGSEA")
        return {"activity": pd.DataFrame(index=samples), "raw": pd.DataFrame(index=samples), "sets": sets,
                "symbol_expression": symbol_expr, "groups": groups, "files_used": files_used,
                "matrix_label": matrix_label, "n_input_genes": int(expr.shape[0]),
                "n_symbol_genes": int(symbol_expr.shape[0]), "n_samples": len(samples),
                "min_size_used": used_min, "n_collections": len({s["collection"] for s in sets}),
                "warnings": warnings_list}
    gene_sets_dict = {item["term"]: item["mapped_genes"] for item in sets}
    seed = int(ctx.get("seed", 123) or 123)
    res2d = None
    try:
        import gseapy

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = gseapy.ssgsea(
                data=symbol_expr,
                gene_sets=gene_sets_dict,
                outdir=None,
                no_plot=True,
                min_size=int(max(1, used_min)),
                max_size=int(MAX_SET_SIZE),
                sample_norm_method="rank",
                weight=0.25,
                ascending=False,
                threads=1,
                seed=seed,
                verbose=False,
            )
        res2d = getattr(result, "res2d", None)
    except Exception as exc:  # noqa: BLE001 - keep delivery alive with a diagnostic
        warnings_list.append(f"gseapy.ssgsea failed: {type(exc).__name__}: {exc}")
        res2d = None
    if res2d is None or not isinstance(res2d, pd.DataFrame) or res2d.empty:
        warnings_list.append("ssGSEA returned no scores")
        return {"activity": pd.DataFrame(index=samples), "raw": pd.DataFrame(index=samples), "sets": sets,
                "symbol_expression": symbol_expr, "groups": groups, "files_used": files_used,
                "matrix_label": matrix_label, "n_input_genes": int(expr.shape[0]),
                "n_symbol_genes": int(symbol_expr.shape[0]), "n_samples": len(samples),
                "min_size_used": used_min, "n_collections": len({s["collection"] for s in sets}),
                "warnings": warnings_list}
    frame = res2d.copy()
    frame["Name"] = frame["Name"].astype(str)
    frame["Term"] = frame["Term"].astype(str)
    for column in ("ES", "NES"):
        if column in frame.columns:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
    raw = frame.pivot_table(index="Name", columns="Term", values="ES", aggfunc="first")
    activity = frame.pivot_table(index="Name", columns="Term", values="NES", aggfunc="first")
    returned_terms = [t for t in terms if t in activity.columns]
    if not returned_terms and len(activity.columns):
        returned_terms = list(activity.columns)
    activity = activity.reindex(index=samples, columns=returned_terms)
    raw = raw.reindex(index=samples, columns=returned_terms)
    if activity.isna().all().all() and not raw.isna().all().all():
        activity = raw.copy()
        warnings_list.append("NES column missing; using raw ES as activity score")
    # Keep only sets actually scored; preserve collection order/term order.
    set_by_term = {item["term"]: item for item in sets}
    scored_sets = [set_by_term[t] for t in returned_terms if t in set_by_term]
    activity = activity.fillna(0.0).astype(float)
    raw = raw.fillna(activity).astype(float)
    return {"activity": activity, "raw": raw, "sets": scored_sets, "symbol_expression": symbol_expr,
            "groups": groups, "files_used": files_used, "matrix_label": matrix_label,
            "n_input_genes": int(expr.shape[0]), "n_symbol_genes": int(symbol_expr.shape[0]),
            "n_samples": len(samples), "min_size_used": used_min,
            "n_collections": len({s["collection"] for s in scored_sets}),
            "warnings": warnings_list}


# --------------------------------------------------------------------------- statistics
def _cohens_d(reference: np.ndarray, target: np.ndarray) -> float:
    n1, n2 = len(reference), len(target)
    if n1 < 2 or n2 < 2:
        return float("nan")
    v1 = float(np.var(reference, ddof=1))
    v2 = float(np.var(target, ddof=1))
    pooled = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
    diff = float(np.mean(target) - np.mean(reference))
    if pooled <= 0:
        return 0.0 if abs(diff) <= 1e-15 else float("nan")
    return diff / math.sqrt(pooled)


def _safe_ttest(reference: np.ndarray, target: np.ndarray) -> tuple[float, float]:
    if len(reference) < 2 or len(target) < 2:
        return float("nan"), float("nan")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = _stats.ttest_ind(target, reference, equal_var=False, nan_policy="omit")
        return float(result.statistic), float(result.pvalue)
    except Exception:  # noqa: BLE001
        return float("nan"), float("nan")


def _safe_wilcoxon(reference: np.ndarray, target: np.ndarray) -> float:
    if len(reference) < 1 or len(target) < 1:
        return float("nan")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = _stats.mannwhitneyu(target, reference, alternative="two-sided")
        return float(result.pvalue)
    except Exception:  # noqa: BLE001
        return float("nan")


def _safe_corr(x: pd.Series, y: pd.Series, method: str = "pearson") -> tuple[float, float, int]:
    frame = pd.concat([pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")], axis=1).dropna()
    n = int(len(frame))
    if n < 3:
        return float("nan"), float("nan"), n
    if float(frame.iloc[:, 0].std(ddof=1)) == 0 or float(frame.iloc[:, 1].std(ddof=1)) == 0:
        return float("nan"), float("nan"), n
    try:
        if method == "spearman":
            result = _stats.spearmanr(frame.iloc[:, 0], frame.iloc[:, 1])
        else:
            result = _stats.pearsonr(frame.iloc[:, 0], frame.iloc[:, 1])
        return float(result.statistic), float(result.pvalue), n
    except Exception:  # noqa: BLE001
        return float("nan"), float("nan"), n


def _differential_tables(activity: pd.DataFrame, groups: pd.Series, contrasts: list[dict],
                         sets: list[dict], alpha: float) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    collection_by_term = {item["term"]: item["collection"] for item in sets}
    rows = []
    mean_rows = []
    for contrast in contrasts:
        ref = contrast["reference"]
        tgt = contrast["target"]
        ref_samples = [s for s in activity.index if groups.get(s) == ref]
        tgt_samples = [s for s in activity.index if groups.get(s) == tgt]
        for term in activity.columns:
            ref_values = activity.loc[ref_samples, term].to_numpy(dtype=float)
            tgt_values = activity.loc[tgt_samples, term].to_numpy(dtype=float)
            mean_ref = float(np.mean(ref_values)) if len(ref_values) else float("nan")
            mean_tgt = float(np.mean(tgt_values)) if len(tgt_values) else float("nan")
            diff = float(mean_tgt - mean_ref) if len(ref_values) and len(tgt_values) else float("nan")
            stat, pval = _safe_ttest(ref_values, tgt_values)
            p_wilcox = _safe_wilcoxon(ref_values, tgt_values)
            d = _cohens_d(ref_values, tgt_values)
            rows.append({
                "contrast_id": contrast["id"], "variable": contrast["variable"],
                "reference": ref, "target": tgt, "pathway": term,
                "collection": collection_by_term.get(term, ""),
                "n_reference": int(len(ref_values)), "n_target": int(len(tgt_values)),
                "mean_reference": mean_ref, "mean_target": mean_tgt, "mean_difference": diff,
                "t_statistic": stat, "t_pvalue": pval, "t_padj": np.nan,
                "wilcoxon_pvalue": p_wilcox, "wilcoxon_padj": np.nan,
                "cohens_d": d,
                "direction": "up" if (math.isfinite(diff) and diff > 0) else ("down" if (math.isfinite(diff) and diff < 0) else "unchanged"),
            })
            mean_rows.append({
                "contrast_id": contrast["id"], "variable": contrast["variable"],
                "reference": ref, "target": tgt, "pathway": term,
                "collection": collection_by_term.get(term, ""),
                "n_reference": int(len(ref_values)), "n_target": int(len(tgt_values)),
                "mean_reference": mean_ref, "mean_target": mean_tgt,
                "sd_reference": float(np.std(ref_values, ddof=1)) if len(ref_values) > 1 else float("nan"),
                "sd_target": float(np.std(tgt_values, ddof=1)) if len(tgt_values) > 1 else float("nan"),
                "mean_difference": diff,
            })
    differential = pd.DataFrame(rows)
    group_means = pd.DataFrame(mean_rows)
    if not differential.empty:
        for cid, index in differential.groupby("contrast_id", sort=False).groups.items():
            sub = differential.loc[index]
            differential.loc[index, "t_padj"] = _bh_adjust(sub["t_pvalue"].to_numpy(dtype=float))
            differential.loc[index, "wilcoxon_padj"] = _bh_adjust(sub["wilcoxon_pvalue"].to_numpy(dtype=float))
        differential["significant_t"] = pd.to_numeric(differential["t_padj"], errors="coerce") < alpha
        differential["significant_wilcox"] = pd.to_numeric(differential["wilcoxon_padj"], errors="coerce") < alpha
        differential["significant"] = differential["significant_t"]
        up = differential[(differential["significant_t"]) & (pd.to_numeric(differential["mean_difference"], errors="coerce") > 0)].copy()
        down = differential[(differential["significant_t"]) & (pd.to_numeric(differential["mean_difference"], errors="coerce") < 0)].copy()
    else:
        up = differential.copy()
        down = differential.copy()
    if not up.empty:
        up = up.sort_values(["t_padj", "mean_difference", "pathway"],
                            ascending=[True, False, True], kind="mergesort")
    if not down.empty:
        down = down.sort_values(["t_padj", "mean_difference", "pathway"],
                                ascending=[True, False, True], kind="mergesort")
    return differential, group_means, up.reset_index(drop=True), down.reset_index(drop=True)


def _top_table(differential: pd.DataFrame, per_contrast: int = 20) -> pd.DataFrame:
    if differential.empty:
        return differential.copy()
    parts = []
    for cid, sub in differential.groupby("contrast_id", sort=False):
        part = sub.copy()
        part["_abs_diff"] = pd.to_numeric(part["mean_difference"], errors="coerce").abs().fillna(0.0)
        part["_padj"] = pd.to_numeric(part["t_padj"], errors="coerce").fillna(1.0)
        part = part.sort_values(["_padj", "_abs_diff", "pathway"], ascending=[True, False, True], kind="mergesort")
        part = part.head(per_contrast).drop(columns=["_abs_diff", "_padj"]).copy()
        part.insert(0, "rank", np.arange(1, len(part) + 1))
        parts.append(part)
    return pd.concat(parts, ignore_index=True, sort=False)


def _symbol_log2fc_map(ctx: dict, contrast_id: str) -> pd.Series:
    table = (ctx.get("differential") or {}).get(contrast_id)
    if not isinstance(table, pd.DataFrame) or table.empty:
        return pd.Series(dtype=float)
    frame = table.copy()
    frame.columns = [str(c) for c in frame.columns]
    if "log2FoldChange" not in frame.columns:
        for candidate in ("log2fc", "log2FC", "logFC", "stat"):
            if candidate in frame.columns:
                frame["log2FoldChange"] = frame[candidate]
                break
    if "log2FoldChange" not in frame.columns:
        return pd.Series(dtype=float)
    frame["log2FoldChange"] = pd.to_numeric(frame["log2FoldChange"], errors="coerce")
    gene_names = ctx.get("gene_names")
    id_to_symbol: dict[str, str] = {}
    if isinstance(gene_names, pd.Series):
        id_to_symbol = {str(k): str(v) for k, v in gene_names.items()}
    elif isinstance(gene_names, dict):
        id_to_symbol = {str(k): str(v) for k, v in gene_names.items()}
    symbols = None
    if "gene_name" in frame.columns:
        names = frame["gene_name"].astype(str).str.strip()
        ids = frame["gene_id"].astype(str) if "gene_id" in frame.columns else pd.Series([""] * len(frame))
        fallback = ids.map(lambda x: id_to_symbol.get(x, x))
        symbols = names.where(~names.isin(["", "nan", "None", "NA"]), fallback)
    elif "gene_id" in frame.columns:
        symbols = frame["gene_id"].astype(str).map(lambda x: id_to_symbol.get(x, x))
    else:
        index_ids = frame.index.astype(str)
        symbols = pd.Series([id_to_symbol.get(x, x) for x in index_ids], index=frame.index)
    work = pd.DataFrame({"symbol": np.asarray(symbols), "log2FoldChange": frame["log2FoldChange"].to_numpy()})
    work = work.replace({"symbol": {"nan": np.nan, "None": np.nan, "": np.nan}}).dropna(subset=["symbol", "log2FoldChange"])
    if work.empty:
        return pd.Series(dtype=float)
    return work.groupby("symbol")["log2FoldChange"].mean()


def _gsea_nes_map(ctx: dict, package: Path, contrast_id: str) -> tuple[dict[str, float], str]:
    frame = None
    source = ""
    gsea_ctx = ctx.get("gsea")
    if isinstance(gsea_ctx, dict) and contrast_id in gsea_ctx and isinstance(gsea_ctx[contrast_id], pd.DataFrame):
        frame = gsea_ctx[contrast_id]
        source = "ctx.gsea"
    else:
        candidates = [
            package / "5.Enrichment" / "enrichment" / f"{contrast_id}_gsea.tsv",
            package / "5.Enrichment" / "enrichment" / f"{contrast_id}_gsea.csv",
        ]
        for path in candidates:
            if path.is_file():
                sep = "," if path.suffix.lower() == ".csv" else "\t"
                try:
                    frame = pd.read_csv(path, sep=sep)
                    source = _rel(path, package)
                except Exception:  # noqa: BLE001
                    frame = None
                break
    if not isinstance(frame, pd.DataFrame) or frame.empty:
        return {}, ""
    term_col = "Term" if "Term" in frame.columns else ("term" if "term" in frame.columns else None)
    nes_col = "NES" if "NES" in frame.columns else ("nes" if "nes" in frame.columns else None)
    if term_col is None or nes_col is None:
        return {}, ""
    mapping = {}
    for term, value in zip(frame[term_col].astype(str), pd.to_numeric(frame[nes_col], errors="coerce")):
        if math.isfinite(float(value)):
            mapping[term] = float(value)
    return mapping, source


def _consistency_tables(ctx: dict, package: Path, activity: pd.DataFrame, differential: pd.DataFrame,
                        sets: list[dict], contrasts: list[dict]) -> tuple[pd.DataFrame, pd.DataFrame]:
    mapped_by_term = {item["term"]: item["mapped_genes"] for item in sets}
    rows = []
    summary_rows = []
    for contrast in contrasts:
        cid = contrast["id"]
        log2fc = _symbol_log2fc_map(ctx, cid)
        nes_map, nes_source = _gsea_nes_map(ctx, package, cid)
        nes_upper = {str(k).upper(): v for k, v in nes_map.items()}
        sub = differential[differential["contrast_id"] == cid]
        for _, row in sub.iterrows():
            term = str(row["pathway"])
            genes = mapped_by_term.get(term, [])
            lfc_vals = [float(log2fc[g]) for g in genes if g in log2fc.index and math.isfinite(float(log2fc[g]))]
            mean_lfc = float(np.mean(lfc_vals)) if lfc_vals else float("nan")
            nes = nes_map.get(term, nes_upper.get(term.upper(), float("nan")))
            rows.append({
                "contrast_id": cid, "pathway": term, "collection": row.get("collection", ""),
                "activity_difference": float(row["mean_difference"]),
                "mean_log2fc": mean_lfc, "n_diff_genes": int(len(lfc_vals)),
                "gsea_nes": float(nes),
            })
        consistency = pd.DataFrame([r for r in rows if r["contrast_id"] == cid])
        if consistency.empty:
            continue
        n_nes = int(pd.to_numeric(consistency["gsea_nes"], errors="coerce").notna().sum())
        if n_nes >= 3:
            signal_kind = "gsea_nes"
            x = consistency["gsea_nes"]
            label = "GSEA NES"
        else:
            signal_kind = "mean_log2fc"
            x = consistency["mean_log2fc"]
            label = "mean log2FC"
        y = consistency["activity_difference"]
        pearson, p_pearson, n_signal = _safe_corr(x, y, "pearson")
        spearman, p_spearman, _ = _safe_corr(x, y, "spearman")
        lfc_pearson, lfc_p, n_lfc = _safe_corr(consistency["mean_log2fc"], y, "pearson")
        lfc_spearman, lfc_sp, _ = _safe_corr(consistency["mean_log2fc"], y, "spearman")
        nes_pearson, nes_p, n_nes_corr = _safe_corr(consistency["gsea_nes"], y, "pearson")
        nes_spearman, nes_sp, _ = _safe_corr(consistency["gsea_nes"], y, "spearman")
        summary_rows.append({
            "contrast_id": cid, "n_pathways": int(len(consistency)),
            "signal_used": signal_kind, "signal_label": label,
            "signal_source": nes_source if signal_kind == "gsea_nes" else "differential log2FoldChange mean",
            "n_with_signal": int(n_signal), "pearson_r": pearson, "pearson_pvalue": p_pearson,
            "spearman_rho": spearman, "spearman_pvalue": p_spearman,
            "log2fc_n": int(n_lfc), "activity_vs_log2fc_pearson_r": lfc_pearson,
            "activity_vs_log2fc_spearman_rho": lfc_spearman,
            "gsea_n": int(n_nes_corr), "activity_vs_nes_pearson_r": nes_pearson,
            "activity_vs_nes_spearman_rho": nes_spearman,
        })
    consistency_all = pd.DataFrame(rows)
    summary = pd.DataFrame(summary_rows)
    return consistency_all, summary


# --------------------------------------------------------------------------- output registry
class _Output:
    def __init__(self, package: Path):
        self.package = Path(package)
        self.base_dir = self.package / BASE_REL
        self.base_rel = BASE_REL.as_posix()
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
        record = {
            "id": table_id, "path": _rel(path, self.package), "title": title,
            "caption": caption, "rows": int(len(frame)), "columns": [str(c) for c in frame.columns],
        }
        self.tables.append(record)
        return record

    def add_figure(self, plt, fig, name: str, figure_id: str, title: str, caption: str, how_to: str,
                   method: str, params: dict, table_ids: list[str]) -> dict:
        if figure_id in self._fig_ids:
            raise ValueError(f"duplicate figure id: {figure_id}")
        self._fig_ids.add(figure_id)
        saved = _save_fig(plt, fig, self.base_dir / "figures" / name)
        record = {
            "id": figure_id, "title": title, "caption": caption, "how_to": how_to,
            "png": _rel(saved["png"], self.package), "pdf": _rel(saved["pdf"], self.package),
            "method": method, "params": _jsonable(params),
            "tables": list(table_ids),
        }
        self.figures.append(record)
        return record


# --------------------------------------------------------------------------- figure helpers
def _group_colors(levels: list[str]) -> dict[str, str]:
    return {level: theme.categorical(i) for i, level in enumerate(levels)}


def _sample_order(samples: list[str], groups: pd.Series, levels: list[str]) -> list[str]:
    ordered = [s for level in levels for s in samples if str(groups.get(s, "all")) == level]
    ordered += [s for s in samples if s not in set(ordered)]
    return ordered


def _draw_groupbar_heatmap(plt, matrix: np.ndarray, samples: list[str], groups: pd.Series,
                           levels: list[str], row_labels: list[str], title: str,
                           xlabel: str, ylabel: str, cbar_label: str, vmin: float, vmax: float,
                           row_order: np.ndarray | None = None) -> Any:
    from matplotlib.patches import Patch

    n_rows, n_cols = matrix.shape
    if row_order is not None:
        matrix = matrix[row_order]
        row_labels = [row_labels[i] for i in row_order]
    fig = plt.figure(figsize=(max(6.4, min(15.5, 0.30 * n_cols + 3.0)),
                              max(4.2, min(11.5, 0.24 * n_rows + 2.6))))
    grid = fig.add_gridspec(2, 1, height_ratios=[0.045, 1.0], hspace=0.03)
    ax_bar = fig.add_subplot(grid[0])
    ax = fig.add_subplot(grid[1], sharex=ax_bar)
    level_index = {lev: i for i, lev in enumerate(levels)}
    bar = np.array([[level_index.get(str(groups.get(s, "all")), 0) for s in samples]])
    from matplotlib.colors import ListedColormap

    bar_cmap = ListedColormap([theme.categorical(i) for i in range(max(1, len(levels)))])
    ax_bar.imshow(bar, aspect="auto", cmap=bar_cmap,
                  vmin=-0.5, vmax=max(0.5, len(levels) - 0.5), interpolation="nearest")
    ax_bar.set_yticks([])
    ax_bar.set_xticks([])
    for spine in ax_bar.spines.values():
        spine.set_visible(False)
    handles = [Patch(facecolor=_group_colors(levels)[lev], label=str(lev)) for lev in levels]
    if handles:
        ax_bar.legend(handles=handles, bbox_to_anchor=(1.01, 0.5), loc="center left",
                      frameon=False, fontsize=theme.type_scale("legend"))
    cmap = theme.diverging_cmap().copy()
    if hasattr(cmap, "with_extremes"):
        cmap = cmap.with_extremes(bad="#f1eee7")
    else:  # pragma: no cover - older matplotlib compatibility
        cmap.set_bad(color="#f1eee7")
    im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap,
                   vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=theme.type_scale("note"))
    step = max(1, int(math.ceil(n_cols / 40)))
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels([samples[i] if i % step == 0 else "" for i in range(n_cols)],
                       rotation=90, fontsize=theme.type_scale("note"))
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.75, label=cbar_label)
    fig.subplots_adjust(left=0.26, right=0.80, top=0.87, bottom=0.22)
    return fig


def _zscore_rows(matrix: np.ndarray) -> np.ndarray:
    mean = matrix.mean(axis=1, keepdims=True)
    std = matrix.std(axis=1, keepdims=True)
    std = np.where(std == 0, 1.0, std)
    return (matrix - mean) / std


def _pca_coordinates(activity: pd.DataFrame, seed: int) -> tuple[pd.DataFrame, float, float]:
    samples = list(activity.index)
    if activity.empty or activity.shape[0] == 0:
        return pd.DataFrame({"sample": samples, "PC1": 0.0, "PC2": 0.0}), 0.0, 0.0
    values = activity.to_numpy(dtype=float)
    values = values - values.mean(axis=0, keepdims=True)
    std = values.std(axis=0, keepdims=True)
    std = np.where(std == 0, 1.0, std)
    standardized = values / std
    try:
        u, s, vt = np.linalg.svd(standardized, full_matrices=False)
    except Exception:  # noqa: BLE001
        return pd.DataFrame({"sample": samples, "PC1": 0.0, "PC2": 0.0}), 0.0, 0.0
    total = float(np.sum(s ** 2))
    if total <= 0:
        coords = np.zeros((len(samples), 2))
        return pd.DataFrame({"sample": samples, "PC1": coords[:, 0], "PC2": coords[:, 1]}), 0.0, 0.0
    for k in range(min(2, vt.shape[0])):
        idx = int(np.argmax(np.abs(vt[k])))
        if vt[k, idx] < 0:
            u[:, k] *= -1.0
            vt[k] *= -1.0
    coords = np.zeros((len(samples), 2))
    for k in range(min(2, len(s))):
        coords[:, k] = u[:, k] * s[k]
    explained = (s ** 2) / total * 100.0
    pc1 = float(explained[0]) if len(explained) > 0 else 0.0
    pc2 = float(explained[1]) if len(explained) > 1 else 0.0
    return pd.DataFrame({"sample": samples, "PC1": coords[:, 0], "PC2": coords[:, 1]}), pc1, pc2


def _umap_coordinates(activity: pd.DataFrame, seed: int) -> tuple[pd.DataFrame, str]:
    samples = list(activity.index)
    empty = pd.DataFrame({"sample": samples, "UMAP1": 0.0, "UMAP2": 0.0})
    if activity.shape[0] < 4 or activity.shape[1] < 2:
        pca, _, _ = _pca_coordinates(activity, seed)
        coords = pca.rename(columns={"PC1": "UMAP1", "PC2": "UMAP2"})
        return coords, "pca_fallback"
    values = activity.to_numpy(dtype=float)
    values = (values - values.mean(axis=0, keepdims=True)) / np.where(values.std(axis=0, keepdims=True) == 0, 1.0, values.std(axis=0, keepdims=True))
    try:
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from umap import UMAP

            reducer = UMAP(n_components=2, n_neighbors=int(min(15, max(2, activity.shape[0] - 1))),
                           min_dist=0.3, metric="euclidean", random_state=int(seed), n_jobs=1)
            coords = reducer.fit_transform(values)
        if coords.shape != (activity.shape[0], 2) or not np.isfinite(coords).all():
            raise ValueError("invalid UMAP coordinates")
        return pd.DataFrame({"sample": samples, "UMAP1": coords[:, 0], "UMAP2": coords[:, 1]}), "umap"
    except Exception:  # noqa: BLE001 - deterministic fallback keeps output alive
        pca, _, _ = _pca_coordinates(activity, seed)
        coords = pca.rename(columns={"PC1": "UMAP1", "PC2": "UMAP2"})
        return coords, "pca_fallback"


# --------------------------------------------------------------------------- figures
def _build_figures(plt, out: _Output, result: dict, ctx: dict, package: Path, contrasts: list[dict],
                   differential: pd.DataFrame, group_means: pd.DataFrame, top_table: pd.DataFrame,
                   consistency: pd.DataFrame, consistency_summary: pd.DataFrame,
                   annotation: pd.DataFrame, size_variance: pd.DataFrame,
                   core_genes: pd.DataFrame, pca_df: pd.DataFrame, pc1_pct: float, pc2_pct: float,
                   umap_df: pd.DataFrame, umap_kind: str, alpha: float, seed: int,
                   method: str, settings: dict) -> dict[str, str]:
    from matplotlib.patches import Patch

    activity: pd.DataFrame = result["activity"]
    raw: pd.DataFrame = result["raw"]
    symbol_expr: pd.DataFrame = result["symbol_expression"]
    groups: pd.Series = result["groups"]
    samples = list(activity.index)
    terms = list(activity.columns)
    levels = sorted(set(groups.astype(str).tolist()))
    colors = _group_colors(levels)
    mapped_by_term = {item["term"]: item["mapped_genes"] for item in result["sets"]}
    collection_by_term = dict(zip(annotation["pathway"], annotation["collection"])) if not annotation.empty else {}
    table_id_by_name = {Path(tab["path"]).stem: tab["id"] for tab in out.tables}

    def tid(name: str) -> str:
        return table_id_by_name.get(name, "")

    fig_paths: dict[str, str] = {}
    group_counts = {lev: int((groups.astype(str) == lev).sum()) for lev in levels}
    group_text = ", ".join(f"{lev}=n{group_counts[lev]}" for lev in levels)

    # 1. global sample x top-pathway heatmap with group bar
    if terms:
        variances = activity.var(axis=0, ddof=1).fillna(0.0)
        top_terms = list(variances.sort_values(ascending=False, kind="mergesort").index[:TOP_HEATMAP])
        ordered_samples = _sample_order(samples, groups, levels)
        mat = activity.loc[ordered_samples, top_terms].to_numpy(dtype=float).T
        zmat = _zscore_rows(mat)
        row_order = _cluster_order(zmat)
        fig = _draw_groupbar_heatmap(
            plt, zmat, ordered_samples, groups, levels, [_short_label(t, 42) for t in top_terms],
            f"Pathway activity (ssGSEA) - top {len(top_terms)} pathways, row z-score (n={len(samples)} samples)",
            "Samples (grouped)", "Pathway", "Row z-score", -2.5, 2.5, row_order,
        )
        caption = (
            f"通路活性热图：基于 {result['matrix_label']} 表达矩阵，用 gseapy.ssgsea 计算 {len(terms)} 条通路 × "
            f"{len(samples)} 个样本的 ssGSEA（NES 归一化）活性分数；图中展示样本间方差最大的前 {len(top_terms)} 条通路，"
            f"每行按 z 分数标准化，样本按分组排列（{group_text}）并聚类排序行；完整矩阵见 pathway_activity_matrix.tsv。"
        )
        how_to = (
            "行是通路（名称截短），列是样本，顶部色条表示分组，右侧图例给出分组颜色；"
            "颜色为该通路在各样本间的 z 分数，红色高于该通路均值、蓝色低于均值；行聚类使活性模式相近的通路相邻。"
        )
        rec = out.add_figure(
            plt, fig, "pathway_activity_heatmap", "pathway_activity:heatmap",
            "图：通路活性热图（样本×top 通路，含分组条）", caption, how_to, method,
            {"n_samples": len(samples), "n_pathways": len(terms), "top_n": len(top_terms),
             "matrix": result["matrix_label"], "seed": seed},
            [tid("pathway_activity_matrix")],
        )
        fig_paths["heatmap"] = rec["png"]

        # 2. PCA of pathway activity
        fig, ax = plt.subplots(figsize=(5.6, 4.6))
        merged_groups = pca_df["sample"].astype(str).map(lambda s: str(groups.get(s, "all")))
        for lev in levels:
            mask = merged_groups == lev
            if not mask.any():
                continue
            ax.scatter(pca_df.loc[mask, "PC1"], pca_df.loc[mask, "PC2"], s=32,
                       color=colors[lev], label=f"{lev} (n={int(mask.sum())})",
                       edgecolors="white", linewidths=0.5, alpha=0.9)
        ax.axhline(0, color=theme.color("muted"), linewidth=0.6)
        ax.axvline(0, color=theme.color("muted"), linewidth=0.6)
        ax.set_xlabel(f"PC1 ({pc1_pct:.1f}% variance)")
        ax.set_ylabel(f"PC2 ({pc2_pct:.1f}% variance)")
        ax.set_title(f"Pathway activity PCA (n={len(samples)} samples, {len(terms)} pathways)")
        ax.legend(frameon=False, fontsize=theme.type_scale("legend"))
        caption = (
            f"通路活性 PCA：对 {len(terms)} 条通路的 ssGSEA 活性分数按通路标准化后进行主成分分析，"
            f"共 {len(samples)} 个样本；PC1 解释 {pc1_pct:.1f}% 方差，PC2 解释 {pc2_pct:.1f}% 方差；"
            f"分组为 {group_text}。坐标见 pathway_pca_scores.tsv。"
        )
        how_to = (
            "每个点是一个样本，按分组着色；横轴 PC1、纵轴 PC2，括号内为解释方差比例；"
            "同组样本越聚集、组间越分开，说明通路活性谱能区分分组。"
        )
        rec = out.add_figure(
            plt, fig, "pathway_activity_pca", "pathway_activity:pca",
            "图：通路活性 PCA", caption, how_to, method,
            {"n_samples": len(samples), "n_pathways": len(terms),
             "pc1_variance_pct": pc1_pct, "pc2_variance_pct": pc2_pct, "seed": seed},
            [tid("pathway_pca_scores")],
        )
        fig_paths["pca"] = rec["png"]

        # 3. UMAP (or deterministic PCA fallback)
        fig, ax = plt.subplots(figsize=(5.6, 4.6))
        merged_groups = umap_df["sample"].astype(str).map(lambda s: str(groups.get(s, "all")))
        for lev in levels:
            mask = merged_groups == lev
            if not mask.any():
                continue
            ax.scatter(umap_df.loc[mask, "UMAP1"], umap_df.loc[mask, "UMAP2"], s=32,
                       color=colors[lev], label=f"{lev} (n={int(mask.sum())})",
                       edgecolors="white", linewidths=0.5, alpha=0.9)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        embed_label = "UMAP" if umap_kind == "umap" else "embedding (PCA fallback)"
        ax.set_title(f"Pathway activity {embed_label} (n={len(samples)} samples, {len(terms)} pathways)")
        ax.legend(frameon=False, fontsize=theme.type_scale("legend"))
        kind_text = "UMAP 二维嵌入（固定 seed）" if umap_kind == "umap" else "样本/特征不足，使用 PCA 坐标回退"
        caption = (
            f"通路活性非线性嵌入：基于 {len(terms)} 条通路活性分数（按通路标准化），"
            f"{kind_text}，共 {len(samples)} 个样本；分组为 {group_text}。二维坐标见 pathway_umap_coords.tsv。"
        )
        how_to = (
            "每个点是一个样本，按分组着色；坐标轴为降维维度（无物理单位），距离越近表示通路活性谱越相似；"
            "若标题注明 PCA fallback，则坐标来自 PCA 前两轴。"
        )
        rec = out.add_figure(
            plt, fig, "pathway_activity_umap", "pathway_activity:umap",
            "图：通路活性 UMAP/PCA 降维散点图", caption, how_to, method,
            {"n_samples": len(samples), "n_pathways": len(terms), "method": umap_kind, "seed": seed},
            [tid("pathway_umap_coords")],
        )
        fig_paths["umap"] = rec["png"]

        # 4. per-sample activity score distribution
        data = [activity.loc[s].to_numpy(dtype=float) for s in samples]
        fig, ax = plt.subplots(figsize=(max(5.2, min(12.5, 0.36 * len(samples) + 2.2)), 4.0))
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False)
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(colors.get(str(groups.get(samples[i], "all")), theme.categorical(0)))
            patch.set_alpha(0.45)
        ax.set_xticks(range(1, len(samples) + 1))
        ax.set_xticklabels(samples, rotation=90, fontsize=theme.type_scale("note"))
        ax.set_xlabel("Sample")
        ax.set_ylabel("Pathway activity score (normalized ssGSEA)")
        ax.set_title(f"Per-sample pathway activity score distribution (n={len(samples)} samples, {len(terms)} pathways)")
        caption = (
            f"每样本通路活性分布：每个箱体汇总该样本在 {len(terms)} 条通路上的 ssGSEA 归一化活性分数；"
            f"样本数 n={len(samples)}，分组为 {group_text}，箱体颜色对应分组；长表见 pathway_activity_long.tsv。"
        )
        how_to = (
            "横轴为样本，纵轴为跨通路的活性分数；箱体为四分位距、中线为中位数，须为 1.5 倍四分位距范围；"
            "样本间箱体位置/离散度异常提示批次或质量差异。"
        )
        rec = out.add_figure(
            plt, fig, "pathway_activity_distribution", "pathway_activity:distribution",
            "图：每样本通路活性分数分布箱线图", caption, how_to, method,
            {"n_samples": len(samples), "n_pathways": len(terms)},
            [tid("pathway_activity_long")],
        )
        fig_paths["distribution"] = rec["png"]

        # 5. pathway size vs activity variability
        if not size_variance.empty:
            x = pd.to_numeric(size_variance["n_genes_mapped"], errors="coerce")
            y = pd.to_numeric(size_variance["activity_sd"], errors="coerce")
            rho, rho_p, n_pts = _safe_corr(x, y, "spearman")
            fig, ax = plt.subplots(figsize=(6.0, 4.5))
            ax.scatter(x, y, s=28, color=theme.categorical(0), alpha=0.8, edgecolors="white", linewidths=0.4)
            sv_sorted = size_variance.assign(_sd=y).sort_values("_sd", ascending=False, kind="mergesort").head(5)
            for _, row in sv_sorted.iterrows():
                ax.annotate(_short_label(str(row["pathway"]), 24),
                            (float(row["n_genes_mapped"]), float(row["activity_sd"])),
                            xytext=(4, 2), textcoords="offset points", fontsize=theme.type_scale("annotation"),
                            color=theme.color("muted"))
            ax.set_xlabel("Number of mapped genes in pathway")
            ax.set_ylabel("Activity standard deviation across samples")
            ax.set_title(f"Pathway set size vs activity variability (n={len(size_variance)} pathways; Spearman rho={rho:.2f})")
            caption = (
                f"通路基因数与活性波动的关系：共 {len(size_variance)} 条通路，横轴为映射到表达矩阵的基因数，"
                f"纵轴为跨 {len(samples)} 个样本的活性分数标准差；Spearman rho={rho:.2f}（p={rho_p:.3g}，n={n_pts}）；"
                f"标准差最大的通路为 {sv_sorted.iloc[0]['pathway'] if len(sv_sorted) else 'NA'}"
                f"（SD={float(sv_sorted.iloc[0]['activity_sd']):.3f}，基因数={int(sv_sorted.iloc[0]['n_genes_mapped'])}）。"
            )
            how_to = (
                "每个点是一条通路；横轴越靠右表示映射基因越多，纵轴越高表示活性在样本间波动越大；"
                "标注为 SD 最高的前 5 条通路，用于检查活性分数是否被极少数通路垄断。"
            )
            rec = out.add_figure(
                plt, fig, "pathway_size_variability", "pathway_activity:size_variability",
                "图：通路基因数与活性变异散点图", caption, how_to, method,
                {"n_pathways": int(len(size_variance)), "spearman_rho": rho, "spearman_p": rho_p},
                [tid("pathway_size_variance")],
            )
            fig_paths["size_variability"] = rec["png"]

        # 6. pathway-pathway correlation heatmap
        if len(terms) > 1:
            corr = activity.corr(method="pearson").fillna(0.0)
            top_corr = list(variances.sort_values(ascending=False, kind="mergesort").index[:TOP_CORR])
            sub_corr = corr.loc[top_corr, top_corr]
            order = _cluster_order(sub_corr.to_numpy(dtype=float))
            reordered = sub_corr.iloc[order, order]
            fig, ax = plt.subplots(figsize=(max(6.2, min(13.0, 0.30 * len(top_corr) + 2.6)),
                                              max(5.0, min(12.5, 0.30 * len(top_corr) + 2.4))))
            im = ax.imshow(reordered.to_numpy(dtype=float), aspect="auto", cmap=theme.diverging_cmap(),
                           vmin=-1.0, vmax=1.0, interpolation="nearest")
            ax.set_xticks(np.arange(len(top_corr)))
            ax.set_xticklabels([_short_label(t, 28) for t in reordered.columns], rotation=90,
                               fontsize=theme.type_scale("note"))
            ax.set_yticks(np.arange(len(top_corr)))
            ax.set_yticklabels([_short_label(t, 32) for t in reordered.index], fontsize=theme.type_scale("note"))
            ax.set_xlabel("Pathway")
            ax.set_ylabel("Pathway")
            ax.set_title(f"Pathway-pathway activity correlation (top {len(top_corr)} variable pathways, Pearson r)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Pearson r")
            fig.subplots_adjust(left=0.28, right=0.92, top=0.90, bottom=0.30)
            vals = reordered.to_numpy(dtype=float)
            off = vals[~np.eye(vals.shape[0], dtype=bool)] if vals.shape[0] > 1 else np.array([])
            med_off = float(np.median(off)) if off.size else float("nan")
            caption = (
                f"通路间活性相关热图：在 {len(terms)} 条通路中取样本间方差最大的前 {len(top_corr)} 条，"
                f"计算跨 {len(samples)} 个样本的 Pearson 相关；非对角相关中位数 {med_off:.3f}，"
                f"范围 {float(np.min(off)) if off.size else float('nan'):.3f}–{float(np.max(off)) if off.size else float('nan'):.3f}；"
                f"行/列按平均连接聚类排序；完整相关矩阵见 pathway_correlation.tsv。"
            )
            how_to = (
                "行和列都是通路，颜色为 Pearson 相关系数（红=正相关、蓝=负相关、白=0）；"
                "对角线为 1；聚类块状结构表示通路活性模块。"
            )
            rec = out.add_figure(
                plt, fig, "pathway_correlation_heatmap", "pathway_activity:correlation_heatmap",
                "图：通路间活性相关热图", caption, how_to, method,
                {"n_pathways_total": len(terms), "n_pathways_displayed": len(top_corr),
                 "median_offdiag_r": med_off},
                [tid("pathway_correlation")],
            )
            fig_paths["correlation"] = rec["png"]

    # Per-contrast figures
    for contrast in contrasts:
        cid = contrast["id"]
        ref = contrast["reference"]
        tgt = contrast["target"]
        pair = f"{tgt} vs {ref}"
        sub = differential[differential["contrast_id"] == cid].copy() if not differential.empty else differential.copy()
        if sub.empty:
            continue
        n_paths = int(len(sub))
        n_sig = int(sub["significant_t"].sum()) if "significant_t" in sub else 0
        n_up = int(((sub["significant_t"]) & (pd.to_numeric(sub["mean_difference"], errors="coerce") > 0)).sum()) if "significant_t" in sub else 0
        n_down = int(((sub["significant_t"]) & (pd.to_numeric(sub["mean_difference"], errors="coerce") < 0)).sum()) if "significant_t" in sub else 0
        ref_samples = [s for s in samples if str(groups.get(s, "all")) == str(ref)]
        tgt_samples = [s for s in samples if str(groups.get(s, "all")) == str(tgt)]
        ref_color = colors.get(str(ref), theme.categorical(0))
        tgt_color = colors.get(str(tgt), theme.categorical(1))

        # 7. volcano
        x = pd.to_numeric(sub["mean_difference"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
        q = pd.to_numeric(sub["t_padj"], errors="coerce").fillna(1.0).clip(lower=1e-300).to_numpy(dtype=float)
        y = -np.log10(q)
        sig = sub["significant_t"].astype(bool).to_numpy()
        point_colors = [theme.up_color() if (s and v > 0) else (theme.down_color() if (s and v < 0) else theme.neutral_color())
                        for v, s in zip(x, sig)]
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        ax.scatter(x, y, s=[30 if s else 18 for s in sig], c=point_colors, alpha=0.85,
                   edgecolors="white", linewidths=0.4)
        ax.axvline(0.0, color=theme.color("muted"), linewidth=0.8)
        ax.axhline(-math.log10(max(alpha, 1e-300)), color=theme.color("muted"),
                   linewidth=0.9, linestyle="--")
        sub_sorted = sub.assign(_q=pd.to_numeric(sub["t_padj"], errors="coerce").fillna(1.0))
        sub_sorted = sub_sorted.sort_values(["_q", "pathway"], ascending=[True, True], kind="mergesort")
        for _, row in sub_sorted.head(5).iterrows():
            xi = float(row["mean_difference"]) if math.isfinite(float(row["mean_difference"])) else 0.0
            qi = float(row["t_padj"]) if math.isfinite(float(row["t_padj"])) else 1.0
            ax.annotate(_short_label(str(row["pathway"]), 26), (xi, -math.log10(max(qi, 1e-300))),
                        xytext=(4, 3), textcoords="offset points", fontsize=theme.type_scale("annotation"),
                        color=theme.color("ink"))
        ax.set_xlabel("Activity difference (target - reference)")
        ax.set_ylabel("-log10(BH-adjusted p)")
        ax.set_title(f"Pathway activity volcano - {cid}: {pair} (n={n_paths} pathways; q<{alpha:g}: {n_sig})")
        handles = [
            Patch(facecolor=theme.up_color(), label="Up (q<alpha)"),
            Patch(facecolor=theme.down_color(), label="Down (q<alpha)"),
            Patch(facecolor=theme.neutral_color(), label="Not significant"),
        ]
        ax.legend(handles=handles, frameon=False, fontsize=theme.type_scale("legend"), loc="upper right")
        top_row = sub_sorted.iloc[0]
        caption = (
            f"通路活性火山图（对比 {pair}，变量 {contrast['variable']}）：共 {n_paths} 条通路，"
            f"Welch t 检验 BH q<{alpha:g} 的显著通路 {n_sig} 条（上调 {n_up}、下调 {n_down}）；"
            f"最显著通路为 {top_row['pathway']}，活性差={float(top_row['mean_difference']):.3f}，"
            f"q={float(top_row['t_padj']):.3g}，Cohen's d={float(top_row['cohens_d']):.2f}；"
            f"虚线为 -log10(alpha) 与活性差 0。"
        )
        how_to = (
            "横轴为 Treated−Control 的平均活性差（正值表示目标组更高），纵轴为 -log10(BH 校正 p)；"
            "橙点为显著上调通路、蓝点为显著下调通路、灰点为不显著；点旁标注 q 值最小的前 5 条通路。"
        )
        rec = out.add_figure(
            plt, fig, f"volcano/{_safe_token(cid)}_{_safe_token(ref)}_{_safe_token(tgt)}",
            f"pathway_activity:volcano:{cid}",
            f"图：通路活性火山图（{pair}）", caption, how_to, method,
            {"contrast": cid, "reference": ref, "target": tgt, "n_pathways": n_paths,
             "n_significant_t": n_sig, "n_up": n_up, "n_down": n_down, "alpha": alpha},
            [tid("pathway_differential")],
        )
        fig_paths[f"volcano:{cid}"] = rec["png"]

        # 8. grouped mean bar plot for top pathways
        bar_data = sub.copy()
        bar_data["_abs"] = pd.to_numeric(bar_data["mean_difference"], errors="coerce").abs().fillna(0.0)
        bar_data = bar_data.sort_values(["_abs", "pathway"], ascending=[False, True], kind="mergesort").head(20)
        bar_data = bar_data.iloc[::-1].reset_index(drop=True)
        if len(bar_data):
            y_pos = np.arange(len(bar_data))
            ref_color = colors.get(str(ref), theme.categorical(0))
            tgt_color = colors.get(str(tgt), theme.categorical(1))
            fig, ax = plt.subplots(figsize=(7.8, max(3.6, 0.36 * len(bar_data) + 1.7)))
            ax.barh(y_pos + 0.18, pd.to_numeric(bar_data["mean_target"], errors="coerce").fillna(0.0),
                    height=0.34, color=tgt_color, label=f"{tgt} (n={len(tgt_samples)})")
            ax.barh(y_pos - 0.18, pd.to_numeric(bar_data["mean_reference"], errors="coerce").fillna(0.0),
                    height=0.34, color=ref_color, label=f"{ref} (n={len(ref_samples)})")
            ax.set_yticks(y_pos)
            ax.set_yticklabels([_short_label(str(p), 40) for p in bar_data["pathway"]],
                               fontsize=theme.type_scale("annotation"))
            ax.axvline(0.0, color=theme.color("muted"), linewidth=0.7)
            ax.set_xlabel("Mean pathway activity (normalized ssGSEA)")
            ax.set_ylabel("Pathway")
            ax.set_title(f"Group mean pathway activity - {cid}: {pair} (top {len(bar_data)} pathways by |difference|)")
            ax.legend(frameon=False, fontsize=theme.type_scale("legend"), loc="lower right")
            top_bar = bar_data.iloc[-1]
            caption = (
                f"分组均值条形图（对比 {pair}）：按 |活性差| 取前 {len(bar_data)} 条通路（共 {n_paths} 条），"
                f"每组样本数 {ref}=n{len(ref_samples)}、{tgt}=n{len(tgt_samples)}；"
                f"差异最大的通路为 {top_bar['pathway']}（{ref} 均值={float(top_bar['mean_reference']):.3f}，"
                f"{tgt} 均值={float(top_bar['mean_target']):.3f}，差={float(top_bar['mean_difference']):.3f}，"
                f"q={float(top_bar['t_padj']):.3g}）。"
            )
            how_to = (
                "每个通路对应两条横柱，分别代表参考组与目标组的平均 ssGSEA 活性分数；"
                "横轴为均值，柱长差反映活动差方向与幅度；组颜色与其它图一致。"
            )
            rec = out.add_figure(
                plt, fig, f"group_mean_bar/{_safe_token(cid)}",
                f"pathway_activity:group_mean_bar:{cid}",
                f"图：分组通路活性均值条形图（{pair}）", caption, how_to, method,
                {"contrast": cid, "n_pathways_total": n_paths, "top_n": len(bar_data),
                 "n_reference": len(ref_samples), "n_target": len(tgt_samples)},
                [tid("pathway_group_means")],
            )
            fig_paths[f"group_mean:{cid}"] = rec["png"]

        # 9. top pathway boxplots (one independent figure per pathway)
        top_rows = top_table[top_table["contrast_id"] == cid] if not top_table.empty else pd.DataFrame()
        contrast_index = contrasts.index(contrast)
        for _, row in top_rows.head(TOP_BOX).iterrows():
            term = str(row["pathway"])
            rank = int(row.get("rank", 0))
            vals_ref = activity.loc[ref_samples, term].to_numpy(dtype=float) if ref_samples else np.array([])
            vals_tgt = activity.loc[tgt_samples, term].to_numpy(dtype=float) if tgt_samples else np.array([])
            fig, ax = plt.subplots(figsize=(4.9, 3.9))
            groups_vals = [vals_ref, vals_tgt]
            bp = ax.boxplot(groups_vals, patch_artist=True, widths=0.5, showfliers=False,
                            positions=[1, 2])
            for i, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(ref_color if i == 0 else tgt_color)
                patch.set_alpha(0.42)
            rng = np.random.default_rng(seed + 97 * contrast_index + 13 * rank)
            for i, (vals, col) in enumerate(((vals_ref, ref_color), (vals_tgt, tgt_color))):
                if len(vals):
                    xpos = i + 1 + rng.uniform(-0.08, 0.08, size=len(vals))
                    ax.scatter(xpos, vals, s=20, color=col, alpha=0.85,
                               edgecolors="white", linewidths=0.4, zorder=3)
            ax.set_xticks([1, 2])
            ax.set_xticklabels([f"{ref}\n(n={len(vals_ref)})", f"{tgt}\n(n={len(vals_tgt)})"])
            ax.set_ylabel("Pathway activity (normalized ssGSEA)")
            q_val = float(row["t_padj"]) if math.isfinite(float(row["t_padj"])) else float("nan")
            d_val = float(row["cohens_d"]) if math.isfinite(float(row["cohens_d"])) else float("nan")
            ax.set_title(f"{_short_label(term, 34)}\n{pair}; q={q_val:.2g}, d={d_val:.2f}")
            caption = (
                f"通路活性箱线图（对比 {pair}，排名第 {rank}）：通路 {term}；"
                f"{ref} 均值={float(row['mean_reference']):.3f}（n={len(vals_ref)}），"
                f"{tgt} 均值={float(row['mean_target']):.3f}（n={len(vals_tgt)}），"
                f"活性差={float(row['mean_difference']):.3f}，Welch t p={float(row['t_pvalue']):.3g}，"
                f"BH q={q_val:.3g}，Wilcoxon p={float(row['wilcoxon_pvalue']):.3g}，Cohen's d={d_val:.2f}。"
            )
            how_to = (
                "每个点是一个样本（横向抖动避免重叠），箱体为四分位距、中线为中位数；"
                "左右分别是参考组与目标组，点/箱体颜色对应分组；标题给出 q 值与 Cohen's d。"
            )
            rec = out.add_figure(
                plt, fig, f"boxplots/{_safe_token(cid)}_{rank:02d}_{_safe_token(term, 50)}",
                f"pathway_activity:box:{cid}:{rank:02d}:{_safe_token(term, 60)}",
                f"图：通路活性箱线图（{pair}）{term}", caption, how_to, method,
                {"contrast": cid, "pathway": term, "rank": rank,
                 "mean_reference": float(row["mean_reference"]), "mean_target": float(row["mean_target"]),
                 "mean_difference": float(row["mean_difference"]), "t_padj": q_val,
                 "cohens_d": d_val, "n_reference": len(vals_ref), "n_target": len(vals_tgt)},
                [tid("pathway_differential")],
            )
            fig_paths[f"box:{cid}:{rank:02d}"] = rec["png"]

        # 10. consistency scatter (activity difference vs mean log2FC / GSEA NES)
        cons = consistency[consistency["contrast_id"] == cid] if not consistency.empty else pd.DataFrame()
        cons_sum = consistency_summary[consistency_summary["contrast_id"] == cid] if not consistency_summary.empty else pd.DataFrame()
        summary_row = cons_sum.iloc[0].to_dict() if len(cons_sum) else {}
        panels = []
        if not cons.empty:
            lfc_r = float(summary_row.get("activity_vs_log2fc_pearson_r", float("nan")))
            lfc_rho = float(summary_row.get("activity_vs_log2fc_spearman_rho", float("nan")))
            if int(summary_row.get("log2fc_n", 0) or 0) >= 3:
                panels.append(("Mean log2FC of pathway genes", "mean_log2fc", lfc_r, lfc_rho))
            nes_r = float(summary_row.get("activity_vs_nes_pearson_r", float("nan")))
            nes_rho = float(summary_row.get("activity_vs_nes_spearman_rho", float("nan")))
            if int(summary_row.get("gsea_n", 0) or 0) >= 3:
                panels.append(("GSEA NES (differential ranking)", "gsea_nes", nes_r, nes_rho))
            if not panels:
                panels.append(("Mean log2FC of pathway genes", "mean_log2fc", lfc_r, lfc_rho))
        if panels and not cons.empty:
            fig, axes = plt.subplots(1, len(panels), figsize=(5.8 * len(panels), 4.4), squeeze=False)
            for ax_idx, (xlabel, column, pr, sr) in enumerate(panels):
                ax = axes[0][ax_idx]
                xv = pd.to_numeric(cons[column], errors="coerce")
                yv = pd.to_numeric(cons["activity_difference"], errors="coerce")
                cc = [theme.up_color() if d > 0 else theme.down_color() for d in yv.fillna(0.0)]
                ax.scatter(xv, yv, s=24, c=cc, alpha=0.85, edgecolors="white", linewidths=0.4)
                ax.axhline(0.0, color=theme.color("muted"), linewidth=0.7)
                ax.axvline(0.0, color=theme.color("muted"), linewidth=0.7)
                ax.set_xlabel(xlabel)
                ax.set_ylabel("Activity difference (target - reference)")
                ax.set_title(f"Pathway activity vs {xlabel.split('(')[0].strip()} - {cid}")
                ax.text(0.03, 0.96, f"Pearson r={pr:.2f}\nSpearman rho={sr:.2f}",
                        transform=ax.transAxes, va="top", ha="left",
                        fontsize=theme.type_scale("annotation"), color=theme.color("ink"),
                        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white",
                              "edgecolor": theme.color("grid"), "alpha": 0.85})
            fig.suptitle(f"Pathway activity consistency with differential signal - {pair}", fontsize=theme.type_scale("title"))
            fig.subplots_adjust(left=0.10, right=0.97, top=0.84, bottom=0.16, wspace=0.28)
            caption = (
                f"通路活性与差异基因信号一致性散点图（对比 {pair}）：每条通路一点，纵轴为活性差，"
                f"横轴分别为通路基因平均 log2FC（n={int(summary_row.get('log2fc_n', 0) or 0)}，Pearson r={float(summary_row.get('activity_vs_log2fc_pearson_r', float('nan'))):.2f}）"
                f"与 GSEA NES（n={int(summary_row.get('gsea_n', 0) or 0)}，Pearson r={float(summary_row.get('activity_vs_nes_pearson_r', float('nan'))):.2f}）；"
                f"共 {len(cons)} 条通路，橙点为正活性差、蓝点为负；数值见 pathway_consistency.tsv 与 pathway_consistency_summary.tsv。"
            )
            how_to = (
                "每个点是一条通路；若点沿左上-右下对角分布，说明通路活性变化方向与基因水平差异信号一致（正相关）；"
                "散点离群点可能受通路大小或基因集来源影响。"
            )
            rec = out.add_figure(
                plt, fig, f"consistency/{_safe_token(cid)}", f"pathway_activity:consistency:{cid}",
                f"图：通路活性与差异基因信号一致性散点图（{pair}）", caption, how_to, method,
                {"contrast": cid, "n_pathways": int(len(cons)), "signal_used": summary_row.get("signal_used", ""),
                 "pearson_r": summary_row.get("pearson_r"), "spearman_rho": summary_row.get("spearman_rho")},
                [tid("pathway_consistency"), tid("pathway_consistency_summary")],
            )
            fig_paths[f"consistency:{cid}"] = rec["png"]

        # 11. core pathway gene-sample heatmap
        if not core_genes.empty:
            cg = core_genes[core_genes["contrast_id"] == cid].copy()
            if not cg.empty:
                term = str(cg.iloc[0]["pathway"])
                cg_sub = cg[cg["pathway"] == term].copy()
                cg_sub["_abs_lfc"] = pd.to_numeric(cg_sub["log2FoldChange"], errors="coerce").abs().fillna(0.0)
                cg_sub["_abs_diff"] = pd.to_numeric(cg_sub["mean_difference"], errors="coerce").abs().fillna(0.0)
                cg_sub = cg_sub.sort_values(["_abs_lfc", "_abs_diff", "gene_symbol"],
                                            ascending=[False, False, True], kind="mergesort")
                selected = [g for g in cg_sub["gene_symbol"].astype(str).tolist() if g in symbol_expr.index][:TOP_CORE_GENES]
                if selected:
                    ordered_samples = _sample_order(samples, groups, levels)
                    mat = symbol_expr.loc[selected, ordered_samples].to_numpy(dtype=float)
                    zmat = _zscore_rows(mat)
                    row_order = _cluster_order(zmat)
                    fig = _draw_groupbar_heatmap(
                        plt, zmat, ordered_samples, groups, levels, selected,
                        f"Core pathway genes - {_short_label(term, 40)} ({pair}, top {len(selected)} genes, row z-score)",
                        "Samples (grouped)", "Gene", "Row z-score", -2.5, 2.5, row_order,
                    )
                    top_info = sub_sorted.iloc[0]
                    caption = (
                        f"核心通路基因-样本热图（对比 {pair}）：取该对比差异最大的通路 {term}"
                        f"（活性差={float(top_info['mean_difference']):.3f}，q={float(top_info['t_padj']):.3g}），"
                        f"展示其映射基因中按 |log2FC| 排序的前 {len(selected)} 个（通路映射基因共 {len(mapped_by_term.get(term, []))} 个）；"
                        f"表达值来自 {result['matrix_label']} 并按基因 z 分数标准化，样本按分组排列；基因列表见 pathway_core_genes.tsv。"
                    )
                    how_to = (
                        "行是核心通路基因（按聚类排序），列是样本，顶部色条为分组；"
                        "颜色为该基因在各样本间的 z 分数，红高蓝低；基因行聚类可看出同通路内的共表达模块。"
                    )
                    rec = out.add_figure(
                        plt, fig, f"core_pathways/{_safe_token(cid)}_{_safe_token(term, 50)}",
                        f"pathway_activity:core_genes:{cid}:{_safe_token(term, 60)}",
                        f"图：核心通路基因-样本热图（{pair}）{term}", caption, how_to, method,
                        {"contrast": cid, "pathway": term, "n_genes_displayed": len(selected),
                         "n_genes_in_pathway": len(mapped_by_term.get(term, []))},
                        [tid("pathway_core_genes")],
                    )
                    fig_paths[f"core_genes:{cid}"] = rec["png"]

    # 12. cross-contrast comparison heatmap when >1 contrast
    if len(contrasts) > 1 and not differential.empty:
        pivot = differential.pivot_table(index="pathway", columns="contrast_id",
                                         values="mean_difference", aggfunc="first")
        if not pivot.empty:
            top_cross = pivot.abs().max(axis=1).sort_values(ascending=False, kind="mergesort").index[:30]
            cross = pivot.loc[top_cross]
            order = _cluster_order(cross.fillna(0.0).to_numpy(dtype=float))
            cross = cross.iloc[order]
            vmax = float(np.nanmax(np.abs(cross.to_numpy(dtype=float)))) if cross.size else 1.0
            vmax = vmax if vmax > 0 else 1.0
            fig, ax = plt.subplots(figsize=(max(5.6, 1.6 * len(contrasts) + 3.2),
                                              max(4.5, 0.28 * len(cross) + 2.2)))
            im = ax.imshow(cross.to_numpy(dtype=float), aspect="auto", cmap=theme.diverging_cmap(),
                           vmin=-vmax, vmax=vmax, interpolation="nearest")
            ax.set_xticks(np.arange(len(cross.columns)))
            ax.set_xticklabels([str(c) for c in cross.columns], rotation=30, ha="right",
                               fontsize=theme.type_scale("annotation"))
            ax.set_yticks(np.arange(len(cross.index)))
            ax.set_yticklabels([_short_label(str(t), 36) for t in cross.index],
                               fontsize=theme.type_scale("annotation"))
            ax.set_xlabel("Contrast")
            ax.set_ylabel("Pathway")
            ax.set_title(f"Cross-contrast pathway activity differences (top {len(cross)} pathways)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Activity difference (target - reference)")
            fig.subplots_adjust(left=0.28, right=0.92, top=0.88, bottom=0.20)
            strongest = cross.abs().stack()
            if len(strongest):
                top_pair = strongest.idxmax()
                top_val = float(cross.loc[top_pair[0], top_pair[1]])
            else:
                top_pair, top_val = ("NA", "NA"), float("nan")
            caption = (
                f"跨对比通路活性比较热图：共 {len(contrasts)} 个对比，展示 |活性差| 最大值前 {len(cross)} 条通路"
                f"（全部 {pivot.shape[0]} 条）；颜色为目标组减参考组的平均活性差；"
                f"绝对值最大的组合为 {top_pair[0]} / {top_pair[1]}（差={top_val:.3f}）；宽表见 pathway_cross_contrast.tsv。"
            )
            how_to = (
                "行是通路，列是对比（列名为对比 ID），颜色红表示目标组活性更高、蓝表示更低；"
                "同一行在不同列颜色方向不一致提示对比间效应不一致。"
            )
            rec = out.add_figure(
                plt, fig, "pathway_cross_contrast", "pathway_activity:cross_contrast",
                "图：跨对比通路活性差异热图", caption, how_to, method,
                {"n_contrasts": len(contrasts), "n_pathways_displayed": len(cross),
                 "n_pathways_total": int(pivot.shape[0])},
                [tid("pathway_cross_contrast"), tid("pathway_differential")],
            )
            fig_paths["cross_contrast"] = rec["png"]
    return fig_paths


# --------------------------------------------------------------------------- entry point
def _write_manifest(package: Path, manifest: dict) -> None:
    base_dir = Path(package) / BASE_REL
    base_dir.mkdir(parents=True, exist_ok=True)
    (base_dir / "manifest.json").write_text(
        json.dumps(_jsonable(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def run_pathway_activity(package: Path, ctx: dict) -> dict:
    """Run the pathway-activity family and write figures/tables under 9.Advanced/pathway_activity."""
    package = Path(package)
    base_dir = package / BASE_REL
    base_dir.mkdir(parents=True, exist_ok=True)
    out = _Output(package)
    seed = int(ctx.get("seed", 123) or 123)
    alpha = float(ctx.get("alpha", 0.05) or 0.05)
    lfc_threshold = float(ctx.get("lfc_threshold", 1.0) or 1.0)
    method = (
        "ssGSEA sample-wise rank-weighted enrichment with gseapy.ssgsea "
        "(sample_norm_method=rank, weight=0.25, normalized NES activity score; "
        "equivalent to GSVA::ssgseaParam(normalize=TRUE)); group comparison by "
        "two-sided Welch t-test and Wilcoxon rank-sum test with Benjamini-Hochberg FDR; "
        "effect size Cohen's d (pooled SD)."
    )

    result = compute_pathway_activity(ctx)
    activity: pd.DataFrame = result["activity"]
    raw: pd.DataFrame = result["raw"]
    annotation = pd.DataFrame(result["sets"], columns=["term", "collection", "n_genes_in_set", "mapped_genes", "n_genes_mapped"])
    annotation = annotation.rename(columns={"term": "pathway"})
    if not annotation.empty:
        annotation["mapped_genes"] = annotation["mapped_genes"].map(lambda g: ";".join(g) if isinstance(g, (list, tuple)) else str(g))
        annotation = annotation[["pathway", "collection", "n_genes_in_set", "n_genes_mapped", "mapped_genes"]]
    else:
        annotation = pd.DataFrame(columns=["pathway", "collection", "n_genes_in_set", "n_genes_mapped", "mapped_genes"])
    settings = {
        "matrix": result["matrix_label"], "seed": seed, "alpha": alpha,
        "lfc_threshold": lfc_threshold,
        "min_set_size_used": int(result["min_size_used"]), "max_set_size": MAX_SET_SIZE,
        "max_sets_per_collection": MAX_SETS_PER_COLLECTION, "top_heatmap": TOP_HEATMAP,
        "top_boxplots": TOP_BOX, "top_core_genes": TOP_CORE_GENES,
        "gene_sets_files": result["files_used"], "organism": ctx.get("organism"),
        "n_input_genes": int(result["n_input_genes"]), "n_symbol_genes": int(result["n_symbol_genes"]),
        "n_samples": int(result["n_samples"]),
    }
    if activity.empty or activity.shape[1] == 0:
        summary = {
            "headline": "通路活性：未生成 ssGSEA 评分（缺少可用基因集或表达矩阵）",
            "detail": ("未找到可用 GMT 基因集或表达矩阵为空/过小，无法计算 ssGSEA 通路活性；"
                       f"输入基因 {int(result['n_input_genes'])} 个，映射符号基因 {int(result['n_symbol_genes'])} 个，"
                       f"样本 {int(result['n_samples'])} 个；提示：{'; '.join(result.get('warnings', [])) or '无'}"),
            "value": 0.0, "figure": "", "note": "通路活性模块已优雅跳过；检查 ctx['gene_sets'] 与表达矩阵。",
            "n_figures": 0, "n_tables": 0,
            "method": method, "borrow": "gseapy.ssgsea (primary); scripts/references/pathway_activity_ref.R (GSVA reference)",
        }
        manifest = {
            "schema": "omicsflow.pathway_activity/1", "family": FAMILY,
            "figures": [], "tables": [], "summary": summary, "params": _jsonable(settings),
            "n_figures": 0, "n_tables": 0, "warnings": list(result.get("warnings", [])),
        }
        _write_manifest(package, manifest)
        return {"family": FAMILY, "figures": [], "tables": [], "summary": _jsonable(summary)}

    samples = list(activity.index)
    groups: pd.Series = result["groups"]
    terms = list(activity.columns)
    collection_by_term = {item["term"]: item["collection"] for item in result["sets"]}
    contrasts = _get_contrasts(ctx, groups)
    levels = sorted(set(groups.astype(str).tolist()))

    # ---------------- tables
    act_table = activity.copy()
    act_table.index.name = "sample"
    act_table = act_table.reset_index()
    out.add_table(act_table, "pathway_activity_matrix", "pathway_activity_matrix", "通路活性矩阵表",
                  f"样本×通路 ssGSEA 归一化活性分数矩阵（{len(samples)} 个样本 × {len(terms)} 条通路）；"
                  f"表达矩阵={result['matrix_label']}；方法 gseapy.ssgsea（rank+weight=0.25）。")

    long = activity.reset_index().rename(columns={activity.index.name or "index": "sample"})
    long = long.melt(id_vars="sample", var_name="pathway", value_name="activity")
    raw_long = raw.reset_index().rename(columns={raw.index.name or "index": "sample"})
    raw_long = raw_long.melt(id_vars="sample", var_name="pathway", value_name="raw_score")
    long = long.merge(raw_long, on=["sample", "pathway"], how="left")
    long["group"] = long["sample"].map(lambda s: str(groups.get(s, "all")))
    long["collection"] = long["pathway"].map(collection_by_term).fillna("")
    long = long[["sample", "group", "pathway", "collection", "activity", "raw_score"]]
    out.add_table(long, "pathway_activity_long", "pathway_activity_long", "通路活性长表",
                  f"逐样本×通路的长表（{len(long)} 行）：activity 为 NES 归一化 ssGSEA 活性分数，"
                  f"raw_score 为原始 ES；含样本分组与通路所属集合。")

    out.add_table(annotation, "pathway_annotation", "pathway_annotation", "通路注释表",
                  f"参与评分的 {len(annotation)} 条通路及其集合来源、原始基因数（n_genes_in_set）"
                  f"与映射到表达矩阵的基因数（n_genes_mapped）及基因列表。")

    pca_df, pc1_pct, pc2_pct = _pca_coordinates(activity, seed)
    pca_table = pca_df.copy()
    pca_table["group"] = pca_table["sample"].map(lambda s: str(groups.get(s, "all")))
    pca_table = pca_table[["sample", "group", "PC1", "PC2"]]
    pca_table["pc1_variance_pct"] = pc1_pct
    pca_table["pc2_variance_pct"] = pc2_pct
    out.add_table(pca_table, "pathway_pca_scores", "pathway_pca_scores", "通路活性 PCA 坐标表",
                  f"对 {len(terms)} 条通路活性标准化后做 PCA 的样本坐标（n={len(samples)}）；"
                  f"PC1 解释方差 {pc1_pct:.1f}%，PC2 解释方差 {pc2_pct:.1f}%。")

    umap_df, umap_kind = _umap_coordinates(activity, seed)
    umap_table = umap_df.copy()
    umap_table["group"] = umap_table["sample"].map(lambda s: str(groups.get(s, "all")))
    umap_table["embedding"] = umap_kind
    umap_table = umap_table[["sample", "group", "UMAP1", "UMAP2", "embedding"]]
    out.add_table(umap_table, "pathway_umap_coords", "pathway_umap_coords", "通路活性 UMAP/PCA 坐标表",
                  f"样本二维嵌入坐标（n={len(samples)}）；embedding={'umap（固定 seed）' if umap_kind == 'umap' else 'pca_fallback'}。")

    variances = activity.var(axis=0, ddof=1).fillna(0.0)
    size_table = pd.DataFrame({
        "pathway": terms,
        "collection": [collection_by_term.get(t, "") for t in terms],
        "n_genes_in_set": [int(annotation.set_index("pathway").at[t, "n_genes_in_set"]) if t in set(annotation["pathway"]) else 0 for t in terms],
        "n_genes_mapped": [int(annotation.set_index("pathway").at[t, "n_genes_mapped"]) if t in set(annotation["pathway"]) else 0 for t in terms],
        "activity_mean": [float(activity[t].mean()) for t in terms],
        "activity_sd": [float(variances.get(t, 0.0) ** 0.5) for t in terms],
        "activity_range": [float(activity[t].max() - activity[t].min()) for t in terms],
    })
    out.add_table(size_table, "pathway_size_variance", "pathway_size_variance", "通路大小与活性变异表",
                  f"{len(terms)} 条通路映射基因数、平均活性、跨 {len(samples)} 样本标准差与范围；"
                  f"标准差最大为 {size_table.sort_values('activity_sd', ascending=False, kind='mergesort').iloc[0]['pathway'] if len(size_table) else 'NA'}。")

    corr_matrix = activity.corr(method="pearson")
    corr_table = corr_matrix.copy()
    corr_table.index.name = "pathway"
    corr_table = corr_table.reset_index()
    out.add_table(corr_table, "pathway_correlation", "pathway_correlation", "通路间活性相关矩阵表",
                  f"{len(terms)}×{len(terms)} 通路活性 Pearson 相关矩阵（跨 {len(samples)} 个样本）；对角线为 1。")

    differential, group_means, up_table, down_table = _differential_tables(activity, groups, contrasts, result["sets"], alpha)
    if differential.empty:
        differential = pd.DataFrame(columns=[
            "contrast_id", "variable", "reference", "target", "pathway", "collection",
            "n_reference", "n_target", "mean_reference", "mean_target", "mean_difference",
            "t_statistic", "t_pvalue", "t_padj", "wilcoxon_pvalue", "wilcoxon_padj",
            "cohens_d", "direction", "significant_t", "significant_wilcox", "significant",
        ])
        group_means = pd.DataFrame(columns=[
            "contrast_id", "variable", "reference", "target", "pathway", "collection",
            "n_reference", "n_target", "mean_reference", "mean_target", "sd_reference",
            "sd_target", "mean_difference",
        ])
        up_table = differential.copy()
        down_table = differential.copy()
    out.add_table(group_means, "pathway_group_means", "pathway_group_means", "分组通路活性均值表",
                  f"各对比×通路的参考组/目标组均值、标准差与均值差（共 {len(group_means)} 行，对比数 {len(contrasts)}）。")
    out.add_table(differential, "pathway_differential", "pathway_differential", "通路的组间差异统计表",
                  f"每个对比×通路一行（共 {len(differential)} 行）：均值差、Welch t 统计量与 p、Wilcoxon p、"
                  f"BH q（t_padj/wilcoxon_padj）、Cohen's d 与显著性标记（alpha={alpha:g}）。")
    out.add_table(up_table, "pathway_upregulated", "pathway_upregulated", "上调通路列表",
                  f"BH q<{alpha:g} 且目标组活性更高的通路上调列表（共 {len(up_table)} 行，覆盖 {len(contrasts)} 个对比）。")
    out.add_table(down_table, "pathway_downregulated", "pathway_downregulated", "下调通路列表",
                  f"BH q<{alpha:g} 且目标组活性更低的通路下调列表（共 {len(down_table)} 行，覆盖 {len(contrasts)} 个对比）。")
    top_table = _top_table(differential, per_contrast=20)
    if top_table.empty:
        top_table = differential.copy()
        if not top_table.empty:
            top_table.insert(0, "rank", 0)
    out.add_table(top_table, "pathway_top", "pathway_top", "Top 通路表",
                  f"每个对比按 BH q 与 |活性差| 排序的前 20 条通路（共 {len(top_table)} 行，对比数 {len(contrasts)}）。")

    consistency, consistency_summary = _consistency_tables(ctx, package, activity, differential, result["sets"], contrasts)
    if consistency.empty:
        consistency = pd.DataFrame(columns=["contrast_id", "pathway", "collection", "activity_difference",
                                            "mean_log2fc", "n_diff_genes", "gsea_nes"])
    if consistency_summary.empty:
        consistency_summary = pd.DataFrame(columns=["contrast_id", "n_pathways", "signal_used", "signal_label",
                                                    "signal_source", "n_with_signal", "pearson_r", "pearson_pvalue",
                                                    "spearman_rho", "spearman_pvalue", "log2fc_n",
                                                    "activity_vs_log2fc_pearson_r", "activity_vs_log2fc_spearman_rho",
                                                    "gsea_n", "activity_vs_nes_pearson_r", "activity_vs_nes_spearman_rho"])
    out.add_table(consistency, "pathway_consistency", "pathway_consistency", "通路活性与差异信号一致性明细表",
                  f"对比×通路的活性差与基因水平信号（平均 log2FC 与可用的 GSEA NES）对应表（共 {len(consistency)} 行）。")
    out.add_table(consistency_summary, "pathway_consistency_summary", "pathway_consistency_summary",
                  "通路活性与差异信号一致性汇总表",
                  f"每个对比一行（共 {len(consistency_summary)} 行）：信号来源、样本通路数与 Pearson/Spearman 相关。")

    # core gene table: top pathway per contrast
    core_rows = []
    for contrast in contrasts:
        cid = contrast["id"]
        sub_top = top_table[top_table["contrast_id"] == cid] if not top_table.empty else pd.DataFrame()
        if sub_top.empty:
            continue
        term = str(sub_top.iloc[0]["pathway"])
        collection = collection_by_term.get(term, "")
        log2fc = _symbol_log2fc_map(ctx, cid)
        diff_table = (ctx.get("differential") or {}).get(cid)
        diff_padj = pd.Series(dtype=float)
        if isinstance(diff_table, pd.DataFrame) and "padj" in diff_table.columns:
            frame = diff_table.copy()
            gene_names = ctx.get("gene_names")
            id_to_symbol = {str(k): str(v) for k, v in gene_names.items()} if isinstance(gene_names, (pd.Series, dict)) else {}
            if "gene_name" in frame.columns:
                syms = frame["gene_name"].astype(str).str.strip()
                if "gene_id" in frame.columns:
                    fallback = frame["gene_id"].astype(str).map(lambda x: id_to_symbol.get(x, x))
                    syms = syms.where(~syms.isin(["", "nan", "None", "NA"]), fallback)
            elif "gene_id" in frame.columns:
                syms = frame["gene_id"].astype(str).map(lambda x: id_to_symbol.get(x, x))
            else:
                syms = pd.Series(frame.index.astype(str)).map(lambda x: id_to_symbol.get(x, x))
            work = pd.DataFrame({"symbol": np.asarray(syms), "padj": pd.to_numeric(frame["padj"], errors="coerce")}).dropna(subset=["symbol"])
            if not work.empty:
                diff_padj = work.groupby("symbol")["padj"].mean()
        mapped_by_term_map = {s["term"]: s["mapped_genes"] for s in result["sets"]}
        genes = set(mapped_by_term_map.get(term, []))
        ref_samples = [s for s in samples if str(groups.get(s, "all")) == str(contrast["reference"])]
        tgt_samples = [s for s in samples if str(groups.get(s, "all")) == str(contrast["target"])]
        for gene in sorted(genes):
            if gene not in result["symbol_expression"].index:
                continue
            vals_ref = result["symbol_expression"].loc[gene, ref_samples].to_numpy(dtype=float) if ref_samples else np.array([])
            vals_tgt = result["symbol_expression"].loc[gene, tgt_samples].to_numpy(dtype=float) if tgt_samples else np.array([])
            m_ref = float(np.mean(vals_ref)) if len(vals_ref) else float("nan")
            m_tgt = float(np.mean(vals_tgt)) if len(vals_tgt) else float("nan")
            core_rows.append({
                "contrast_id": cid, "pathway": term, "collection": collection, "gene_symbol": gene,
                "mean_reference": m_ref, "mean_target": m_tgt,
                "mean_difference": (m_tgt - m_ref) if math.isfinite(m_ref) and math.isfinite(m_tgt) else float("nan"),
                "log2FoldChange": float(log2fc[gene]) if gene in log2fc.index else float("nan"),
                "padj": float(diff_padj[gene]) if gene in diff_padj.index else float("nan"),
            })
    core_genes = pd.DataFrame(core_rows, columns=["contrast_id", "pathway", "collection", "gene_symbol",
                                                  "mean_reference", "mean_target", "mean_difference",
                                                  "log2FoldChange", "padj"])
    if not core_genes.empty:
        core_genes["_abs_lfc"] = pd.to_numeric(core_genes["log2FoldChange"], errors="coerce").abs().fillna(0.0)
        parts = []
        for cid, group_df in core_genes.groupby("contrast_id", sort=False):
            parts.append(group_df.sort_values(["_abs_lfc", "gene_symbol"], ascending=[False, True], kind="mergesort").drop(columns=["_abs_lfc"]))
        core_genes = pd.concat(parts, ignore_index=True)
    out.add_table(core_genes, "pathway_core_genes", "pathway_core_genes", "核心通路基因表",
                  f"每个对比最强通路（按 q/|活性差|）的基因级表达、均值差、log2FC 与 padj（共 {len(core_genes)} 行）。")

    if len(contrasts) > 1 and not differential.empty:
        pivot_rows = []
        pivot = differential.pivot_table(index=["pathway", "collection"], columns="contrast_id",
                                         values="mean_difference", aggfunc="first").reset_index()
        cross_table = pivot
    else:
        cross_table = differential[["pathway", "collection", "contrast_id", "mean_difference"]].pivot_table(
            index=["pathway", "collection"], columns="contrast_id", values="mean_difference", aggfunc="first").reset_index() if not differential.empty else pd.DataFrame(columns=["pathway", "collection"])
    out.add_table(cross_table, "pathway_cross_contrast", "pathway_cross_contrast", "跨对比通路活性差异宽表",
                  f"通路×对比的平均活性差宽表（{len(cross_table)} 行，{max(1, len(contrasts))} 个对比）；用于多对比横向比较。")

    # ---------------- figures
    with _plate() as plt:
        fig_paths = _build_figures(
            plt, out, result, ctx, package, contrasts, differential, group_means, top_table,
            consistency, consistency_summary, annotation, size_table, core_genes,
            pca_table, pc1_pct, pc2_pct, umap_table, umap_kind, alpha, seed, method, settings,
        )

    # ---------------- summary
    n_fig = len(out.figures)
    n_tab = len(out.tables)
    if not differential.empty and contrasts:
        # choose the contrast with the smallest top q (then most significant)
        cand_summary = []
        for contrast in contrasts:
            sub = differential[differential["contrast_id"] == contrast["id"]]
            if sub.empty:
                continue
            sub_sorted = sub.assign(_q=pd.to_numeric(sub["t_padj"], errors="coerce").fillna(1.0))
            sub_sorted = sub_sorted.sort_values(["_q", "pathway"], ascending=[True, True], kind="mergesort")
            top_row = sub_sorted.iloc[0]
            cand_summary.append((float(top_row["_q"]), contrast, sub, top_row))
        cand_summary.sort(key=lambda item: item[0])
        _, best_contrast, best_sub, best_top = cand_summary[0]
        cid = best_contrast["id"]
        tgt = best_contrast["target"]
        ref = best_contrast["reference"]
        n_sig = int(best_sub["significant_t"].sum())
        n_up = int(((best_sub["significant_t"]) & (pd.to_numeric(best_sub["mean_difference"], errors="coerce") > 0)).sum())
        n_down = int(((best_sub["significant_t"]) & (pd.to_numeric(best_sub["mean_difference"], errors="coerce") < 0)).sum())
        top_path = str(best_top["pathway"])
        top_diff = float(best_top["mean_difference"])
        top_q = float(best_top["t_padj"])
        top_d = float(best_top["cohens_d"]) if math.isfinite(float(best_top["cohens_d"])) else float("nan")
        if n_sig > 0:
            headline = f"通路活性：{n_sig} 条通路在 {tgt} 显著变化，最强为 {top_path}"
        else:
            headline = f"通路活性：{tgt} 中未检出 BH 显著变化通路，效应最强为 {top_path}"
        detail = (
            f"对比 {cid}（{tgt} vs {ref}，变量 {best_contrast['variable']}）：{len(best_sub)} 条通路可评分，"
            f"Welch t 检验 BH q<{alpha:g} 显著 {n_sig} 条（上调 {n_up}、下调 {n_down}）；"
            f"最强通路 {top_path} 活性差={top_diff:.3f}，q={top_q:.3g}，Cohen's d={top_d:.2f}；"
            f"共生成 {n_fig} 张图、{n_tab} 张表（9.Advanced/pathway_activity/）。"
        )
        value = abs(top_diff) if math.isfinite(top_diff) else 0.0
        summary_figure = fig_paths.get(f"box:{cid}:01") or fig_paths.get(f"volcano:{cid}") or fig_paths.get("heatmap", "")
    else:
        headline = f"通路活性：完成 {len(terms)} 条通路 × {len(samples)} 个样本的 ssGSEA 评分（无组间对比统计）"
        detail = (f"共 {len(terms)} 条通路、{len(samples)} 个样本；表达矩阵={result['matrix_label']}；"
                  f"无可用对比定义，仅输出活性矩阵与降维/相关图；共 {n_fig} 张图、{n_tab} 张表。")
        value = float(np.nanmax(np.abs(activity.to_numpy(dtype=float)))) if activity.size else 0.0
        summary_figure = fig_paths.get("heatmap", "")
    summary = {
        "headline": headline, "detail": detail, "value": _jsonable(value),
        "figure": summary_figure,
        "note": f"通路活性模块输出 {n_fig} 张图、{n_tab} 张表到 9.Advanced/pathway_activity/（manifest.json）。",
        "n_figures": n_fig, "n_tables": n_tab,
        "n_samples": int(len(samples)), "n_pathways": int(len(terms)),
        "collections": sorted({s["collection"] for s in result["sets"]}),
        "method": method,
        "warnings": list(result.get("warnings", [])),
    }
    try:
        import gseapy as _gseapy
        version = getattr(_gseapy, "__version__", "")
    except Exception:  # noqa: BLE001
        version = ""
    summary["borrow"] = (f"gseapy.ssgsea {version}（主实现，借用现成 ssGSEA）；独立 R 参考 "
                         f"scripts/references/pathway_activity_ref.R（GSVA::gsva ssgseaParam(normalize=TRUE)，缺失时 base R ssGSEA 公式）")
    manifest = {
        "schema": "omicsflow.pathway_activity/1", "family": FAMILY,
        "n_figures": n_fig, "n_tables": n_tab,
        "figures": out.figures, "tables": out.tables, "summary": summary,
        "params": _jsonable(settings),
        "gene_sets": {k: {"file": Path(v).name} for k, v in result["files_used"].items()},
        "warnings": list(result.get("warnings", [])),
    }
    _write_manifest(package, manifest)
    return {"family": FAMILY, "figures": out.figures, "tables": out.tables, "summary": _jsonable(summary)}
