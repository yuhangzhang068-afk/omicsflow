"""Immune infiltration downstream module for bulk RNA-seq delivery (Epic V2-B).

Marker-based relative immune-cell scoring (ssGSEA) of samples with curated public
literature marker panels.  This is deliberately **not** CIBERSORT: the restricted LM22
signature matrix is not shipped, CIBERSORT is disabled by default and not implemented,
and the resulting scores are relative enrichment scores, not absolute cell fractions.

Outputs land under ``<package>/9.Advanced/immune`` (``figures/``, ``tables/`` and
``manifest.json``).  Every figure is 300 dpi PNG + vector PDF sharing a stem, with
English in-canvas text, Chinese caption/how-to/method text and cleared PDF timestamps.
Deterministic and offline; insufficient input returns an empty skipped structure.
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
from scipy import stats

from . import theme

FAMILY = "immune"
LEVEL = "9.Advanced"
REL = Path(LEVEL) / "immune"
MANIFEST_NAME = "manifest.json"
MARKER_FILE = Path(__file__).resolve().parent / "datasets" / "immune_markers.json"
MIN_SAMPLES = 3
MIN_GENES = 20
MIN_PANEL_MARKERS = 2
SSGSEA_TAU = 0.25
ALPHA = 0.05
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}
_PDF_DATE = re.compile(rb"/(CreationDate|ModDate)\s*\([^)]*\)")


# --------------------------------------------------------------------------- helpers
def _empty(message: str) -> dict[str, Any]:
    return {
        "family": FAMILY,
        "status": "skipped",
        "figures": [],
        "tables": [],
        "summary": {},
        "skipped": True,
        "error": str(message),
    }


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
    return value


def _fmt(value: Any, digits: int = 3) -> str:
    try:
        num = float(value)
    except (TypeError, ValueError):
        return "NA"
    if math.isnan(num) or math.isinf(num):
        return "NA"
    return f"{num:.{digits}g}"


def _bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    mask = np.isfinite(p)
    if not mask.any():
        return out
    vals = p[mask]
    n = vals.size
    order = np.argsort(vals, kind="mergesort")
    ranked = vals[order] * n / np.arange(1, n + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty(n, dtype=float)
    adjusted[order] = np.clip(ranked, 0.0, 1.0)
    out[mask] = adjusted
    return out


def _sanitize_pdf(path: Path) -> None:
    try:
        data = path.read_bytes()
    except OSError:
        return
    if b"CreationDate" not in data and b"ModDate" not in data:
        return
    cleaned = _PDF_DATE.sub(lambda m: b" " * len(m.group(0)), data)
    if cleaned != data:
        try:
            path.write_bytes(cleaned)
        except OSError:
            pass


_RC_CACHE: dict | None = None


@contextmanager
def _plate():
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
    """Collects figure/table descriptors and writes files under the package root."""

    def __init__(self, package: Path):
        self.package = Path(package)
        self.out_dir = self.package / REL
        self.fig_dir = self.out_dir / "figures"
        self.tab_dir = self.out_dir / "tables"
        self.fig_dir.mkdir(parents=True, exist_ok=True)
        self.tab_dir.mkdir(parents=True, exist_ok=True)
        self.figures: list[dict[str, Any]] = []
        self.tables: list[dict[str, Any]] = []
        self._fig_ids: set[str] = set()
        self._tab_ids: set[str] = set()

    def figure(self, fid: str, fig, *, title: str, caption: str, how_to: str,
               method: str, params: dict | None = None) -> dict[str, Any]:
        if fid in self._fig_ids:
            raise ValueError(f"duplicate figure id: {fid}")
        self._fig_ids.add(fid)
        stem = self.fig_dir / fid
        png = stem.with_suffix(".png")
        pdf = stem.with_suffix(".pdf")
        dpi = int(theme.figure_spec()["dpi"])
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fig.tight_layout()
        except Exception:  # noqa: BLE001 - layout fallback never blocks output
            pass
        with _plate() as plt:
            fig.savefig(png, dpi=dpi, facecolor="white")
            fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
            plt.close(fig)
        _sanitize_pdf(pdf)
        entry = {
            "id": fid,
            "title": title,
            "caption": caption,
            "how_to": how_to,
            "png": png.relative_to(self.package).as_posix(),
            "pdf": pdf.relative_to(self.package).as_posix(),
            "method": method,
            "params": _jsonable(params or {}),
        }
        self.figures.append(entry)
        return entry

    def table(self, tid: str, frame: pd.DataFrame, *, title: str, caption: str,
              method: str, params: dict | None = None) -> dict[str, Any]:
        if tid in self._tab_ids:
            raise ValueError(f"duplicate table id: {tid}")
        if frame is None or len(frame) == 0:
            raise ValueError(f"empty table: {tid}")
        self._tab_ids.add(tid)
        out = self.tab_dir / f"{tid}.tsv"
        frame.to_csv(out, sep="\t", index=False)
        entry = {
            "id": tid,
            "path": out.relative_to(self.package).as_posix(),
            "title": title,
            "caption": caption,
            "rows": int(len(frame)),
            "columns": int(len(frame.columns)),
        }
        self.tables.append(entry)
        return entry


# --------------------------------------------------------------------------- inputs
def _load_panels() -> dict[str, Any]:
    return json.loads(MARKER_FILE.read_text(encoding="utf-8"))


def _prepare_expression(ctx: dict[str, Any]) -> tuple[pd.DataFrame | None, str]:
    expr = ctx.get("vst")
    if not isinstance(expr, pd.DataFrame) or expr.empty:
        expr = ctx.get("normalised")
    if not isinstance(expr, pd.DataFrame) or expr.empty:
        return None, "ctx 中缺少非空的 vst/normalised 表达矩阵，跳过免疫浸润分析。"
    frame = expr.copy()
    frame.index = frame.index.astype(str)
    frame.columns = [str(c) for c in frame.columns]
    frame = frame.apply(pd.to_numeric, errors="coerce")
    frame = frame.dropna(how="all")
    if frame.empty:
        return None, "表达矩阵没有可用的数值行，跳过免疫浸润分析。"
    frame = frame.dropna(axis=1, how="all")
    if frame.isna().any().any():
        row_means = frame.mean(axis=1, skipna=True)
        frame = frame.T.fillna(row_means).T
        frame = frame.fillna(0.0)
    if frame.shape[1] < MIN_SAMPLES:
        return None, f"样本数 {frame.shape[1]} < {MIN_SAMPLES}，样本不足，跳过免疫浸润分析。"
    if frame.shape[0] < MIN_GENES:
        return None, f"基因数 {frame.shape[0]} < {MIN_GENES}，基因不足，跳过免疫浸润分析。"
    return frame.astype(float), ""


def _package_symbol_map(ctx: dict[str, Any]) -> dict[str, str]:
    """Fallback Ensembl-id -> symbol map from read-only differential tables in ctx['out_dir']."""
    out_dir = ctx.get("out_dir")
    if not out_dir:
        return {}
    try:
        diff_dir = Path(out_dir) / "4.Differential" / "differential"
    except (TypeError, ValueError):
        return {}
    if not diff_dir.is_dir():
        return {}
    mapping: dict[str, str] = {}
    try:
        paths = sorted(diff_dir.glob("*.tsv"), key=lambda p: p.name)
    except OSError:
        return {}
    for path in paths:
        try:
            df = pd.read_csv(path, sep="\t", usecols=lambda c: str(c) in {"gene_id", "gene_name"})
        except Exception:  # noqa: BLE001 - optional fallback only
            continue
        if not {"gene_id", "gene_name"} <= set(df.columns):
            continue
        gid = df["gene_id"].astype(str)
        gname = df["gene_name"].astype(object)
        mask = gname.notna() & (gname.astype(str).str.strip() != "") & (gid != gname.astype(str))
        for g, s in zip(gid[mask].tolist(), gname[mask].astype(str).tolist()):
            if g not in mapping:
                mapping[g] = s.strip()
        if mapping:
            break
    return mapping


def _symbol_map(ctx: dict[str, Any], gene_ids: pd.Index) -> pd.Series:
    ids = pd.Index([str(g) for g in gene_ids])
    raw = ctx.get("gene_names")
    if isinstance(raw, pd.Series):
        series = raw.copy()
        series.index = series.index.astype(str)
        mapped = series.reindex(ids)
    elif isinstance(raw, dict):
        mapped = pd.Series(raw).reindex(ids)
    elif isinstance(raw, pd.DataFrame) and {"gene_id", "gene_name"} <= set(raw.columns):
        mapped = raw.drop_duplicates("gene_id").set_index("gene_id")["gene_name"].reindex(ids)
    else:
        mapped = pd.Series(index=ids, dtype=object)
    mapped = mapped.astype(object)
    bad = mapped.isna() | mapped.astype(str).str.strip().isin(["", "nan", "None", "NA"])
    fallback = pd.Series(ids, index=ids)
    mapped = mapped.where(~bad, fallback)
    mapped = mapped.astype(str).str.strip()
    mapped.index = ids
    # if gene_names carries only ids (no real symbols), try ctx['out_dir'] differential gene_name map
    real_symbols = (mapped != pd.Series(ids, index=ids)).mean() if len(ids) else 1.0
    if len(ids) and real_symbols < 0.05:
        extra = _package_symbol_map(ctx)
        if extra:
            mapped = mapped.where(mapped != pd.Series(ids, index=ids),
                                  pd.Series(extra).reindex(ids).fillna(mapped))
    return mapped


def _symbol_matrix(expr: pd.DataFrame, symbols: pd.Series) -> tuple[pd.DataFrame, dict[str, str], pd.Series]:
    """Deduplicate gene ids into a symbol-indexed matrix (highest mean |expr| wins)."""
    frame = expr.copy()
    symbols = symbols.reindex(frame.index).astype(str)
    frame["_symbol"] = symbols.to_numpy()
    frame["_key"] = frame["_symbol"].str.upper()
    frame["_absmean"] = expr.abs().mean(axis=1).to_numpy(dtype=float)
    frame["_order"] = np.arange(len(frame), dtype=int)
    frame = frame.sort_values(["_key", "_absmean", "_order"], ascending=[True, False, True],
                              kind="mergesort")
    frame = frame.drop_duplicates("_key", keep="first")
    out = frame.drop(columns=["_symbol", "_key", "_absmean", "_order"]).copy()
    out.index = pd.Index(frame["_symbol"].to_numpy(), name="gene_symbol")
    key_to_symbol = {str(k): str(s) for k, s in zip(frame["_key"].to_numpy(), frame["_symbol"].to_numpy())}
    return out, key_to_symbol, symbols


def _resolve_markers(markers: list[str], aliases: dict[str, list[str]],
                     key_to_symbol: dict[str, str]) -> tuple[list[tuple[str, str]], list[str]]:
    matched: list[tuple[str, str]] = []
    missing: list[str] = []
    for marker in markers:
        marker_txt = str(marker).strip()
        upper = marker_txt.upper()
        keys = [upper] + [str(a).upper() for a in (aliases.get(upper) or [])]
        hit = None
        for key in keys:
            if key in key_to_symbol:
                hit = key_to_symbol[key]
                break
        if hit is None:
            missing.append(marker_txt)
        else:
            matched.append((marker_txt, hit))
    return matched, missing


# --------------------------------------------------------------------------- scoring
def _ssgsea(expr: np.ndarray, sets: list[np.ndarray], tau: float = SSGSEA_TAU) -> np.ndarray:
    """Deterministic weighted-ECDF ssGSEA (samples x panels), GSVA-style rank weights.

    Matches scripts/references/immune_ref.R: average ranks scaled to 10000*r/N, genes
    ordered descending, hit weights |rank|^tau, ES = sum(p_hit - p_miss); no global rescale.
    """
    n_genes, n_samples = expr.shape
    if n_genes == 0 or n_samples == 0:
        return np.zeros((n_samples, len(sets)), dtype=float)
    ranks = stats.rankdata(expr, axis=0, method="average")
    scaled = 10000.0 * ranks / float(n_genes)
    out = np.zeros((n_samples, len(sets)), dtype=float)
    for s in range(n_samples):
        vals = scaled[:, s]
        order = np.argsort(-vals, kind="mergesort")
        sorted_vals = vals[order]
        weights_abs = np.abs(sorted_vals) ** tau
        pos_of_gene = np.empty(n_genes, dtype=int)
        pos_of_gene[order] = np.arange(n_genes)
        for k, idx in enumerate(sets):
            hit = np.zeros(n_genes, dtype=bool)
            hit[pos_of_gene[np.asarray(idx, dtype=int)]] = True
            hit_weights = np.where(hit, weights_abs, 0.0)
            total = float(hit_weights.sum())
            if total <= 0:
                hit_weights = hit.astype(float)
                total = float(hit_weights.sum())
            if total <= 0:
                out[s, k] = 0.0
                continue
            p_hit = np.cumsum(hit_weights) / total
            n_miss = int((~hit).sum())
            p_miss = np.cumsum(~hit) / float(max(n_miss, 1))
            out[s, k] = float(np.sum(p_hit - p_miss))
    return out


def _zscore_columns(frame: pd.DataFrame) -> pd.DataFrame:
    values = frame.to_numpy(dtype=float)
    mean = values.mean(axis=0)
    std = values.std(axis=0, ddof=1) if values.shape[0] > 1 else np.zeros_like(mean)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (values - mean) / std
    z[~np.isfinite(z)] = 0.0
    return pd.DataFrame(z, index=frame.index, columns=frame.columns)


def _preferred_levels(ctx: dict[str, Any], groups: pd.Series) -> list[str]:
    present = {str(v) for v in groups.dropna().tolist()}
    levels: list[str] = []
    for contrast in ctx.get("contrasts") or []:
        if not isinstance(contrast, dict):
            continue
        for key in ("reference", "target"):
            val = contrast.get(key)
            if val is not None and str(val) in present and str(val) not in levels:
                levels.append(str(val))
    design = ctx.get("design")
    if isinstance(design, dict):
        for val in design.get("levels") or []:
            if str(val) in present and str(val) not in levels:
                levels.append(str(val))
    for val in sorted(present):
        if val not in levels:
            levels.append(val)
    return levels or ["All"]


def _group_colors(levels: list[str]) -> dict[str, str]:
    return {lv: theme.categorical(i) for i, lv in enumerate(levels)}


def _groups_for_samples(ctx: dict[str, Any], samples: list[str]) -> tuple[pd.Series, str]:
    raw = ctx.get("groups")
    name = "group"
    if isinstance(raw, pd.Series):
        series = raw.copy()
        series.index = series.index.astype(str)
        if raw.name is not None and str(raw.name).strip():
            name = str(raw.name).strip()
        series = series.reindex(samples)
    elif isinstance(raw, dict):
        series = pd.Series(raw).reindex(samples)
    else:
        series = pd.Series(index=samples, dtype=object)
    if series.isna().all() or series.dropna().nunique() < 2:
        # fall back to samplesheet/observations group-like column (e.g. ctx groups collapsed to 'all')
        for frame_key in ("observations", "samplesheet"):
            frame = ctx.get(frame_key)
            if not isinstance(frame, pd.DataFrame) or frame.empty:
                continue
            sample_col = None
            for col in frame.columns:
                if str(col).strip().lower() in {"sample", "sample_id", "sampleid"}:
                    sample_col = col
                    break
            if sample_col is None:
                continue
            lookup = frame.copy()
            lookup[sample_col] = lookup[sample_col].astype(str)
            lookup = lookup.drop_duplicates(sample_col).set_index(sample_col)
            design = ctx.get("design")
            target = design.get("group_column") if isinstance(design, dict) else None
            candidates = [c for c in ([target] if target else []) + list(lookup.columns)
                          if c in lookup.columns]
            for col in candidates:
                vals = lookup[col].astype(str).reindex(samples)
                if vals.notna().any() and vals.dropna().nunique() >= 2:
                    return vals.fillna("All"), str(col)
    series = series.astype(object)
    series = series.where(series.notna(), "All").astype(str)
    series.name = name
    return series, name


def _wilcoxon_pair(x1: np.ndarray, x2: np.ndarray) -> tuple[float, float, float]:
    n1, n2 = len(x1), len(x2)
    if n1 < 2 or n2 < 2:
        return float("nan"), float("nan"), float("nan")
    res = stats.mannwhitneyu(x2, x1, alternative="two-sided", method="asymptotic",
                             use_continuity=False)
    u2 = float(res.statistic)
    r_rb = 2.0 * u2 / (n1 * n2) - 1.0
    return u2, float(res.pvalue), r_rb


def _spearman_matrix(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    values = frame.to_numpy(dtype=float)
    n = values.shape[0]
    k = values.shape[1]
    if n < 3:
        return np.zeros((k, k)), np.ones((k, k))
    ranks = stats.rankdata(values, axis=0, method="average")
    centered = ranks - ranks.mean(axis=0)
    norms = np.sqrt((centered ** 2).sum(axis=0))
    denom = np.outer(norms, norms)
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = (centered.T @ centered) / denom
    corr[~np.isfinite(corr)] = 0.0
    corr = np.clip(corr, -1.0, 1.0)
    p = _corr_pvalues(corr, n)
    return corr, p


def _corr_pvalues(rho: np.ndarray, n: int) -> np.ndarray:
    rho = np.asarray(rho, dtype=float)
    p = np.full(rho.shape, np.nan, dtype=float)
    if n <= 2:
        return p
    finite = np.isfinite(rho)
    clipped = np.clip(rho, -1.0 + 1e-15, 1.0 - 1e-15)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = clipped * np.sqrt((n - 2) / (1.0 - clipped ** 2))
    pv = 2.0 * stats.t.sf(np.abs(t), df=n - 2)
    pv = np.where(np.abs(rho) >= 1.0, 0.0, pv)
    p[finite] = pv[finite]
    return p


def _spearman_checkpoint(x: np.ndarray, y_matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = len(x)
    k = y_matrix.shape[1]
    if n < 3:
        return np.zeros(k), np.ones(k)
    rx = stats.rankdata(x, method="average")
    ry = stats.rankdata(y_matrix, axis=0, method="average")
    rx = rx - rx.mean()
    ry = ry - ry.mean(axis=0)
    denom = np.sqrt((rx ** 2).sum()) * np.sqrt((ry ** 2).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (rx @ ry) / denom
    rho[~np.isfinite(rho)] = 0.0
    rho = np.clip(rho, -1.0, 1.0)
    p = _corr_pvalues(rho, n)
    return rho, p


def _svd_pca(z: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deterministic PCA (full SVD, sign-stabilised)."""
    n_samples = z.shape[0]
    if z.size == 0:
        return np.zeros((n_samples, 0)), np.zeros((n_samples, 0)), np.zeros(0)
    centered = z - z.mean(axis=0, keepdims=True)
    n_features = z.shape[1]
    try:
        u, s, vt = np.linalg.svd(centered, full_matrices=False)
    except np.linalg.LinAlgError:
        return np.zeros((n_samples, 1)), np.zeros((n_features, 1)), np.zeros(1)
    for i in range(vt.shape[0]):
        j = int(np.argmax(np.abs(vt[i])))
        if vt[i, j] < 0:
            vt[i] = -vt[i]
            u[:, i] = -u[:, i]
    scores = u * s
    total = float((s ** 2).sum())
    variance = (s ** 2) / total if total > 0 else np.zeros_like(s)
    return scores, vt.T, variance


# --------------------------------------------------------------------------- main
def run_immune(package: Path, ctx: dict[str, Any]) -> dict[str, Any]:
    """Compute marker-based immune infiltration scores and figures/tables."""
    package = Path(package)
    expr, reason = _prepare_expression(ctx)
    if expr is None:
        return _empty(reason)
    try:
        panel_def = _load_panels()
    except Exception as exc:  # noqa: BLE001 - bundled marker file missing/corrupt
        return _empty(f"内置免疫 marker 面板读取失败：{exc}")
    samples = [str(c) for c in expr.columns]
    symbols_all = _symbol_map(ctx, expr.index)
    expr_sym, key_to_symbol, _ = _symbol_matrix(expr, symbols_all)
    if expr_sym.shape[0] < MIN_GENES:
        return _empty(f"去重后基因数 {expr_sym.shape[0]} < {MIN_GENES}，基因不足，跳过免疫浸润分析。")

    aliases = {str(k).upper(): [str(a) for a in v] for k, v in (panel_def.get("ortholog_aliases") or {}).items()}
    row_pos = {str(sym): i for i, sym in enumerate(expr_sym.index.astype(str))}

    panels: list[dict[str, Any]] = []
    coverage_rows: list[dict[str, Any]] = []
    gene_map_rows: list[dict[str, Any]] = []
    for panel in panel_def.get("panels", []):
        pid = str(panel.get("id"))
        label = str(panel.get("label") or pid)
        markers = [str(m) for m in panel.get("markers", [])]
        matched, missing = _resolve_markers(markers, aliases, key_to_symbol)
        for marker in markers:
            hit = next((sym for m, sym in matched if m == marker), None)
            gene_map_rows.append({
                "cell_type": pid,
                "cell_type_label": label,
                "marker": marker,
                "matched_symbol": hit or "none",
                "matched": bool(hit),
            })
        coverage_rows.append({
            "cell_type": pid,
            "cell_type_label": label,
            "n_markers": len(markers),
            "n_matched": len(matched),
            "coverage": round(len(matched) / len(markers), 4) if markers else 0.0,
            "matched_markers": ";".join(m for m, _ in matched) or "none",
            "missing_markers": ";".join(missing) or "none",
            "source": str(panel.get("source", "")),
            "license": str(panel.get("license", "")),
        })
        if len(matched) >= MIN_PANEL_MARKERS:
            panel_syms = sorted({sym for _, sym in matched})
            panels.append({
                "id": pid,
                "label": label,
                "genes": panel_syms,
                "idx": np.asarray([row_pos[s] for s in panel_syms if s in row_pos], dtype=int),
                "markers_matched": len(matched),
                "markers_total": len(markers),
            })
    if not panels:
        return _empty("表达矩阵中未匹配到足够的免疫细胞 marker（每个面板至少 2 个），跳过免疫浸润分析。")

    # ---- scores ---------------------------------------------------------
    expr_mat = expr_sym.to_numpy(dtype=float)
    ssgsea_mat = _ssgsea(expr_mat, [p["idx"] for p in panels], tau=SSGSEA_TAU)
    cell_ids = [p["id"] for p in panels]
    cell_labels = {p["id"]: p["label"] for p in panels}
    raw_df = pd.DataFrame(ssgsea_mat, index=samples, columns=cell_ids)
    z_df = _zscore_columns(raw_df)
    overall = z_df.mean(axis=1)
    groups, group_var = _groups_for_samples(ctx, samples)
    levels = _preferred_levels(ctx, groups)
    colors = _group_colors(levels)

    z_table = z_df.copy()
    raw_table = raw_df.copy()

    # ---- group comparisons ---------------------------------------------
    pair_rows: list[dict[str, Any]] = []
    comparisons: list[tuple[str, str]] = []
    for i in range(len(levels)):
        for j in range(i + 1, len(levels)):
            g1, g2 = levels[i], levels[j]
            n1 = int((groups.values == g1).sum())
            n2 = int((groups.values == g2).sum())
            if n1 >= 2 and n2 >= 2:
                comparisons.append((g1, g2))
    for pid in cell_ids:
        scores = raw_df[pid].to_numpy(dtype=float)
        if not comparisons:
            pair_rows.append({
                "cell_type": pid, "cell_type_label": cell_labels[pid],
                "comparison": "NA", "group1": "", "group2": "",
                "n1": int((groups.values == levels[0]).sum()), "n2": 0,
                "mean_group1": float(np.nanmean(scores[groups.values == levels[0]])) if (groups.values == levels[0]).any() else float("nan"),
                "mean_group2": float("nan"), "median_group1": float("nan"), "median_group2": float("nan"),
                "delta_mean": float("nan"), "rank_biserial": float("nan"),
                "u_statistic": float("nan"), "p_value": float("nan"), "padj": float("nan"),
                "direction": "na",
            })
            continue
        for g1, g2 in comparisons:
            x1 = scores[groups.values == g1]
            x2 = scores[groups.values == g2]
            u2, pval, r_rb = _wilcoxon_pair(x1, x2)
            delta = float(np.mean(x2) - np.mean(x1))
            pair_rows.append({
                "cell_type": pid, "cell_type_label": cell_labels[pid],
                "comparison": f"{g2}_vs_{g1}", "group1": g1, "group2": g2,
                "n1": int(len(x1)), "n2": int(len(x2)),
                "mean_group1": float(np.mean(x1)), "mean_group2": float(np.mean(x2)),
                "median_group1": float(np.median(x1)), "median_group2": float(np.median(x2)),
                "delta_mean": delta, "rank_biserial": r_rb,
                "u_statistic": u2, "p_value": pval, "padj": float("nan"),
                "direction": "ns",
            })
    diff_df = pd.DataFrame(pair_rows)
    if len(diff_df):
        finite_mask = diff_df["p_value"].notna()
        diff_df.loc[finite_mask, "padj"] = _bh_adjust(diff_df.loc[finite_mask, "p_value"].to_numpy(dtype=float))
        sig = (diff_df["padj"] < ALPHA) & diff_df["delta_mean"].notna()
        diff_df["direction"] = np.where(
            sig & (diff_df["delta_mean"] > 0), f"higher_in_target",
            np.where(sig & (diff_df["delta_mean"] < 0), "lower_in_target", "ns"),
        )

    # overall immune score group association (MW pairwise + Kruskal-Wallis)
    assoc_rows: list[dict[str, Any]] = []
    overall_values = overall.to_numpy(dtype=float)
    for g1, g2 in comparisons:
        x1 = overall_values[groups.values == g1]
        x2 = overall_values[groups.values == g2]
        u2, pval, r_rb = _wilcoxon_pair(x1, x2)
        delta = float(np.mean(x2) - np.mean(x1))
        assoc_rows.append({
            "score": "Overall_immune_score", "test": "mann_whitney",
            "comparison": f"{g2}_vs_{g1}", "group1": g1, "group2": g2,
            "n1": int(len(x1)), "n2": int(len(x2)),
            "mean_group1": float(np.mean(x1)), "mean_group2": float(np.mean(x2)),
            "median_group1": float(np.median(x1)), "median_group2": float(np.median(x2)),
            "delta_mean": delta, "rank_biserial": r_rb, "statistic": u2,
            "p_value": pval, "padj": float("nan"), "direction": "ns",
        })
    present_levels = [lv for lv in levels if (groups.values == lv).any()]
    kw_stat, kw_p, kw_k = float("nan"), float("nan"), len(present_levels)
    if len(present_levels) >= 2:
        samples_per_group = [overall_values[groups.values == lv] for lv in present_levels]
        if all(len(v) >= 1 for v in samples_per_group):
            try:
                kw = stats.kruskal(*samples_per_group)
                kw_stat, kw_p = float(kw.statistic), float(kw.pvalue)
            except Exception:  # noqa: BLE001
                kw_stat, kw_p = float("nan"), float("nan")
    for row in assoc_rows:
        row["kruskal_statistic"] = kw_stat
        row["kruskal_p_value"] = kw_p
        row["kruskal_n_groups"] = kw_k
    if assoc_rows:
        assoc_df = pd.DataFrame(assoc_rows)
        if assoc_df["p_value"].notna().any():
            assoc_df.loc[:, "padj"] = _bh_adjust(assoc_df["p_value"].to_numpy(dtype=float))
        sig_mw = assoc_df["padj"] < ALPHA
        assoc_df.loc[sig_mw & (assoc_df["delta_mean"] > 0), "direction"] = "higher_in_target"
        assoc_df.loc[sig_mw & (assoc_df["delta_mean"] < 0), "direction"] = "lower_in_target"
    else:
        assoc_df = pd.DataFrame([{
            "score": "Overall_immune_score", "test": "mann_whitney", "comparison": "NA",
            "group1": levels[0], "group2": "", "n1": int(len(samples)), "n2": 0,
            "mean_group1": float(np.mean(overall_values)), "mean_group2": float("nan"),
            "median_group1": float(np.median(overall_values)), "median_group2": float("nan"),
            "delta_mean": float("nan"), "rank_biserial": float("nan"),
            "statistic": float("nan"), "p_value": float("nan"), "padj": float("nan"),
            "direction": "na", "kruskal_statistic": kw_stat, "kruskal_p_value": kw_p,
            "kruskal_n_groups": kw_k,
        }])

    # cell-type correlation matrix
    corr_mat, corr_p = _spearman_matrix(raw_df)
    corr_rows: list[dict[str, Any]] = []
    off_pairs = [(i, j) for i in range(len(cell_ids)) for j in range(len(cell_ids)) if i < j]
    pvals_off = [corr_p[i, j] for i, j in off_pairs]
    padj_off = _bh_adjust(np.asarray(pvals_off, dtype=float)) if pvals_off else np.asarray([])
    padj_lookup = {(i, j): (float(padj_off[k]) if np.isfinite(padj_off[k]) else float("nan"))
                   for k, (i, j) in enumerate(off_pairs)}
    for i, a in enumerate(cell_ids):
        for j, b in enumerate(cell_ids):
            key = (min(i, j), max(i, j))
            corr_rows.append({
                "cell_type_a": a, "cell_type_b": b,
                "rho": float(corr_mat[i, j]), "p_value": float(corr_p[i, j]),
                "padj": 0.0 if i == j else padj_lookup.get(key, float("nan")),
            })
    corr_df = pd.DataFrame(corr_rows)

    # ---- checkpoints ----------------------------------------------------
    cp_def = panel_def.get("checkpoints") or {}
    cp_markers = [str(m) for m in cp_def.get("markers", [])]
    cp_aliases = {str(k).upper(): [str(a) for a in v] for k, v in (cp_def.get("aliases") or {}).items()}
    cp_matched, cp_missing = _resolve_markers(cp_markers, cp_aliases, key_to_symbol)
    cp_lookup = {m: sym for m, sym in cp_matched}
    cp_expr_rows: list[dict[str, Any]] = []
    for marker in cp_markers:
        sym = cp_lookup.get(marker)
        if sym is not None and sym in expr_sym.index:
            vals = expr_sym.loc[sym].to_numpy(dtype=float)
            cp_expr_rows.append({
                "checkpoint": marker,
                "matched_symbol": sym,
                "matched": True,
                "mean_expression": float(np.mean(vals)),
                "sd_expression": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                "min_expression": float(np.min(vals)),
                "max_expression": float(np.max(vals)),
                "n_samples": int(len(vals)),
            })
        else:
            cp_expr_rows.append({
                "checkpoint": marker, "matched_symbol": "", "matched": False,
                "mean_expression": float("nan"), "sd_expression": float("nan"),
                "min_expression": float("nan"), "max_expression": float("nan"),
                "n_samples": 0,
            })
    cp_expr_df = pd.DataFrame(cp_expr_rows)

    score_cols = cell_ids + ["Overall_immune_score"]
    scores_for_corr = pd.concat([z_df, overall.rename("Overall_immune_score")], axis=1)
    cp_corr_rows: list[dict[str, Any]] = []
    cp_rho_matrix: list[list[float]] = []
    cp_labels_matched: list[str] = []
    for row in cp_expr_df.itertuples(index=False):
        if not row.matched:
            continue
        sym = str(row.matched_symbol)
        x = expr_sym.loc[sym].to_numpy(dtype=float)
        y_mat = scores_for_corr.to_numpy(dtype=float)
        rho_vals, p_vals = _spearman_checkpoint(x, y_mat)
        thresholds = []
        for k, score_col in enumerate(score_cols):
            thresholds.append({
                "checkpoint": row.checkpoint, "gene_symbol": sym, "score": score_col,
                "rho": float(rho_vals[k]), "p_value": float(p_vals[k]),
                "padj": float("nan"), "n_samples": int(len(x)),
                "direction": "positive" if rho_vals[k] > 0 else "negative" if rho_vals[k] < 0 else "zero",
            })
        cp_corr_rows.extend(thresholds)
        cp_rho_matrix.append([float(v) for v in rho_vals])
        cp_labels_matched.append(str(row.checkpoint))
    if cp_corr_rows:
        cp_corr_df = pd.DataFrame(cp_corr_rows)
        cp_corr_df["padj"] = _bh_adjust(cp_corr_df["p_value"].to_numpy(dtype=float))
        cp_corr_df["significant"] = cp_corr_df["padj"] < ALPHA
    else:
        cp_corr_df = pd.DataFrame([{
            "checkpoint": m, "gene_symbol": "", "score": sc, "rho": float("nan"),
            "p_value": float("nan"), "padj": float("nan"), "n_samples": 0,
            "direction": "na", "significant": False,
        } for m in cp_markers for sc in score_cols]) if cp_markers else pd.DataFrame([{
            "checkpoint": "none", "gene_symbol": "", "score": "Overall_immune_score",
            "rho": float("nan"), "p_value": float("nan"), "padj": float("nan"),
            "n_samples": 0, "direction": "na", "significant": False,
        }])

    # ---- composition ----------------------------------------------------
    z_vals = z_df.to_numpy(dtype=float)
    with np.errstate(over="ignore"):
        exp_z = np.exp(z_vals - z_vals.max(axis=1, keepdims=True))
    comp_vals = exp_z / exp_z.sum(axis=1, keepdims=True) if exp_z.sum(axis=1, keepdims=True).min() > 0 else np.full_like(exp_z, 1.0 / max(len(cell_ids), 1))
    comp_df = pd.DataFrame(comp_vals, index=samples, columns=cell_ids)

    # ---- PCA ------------------------------------------------------------
    scores_pca, loadings_pca, variance_pca = _svd_pca(z_vals)
    n_comp = variance_pca.shape[0] if variance_pca.ndim else 0

    # ---- group summaries ------------------------------------------------
    group_summary_rows: list[dict[str, Any]] = []
    top_by_group: dict[str, str] = {}
    for lv in present_levels:
        mask = groups.values == lv
        if not mask.any():
            continue
        means = {pid: float(z_df[pid].to_numpy()[mask].mean()) for pid in cell_ids}
        ordered = sorted(cell_ids, key=lambda pid: (-means[pid], pid))
        top_by_group[lv] = ordered[0]
        for rank, pid in enumerate(ordered, start=1):
            vals = z_df[pid].to_numpy()[mask]
            group_summary_rows.append({
                "group": lv, "rank": rank, "cell_type": pid,
                "cell_type_label": cell_labels[pid],
                "mean_zscore": means[pid],
                "sd_zscore": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                "n": int(mask.sum()),
            })
    group_summary_df = pd.DataFrame(group_summary_rows) if group_summary_rows else pd.DataFrame([{
        "group": "All", "rank": 1, "cell_type": cell_ids[0],
        "cell_type_label": cell_labels[cell_ids[0]], "mean_zscore": 0.0,
        "sd_zscore": 0.0, "n": int(len(samples)),
    }])

    coverage_df = pd.DataFrame(coverage_rows)
    gene_map_df = pd.DataFrame(gene_map_rows)
    mean_coverage = float((coverage_df["n_matched"] / coverage_df["n_markers"]).mean())

    # ====================================================================
    # registry, tables, figures
    # ====================================================================
    out_dir = package / REL
    if out_dir.exists():
        shutil.rmtree(out_dir)
    registry = _Registry(package)

    method_zh = (
        "内置公开文献免疫细胞 marker 面板；对每样本按基因表达秩计算 ssGSEA 富集分数"
        f"（秩权重 tau={SSGSEA_TAU}，无全局缩放），再按细胞类型跨样本 z 标准化；"
        "组间比较用 Mann-Whitney U（渐近法，无连续性校正），多重检验用 Benjamini-Hochberg FDR。"
        "本方法是基于 marker 的相对评分，不是 CIBERSORT 绝对比例，CIBERSORT 默认关闭且未实现。"
    )
    limitation_zh = (
        "基于 marker 的相对富集评分依赖面板基因与表达背景，不能解释为绝对细胞比例；"
        "未使用 CIBERSORT/LM22；小样本时组间检验与相关性估计不稳定。"
    )

    # T01 raw ssGSEA
    t1 = pd.concat([pd.DataFrame({"sample": samples, "group": groups.to_numpy()}), raw_table.reset_index(drop=True)], axis=1)
    registry.table(
        "T01_immune_scores_ssgsea", t1,
        title="Immune cell ssGSEA scores per sample",
        caption=(f"每个样本 {len(cell_ids)} 类免疫细胞的 marker 面板 ssGSEA 相对富集分数（{t1.shape[0]} 个样本）；"
                 f"组变量为 {group_var}。"),
        method=method_zh,
        params={"tau": SSGSEA_TAU, "normalize": False},
    )
    # T02 z-scores
    t2 = pd.concat([pd.DataFrame({"sample": samples, "group": groups.to_numpy()}), z_df.reset_index(drop=True)], axis=1)
    registry.table(
        "T02_immune_scores_zscore", t2,
        title="Immune cell z-scored ssGSEA scores per sample",
        caption=(f"免疫细胞 ssGSEA 分数按细胞类型跨样本 z 标准化后的矩阵（{t2.shape[0]} 个样本 × {len(cell_ids)} 类细胞），"
                 "用于跨细胞类型比较与热图展示。"),
        method="每个细胞类型跨样本 z-score（样本标准差 ddof=1；零方差置 0）。",
        params={"ddof": 1},
    )
    # T03 coverage
    registry.table(
        "T03_marker_panel_coverage", coverage_df,
        title="Immune marker panel coverage",
        caption=(f"{len(coverage_df)} 个免疫细胞 marker 面板的匹配覆盖情况，平均覆盖率为 {mean_coverage:.1%}；"
                 "面板来源与许可逐项列于 source/license 列。"),
        method="按基因符号大小写不敏感匹配（含少量人/鼠直系同源别名）；每个面板至少 2 个 marker 匹配才纳入评分。",
        params={"min_panel_markers": MIN_PANEL_MARKERS},
    )
    # T04 marker map
    registry.table(
        "T04_marker_gene_map", gene_map_df,
        title="Immune marker to gene symbol map",
        caption=f"marker 面板中每个 marker 在输入表达矩阵中的匹配结果，共 {int(gene_map_df['matched'].sum())}/{len(gene_map_df)} 个匹配。",
        method="基因符号大写归一化后与表达矩阵符号（去重保留平均绝对表达最高者）匹配。",
    )
    # T05 group difference
    registry.table(
        "T05_group_difference", diff_df,
        title="Immune cell score differences between groups",
        caption=(f"各免疫细胞 ssGSEA 原始分数的组间 Mann-Whitney U 比较（{len(diff_df)} 行，比较列 {len(comparisons) or 0} 个配对），"
                 f"FDR<{ALPHA} 的显著行数为 {int((diff_df['padj'] < ALPHA).sum()) if 'padj' in diff_df else 0}。"),
        method="Mann-Whitney U 渐近检验（无连续性校正，含 ties 校正）；效应量为秩二列相关 rank_biserial，BH 校正。",
        params={"alpha": ALPHA},
    )
    # T06 overall score association
    registry.table(
        "T06_immune_score_group_association", assoc_df,
        title="Overall immune score association with groups",
        caption=(f"总体免疫评分（各细胞类型 z 分数均值）与分组 {group_var} 的关联：逐行给出两两 Mann-Whitney 检验，"
                 "并在 kruskal_* 列给出跨组 Kruskal-Wallis 检验。"),
        method="整体评分 = 各细胞类型 z-score 的样本均值；两两比较用 Mann-Whitney U 检验并按 BH 校正，"
               "跨多组 Kruskal-Wallis 统计量置于 kruskal_* 列。",
        params={"alpha": ALPHA},
    )
    # T07 cell type correlation
    registry.table(
        "T07_celltype_correlation", corr_df,
        title="Correlation matrix of immune cell scores",
        caption=f"{len(cell_ids)} 类免疫细胞 ssGSEA 分数两两 Spearman 相关系数（{len(corr_df)} 对含对角），右上/非对角 FDR 校正。",
        method="Spearman 相关（秩平均 ties 处理），t 近似 p 值，非对角 BH 校正。",
    )
    # T08 checkpoint expression
    registry.table(
        "T08_checkpoint_expression", cp_expr_df,
        title="Immune checkpoint gene expression",
        caption=(f"免疫检查点面板 {len(cp_markers)} 个基因中有 {len(cp_matched)} 个在表达矩阵匹配，"
                 "表中给出匹配基因的样本均值、标准差与范围。"),
        method="检查点基因按符号大小写不敏感匹配；表达取输入 vst/normalised 矩阵原始尺度。",
    )
    # T09 checkpoint correlation
    registry.table(
        "T09_checkpoint_immune_correlation", cp_corr_df,
        title="Checkpoint expression vs immune score correlation",
        caption=(f"免疫检查点基因表达与各免疫细胞 z 分数及总体免疫评分的 Spearman 相关性（{len(cp_corr_df)} 行），"
                 f"显著行数（FDR<{ALPHA}）为 {int(cp_corr_df['significant'].sum()) if 'significant' in cp_corr_df else 0}。"),
        method="Spearman 相关（t 近似 p 值），BH 校正；相关基于样本内表达与评分。",
        params={"alpha": ALPHA},
    )
    # T10 composition
    t10 = pd.concat([pd.DataFrame({"sample": samples, "group": groups.to_numpy()}), comp_df.reset_index(drop=True)], axis=1)
    registry.table(
        "T10_estimated_composition", t10,
        title="Estimated relative immune composition",
        caption=(f"由 ssGSEA z 分数按样本做 softmax 得到的相对组成估计（{len(samples)} 个样本，每行和为 1）；"
                 "仅为相对示意，不是 CIBERSORT 绝对细胞比例。"),
        method="p_ij = exp(z_ij - max_k z_ik) / sum_k exp(z_ik - max_k z_ik)，即按样本的 softmax。",
    )
    # T11 PCA variance
    t11 = pd.DataFrame({
        "component": [f"PC{i + 1}" for i in range(n_comp)],
        "variance_explained": [float(v) for v in variance_pca],
        "cumulative_variance": [float(v) for v in np.cumsum(variance_pca)],
    }) if n_comp else pd.DataFrame([{"component": "PC1", "variance_explained": 0.0, "cumulative_variance": 0.0}])
    registry.table(
        "T11_pca_variance", t11,
        title="PCA variance explained for immune scores",
        caption=f"免疫细胞 z 分数矩阵 PCA 各主成分的方差解释比例（共 {len(t11)} 个成分）。",
        method="对样本 × 细胞类型 z 分数矩阵做中心化全 SVD（确定性符号固定）。",
    )
    # T12 PCA loadings
    load_rows = []
    for i, pid in enumerate(cell_ids):
        row = {"cell_type": pid, "cell_type_label": cell_labels[pid]}
        for k in range(n_comp):
            row[f"PC{k + 1}"] = float(loadings_pca[i, k])
        load_rows.append(row)
    load_df = pd.DataFrame(load_rows)
    registry.table(
        "T12_pca_loadings", load_df,
        title="PCA loadings for immune cell types",
        caption=f"各免疫细胞类型在主成分上的载荷（{len(load_df)} 类细胞 × {n_comp} 个主成分）。",
        method="SVD 载荷矩阵 V（列已做符号稳定：最大绝对载荷为正）。",
    )
    # T13 group summary
    registry.table(
        "T13_group_celltype_ranking", group_summary_df,
        title="Immune cell type ranking within groups",
        caption=(f"各分组内免疫细胞平均 z 分数的排序（组：{', '.join(present_levels)}）；"
                 "每组的首位细胞类型为 " + ", ".join(f"{g}={c}" for g, c in top_by_group.items()) + "。"),
        method="按组计算每个细胞类型 z-score 均值并降序排列；用于描述相对富集而非绝对比例。",
    )

    # ---- figures --------------------------------------------------------
    # F01 heatmap (samples x cell types z-score with group strip)
    with _plate() as plt:
        fig = plt.figure(figsize=(max(7.2, 3.6 + 0.45 * len(cell_ids)), max(4.2, 1.2 + 0.28 * len(samples))))
        gs = fig.add_gridspec(1, 4, width_ratios=[0.035, 1.0, 0.045, 0.14], wspace=0.05)
        ax_strip = fig.add_subplot(gs[0, 0])
        ax = fig.add_subplot(gs[0, 1])
        cax = fig.add_subplot(gs[0, 2])
        ax_leg = fig.add_subplot(gs[0, 3])
        ax_leg.axis("off")
        group_idx = np.asarray([[levels.index(g) if g in levels else 0] for g in groups], dtype=float)
        group_cmap = theme.categorical_listed_cmap()
        ax_strip.imshow(group_idx, aspect="auto", cmap=group_cmap, vmin=0, vmax=max(len(levels) - 1, 1),
                        interpolation="nearest")
        ax_strip.set_xticks([])
        ax_strip.set_yticks([])
        for spine in ax_strip.spines.values():
            spine.set_visible(False)
        im = ax.imshow(z_df.to_numpy(dtype=float), aspect="auto", cmap=theme.diverging_cmap(),
                       vmin=-2.0, vmax=2.0, interpolation="nearest")
        ax.set_xticks(range(len(cell_ids)))
        ax.set_xticklabels([cell_labels[c] for c in cell_ids], rotation=45, ha="right")
        ax.set_yticks(range(len(samples)))
        ax.set_yticklabels(samples, fontsize=max(6.0, theme.type_scale("tick") - 1.5))
        ax.set_xlabel("Immune cell type")
        ax.set_ylabel("Sample")
        ax.set_title("Immune cell ssGSEA z-scores per sample")
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label("z-score")
        handles = [plt.Line2D([0], [0], marker="s", linestyle="", markersize=7, color=colors[lv], label=str(lv))
                   for lv in levels]
        ax_leg.legend(handles=handles, title=group_var, loc="upper left", frameon=False,
                      fontsize=theme.type_scale("annotation"), title_fontsize=theme.type_scale("annotation"))
        f1 = registry.figure(
            "F01_immune_score_heatmap", fig,
            title="Immune cell score heatmap",
            caption=(f"样本 × {len(cell_ids)} 类免疫细胞的 ssGSEA z 分数热图（{len(samples)} 个样本，左侧色条为 {group_var} 分组）；"
                     f"面板平均 marker 覆盖率 {mean_coverage:.1%}。"),
            how_to="颜色越偏红表示该样本相对其他样本在该细胞类型上 marker 富集更高；左侧色条区分分组。",
            method=method_zh,
            params={"n_samples": len(samples), "n_cell_types": len(cell_ids), "cluster": False},
        )

    # F02 boxplots by group (all cell types)
    ncols = min(4, max(1, len(cell_ids)))
    nrows = int(math.ceil(len(cell_ids) / ncols))
    with _plate() as plt:
        fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 2.5, nrows * 2.1), squeeze=False)
        rng = np.random.default_rng(int(ctx.get("seed", 123) or 123))
        for idx, pid in enumerate(cell_ids):
            ax = axes[idx // ncols][idx % ncols]
            data = [raw_df.loc[groups.values == lv, pid].to_numpy(dtype=float) for lv in present_levels]
            positions = np.arange(1, len(present_levels) + 1)
            bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                            showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.0})
            for patch, lv in zip(bp["boxes"], present_levels):
                patch.set_facecolor(colors.get(lv, theme.color("neutral")))
                patch.set_alpha(0.55)
                patch.set_edgecolor(theme.color("spine"))
            for pos, vals, lv in zip(positions, data, present_levels):
                jitter = rng.uniform(-0.18, 0.18, size=len(vals))
                ax.scatter(np.full(len(vals), pos) + jitter, vals, s=theme.marker("point") * 0.55,
                           color=colors.get(lv, theme.color("neutral")), alpha=0.85,
                           edgecolors=theme.color("background"), linewidths=0.3, zorder=3)
            ax.set_xticks(positions)
            ax.set_xticklabels(present_levels, rotation=20, ha="right")
            ax.set_title(cell_labels[pid], fontsize=theme.type_scale("subtitle"))
            ax.grid(axis="y", visible=True)
            if idx % ncols == 0:
                ax.set_ylabel("ssGSEA score")
        for idx in range(len(cell_ids), nrows * ncols):
            axes[idx // ncols][idx % ncols].axis("off")
        fig.suptitle("Immune cell scores by group", fontsize=theme.type_scale("title"))
        f2 = registry.figure(
            "F02_immune_boxplot_by_group", fig,
            title="Immune cell scores by group",
            caption=(f"{len(cell_ids)} 类免疫细胞的 ssGSEA 原始分数按 {group_var} 分组的箱线图"
                     f"（{', '.join(f'{lv}: n={int((groups.values == lv).sum())}' for lv in present_levels)}），散点为样本。"),
            how_to="每个子图对应一类免疫细胞；箱体为中位数与四分位距，点按分组着色；组间差异显著性见 T05 表。",
            method=method_zh,
            params={"group_var": group_var, "groups": present_levels},
        )

    # F03 cell type correlation heatmap
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(4.8, 0.55 * len(cell_ids) + 2.2), max(4.2, 0.5 * len(cell_ids) + 1.8)))
        im = ax.imshow(corr_mat, cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, interpolation="nearest")
        ax.set_xticks(range(len(cell_ids)))
        ax.set_xticklabels([cell_labels[c] for c in cell_ids], rotation=45, ha="right")
        ax.set_yticks(range(len(cell_ids)))
        ax.set_yticklabels([cell_labels[c] for c in cell_ids])
        if len(cell_ids) <= 14:
            for i in range(len(cell_ids)):
                for j in range(len(cell_ids)):
                    val = corr_mat[i, j]
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                            fontsize=theme.type_scale("annotation") - 1.5,
                            color="white" if abs(val) > 0.6 else theme.color("ink"))
        ax.set_title("Correlation between immune cell scores")
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("Spearman rho")
        f3 = registry.figure(
            "F03_celltype_correlation_heatmap", fig,
            title="Immune cell score correlation heatmap",
            caption=f"各免疫细胞类型 ssGSEA 分数之间的 Spearman 相关矩阵（{len(cell_ids)} × {len(cell_ids)}）。",
            how_to="红色为正相关、蓝色为负相关；数值为 Spearman rho，可用于识别共富集/互斥的免疫细胞群。",
            method="Spearman 相关（各样本细胞类型分数秩相关，t 近似 p 值）。",
            params={"n_samples": len(samples), "n_cell_types": len(cell_ids)},
        )

    # F04 PCA scatter
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.2, 5.0))
        if scores_pca.shape[1] >= 2:
            px, py = scores_pca[:, 0], scores_pca[:, 1]
            xlab = f"PC1 ({variance_pca[0] * 100:.1f}%)"
            ylab = f"PC2 ({variance_pca[1] * 100:.1f}%)"
        elif scores_pca.shape[1] == 1:
            px, py = scores_pca[:, 0], np.zeros(len(samples))
            xlab = f"PC1 ({variance_pca[0] * 100:.1f}%)"
            ylab = "PC2 (0%)"
        else:
            px, py = np.zeros(len(samples)), np.zeros(len(samples))
            xlab, ylab = "PC1", "PC2"
        for lv in present_levels:
            mask = groups.values == lv
            ax.scatter(px[mask], py[mask], s=theme.marker("point_large"), color=colors.get(lv, theme.color("neutral")),
                       edgecolors=theme.color("background"), linewidths=0.5, label=lv, alpha=0.9)
        ax.axhline(0, color=theme.color("grid"), linewidth=theme.line_width("grid"), zorder=0)
        ax.axvline(0, color=theme.color("grid"), linewidth=theme.line_width("grid"), zorder=0)
        ax.set_xlabel(xlab)
        ax.set_ylabel(ylab)
        ax.set_title("PCA of immune cell scores")
        ax.legend(title=group_var, loc="best")
        f4 = registry.figure(
            "F04_immune_pca", fig,
            title="PCA of immune cell scores",
            caption=(f"基于 {len(cell_ids)} 类免疫细胞 z 分数的 PCA 投影（{len(samples)} 个样本，按 {group_var} 着色）；"
                     f"PC1 解释 {variance_pca[0] * 100:.1f}% 方差。" if n_comp else "PCA 不可用。"),
            how_to="点越靠近表示免疫评分谱越相似；颜色区分分组，观察组间是否分离。",
            method="样本 × 细胞类型 z 分数矩阵中心化后全 SVD（确定性符号固定）。",
            params={"n_components": int(n_comp)},
        )

    # F05 PCA loadings
    with _plate() as plt:
        n_show = min(2, max(1, n_comp))
        fig, axes = plt.subplots(1, n_show, figsize=(max(5.0, 5.2 * n_show * 0.75), max(3.8, 0.32 * len(cell_ids) + 1.2)),
                                 squeeze=False)
        y_pos = np.arange(len(cell_ids))
        for k in range(n_show):
            ax = axes[0][k]
            load_vals = loadings_pca[:, k] if k < loadings_pca.shape[1] else np.zeros(len(cell_ids))
            colors_bar = [theme.up_color() if v >= 0 else theme.down_color() for v in load_vals]
            ax.barh(y_pos, load_vals, color=colors_bar, height=0.65)
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("axis"))
            ax.set_yticks(y_pos)
            ax.set_yticklabels([cell_labels[c] for c in cell_ids])
            ax.invert_yaxis()
            var = variance_pca[k] if k < len(variance_pca) else 0.0
            ax.set_xlabel("Loading")
            ax.set_title(f"PC{k + 1} loadings ({var * 100:.1f}%)")
            ax.grid(axis="x", visible=True)
        fig.suptitle("Immune cell PCA loadings", fontsize=theme.type_scale("title"))
        f5 = registry.figure(
            "F05_immune_pca_loadings", fig,
            title="Immune PCA loadings",
            caption=f"各免疫细胞类型在 PC1/PC2 上的载荷（{len(cell_ids)} 类细胞），用于解释 PCA 分离的细胞学来源。",
            how_to="正向载荷（朱红）表示该细胞类型评分随主成分升高而升高，负向（蓝）相反。",
            method="SVD 载荷矩阵 V，符号已稳定（最大绝对载荷为正）。",
            params={"components_shown": n_show},
        )

    # F06 group effect dotplot
    if comparisons and len(diff_df):
        sig_diff = diff_df[diff_df["comparison"].notna()].copy()
        with _plate() as plt:
            comps = [f"{g2}_vs_{g1}" for g1, g2 in comparisons]
            fig, ax = plt.subplots(figsize=(max(5.6, 0.42 * len(cell_ids) + 2.6), max(4.0, 0.38 * len(comps) + 1.4)))
            y_base = np.arange(len(cell_ids))
            offsets = np.linspace(-0.28, 0.28, len(comps)) if len(comps) > 1 else np.array([0.0])
            for ci, comp in enumerate(comps):
                sub = sig_diff[sig_diff["comparison"] == comp].set_index("cell_type")
                vals = [float(sub.loc[pid, "delta_mean"]) if pid in sub.index else float("nan") for pid in cell_ids]
                padj_vals = [float(sub.loc[pid, "padj"]) if pid in sub.index else float("nan") for pid in cell_ids]
                col = theme.categorical(ci)
                ax.scatter(vals, y_base + offsets[ci], s=[max(14.0, min(110.0, -10.0 * math.log10(max(p, 1e-300)) * 1.5))
                                                         if np.isfinite(p) else 14.0 for p in padj_vals],
                           color=col, alpha=0.9, edgecolors=theme.color("background"), linewidths=0.4, label=comp, zorder=3)
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("axis"), linestyle="--")
            ax.set_yticks(y_base)
            ax.set_yticklabels([cell_labels[c] for c in cell_ids])
            ax.invert_yaxis()
            ax.set_xlabel("Difference in mean ssGSEA score (group 2 - group 1)")
            ax.set_title("Group differences in immune cell scores")
            ax.legend(title="Comparison", loc="best", fontsize=theme.type_scale("annotation"))
            ax.grid(axis="x", visible=True)
            f6 = registry.figure(
                "F06_group_effect_dotplot", fig,
                title="Immune group difference effect plot",
                caption=(f"各免疫细胞类型在 {len(comps)} 个组间比较中的平均 ssGSEA 分数差（组 2 - 组 1），"
                         f"点大小反映 -log10(FDR)；FDR<{ALPHA} 的行数为 {int((sig_diff['padj'] < ALPHA).sum())}。"),
                how_to="点位于 0 右侧表示目标组评分更高；点越大显著性越强；具体统计量见 T05。",
                method="Mann-Whitney U 检验 + BH FDR；横轴为原始 ssGSEA 分数均值差。",
                params={"alpha": ALPHA, "comparisons": comps},
            )

    # F07 marker coverage bar
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.4, max(3.6, 0.36 * len(coverage_df) + 1.2)))
        cov_sorted = coverage_df.sort_values(["coverage", "cell_type"], ascending=[True, True], kind="mergesort")
        y = np.arange(len(cov_sorted))
        ax.barh(y, cov_sorted["coverage"].to_numpy(dtype=float), color=theme.categorical(2), height=0.65)
        for yi, (_, rec) in enumerate(cov_sorted.iterrows()):
            ax.text(float(rec["coverage"]) + 0.015, yi, f"{int(rec['n_matched'])}/{int(rec['n_markers'])}",
                    va="center", fontsize=theme.type_scale("annotation"), color=theme.color("ink"))
        ax.set_yticks(y)
        ax.set_yticklabels(cov_sorted["cell_type_label"].tolist())
        ax.set_xlim(0, 1.12)
        ax.set_xlabel("Matched marker fraction")
        ax.set_title("Immune marker panel coverage")
        ax.axvline(mean_coverage, color=theme.color("muted"), linestyle="--", linewidth=theme.line_width("threshold"))
        ax.grid(axis="x", visible=True)
        f7 = registry.figure(
            "F07_marker_coverage_bar", fig,
            title="Immune marker coverage",
            caption=(f"各免疫细胞 marker 面板在输入表达矩阵中的匹配比例（平均 {mean_coverage:.1%}），"
                     f"虚线与均值一致；缺失 marker 见 T03。"),
            how_to="条形长度表示匹配到的 marker 比例，数字为匹配数/面板总数；覆盖率低的面板评分应谨慎解读。",
            method="基因符号大小写不敏感匹配（含直系同源别名）；面板至少 2 个 marker 匹配纳入评分。",
            params={"mean_coverage": mean_coverage},
        )

    # F08 checkpoint correlation heatmap
    if cp_corr_rows and cp_labels_matched:
        cp_mat = np.asarray(cp_rho_matrix, dtype=float)
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(max(6.0, 0.52 * len(score_cols) + 2.4),
                                             max(3.6, 0.42 * len(cp_labels_matched) + 1.6)))
            im = ax.imshow(cp_mat, cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, aspect="auto",
                           interpolation="nearest")
            ax.set_xticks(range(len(score_cols)))
            ax.set_xticklabels([cell_labels.get(s, "Overall immune score") for s in score_cols],
                               rotation=45, ha="right")
            ax.set_yticks(range(len(cp_labels_matched)))
            ax.set_yticklabels(cp_labels_matched)
            if cp_mat.size <= 300:
                for i in range(cp_mat.shape[0]):
                    for j in range(cp_mat.shape[1]):
                        val = cp_mat[i, j]
                        ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                                fontsize=theme.type_scale("annotation") - 2.0,
                                color="white" if abs(val) > 0.6 else theme.color("ink"))
            ax.set_title("Checkpoint expression vs immune scores")
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label("Spearman rho")
            f8 = registry.figure(
                "F08_checkpoint_correlation_heatmap", fig,
                title="Immune checkpoint correlation heatmap",
                caption=(f"{len(cp_labels_matched)} 个匹配的免疫检查点基因表达与 {len(score_cols)} 个免疫评分"
                         f"（含总体免疫评分）的 Spearman 相关系数热图（{len(samples)} 个样本）。"),
                how_to="红色表示检查点表达与对应免疫评分正相关，蓝色为负相关；显著性见 T09（FDR 校正）。",
                method="Spearman 相关（t 近似 p 值）+ BH FDR；表达式与 ssGSEA z 分数相关。",
                params={"n_checkpoints": len(cp_labels_matched), "n_scores": len(score_cols)},
            )

    # F09 checkpoint expression by group
    if cp_labels_matched:
        show_cp = cp_labels_matched[:6]
        ncols_cp = min(3, len(show_cp))
        nrows_cp = int(math.ceil(len(show_cp) / ncols_cp))
        with _plate() as plt:
            fig, axes = plt.subplots(nrows_cp, ncols_cp, figsize=(ncols_cp * 2.5, nrows_cp * 2.2), squeeze=False)
            rng = np.random.default_rng(int(ctx.get("seed", 123) or 123) + 1)
            for idx, marker in enumerate(show_cp):
                ax = axes[idx // ncols_cp][idx % ncols_cp]
                sym = cp_lookup[marker]
                vals_all = expr_sym.loc[sym].to_numpy(dtype=float)
                data = [vals_all[groups.values == lv] for lv in present_levels]
                positions = np.arange(1, len(present_levels) + 1)
                bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                                showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.0})
                for patch, lv in zip(bp["boxes"], present_levels):
                    patch.set_facecolor(colors.get(lv, theme.color("neutral")))
                    patch.set_alpha(0.55)
                    patch.set_edgecolor(theme.color("spine"))
                for pos, vals, lv in zip(positions, data, present_levels):
                    jitter = rng.uniform(-0.18, 0.18, size=len(vals))
                    ax.scatter(np.full(len(vals), pos) + jitter, vals, s=theme.marker("point") * 0.55,
                               color=colors.get(lv, theme.color("neutral")), alpha=0.85,
                               edgecolors=theme.color("background"), linewidths=0.3, zorder=3)
                ax.set_xticks(positions)
                ax.set_xticklabels(present_levels, rotation=20, ha="right")
                ax.set_title(marker, fontsize=theme.type_scale("subtitle"))
                ax.grid(axis="y", visible=True)
                if idx % ncols_cp == 0:
                    ax.set_ylabel("Expression")
            for idx in range(len(show_cp), nrows_cp * ncols_cp):
                axes[idx // ncols_cp][idx % ncols_cp].axis("off")
            fig.suptitle("Immune checkpoint expression by group", fontsize=theme.type_scale("title"))
            f9 = registry.figure(
                "F09_checkpoint_expression_by_group", fig,
                title="Immune checkpoint expression by group",
                caption=(f"{len(show_cp)} 个免疫检查点基因表达按 {group_var} 分组的箱线图"
                         f"（{', '.join(f'{lv}: n={int((groups.values == lv).sum())}' for lv in present_levels)}）。"),
                how_to="每个子图为一个检查点基因；散点为样本，箱体展示中位数与四分位距。",
                method=method_zh,
                params={"checkpoints_shown": show_cp, "group_var": group_var},
            )

    # F10 composition stacked bar
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(6.8, 0.55 * len(samples) + 2.8), 4.6))
        x = np.arange(len(samples))
        bottom = np.zeros(len(samples))
        palette = theme.categorical_palette()
        for k, pid in enumerate(cell_ids):
            vals = comp_df[pid].to_numpy(dtype=float)
            ax.bar(x, vals, bottom=bottom, width=0.78, color=palette[k % len(palette)],
                   edgecolor=theme.color("background"), linewidth=0.3, label=cell_labels[pid])
            bottom += vals
        ax.set_xticks(x)
        ax.set_xticklabels(samples, rotation=45, ha="right")
        ax.set_ylabel("Estimated relative composition")
        ax.set_xlabel("Sample")
        ax.set_ylim(0, 1.0)
        ax.set_title("Estimated relative immune composition")
        ax.legend(title="Cell type", loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False,
                  fontsize=theme.type_scale("annotation"))
        f10 = registry.figure(
            "F10_composition_stacked_bar", fig,
            title="Estimated immune composition",
            caption=(f"按样本 softmax 归一化的免疫细胞相对组成堆叠图（{len(samples)} 个样本 × {len(cell_ids)} 类细胞）；"
                     "为相对估计，不是 CIBERSORT 绝对比例。"),
            how_to="每个柱子为一个样本，色块高度表示该细胞类型在该样本内的相对占比；物理解释需谨慎。",
            method="以 ssGSEA z 分数做样本内 softmax 并归一化；仅相对示意。",
            params={"transform": "softmax_zscore"},
        )

    # F11 overall immune score by group
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(5.6, 4.2))
        data = [overall_values[groups.values == lv] for lv in present_levels]
        positions = np.arange(1, len(present_levels) + 1)
        bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                        showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.0})
        for patch, lv in zip(bp["boxes"], present_levels):
            patch.set_facecolor(colors.get(lv, theme.color("neutral")))
            patch.set_alpha(0.55)
            patch.set_edgecolor(theme.color("spine"))
        rng = np.random.default_rng(int(ctx.get("seed", 123) or 123) + 2)
        for pos, vals, lv in zip(positions, data, present_levels):
            jitter = rng.uniform(-0.18, 0.18, size=len(vals))
            ax.scatter(np.full(len(vals), pos) + jitter, vals, s=theme.marker("point") * 0.7,
                       color=colors.get(lv, theme.color("neutral")), alpha=0.85,
                       edgecolors=theme.color("background"), linewidths=0.3, zorder=3)
        if len(assoc_df) and (assoc_df["test"] == "mann_whitney").any():
            mw_rows = assoc_df[assoc_df["test"] == "mann_whitney"]
            best = mw_rows.sort_values("p_value", kind="mergesort").iloc[0]
            if np.isfinite(best["p_value"]):
                ax.set_title(f"Overall immune score by {group_var} (MW p={_fmt(best['p_value'])})")
            else:
                ax.set_title(f"Overall immune score by {group_var}")
        else:
            ax.set_title(f"Overall immune score by {group_var}")
        ax.set_xticks(positions)
        ax.set_xticklabels(present_levels, rotation=20, ha="right")
        ax.set_ylabel("Mean immune z-score")
        ax.set_xlabel(group_var)
        ax.grid(axis="y", visible=True)
        f11 = registry.figure(
            "F11_overall_immune_score_by_group", fig,
            title="Overall immune score by group",
            caption=(f"总体免疫评分（{len(cell_ids)} 类免疫细胞 z 分数均值）按 {group_var} 分组的分布"
                     f"（{len(samples)} 个样本），统计检验见 T06。"),
            how_to="纵轴越高表示整体免疫评分相对更高；散点为样本，箱体展示中位数与四分位距。",
            method="各细胞类型 ssGSEA 分数跨样本 z 标准化后取样本均值；组间 Mann-Whitney U / Kruskal-Wallis。",
            params={"group_var": group_var},
        )

    # F12 mean z-score heatmap by group
    mean_by_group = np.zeros((len(present_levels), len(cell_ids)), dtype=float)
    for gi, lv in enumerate(present_levels):
        mask = groups.values == lv
        for cj, pid in enumerate(cell_ids):
            mean_by_group[gi, cj] = float(z_df[pid].to_numpy()[mask].mean()) if mask.any() else 0.0
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(6.2, 0.5 * len(cell_ids) + 2.2),
                                         max(3.0, 0.55 * len(present_levels) + 1.6)))
        vmax = float(np.nanmax(np.abs(mean_by_group))) if mean_by_group.size else 1.0
        vmax = max(vmax, 0.5)
        im = ax.imshow(mean_by_group, cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax,
                       aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(cell_ids)))
        ax.set_xticklabels([cell_labels[c] for c in cell_ids], rotation=45, ha="right")
        ax.set_yticks(range(len(present_levels)))
        ax.set_yticklabels(present_levels)
        if mean_by_group.size <= 200:
            for i in range(mean_by_group.shape[0]):
                for j in range(mean_by_group.shape[1]):
                    val = mean_by_group[i, j]
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                            fontsize=theme.type_scale("annotation") - 2.0,
                            color="white" if abs(val) > 0.62 * vmax else theme.color("ink"))
        ax.set_title("Mean immune z-score by group")
        ax.set_ylabel(group_var)
        ax.set_xlabel("Immune cell type")
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("Mean z-score")
        f12 = registry.figure(
            "F12_group_mean_immune_heatmap", fig,
            title="Group mean immune cell z-scores",
            caption=f"各 {group_var} 分组内免疫细胞类型平均 z 分数热图（{len(present_levels)} 组 × {len(cell_ids)} 类细胞）。",
            how_to="红色表示该组该细胞类型相对全部样本平均更高，蓝色更低；可对比组间免疫谱差异。",
            method="按组对细胞类型 z-score 取均值；z 标准化以全部样本为参考。",
            params={"group_var": group_var, "groups": present_levels},
        )

    # ---- summary table --------------------------------------------------
    sig_diff_count = int((diff_df["padj"] < ALPHA).sum()) if len(diff_df) and "padj" in diff_df else 0
    top_cp_row = None
    if len(cp_corr_df):
        valid_cp = cp_corr_df[np.isfinite(cp_corr_df["rho"].to_numpy(dtype=float))]
        if len(valid_cp):
            valid_cp = valid_cp.assign(_abs=valid_cp["rho"].abs()).sort_values(
                ["_abs", "checkpoint", "score"], ascending=[False, True, True], kind="mergesort")
            top_cp_row = valid_cp.iloc[0]
    overall_top_text = ", ".join(f"{g}={c}" for g, c in top_by_group.items())
    highlights = [
        {"metric": "n_samples", "value": len(samples), "detail": "输入表达矩阵样本数"},
        {"metric": "n_genes_in_matrix", "value": int(expr_sym.shape[0]), "detail": "符号去重后参与 ssGSEA 的基因数"},
        {"metric": "n_cell_types", "value": len(cell_ids), "detail": "; ".join(cell_ids)},
        {"metric": "mean_marker_coverage", "value": mean_coverage, "detail": "各面板匹配 marker 比例均值"},
        {"metric": "n_group_difference_tests", "value": int(len(diff_df)), "detail": "细胞类型 × 组间配对比较数"},
        {"metric": "n_significant_group_differences", "value": sig_diff_count, "detail": f"FDR<{ALPHA} 的细胞类型间比较数"},
        {"metric": "n_checkpoints_matched", "value": len(cp_matched), "detail": f"/ {len(cp_markers)} 个检查点基因匹配"},
        {"metric": "top_cell_type_by_group", "value": overall_top_text, "detail": "各组平均 z 分数最高的细胞类型"},
        {"metric": "cibersort", "value": "disabled/not_implemented", "detail": "未使用 CIBERSORT/LM22，评分为 marker 相对富集"},
    ]
    if top_cp_row is not None:
        highlights.append({
            "metric": "top_checkpoint_correlation",
            "value": f"{top_cp_row['checkpoint']}~{top_cp_row['score']}:rho={_fmt(top_cp_row['rho'], 3)}",
            "detail": f"p={_fmt(top_cp_row['p_value'], 3)}, padj={_fmt(top_cp_row['padj'], 3)}",
        })
    highlights_df = pd.DataFrame(highlights)
    registry.table(
        "T14_immune_highlights_summary", highlights_df,
        title="Immune infiltration analysis highlights",
        caption=(f"免疫浸润分析摘要：{len(samples)} 个样本 × {len(cell_ids)} 类细胞，平均 marker 覆盖率 {mean_coverage:.1%}，"
                 f"组间显著比较 {sig_diff_count} 个，匹配检查点 {len(cp_matched)}/{len(cp_markers)}。"),
        method=method_zh,
        params={"alpha": ALPHA, "tau": SSGSEA_TAU},
    )

    # ---- summary dict ---------------------------------------------------
    sig_max = diff_df[np.isfinite(diff_df["padj"].to_numpy(dtype=float)) & (diff_df["padj"] < ALPHA)] if len(diff_df) else diff_df
    headline = (
        f"免疫浸润（marker ssGSEA 相对评分）：{len(samples)} 个样本、{len(cell_ids)} 类免疫细胞，"
        f"组间比较 {sig_diff_count} 项 FDR<{ALPHA}"
    )
    detail_parts = [f"各组平均 z 分数最高细胞类型：{overall_top_text}" if top_by_group else "无分组排序信息"]
    if top_cp_row is not None:
        detail_parts.append(
            f"最强检查点-免疫评分相关：{top_cp_row['checkpoint']} vs {top_cp_row['score']} "
            f"rho={_fmt(top_cp_row['rho'], 3)}, padj={_fmt(top_cp_row['padj'], 3)}"
        )
    value = 0.0
    if len(sig_diff):
        value = float(sig_diff["rank_biserial"].abs().max())
    elif top_cp_row is not None:
        value = float(abs(top_cp_row["rho"]))
    summary = {
        "status": "ok",
        "method": "marker-based ssGSEA relative immune infiltration (not CIBERSORT)",
        "n_samples": len(samples),
        "n_genes": int(expr_sym.shape[0]),
        "n_cell_types": len(cell_ids),
        "cell_types": cell_ids,
        "cell_type_labels": cell_labels,
        "mean_marker_coverage": mean_coverage,
        "n_group_difference_tests": int(len(diff_df)),
        "n_significant_group_differences": sig_diff_count,
        "n_checkpoints_total": len(cp_markers),
        "n_checkpoints_matched": len(cp_matched),
        "top_cell_type_by_group": top_by_group,
        "group_variable": group_var,
        "groups": present_levels,
        "limitation": limitation_zh,
        "cibersort": "disabled; not implemented; LM22 not included",
        "note": (
            f"免疫浸润采用内置公开文献 marker 面板的 ssGSEA 相对评分（非 CIBERSORT）；"
            f"{len(samples)} 样本、{len(cell_ids)} 类细胞，平均覆盖率 {mean_coverage:.1%}。"
        ),
        "headline": headline,
        "detail": "；".join(detail_parts),
        "value": value,
        "figure": f1["png"],
        "n_figures": len(registry.figures),
        "n_tables": len(registry.tables),
    }

    manifest = {
        "schema": "omicsflow.immune/1",
        "family": FAMILY,
        "figures": registry.figures,
        "tables": registry.tables,
        "summary": summary,
    }
    (registry.out_dir / MANIFEST_NAME).write_text(
        json.dumps(_jsonable(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    return {
        "family": FAMILY,
        "status": "ok",
        "figures": registry.figures,
        "tables": registry.tables,
        "summary": summary,
    }
