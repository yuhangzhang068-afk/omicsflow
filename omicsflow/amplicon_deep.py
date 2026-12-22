"""Deep 16S/amplicon delivery aligned with the NovoMagic numbered module tree.

The entry point :func:`run_amplicon_deep` writes eight numbered levels
(``01.DataInfo`` ... ``08.FunctionPrediction``) under a delivery package and returns a
manifest whose paths are relative to that package.  Everything is offline and
deterministic: fixed seeds, sorted iterations, byte-identical tables/JSON/PDF on repeat
runs (PDF CreationDate/ModDate stripped).  Figures use the canonical ``omicsflow_plate``
theme (warm paper, vermilion accent, controlled palette), carry English in-figure text
and Chinese captions/how-to-read text whose numbers come from the written tables.

Inputs that are not provided degrade honestly:

* no taxonomy table -> features are used as taxonomic units (``rank = Feature``) and this
  is stated in tables/readmes; no classification statistics are invented;
* no function table -> ``08.FunctionPrediction/NOT_APPLICABLE.txt`` documents the missing
  input and the optional external PICRUSt2 route, without fabricated function figures;
* UniFrac/QZV/denoising are never synthesised (``NOT_APPLICABLE.txt`` files).

Existing package content (``0.SupFile/inputs``, ``4.Differential/analysis`` including the
four-method ``da/*.tsv`` tables) is summarised and reused when present.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import rankdata

from . import theme
from .amplicon import (
    AmpliconError,
    clr_transform,
    filter_features,
    load_counts,
    load_observations,
    permanova,
    permdisp,
)

LEVELS = (
    "01.DataInfo",
    "02.FeatureAnalysis",
    "03.TaxonVisual",
    "04.AlphaDiversity",
    "05.BetaDiversity",
    "06.StatTest",
    "07.CorrelationAnalysis",
    "08.FunctionPrediction",
)
FIGURE_EXTS = {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
TABLE_EXTS = {".tsv", ".csv", ".xls", ".xlsx"}
PDF_METADATA = {"CreationDate": None, "ModDate": None}
STANDARD_RANKS = ("Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
RANK_PREFIXES = {
    "d": "Domain", "k": "Kingdom", "p": "Phylum", "c": "Class",
    "o": "Order", "f": "Family", "g": "Genus", "s": "Species",
}
ALPHA_INDICES = (
    "observed", "shannon", "simpson", "dominance", "invsimpson",
    "chao1", "ace", "fisher_alpha", "pielou_e", "goods_coverage",
)
DISTANCE_METRICS = ("bray_curtis", "jaccard", "aitchison", "hellinger", "chi_square")
DA_METHODS_R = ("ancombc", "maaslin2", "linda", "aldex2")
DA_METHODS_PY = ("welch_clr", "wilcoxon_clr", "aldex2_mc", "ancom_pairwise")
NETWORK_RHO_THRESHOLD = 0.5
NETWORK_Q_THRESHOLD = 0.05
PREVALENCE_SHARE_THRESHOLD = 0.10
RAREFY_FRACTIONS = (0.25, 0.50, 0.75)
ALPHA_BOX_INDICES = ALPHA_INDICES

_THEME_READY = False


# --------------------------------------------------------------------------- helpers


def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    global _THEME_READY
    if not _THEME_READY:
        theme.apply_rcparams(plt)
        plt.rcParams["axes.unicode_minus"] = False
        _THEME_READY = True
    return plt


def _save_figure(fig, base: Path) -> tuple[Path, Path]:
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    png = base.with_suffix(".png")
    pdf = base.with_suffix(".pdf")
    dpi = int(theme.figure_spec()["dpi"])
    fig.savefig(png, dpi=dpi, facecolor="white", bbox_inches="tight", pad_inches=0.12,
                pil_kwargs={"compress_level": 1})
    fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA,
                bbox_inches="tight", pad_inches=0.12)
    _plt().close(fig)
    return png, pdf


def _safe_token(text: str, maxlen: int = 60) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    if not token:
        token = "item"
    if len(token) > maxlen:
        token = token[:maxlen].rstrip("._-")
    return token


def _bh_adjust(pvals) -> np.ndarray:
    """Benjamini-Hochberg q values (NaN inputs stay NaN)."""
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    mask = np.isfinite(p)
    m = int(mask.sum())
    if m == 0:
        return out
    vals = p[mask]
    order = np.argsort(vals, kind="mergesort")
    ranked = vals[order] * m / np.arange(1, m + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.clip(ranked, 0.0, 1.0)
    tmp = np.empty(m, dtype=float)
    tmp[order] = q
    out[mask] = tmp
    return out


def _round_numeric(df: pd.DataFrame, digits: int = 6) -> pd.DataFrame:
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_float_dtype(out[col]):
            vals = out[col].astype(float)
            vals = vals.replace([np.inf, -np.inf], np.nan)
            out[col] = vals.round(digits)
    return out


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


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _scan_level(level_dir: Path, level: str) -> dict[str, int]:
    if not level_dir.is_dir():
        return {"files": 0, "figures": 0, "tables": 0}
    files: list[str] = []
    for dirpath, dirnames, filenames in os.walk(level_dir):
        dirnames.sort()
        for name in sorted(filenames):
            full = Path(dirpath) / name
            if full.is_file() or full.is_symlink():
                files.append(full.relative_to(level_dir).as_posix())
    figures: set[str] = set()
    tables: set[str] = set()
    for rel in files:
        stem, ext = os.path.splitext(rel)
        ext = ext.lower()
        if ext in FIGURE_EXTS:
            figures.add(stem)
        elif ext in TABLE_EXTS:
            tables.add(stem)
    return {"files": len(files), "figures": len(figures), "tables": len(tables)}


class _Builder:
    """Collects figures/tables and writes them with manifest metadata."""

    def __init__(self, package: Path):
        self.package = Path(package)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._figure_ids: set[str] = set()
        self._table_ids: set[str] = set()

    def save_figure(self, fig, level: str, name: str, *, title: str, caption: str,
                    how_to: str, method: str, params: dict | None = None,
                    tables: list[str] | None = None, subdir: str = "figures") -> str:
        level_prefix = level.split(".")[0]
        fig_id = f"{level_prefix}.{subdir}.{name}"
        if fig_id in self._figure_ids:
            raise ValueError(f"duplicate figure id: {fig_id}")
        self._figure_ids.add(fig_id)
        base = self.package / level / subdir / name
        png, pdf = _save_figure(fig, base)
        rel_png = png.relative_to(self.package).as_posix()
        rel_pdf = pdf.relative_to(self.package).as_posix()
        self.figures.append({
            "id": fig_id, "level": level, "title": title, "caption": caption,
            "how_to": how_to, "png": rel_png, "pdf": rel_pdf,
            "method": method, "params": params or {},
            "tables": list(tables or []),
        })
        return rel_png

    def write_table(self, df: pd.DataFrame, level: str, subdir: str, name: str, *,
                    title: str, caption: str, digits: int = 6) -> str:
        level_prefix = level.split(".")[0]
        raw_sub = subdir.strip("/")
        clean_sub = raw_sub.replace("/", ".")
        table_id = f"{level_prefix}.{clean_sub}.{name}" if clean_sub else f"{level_prefix}.{name}"
        if table_id in self._table_ids:
            raise ValueError(f"duplicate table id: {table_id}")
        self._table_ids.add(table_id)
        if raw_sub == "tables":
            path_sub = ""
        elif raw_sub.startswith("tables/"):
            path_sub = raw_sub[len("tables/"):]
        else:
            path_sub = raw_sub
        path = self.package / level / "tables" / path_sub / f"{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame = _round_numeric(df, digits)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n")
        rel = path.relative_to(self.package).as_posix()
        with open(path, encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
        columns = [c for c in header if c != ""]
        self.tables.append({
            "id": table_id, "level": level, "path": rel, "title": title,
            "caption": caption, "rows": int(len(frame)), "columns": columns,
        })
        return rel


# --------------------------------------------------------------------------- loading


def _parse_lineage_string(value: str) -> dict[str, str]:
    text = str(value or "").strip()
    if not text:
        return {}
    parts = re.split(r"\s*[|;]\s*", text)
    parsed: dict[str, str] = {}
    for pos, part in enumerate(parts):
        token = part.strip()
        if not token:
            continue
        match = re.match(r"^([dDkKpPcCoOfFgGsS])__\s*(.*)$", token)
        if match:
            rank = RANK_PREFIXES.get(match.group(1).lower())
            if rank:
                parsed[rank] = match.group(2).strip() or "Unassigned"
        else:
            rank = STANDARD_RANKS[min(pos, len(STANDARD_RANKS) - 1)]
            parsed[rank] = token
    return parsed


def _load_taxonomy(taxonomy_path: Path | None, table_tax: dict[str, str],
                   feature_ids: list[str]) -> dict[str, Any]:
    """Return {available, source, ranks, mapping} where mapping is rank -> Series(feature)."""
    frame: pd.DataFrame | None = None
    source = "feature_id_fallback"
    if taxonomy_path is not None and Path(taxonomy_path).is_file():
        path = Path(taxonomy_path)
        sep = "," if path.suffix.lower() == ".csv" else "\t"
        try:
            tax = pd.read_csv(path, sep=sep, dtype=str)
        except Exception as exc:  # noqa: BLE001
            raise AmpliconError(f"taxonomy 表读取失败：{exc}", code="E_AMPLICON_TAXONOMY") from exc
        if tax.shape[1] >= 1:
            first = tax.columns[0]
            tax = tax.rename(columns={first: "feature_id"})
            tax["feature_id"] = tax["feature_id"].astype(str)
            tax = tax.drop_duplicates("feature_id").set_index("feature_id")
            lineage_cols = [c for c in tax.columns if c.strip().lower() in ("taxonomy", "lineage", "taxon")]
            rank_cols = [c for c in tax.columns if c not in lineage_cols and not c.lower().startswith("unnamed")]
            if rank_cols:
                ordered = []
                for rank in STANDARD_RANKS:
                    for col in rank_cols:
                        if col.strip().lower() == rank.lower():
                            ordered.append(col)
                ordered += [c for c in rank_cols if c not in ordered]
                frame = pd.DataFrame(index=feature_ids)
                for col in ordered:
                    rank_name = col.strip().title() if col.strip().lower() in {
                        r.lower() for r in STANDARD_RANKS} else col.strip()
                    series = tax[col].reindex(feature_ids).fillna("Unassigned").astype(str).str.strip()
                    series = series.replace({"": "Unassigned", "nan": "Unassigned", "NA": "Unassigned"})
                    frame[rank_name] = series.to_numpy()
                source = f"file:{path.name}"
            elif lineage_cols:
                parsed = [_parse_lineage_string(v) for v in tax[lineage_cols[0]].reindex(feature_ids).fillna("")]
                ranks_present = [r for r in STANDARD_RANKS if any(r in row for row in parsed)]
                if not ranks_present:
                    ranks_present = ["Taxonomy"]
                frame = pd.DataFrame(index=feature_ids)
                for rank in ranks_present:
                    frame[rank] = [row.get(rank, "Unassigned") if rank != "Taxonomy" else
                                   (next(iter(row.values())) if row else "Unassigned") for row in parsed]
                source = f"file:{path.name}"
    if frame is None and table_tax:
        parsed = [_parse_lineage_string(table_tax.get(fid, "")) for fid in feature_ids]
        ranks_present = [r for r in STANDARD_RANKS if any(r in row for row in parsed)]
        if ranks_present:
            frame = pd.DataFrame(index=feature_ids)
            for rank in ranks_present:
                frame[rank] = [row.get(rank, "Unassigned") for row in parsed]
            source = "table_taxonomy_column"
    if frame is None or frame.shape[1] == 0:
        series = pd.Series(feature_ids, index=feature_ids, dtype=str)
        return {"available": False, "source": "feature_id_fallback", "ranks": ["Feature"],
                "mapping": {"Feature": series}}
    frame.index = pd.Index(feature_ids, name="feature_id")
    mapping = {rank: frame[rank].astype(str) for rank in frame.columns}
    return {"available": True, "source": source, "ranks": list(frame.columns), "mapping": mapping}


def _rarefy(counts: pd.DataFrame, depth: int, seed: int) -> pd.DataFrame:
    depth = int(max(0, depth))
    rng = np.random.default_rng(int(seed))
    out: dict[str, np.ndarray] = {}
    for sample in counts.columns:
        vals = counts[sample].to_numpy(dtype=float)
        ints = np.rint(vals).astype(np.int64)
        total = int(ints.sum())
        if total <= depth:
            out[sample] = vals.copy()
        else:
            draw = rng.multivariate_hypergeometric(ints, depth)
            out[sample] = draw.astype(float)
    return pd.DataFrame(out, index=counts.index)[counts.columns]


def _alpha_metrics(x: np.ndarray) -> dict[str, float]:
    x = np.asarray(x, dtype=float)
    n = float(x.sum())
    positive = x[x > 0]
    s_obs = int(positive.size)
    if n <= 0 or s_obs == 0:
        return {name: 0.0 for name in ALPHA_INDICES}
    p = positive / n
    shannon = float(-(p * np.log(p)).sum())
    dominance = float((p ** 2).sum())
    simpson = float(1.0 - dominance)
    invsimpson = float(1.0 / dominance) if dominance > 0 else 0.0
    f1 = int(np.sum(x == 1))
    f2 = int(np.sum(x == 2))
    chao1 = float(s_obs + (f1 * (f1 - 1)) / (2.0 * (f2 + 1)))
    rare_mask = (x > 0) & (x <= 10)
    s_rare = int(rare_mask.sum())
    s_abund = s_obs - s_rare
    n_rare = float(x[rare_mask].sum())
    ace = float(s_obs)
    if s_rare > 0 and n_rare > 1:
        c_ace = 1.0 - f1 / n_rare
        if c_ace > 0:
            counts_rare = x[rare_mask]
            summation = 0.0
            for i in range(1, 11):
                summation += i * (i - 1) * float(np.sum(counts_rare == i))
            gamma2 = max(s_rare / c_ace * summation / (n_rare * (n_rare - 1)) - 1.0, 0.0)
            ace = float(s_abund + s_rare / c_ace + (f1 / c_ace) * gamma2)
    fisher = 0.0
    if s_obs >= 1 and n > 0:
        def _f(a):
            return s_obs - a * math.log(1.0 + n / a)

        lo, hi = 1e-8, max(1000.0, n * 10.0)
        try:
            if _f(lo) * _f(hi) <= 0:
                fisher = float(brentq(_f, lo, hi, maxiter=200))
            else:
                fisher = float(n * s_obs / max(s_obs, 1))
        except Exception:  # noqa: BLE001
            fisher = float(n * s_obs / max(s_obs, 1))
    pielou = float(shannon / math.log(s_obs)) if s_obs > 1 else 0.0
    goods = float(1.0 - f1 / n)
    return {
        "observed": float(s_obs), "shannon": shannon, "simpson": simpson,
        "dominance": dominance, "invsimpson": invsimpson, "chao1": chao1,
        "ace": ace, "fisher_alpha": fisher, "pielou_e": pielou,
        "goods_coverage": goods,
    }


def _alpha_table(counts: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for sample in counts.columns:
        row = {"sample": str(sample)}
        row.update(_alpha_metrics(counts[sample].to_numpy(dtype=float)))
        rows.append(row)
    return pd.DataFrame(rows)


def _distance_matrices(counts: pd.DataFrame) -> dict[str, np.ndarray]:
    x = counts.T.to_numpy(dtype=float)
    rel = counts.div(counts.sum(axis=0).replace(0, np.nan), axis=1).fillna(0.0).T.to_numpy(dtype=float)
    clr = clr_transform(counts).T.to_numpy(dtype=float)
    out: dict[str, np.ndarray] = {}
    out["bray_curtis"] = squareform(pdist(x, metric="braycurtis"))
    out["jaccard"] = squareform(pdist((x > 0).astype(float), metric="jaccard"))
    out["aitchison"] = squareform(pdist(clr, metric="euclidean"))
    out["hellinger"] = squareform(pdist(np.sqrt(np.clip(rel, 0.0, None)), metric="euclidean"))
    species_totals = counts.sum(axis=1).to_numpy(dtype=float)
    species_totals = np.where(species_totals <= 0, 1.0, species_totals)
    chi_scaled = rel / np.sqrt(species_totals)[None, :]
    out["chi_square"] = squareform(pdist(chi_scaled, metric="euclidean"))
    for name, mat in out.items():
        mat = np.asarray(mat, dtype=float)
        mat = 0.5 * (mat + mat.T)
        np.fill_diagonal(mat, 0.0)
        out[name] = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
    return out


def _pcoa(dist: np.ndarray, n_axes: int = 10) -> dict[str, Any]:
    dist = np.asarray(dist, dtype=float)
    n = dist.shape[0]
    d2 = dist ** 2
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ d2 @ j
    vals, vecs = np.linalg.eigh(b)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    tol = max(1e-10, float(abs(vals[0])) * 1e-10) if n else 1e-10
    pos = vals > tol
    pos_vals = vals[pos]
    pos_vecs = vecs[:, pos]
    k = min(int(n_axes), int(pos_vals.size), max(n - 1, 1))
    if k <= 0:
        coords = np.zeros((n, 2), dtype=float)
        ratios = np.zeros(2, dtype=float)
        return {"coords": coords, "variance": ratios, "eigenvalues": np.zeros(2)}
    coords = pos_vecs[:, :k] * np.sqrt(pos_vals[:k])[None, :]
    # deterministic sign: the largest absolute loading in each axis is positive
    for c in range(coords.shape[1]):
        idx = int(np.argmax(np.abs(coords[:, c])))
        if coords[idx, c] < 0:
            coords[:, c] *= -1.0
    total = float(pos_vals.sum())
    ratios = pos_vals[:k] / total if total > 0 else np.zeros(k)
    return {"coords": coords, "variance": ratios, "eigenvalues": pos_vals[:k]}


def _nmds(dist: np.ndarray, seed: int, n_init: int = 4, max_iter: int = 300) -> dict[str, Any]:
    from sklearn.isotonic import IsotonicRegression
    from sklearn.manifold import MDS

    dist = np.asarray(dist, dtype=float)
    n = dist.shape[0]
    if n < 4:
        coords = np.zeros((n, 2), dtype=float)
        return {"coords": coords, "stress": 0.0, "n_iter": 0, "n_init": n_init, "seed": int(seed)}
    iu0 = np.triu_indices(n, 1)
    off_vals = dist[iu0]
    positive = off_vals[off_vals > 0]
    if positive.size == 0:
        # all samples are equidistant (e.g. binary Jaccard with full presence): NMDS is undefined
        return {"coords": np.zeros((n, 2), dtype=float), "stress": 0.0, "n_iter": 0,
                "n_init": n_init, "seed": int(seed)}
    work = dist.copy()
    floor = max(float(positive.min()) * 1e-3, 1e-12)
    zero_off = ~np.eye(n, dtype=bool) & (work <= 0)
    if zero_off.any():
        work[zero_off] = floor
    try:
        mds = MDS(n_components=2, metric_mds=False, metric="precomputed",
                  n_init=int(n_init), init="random", max_iter=int(max_iter),
                  random_state=int(seed), normalized_stress=False)
    except TypeError:  # older sklearn API
        mds = MDS(n_components=2, metric=False, dissimilarity="precomputed",
                  n_init=int(n_init), max_iter=int(max_iter), random_state=int(seed),
                  normalized_stress=False)
    with np.errstate(all="ignore"):
        coords = np.asarray(mds.fit_transform(work), dtype=float)
    if not np.isfinite(coords).all():
        coords = np.nan_to_num(coords, nan=0.0)
    d_orig = work[iu0]
    d_ord = pdist(coords)
    denom = float(np.sum(d_orig ** 2))
    if denom > 0 and d_ord.size:
        try:
            ir = IsotonicRegression(increasing=True, out_of_bounds="clip")
            dhat = ir.fit_transform(d_ord, d_orig)
            stress = float(math.sqrt(max(float(np.sum((d_orig - dhat) ** 2)) / denom, 0.0)))
        except Exception:  # noqa: BLE001
            stress = float(mds.stress_)
    else:
        stress = 0.0
    return {"coords": coords, "stress": stress, "n_iter": int(getattr(mds, "n_iter_", 0)),
            "n_init": int(n_init), "seed": int(seed)}


def _ca_dca(counts: pd.DataFrame, n_segments: int = 3) -> dict[str, Any]:
    """Correspondence analysis with piecewise-linear detrending and SD rescaling."""
    x = counts.T.to_numpy(dtype=float)  # samples x features
    n, m = x.shape
    total = float(x.sum())
    if total <= 0 or n < 3 or m < 2:
        return {"coords": np.zeros((n, 2)), "inertia": np.zeros(2), "n_segments": n_segments}
    p = x / total
    r = p.sum(axis=1)
    c = p.sum(axis=0)
    r = np.where(r <= 0, 1.0 / n, r)
    c = np.where(c <= 0, 1.0 / m, c)
    z = (p - np.outer(r, c)) / np.sqrt(np.outer(r, c))
    u, s, _vt = np.linalg.svd(z, full_matrices=False)
    k = min(2, s.size)
    coords = np.zeros((n, 2), dtype=float)
    inertia = np.zeros(2, dtype=float)
    for j in range(k):
        coords[:, j] = (u[:, j] * s[j]) / np.sqrt(r)
        inertia[j] = float(s[j] ** 2)
    # deterministic sign
    for j in range(2):
        idx = int(np.argmax(np.abs(coords[:, j])))
        if coords[idx, j] < 0:
            coords[:, j] *= -1.0
    # detrend axis 2 within equal-frequency segments along axis 1
    x1 = coords[:, 0]
    x2 = coords[:, 1].copy()
    order = np.argsort(x1, kind="mergesort")
    segments = max(2, min(int(n_segments), n // 2))
    chunks = np.array_split(order, segments)
    for idx in chunks:
        if idx.size >= 2 and np.ptp(x1[idx]) > 0:
            slope, intercept = np.polyfit(x1[idx], x2[idx], 1)
            x2[idx] = x2[idx] - (slope * x1[idx] + intercept)
        elif idx.size:
            x2[idx] = x2[idx] - x2[idx].mean()
    # rescale each axis to within-segment SD units
    def _rescale(values: np.ndarray) -> np.ndarray:
        ord_v = np.argsort(values, kind="mergesort")
        parts = np.array_split(ord_v, segments)
        sds = [float(np.std(values[part], ddof=1)) for part in parts if part.size > 1]
        scale = float(np.mean(sds)) if sds else float(np.std(values))
        return values / scale if scale > 1e-12 else values

    coords[:, 0] = _rescale(x1)
    coords[:, 1] = _rescale(x2)
    return {"coords": coords, "inertia": inertia, "n_segments": segments}


def _anosim(dist: np.ndarray, labels: list[str] | np.ndarray, permutations: int,
            seed: int, alpha: float) -> dict[str, Any]:
    labels_arr = np.asarray([str(v) for v in labels])
    n = int(labels_arr.size)
    iu = np.triu_indices(n, 1)
    d = np.asarray(dist, dtype=float)[iu]
    ranks = rankdata(d)
    denom = n * (n - 1) / 4.0

    def _r(lbl: np.ndarray) -> float:
        same = lbl[iu[0]] == lbl[iu[1]]
        if not same.any() or same.all():
            return 0.0
        within = float(ranks[same].mean())
        between = float(ranks[~same].mean())
        return (between - within) / denom if denom > 0 else 0.0

    r_obs = _r(labels_arr)
    rng = np.random.default_rng(int(seed))
    ge = 0
    for _ in range(int(permutations)):
        if _r(rng.permutation(labels_arr)) >= r_obs - 1e-12:
            ge += 1
    p = (1.0 + ge) / (int(permutations) + 1.0)
    return {"statistic": float(r_obs), "p_value": float(p), "permutations": int(permutations),
            "seed": int(seed), "alpha": float(alpha), "significant": bool(p < alpha)}


def _mrpp(dist: np.ndarray, labels: list[str] | np.ndarray, permutations: int,
          seed: int, alpha: float) -> dict[str, Any]:
    labels_arr = np.asarray([str(v) for v in labels])
    n = int(labels_arr.size)
    d = np.asarray(dist, dtype=float)
    iu = np.triu_indices(n, 1)
    all_mean = float(d[iu].mean()) if d[iu].size else 0.0

    def _delta(lbl: np.ndarray) -> float:
        total = 0.0
        for g in np.unique(lbl):
            idx = np.where(lbl == g)[0]
            ng = idx.size
            if ng < 2:
                continue
            sub = d[np.ix_(idx, idx)]
            sub_iu = np.triu_indices(ng, 1)
            total += ng * float(sub[sub_iu].mean())
        return total / n if n else 0.0

    delta_obs = _delta(labels_arr)
    expected = all_mean
    agreement = 1.0 - delta_obs / expected if expected > 0 else 0.0
    rng = np.random.default_rng(int(seed))
    le = 0
    for _ in range(int(permutations)):
        if _delta(rng.permutation(labels_arr)) <= delta_obs + 1e-12:
            le += 1
    p = (1.0 + le) / (int(permutations) + 1.0)
    return {"delta": float(delta_obs), "expected_delta": float(expected), "A": float(agreement),
            "p_value": float(p), "permutations": int(permutations), "seed": int(seed),
            "alpha": float(alpha), "significant": bool(p < alpha)}


def _pca_matrix(matrix: np.ndarray, n_components: int = 5) -> dict[str, Any]:
    from sklearn.decomposition import PCA

    arr = np.asarray(matrix, dtype=float)
    n, m = arr.shape
    if n < 2 or m < 1:
        return {"coords": np.zeros((n, min(2, max(m, 1)))), "loadings": np.zeros((m, min(2, max(m, 1)))),
                "variance": np.zeros(min(2, max(m, 1)))}
    k = int(min(n_components, n - 1 if n > 1 else 1, m))
    k = max(k, 1)
    pca = PCA(n_components=k, svd_solver="full")
    coords = pca.fit_transform(arr)
    for c in range(coords.shape[1]):
        idx = int(np.argmax(np.abs(coords[:, c])))
        if coords[idx, c] < 0:
            coords[:, c] *= -1.0
            pca.components_[c, :] *= -1.0
    return {"coords": np.asarray(coords, dtype=float),
            "loadings": np.asarray(pca.components_.T, dtype=float),
            "variance": np.asarray(pca.explained_variance_ratio_, dtype=float),
            "singular_values": np.asarray(pca.singular_values_, dtype=float)}

# --------------------------------------------------------------------------- level 01


def _group_palette(group_levels: list[str]) -> dict[str, str]:
    palette = theme.categorical_palette()
    return {g: palette[i % len(palette)] for i, g in enumerate(group_levels)}


def _level_data_info(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "01.DataInfo"
    meta: pd.DataFrame = ctx["meta"]
    counts: pd.DataFrame = ctx["counts"]
    raw_counts: pd.DataFrame = ctx["raw_counts"]
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    depths = raw_counts[samples].sum(axis=0).astype(float)
    obs_per_sample = (counts[samples] > 0).sum(axis=0).astype(int)

    # sample metadata table
    meta_out = meta.copy()
    meta_out.insert(0, "sample", meta_out.index.astype(str))
    meta_out["total_reads"] = [float(depths[s]) for s in meta_out["sample"]]
    meta_out["observed_features_filtered"] = [int(obs_per_sample[s]) for s in meta_out["sample"]]
    b.write_table(
        meta_out.reset_index(drop=True), level, "tables", "sample_metadata",
        title="样本元数据与测序深度",
        caption=f"共 {len(meta_out)} 个样本，分组列 {ctx['group_col']} 含 {len(group_levels)} 个水平；"
                f"总读数中位数 {_fmt(depths.median(), 0)}、范围 {_fmt(depths.min(), 0)}–{_fmt(depths.max(), 0)}。",
    )

    group_rows = []
    for g in group_levels:
        sub_samples = [s for s in samples if str(groups[s]) == g]
        d = depths[sub_samples].astype(float)
        group_rows.append({
            "group": g, "n_samples": int(len(sub_samples)),
            "total_reads_sum": float(d.sum()), "mean_depth": float(d.mean()),
            "sd_depth": float(d.std(ddof=1)) if len(d) > 1 else 0.0,
            "median_depth": float(d.median()), "min_depth": float(d.min()), "max_depth": float(d.max()),
            "mean_observed_filtered": float(obs_per_sample[sub_samples].mean()),
        })
    group_df = pd.DataFrame(group_rows)
    b.write_table(
        group_df, level, "tables", "group_summary",
        title="分组统计汇总",
        caption="；".join(f"{r['group']} n={int(r['n_samples'])} 深度均值 {_fmt(r['mean_depth'], 0)}"
                         for r in group_rows) + "。",
    )

    depth_df = pd.DataFrame({
        "sample": samples, "group": [str(groups[s]) for s in samples],
        "total_reads_raw": [float(depths[s]) for s in samples],
        "total_reads_filtered": [float(counts[s].sum()) for s in samples],
        "observed_features_raw": [int((raw_counts[s] > 0).sum()) for s in samples],
        "observed_features_filtered": [int(obs_per_sample[s]) for s in samples],
        "singletons_filtered": [int((counts[s] == 1).sum()) for s in samples],
    })
    b.write_table(
        depth_df, level, "tables", "sequencing_depth",
        title="每个样本测序深度与检出特征数",
        caption=f"{len(depth_df)} 个样本；原始计数特征 {int(raw_counts.shape[0])} 个，"
                f"过滤后 {int(counts.shape[0])} 个；单例数合计 {int(depth_df['singletons_filtered'].sum())}。",
    )

    summary = {
        "n_samples": int(len(samples)), "n_features_raw": int(raw_counts.shape[0]),
        "n_features_filtered": int(counts.shape[0]),
        "sparsity_filtered": float(1.0 - (counts[samples].to_numpy() > 0).mean()),
        "total_reads": float(depths.sum()),
        "mean_depth": float(depths.mean()), "median_depth": float(depths.median()),
        "min_depth": float(depths.min()), "max_depth": float(depths.max()),
        "groups": {g: int((groups.astype(str) == g).sum()) for g in group_levels},
    }
    summary_df = pd.DataFrame([{"metric": k, "value": v if not isinstance(v, dict) else json.dumps(v, ensure_ascii=False)}
                               for k, v in summary.items()])
    b.write_table(
        summary_df, level, "tables", "feature_table_summary",
        title="输入计数表摘要",
        caption=f"样本数 {summary['n_samples']}、原始特征 {summary['n_features_raw']}、"
                f"过滤后 {summary['n_features_filtered']}、稀疏度 {_fmt(summary['sparsity_filtered'], 3)}。",
    )

    checks = [
        {"check": "samples_unique", "passed": bool(not meta.index.duplicated().any()),
         "detail": f"n={len(samples)}"},
        {"check": "samples_in_table", "passed": True, "detail": f"{len(samples)}/{len(samples)}"},
        {"check": "counts_non_negative", "passed": bool((raw_counts.to_numpy() >= 0).all()),
         "detail": "raw counts minimum >= 0"},
        {"check": "counts_finite", "passed": bool(np.isfinite(raw_counts.to_numpy()).all()),
         "detail": "no NaN/inf"},
        {"check": "features_after_filter", "passed": bool(counts.shape[0] > 0),
         "detail": f"raw {raw_counts.shape[0]} -> filtered {counts.shape[0]}"},
        {"check": "groups_ge_2", "passed": bool(len(group_levels) >= 2),
         "detail": f"levels={group_levels}"},
    ]
    validation_df = pd.DataFrame(checks)
    b.write_table(
        validation_df, level, "tables", "input_validation",
        title="输入校验摘要",
        caption=f"{len(checks)} 项校验，通过 {sum(1 for c in checks if c['passed'])} 项；"
                f"filtered 特征 {int(counts.shape[0])} 个。",
    )

    input_rows = []
    for label, path in (("table", ctx["input_table"]), ("observations", ctx["input_observations"]),
                        ("taxonomy", ctx.get("taxonomy_path")), ("function_table", ctx.get("function_table_path"))):
        if path is None or not Path(path).is_file():
            input_rows.append({"input": label, "file_name": "not provided", "size_bytes": 0,
                               "sha256": "", "status": "absent"})
        else:
            p = Path(path)
            input_rows.append({"input": label, "file_name": p.name, "size_bytes": int(p.stat().st_size),
                               "sha256": _sha256(p), "status": "read"})
    b.write_table(
        pd.DataFrame(input_rows), level, "tables", "input_manifest",
        title="输入文件清单与校验和",
        caption=f"记录 {len(input_rows)} 类输入文件的文件名、字节数与 sha256（不含绝对路径）；"
                f"已读取 {sum(1 for r in input_rows if r['status'] == 'read')} 个文件。",
    )

    existing = ctx["existing_package"]
    inv = pd.DataFrame(existing["inventory"]) if existing["inventory"] else pd.DataFrame(
        columns=["path", "size_bytes", "category"])
    if inv.empty:
        inv = pd.DataFrame([{"path": "(none)", "size_bytes": 0, "category": "empty_package"}])
    b.write_table(
        inv, level, "tables", "existing_package_inventory",
        title="交付包既有文件清单（只索引不复制）",
        caption=f"运行前交付包已存在 {int(existing['n_files'])} 个普通文件，"
                f"其中 4.Differential/analysis 可读文件 {int(existing['n_analysis_files'])} 个、"
                f"0.SupFile/inputs 文件 {int(existing['n_input_files'])} 个；本表只记录相对路径与大小。",
    )
    existing_summary = pd.DataFrame([{
        "n_existing_files": int(existing["n_files"]),
        "has_0_SupFile_inputs": bool(existing["has_inputs"]),
        "has_4_Differential_analysis": bool(existing["has_analysis"]),
        "n_da_method_tables": int(len(existing["da_method_files"])),
        "da_method_files": ";".join(existing["da_method_files"]),
        "has_vegan_reference": bool(existing["has_vegan_reference"]),
        "taxonomy_source": ctx["taxonomy"]["source"],
        "taxonomy_ranks": ";".join(ctx["taxonomy"]["ranks"]),
    }])
    b.write_table(
        existing_summary, level, "tables", "existing_package_summary",
        title="交付包既有内容摘要",
        caption=f"既有文件 {int(existing['n_files'])} 个；"
                f"0.SupFile/inputs 存在={existing['has_inputs']}；"
                f"4.Differential/analysis 存在={existing['has_analysis']}；"
                f"已有差异丰度方法表 {len(existing['da_method_files'])} 个。",
    )

    # figure: per-sample sequencing depth
    plt = _plt()
    order = np.argsort(-depths.loc[samples].to_numpy())
    ordered_samples = [samples[i] for i in order]
    ordered_depths = depths.loc[ordered_samples].to_numpy()
    fig, ax = plt.subplots(figsize=(max(6.4, min(12.0, 0.045 * len(samples) + 4.0)), 4.0))
    x = np.arange(len(ordered_samples))
    ax.bar(x, ordered_depths, color=[colors[str(groups[s])] for s in ordered_samples], width=0.85)
    ax.set_xlabel("Samples (sorted by total reads)")
    ax.set_ylabel("Total reads")
    ax.set_title(f"Sequencing depth per sample (n={len(samples)})")
    ax.set_xticks([])
    ax.axhline(float(depths.median()), color=theme.color("ink"), lw=0.9, ls="--")
    handles = [plt.Rectangle((0, 0), 1, 1, color=colors[g]) for g in group_levels]
    ax.legend(handles, group_levels, frameon=False, title="Group", bbox_to_anchor=(1.01, 1),
              loc="upper left", fontsize=8)
    b.save_figure(
        fig, level, "sample_sequencing_depth", title="各样本测序深度",
        caption=f"{len(samples)} 个样本的总读数（按降序排列），中位数 {_fmt(depths.median(), 0)}，"
                f"最低 {_fmt(depths.min(), 0)}、最高 {_fmt(depths.max(), 0)}；虚线为中位数。",
        how_to="每根柱子代表一个样本，颜色表示分组；柱高差异反映测序深度不均，"
               "后续 α/β 多样性基于过滤后计数并可在稀释分析中校正。",
        method="原始计数表按样本求总读数，按降序绘制柱状图，分组颜色取自 omicsflow_plate 分类色板。",
        params={"n_samples": len(samples), "median_depth": float(depths.median())},
        tables=["01.tables.sequencing_depth"],
    )

    # figure: depth by group
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    data = [depths[[s for s in samples if str(groups[s]) == g]].to_numpy() for g in group_levels]
    bp = ax.boxplot(data, tick_labels=group_levels, patch_artist=True, widths=0.55,
                    medianprops={"color": theme.color("ink"), "linewidth": 1.0},
                    whiskerprops={"color": theme.color("spine")},
                    capprops={"color": theme.color("spine")},
                    boxprops={"edgecolor": theme.color("spine")})
    for patch, g in zip(bp["boxes"], group_levels):
        patch.set_facecolor(colors[g])
        patch.set_alpha(0.75)
    rng = np.random.default_rng(int(ctx["seed"]) + 11)
    for i, g in enumerate(group_levels, start=1):
        vals = data[i - 1]
        jitter = rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(np.full(len(vals), i, dtype=float) + jitter, vals, s=12,
                   color=theme.color("ink"), alpha=0.55, linewidths=0)
    ax.set_ylabel("Total reads")
    ax.set_xlabel("Group")
    ax.set_title("Sequencing depth by group")
    b.save_figure(
        fig, level, "group_sequencing_depth_box", title="分组测序深度分布",
        caption="；".join(f"{g} n={len(data[i])} 中位数 {_fmt(np.median(data[i]), 0)}"
                         for i, g in enumerate(group_levels)) + "。",
        how_to="箱线图展示各分组总读数的中位数、四分位数与范围，散点为单个样本；"
               "若组间深度差异大，需关注下游多样性是否受深度影响。",
        method="按分组绘制箱线图并叠加抖动散点（固定随机种子），阈值线与分位规则见箱线图默认 Tukey 规则。",
        params={"n_samples": len(samples), "groups": group_levels},
        tables=["01.tables.group_summary"],
    )

    # figure: observed features per sample
    fig, ax = plt.subplots(figsize=(max(6.4, min(12.0, 0.045 * len(samples) + 4.0)), 4.0))
    obs_ordered = obs_per_sample.loc[ordered_samples].to_numpy()
    ax.bar(x, obs_ordered, color=[colors[str(groups[s])] for s in ordered_samples], width=0.85)
    ax.set_xlabel("Samples (sorted by total reads)")
    ax.set_ylabel("Observed features (filtered)")
    ax.set_title(f"Observed features per sample (filtered, n={len(samples)})")
    ax.set_xticks([])
    b.save_figure(
        fig, level, "sample_observed_features", title="各样本检出特征数",
        caption=f"过滤后特征表（{int(counts.shape[0])} 个特征）中每个样本检出的特征数，"
                f"中位数 {_fmt(obs_per_sample.median(), 1)}、范围 {int(obs_per_sample.min())}–{int(obs_per_sample.max())}。",
        how_to="柱子越高表示该样本检出的特征种类越多；颜色对应分组，用于直观查看丰富度差异。",
        method="对过滤后计数表按样本统计计数大于 0 的特征数，按总读数排序展示。",
        params={"n_features_filtered": int(counts.shape[0])},
        tables=["01.tables.sequencing_depth"],
    )

    # figure: group sample counts
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    counts_g = [int((groups.astype(str) == g).sum()) for g in group_levels]
    ax.bar(range(len(group_levels)), counts_g, color=[colors[g] for g in group_levels], width=0.62)
    ax.set_xticks(range(len(group_levels)))
    ax.set_xticklabels(group_levels)
    ax.set_xlabel("Group")
    ax.set_ylabel("Number of samples")
    ax.set_title("Samples per group")
    for i, v in enumerate(counts_g):
        ax.text(i, v, str(v), ha="center", va="bottom", fontsize=9, color=theme.color("ink"))
    b.save_figure(
        fig, level, "group_sample_counts", title="分组样本数",
        caption=f"{len(group_levels)} 个分组：" + "、".join(f"{g}={c}" for g, c in zip(group_levels, counts_g))
                + f"（合计 n={sum(counts_g)}）。",
        how_to="柱高与数字为每组样本数；样本量过小的分组在统计检验中需谨慎解释。",
        method="按样本元数据分组列计数。",
        params={"groups": dict(zip(group_levels, counts_g))},
        tables=["01.tables.group_summary"],
    )

    _write_text(
        b.package / level / "readme.txt",
        "01.DataInfo：输入清单、校验摘要、样本元数据、分组统计与测序深度。\n"
        f"- 样本数：{len(samples)}；原始特征：{int(raw_counts.shape[0])}；过滤后特征：{int(counts.shape[0])}\n"
        f"- 过滤规则：总计数 >= 10 且在 >= 10% 样本检出（与 omicsflow.amplicon 一致）\n"
        f"- 分组列：{ctx['group_col']}；分组：{summary['groups']}\n"
        f"- 既有交付内容索引：4.Differential/analysis 可读文件 {int(existing['n_analysis_files'])} 个；"
        "仅记录清单与摘要，不重复复制大文件。\n"
        "- tables/ 为 TSV 结果表；figures/ 为 PNG(300dpi)+PDF 同 stem 图件。\n",
    )
    return {"summary": summary, "validation": checks}


# --------------------------------------------------------------------------- level 02


def _taxon_abundance(counts_rel: pd.DataFrame, mapping: pd.Series) -> pd.DataFrame:
    mapped = mapping.reindex(counts_rel.index).fillna("Unassigned").astype(str)
    return counts_rel.groupby(mapped, sort=True).sum()


def _level_feature(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "02.FeatureAnalysis"
    counts: pd.DataFrame = ctx["counts"]
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    taxonomy = ctx["taxonomy"]
    rel = ctx["relative"]
    colors = _group_palette(group_levels)

    def _frame_with_id(frame: pd.DataFrame) -> pd.DataFrame:
        out = frame.copy()
        out.insert(0, "feature_id", out.index.astype(str))
        return out.reset_index(drop=True)

    absolute = _frame_with_id(counts[samples])
    b.write_table(
        absolute, level, "tables", "feature_table_absolute",
        title="特征绝对丰度表",
        caption=f"过滤后计数表：{int(counts.shape[0])} 个特征 × {len(samples)} 个样本，"
                f"总计 {_fmt(float(counts[samples].to_numpy().sum()), 0)} reads。",
    )
    relative = _frame_with_id(rel[samples])
    b.write_table(
        relative, level, "tables", "feature_table_relative",
        title="特征相对丰度表",
        caption=f"按样本总丰度归一化后的相对丰度：{int(counts.shape[0])} 个特征 × {len(samples)} 个样本，"
                "每列和为 1。",
    )

    min_depth = int(math.floor(float(counts[samples].sum(axis=0).min())))
    min_depth = max(1, min_depth)
    even = _rarefy(counts[samples], min_depth, int(ctx["seed"]) + 101)
    b.write_table(
        _frame_with_id(even), level, "tables", "feature_table_even",
        title="均一化（even depth）特征表",
        caption=f"按最小样本深度 {min_depth} reads 进行无放回超几何稀释（固定 seed={int(ctx['seed']) + 101}）；"
                f"{int(even.shape[0])} 个特征 × {len(samples)} 个样本。",
    )
    rarefied_info = []
    for frac in RAREFY_FRACTIONS:
        depth = max(1, int(math.floor(min_depth * frac)))
        if depth >= min_depth:
            continue
        rare = _rarefy(counts[samples], depth, int(ctx["seed"]) + int(frac * 1000) + 7)
        name = f"feature_table_rarefied_d{depth}"
        b.write_table(
            _frame_with_id(rare), level, "tables/rarefied", name,
            title=f"稀释特征表（深度 {depth}）",
            caption=f"在 {depth} reads（最小深度的 {int(frac * 100)}%）下稀释："
                    f"{int(rare.shape[0])} 个特征 × {len(samples)} 个样本，固定 seed。",
        )
        rarefied_info.append(depth)
    b.write_table(
        pd.DataFrame({"depth": [min_depth] + rarefied_info,
                      "role": ["even_min_depth"] + [f"fraction_{int(f * 100)}pct" for f in RAREFY_FRACTIONS][:len(rarefied_info)]}),
        level, "tables", "rarefaction_depths",
        title="均一化/稀释深度记录",
        caption=f"最小样本深度 {min_depth} reads；额外稀释深度 {rarefied_info}；"
                "超出样本总读数的深度不执行稀释以避免伪造。",
    )

    # BIOM 1.0 JSON (sparse)
    mat = counts[samples].to_numpy(dtype=float)
    rows_meta = [{"id": str(fid), "metadata": None} for fid in counts.index]
    cols_meta = [{"id": str(s), "metadata": None} for s in samples]
    data_sparse = []
    nz = np.nonzero(mat)
    for r, c in zip(nz[0].tolist(), nz[1].tolist()):
        data_sparse.append([int(r), int(c), float(mat[r, c])])
    biom = {
        "id": "feature_table_absolute", "format": "Biological Observation Matrix 1.0.0",
        "format_url": "http://biom-format.org", "type": "OTU table", "generated_by": "OmicsFlow amplicon_deep",
        "date": "", "matrix_type": "sparse", "matrix_element_type": "float",
        "shape": [int(mat.shape[0]), int(mat.shape[1])],
        "rows": rows_meta, "columns": cols_meta, "data": data_sparse,
    }
    biom_path = b.package / level / "tables" / "feature_table_absolute.biom"
    biom_path.parent.mkdir(parents=True, exist_ok=True)
    biom_path.write_text(json.dumps(biom, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")

    # feature statistics
    totals = counts[samples].sum(axis=1)
    mean_rel = rel[samples].mean(axis=1)
    prevalence = (counts[samples] > 0).mean(axis=1)
    stats_df = pd.DataFrame({
        "feature_id": counts.index.astype(str),
        "taxonomy": [taxonomy["mapping"][taxonomy["ranks"][-1]].get(fid, "Unassigned") if taxonomy["available"]
                     else fid for fid in counts.index],
        "total_reads": totals.to_numpy(dtype=float),
        "mean_reads": (totals / max(len(samples), 1)).to_numpy(dtype=float),
        "mean_relative": mean_rel.to_numpy(dtype=float),
        "sd_relative": rel[samples].std(axis=1, ddof=1).fillna(0.0).to_numpy(dtype=float)
        if len(samples) > 1 else np.zeros(counts.shape[0]),
        "prevalence": prevalence.to_numpy(dtype=float),
        "n_samples_present": (counts[samples] > 0).sum(axis=1).to_numpy(dtype=int),
        "rank_abundance": (mean_rel.rank(ascending=False, method="min")).astype(int).to_numpy(),
    })
    stats_df = stats_df.sort_values(["mean_relative", "feature_id"], ascending=[False, True]).reset_index(drop=True)
    b.write_table(
        stats_df, level, "tables", "feature_stats",
        title="特征丰度与流行度统计",
        caption=f"{len(stats_df)} 个过滤后特征；平均相对丰度最高者 {_fmt(stats_df['mean_relative'].iloc[0], 4)}，"
                f"流行度中位数 {_fmt(stats_df['prevalence'].median(), 3)}。",
    )

    # prevalence / abundance distributions
    bins = np.linspace(0, 1, 11)
    prev_cut = pd.cut(prevalence, bins=bins, include_lowest=True)
    prev_table = prev_cut.value_counts(sort=False).rename_axis("prevalence_bin").reset_index(name="n_features")
    prev_table["prevalence_bin"] = prev_table["prevalence_bin"].astype(str)
    prev_table["fraction"] = prev_table["n_features"] / max(int(len(prevalence)), 1)
    b.write_table(
        prev_table, level, "tables", "feature_prevalence_distribution",
        title="特征流行度分布",
        caption=f"按 10 个等宽流行度区间统计 {len(prevalence)} 个特征；"
                f"检出率 >= 50% 的特征 {int((prevalence >= 0.5).sum())} 个。",
    )
    abund_table = pd.DataFrame({
        "feature_id": stats_df["feature_id"],
        "mean_relative": stats_df["mean_relative"],
        "log10_mean_relative": np.log10(np.clip(stats_df["mean_relative"].to_numpy(dtype=float), 1e-12, None)),
    })
    b.write_table(
        abund_table, level, "tables", "feature_abundance_distribution",
        title="特征丰度分布数据",
        caption=f"平均相对丰度取 log10 后最小值 {_fmt(abund_table['log10_mean_relative'].min(), 2)}、"
                f"最大值 {_fmt(abund_table['log10_mean_relative'].max(), 2)}（共 {len(abund_table)} 个特征）。",
    )

    top_n = min(20, len(stats_df))
    top = stats_df.head(top_n).copy()
    top.insert(0, "rank", np.arange(1, len(top) + 1))
    b.write_table(
        top, level, "tables", "top_features",
        title=f"丰度前 {top_n} 特征表",
        caption=f"按平均相对丰度排序的前 {top_n} 个特征，第一名为 {top['feature_id'].iloc[0]}"
                f"（平均相对丰度 {_fmt(top['mean_relative'].iloc[0], 4)}）。",
    )
    top10_ids = stats_df["feature_id"].head(min(10, len(stats_df))).tolist()
    group_rows = []
    for fid in top10_ids:
        row = {"feature_id": fid, "overall_mean_relative": float(rel.loc[fid].mean())}
        for g in group_levels:
            sub = [s for s in samples if str(groups[s]) == g]
            row[f"mean_relative_{g}"] = float(rel.loc[fid, sub].mean()) if sub else 0.0
        group_rows.append(row)
    top_group_df = pd.DataFrame(group_rows)
    b.write_table(
        top_group_df, level, "tables", "top_features_by_group",
        title="前 10 特征分组平均相对丰度",
        caption=f"{len(top_group_df)} 个高丰度特征在 {len(group_levels)} 个分组中的平均相对丰度；"
                f"分组：{', '.join(group_levels)}。",
    )

    per_sample_observed = pd.DataFrame({
        "sample": samples, "group": [str(groups[s]) for s in samples],
        "observed_features_filtered": [int((counts[s] > 0).sum()) for s in samples],
        "singletons": [int((counts[s] == 1).sum()) for s in samples],
        "doubletons": [int((counts[s] == 2).sum()) for s in samples],
    })
    b.write_table(
        per_sample_observed, level, "tables", "per_sample_observed_features",
        title="每样本检出特征数",
        caption=f"{len(per_sample_observed)} 个样本；检出特征数中位数 "
                f"{_fmt(per_sample_observed['observed_features_filtered'].median(), 1)}。",
    )

    rank_curve = stats_df[["feature_id", "mean_relative", "prevalence"]].copy()
    rank_curve.insert(0, "rank", np.arange(1, len(rank_curve) + 1))
    rank_curve["cumulative_relative"] = rank_curve["mean_relative"].cumsum()
    b.write_table(
        rank_curve, level, "tables", "feature_rank_curve",
        title="特征秩-丰度曲线数据",
        caption=f"{len(rank_curve)} 个特征按平均相对丰度降序；前 10 个特征累计占 "
                f"{_fmt(100 * rank_curve['cumulative_relative'].iloc[min(9, len(rank_curve) - 1)], 1)}%。",
    )

    # taxonomy summary / per-rank aggregation
    tax_tables: dict[str, Any] = {}
    if taxonomy["available"]:
        rank_rows = []
        for rank in taxonomy["ranks"]:
            mapping = taxonomy["mapping"][rank]
            n_taxa = int(mapping.nunique())
            assigned = int((mapping != "Unassigned").sum())
            rank_rows.append({
                "rank": rank, "n_taxa": n_taxa, "n_features": int(len(mapping)),
                "n_assigned": assigned, "assigned_fraction": assigned / max(len(mapping), 1),
                "n_unassigned": int(len(mapping) - assigned),
            })
            abs_agg = _taxon_abundance(counts[samples], mapping)
            rel_agg = _taxon_abundance(rel[samples], mapping)
            abs_out = abs_agg.reset_index().rename(columns={abs_agg.index.name or "index": "taxon"})
            abs_out.insert(0, "rank", rank)
            b.write_table(
                abs_out, level, "tables/aggregated", f"{_safe_token(rank)}_absolute",
                title=f"{rank} 层级绝对丰度聚合表",
                caption=f"按 {rank} 汇总 {int(len(mapping))} 个特征得到 {n_taxa} 个分类单元 × {len(samples)} 个样本。",
            )
            rel_out = rel_agg.reset_index().rename(columns={rel_agg.index.name or "index": "taxon"})
            rel_out.insert(0, "rank", rank)
            b.write_table(
                rel_out, level, "tables/aggregated", f"{_safe_token(rank)}_relative",
                title=f"{rank} 层级相对丰度聚合表",
                caption=f"按 {rank} 汇总相对丰度，得到 {n_taxa} 个分类单元 × {len(samples)} 个样本，每样本合计为 1。",
            )
            tax_tables[rank] = {"genes": int(len(mapping)), "taxa": n_taxa}
        tax_summary = pd.DataFrame(rank_rows)
        b.write_table(
            tax_summary, level, "tables", "taxonomy_summary",
            title="分类注释统计",
            caption="；".join(f"{r['rank']}: {int(r['n_taxa'])} 类群 / {int(r['n_features'])} 特征"
                             for r in rank_rows) + "。",
        )
    else:
        rank_rows = [{
            "rank": "Feature", "n_taxa": int(counts.shape[0]), "n_features": int(counts.shape[0]),
            "n_assigned": int(counts.shape[0]), "assigned_fraction": 1.0, "n_unassigned": 0,
        }]
        tax_summary = pd.DataFrame(rank_rows)
        b.write_table(
            tax_summary, level, "tables", "taxonomy_summary",
            title="分类单元统计（未提供 taxonomy，按 feature_id）",
            caption=f"未提供 taxonomy 文件：以 {int(counts.shape[0])} 个 feature_id 作为分类单元，"
                    "其他层级注释统计不适用（不伪造）。",
        )
        mapping = taxonomy["mapping"]["Feature"]
        abs_agg = _taxon_abundance(counts[samples], mapping)
        rel_agg = _taxon_abundance(rel[samples], mapping)
        abs_out = abs_agg.reset_index().rename(columns={abs_agg.index.name or "index": "taxon"})
        rel_out = rel_agg.reset_index().rename(columns={rel_agg.index.name or "index": "taxon"})
        b.write_table(abs_out, level, "tables/aggregated", "Feature_absolute",
                      title="Feature 绝对丰度表（按 feature_id 分类单元）",
                      caption=f"未提供 taxonomy，按 feature_id 作为分类单元输出 {int(abs_out.shape[0])} 行。")
        b.write_table(rel_out, level, "tables/aggregated", "Feature_relative",
                      title="Feature 相对丰度表（按 feature_id 分类单元）",
                      caption=f"未提供 taxonomy，按 feature_id 作为分类单元输出 {int(rel_out.shape[0])} 行，每样本合计为 1。")

    _write_text(
        b.package / level / "NOT_APPLICABLE.txt",
        "QZV / denoising 导出不适用：本模块不处理 QIIME2 .qza/.qzv 文件，也不伪造 denoising 统计；"
        "输入为 feature 计数表与样本表。\n",
    )

    # figures for 02
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.hist(prevalence.to_numpy(dtype=float), bins=np.linspace(0, 1, 21), color=theme.color("accent"),
            edgecolor="white", linewidth=0.6)
    ax.set_xlabel("Prevalence (fraction of samples detected)")
    ax.set_ylabel("Number of features")
    ax.set_title(f"Feature prevalence distribution (n={len(prevalence)} features)")
    b.save_figure(
        fig, level, "feature_prevalence_hist", title="特征流行度分布图",
        caption=f"{len(prevalence)} 个过滤后特征的流行度直方图；检出率 >= 50% 的特征 "
                f"{int((prevalence >= 0.5).sum())} 个，检出率 < 10% 的特征 "
                f"{int((prevalence < 0.1).sum())} 个。",
        how_to="横轴为检出该特征的样本比例（0–1），纵轴为特征数；靠左表示仅在少数样本中检出，"
               "靠右表示在多数样本中稳定检出。",
        method="对过滤后计数表逐特征统计计数 > 0 的样本比例并按 20 个等宽区间绘制直方图。",
        params={"n_features": int(len(prevalence))},
        tables=["02.tables.feature_prevalence_distribution"],
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    vals_log = np.log10(np.clip(mean_rel.to_numpy(dtype=float), 1e-12, None))
    ax.hist(vals_log, bins=20, color=theme.color("accent"), edgecolor="white", linewidth=0.6)
    ax.set_xlabel("log10 mean relative abundance")
    ax.set_ylabel("Number of features")
    ax.set_title(f"Feature mean abundance distribution (n={len(vals_log)})")
    b.save_figure(
        fig, level, "feature_abundance_hist", title="特征平均丰度分布图",
        caption=f"{len(vals_log)} 个特征的平均相对丰度 log10 分布；中位数 "
                f"{_fmt(np.median(vals_log), 2)}，范围 {_fmt(vals_log.min(), 2)} 至 {_fmt(vals_log.max(), 2)}。",
        how_to="横轴为 log10 平均相对丰度，纵轴为特征数；用于观察优势特征与稀有特征的数量结构。",
        method="对各特征在所有样本中的相对丰度取均值后取 log10，按 20 个等宽区间绘制直方图。",
        params={"n_features": int(len(vals_log))},
        tables=["02.tables.feature_abundance_distribution"],
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ranks = np.arange(1, len(stats_df) + 1)
    ax.plot(ranks, stats_df["mean_relative"].to_numpy(dtype=float) * 100.0,
            color=theme.color("accent"), lw=1.6)
    ax.set_yscale("log")
    ax.set_xlabel("Rank (by mean relative abundance)")
    ax.set_ylabel("Mean relative abundance (%)")
    ax.set_title(f"Feature rank-abundance curve (n={len(stats_df)})")
    b.save_figure(
        fig, level, "feature_rank_abundance_curve", title="特征秩-丰度曲线",
        caption=f"{len(stats_df)} 个特征按平均相对丰度降序的秩-丰度曲线（纵轴对数刻度）；"
                f"前 10 个特征累计占比 {_fmt(100 * rank_curve['cumulative_relative'].iloc[min(9, len(rank_curve) - 1)], 1)}%。",
        how_to="横轴为特征按平均相对丰度从高到低的排序，纵轴为该特征的平均相对丰度百分比（对数刻度）；"
               "曲线越陡峭说明群落由少数优势特征主导。",
        method="按平均相对丰度降序排列全部过滤后特征并绘制折线图。",
        params={"n_features": int(len(stats_df))},
        tables=["02.tables.feature_rank_curve"],
    )
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    show = top.iloc[::-1]
    ax.barh(range(len(show)), show["mean_relative"].to_numpy(dtype=float) * 100.0,
            color=theme.color("accent"), height=0.72)
    ax.set_yticks(range(len(show)))
    labels = [str(x)[:32] + ("…" if len(str(x)) > 32 else "") for x in show["feature_id"]]
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlabel("Mean relative abundance (%)")
    ax.set_title(f"Top {len(show)} features by mean relative abundance")
    b.save_figure(
        fig, level, "top_features_bar", title=f"丰度前 {len(show)} 特征柱状图",
        caption=f"平均相对丰度前 {len(show)} 个特征；第一名 {top['feature_id'].iloc[0]} 占 "
                f"{_fmt(100 * top['mean_relative'].iloc[0], 2)}%，前 {len(show)} 名合计占 "
                f"{_fmt(100 * top['mean_relative'].sum(), 1)}%。",
        how_to="横轴为平均相对丰度百分比，纵轴为特征名；用于快速识别优势类群。",
        method="取特征统计表中平均相对丰度最高的前 20 个特征，按降序绘制水平柱状图。",
        params={"top_n": int(len(show))},
        tables=["02.tables.top_features"],
    )
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    n_show = len(top_group_df)
    x = np.arange(n_show)
    width = 0.8 / max(len(group_levels), 1)
    for i, g in enumerate(group_levels):
        col = f"mean_relative_{g}"
        if col in top_group_df.columns:
            ax.bar(x + (i - (len(group_levels) - 1) / 2) * width,
                   top_group_df[col].to_numpy(dtype=float) * 100.0, width=width * 0.95,
                   color=colors[g], label=g)
    ax.set_xticks(x)
    ax.set_xticklabels([str(v)[:22] + ("…" if len(str(v)) > 22 else "") for v in top_group_df["feature_id"]],
                       rotation=45, ha="right", fontsize=7.5)
    ax.set_ylabel("Mean relative abundance (%)")
    ax.set_xlabel("Feature")
    ax.set_title("Top 10 features by group")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, "top_features_by_group_bar", title="前 10 特征分组丰度柱状图",
        caption=f"前 {n_show} 个高丰度特征在 {len(group_levels)} 个分组中的平均相对丰度（百分比）；"
                f"分组：{', '.join(group_levels)}。",
        how_to="横轴为特征，纵轴为组内平均相对丰度百分比，不同颜色代表不同分组；"
               "可直观比较同一特征在各组间的丰度差异。",
        method="对前 10 高丰度特征分别计算各分组样本的相对丰度均值并绘制分组柱状图。",
        params={"n_features": n_show, "groups": group_levels},
        tables=["02.tables.top_features_by_group"],
    )
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    ax.scatter(prevalence.to_numpy(dtype=float), vals_log, s=16, color=theme.color("accent"),
               alpha=0.65, linewidths=0)
    ax.set_xlabel("Prevalence (fraction of samples)")
    ax.set_ylabel("log10 mean relative abundance")
    ax.set_title(f"Prevalence vs abundance (n={len(prevalence)} features)")
    rho_prev = 0.0
    if len(prevalence) > 2 and np.ptp(prevalence.to_numpy(dtype=float)) > 0 and np.ptp(vals_log) > 0:
        try:
            rho_prev = float(stats.spearmanr(prevalence.to_numpy(dtype=float), vals_log).statistic)
            if not np.isfinite(rho_prev):
                rho_prev = 0.0
        except Exception:  # noqa: BLE001
            rho_prev = 0.0
    b.save_figure(
        fig, level, "prevalence_abundance_scatter", title="特征流行度-丰度散点图",
        caption=f"{len(prevalence)} 个特征：流行度与 log10 平均相对丰度的散点；"
                f"Spearman 相关 rho={_fmt(rho_prev, 3)}。",
        how_to="横轴为样本检出比例，纵轴为平均相对丰度（对数）；右上角为既常见又高丰度的核心特征，"
               "左上角为仅在少数样本高丰度的特征，右下角为常见但低丰度特征。",
        method="以特征流行度为横轴、log10 平均相对丰度为纵轴绘制散点图并标注 Spearman 相关。",
        params={"n_features": int(len(prevalence))},
        tables=["02.tables.feature_stats"],
    )
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    rank_names = [r["rank"] for r in rank_rows]
    n_taxa_vals = [int(r["n_taxa"]) for r in rank_rows]
    n_feat_vals = [int(r["n_features"]) for r in rank_rows]
    x = np.arange(len(rank_names))
    ax.bar(x - 0.18, n_feat_vals, width=0.34, color=theme.color("down"), label="Features")
    ax.bar(x + 0.18, n_taxa_vals, width=0.34, color=theme.color("accent"), label="Taxa / units")
    ax.set_xticks(x)
    ax.set_xticklabels(rank_names)
    ax.set_ylabel("Count")
    ax.set_title("Taxonomic units per rank")
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    for i, v in enumerate(n_taxa_vals):
        ax.text(i + 0.18, v, str(v), ha="center", va="bottom", fontsize=8)
    b.save_figure(
        fig, level, "taxonomy_rank_summary", title="分类层级汇总图",
        caption="；".join(f"{r['rank']}: {int(r['n_taxa'])} 个分类单元 / {int(r['n_features'])} 个特征"
                         for r in rank_rows)
                + (f"；注释来源 {taxonomy['source']}。" if taxonomy["available"] else
                   "；未提供 taxonomy，特征按 feature_id 作为分类单元（不伪造分类注释）。"),
        how_to="横轴为分类层级，纵轴为数量；蓝色柱为参与注释的特征数，朱红色柱为该层级去重后的分类单元数。",
        method="对 taxonomy 注释按层级统计去重类群数与特征数；无 taxonomy 时以 feature_id 作为唯一分类单元。",
        params={"ranks": rank_names, "taxonomy_available": bool(taxonomy["available"])},
        tables=["02.tables.taxonomy_summary"],
    )

    _write_text(
        b.package / level / "readme.txt",
        "02.FeatureAnalysis：绝对/相对/均一化/稀释特征表、特征统计与分布、分类层级汇总。\n"
        f"- 特征表：absolute（{int(counts.shape[0])}×{len(samples)}）、relative、even（深度 {min_depth}）、"
        f"rarefied（深度 {rarefied_info}）以及 BIOM 1.0 JSON。\n"
        "- 分类注释："
        + (f"使用 {taxonomy['source']}，层级 {taxonomy['ranks']}。" if taxonomy["available"] else
           "未提供 taxonomy 文件：所有分类单元均以 feature_id 表示，未进行任何物种名映射或虚构注释统计。")
        + "\n- qzv/denoising 导出不适用，见 NOT_APPLICABLE.txt。\n",
    )
    return {"summary": {"n_features": int(counts.shape[0]), "even_depth": min_depth,
                        "rarefied_depths": rarefied_info, "taxonomy_tables": tax_tables}}


# --------------------------------------------------------------------------- level 03


def _row_zscore(frame: pd.DataFrame) -> pd.DataFrame:
    values = frame.to_numpy(dtype=float)
    if values.shape[1] > 1:
        mean = values.mean(axis=1, keepdims=True)
        std = values.std(axis=1, ddof=1, keepdims=True)
    else:
        mean = values.mean(axis=1, keepdims=True)
        std = np.zeros_like(mean)
    std = np.where(std <= 1e-12, 1.0, std)
    return pd.DataFrame((values - mean) / std, index=frame.index, columns=frame.columns)


def _heatmap_figure(plt, matrix: np.ndarray, row_labels: list[str], col_labels: list[str],
                    *, cmap: str, title: str, xlabel: str, ylabel: str, color_label: str,
                    center: bool = False):
    fig, ax = plt.subplots(figsize=(max(6.0, min(12.0, 0.035 * matrix.shape[1] + 4.2)),
                                    max(3.8, min(9.0, 0.18 * matrix.shape[0] + 2.6))))
    if center:
        lim = float(np.nanmax(np.abs(matrix))) if matrix.size else 1.0
        lim = lim if lim > 0 else 1.0
        im = ax.imshow(matrix, aspect="auto", cmap=cmap, vmin=-lim, vmax=lim, interpolation="nearest")
    else:
        im = ax.imshow(matrix, aspect="auto", cmap=cmap, interpolation="nearest")
    if matrix.shape[0] <= 40:
        ax.set_yticks(range(matrix.shape[0]))
        ax.set_yticklabels([str(v)[:30] for v in row_labels], fontsize=7)
    else:
        ax.set_yticks([])
    if matrix.shape[1] <= 40:
        ax.set_xticks(range(matrix.shape[1]))
        ax.set_xticklabels([str(v)[:18] for v in col_labels], rotation=90, fontsize=6.5)
    else:
        ax.set_xticks([])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.78, label=color_label)
    return fig


def _top_taxon_table(agg: pd.DataFrame, groups: pd.Series, samples: list[str],
                     group_levels: list[str], k: int) -> pd.DataFrame:
    mean_rel = agg[samples].mean(axis=1)
    top_names = mean_rel.sort_values(ascending=False).head(k).index.tolist()
    rows = []
    for i, taxon in enumerate(top_names, start=1):
        row = {
            "rank": i, "taxon": str(taxon),
            "mean_relative": float(mean_rel.loc[taxon]),
            "sd_relative": float(agg.loc[taxon, samples].std(ddof=1)) if len(samples) > 1 else 0.0,
            "prevalence_fraction": float((agg.loc[taxon, samples] > 0).mean()),
        }
        for g in group_levels:
            sub = [s for s in samples if str(groups[s]) == g]
            row[f"mean_relative_{g}"] = float(agg.loc[taxon, sub].mean()) if sub else 0.0
        rows.append(row)
    return pd.DataFrame(rows)


def _rank_visuals(ctx: dict[str, Any], b: _Builder, rank: str) -> dict[str, Any]:
    level = "03.TaxonVisual"
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    mapping: pd.Series = ctx["taxonomy"]["mapping"][rank]
    rel_agg = _taxon_abundance(ctx["relative"][samples], mapping)
    token = _safe_token(rank)
    plt = _plt()

    top10 = _top_taxon_table(rel_agg, groups, samples, group_levels, min(10, len(rel_agg)))
    b.write_table(
        top10, level, "tables", f"top10_{token}",
        title=f"{rank} 丰度前 {len(top10)} 类群",
        caption=f"按平均相对丰度排序的 {rank} 层级前 {len(top10)} 个分类单元（共 {len(rel_agg)} 个）；"
                f"第一名为 {top10['taxon'].iloc[0]}（均值 {_fmt(top10['mean_relative'].iloc[0], 4)}）。"
                if len(top10) else f"{rank} 层级无分类单元。",
    )
    top20 = None
    if len(rel_agg) > 10:
        top20 = _top_taxon_table(rel_agg, groups, samples, group_levels, min(20, len(rel_agg)))
        b.write_table(
            top20, level, "tables", f"top20_{token}",
            title=f"{rank} 丰度前 {len(top20)} 类群",
            caption=f"{rank} 层级前 {len(top20)} 个分类单元（K=20 组合），累计平均相对丰度 "
                    f"{_fmt(top20['mean_relative'].sum() * 100.0, 1)}%。",
        )
    group_rows = []
    for i, row in top10.iterrows():
        group_sum = sum(float(row.get(f"mean_relative_{g}", 0.0)) for g in group_levels)
        for g in group_levels:
            val = float(row.get(f"mean_relative_{g}", 0.0))
            group_rows.append({
                "taxon": str(row["taxon"]), "group": g,
                "mean_relative": val,
                "share_within_taxon": val / group_sum if group_sum > 0 else 0.0,
                "overall_rank": int(i) + 1,
            })
    group_top = pd.DataFrame(group_rows)
    b.write_table(
        group_top, level, "tables", f"group_top10_{token}",
        title=f"{rank} 前 10 类群分组均值（长表）",
        caption=f"{rank} 层级前 {len(top10)} 类群 × {len(group_levels)} 个分组的长表（共 {len(group_top)} 行），"
                "含各组平均相对丰度及该组在该类群中的占比。",
    )

    def _bar_figure(table: pd.DataFrame, name: str, k_label: int, by_group: bool) -> None:
        if table.empty:
            return
        fig, ax = plt.subplots(figsize=(7.0, 4.8))
        show = table.iloc[::-1]
        if not by_group:
            values = show["mean_relative"].to_numpy(dtype=float) * 100.0
            ax.barh(range(len(show)), values, color=theme.color("accent"), height=0.72)
            ax.set_xlabel("Mean relative abundance (%)")
            xmax = float(values.max()) if values.size else 1.0
            for i, v in enumerate(values):
                ax.text(v + xmax * 0.01, i, f"{v:.2f}", va="center", fontsize=7)
            caption = (f"{rank} 层级平均相对丰度前 {len(show)} 个分类单元（K={k_label}）；"
                       f"第一名 {table['taxon'].iloc[0]} 占 {_fmt(100 * table['mean_relative'].iloc[0], 2)}%。")
            method = (f"按 {rank} 汇总相对丰度并取样本均值排序，取前 {len(show)} 个绘制水平柱状图。")
        else:
            y = np.arange(len(show))
            height = 0.8 / max(len(group_levels), 1)
            for i, g in enumerate(group_levels):
                col = f"mean_relative_{g}"
                if col not in show.columns:
                    continue
                vals = show[col].to_numpy(dtype=float) * 100.0
                ax.barh(y + (i - (len(group_levels) - 1) / 2) * height, vals,
                        height=height * 0.95, color=colors[g], label=g)
            ax.set_yticks(y)
            ax.set_yticklabels([str(v)[:28] for v in show["taxon"]], fontsize=7.5)
            ax.set_xlabel("Mean relative abundance (%)")
            ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
            caption = (f"{rank} 层级前 {len(show)} 个分类单元（K={k_label}）在 {len(group_levels)} 个分组中的"
                       f"平均相对丰度；分组：{', '.join(group_levels)}。")
            method = (f"按 {rank} 汇总相对丰度，取总体均值前 {len(show)} 个分类单元，"
                      "分别计算组内均值并绘制分组水平柱状图。")
        ax.set_yticks(range(len(show)))
        ax.set_yticklabels([str(v)[:30] for v in show["taxon"]], fontsize=7.5)
        ax.set_title(f"{rank} top {len(show)} taxa" + (" by group" if by_group else ""))
        b.save_figure(
            fig, level, name,
            title=f"{rank} 前 {len(show)} 类群{'分组' if by_group else ''}丰度图",
            caption=caption,
            how_to="横轴为平均相对丰度百分比，纵轴为分类单元；分组图中颜色代表分组，可比较类群组成差异。",
            method=method,
            params={"rank": rank, "top_n": int(len(show)), "groups": group_levels},
            tables=[f"03.tables.group_top10_{token}" if by_group else
                    (f"03.tables.top10_{token}" if k_label <= 10 else f"03.tables.top20_{token}")],
        )

    _bar_figure(top10, f"taxa_bar_top10_{token}", 10, by_group=False)
    if top20 is not None:
        _bar_figure(top20, f"taxa_bar_top20_{token}", 20, by_group=False)
    _bar_figure(top10, f"taxa_bar_group_top10_{token}", 10, by_group=True)

    # sample x top taxa matrices
    top_n = min(20, len(rel_agg))
    top_order = rel_agg.mean(axis=1).sort_values(ascending=False, kind="mergesort").head(top_n).index.tolist()
    mat_rel = rel_agg.loc[top_order]
    # order samples by group order (stable), then original order
    sample_order = [s for g in group_levels for s in samples if str(groups[s]) == g]
    if len(sample_order) != len(samples):
        sample_order = list(samples)
    mat_rel_ord = mat_rel[sample_order]
    z_full = _row_zscore(mat_rel)
    mat_z_ord = z_full[sample_order]

    rel_table = mat_rel_ord.reset_index().rename(columns={mat_rel_ord.index.name or "index": "taxon"})
    rel_table.insert(0, "rank", rank)
    b.write_table(
        rel_table, level, "tables", f"matrix_relative_{token}",
        title=f"{rank} 前 {top_n} 类群×样本相对丰度矩阵",
        caption=f"{rank} 层级前 {top_n} 个分类单元 × {len(samples)} 个样本的相对丰度矩阵（样本按分组排列）。",
    )
    z_table = mat_z_ord.reset_index().rename(columns={mat_z_ord.index.name or "index": "taxon"})
    z_table.insert(0, "rank", rank)
    b.write_table(
        z_table, level, "tables", f"matrix_zscore_{token}",
        title=f"{rank} 前 {top_n} 类群×样本 z-score 矩阵",
        caption=f"{rank} 层级前 {top_n} 个分类单元的按行 z-score（均值 0、标准差 1）× {len(samples)} 个样本。",
    )

    # relative heatmap figure
    fig = _heatmap_figure(
        plt, mat_rel_ord.to_numpy(dtype=float), top_order, sample_order,
        cmap=theme.continuous_cmap(), title=f"{rank} top {top_n} taxa relative abundance",
        xlabel=f"Samples ordered by group (n={len(samples)})", ylabel=f"{rank} taxon",
        color_label="Relative abundance", center=False,
    )
    b.save_figure(
        fig, level, f"taxa_heatmap_relative_{token}", title=f"{rank} 类群相对丰度热图",
        caption=f"{rank} 层级前 {top_n} 个分类单元在 {len(samples)} 个样本中的相对丰度热图；"
                f"按分组顺序（{', '.join(group_levels)}）排列样本，色阶上限 {_fmt(float(mat_rel_ord.to_numpy().max()), 4)}。",
        how_to="行表示分类单元、列表示样本，颜色越深表示相对丰度越高；同组样本排列在一起便于观察组间组成差异。",
        method=f"按 {rank} 聚合相对丰度，取平均丰度前 {top_n} 个类群，样本按分组顺序排列后用连续色板 imshow 绘制。",
        params={"rank": rank, "top_n": top_n, "n_samples": len(samples)},
        tables=[f"03.tables.matrix_relative_{token}"],
    )
    # z-score heatmap figure
    fig = _heatmap_figure(
        plt, mat_z_ord.to_numpy(dtype=float), top_order, sample_order,
        cmap=theme.diverging_cmap(), title=f"{rank} top {top_n} taxa row z-score",
        xlabel=f"Samples ordered by group (n={len(samples)})", ylabel=f"{rank} taxon",
        color_label="Row z-score", center=True,
    )
    b.save_figure(
        fig, level, f"taxa_heatmap_zscore_{token}", title=f"{rank} 类群 z-score 热图",
        caption=f"{rank} 层级前 {top_n} 个分类单元的按行 z-score 热图（{len(samples)} 个样本）；"
                "红色表示高于该分类单元跨样本均值，蓝色表示低于均值。",
        how_to="颜色以 0 为中心（发散色板蓝-白-红）：红为该类群相对丰度高于自身均值，蓝为低于均值；"
               "消除类群本底丰度差异后更易比较样本间模式。",
        method=f"对前 {top_n} 个 {rank} 分类单元的相对丰度按行计算 z-score，样本按分组排列后用发散色板绘制。",
        params={"rank": rank, "top_n": top_n, "n_samples": len(samples)},
        tables=[f"03.tables.matrix_zscore_{token}"],
    )

    # clustered heatmap (taxa and samples average linkage euclidean on z-score)
    z_values = z_full.to_numpy(dtype=float)
    if z_values.shape[0] >= 2:
        try:
            taxa_order = leaves_list(linkage(z_values, method="average", metric="euclidean"))
        except Exception:  # noqa: BLE001
            taxa_order = np.arange(z_values.shape[0])
    else:
        taxa_order = np.arange(z_values.shape[0])
    if z_values.shape[1] >= 2:
        try:
            sample_cluster = leaves_list(linkage(z_values.T, method="average", metric="euclidean"))
        except Exception:  # noqa: BLE001
            sample_cluster = np.arange(z_values.shape[1])
    else:
        sample_cluster = np.arange(z_values.shape[1])
    clustered = z_values[np.ix_(taxa_order, sample_cluster)]
    cluster_rows = []
    for pos, idx in enumerate(taxa_order, start=1):
        cluster_rows.append({"type": "taxon", "position": int(pos), "name": str(mat_rel.index[idx])})
    for pos, idx in enumerate(sample_cluster, start=1):
        cluster_rows.append({"type": "sample", "position": int(pos), "name": str(mat_rel.columns[idx])})
    b.write_table(
        pd.DataFrame(cluster_rows), level, "tables", f"cluster_order_{token}",
        title=f"{rank} 聚类热图行列顺序",
        caption=f"{rank} 前 {top_n} 类群与 {len(samples)} 个样本经平均连锁层次聚类后的叶序（共 {len(cluster_rows)} 行）。",
    )
    fig = _heatmap_figure(
        plt, clustered, [str(mat_rel.index[i]) for i in taxa_order],
        [str(mat_rel.columns[i]) for i in sample_cluster],
        cmap=theme.diverging_cmap(), title=f"{rank} clustered z-score heatmap",
        xlabel="Samples (clustered)", ylabel=f"{rank} taxon (clustered)",
        color_label="Row z-score", center=True,
    )
    b.save_figure(
        fig, level, f"taxa_clustered_heatmap_{token}", title=f"{rank} 聚类热图",
        caption=f"{rank} 层级前 {top_n} 个分类单元与 {len(samples)} 个样本的 z-score 层次聚类热图；"
                "使用欧氏距离与平均连锁（UPGMA）聚类，行/列顺序见 cluster_order 表。",
        how_to="行列均按聚类顺序排列，颜色为行 z-score；相邻的行/列表示丰度模式相似，可识别共变类群与样本分群。",
        method=f"对 {rank} 前 {top_n} 类群相对丰度的行 z-score 矩阵分别在行、列方向做欧氏距离 + average linkage 层次聚类。",
        params={"rank": rank, "top_n": top_n, "linkage": "average", "metric": "euclidean"},
        tables=[f"03.tables.cluster_order_{token}", f"03.tables.matrix_zscore_{token}"],
    )

    # sample PCA on Hellinger-transformed taxon table
    rel_vals = rel_agg[samples].T.to_numpy(dtype=float)  # samples x taxa
    hell = np.sqrt(np.clip(rel_vals, 0.0, None))
    pca_res = _pca_matrix(hell, n_components=min(5, max(1, min(hell.shape) - 1)))
    n_pc = pca_res["coords"].shape[1]
    pca_rows = []
    for i, sample in enumerate(samples):
        row = {"sample": str(sample), "group": str(groups[sample])}
        for c in range(n_pc):
            row[f"PC{c + 1}"] = float(pca_res["coords"][i, c])
        pca_rows.append(row)
    pca_df = pd.DataFrame(pca_rows)
    b.write_table(
        pca_df, level, "tables", f"taxa_pca_samples_{token}",
        title=f"{rank} 样本 PCA 坐标（Hellinger）",
        caption=f"{rank} 层级相对丰度经 Hellinger 变换后的样本 PCA 坐标（{len(samples)} 个样本，{n_pc} 个主成分）；"
                f"PC1 解释 {_fmt(100 * pca_res['variance'][0] if pca_res['variance'].size else 0.0, 1)}%。",
    )
    var_df = pd.DataFrame({
        "axis": [f"PC{c + 1}" for c in range(n_pc)],
        "variance_ratio": [float(v) for v in pca_res["variance"]],
        "variance_percent": [float(100 * v) for v in pca_res["variance"]],
        "cumulative_percent": list(np.cumsum(pca_res["variance"]) * 100.0),
    })
    b.write_table(
        var_df, level, "tables", f"taxa_pca_variance_{token}",
        title=f"{rank} 样本 PCA 方差解释",
        caption=f"{rank} 样本 PCA 共 {n_pc} 个主成分；PC1={_fmt(var_df['variance_percent'].iloc[0], 1)}%、"
                f"PC2={_fmt(var_df['variance_percent'].iloc[1] if len(var_df) > 1 else 0.0, 1)}%。",
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    if n_pc >= 2:
        for g in group_levels:
            mask = [str(groups[s]) == g for s in samples]
            ax.scatter(pca_res["coords"][mask, 0], pca_res["coords"][mask, 1], s=theme.marker("point"),
                       color=colors[g], alpha=0.85, label=f"{g} (n={int(sum(mask))})", linewidths=0)
        ax.set_xlabel(f"PC1 ({_fmt(100 * pca_res['variance'][0], 1)}%)")
        ax.set_ylabel(f"PC2 ({_fmt(100 * pca_res['variance'][1], 1)}%)")
    else:
        ax.scatter(pca_res["coords"][:, 0], np.zeros(len(samples)), color=theme.color("accent"))
        ax.set_xlabel("PC1")
    ax.set_title(f"{rank} sample PCA (Hellinger)")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, f"taxa_pca_samples_{token}", title=f"{rank} 样本 PCA 图",
        caption=f"{rank} 层级 {len(rel_agg)} 个分类单元的 Hellinger 变换样本 PCA（n={len(samples)}）；"
                f"PC1 解释 {_fmt(100 * pca_res['variance'][0] if pca_res['variance'].size else 0.0, 1)}% 方差，"
                f"PC2 解释 {_fmt(100 * pca_res['variance'][1] if pca_res['variance'].size > 1 else 0.0, 1)}%。",
        how_to="每个点为一个样本，颜色代表分组；点之间距离反映群落组成差异，坐标轴括号内为该主成分解释的方差比例。",
        method=f"按 {rank} 汇总相对丰度，对样本做 Hellinger 变换后执行 PCA（sklearn, full SVD）。",
        params={"rank": rank, "n_taxa": int(len(rel_agg)), "n_samples": len(samples)},
        tables=[f"03.tables.taxa_pca_samples_{token}", f"03.tables.taxa_pca_variance_{token}"],
    )

    # taxa PCA (taxa x samples profiles)
    taxa_profiles = rel_agg[samples].to_numpy(dtype=float)
    taxa_pca = _pca_matrix(taxa_profiles, n_components=min(5, max(1, min(taxa_profiles.shape) - 1)))
    t_npc = taxa_pca["coords"].shape[1]
    taxa_pc_rows = []
    mean_rel_all = rel_agg[samples].mean(axis=1)
    for i, taxon in enumerate(rel_agg.index):
        row = {"taxon": str(taxon), "mean_relative": float(mean_rel_all.iloc[i])}
        for c in range(t_npc):
            row[f"PC{c + 1}"] = float(taxa_pca["coords"][i, c])
        taxa_pc_rows.append(row)
    taxa_pc_df = pd.DataFrame(taxa_pc_rows).sort_values("mean_relative", ascending=False, kind="mergesort")
    b.write_table(
        taxa_pc_df, level, "tables", f"taxa_pca_taxa_{token}",
        title=f"{rank} 分类单元 PCA 坐标",
        caption=f"{rank} 层级 {len(rel_agg)} 个分类单元在样本间丰度谱的 PCA 坐标；"
                f"PC1 解释 {_fmt(100 * taxa_pca['variance'][0] if taxa_pca['variance'].size else 0.0, 1)}%。",
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    if t_npc >= 2:
        sc = ax.scatter(taxa_pca["coords"][:, 0], taxa_pca["coords"][:, 1],
                        c=np.log10(np.clip(mean_rel_all.to_numpy(dtype=float), 1e-12, None)),
                        cmap=theme.continuous_cmap(), s=theme.marker("point"), linewidths=0)
        fig.colorbar(sc, ax=ax, shrink=0.78, label="log10 mean relative abundance")
        ax.set_xlabel(f"PC1 ({_fmt(100 * taxa_pca['variance'][0], 1)}%)")
        ax.set_ylabel(f"PC2 ({_fmt(100 * taxa_pca['variance'][1], 1)}%)")
    else:
        ax.scatter(taxa_pca["coords"][:, 0], np.zeros(len(rel_agg)), color=theme.color("accent"))
        ax.set_xlabel("PC1")
    ax.set_title(f"{rank} taxa PCA profile")
    b.save_figure(
        fig, level, f"taxa_pca_taxa_{token}", title=f"{rank} 分类单元 PCA 图",
        caption=f"{rank} 层级 {len(rel_agg)} 个分类单元按样本丰度谱的 PCA；"
                f"PC1 解释 {_fmt(100 * taxa_pca['variance'][0] if taxa_pca['variance'].size else 0.0, 1)}%，"
                "点颜色为 log10 平均相对丰度。",
        how_to="每个点为一个分类单元，位置反映其在不同样本间的丰度模式相似性；颜色深浅表示平均相对丰度高低。",
        method=f"对 {rank} 层级分类单元×样本相对丰度矩阵按分类单元做 PCA（中心化，full SVD）。",
        params={"rank": rank, "n_taxa": int(len(rel_agg))},
        tables=[f"03.tables.taxa_pca_taxa_{token}"],
    )
    return {"rank": rank, "n_taxa": int(len(rel_agg)), "top_taxa": top10["taxon"].tolist() if len(top10) else []}


def _get_distances(ctx: dict[str, Any]) -> dict[str, np.ndarray]:
    if "_distances" not in ctx:
        ctx["_distances"] = _distance_matrices(ctx["counts"])
    return ctx["_distances"]


def _draw_tree_figure(plt, branches: list[tuple[float, float, float, float]], labels: list[tuple[float, float, str]],
                      *, title: str, xlabel: str, ylabel: str, label_size: float = 6.5):
    fig, ax = plt.subplots(figsize=(max(6.4, min(12.0, 0.05 * max(len(labels), 1) + 4.0)), 4.6))
    for x0, y0, x1, y1 in branches:
        ax.plot([x0, x0], [y1, y0], color=theme.color("spine"), lw=0.7)
        ax.plot([x0, x1], [y1, y1], color=theme.color("spine"), lw=0.7)
    if labels:
        xs = [lab[0] for lab in labels]
        ys = [lab[1] for lab in labels]
        ax.scatter(xs, ys, s=8, color=theme.color("accent"), zorder=3, linewidths=0)
        if len(labels) <= 80:
            for x, y, text in labels:
                ax.text(x, y - 0.02, str(text)[:26], rotation=90, ha="center", va="top",
                        fontsize=label_size, color=theme.color("ink"))
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_xticks([])
    return fig


def _draw_dendrogram(plt, link, leaf_names: list[str], *, title: str, ylabel: str):
    from scipy.cluster.hierarchy import dendrogram

    n = len(leaf_names)
    fig, ax = plt.subplots(figsize=(max(6.4, min(12.0, 0.045 * n + 4.0)), 4.6))
    if link is None or len(link) == 0 or n < 2:
        ax.text(0.5, 0.5, "Not enough items for clustering", ha="center", va="center",
                transform=ax.transAxes, color=theme.color("muted"))
        ax.set_xticks([])
        ax.set_yticks([])
    else:
        labels = leaf_names if n <= 60 else None
        dendrogram(link, ax=ax, labels=labels, no_labels=(n > 60), leaf_rotation=90,
                   leaf_font_size=6, color_threshold=0,
                   above_threshold_color=theme.color("spine"),
                   link_color_func=lambda _k: theme.color("spine"))
    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.set_xlabel(f"Samples / features (n={n})")
    fig.tight_layout()
    return fig


def _level_taxon_visual(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "03.TaxonVisual"
    plt = _plt()
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    counts: pd.DataFrame = ctx["counts"]
    relative: pd.DataFrame = ctx["relative"]
    taxonomy = ctx["taxonomy"]
    rank_summaries = []
    for rank in taxonomy["ranks"]:
        rank_summaries.append(_rank_visuals(ctx, b, rank))

    dists = _get_distances(ctx)
    bc = dists["bray_curtis"]

    # sample UPGMA tree
    sample_names = list(samples)
    if len(sample_names) >= 2:
        try:
            sample_link = linkage(squareform(bc, checks=False), method="average")
        except Exception:  # noqa: BLE001
            sample_link = None
    else:
        sample_link = None
    fig = _draw_dendrogram(plt, sample_link, sample_names,
                           title=f"Sample UPGMA cluster tree (Bray-Curtis, n={len(sample_names)})",
                           ylabel="Bray-Curtis distance")
    b.save_figure(
        fig, level, "sample_upgma_tree", title="样本 UPGMA 层次聚类树",
        caption=f"{len(sample_names)} 个样本基于 Bray-Curtis 距离的 UPGMA（average linkage）聚类树；"
                f"分组 {len(group_levels)} 个（{', '.join(group_levels)}）。",
        how_to="树叶为样本，分支高度为 Bray-Curtis 距离；距离越小表示群落组成越相似，"
               "相邻聚集的样本通常属于同一分组或具有相似群落结构。",
        method="对过滤后计数表计算 Bray-Curtis 距离，使用平均连锁（UPGMA）构建层次聚类树；"
               "样本数 > 60 时隐藏叶标签以避免重叠。",
        params={"n_samples": len(sample_names), "metric": "bray_curtis", "linkage": "average"},
        tables=["03.tables.sample_upgma_merges", "03.tables.sample_upgma_order"],
    )
    if sample_link is not None:
        merge_rows = []
        for step, row in enumerate(sample_link, start=1):
            a, c, dist, size = int(row[0]), int(row[1]), float(row[2]), int(row[3])
            def _label(idx: int) -> str:
                return sample_names[idx] if idx < len(sample_names) else f"cluster_{idx - len(sample_names) + 1}"
            merge_rows.append({
                "step": step, "cluster_a": _label(a), "cluster_b": _label(c),
                "distance": dist, "size": size,
            })
        b.write_table(
            pd.DataFrame(merge_rows), level, "tables", "sample_upgma_merges",
            title="样本 UPGMA 合并记录",
            caption=f"{len(merge_rows)} 次聚类合并（{len(sample_names)} 个样本），最终合并距离 "
                    f"{_fmt(merge_rows[-1]['distance'], 4)}。",
        )
        leaf_order = leaves_list(sample_link)
    else:
        b.write_table(
            pd.DataFrame(columns=["step", "cluster_a", "cluster_b", "distance", "size"]),
            level, "tables", "sample_upgma_merges",
            title="样本 UPGMA 合并记录",
            caption="样本数不足 2，无法进行层次聚类（0 次合并）。",
        )
        leaf_order = list(range(len(sample_names)))
    order_df = pd.DataFrame({
        "sample": [sample_names[i] for i in leaf_order],
        "group": [str(groups[sample_names[i]]) for i in leaf_order],
        "upgma_order": np.arange(1, len(leaf_order) + 1),
    })
    b.write_table(
        order_df, level, "tables", "sample_upgma_order",
        title="样本 UPGMA 叶序",
        caption=f"{len(order_df)} 个样本在 UPGMA 树上的叶序及分组（从 1 开始）。",
    )

    # feature clustering tree (top 50 features)
    mean_rel = relative[samples].mean(axis=1)
    top_feat = mean_rel.sort_values(ascending=False, kind="mergesort").head(min(50, len(counts))).index.tolist()
    feat_names = [str(f) for f in top_feat]
    feature_link = None
    if len(top_feat) >= 2:
        profiles = relative.loc[top_feat, samples].to_numpy(dtype=float)
        try:
            fdist = pdist(profiles, metric="braycurtis")
            fdist = np.nan_to_num(fdist, nan=0.0, posinf=0.0, neginf=0.0)
            feature_link = linkage(fdist, method="average")
        except Exception:  # noqa: BLE001
            feature_link = None
    fig = _draw_dendrogram(plt, feature_link, feat_names,
                           title=f"Feature hierarchical clustering tree (top {len(feat_names)} features, Bray-Curtis)",
                           ylabel="Bray-Curtis distance")
    b.save_figure(
        fig, level, "feature_upgma_tree", title="特征层次聚类树",
        caption=f"平均相对丰度前 {len(feat_names)} 个特征基于跨样本丰度谱的 Bray-Curtis 距离与 UPGMA 聚类树；"
                f"共 {len(samples)} 个样本参与距离计算。"
                + ("" if taxonomy["available"] else " 未提供 taxonomy，因此这是特征聚类树而非分类系统树。"),
        how_to="树叶为特征（或未提供 taxonomy 时的 feature_id），分支高度为 Bray-Curtis 距离；"
               "相邻聚集的特征在样本间具有相似的丰度分布。",
        method="取平均相对丰度前 50 个特征，以其在样本中的相对丰度谱计算 Bray-Curtis 距离，"
               "平均连锁层次聚类；未提供 taxonomy 时明确标注为特征聚类树。",
        params={"n_features": len(feat_names), "metric": "bray_curtis", "linkage": "average"},
        tables=["03.tables.feature_upgma_merges", "03.tables.feature_upgma_order"],
    )
    if feature_link is not None:
        fmerge = []
        for step, row in enumerate(feature_link, start=1):
            a, c, dist, size = int(row[0]), int(row[1]), float(row[2]), int(row[3])
            def _flabel(idx: int) -> str:
                return feat_names[idx] if idx < len(feat_names) else f"cluster_{idx - len(feat_names) + 1}"
            fmerge.append({"step": step, "cluster_a": _flabel(a), "cluster_b": _flabel(c),
                           "distance": dist, "size": size})
        b.write_table(
            pd.DataFrame(fmerge), level, "tables", "feature_upgma_merges",
            title="特征 UPGMA 合并记录",
            caption=f"{len(fmerge)} 次特征聚类合并（{len(feat_names)} 个特征），最终合并距离 "
                    f"{_fmt(fmerge[-1]['distance'], 4)}。",
        )
        f_leaf = leaves_list(feature_link)
    else:
        b.write_table(
            pd.DataFrame(columns=["step", "cluster_a", "cluster_b", "distance", "size"]),
            level, "tables", "feature_upgma_merges",
            title="特征 UPGMA 合并记录",
            caption="特征数不足 2，无法进行层次聚类（0 次合并）。",
        )
        f_leaf = list(range(len(feat_names)))
    f_order = pd.DataFrame({
        "feature_id": [feat_names[i] for i in f_leaf],
        "mean_relative": [float(mean_rel.loc[top_feat[i]]) for i in f_leaf],
        "hclust_order": np.arange(1, len(f_leaf) + 1),
    })
    b.write_table(
        f_order, level, "tables", "feature_upgma_order",
        title="特征聚类叶序",
        caption=f"{len(f_order)} 个特征在层次聚类树上的叶序及平均相对丰度。",
    )

    # taxonomy hierarchy tree (only when real taxonomy ranks exist)
    tax_tree_summary = {"available": False}
    if taxonomy["available"] and len(taxonomy["ranks"]) >= 1:
        edge_rows = []
        root = "Root"
        prev_nodes: dict[str, str] = {}
        for depth, rank in enumerate(taxonomy["ranks"]):
            mapping = taxonomy["mapping"][rank]
            grouped = pd.DataFrame({
                "feature_id": mapping.index,
                "taxon": mapping.values,
                "mean_relative": [float(mean_rel.get(fid, 0.0)) for fid in mapping.index],
            })
            agg = grouped.groupby("taxon", sort=True).agg(
                n_features=("feature_id", "nunique"), mean_relative_sum=("mean_relative", "sum")).reset_index()
            if depth == 0:
                parents = {str(t): root for t in agg["taxon"]}
            else:
                prev_rank = taxonomy["ranks"][depth - 1]
                prev_map = taxonomy["mapping"][prev_rank]
                parents = {}
                for fid in mapping.index:
                    parents[str(mapping.get(fid, "Unassigned"))] = str(prev_map.get(fid, "Unassigned"))
            for _, row in agg.iterrows():
                child = str(row["taxon"])
                parent = parents.get(child, root)
                edge_rows.append({
                    "parent": parent, "child": child, "rank": rank, "depth": int(depth),
                    "n_features": int(row["n_features"]),
                    "mean_relative_sum": float(row["mean_relative_sum"]),
                })
            prev_nodes = {str(t): str(t) for t in agg["taxon"]}
        edges_df = pd.DataFrame(edge_rows)
        b.write_table(
            edges_df, level, "tables", "taxonomy_tree_edges",
            title="分类系统树边表",
            caption=f"依据 taxonomy 构建 {len(taxonomy['ranks'])} 个层级（{', '.join(taxonomy['ranks'])}）的"
                    f"分类树，共 {len(edges_df)} 条父子边、{edges_df['child'].nunique()} 个节点。",
        )
        # simple layered tree layout
        levels_nodes: list[list[str]] = [["Root"]]
        for depth, rank in enumerate(taxonomy["ranks"]):
            sub = edges_df[edges_df["depth"] == depth]
            levels_nodes.append(list(dict.fromkeys(sub["child"].tolist())))
        children_map: dict[str, list[str]] = {}
        for _, row in edges_df.iterrows():
            children_map.setdefault(str(row["parent"]), []).append(str(row["child"]))
        leaf_x: dict[str, float] = {}
        leaf_counter = 0

        def _assign(node: str, depth: int) -> float:
            nonlocal leaf_counter
            kids = children_map.get(node, [])
            if depth >= len(taxonomy["ranks"]) or not kids:
                leaf_x[node] = float(leaf_counter)
                leaf_counter += 1
                return leaf_x[node]
            xs = [_assign(kid, depth + 1) for kid in kids]
            leaf_x[node] = float(np.mean(xs))
            return leaf_x[node]

        _assign("Root", 0)
        fig, ax = plt.subplots(figsize=(max(6.4, min(14.0, 0.28 * max(leaf_counter, 1) + 3.5)), 4.2))
        for _, row in edges_df.iterrows():
            parent, child = str(row["parent"]), str(row["child"])
            depth = int(row["depth"])
            if parent in leaf_x and child in leaf_x:
                ax.plot([leaf_x[parent], leaf_x[parent], leaf_x[child]],
                        [depth, depth + 1, depth + 1], color=theme.color("spine"), lw=0.6)
        node_x = []; node_y = []; node_sizes = []
        palette = theme.categorical_palette()
        node_depth_x: dict[tuple[int, str], float] = {}
        for d, nodes in enumerate(levels_nodes):
            for n in nodes:
                if n in leaf_x:
                    node_depth_x[(d, n)] = leaf_x[n]
                    node_x.append(leaf_x[n]); node_y.append(d); node_sizes.append(18 if d else 30)
        if node_x:
            colors_nodes = [palette[int(y) % len(palette)] for y in node_y]
            ax.scatter(node_x, node_y, s=node_sizes, c=colors_nodes, zorder=3, linewidths=0)
        if leaf_counter <= 32:
            for i in range(leaf_counter):
                leaf_node = next((n for n, x in leaf_x.items() if x == i and not children_map.get(n)), None)
                if leaf_node:
                    ax.text(i, len(taxonomy["ranks"]) + 0.12, str(leaf_node)[:22], rotation=90,
                            ha="center", va="bottom", fontsize=6.5, color=theme.color("ink"))
        ax.set_yticks(range(len(taxonomy["ranks"]) + 1))
        ax.set_yticklabels(["Root"] + list(taxonomy["ranks"]))
        ax.set_xticks([])
        ax.set_xlabel("Taxa (ordered by hierarchy)")
        ax.set_title(f"Taxonomy hierarchy tree ({len(taxonomy['ranks'])} ranks, {edges_df['child'].nunique()} nodes)")
        b.save_figure(
            fig, level, "taxonomy_tree", title="分类系统树",
            caption=f"根据 taxonomy 的 {len(taxonomy['ranks'])} 个层级（{', '.join(taxonomy['ranks'])}）"
                    f"绘制分类层级树：共 {edges_df['child'].nunique()} 个分类节点、{len(edges_df)} 条父子边；"
                    f"末级分类单元 {leaf_counter} 个。",
            how_to="顶层为 Root，向下依次为各分类层级；连线表示从属关系，同一父节点下的分支属于同一上级分类。",
            method="按 taxonomy 表逐特征读取各层级名称，构建 parent→child 边表并采用分层树布局绘制。",
            params={"ranks": list(taxonomy["ranks"]), "n_edges": int(len(edges_df))},
            tables=["03.tables.taxonomy_tree_edges"],
        )
        tax_tree_summary = {"available": True, "n_edges": int(len(edges_df)),
                            "n_nodes": int(edges_df["child"].nunique()), "leaf_count": int(leaf_counter)}

    # Venn / common / unique across groups
    counts_all = counts[samples]
    presence_rows = []
    presence_flags: dict[str, pd.Series] = {}
    for g in group_levels:
        sub = [s for s in samples if str(groups[s]) == g]
        n_present = (counts_all[sub] > 0).sum(axis=1)
        frac = n_present / max(len(sub), 1)
        flag = (frac >= PREVALENCE_SHARE_THRESHOLD) & (n_present >= 1)
        presence_flags[g] = flag
        for fid in counts_all.index:
            presence_rows.append({
                "feature_id": str(fid), "group": g, "n_samples_group": int(len(sub)),
                "n_present": int(n_present.loc[fid]), "prevalence": float(frac.loc[fid]),
                "present": bool(flag.loc[fid]),
            })
    presence_df = pd.DataFrame(presence_rows)
    b.write_table(
        presence_df, level, "tables", "group_feature_presence",
        title="分组特征检出/共有判定",
        caption=f"{len(counts_all)} 个特征 × {len(group_levels)} 个分组的检出情况；"
                f"判定为 present 的阈值为组内检出比例 >= {PREVALENCE_SHARE_THRESHOLD:.0%} 且至少 1 个样本检出。",
    )

    pattern_map: dict[str, list[str]] = {}
    for fid in counts_all.index:
        members = [g for g in group_levels if bool(presence_flags[g].loc[fid])]
        key = "|".join(members) if members else "none"
        pattern_map.setdefault(key, []).append(str(fid))
    pattern_rows = []
    for key, feats in pattern_map.items():
        pattern_rows.append({
            "pattern": key,
            "n_groups": 0 if key == "none" else len(key.split("|")),
            "n_features": len(feats),
            "features": ";".join(sorted(feats)),
        })
    pattern_df = pd.DataFrame(pattern_rows).sort_values(
        ["n_features", "pattern"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    b.write_table(
        pattern_df, level, "tables", "feature_sharing_patterns",
        title="特征分组共享模式（共有/特有）",
        caption="；".join(f"{r['pattern']}: {int(r['n_features'])} 个"
                         for _, r in pattern_df.head(8).iterrows()) + "。",
    )

    region_rows = []
    if len(group_levels) == 2:
        sets = {g: set(counts_all.index[presence_flags[g].to_numpy()]) for g in group_levels}
        a, c = group_levels
        region_spec = [
            (f"only_{a}", sets[a] - sets[c]), (f"only_{c}", sets[c] - sets[a]),
            ("shared", sets[a] & sets[c]),
            ("neither", set(counts_all.index) - (sets[a] | sets[c])),
        ]
        for label, members in region_spec:
            region_rows.append({"region": label, "n_features": len(members)})
    elif len(group_levels) == 3:
        sets = {g: set(counts_all.index[presence_flags[g].to_numpy()]) for g in group_levels}
        a, c, d = group_levels
        universe = set(counts_all.index)
        for ga in (True, False):
            for gb in (True, False):
                for gc in (True, False):
                    names = [g for g, flag in ((a, ga), (c, gb), (d, gc)) if flag]
                    members = universe.copy()
                    for g, flag in ((a, ga), (c, gb), (d, gc)):
                        members = members & sets[g] if flag else members - sets[g]
                    region_rows.append({
                        "region": "&".join(names) if names else "none", "n_features": len(members)})
    else:
        sets = {g: set(counts_all.index[presence_flags[g].to_numpy()]) for g in group_levels}
        universe = set(counts_all.index)
        core = set.intersection(*sets.values()) if sets else set()
        shared_ge2 = {fid for fid in universe if sum(fid in sets[g] for g in group_levels) >= 2}
        region_rows.append({"region": "core_all_groups", "n_features": len(core)})
        region_rows.append({"region": "shared_ge2_groups", "n_features": len(shared_ge2)})
        for g in group_levels:
            unique_g = sets[g] - set().union(*[sets[x] for x in group_levels if x != g])
            region_rows.append({"region": f"unique_{g}", "n_features": len(unique_g)})
        region_rows.append({"region": "absent_all_groups",
                            "n_features": len(universe - set().union(*sets.values()))})
    region_df = pd.DataFrame(region_rows)
    b.write_table(
        region_df, level, "tables", "venn_regions",
        title="Venn 区域特征计数",
        caption="；".join(f"{r['region']}={int(r['n_features'])}" for _, r in region_df.iterrows())
                + f"（共 {len(group_levels)} 个分组）。",
    )

    pair_rows = []
    for i in range(len(group_levels)):
        for j in range(i + 1, len(group_levels)):
            ga, gb = group_levels[i], group_levels[j]
            sa = set(counts_all.index[presence_flags[ga].to_numpy()])
            sb = set(counts_all.index[presence_flags[gb].to_numpy()])
            union = sa | sb
            pair_rows.append({
                "group_a": ga, "group_b": gb, "n_a": len(sa), "n_b": len(sb),
                "shared": len(sa & sb), "unique_a": len(sa - sb), "unique_b": len(sb - sa),
                "union": len(union),
                "jaccard": len(sa & sb) / len(union) if union else 0.0,
            })
    pair_df = pd.DataFrame(pair_rows)
    b.write_table(
        pair_df, level, "tables", "venn_pairwise_overlap",
        title="分组两两特征重叠",
        caption="；".join(f"{r['group_a']} vs {r['group_b']}: 共享 {int(r['shared'])}、"
                         f"Jaccard={_fmt(r['jaccard'], 3)}" for _, r in pair_df.iterrows())
                + ("" if not pair_df.empty else "（仅 1 个分组，无两两比较）。"),
    )

    if len(group_levels) in (2, 3):
        fig, ax = plt.subplots(figsize=(6.2, 5.2))
        if len(group_levels) == 2:
            a, c = group_levels
            ca = plt.Circle((-0.55, 0), 0.85, facecolor=colors[a], alpha=0.35, linewidth=1.2, edgecolor=colors[a])
            cc = plt.Circle((0.55, 0), 0.85, facecolor=colors[c], alpha=0.35, linewidth=1.2, edgecolor=colors[c])
            ax.add_patch(ca); ax.add_patch(cc)
            counts_lookup = {r["region"]: int(r["n_features"]) for _, r in region_df.iterrows()}
            ax.text(-1.05, 0, str(counts_lookup.get(f"only_{a}", 0)), ha="center", va="center", fontsize=12)
            ax.text(1.05, 0, str(counts_lookup.get(f"only_{c}", 0)), ha="center", va="center", fontsize=12)
            ax.text(0, 0, str(counts_lookup.get("shared", 0)), ha="center", va="center", fontsize=12)
            ax.text(-0.55, 0.98, a, ha="center", va="bottom", fontsize=11, color=theme.color("ink"))
            ax.text(0.55, 0.98, c, ha="center", va="bottom", fontsize=11, color=theme.color("ink"))
            ax.set_xlim(-1.8, 1.8); ax.set_ylim(-1.1, 1.3)
        else:
            a, c, d = group_levels
            centers = {a: (-0.6, 0.45), c: (0.6, 0.45), d: (0.0, -0.7)}
            for g in group_levels:
                cx, cy = centers[g]
                ax.add_patch(plt.Circle((cx, cy), 0.85, facecolor=colors[g], alpha=0.30,
                                        linewidth=1.2, edgecolor=colors[g]))
                ax.text(cx, cy + 1.02, g, ha="center", va="bottom", fontsize=11)
            sets = {g: set(counts_all.index[presence_flags[g].to_numpy()]) for g in group_levels}
            universe = set(counts_all.index)
            positions = {
                a: (-1.05, 0.85), c: (1.05, 0.85), d: (0.0, -1.35),
                f"{a}&{c}": (0.0, 0.95), f"{a}&{d}": (-0.65, -0.35), f"{c}&{d}": (0.65, -0.35),
                f"{a}&{c}&{d}": (0.0, 0.05),
            }
            combos = [(a,), (c,), (d,), (a, c), (a, d), (c, d), (a, c, d)]
            for combo in combos:
                members = universe.copy()
                for g in group_levels:
                    if g in combo:
                        members = members & sets[g]
                    else:
                        members = members - sets[g]
                label = "&".join(combo)
                pos = positions.get(label, (0, 0))
                ax.text(pos[0], pos[1], str(len(members)), ha="center", va="center", fontsize=10)
            ax.set_xlim(-1.9, 1.9); ax.set_ylim(-1.8, 1.6)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"Shared and unique features across groups (n={len(counts_all)})")
        b.save_figure(
            fig, level, "venn_groups", title="分组共有/特有特征 Venn 图",
            caption="；".join(f"{r['region']} {int(r['n_features'])} 个" for _, r in region_df.iterrows())
                    + f"；判定阈值：组内检出比例 >= {PREVALENCE_SHARE_THRESHOLD:.0%}。",
            how_to="每个圆代表一个分组，圆内数字为该区域包含的特征数；重叠区为组间共有特征，非重叠区为组特有特征。",
            method=f"对每个分组按检出比例 >= {PREVALENCE_SHARE_THRESHOLD:.0%} 判定特征存在性，"
                   "用集合交并计算各区域计数并绘制 Venn 图。",
            params={"groups": group_levels, "prevalence_threshold": PREVALENCE_SHARE_THRESHOLD},
            tables=["03.tables.venn_regions", "03.tables.group_feature_presence"],
        )
    else:
        fig, ax = plt.subplots(figsize=(7.0, 4.4))
        show_pat = pattern_df.head(12).iloc[::-1]
        ax.barh(range(len(show_pat)), show_pat["n_features"].to_numpy(dtype=float),
                color=theme.color("accent"), height=0.7)
        ax.set_yticks(range(len(show_pat)))
        ax.set_yticklabels([str(v)[:38] for v in show_pat["pattern"]], fontsize=7.5)
        ax.set_xlabel("Number of features")
        ax.set_title(f"Feature sharing patterns across {len(group_levels)} groups")
        b.save_figure(
            fig, level, "venn_groups", title="分组特征共享模式图",
            caption=f"{len(group_levels)} 个分组共有 {len(counts_all)} 个特征；"
                    + "；".join(f"{r['region']}={int(r['n_features'])}" for _, r in region_df.head(5).iterrows()) + "。",
            how_to="横轴为特征数，纵轴为成员分组组合（共享模式）；用于替代 >3 分组时不可读的 Venn 圆。",
            method=f"按检出比例 >= {PREVALENCE_SHARE_THRESHOLD:.0%} 构建集合，统计各分组组合的特征数并绘制柱状图。",
            params={"groups": group_levels, "n_patterns": int(len(pattern_df))},
            tables=["03.tables.feature_sharing_patterns", "03.tables.venn_regions"],
        )

    # pairwise overlap heatmap
    gmat = np.zeros((len(group_levels), len(group_levels)), dtype=float)
    for i, ga in enumerate(group_levels):
        sa = set(counts_all.index[presence_flags[ga].to_numpy()])
        for j, gb in enumerate(group_levels):
            sb = set(counts_all.index[presence_flags[gb].to_numpy()])
            gmat[i, j] = float(len(sa & sb))
    fig, ax = plt.subplots(figsize=(max(4.6, 0.9 * len(group_levels) + 2.4),
                                     max(4.0, 0.8 * len(group_levels) + 2.0)))
    im = ax.imshow(gmat, cmap=theme.continuous_cmap(), interpolation="nearest")
    ax.set_xticks(range(len(group_levels))); ax.set_xticklabels(group_levels, rotation=45, ha="right")
    ax.set_yticks(range(len(group_levels))); ax.set_yticklabels(group_levels)
    for i in range(len(group_levels)):
        for j in range(len(group_levels)):
            ax.text(j, i, f"{int(gmat[i, j])}", ha="center", va="center", fontsize=8,
                    color=theme.color("ink"))
    ax.set_title(f"Pairwise shared features ({len(counts_all)} features)")
    fig.colorbar(im, ax=ax, shrink=0.78, label="Shared features")
    b.save_figure(
        fig, level, "group_overlap_heatmap", title="分组共有特征热图",
        caption=f"{len(group_levels)} 个分组两两共有特征数矩阵（特征总数 {len(counts_all)}）；"
                f"对角线为各组 present 特征数。",
        how_to="行/列均为分组，单元格数字为两组共有的特征数（按 present 阈值判定）；对角线为组内特征数。",
        method="对每组按检出比例阈值构建 present 集合，计算交集大小矩阵并用连续色板绘制热图。",
        params={"groups": group_levels},
        tables=["03.tables.venn_pairwise_overlap"],
    )

    _write_text(
        b.package / level / "readme.txt",
        "03.TaxonVisual：top taxa/feature 柱状图（K=10/20 与分组组合）、相对丰度/z-score 热图、"
        "聚类热图、PCA（样本与分类单元）、UPGMA 样本树与特征树、分类系统树（若提供 taxonomy）、"
        "分组 Venn/共有/特有与两两重叠。\n"
        f"- 分类层级：{taxonomy['ranks']}（来源：{taxonomy['source']}）\n"
        "- 每个层级输出 K=10 总体/分组柱状图与热图/PCA；仅当该层级分类单元数 > 10 时额外输出 K=20 组合，"
        "避免对少于 10 个类群的层级生成重复图。\n"
        "- 若未提供 taxonomy：使用 feature_id 作为分类单元，特征聚类树明确标注而非伪造分类树。\n"
        f"- Venn 判定阈值：组内检出比例 >= {PREVALENCE_SHARE_THRESHOLD:.0%} 且至少 1 个样本检出。\n",
    )
    return {"summary": {"ranks": rank_summaries, "taxonomy_tree": tax_tree_summary,
                        "venn_regions": int(len(region_df)),
                        "pairwise_overlap_pairs": int(len(pair_df))}}


# --------------------------------------------------------------------------- level 04


ALPHA_LABELS = {
    "observed": "Observed", "shannon": "Shannon", "simpson": "Simpson",
    "dominance": "Dominance", "invsimpson": "Inv-Simpson", "chao1": "Chao1",
    "ace": "ACE", "fisher_alpha": "Fisher alpha", "pielou_e": "Pielou evenness",
    "goods_coverage": "Goods coverage",
}


def _level_alpha(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "04.AlphaDiversity"
    plt = _plt()
    counts: pd.DataFrame = ctx["counts"]
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    seed = int(ctx["seed"])
    alpha = float(ctx["alpha"])

    alpha_df = _alpha_table(counts[samples])
    alpha_df.insert(1, "group", [str(groups[s]) for s in alpha_df["sample"]])
    b.write_table(
        alpha_df, level, "tables", "alpha_diversity",
        title="α 多样性指数表",
        caption=f"{len(alpha_df)} 个样本 × {len(ALPHA_INDICES)} 个指数（{', '.join(ALPHA_INDICES)}）；"
                f"基于过滤后 {int(counts.shape[0])} 个特征计算，Shannon 使用自然对数。",
    )

    # per-index tables
    for name in ALPHA_INDICES:
        sub = alpha_df[["sample", "group", name]].rename(columns={name: "value"}).copy()
        sub["value"] = sub["value"].astype(float)
        sub["within_group_rank"] = sub.groupby("group")["value"].rank(ascending=False, method="min").astype(int)
        b.write_table(
            sub.sort_values(["group", "value"], ascending=[True, False], kind="mergesort"),
            level, "tables", f"alpha_index_{name}",
            title=f"{ALPHA_LABELS[name]} 指数明细",
            caption=f"{len(sub)} 个样本的 {ALPHA_LABELS[name]} 值；均值 {_fmt(sub['value'].mean(), 4)}、"
                    f"标准差 {_fmt(sub['value'].std(ddof=1) if len(sub) > 1 else 0.0, 4)}。",
        )

    # group summary
    summary_rows = []
    for name in ALPHA_INDICES:
        for g in group_levels:
            vals = alpha_df.loc[alpha_df["group"] == g, name].astype(float)
            q1 = float(vals.quantile(0.25)) if len(vals) else 0.0
            q3 = float(vals.quantile(0.75)) if len(vals) else 0.0
            summary_rows.append({
                "index": name, "group": g, "n_samples": int(len(vals)),
                "mean": float(vals.mean()) if len(vals) else 0.0,
                "sd": float(vals.std(ddof=1)) if len(vals) > 1 else 0.0,
                "median": float(vals.median()) if len(vals) else 0.0,
                "iqr": q3 - q1,
                "min": float(vals.min()) if len(vals) else 0.0,
                "max": float(vals.max()) if len(vals) else 0.0,
            })
    summary_df = pd.DataFrame(summary_rows)
    b.write_table(
        summary_df, level, "tables", "alpha_summary_by_group",
        title="α 多样性分组汇总",
        caption=f"{len(ALPHA_INDICES)} 个指数 × {len(group_levels)} 个分组的均值/标准差/中位数/四分位距；"
                f"总样本 {len(alpha_df)}。",
    )

    # Kruskal-Wallis / ANOVA across groups
    kruskal_rows = []
    anova_rows = []
    for name in ALPHA_INDICES:
        series = [alpha_df.loc[alpha_df["group"] == g, name].astype(float).to_numpy()
                  for g in group_levels]
        try:
            if len(series) >= 2 and all(len(v) >= 1 for v in series) and len(alpha_df) > len(group_levels):
                h = stats.kruskal(*series)
                h_stat, p_val = float(h.statistic), float(h.pvalue)
            else:
                h_stat, p_val = 0.0, 1.0
        except Exception:  # noqa: BLE001
            h_stat, p_val = 0.0, 1.0
        if not np.isfinite(h_stat):
            h_stat = 0.0
        if not np.isfinite(p_val):
            p_val = 1.0
        kruskal_rows.append({"index": name, "H_statistic": h_stat,
                             "df": max(len(group_levels) - 1, 0), "p_value": p_val})
        try:
            valid = [v for v in series if len(v) >= 2]
            if len(valid) >= 2:
                f_res = stats.f_oneway(*valid)
                f_stat, f_p = float(f_res.statistic), float(f_res.pvalue)
            else:
                f_stat, f_p = 0.0, 1.0
        except Exception:  # noqa: BLE001
            f_stat, f_p = 0.0, 1.0
        if not np.isfinite(f_stat):
            f_stat = 0.0
        if not np.isfinite(f_p):
            f_p = 1.0
        anova_rows.append({"index": name, "F_statistic": f_stat,
                           "df_between": max(len(group_levels) - 1, 0),
                           "df_within": int(len(alpha_df) - len(group_levels)),
                           "p_value": f_p})
    kruskal_df = pd.DataFrame(kruskal_rows)
    kruskal_df["q_value"] = _bh_adjust(kruskal_df["p_value"].to_numpy())
    kruskal_df["significant"] = (kruskal_df["q_value"] < alpha) & (kruskal_df["p_value"] <= 1)
    b.write_table(
        kruskal_df, level, "tables", "alpha_tests_kruskal",
        title="α 多样性 Kruskal-Wallis 检验",
        caption=f"对 {len(ALPHA_INDICES)} 个指数做 Kruskal-Wallis 检验（{len(group_levels)} 个分组），"
                f"BH 校正后 q < {alpha:g} 的指数 {int(kruskal_df['significant'].sum())} 个；"
                "最小 p=" + _fmt(kruskal_df["p_value"].min(), 4) + "。",
    )
    anova_df = pd.DataFrame(anova_rows)
    anova_df["q_value"] = _bh_adjust(anova_df["p_value"].to_numpy())
    anova_df["significant"] = anova_df["q_value"] < alpha
    b.write_table(
        anova_df, level, "tables", "alpha_tests_anova",
        title="α 多样性单因素 ANOVA 检验",
        caption=f"对 {len(ALPHA_INDICES)} 个指数做单因素 ANOVA（{len(group_levels)} 个分组），"
                f"BH 校正后 q < {alpha:g} 的指数 {int(anova_df['significant'].sum())} 个；"
                "最小 p=" + _fmt(anova_df["p_value"].min(), 4) + "。",
    )

    # pairwise tests (Wilcoxon rank-sum / Mann-Whitney)
    pair_rows = []
    for name in ALPHA_INDICES:
        local = []
        for i in range(len(group_levels)):
            for j in range(i + 1, len(group_levels)):
                ga, gb = group_levels[i], group_levels[j]
                va = alpha_df.loc[alpha_df["group"] == ga, name].astype(float).to_numpy()
                vb = alpha_df.loc[alpha_df["group"] == gb, name].astype(float).to_numpy()
                if len(va) == 0 or len(vb) == 0:
                    stat_val, p_val = 0.0, 1.0
                else:
                    try:
                        res = stats.mannwhitneyu(va, vb, alternative="two-sided", method="asymptotic")
                        stat_val, p_val = float(res.statistic), float(res.pvalue)
                    except Exception:  # noqa: BLE001
                        stat_val, p_val = 0.0, 1.0
                if not np.isfinite(stat_val):
                    stat_val = 0.0
                if not np.isfinite(p_val):
                    p_val = 1.0
                local.append({
                    "index": name, "group_a": ga, "group_b": gb, "n_a": int(len(va)), "n_b": int(len(vb)),
                    "test": "wilcoxon_rank_sum", "statistic": stat_val, "p_value": p_val,
                    "mean_a": float(va.mean()) if len(va) else 0.0,
                    "mean_b": float(vb.mean()) if len(vb) else 0.0,
                })
        if local:
            q = _bh_adjust([r["p_value"] for r in local])
            for row, qv in zip(local, q):
                row["q_value"] = float(qv)
                row["significant"] = bool(qv < alpha)
                pair_rows.append(row)
    pairwise_df = pd.DataFrame(pair_rows) if pair_rows else pd.DataFrame(
        columns=["index", "group_a", "group_b", "n_a", "n_b", "test", "statistic", "p_value",
                 "mean_a", "mean_b", "q_value", "significant"])
    b.write_table(
        pairwise_df, level, "tables", "alpha_tests_pairwise",
        title="α 多样性成对 Wilcoxon 检验",
        caption=f"{len(pairwise_df)} 个成对比较（{len(ALPHA_INDICES)} 个指数 × 组对）；"
                f"组内 BH 校正后 q < {alpha:g} 的显著比较 {int(pairwise_df['significant'].sum()) if len(pairwise_df) else 0} 个。",
    )

    # assumptions
    assumption_rows = []
    for name in ALPHA_INDICES:
        series = [alpha_df.loc[alpha_df["group"] == g, name].astype(float).to_numpy() for g in group_levels]
        try:
            lev = stats.levene(*[v for v in series if len(v) >= 2])
            lev_stat, lev_p = float(lev.statistic), float(lev.pvalue)
        except Exception:  # noqa: BLE001
            lev_stat, lev_p = 0.0, 1.0
        shapiro_ps = []
        for g, vals in zip(group_levels, series):
            if len(vals) >= 3 and np.ptp(vals) > 0:
                try:
                    sh = stats.shapiro(vals)
                    shapiro_ps.append((float(sh.pvalue), g))
                except Exception:  # noqa: BLE001
                    pass
        min_p, min_group = (0.0, "")
        if shapiro_ps:
            min_p, min_group = min(shapiro_ps, key=lambda x: x[0])
        if not np.isfinite(lev_stat):
            lev_stat = 0.0
        if not np.isfinite(lev_p):
            lev_p = 1.0
        if not np.isfinite(min_p):
            min_p = 0.0
        assumption_rows.append({
            "index": name, "levene_statistic": lev_stat, "levene_p_value": lev_p,
            "shapiro_min_p": min_p, "shapiro_min_group": min_group,
            "note": "Shapiro-Wilk 要求 3 <= n <= 5000；n < 3 的组不计算",
        })
    assumptions_df = pd.DataFrame(assumption_rows)
    b.write_table(
        assumptions_df, level, "tables", "alpha_test_assumptions",
        title="α 检验前提假设检查",
        caption=f"对 {len(ALPHA_INDICES)} 个指数检查方差齐性（Levene）与组内正态性（Shapiro-Wilk）；"
                f"Levene p < {alpha:g} 的指数 {int((assumptions_df['levene_p_value'] < alpha).sum())} 个。",
    )

    # index correlation matrices
    idx_mat = alpha_df[list(ALPHA_INDICES)].astype(float).to_numpy()
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rho_m, p_m = stats.spearmanr(idx_mat, axis=0)
    rho_m = np.atleast_2d(np.asarray(rho_m, dtype=float))
    p_m = np.atleast_2d(np.asarray(p_m, dtype=float))
    rho_m = np.nan_to_num(rho_m, nan=0.0)
    p_m = np.nan_to_num(p_m, nan=1.0)
    rho_df = pd.DataFrame(rho_m, columns=list(ALPHA_INDICES))
    rho_df.insert(0, "index", list(ALPHA_INDICES))
    b.write_table(
        rho_df, level, "tables", "alpha_index_spearman_rho",
        title="α 指数间 Spearman 相关矩阵",
        caption=f"{len(ALPHA_INDICES)} 个指数两两 Spearman 相关（{len(alpha_df)} 个样本）；"
                f"对角线为 1，非对角线绝对值中位数 {_fmt(float(np.median(np.abs(rho_m - np.eye(len(ALPHA_INDICES))))), 3)}。",
    )
    p_df = pd.DataFrame(p_m, columns=list(ALPHA_INDICES))
    p_df.insert(0, "index", list(ALPHA_INDICES))
    b.write_table(
        p_df, level, "tables", "alpha_index_spearman_p",
        title="α 指数间 Spearman 相关 p 值矩阵",
        caption=f"{len(ALPHA_INDICES)} 个指数两两相关的双侧 p 值（样本数 {len(alpha_df)}）。",
    )

    # index PCA (z-scored)
    std_vals = idx_mat.copy()
    means = std_vals.mean(axis=0)
    stds = std_vals.std(axis=0, ddof=1) if len(std_vals) > 1 else np.ones(std_vals.shape[1])
    stds = np.where(stds <= 1e-12, 1.0, stds)
    zmat = (std_vals - means) / stds
    apca = _pca_matrix(zmat, n_components=min(5, max(1, min(zmat.shape) - 1)))
    n_pc = apca["coords"].shape[1]
    coords_rows = []
    for i, sample in enumerate(alpha_df["sample"]):
        row = {"sample": str(sample), "group": str(groups[sample])}
        for c in range(n_pc):
            row[f"PC{c + 1}"] = float(apca["coords"][i, c])
        coords_rows.append(row)
    coords_df = pd.DataFrame(coords_rows)
    b.write_table(
        coords_df, level, "tables", "alpha_pca_coords",
        title="α 指数 PCA 样本坐标",
        caption=f"{len(coords_df)} 个样本在 {len(ALPHA_INDICES)} 个标准化 α 指数上的 PCA 坐标（{n_pc} 个主成分）；"
                f"PC1 解释 {_fmt(100 * apca['variance'][0] if apca['variance'].size else 0.0, 1)}%。",
    )
    load_rows = []
    for i, name in enumerate(ALPHA_INDICES):
        row = {"index": name}
        for c in range(n_pc):
            row[f"PC{c + 1}"] = float(apca["loadings"][i, c])
        load_rows.append(row)
    b.write_table(
        pd.DataFrame(load_rows), level, "tables", "alpha_pca_loadings",
        title="α 指数 PCA 载荷",
        caption=f"{len(ALPHA_INDICES)} 个指数在 {n_pc} 个主成分上的载荷（z 标准化后 PCA）。",
    )
    var_df = pd.DataFrame({
        "axis": [f"PC{c + 1}" for c in range(n_pc)],
        "variance_ratio": [float(v) for v in apca["variance"]],
        "variance_percent": [float(100 * v) for v in apca["variance"]],
        "cumulative_percent": list(np.cumsum(apca["variance"]) * 100.0),
    })
    b.write_table(
        var_df, level, "tables", "alpha_pca_variance",
        title="α 指数 PCA 方差解释",
        caption=f"α 指数 PCA 前 {n_pc} 个主成分方差解释："
                + "、".join(f"{r['axis']}={_fmt(r['variance_percent'], 1)}%" for _, r in var_df.iterrows()) + "。",
    )

    # rarefaction
    min_depth = int(math.floor(float(counts[samples].sum(axis=0).min())))
    min_depth = max(1, min_depth)
    fracs = np.linspace(0.1, 1.0, 10)
    rarefy_depths = sorted({max(1, int(round(min_depth * float(f)))) for f in fracs} | {min_depth})
    curve_rows = []
    for d_idx, depth in enumerate(rarefy_depths):
        rare = _rarefy(counts[samples], depth, seed + 500 + d_idx)
        for sample in samples:
            vals = rare[sample].to_numpy(dtype=float)
            pos = vals[vals > 0]
            p = pos / pos.sum() if pos.sum() > 0 else np.array([])
            shannon = float(-(p * np.log(p)).sum()) if p.size else 0.0
            curve_rows.append({
                "depth": int(depth), "sample": str(sample), "group": str(groups[sample]),
                "observed": int(pos.size), "shannon": shannon,
            })
    curve_df = pd.DataFrame(curve_rows)
    b.write_table(
        curve_df, level, "tables", "rarefaction_curve",
        title="稀释曲线逐样本数据",
        caption=f"{len(rarefy_depths)} 个稀释深度（{rarefy_depths[0]}–{rarefy_depths[-1]} reads）× "
                f"{len(samples)} 个样本 = {len(curve_df)} 行；固定 seed={seed + 500}。",
    )
    rare_summary_rows = []
    for depth, sub in curve_df.groupby("depth", sort=True):
        rare_summary_rows.append({
            "depth": int(depth), "group": "All", "n_samples": int(len(sub)),
            "mean_observed": float(sub["observed"].mean()),
            "sd_observed": float(sub["observed"].std(ddof=1)) if len(sub) > 1 else 0.0,
            "mean_shannon": float(sub["shannon"].mean()),
            "sd_shannon": float(sub["shannon"].std(ddof=1)) if len(sub) > 1 else 0.0,
        })
        for g in group_levels:
            gsub = sub[sub["group"] == g]
            if gsub.empty:
                continue
            rare_summary_rows.append({
                "depth": int(depth), "group": g, "n_samples": int(len(gsub)),
                "mean_observed": float(gsub["observed"].mean()),
                "sd_observed": float(gsub["observed"].std(ddof=1)) if len(gsub) > 1 else 0.0,
                "mean_shannon": float(gsub["shannon"].mean()),
                "sd_shannon": float(gsub["shannon"].std(ddof=1)) if len(gsub) > 1 else 0.0,
            })
    rare_summary = pd.DataFrame(rare_summary_rows)
    b.write_table(
        rare_summary, level, "tables", "rarefaction_summary",
        title="稀释曲线分组汇总",
        caption=f"{len(rarefy_depths)} 个深度 × （总体 + {len(group_levels)} 分组）的 Observed 与 Shannon 均值/标准差；"
                f"最大深度 {rarefy_depths[-1]} reads。",
    )

    # figures
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    overall = rare_summary[rare_summary["group"] == "All"].sort_values("depth")
    ax.plot(overall["depth"], overall["mean_observed"], color=theme.color("accent"),
            lw=theme.line_width("series"), marker="o", ms=3.5)
    ax.fill_between(overall["depth"],
                    overall["mean_observed"] - overall["sd_observed"].fillna(0),
                    overall["mean_observed"] + overall["sd_observed"].fillna(0),
                    color=theme.color("accent"), alpha=0.18, linewidth=0)
    ax.set_xlabel("Rarefaction depth (reads)")
    ax.set_ylabel("Observed features")
    ax.set_title(f"Rarefaction curve (n={len(samples)} samples, seed={seed + 500})")
    b.save_figure(
        fig, level, "rarefaction_curve_overall", title="稀释曲线（总体）",
        caption=f"{len(samples)} 个样本在 {len(rarefy_depths)} 个深度（{rarefy_depths[0]}–{rarefy_depths[-1]} reads）"
                f"下的 Observed 特征数均值 ± 标准差；最大深度均值 {_fmt(overall['mean_observed'].iloc[-1], 1)}。",
        how_to="横轴为抽样深度，纵轴为检出特征数；曲线趋于平缓说明测序深度已接近饱和，"
               "阴影为样本间标准差；使用超几何稀释并固定随机种子。",
        method="在 10 个深度梯度上对过滤后计数做无放回稀释（multivariate_hypergeometric，固定 seed），"
               "逐样本计算 Observed 后取均值与标准差。",
        params={"seed": seed + 500, "depths": len(rarefy_depths), "max_depth": int(rarefy_depths[-1])},
        tables=["04.tables.rarefaction_curve", "04.tables.rarefaction_summary"],
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for g in group_levels:
        sub = rare_summary[rare_summary["group"] == g].sort_values("depth")
        ax.plot(sub["depth"], sub["mean_observed"], color=colors[g], lw=theme.line_width("series"),
                marker="o", ms=3.0, label=f"{g} (n={int(sub['n_samples'].iloc[0]) if len(sub) else 0})")
        ax.fill_between(sub["depth"], sub["mean_observed"] - sub["sd_observed"].fillna(0),
                        sub["mean_observed"] + sub["sd_observed"].fillna(0),
                        color=colors[g], alpha=0.12, linewidth=0)
    ax.set_xlabel("Rarefaction depth (reads)")
    ax.set_ylabel("Observed features")
    ax.set_title(f"Rarefaction curve by group (seed={seed + 500})")
    ax.legend(frameon=False)
    b.save_figure(
        fig, level, "rarefaction_curve_by_group", title="分组稀释曲线",
        caption="；".join(f"{g} n={int(rare_summary[rare_summary['group']==g]['n_samples'].iloc[0])}"
                         for g in group_levels) + f"；共 {len(rarefy_depths)} 个深度梯度。",
        how_to="不同颜色代表不同分组，曲线为组内 Observed 均值，阴影为组内标准差；用于检查组间丰富度差异是否随深度稳定。",
        method="同总体稀释曲线，按分组汇总均值与标准差并分色绘制。",
        params={"seed": seed + 500, "groups": group_levels},
        tables=["04.tables.rarefaction_summary"],
    )

    for name in ALPHA_BOX_INDICES:
        fig, ax = plt.subplots(figsize=(5.8, 4.3))
        data = [alpha_df.loc[alpha_df["group"] == g, name].astype(float).to_numpy() for g in group_levels]
        bp = ax.boxplot(data, tick_labels=group_levels, patch_artist=True, widths=0.55,
                        medianprops={"color": theme.color("ink"), "linewidth": 1.0},
                        whiskerprops={"color": theme.color("spine")},
                        capprops={"color": theme.color("spine")},
                        boxprops={"edgecolor": theme.color("spine")})
        for patch, g in zip(bp["boxes"], group_levels):
            patch.set_facecolor(colors[g])
            patch.set_alpha(0.7)
        rng = np.random.default_rng(seed + 700 + ALPHA_INDICES.index(name))
        for i, g in enumerate(group_levels, start=1):
            vals = data[i - 1]
            jitter = rng.uniform(-0.14, 0.14, size=len(vals))
            ax.scatter(np.full(len(vals), i, dtype=float) + jitter, vals, s=11,
                       color=theme.color("ink"), alpha=0.55, linewidths=0)
            ax.scatter([i], [float(np.mean(vals))] if len(vals) else [0.0], marker="D", s=26,
                       color="white", edgecolor=theme.color("ink"), linewidth=0.8, zorder=4)
        p_row = kruskal_df[kruskal_df["index"] == name].iloc[0]
        ax.set_xlabel("Group")
        ax.set_ylabel(ALPHA_LABELS[name])
        ax.set_title(f"{ALPHA_LABELS[name]} by group (Kruskal p={_fmt(p_row['p_value'], 4)})")
        b.save_figure(
            fig, level, f"alpha_box_{name}", title=f"{ALPHA_LABELS[name]} 分组箱线图",
            caption=f"{len(alpha_df)} 个样本的 {ALPHA_LABELS[name]} 分组分布："
                    + "；".join(f"{g} 均值 {_fmt(alpha_df.loc[alpha_df['group']==g, name].mean(), 4)}"
                               for g in group_levels)
                    + f"；Kruskal-Wallis H={_fmt(p_row['H_statistic'], 3)}、p={_fmt(p_row['p_value'], 4)}、"
                      f"q={_fmt(p_row['q_value'], 4)}。",
            how_to="箱体为四分位距、中线为中位数，菱形为均值，散点为单个样本；横轴为分组，纵轴为该 α 指数值。",
            method=f"基于过滤后计数表逐样本计算 {ALPHA_LABELS[name]}（{'自然对数 Shannon' if name == 'shannon' else '标准定义'}），"
                   "按分组绘制箱线图叠加抖动散点，并标注 Kruskal-Wallis 检验 p 值。",
            params={"index": name, "groups": group_levels, "alpha": alpha},
            tables=[f"04.tables.alpha_index_{name}", "04.tables.alpha_tests_kruskal"],
        )

    # p-value matrix heatmap
    pmat_rows = []
    for name in ALPHA_INDICES:
        krow = kruskal_df[kruskal_df["index"] == name].iloc[0]
        arow = anova_df[anova_df["index"] == name].iloc[0]
        pw = pairwise_df[pairwise_df["index"] == name] if len(pairwise_df) else pairwise_df
        min_pw = float(pw["p_value"].min()) if len(pw) else 1.0
        pmat_rows.append({
            "index": name, "kruskal_p": float(krow["p_value"]),
            "anova_p": float(arow["p_value"]), "pairwise_min_p": min_pw,
        })
    pmat_df = pd.DataFrame(pmat_rows)
    scores = -np.log10(np.clip(pmat_df[["kruskal_p", "anova_p", "pairwise_min_p"]].to_numpy(dtype=float),
                               1e-300, 1.0))
    fig, ax = plt.subplots(figsize=(5.0, 5.2))
    im = ax.imshow(scores, aspect="auto", cmap=theme.continuous_cmap(), interpolation="nearest")
    ax.set_xticks(range(3))
    ax.set_xticklabels(["Kruskal-Wallis", "ANOVA", "Pairwise min"])
    ax.set_yticks(range(len(ALPHA_INDICES)))
    ax.set_yticklabels([ALPHA_LABELS[n] for n in ALPHA_INDICES], fontsize=8)
    for i in range(scores.shape[0]):
        for j in range(scores.shape[1]):
            pval = pmat_df.iloc[i, j + 1]
            ax.text(j, i, f"{pval:.2g}", ha="center", va="center", fontsize=6.5, color=theme.color("ink"))
    ax.set_title("Alpha diversity test p-values (-log10)")
    fig.colorbar(im, ax=ax, shrink=0.8, label="-log10(p)")
    b.save_figure(
        fig, level, "alpha_test_pvalue_heatmap", title="α 多样性检验 p 值热图",
        caption=f"{len(ALPHA_INDICES)} 个指数在 Kruskal-Wallis / ANOVA / 成对最小 p 三种检验中的显著性；"
                f"Kruskal q<{alpha:g} 的指数 {int(kruskal_df['significant'].sum())} 个。",
        how_to="颜色越深表示 p 值越小（-log10 p 越大），单元格内为原始 p 值；用于快速定位组间差异显著的指数。",
        method="汇总 Kruskal-Wallis、单因素 ANOVA 与成对 Wilcoxon 的最小 p 值矩阵，取 -log10 后绘制热图并标注 p 值。",
        params={"alpha": alpha},
        tables=["04.tables.alpha_tests_kruskal", "04.tables.alpha_tests_anova", "04.tables.alpha_tests_pairwise"],
    )

    # correlation heatmap
    fig, ax = plt.subplots(figsize=(7.0, 6.0))
    im = ax.imshow(rho_m, cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, interpolation="nearest")
    ax.set_xticks(range(len(ALPHA_INDICES)))
    ax.set_xticklabels([ALPHA_LABELS[n] for n in ALPHA_INDICES], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(ALPHA_INDICES)))
    ax.set_yticklabels([ALPHA_LABELS[n] for n in ALPHA_INDICES], fontsize=8)
    for i in range(len(ALPHA_INDICES)):
        for j in range(len(ALPHA_INDICES)):
            ax.text(j, i, f"{rho_m[i, j]:.2f}", ha="center", va="center", fontsize=6, color=theme.color("ink"))
    ax.set_title("Alpha diversity index Spearman correlation")
    fig.colorbar(im, ax=ax, shrink=0.78, label="Spearman rho")
    b.save_figure(
        fig, level, "alpha_correlation_heatmap", title="α 指数相关热图",
        caption=f"{len(ALPHA_INDICES)} 个 α 指数两两 Spearman 相关（n={len(alpha_df)} 个样本）；"
                f"最强正相关 rho={_fmt(float(np.max(rho_m - np.eye(len(ALPHA_INDICES)))), 3)}、"
                f"最强负相关 rho={_fmt(float(np.min(rho_m)), 3)}。",
        how_to="行列均为 α 指数，颜色从蓝（负相关）到红（正相关），单元格为 Spearman rho；"
               "二值指数间高度相关提示信息冗余。",
        method="对 {n} 个样本的 {k} 个指数计算 Spearman 相关矩阵并用发散色板绘制热图。".format(
            n=len(alpha_df), k=len(ALPHA_INDICES)),
        params={"n_samples": len(alpha_df), "n_indices": len(ALPHA_INDICES)},
        tables=["04.tables.alpha_index_spearman_rho", "04.tables.alpha_index_spearman_p"],
    )

    # alpha PCA scatter
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    if n_pc >= 2:
        for g in group_levels:
            mask = (coords_df["group"] == g).to_numpy()
            ax.scatter(apca["coords"][mask, 0], apca["coords"][mask, 1], s=theme.marker("point"),
                       color=colors[g], alpha=0.85, linewidths=0, label=f"{g} (n={int(mask.sum())})")
        ax.set_xlabel(f"PC1 ({_fmt(100 * apca['variance'][0], 1)}%)")
        ax.set_ylabel(f"PC2 ({_fmt(100 * apca['variance'][1], 1)}%)")
    else:
        ax.scatter(apca["coords"][:, 0], np.zeros(len(coords_df)), color=theme.color("accent"))
        ax.set_xlabel("PC1")
    ax.set_title("Alpha diversity PCA (z-scored indices)")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, "alpha_pca_scatter", title="α 指数 PCA 图",
        caption=f"{len(alpha_df)} 个样本在 {len(ALPHA_INDICES)} 个 z 标准化 α 指数上的 PCA；"
                f"PC1={_fmt(100 * apca['variance'][0] if apca['variance'].size else 0.0, 1)}%、"
                f"PC2={_fmt(100 * apca['variance'][1] if apca['variance'].size > 1 else 0.0, 1)}%。",
        how_to="每个点为一个样本，颜色代表分组；综合多个 α 指数后观察样本在多样性空间中的分离情况。",
        method="对 α 指数做 z 标准化后执行 PCA（sklearn, full SVD），坐标轴括号内为方差解释比例。",
        params={"n_indices": len(ALPHA_INDICES), "n_samples": len(alpha_df)},
        tables=["04.tables.alpha_pca_coords", "04.tables.alpha_pca_loadings", "04.tables.alpha_pca_variance"],
    )

    _write_text(
        b.package / level / "readme.txt",
        "04.AlphaDiversity：10 个指数（Observed、Shannon、Simpson、Dominance、Inv-Simpson、Chao1、ACE、"
        "Fisher alpha、Pielou evenness、Goods coverage）、稀释曲线、分组检验、指数相关与 PCA。\n"
        "- 计算基于过滤后计数；Shannon 使用自然对数；Simpson = 1 - sum(p^2)；Dominance = sum(p^2)；\n"
        "  Chao1 采用偏倚校正式 S + f1*(f1-1)/(2*(f2+1))（与 vegan::estimateR 一致）；ACE 在 C_ace<=0 时退化为 Observed；\n"
        "  Pielou = Shannon / ln(Observed)（Observed<=1 时记为 0）；Goods coverage = 1 - f1/N。\n"
        "- 统计检验：Kruskal-Wallis 与单因素 ANOVA 均做 BH 校正；成对检验为双侧 Wilcoxon 秩和（Mann-Whitney），组内 BH。\n"
        f"- 置换/稀释固定 seed={seed}；稀释深度梯度 {rarefy_depths}。\n",
    )
    return {"summary": {"indices": list(ALPHA_INDICES), "rarefy_depths": rarefy_depths,
                        "kruskal_significant": int(kruskal_df["significant"].sum())}}


# --------------------------------------------------------------------------- level 05


DISTANCE_LABELS = {
    "bray_curtis": "Bray-Curtis", "jaccard": "Jaccard (binary)",
    "aitchison": "Aitchison (CLR)", "hellinger": "Hellinger", "chi_square": "Chi-square",
}


def _order_from_distance(dist: np.ndarray) -> list[int]:
    n = dist.shape[0]
    if n < 3:
        return list(range(n))
    try:
        link = linkage(squareform(dist, checks=False), method="average")
        return [int(i) for i in leaves_list(link)]
    except Exception:  # noqa: BLE001
        return list(range(n))


def _level_beta(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "05.BetaDiversity"
    plt = _plt()
    counts: pd.DataFrame = ctx["counts"]
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    seed = int(ctx["seed"])
    permutations = int(ctx["permutations"])
    alpha = float(ctx["alpha"])
    labels = [str(groups[s]) for s in samples]
    dists = _get_distances(ctx)

    stats_rows = []
    nmds_rows = []
    heatmap_orders = []
    pcoa_tables: dict[str, list[str]] = {}
    for m_idx, metric in enumerate(DISTANCE_METRICS):
        dist = np.asarray(dists[metric], dtype=float)
        mat_df = pd.DataFrame(dist, index=samples, columns=samples)
        mat_df.index.name = "sample"
        dist_rel = b.write_table(
            mat_df.reset_index(), level, "tables", f"distance_{metric}",
            title=f"{DISTANCE_LABELS[metric]} 距离矩阵",
            caption=f"{len(samples)} 个样本的 {DISTANCE_LABELS[metric]} 距离方阵；"
                    f"对角线为 0，非对角均值 {_fmt(float(dist[np.triu_indices(len(samples), 1)].mean()), 4)}。",
        )

        # PCoA
        pc = _pcoa(dist, n_axes=min(10, max(2, len(samples) - 1)))
        coords = pc["coords"]
        n_axes = coords.shape[1]
        pcoa_rows = []
        for i, sample in enumerate(samples):
            row = {"sample": str(sample), "group": str(groups[sample])}
            for c in range(min(n_axes, 10)):
                row[f"PC{c + 1}"] = float(coords[i, c])
            pcoa_rows.append(row)
        pcoa_df = pd.DataFrame(pcoa_rows)
        pcoa_coords_rel = b.write_table(
            pcoa_df, level, "tables", f"pcoa_{metric}_coords",
            title=f"{DISTANCE_LABELS[metric]} PCoA 坐标",
            caption=f"{len(samples)} 个样本的 PCoA 坐标（{min(n_axes, 10)} 个正特征值轴）；"
                    f"PC1={_fmt(100 * pc['variance'][0], 1)}%、PC2={_fmt(100 * pc['variance'][1] if n_axes > 1 else 0.0, 1)}%。",
        )
        variance_df = pd.DataFrame({
            "axis": [f"PC{c + 1}" for c in range(min(n_axes, 10))],
            "eigenvalue": [float(v) for v in pc["eigenvalues"][:min(n_axes, 10)]],
            "variance_ratio": [float(v) for v in pc["variance"][:min(n_axes, 10)]],
            "variance_percent": [float(100 * v) for v in pc["variance"][:min(n_axes, 10)]],
            "cumulative_percent": list(np.cumsum(pc["variance"][:min(n_axes, 10)]) * 100.0),
        })
        variance_rel = b.write_table(
            variance_df, level, "tables", f"pcoa_{metric}_variance",
            title=f"{DISTANCE_LABELS[metric]} PCoA 方差解释",
            caption=f"{DISTANCE_LABELS[metric]} PCoA 前 {len(variance_df)} 个轴的特征值与方差解释；"
                    f"前两轴累计 {_fmt(float(variance_df['cumulative_percent'].iloc[min(1, len(variance_df) - 1)]), 1)}%。",
        )
        pcoa_tables[metric] = [pcoa_coords_rel.replace("05.BetaDiversity/", ""), variance_rel]

        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        if n_axes >= 2:
            for g in group_levels:
                mask = np.array([lab == g for lab in labels])
                ax.scatter(coords[mask, 0], coords[mask, 1], s=theme.marker("point"), color=colors[g],
                           alpha=0.82, linewidths=0, label=f"{g} (n={int(mask.sum())})")
            ax.set_xlabel(f"PCoA1 ({_fmt(100 * pc['variance'][0], 1)}%)")
            ax.set_ylabel(f"PCoA2 ({_fmt(100 * pc['variance'][1], 1)}%)")
        else:
            ax.scatter(coords[:, 0], np.zeros(len(samples)), color=theme.color("accent"))
            ax.set_xlabel("PCoA1")
        ax.set_title(f"PCoA - {DISTANCE_LABELS[metric]}")
        ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
        b.save_figure(
            fig, level, f"pcoa_{metric}", title=f"{DISTANCE_LABELS[metric]} PCoA 排序图",
            caption=f"{DISTANCE_LABELS[metric]} 距离的 PCoA（n={len(samples)} 样本，{len(group_levels)} 分组）；"
                    f"PCoA1 解释 {_fmt(100 * pc['variance'][0], 1)}% 方差，"
                    f"PCoA2 解释 {_fmt(100 * pc['variance'][1] if n_axes > 1 else 0.0, 1)}%。",
            how_to="每个点为一个样本，颜色代表分组；两点在排序空间中的距离近似反映其群落差异（以该距离度量计算）。",
            method=f"对 {DISTANCE_LABELS[metric]} 距离矩阵做经典多维标度（PCoA，特征分解，取正特征值轴）。",
            params={"distance": metric, "n_samples": len(samples), "n_axes": int(min(n_axes, 10))},
            tables=[f"05.tables.pcoa_{metric}_coords", f"05.tables.pcoa_{metric}_variance",
                    f"05.tables.distance_{metric}"],
        )

        # NMDS
        nmds_seed = seed + 17 * (m_idx + 1)
        nm = _nmds(dist, nmds_seed, n_init=4, max_iter=300)
        nm_coords = nm["coords"]
        nm_rows = []
        for i, sample in enumerate(samples):
            nm_rows.append({
                "sample": str(sample), "group": str(groups[sample]),
                "NMDS1": float(nm_coords[i, 0]) if nm_coords.shape[1] > 0 else 0.0,
                "NMDS2": float(nm_coords[i, 1]) if nm_coords.shape[1] > 1 else 0.0,
            })
        nm_df = pd.DataFrame(nm_rows)
        b.write_table(
            nm_df, level, "tables", f"nmds_{metric}_coords",
            title=f"{DISTANCE_LABELS[metric]} NMDS 坐标",
            caption=f"{len(samples)} 个样本的非度量多维标度（NMDS）坐标；stress-1={_fmt(nm['stress'], 4)}，"
                    f"n_init={nm['n_init']}，seed={nmds_seed}。",
        )
        nmds_rows.append({
            "distance": metric, "stress": float(nm["stress"]), "n_iter": int(nm["n_iter"]),
            "n_init": int(nm["n_init"]), "seed": int(nmds_seed),
            "k": 2, "n_samples": len(samples),
        })
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        if nm_coords.shape[1] >= 2:
            for g in group_levels:
                mask = np.array([lab == g for lab in labels])
                ax.scatter(nm_coords[mask, 0], nm_coords[mask, 1], s=theme.marker("point"), color=colors[g],
                           alpha=0.82, linewidths=0, label=f"{g} (n={int(mask.sum())})")
            ax.set_xlabel("NMDS1")
            ax.set_ylabel("NMDS2")
        ax.set_title(f"NMDS - {DISTANCE_LABELS[metric]} (stress={_fmt(nm['stress'], 3)})")
        ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
        b.save_figure(
            fig, level, f"nmds_{metric}", title=f"{DISTANCE_LABELS[metric]} NMDS 排序图",
            caption=f"{DISTANCE_LABELS[metric]} 距离的非度量多维标度（n={len(samples)}，{nm['n_init']} 个起点，"
                    f"最多 {300} 次迭代，seed={nmds_seed}）；Kruskal stress-1={_fmt(nm['stress'], 4)}。",
            how_to="每个点为一个样本，颜色代表分组；stress 越小（通常 <0.2 较好）表示二维排序对原始距离的保序拟合越好。",
            method="以预计算距离矩阵运行非度量 MDS（sklearn MDS metric=False, n_init=4, random_state 固定），"
                   "并以保序回归（IsotonicRegression）计算 Kruskal stress-1。",
            params={"distance": metric, "seed": nmds_seed, "n_init": 4, "stress": float(nm["stress"])},
            tables=[f"05.tables.nmds_{metric}_coords", "05.tables.nmds_summary"],
        )

        # distance heatmap
        order = _order_from_distance(dist)
        ordered_dist = dist[np.ix_(order, order)]
        ordered_samples = [samples[i] for i in order]
        for pos, idx in enumerate(order, start=1):
            heatmap_orders.append({"distance": metric, "position": pos, "sample": str(samples[idx])})
        fig, ax = plt.subplots(figsize=(max(5.6, min(11.0, 0.04 * len(samples) + 4.0)),
                                        max(4.8, min(10.0, 0.04 * len(samples) + 3.6))))
        im = ax.imshow(ordered_dist, cmap=theme.continuous_cmap(), interpolation="nearest",
                       aspect="auto")
        if len(samples) <= 40:
            ax.set_xticks(range(len(samples)))
            ax.set_xticklabels(ordered_samples, rotation=90, fontsize=6)
            ax.set_yticks(range(len(samples)))
            ax.set_yticklabels(ordered_samples, fontsize=6)
        else:
            ax.set_xticks([])
            ax.set_yticks([])
        ax.set_title(f"Distance heatmap - {DISTANCE_LABELS[metric]} (UPGMA order, n={len(samples)})")
        fig.colorbar(im, ax=ax, shrink=0.78, label=f"{DISTANCE_LABELS[metric]} distance")
        b.save_figure(
            fig, level, f"distance_heatmap_{metric}", title=f"{DISTANCE_LABELS[metric]} 距离热图",
            caption=f"{len(samples)} 个样本的 {DISTANCE_LABELS[metric]} 距离矩阵热图，按 UPGMA 聚类叶序排列；"
                    f"平均距离 {_fmt(float(dist[np.triu_indices(len(samples), 1)].mean()), 4)}，"
                    f"最大距离 {_fmt(float(dist.max()), 4)}。",
            how_to="行列均为样本并按层次聚类叶序排列，颜色越深（暖色）表示样本间距离越大；对角线为 0。",
            method=f"计算 {DISTANCE_LABELS[metric]} 距离方阵后用 average linkage 对样本聚类并重排矩阵，连续色板绘制。",
            params={"distance": metric, "n_samples": len(samples)},
            tables=[f"05.tables.distance_{metric}"],
        )

        # community statistics
        pm = permanova(dist, labels, permutations=permutations, seed=seed, alpha=alpha)
        pd_res = permdisp(dist, labels, permutations=permutations, seed=seed, alpha=alpha)
        an = _anosim(dist, labels, permutations=permutations, seed=seed + 2, alpha=alpha)
        mr = _mrpp(dist, labels, permutations=permutations, seed=seed + 3, alpha=alpha)
        stats_rows.append({
            "distance": metric, "n_samples": len(samples), "n_groups": len(group_levels),
            "permanova_pseudo_f": pm["pseudo_f"], "permanova_r2": pm["r2"],
            "permanova_p": pm["p_value"], "permanova_significant": pm["significant"],
            "permdisp_pseudo_f": pd_res["pseudo_f"], "permdisp_p": pd_res["p_value"],
            "permdisp_significant": pd_res["significant"],
            "anosim_r": an["statistic"], "anosim_p": an["p_value"],
            "anosim_significant": an["significant"],
            "mrpp_delta": mr["delta"], "mrpp_expected_delta": mr["expected_delta"],
            "mrpp_a": mr["A"], "mrpp_p": mr["p_value"], "mrpp_significant": mr["significant"],
            "permutations": permutations, "seed": seed,
        })

    stats_df = pd.DataFrame(stats_rows)
    b.write_table(
        stats_df, level, "tables", "beta_stats",
        title="β 多样性群落结构统计检验",
        caption=f"{len(DISTANCE_METRICS)} 种距离 × PERMANOVA/PERMDISP/ANOSIM/MRPP，置换 {permutations} 次、"
                f"seed={seed}；PERMANOVA R2 最小 {_fmt(stats_df['permanova_r2'].min(), 3)}、"
                f"最大 {_fmt(stats_df['permanova_r2'].max(), 3)}。",
    )
    b.write_table(
        pd.DataFrame(nmds_rows), level, "tables", "nmds_summary",
        title="NMDS 拟合摘要",
        caption="；".join(f"{r['distance']} stress-1={_fmt(r['stress'], 3)}" for r in nmds_rows)
                + f"；每个距离 {nmds_rows[0]['n_init'] if nmds_rows else 0} 个起点、最多 300 次迭代。",
    )
    b.write_table(
        pd.DataFrame(heatmap_orders), level, "tables", "distance_heatmap_orders",
        title="距离热图聚类叶序",
        caption=f"{len(heatmap_orders)} 行记录（{len(DISTANCE_METRICS)} 种距离 × {len(samples)} 个样本的 UPGMA 叶序）。",
    )

    # Hellinger PCA
    rel = ctx["relative"][samples].T.to_numpy(dtype=float)
    hell = np.sqrt(np.clip(rel, 0.0, None))
    hpca = _pca_matrix(hell, n_components=min(5, max(1, min(hell.shape) - 1)))
    hn = hpca["coords"].shape[1]
    hrows = []
    for i, sample in enumerate(samples):
        row = {"sample": str(sample), "group": str(groups[sample])}
        for c in range(hn):
            row[f"PC{c + 1}"] = float(hpca["coords"][i, c])
        hrows.append(row)
    b.write_table(
        pd.DataFrame(hrows), level, "tables", "pca_hellinger_coords",
        title="Hellinger PCA 样本坐标",
        caption=f"{len(samples)} 个样本在 {int(counts.shape[0])} 个特征 Hellinger 变换上的 PCA 坐标；"
                f"PC1={_fmt(100 * hpca['variance'][0] if hpca['variance'].size else 0.0, 1)}%。",
    )
    load_rows = []
    for i, fid in enumerate(counts.index):
        row = {"feature_id": str(fid)}
        for c in range(hn):
            row[f"PC{c + 1}"] = float(hpca["loadings"][i, c])
        load_rows.append(row)
    b.write_table(
        pd.DataFrame(load_rows), level, "tables", "pca_hellinger_loadings",
        title="Hellinger PCA 特征载荷",
        caption=f"{int(counts.shape[0])} 个特征在 {hn} 个主成分上的载荷（Hellinger 变换后）。",
    )
    hv_df = pd.DataFrame({
        "axis": [f"PC{c + 1}" for c in range(hn)],
        "variance_ratio": [float(v) for v in hpca["variance"]],
        "variance_percent": [float(100 * v) for v in hpca["variance"]],
        "cumulative_percent": list(np.cumsum(hpca["variance"]) * 100.0),
    })
    b.write_table(
        hv_df, level, "tables", "pca_hellinger_variance",
        title="Hellinger PCA 方差解释",
        caption=f"Hellinger PCA 前 {hn} 个主成分方差解释："
                + "、".join(f"{r['axis']}={_fmt(r['variance_percent'], 1)}%" for _, r in hv_df.iterrows()) + "。",
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    if hn >= 2:
        for g in group_levels:
            mask = np.array([str(groups[s]) == g for s in samples])
            ax.scatter(hpca["coords"][mask, 0], hpca["coords"][mask, 1], s=theme.marker("point"),
                       color=colors[g], alpha=0.82, linewidths=0, label=f"{g} (n={int(mask.sum())})")
        ax.set_xlabel(f"PC1 ({_fmt(100 * hpca['variance'][0], 1)}%)")
        ax.set_ylabel(f"PC2 ({_fmt(100 * hpca['variance'][1], 1)}%)")
    else:
        ax.scatter(hpca["coords"][:, 0], np.zeros(len(samples)), color=theme.color("accent"))
        ax.set_xlabel("PC1")
    ax.set_title("PCA on Hellinger-transformed abundance")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, "pca_hellinger_scatter", title="Hellinger PCA 排序图",
        caption=f"{len(samples)} 个样本的 Hellinger 变换 PCA；PC1 解释 "
                f"{_fmt(100 * hpca['variance'][0] if hpca['variance'].size else 0.0, 1)}%，"
                f"PC2 解释 {_fmt(100 * hpca['variance'][1] if hpca['variance'].size > 1 else 0.0, 1)}%。",
        how_to="每个点为一个样本，颜色代表分组；Hellinger 变换对相对丰度做平方根变换，可降低高丰度特征的主导影响。",
        method="对过滤后特征相对丰度取平方根（Hellinger 变换）后执行 PCA（sklearn, full SVD）。",
        params={"n_features": int(counts.shape[0]), "n_samples": len(samples)},
        tables=["05.tables.pca_hellinger_coords", "05.tables.pca_hellinger_loadings",
                "05.tables.pca_hellinger_variance"],
    )

    # DCA (correspondence analysis with detrending)
    dca = _ca_dca(counts[samples])
    dca_coords = dca["coords"]
    dca_df = pd.DataFrame({
        "sample": [str(s) for s in samples],
        "group": [str(groups[s]) for s in samples],
        "DCA1": dca_coords[:, 0],
        "DCA2": dca_coords[:, 1],
    })
    b.write_table(
        dca_df, level, "tables", "dca_coords",
        title="DCA / 对应分析坐标",
        caption=f"{len(samples)} 个样本的对应分析坐标（去趋势 {dca['n_segments']} 段、SD 重标度）；"
                f"第一惯性 {_fmt(float(dca['inertia'][0]), 4)}、第二惯性 {_fmt(float(dca['inertia'][1]), 4)}。",
    )
    total_inertia = float(np.sum(dca["inertia"]))
    inertia_df = pd.DataFrame({
        "axis": ["DCA1", "DCA2"],
        "inertia": [float(v) for v in dca["inertia"]],
        "proportion": [float(v / total_inertia) if total_inertia > 0 else 0.0 for v in dca["inertia"]],
    })
    b.write_table(
        inertia_df, level, "tables", "dca_inertia",
        title="DCA 轴惯量",
        caption=f"DCA 前两轴惯量：DCA1={_fmt(float(dca['inertia'][0]), 4)}、DCA2={_fmt(float(dca['inertia'][1]), 4)}；"
                f"去趋势段数 {dca['n_segments']}。",
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    for g in group_levels:
        mask = np.array([str(groups[s]) == g for s in samples])
        ax.scatter(dca_coords[mask, 0], dca_coords[mask, 1], s=theme.marker("point"), color=colors[g],
                   alpha=0.82, linewidths=0, label=f"{g} (n={int(mask.sum())})")
    ax.set_xlabel("DCA1")
    ax.set_ylabel("DCA2")
    ax.set_title("Detrended correspondence analysis (DCA)")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, "dca_scatter", title="DCA 排序图",
        caption=f"{len(samples)} 个样本的 DCA（对应分析 + {dca['n_segments']} 段分段线性去趋势 + 段内 SD 重标度）；"
                f"第一轴惯量 {_fmt(float(dca['inertia'][0]), 4)}、第二轴 {_fmt(float(dca['inertia'][1]), 4)}。",
        how_to="每个点为一个样本，颜色代表分组；DCA 适用于梯度较长的群落数据，轴长度以段内标准差为单位。",
        method="对过滤后计数表做卡方标准化对应分析（SVD），沿第一轴按等频分段做分段线性去趋势并重标度。",
        params={"n_segments": int(dca["n_segments"]), "n_samples": len(samples)},
        tables=["05.tables.dca_coords", "05.tables.dca_inertia"],
    )

    _write_text(
        b.package / level / "NOT_APPLICABLE.txt",
        "UniFrac（weighted/unweighted）不适用：输入未提供根树（phylogenetic tree），"
        "无法计算系统发育距离；本模块不伪造 UniFrac 结果。如需 UniFrac，请提供 rooted tree 或 QIIME2/SKBIO 环境。\n",
    )
    _write_text(
        b.package / level / "readme.txt",
        "05.BetaDiversity：5 种距离（Bray-Curtis、Jaccard(binary)、Aitchison(CLR, pseudocount=0.5)、"
        "Hellinger、chi-square）、距离矩阵、PCoA、NMDS、距离热图、Hellinger PCA、DCA 与 "
        "PERMANOVA/PERMDISP/ANOSIM/MRPP。\n"
        f"- 置换检验：{permutations} 次，seed={seed}；ANOSIM/MRPP 为 Python 实现（与 vegan 统计量定义一致），"
        "PERMANOVA/PERMDISP 复用 omicsflow.amplicon 实现。\n"
        "- NMDS：sklearn 非度量 MDS，n_init=4，max_iter=300，固定随机种子；stress 为 Kruskal stress-1（保序回归）。\n"
        "- DCA：对应分析 + 等频分段线性去趋势 + 段内 SD 重标度（实现说明见方法字段）。\n"
        "- UniFrac 不适用，见 NOT_APPLICABLE.txt。\n",
    )
    return {"summary": {"metrics": list(DISTANCE_METRICS), "beta_stats": stats_rows,
                        "unifrac": "not_applicable"}}


# --------------------------------------------------------------------------- level 06


def _read_existing_da(package: Path) -> dict[str, pd.DataFrame]:
    da_dir = package / "4.Differential" / "analysis" / "da"
    tables: dict[str, pd.DataFrame] = {}
    if not da_dir.is_dir():
        return tables
    for method in DA_METHODS_R:
        path = da_dir / f"{method}.tsv"
        if not path.is_file():
            continue
        try:
            df = pd.read_csv(path, sep="\t", dtype={"feature_id": str})
        except Exception:  # noqa: BLE001
            continue
        if "feature_id" not in df.columns:
            continue
        for col in ("effect", "pvalue", "qvalue"):
            if col not in df.columns:
                df[col] = np.nan
            df[col] = pd.to_numeric(df[col], errors="coerce")
        df = df[["feature_id", "effect", "pvalue", "qvalue"]].dropna(subset=["feature_id"])
        df["feature_id"] = df["feature_id"].astype(str)
        df = df.drop_duplicates("feature_id", keep="last")
        tables[method] = df.reset_index(drop=True)
    return tables


def _welch_from_arrays(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized Welch t-test along the last axis; a/b shapes (..., n)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    na, nb = a.shape[-1], b.shape[-1]
    ma, mb = a.mean(axis=-1), b.mean(axis=-1)
    va = a.var(axis=-1, ddof=1) if na > 1 else np.zeros_like(ma)
    vb = b.var(axis=-1, ddof=1) if nb > 1 else np.zeros_like(mb)
    se2 = va / max(na, 1) + vb / max(nb, 1)
    effect = mb - ma
    se = np.sqrt(np.clip(se2, 0.0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        t_stat = np.where(se > 1e-15, effect / se, 0.0)
        df_den = (va / max(na, 1)) ** 2 / max(na - 1, 1) + (vb / max(nb, 1)) ** 2 / max(nb - 1, 1)
        df_w = np.where(df_den > 1e-15, (se2 ** 2) / np.where(df_den > 1e-15, df_den, 1.0), 1.0)
        p_val = 2.0 * stats.t.sf(np.abs(t_stat), np.clip(df_w, 1.0, None))
    p_val = np.where(np.isfinite(p_val), p_val, 1.0)
    return effect, p_val


def _run_python_da(ctx: dict[str, Any], reference: str, target: str,
                   alpha: float) -> tuple[dict[str, pd.DataFrame], str | None]:
    counts: pd.DataFrame = ctx["counts"]
    groups: pd.Series = ctx["groups"]
    ref_samples = [s for s in ctx["samples"] if str(groups[s]) == str(reference)]
    tgt_samples = [s for s in ctx["samples"] if str(groups[s]) == str(target)]
    if len(ref_samples) < 2 or len(tgt_samples) < 2:
        return {}, (f"insufficient samples for DA: reference={reference} n={len(ref_samples)}, "
                    f"target={target} n={len(tgt_samples)} (need >=2 each)")
    pair_samples = ref_samples + tgt_samples
    sub_counts = counts[pair_samples]
    clr = clr_transform(sub_counts).to_numpy(dtype=float)  # features x samples
    features = [str(fid) for fid in counts.index]
    n_ref = len(ref_samples)
    ref_clr = clr[:, :n_ref]
    tgt_clr = clr[:, n_ref:]
    mean_ref = ref_clr.mean(axis=1)
    mean_tgt = tgt_clr.mean(axis=1)
    effect_common = mean_tgt - mean_ref
    n_features = len(features)
    seed = int(ctx["seed"])

    # 1) Welch t-test on CLR
    eff_w, p_w = _welch_from_arrays(ref_clr, tgt_clr)
    q_w = _bh_adjust(p_w)
    welch = pd.DataFrame({"feature_id": features, "effect": eff_w, "pvalue": p_w, "qvalue": q_w})

    # 2) Wilcoxon rank-sum on CLR
    try:
        res_w = stats.mannwhitneyu(tgt_clr.T, ref_clr.T, axis=0, alternative="two-sided",
                                    method="asymptotic")
        p_wil = np.asarray(res_w.pvalue, dtype=float)
    except Exception:  # noqa: BLE001
        p_wil = np.ones(n_features, dtype=float)
    p_wil = np.where(np.isfinite(p_wil), p_wil, 1.0)
    q_wil = _bh_adjust(p_wil)
    wilcox = pd.DataFrame({"feature_id": features, "effect": effect_common, "pvalue": p_wil, "qvalue": q_wil})

    # 3) ALDEx2-like Dirichlet Monte Carlo + Welch t-test on CLR
    n_mc = 64
    rng = np.random.default_rng(seed + 911)
    counts_arr = sub_counts.to_numpy(dtype=float)
    alpha_dir = counts_arr + 0.5
    n_samples = counts_arr.shape[1]
    mc_clr = np.empty((n_mc, n_features, n_samples), dtype=float)
    for j in range(n_samples):
        draws = rng.dirichlet(alpha_dir[:, j], size=n_mc)
        log_draws = np.log(np.clip(draws, 1e-300, None))
        mc_clr[:, :, j] = log_draws - log_draws.mean(axis=1, keepdims=True)
    eff_draws = np.empty((n_mc, n_features), dtype=float)
    p_draws = np.empty((n_mc, n_features), dtype=float)
    for d in range(n_mc):
        mat = mc_clr[d]
        e_d, p_d = _welch_from_arrays(mat[:, :n_ref], mat[:, n_ref:])
        eff_draws[d] = e_d
        p_draws[d] = p_d
    eff_mc = np.median(eff_draws, axis=0)
    p_mc = np.mean(p_draws, axis=0)
    p_mc = np.where(np.isfinite(p_mc), p_mc, 1.0)
    q_mc = _bh_adjust(p_mc)
    aldex = pd.DataFrame({"feature_id": features, "effect": eff_mc, "pvalue": p_mc, "qvalue": q_mc})

    # 4) ANCOM-like pairwise log-ratio Wilcoxon
    iu = np.triu_indices(n_features, 1)
    if n_features >= 2:
        diff_ref = ref_clr[iu[0], :] - ref_clr[iu[1], :]
        diff_tgt = tgt_clr[iu[0], :] - tgt_clr[iu[1], :]
        try:
            res_pair = stats.mannwhitneyu(diff_tgt, diff_ref, axis=1, alternative="two-sided",
                                           method="asymptotic")
            p_pair = np.asarray(res_pair.pvalue, dtype=float)
        except Exception:  # noqa: BLE001
            p_pair = np.ones(diff_ref.shape[0], dtype=float)
        p_pair = np.where(np.isfinite(p_pair), p_pair, 1.0)
        q_pair = _bh_adjust(p_pair)
        min_p = np.ones(n_features, dtype=float)
        min_q = np.ones(n_features, dtype=float)
        np.minimum.at(min_p, iu[0], p_pair)
        np.minimum.at(min_p, iu[1], p_pair)
        np.minimum.at(min_q, iu[0], q_pair)
        np.minimum.at(min_q, iu[1], q_pair)
        w_count = np.zeros(n_features, dtype=int)
        sig_pair = q_pair < alpha
        if sig_pair.any():
            np.add.at(w_count, iu[0][sig_pair], 1)
            np.add.at(w_count, iu[1][sig_pair], 1)
    else:
        min_p = np.ones(n_features, dtype=float)
        min_q = np.ones(n_features, dtype=float)
        w_count = np.zeros(n_features, dtype=int)
    ancom = pd.DataFrame({
        "feature_id": features, "effect": effect_common, "pvalue": min_p, "qvalue": min_q,
        "n_significant_ratios": w_count,
    })

    return {
        "welch_clr": welch, "wilcoxon_clr": wilcox,
        "aldex2_mc": aldex, "ancom_pairwise": ancom,
    }, None


def _level_stat_test(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "06.StatTest"
    plt = _plt()
    counts: pd.DataFrame = ctx["counts"]
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    alpha = float(ctx["alpha"])
    permutations = int(ctx["permutations"])
    taxonomy = ctx["taxonomy"]
    beta_stats = ctx.get("beta_stats", [])

    # integrated beta test summary
    long_rows = []
    for row in beta_stats:
        long_rows.extend([
            {"distance": row["distance"], "test": "PERMANOVA", "statistic_name": "pseudo_F",
             "statistic": row["permanova_pseudo_f"], "p_value": row["permanova_p"],
             "significant": row["permanova_significant"], "permutations": permutations,
             "extra": f"R2={_fmt(row['permanova_r2'], 4)}"},
            {"distance": row["distance"], "test": "PERMDISP", "statistic_name": "F",
             "statistic": row["permdisp_pseudo_f"], "p_value": row["permdisp_p"],
             "significant": row["permdisp_significant"], "permutations": permutations, "extra": ""},
            {"distance": row["distance"], "test": "ANOSIM", "statistic_name": "R",
             "statistic": row["anosim_r"], "p_value": row["anosim_p"],
             "significant": row["anosim_significant"], "permutations": permutations, "extra": ""},
            {"distance": row["distance"], "test": "MRPP", "statistic_name": "A",
             "statistic": row["mrpp_a"], "p_value": row["mrpp_p"],
             "significant": row["mrpp_significant"], "permutations": permutations,
             "extra": f"delta={_fmt(row['mrpp_delta'], 4)}"},
        ])
    beta_test_df = pd.DataFrame(long_rows) if long_rows else pd.DataFrame(
        columns=["distance", "test", "statistic_name", "statistic", "p_value", "significant",
                 "permutations", "extra"])
    b.write_table(
        beta_test_df, level, "tables", "beta_test_summary",
        title="β 多样性群落结构检验汇总（PERMANOVA/PERMDISP/ANOSIM/MRPP）",
        caption=f"{len(DISTANCE_METRICS) if beta_stats else 0} 种距离 × 4 项检验 = {len(beta_test_df)} 行；"
                f"显著（p<{alpha:g}）结果 {int(beta_test_df['significant'].sum()) if len(beta_test_df) else 0} 项，"
                f"置换 {permutations} 次。",
    )
    if beta_stats:
        fig, ax = plt.subplots(figsize=(8.2, 4.6))
        x = np.arange(len(beta_stats))
        width = 0.24
        r2_vals = [float(r["permanova_r2"]) for r in beta_stats]
        anosim_vals = [float(r["anosim_r"]) for r in beta_stats]
        mrpp_vals = [float(r["mrpp_a"]) for r in beta_stats]
        ax.bar(x - width, r2_vals, width=width * 0.94, color=colors[group_levels[0 % len(group_levels)]],
               label="PERMANOVA R2")
        ax.bar(x, anosim_vals, width=width * 0.94, color=colors[group_levels[1 % len(group_levels)]],
               label="ANOSIM R")
        ax.bar(x + width, mrpp_vals, width=width * 0.94, color=colors[group_levels[2 % len(group_levels)]],
               label="MRPP A")
        ax.set_xticks(x)
        ax.set_xticklabels([DISTANCE_LABELS.get(r["distance"], r["distance"]) for r in beta_stats],
                           rotation=18, ha="right")
        ax.set_ylabel("Effect size / agreement statistic")
        ax.set_title(f"Beta diversity structure tests (permutations={permutations})")
        ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
        for i, row in enumerate(beta_stats):
            ax.text(i - width, row["permanova_r2"], f"{row['permanova_p']:.2g}", ha="center",
                    va="bottom", fontsize=6.5)
        b.save_figure(
            fig, level, "beta_test_summary_plot", title="β 多样性检验效应量汇总图",
            caption="；".join(f"{DISTANCE_LABELS.get(r['distance'], r['distance'])}: R2={_fmt(r['permanova_r2'], 3)}"
                             f" (p={_fmt(r['permanova_p'], 3)}), ANOSIM R={_fmt(r['anosim_r'], 3)}, "
                             f"MRPP A={_fmt(r['mrpp_a'], 3)}" for r in beta_stats)
                    + f"；置换 {permutations} 次。",
            how_to="横轴为距离度量，纵轴为统计量大小；PERMANOVA R2 表示分组解释的方差比例，"
                   "ANOSIM R 与 MRPP A 为组间分离/一致度指标；柱上方数字为 PERMANOVA p 值。",
            method="汇总 05.BetaDiversity 的 PERMANOVA（adonis-style）、ANOSIM 与 MRPP 统计量并绘制分组柱状图。",
            params={"permutations": permutations, "alpha": alpha},
            tables=["06.tables.beta_test_summary"],
        )

    # differential abundance: reuse existing package results when present, otherwise embedded Python methods
    existing_da = _read_existing_da(b.package)
    da_error = None
    if existing_da:
        method_tables = existing_da
        da_source = "package_existing:4.Differential/analysis/da"
    else:
        ref, tgt = ctx.get("reference"), ctx.get("target")
        if ref is not None and tgt is not None:
            method_tables, da_error = _run_python_da(ctx, str(ref), str(tgt), alpha)
        else:
            method_tables, da_error = {}, "no reference/target pair available for differential abundance"
        da_source = "python_embedded"
    method_names = [m for m in (*DA_METHODS_R, *DA_METHODS_PY) if m in method_tables]

    da_summary: dict[str, Any] = {"status": "skipped", "source": da_source, "methods": method_names}
    if not method_tables:
        da_summary["status"] = "not_applicable"
        da_summary["reason"] = da_error or "no DA method results available"
        _write_text(
            b.package / level / "da_NOT_APPLICABLE.txt",
            "差异丰度未执行：" + (da_error or "无可用方法结果") + "。\n"
            "未伪造差异丰度结果；请在足够样本量（reference/target 各 >= 2）下重跑，"
            "或提供 4.Differential/analysis/da/*.tsv。\n",
        )
        status_df = pd.DataFrame([{"status": "not_applicable", "reason": da_error or "no input"}])
        b.write_table(
            status_df, level, "tables", "da_status",
            title="差异丰度状态",
            caption=f"差异丰度未执行：{da_error or '样本或方法不足'}（0 个方法，0 个共识命中）。",
        )
    else:
        # merged results
        feature_order: list[str] = [str(f) for f in counts.index]
        for m in method_names:
            for fid in method_tables[m]["feature_id"].astype(str):
                if fid not in set(feature_order):
                    feature_order.append(fid)
        merged = pd.DataFrame({"feature_id": feature_order})
        if taxonomy["available"]:
            deepest = taxonomy["ranks"][-1]
            merged["taxonomy"] = [taxonomy["mapping"][deepest].get(fid, "Unassigned") for fid in feature_order]
        sig_matrix: dict[str, np.ndarray] = {}
        eff_matrix: dict[str, np.ndarray] = {}
        for m in method_names:
            t = method_tables[m].set_index("feature_id").reindex(feature_order)
            eff = pd.to_numeric(t["effect"], errors="coerce").to_numpy(dtype=float)
            qv = pd.to_numeric(t["qvalue"], errors="coerce").to_numpy(dtype=float)
            merged[f"{m}_effect"] = eff
            merged[f"{m}_q"] = qv
            eff_matrix[m] = eff
            sig_matrix[m] = np.isfinite(qv) & np.isfinite(eff) & (qv < alpha) & (np.abs(eff) > 0)
        methods_sig_list = []
        n_sig_arr = []
        consistent_arr = []
        consensus_arr = []
        direction_arr = []
        for i in range(len(feature_order)):
            called = [m for m in method_names if bool(sig_matrix[m][i])]
            signs = [1 if float(eff_matrix[m][i]) > 0 else -1 for m in called]
            consistent = bool(len(signs) == 0 or len(set(signs)) == 1)
            consensus = bool(len(called) >= 2 and consistent)
            methods_sig_list.append(";".join(called))
            n_sig_arr.append(len(called))
            consistent_arr.append(consistent)
            consensus_arr.append(consensus)
            direction_arr.append("+" if signs and signs[0] > 0 else ("-" if signs else ""))
        merged["methods_significant"] = methods_sig_list
        merged["n_methods_significant"] = n_sig_arr
        merged["direction_consistent"] = consistent_arr
        merged["consensus_significant"] = consensus_arr
        merged["direction"] = direction_arr
        with np.errstate(all="ignore"):
            mean_eff = np.nanmean(np.vstack([eff_matrix[m] for m in method_names]), axis=0)
        mean_eff = np.where(np.isfinite(mean_eff), mean_eff, 0.0)
        merged["mean_effect"] = mean_eff
        b.write_table(
            merged, level, "tables", "da_results_all",
            title="差异丰度多方法整合结果",
            caption=f"{len(merged)} 个特征 × {len(method_names)} 个方法（{', '.join(method_names)}）；"
                    f"q < {alpha:g} 且方向一致（至少 2 方法）的共识特征 {int(sum(consensus_arr))} 个；"
                    f"结果来源：{da_source}。",
        )
        hits = merged[merged["consensus_significant"]].sort_values(
            ["n_methods_significant", "mean_effect", "feature_id"],
            ascending=[False, False, True], kind="mergesort").reset_index(drop=True)
        b.write_table(
            hits if len(hits) else merged.iloc[0:0], level, "tables", "da_consensus_hits",
            title="差异丰度共识命中特征",
            caption=f"共识判定：至少 2 个方法 q < {alpha:g} 且方向一致；命中 {len(hits)} 个特征"
                    + (f"，包括 {', '.join(hits['feature_id'].head(5).astype(str))}。" if len(hits) else "（无）。"),
        )
        method_summary_rows = []
        for m in method_names:
            eff = eff_matrix[m]
            qv = pd.to_numeric(merged[f"{m}_q"], errors="coerce").to_numpy(dtype=float)
            sig = sig_matrix[m]
            tested = int((np.isfinite(eff) & np.isfinite(qv)).sum())
            up = int((sig & (eff > 0)).sum())
            down = int((sig & (eff < 0)).sum())
            method_summary_rows.append({
                "method": m, "n_features_tested": tested, "n_significant": int(sig.sum()),
                "n_up_in_target": up, "n_down_in_target": down,
                "min_q_value": float(np.nanmin(qv[np.isfinite(qv)])) if np.isfinite(qv).any() else 1.0,
                "median_effect": float(np.nanmedian(eff[np.isfinite(eff)])) if np.isfinite(eff).any() else 0.0,
                "source": da_source,
            })
        method_summary = pd.DataFrame(method_summary_rows)
        b.write_table(
            method_summary, level, "tables", "da_method_summary",
            title="差异丰度各方法汇总",
            caption="；".join(f"{r['method']}: 显著 {int(r['n_significant'])}/{int(r['n_features_tested'])}"
                             f"（上调 {int(r['n_up_in_target'])}、下调 {int(r['n_down_in_target'])}）"
                             for _, r in method_summary.iterrows()) + "。",
        )

        # method correlation
        corr_rows = []
        n_m = len(method_names)
        corr_mat = np.eye(n_m, dtype=float)
        for i in range(n_m):
            for j in range(i + 1, n_m):
                mi, mj = method_names[i], method_names[j]
                both = np.isfinite(eff_matrix[mi]) & np.isfinite(eff_matrix[mj])
                rho_val, p_val = 0.0, 1.0
                if int(both.sum()) >= 3 and np.ptp(eff_matrix[mi][both]) > 0 and np.ptp(eff_matrix[mj][both]) > 0:
                    try:
                        res = stats.spearmanr(eff_matrix[mi][both], eff_matrix[mj][both])
                        rho_val, p_val = float(res.statistic), float(res.pvalue)
                    except Exception:  # noqa: BLE001
                        rho_val, p_val = 0.0, 1.0
                if not np.isfinite(rho_val):
                    rho_val = 0.0
                if not np.isfinite(p_val):
                    p_val = 1.0
                corr_mat[i, j] = corr_mat[j, i] = rho_val
                corr_rows.append({
                    "method_a": mi, "method_b": mj, "n_features": int(both.sum()),
                    "spearman_rho": rho_val, "spearman_p": p_val,
                })
        corr_df = pd.DataFrame(corr_rows) if corr_rows else pd.DataFrame(
            columns=["method_a", "method_b", "n_features", "spearman_rho", "spearman_p"])
        b.write_table(
            corr_df, level, "tables", "da_method_correlation",
            title="差异丰度方法间效应相关",
            caption=f"{len(corr_df)} 对方法的效应 Spearman 相关"
                    + ("；" + "；".join(f"{r['method_a']}~{r['method_b']}: rho={_fmt(r['spearman_rho'], 3)}"
                                       for _, r in corr_df.iterrows()) if len(corr_df) else "") + "。",
        )
        corr_mat_df = pd.DataFrame(corr_mat, columns=method_names)
        corr_mat_df.insert(0, "method", method_names)
        b.write_table(
            corr_mat_df, level, "tables", "da_method_correlation_matrix",
            title="差异丰度方法间相关矩阵",
            caption=f"{n_m}×{n_m} 方法间效应 Spearman 相关矩阵（对角线为 1）。",
        )

        # significant patterns (UpSet-like)
        pattern_map: dict[str, list[str]] = {}
        for idx, fid in enumerate(feature_order):
            members = [m for m in method_names if bool(sig_matrix[m][idx])]
            if not members:
                continue
            key = ";".join(members)
            pattern_map.setdefault(key, []).append(str(fid))
        pattern_rows = [{"pattern": k, "n_methods": len(k.split(";")), "n_features": len(v),
                         "features": ";".join(v[:50])} for k, v in pattern_map.items()]
        pattern_df = pd.DataFrame(pattern_rows) if pattern_rows else pd.DataFrame(
            columns=["pattern", "n_methods", "n_features", "features"])
        if len(pattern_df):
            pattern_df = pattern_df.sort_values(["n_features", "pattern"],
                                                ascending=[False, True], kind="mergesort").reset_index(drop=True)
        b.write_table(
            pattern_df, level, "tables", "da_significant_patterns",
            title="差异丰度显著特征方法交集模式",
            caption=f"共 {len(pattern_df)} 种方法交集模式、"
                    f"{int(pattern_df['n_features'].sum()) if len(pattern_df) else 0} 个（特征×方法）显著命中；"
                    "按命中特征数降序排列。",
        )

        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        if len(pattern_df):
            show = pattern_df.head(15).iloc[::-1]
            ax.barh(range(len(show)), show["n_features"].to_numpy(dtype=float),
                    color=theme.color("accent"), height=0.7)
            ax.set_yticks(range(len(show)))
            ax.set_yticklabels([str(v)[:48] for v in show["pattern"]], fontsize=7)
            ax.set_xlabel("Number of features")
        else:
            ax.text(0.5, 0.5, f"0 significant features at q < {alpha:g}", ha="center", va="center",
                    transform=ax.transAxes, color=theme.color("muted"))
            ax.set_xticks([]); ax.set_yticks([])
        ax.set_title("DA method intersection patterns (q < {:.2g})".format(alpha))
        b.save_figure(
            fig, level, "da_method_intersection", title="差异丰度方法显著集合交集图",
            caption=f"{len(method_names)} 个方法在 q < {alpha:g} 下的显著特征交集模式："
                    + (("；".join(f"{r['pattern']}: {int(r['n_features'])}" for _, r in pattern_df.head(6).iterrows()))
                       if len(pattern_df) else "无显著特征")
                    + f"；共识命中 {len(hits)} 个。",
            how_to="纵轴为显著方法组合（分号分隔），横轴为该交集模式的特征数；用于查看方法间一致与特异信号。",
            method=f"对各方法按 q < {alpha:g} 且 effect != 0 判定显著，按方法成员集合统计特征数并绘制横向柱状图（UpSet 风格）。",
            params={"alpha_da": alpha, "methods": method_names},
            tables=["06.tables.da_significant_patterns", "06.tables.da_method_summary"],
        )

        # volcano per method
        for m in method_names:
            eff = eff_matrix[m]
            qv = pd.to_numeric(merged[f"{m}_q"], errors="coerce").to_numpy(dtype=float)
            finite = np.isfinite(eff) & np.isfinite(qv)
            fig, ax = plt.subplots(figsize=(6.4, 4.6))
            if finite.any():
                e_vals = eff[finite]
                y_vals = -np.log10(np.clip(qv[finite], 1e-300, 1.0))
                sig_mask = (qv[finite] < alpha) & (np.abs(e_vals) > 0)
                up_mask = sig_mask & (e_vals > 0)
                down_mask = sig_mask & (e_vals < 0)
                ns_mask = ~sig_mask
                ax.scatter(e_vals[ns_mask], y_vals[ns_mask], s=13, color=theme.neutral_color(),
                           alpha=0.55, linewidths=0, label="not significant")
                ax.scatter(e_vals[up_mask], y_vals[up_mask], s=16, color=theme.up_color(),
                           alpha=0.85, linewidths=0, label="higher in target")
                ax.scatter(e_vals[down_mask], y_vals[down_mask], s=16, color=theme.down_color(),
                           alpha=0.85, linewidths=0, label="lower in target")
                ax.axhline(-math.log10(alpha), color=theme.color("ink"), lw=0.8, ls="--")
                ax.axvline(0.0, color=theme.color("spine"), lw=0.7)
                ax.set_xlabel("Effect (target - reference)")
                ax.set_ylabel("-log10(q value)")
                ax.legend(frameon=False, fontsize=7, loc="best")
            else:
                ax.text(0.5, 0.5, "no finite results", ha="center", va="center", transform=ax.transAxes)
            n_sig_m = int(np.sum(np.isfinite(eff) & np.isfinite(qv) & (qv < alpha) & (np.abs(eff) > 0)))
            ax.set_title(f"DA volcano - {m} (n_sig={n_sig_m})")
            b.save_figure(
                fig, level, f"da_volcano_{m}", title=f"差异丰度火山图（{m}）",
                caption=f"方法 {m} 对 {int(finite.sum())} 个特征检验；q < {alpha:g} 且效应非零的显著特征 "
                        f"{n_sig_m} 个（目标组升高 {int(np.sum(np.isfinite(eff) & np.isfinite(qv) & (qv < alpha) & (eff > 0)))}、"
                        f"降低 {int(np.sum(np.isfinite(eff) & np.isfinite(qv) & (qv < alpha) & (eff < 0)))}）；"
                        f"虚线为 q={alpha:g} 阈值。",
                how_to="横轴为效应值（目标组减参考组，CLR/对数尺度），纵轴为 -log10(q)；"
                       "红点表示目标组显著升高，蓝点表示显著降低，灰点为不显著。",
                method=f"读取 {da_source} 的 {m} 结果，取有限 effect 与 q 值绘制火山图并标注显著性与方向。",
                params={"method": m, "alpha_da": alpha},
                tables=["06.tables.da_results_all", "06.tables.da_method_summary"],
            )

        # consensus lollipop
        fig, ax = plt.subplots(figsize=(7.4, 4.8))
        if len(hits):
            show_hits = hits.head(25).iloc[::-1]
            y = np.arange(len(show_hits))
            vals = show_hits["mean_effect"].to_numpy(dtype=float)
            bar_colors = [theme.up_color() if v > 0 else theme.down_color() for v in vals]
            ax.barh(y, vals, color=bar_colors, height=0.68)
            ax.set_yticks(y)
            ax.set_yticklabels([str(v)[:34] for v in show_hits["feature_id"]], fontsize=7.5)
            ax.axvline(0.0, color=theme.color("ink"), lw=0.8)
            ax.set_xlabel("Mean effect across methods")
        else:
            ax.text(0.5, 0.5, f"0 consensus features at q < {alpha:g} (>=2 methods, consistent direction)",
                    ha="center", va="center", transform=ax.transAxes, color=theme.color("muted"))
            ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"Consensus DA features (n={len(hits)}, q < {alpha:g})")
        b.save_figure(
            fig, level, "da_consensus_lollipop", title="差异丰度共识特征图",
            caption=f"至少 2 个方法 q < {alpha:g} 且方向一致的共识特征共 {len(hits)} 个"
                    + (f"（展示前 {min(25, len(hits))} 个）；"
                       f"效应范围 {_fmt(float(hits['mean_effect'].min()), 3)} 至 {_fmt(float(hits['mean_effect'].max()), 3)}。"
                       if len(hits) else "。"),
            how_to="横轴为多方法平均效应（目标组减参考组），纵轴为特征；红色表示目标组相对升高，蓝色表示降低。",
            method="对每个特征汇总各方法 effect 均值，按共识标准（>=2 方法 q 显著且方向一致）筛选后绘制水平柱状图。",
            params={"n_consensus": int(len(hits)), "alpha_da": alpha},
            tables=["06.tables.da_consensus_hits", "06.tables.da_results_all"],
        )

        # effect heatmap top features
        if len(merged):
            merged_rank = merged.copy()
            merged_rank["_min_q"] = merged_rank[[f"{m}_q" for m in method_names]].min(axis=1)
            merged_rank = merged_rank.sort_values(
                ["consensus_significant", "n_methods_significant", "_min_q", "feature_id"],
                ascending=[False, False, True, True], kind="mergesort")
            top_feat = merged_rank["feature_id"].head(min(30, len(merged_rank))).tolist()
            pos = {fid: i for i, fid in enumerate(feature_order)}
            mat_e = np.zeros((len(top_feat), len(method_names)), dtype=float)
            for r_i, fid in enumerate(top_feat):
                for c_i, m in enumerate(method_names):
                    val = eff_matrix[m][pos[fid]]
                    mat_e[r_i, c_i] = float(val) if np.isfinite(val) else 0.0
            emat_df = pd.DataFrame(mat_e, columns=method_names)
            emat_df.insert(0, "feature_id", top_feat)
            b.write_table(
                emat_df, level, "tables", "da_effect_matrix",
                title="差异丰度效应矩阵（重点特征×方法）",
                caption=f"筛选 {len(top_feat)} 个重点特征（共识/显著方法数/最小 q 排序）× {len(method_names)} 个方法的效应矩阵。",
            )
            fig, ax = plt.subplots(figsize=(max(4.8, 1.2 * len(method_names) + 2.4),
                                            max(4.4, 0.22 * len(top_feat) + 2.0)))
            lim = float(np.max(np.abs(mat_e))) if mat_e.size else 1.0
            lim = lim if lim > 0 else 1.0
            im = ax.imshow(mat_e, aspect="auto", cmap=theme.diverging_cmap(), vmin=-lim, vmax=lim,
                           interpolation="nearest")
            ax.set_xticks(range(len(method_names)))
            ax.set_xticklabels(method_names, rotation=30, ha="right", fontsize=8)
            ax.set_yticks(range(len(top_feat)))
            ax.set_yticklabels([str(f)[:30] for f in top_feat], fontsize=7)
            ax.set_title(f"DA effect matrix (top {len(top_feat)} features)")
            fig.colorbar(im, ax=ax, shrink=0.78, label="Effect")
            b.save_figure(
                fig, level, "da_effect_heatmap", title="差异丰度效应热图",
                caption=f"最多 30 个重点特征在 {len(method_names)} 个方法中的效应热图"
                        f"（实际展示 {len(top_feat)} 个特征）；色阶对称范围 ±{_fmt(lim, 3)}，0 为白色。",
                how_to="行为特征、列为方法，红色表示目标组相对升高、蓝色表示降低；颜色一致说明方法间方向一致。",
                method="按共识/显著方法数/最小 q 排序选取最多 30 个特征，汇总各方法 effect 并用发散色板绘制热图。",
                params={"n_features": len(top_feat), "methods": method_names},
                tables=["06.tables.da_effect_matrix", "06.tables.da_results_all"],
            )

        # top consensus hit boxplots
        pair_ref, pair_tgt = ctx.get("reference"), ctx.get("target")
        if pair_ref is not None and pair_tgt is not None:
            box_samples = [s for s in samples if str(groups[s]) in (str(pair_ref), str(pair_tgt))]
            box_groups = [str(pair_ref), str(pair_tgt)]
        else:
            box_samples = list(samples)
            box_groups = list(group_levels)
        if len(hits):
            rel_all = ctx["relative"]
            clr_all = clr_transform(counts[box_samples])
            for _, hrow in hits.head(min(5, len(hits))).iterrows():
                fid = str(hrow["feature_id"])
                if fid not in counts.index:
                    continue
                tok = _safe_token(fid, maxlen=40)
                box_df = pd.DataFrame({
                    "sample": [str(s) for s in box_samples],
                    "group": [str(groups[s]) for s in box_samples],
                    "relative_abundance": [float(rel_all.loc[fid, s]) for s in box_samples],
                    "clr": [float(clr_all.loc[fid, s]) for s in box_samples],
                })
                b.write_table(
                    box_df, level, "tables", f"da_hit_{tok}",
                    title=f"共识命中特征 {fid} 样本丰度",
                    caption=f"特征 {fid} 在 {len(box_samples)} 个样本中的相对丰度与 CLR；"
                            f"共识方法 {hrow['methods_significant']}（{int(hrow['n_methods_significant'])} 个方法）。",
                )
                fig, ax = plt.subplots(figsize=(5.4, 4.3))
                data = [box_df.loc[box_df["group"] == g, "relative_abundance"].to_numpy(dtype=float)
                        for g in box_groups]
                bp = ax.boxplot(data, tick_labels=box_groups, patch_artist=True, widths=0.55,
                                medianprops={"color": theme.color("ink"), "linewidth": 1.0},
                                whiskerprops={"color": theme.color("spine")},
                                capprops={"color": theme.color("spine")},
                                boxprops={"edgecolor": theme.color("spine")})
                for patch, g in zip(bp["boxes"], box_groups):
                    patch.set_facecolor(colors.get(g, theme.color("accent")))
                    patch.set_alpha(0.7)
                rng = np.random.default_rng(int(ctx["seed"]) + 1300)
                for i_g, g in enumerate(box_groups, start=1):
                    vals = data[i_g - 1]
                    jitter = rng.uniform(-0.14, 0.14, size=len(vals))
                    ax.scatter(np.full(len(vals), i_g, dtype=float) + jitter, vals, s=11,
                               color=theme.color("ink"), alpha=0.55, linewidths=0)
                ax.set_ylabel("Relative abundance")
                ax.set_xlabel("Group")
                ax.set_title(f"Consensus hit: {str(fid)[:36]} (n_methods={int(hrow['n_methods_significant'])})")
                b.save_figure(
                    fig, level, f"da_hit_box_{tok}", title=f"共识命中特征 {fid} 分组箱线图",
                    caption=f"共识差异特征 {fid} 在 {len(box_samples)} 个样本中的相对丰度分布"
                            f"（{', '.join(box_groups)}）；显著方法：{hrow['methods_significant']}；"
                            f"平均效应 {_fmt(hrow['mean_effect'], 3)}。",
                    how_to="箱体为组内四分位距、中线为中位数，散点为单个样本；组间分离越明显且 q 越小，差异越可靠。",
                    method="从共识命中表取前 5 个特征，按分组绘制相对丰度箱线图并叠加样本散点（固定随机种子）。",
                    params={"feature_id": fid, "n_methods": int(hrow["n_methods_significant"])},
                    tables=[f"06.tables.da_hit_{tok}", "06.tables.da_consensus_hits"],
                )
        da_summary.update({
            "status": "ok", "n_consensus_significant": int(len(hits)),
            "n_features": int(len(merged)), "alpha_da": alpha,
            "method_summary": method_summary_rows,
        })

    _write_text(
        b.package / level / "readme.txt",
        "06.StatTest：PERMANOVA/PERMDISP/ANOSIM/MRPP 汇总表与图；差异丰度多方法整合与出图。\n"
        f"- 差异丰度来源：{da_source}；阈值 q < {alpha:g}（BH 校正），共识=至少 2 方法显著且方向一致。\n"
        "- 若交付包已有 4.Differential/analysis/da/*.tsv（ANCOM-BC2/MaAsLin2/LinDA/ALDEx2），直接读取并重算共识；\n"
        "  若不存在则使用内置 Python 实现（welch_clr、wilcoxon_clr、aldex2_mc 64 次 Dirichlet 抽样、ancom_pairwise 成对 log-ratio Wilcoxon），\n"
        "  这些是确定性离线近似而非 R 包本体，已在方法字段与 source 中注明。\n",
    )
    return {"summary": {"da": da_summary, "beta_long_rows": int(len(beta_test_df))}}


# --------------------------------------------------------------------------- level 07


def _spearman_feature_matrix(feature_values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """feature_values shape (features, samples); returns rho and p matrices."""
    n_feat = feature_values.shape[0]
    if n_feat < 2:
        return np.ones((n_feat, n_feat)), np.ones((n_feat, n_feat))
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rho, pval = stats.spearmanr(feature_values, axis=1)
    rho = np.atleast_2d(np.asarray(rho, dtype=float))
    pval = np.atleast_2d(np.asarray(pval, dtype=float))
    rho = np.nan_to_num(rho, nan=0.0, posinf=0.0, neginf=0.0)
    pval = np.nan_to_num(pval, nan=1.0, posinf=1.0, neginf=1.0)
    np.fill_diagonal(rho, 1.0)
    np.fill_diagonal(pval, 1.0)
    return rho, pval


def _network_metrics_pure(edges_df: pd.DataFrame, feature_ids: list[str],
                          taxonomy: dict[str, Any] | None = None) -> dict[str, Any]:
    """Pure-Python basic network metrics when networkx is unavailable."""
    nodes = {str(f) for f in feature_ids}
    adj: dict[str, dict[str, float]] = {n: {} for n in nodes}
    for _, row in edges_df.iterrows():
        a, c = str(row["feature_a"]), str(row["feature_b"])
        if a == c:
            continue
        nodes.add(a); nodes.add(c)
        adj.setdefault(a, {})[c] = max(float(row["abs_rho"]), 0.0)
        adj.setdefault(c, {})[a] = max(float(row["abs_rho"]), 0.0)
    degree = {n: len(adj.get(n, {})) for n in nodes}
    weighted = {n: float(sum(adj.get(n, {}).values())) for n in nodes}
    seen: set[str] = set()
    n_comp = n_iso = 0
    for n in nodes:
        if n in seen:
            continue
        stack = [n]; seen.add(n); comp = []
        while stack:
            cur = stack.pop(); comp.append(cur)
            for nb in adj.get(cur, {}):
                if nb not in seen:
                    seen.add(nb); stack.append(nb)
        n_comp += 1
        if len(comp) == 1:
            n_iso += 1
    taxonomy_map = None
    if taxonomy and taxonomy.get("available"):
        taxonomy_map = taxonomy["mapping"][taxonomy["ranks"][-1]]
    node_rows = [{
        "feature_id": node, "taxonomy": str(taxonomy_map.get(node, "Unassigned")) if taxonomy_map is not None else "",
        "degree": int(degree[node]), "weighted_degree": float(weighted[node]),
        "closeness": 0.0, "betweenness": 0.0, "module": "isolated",
    } for node in sorted(nodes)]
    nodes_df = pd.DataFrame(node_rows).sort_values(
        ["degree", "weighted_degree", "feature_id"], ascending=[False, False, True],
        kind="mergesort").reset_index(drop=True)
    n_nodes = len(nodes)
    n_edges = sum(len(v) for v in adj.values()) // 2
    denom = n_nodes * (n_nodes - 1) / 2.0
    summary = {
        "n_nodes": int(n_nodes), "n_edges": int(n_edges),
        "n_positive_edges": int((edges_df["rho"] > 0).sum()) if len(edges_df) else 0,
        "n_negative_edges": int((edges_df["rho"] < 0).sum()) if len(edges_df) else 0,
        "density": float(n_edges / denom) if denom > 0 else 0.0,
        "n_components": int(n_comp), "n_isolated": int(n_iso), "modularity": 0.0,
        "mean_degree": float(np.mean(list(degree.values()))) if degree else 0.0,
        "max_degree": int(max(degree.values())) if degree else 0, "n_modules": 0,
    }
    return {"nodes": nodes_df, "summary": summary, "graph": None, "communities": [],
            "edges": edges_df.copy()}


def _network_metrics(edges_df: pd.DataFrame, feature_ids: list[str],
                     taxonomy: dict[str, Any] | None = None) -> dict[str, Any]:
    try:
        import networkx as nx
    except Exception:  # optional dependency: keep basic metrics available in base env
        return _network_metrics_pure(edges_df, feature_ids, taxonomy)

    graph = nx.Graph()
    for fid in feature_ids:
        graph.add_node(str(fid))
    for _, row in edges_df.iterrows():
        a, c = str(row["feature_a"]), str(row["feature_b"])
        abs_rho = float(row["abs_rho"])
        graph.add_edge(a, c, weight=abs_rho, distance=max(1.0 - abs_rho, 1e-6),
                       sign=1 if float(row["rho"]) >= 0 else -1, rho=float(row["rho"]))
    if graph.number_of_nodes() == 0:
        return {"nodes": pd.DataFrame(columns=["feature_id", "degree"]), "summary": {}, "graph": graph}
    degree = dict(graph.degree())
    weighted_degree = {node: float(sum(graph[node][nbr]["weight"] for nbr in graph.neighbors(node)))
                       for node in graph.nodes}
    try:
        closeness = nx.closeness_centrality(graph)
    except Exception:  # noqa: BLE001
        closeness = {node: 0.0 for node in graph.nodes}
    try:
        betweenness = nx.betweenness_centrality(graph, weight="distance", normalized=True)
    except Exception:  # noqa: BLE001
        betweenness = {node: 0.0 for node in graph.nodes}
    module_map: dict[str, str] = {}
    communities: list[list[str]] = []
    if graph.number_of_edges() > 0:
        try:
            from networkx.algorithms.community import greedy_modularity_communities

            raw_communities = [sorted(str(n) for n in comm)
                               for comm in greedy_modularity_communities(graph, weight="weight")]
            communities = sorted(raw_communities, key=lambda c: (-len(c), c[0] if c else ""))
            for idx, comm in enumerate(communities, start=1):
                for node in comm:
                    module_map[node] = f"module_{idx}"
            modularity = float(nx.algorithms.community.modularity(
                graph, [set(c) for c in raw_communities], weight="weight"))
        except Exception:  # noqa: BLE001
            modularity = 0.0
            communities = []
    else:
        modularity = 0.0
    for node in graph.nodes:
        module_map.setdefault(str(node), "isolated")
    taxonomy_map = None
    if taxonomy and taxonomy.get("available"):
        taxonomy_map = taxonomy["mapping"][taxonomy["ranks"][-1]]
    node_rows = []
    for node in sorted(graph.nodes, key=str):
        node_rows.append({
            "feature_id": str(node),
            "taxonomy": str(taxonomy_map.get(str(node), "Unassigned")) if taxonomy_map is not None else "",
            "degree": int(degree.get(node, 0)),
            "weighted_degree": float(weighted_degree.get(node, 0.0)),
            "closeness": float(closeness.get(node, 0.0)),
            "betweenness": float(betweenness.get(node, 0.0)),
            "module": module_map.get(str(node), "isolated"),
        })
    nodes_df = pd.DataFrame(node_rows).sort_values(
        ["degree", "weighted_degree", "feature_id"], ascending=[False, False, True],
        kind="mergesort").reset_index(drop=True)
    components = list(nx.connected_components(graph))
    summary = {
        "n_nodes": int(graph.number_of_nodes()),
        "n_edges": int(graph.number_of_edges()),
        "n_positive_edges": int((edges_df["rho"] > 0).sum()) if len(edges_df) else 0,
        "n_negative_edges": int((edges_df["rho"] < 0).sum()) if len(edges_df) else 0,
        "density": float(nx.density(graph)) if graph.number_of_nodes() > 1 else 0.0,
        "n_components": int(len(components)),
        "n_isolated": int(sum(1 for comp in components if len(comp) == 1)),
        "modularity": float(modularity),
        "mean_degree": float(np.mean(list(degree.values()))) if degree else 0.0,
        "max_degree": int(max(degree.values())) if degree else 0,
        "n_modules": int(len([m for m in set(module_map.values()) if m != "isolated"])),
    }
    return {"nodes": nodes_df, "summary": summary, "graph": graph, "communities": communities,
            "module_map": module_map}


def _env_associations(ctx: dict[str, Any]) -> tuple[list[dict[str, Any]], pd.DataFrame, pd.DataFrame]:
    meta: pd.DataFrame = ctx["meta"]
    samples: list[str] = ctx["samples"]
    rel = ctx["relative"]
    feature_ids = [str(f) for f in rel.index]
    values = rel.to_numpy(dtype=float)
    alpha = float(ctx["alpha"])
    sample_set = list(samples)
    candidate_cols = [c for c in meta.columns if c not in ("sample",)]
    group_col = ctx["group_col"]
    if group_col not in candidate_cols:
        candidate_cols = [group_col] + candidate_cols
    else:
        candidate_cols = [group_col] + [c for c in candidate_cols if c != group_col]
    var_summaries: list[dict[str, Any]] = []
    tested_tables: list[pd.DataFrame] = []
    tested_names: list[str] = []
    for col in candidate_cols:
        series = meta.loc[sample_set, col] if col in meta.columns else pd.Series(index=sample_set, dtype=str)
        raw = series.astype(str).replace({"nan": "", "None": "", "NA": ""})
        nonempty = raw[raw.str.len() > 0]
        if nonempty.empty:
            var_summaries.append({"variable": col, "type": "empty", "n_levels": 0, "n_samples_valid": 0,
                                  "test": "none", "n_tested": 0, "n_significant": 0,
                                  "min_q": 1.0, "status": "skipped_empty",
                                  "note": "all values missing/empty"})
            continue
        numeric = pd.to_numeric(nonempty, errors="coerce")
        is_continuous = (col != group_col and numeric.notna().sum() >= 3
                         and numeric.notna().mean() >= 0.8 and numeric.nunique() > 2)
        if is_continuous:
            x_series = numeric.reindex(sample_set)
            mask = x_series.notna().to_numpy()
            x_vals = x_series.to_numpy(dtype=float)[mask]
            if np.ptp(x_vals) <= 0:
                var_summaries.append({"variable": col, "type": "continuous", "n_levels": 0,
                                      "n_samples_valid": int(mask.sum()), "test": "spearman",
                                      "n_tested": 0, "n_significant": 0, "min_q": 1.0,
                                      "status": "skipped_constant", "note": "constant numeric values"})
                continue
            rho_vals = np.zeros(len(feature_ids), dtype=float)
            p_vals = np.ones(len(feature_ids), dtype=float)
            for k in range(len(feature_ids)):
                y = values[k, mask]
                if np.ptp(y) <= 0:
                    continue
                try:
                    res = stats.spearmanr(x_vals, y)
                    rho_v, p_v = float(res.statistic), float(res.pvalue)
                    if not np.isfinite(rho_v):
                        rho_v = 0.0
                    if not np.isfinite(p_v):
                        p_v = 1.0
                except Exception:  # noqa: BLE001
                    rho_v, p_v = 0.0, 1.0
                rho_vals[k], p_vals[k] = rho_v, p_v
            q_vals = _bh_adjust(p_vals)
            sig = q_vals < alpha
            df = pd.DataFrame({
                "variable": col, "variable_type": "continuous", "feature_id": feature_ids,
                "test": "spearman", "statistic": rho_vals, "p_value": p_vals, "q_value": q_vals,
                "n": int(mask.sum()), "n_levels": int(numeric.nunique()),
                "effect": rho_vals, "effect_note": "spearman_rho",
                "significant": sig,
            })
            tested_type = "continuous"
            n_levels = int(numeric.nunique())
        else:
            levels = sorted(str(v) for v in nonempty.unique())
            if len(levels) < 2:
                var_summaries.append({"variable": col, "type": "categorical", "n_levels": len(levels),
                                      "n_samples_valid": int(len(nonempty)), "test": "none",
                                      "n_tested": 0, "n_significant": 0, "min_q": 1.0,
                                      "status": "skipped_single_level",
                                      "note": f"only one level: {levels[0] if levels else ''}"})
                continue
            level_masks = {lv: (raw == lv).to_numpy() for lv in levels}
            stats_arr = np.zeros(len(feature_ids), dtype=float)
            p_arr = np.ones(len(feature_ids), dtype=float)
            effects = np.zeros(len(feature_ids), dtype=float)
            notes: list[str] = []
            test_name = "mann_whitney_u" if len(levels) == 2 else "kruskal_wallis"
            for k in range(len(feature_ids)):
                groups_vals = [values[k, level_masks[lv]] for lv in levels if level_masks[lv].sum() > 0]
                if len(groups_vals) < 2:
                    continue
                if len(levels) == 2:
                    a_vals, b_vals = groups_vals[0], groups_vals[1]
                    try:
                        if np.ptp(np.concatenate([a_vals, b_vals])) <= 0:
                            st, pv = 0.0, 1.0
                        else:
                            res = stats.mannwhitneyu(b_vals, a_vals, alternative="two-sided",
                                                     method="asymptotic")
                            st, pv = float(res.statistic), float(res.pvalue)
                    except Exception:  # noqa: BLE001
                        st, pv = 0.0, 1.0
                    eff = float(np.mean(b_vals) - np.mean(a_vals)) if len(a_vals) and len(b_vals) else 0.0
                    note = f"{levels[1]}_minus_{levels[0]}"
                else:
                    try:
                        if np.ptp(np.concatenate(groups_vals)) <= 0:
                            st, pv = 0.0, 1.0
                        else:
                            res = stats.kruskal(*groups_vals)
                            st, pv = float(res.statistic), float(res.pvalue)
                    except Exception:  # noqa: BLE001
                        st, pv = 0.0, 1.0
                    means = [float(np.mean(v)) if len(v) else 0.0 for v in groups_vals]
                    eff = max(means) - min(means)
                    note = f"max_minus_min_range_{len(levels)}_levels"
                if not np.isfinite(st):
                    st = 0.0
                if not np.isfinite(pv):
                    pv = 1.0
                stats_arr[k], p_arr[k], effects[k] = st, pv, eff
                notes.append(note)
            q_arr = _bh_adjust(p_arr)
            sig = q_arr < alpha
            df = pd.DataFrame({
                "variable": col, "variable_type": "categorical", "feature_id": feature_ids,
                "test": test_name, "statistic": stats_arr, "p_value": p_arr, "q_value": q_arr,
                "n": int(len(nonempty)), "n_levels": int(len(levels)),
                "effect": effects, "effect_note": notes[0] if notes else "",
                "significant": sig,
            })
            tested_type = "categorical"
            n_levels = int(len(levels))
        df = df.sort_values(["q_value", "p_value", "feature_id"], ascending=[True, True, True],
                            kind="mergesort").reset_index(drop=True)
        tested_tables.append(df)
        tested_names.append(col)
        var_summaries.append({
            "variable": col, "type": tested_type, "n_levels": n_levels,
            "n_samples_valid": int(df["n"].iloc[0]) if len(df) else 0,
            "test": str(df["test"].iloc[0]) if len(df) else "none",
            "n_tested": int(len(df)), "n_significant": int(df["significant"].sum()) if len(df) else 0,
            "min_q": float(df["q_value"].min()) if len(df) else 1.0,
            "status": "ok",
            "note": f"top feature {df['feature_id'].iloc[0]}" if len(df) else "no features",
        })
    combined = pd.concat(tested_tables, ignore_index=True) if tested_tables else pd.DataFrame(
        columns=["variable", "variable_type", "feature_id", "test", "statistic", "p_value",
                 "q_value", "n", "n_levels", "effect", "effect_note", "significant"])
    summary_df = pd.DataFrame(var_summaries)
    return tested_tables, combined, summary_df


def _micropita_scores(ctx: dict[str, Any]) -> dict[str, Any]:
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    counts: pd.DataFrame = ctx["counts"]
    n = len(samples)
    n_select = max(1, min(n, max(2, min(10, n // 10))))
    dists = _get_distances(ctx)
    bc = np.asarray(dists["bray_curtis"], dtype=float)
    pcoa = _pcoa(bc, n_axes=min(4, max(1, n - 1)))
    coords = pcoa["coords"]
    if coords.shape[1] < 2:
        coords = np.hstack([coords, np.zeros((n, 2 - coords.shape[1]))])
    # extreme: norm of first 4 PCoA axes
    score_extreme = np.sqrt(np.sum(coords[:, : min(4, coords.shape[1])] ** 2, axis=1))
    selected_extreme = list(np.argsort(-score_extreme, kind="mergesort")[:n_select])
    # distinct: mean distance to other samples
    if n > 1:
        score_distinct = (bc.sum(axis=1) - np.diag(bc)) / (n - 1)
    else:
        score_distinct = np.zeros(n)
    selected_distinct = list(np.argsort(-score_distinct, kind="mergesort")[:n_select])
    # discriminant: projection on between-group CLR mean difference
    clr = clr_transform(counts[samples]).T.to_numpy(dtype=float)  # samples x features
    ref = ctx.get("reference")
    tgt = ctx.get("target")
    pair_groups = None
    if ref is not None and tgt is not None and str(ref) in group_levels and str(tgt) in group_levels:
        pair_groups = (str(ref), str(tgt))
    elif len(group_levels) >= 2:
        ordered = sorted(group_levels)
        pair_groups = (ordered[0], ordered[1])
    if pair_groups is not None:
        ref_s = [samples.index(s) for s in samples if str(groups[s]) == pair_groups[0]]
        tgt_s = [samples.index(s) for s in samples if str(groups[s]) == pair_groups[1]]
        if ref_s and tgt_s:
            direction = clr[tgt_s].mean(axis=0) - clr[ref_s].mean(axis=0)
            score_discriminant = clr @ direction
            order_desc = list(np.argsort(-score_discriminant, kind="mergesort"))
            n_high = int(math.ceil(n_select / 2))
            n_low = n_select - n_high
            selected = []
            for idx in order_desc:
                if len(selected) < n_high:
                    selected.append(idx)
            for idx in order_desc[::-1]:
                if idx not in selected and len(selected) < n_high + n_low:
                    selected.append(idx)
            for idx in order_desc:
                if len(selected) < n_select:
                    selected.append(idx)
            selected_discriminant = selected[:n_select]
            disc_note = f"projection on {pair_groups[1]}-{pair_groups[0]} CLR mean difference"
        else:
            score_discriminant = np.abs(coords[:, 0])
            selected_discriminant = list(np.argsort(-score_discriminant, kind="mergesort")[:n_select])
            disc_note = "fallback |PCoA1|"
    else:
        score_discriminant = np.abs(coords[:, 0])
        selected_discriminant = list(np.argsort(-score_discriminant, kind="mergesort")[:n_select])
        disc_note = "fallback |PCoA1| (single group)"
    # diverse: greedy farthest-point sampling
    if n > 0:
        first = int(np.argmax(score_distinct))
        selected_diverse = [first]
        sel_scores = [float(score_distinct[first])]
        while len(selected_diverse) < n_select:
            dmin = np.min(bc[:, selected_diverse], axis=1)
            dmin[selected_diverse] = -1.0
            nxt = int(np.argmax(dmin))
            selected_diverse.append(nxt)
            sel_scores.append(float(np.max(dmin)))
        score_diverse = np.min(bc[:, selected_diverse], axis=1)
        score_diverse[selected_diverse] = 0.0
    else:
        selected_diverse, sel_scores, score_diverse = [], [], np.zeros(0)
    # representative: closest to group centroid in PCoA space (round-robin across groups)
    if n > 0:
        centroid_dist = np.zeros(n, dtype=float)
        for g in group_levels:
            idx = [i for i, s in enumerate(samples) if str(groups[s]) == g]
            if not idx:
                continue
            centroid = coords[idx].mean(axis=0)
            dist_c = np.sqrt(np.sum((coords[idx] - centroid) ** 2, axis=1))
            centroid_dist[idx] = dist_c
        score_representative = -centroid_dist
        per_group = {g: sorted([i for i, s in enumerate(samples) if str(groups[s]) == g],
                               key=lambda i: (centroid_dist[i], i)) for g in group_levels}
        selected_repr: list[int] = []
        while len(selected_repr) < n_select:
            progressed = False
            for g in group_levels:
                if per_group[g] and len(selected_repr) < n_select:
                    selected_repr.append(per_group[g].pop(0))
                    progressed = True
            if not progressed:
                break
        selected_representative = selected_repr
    else:
        score_representative = np.zeros(0)
        selected_representative = []
    return {
        "n_select": n_select,
        "pcoa": pcoa,
        "strategies": {
            "extreme": {"score": score_extreme, "selected": selected_extreme,
                        "definition": "距离（前 4 个 PCoA 轴欧氏范数）最大的样本"},
            "distinct": {"score": score_distinct, "selected": selected_distinct,
                         "definition": "到其余样本平均 Bray-Curtis 距离最大的样本"},
            "discriminant": {"score": score_discriminant, "selected": selected_discriminant,
                             "definition": f"沿组均值差异方向（{disc_note}）两端最极端的样本"},
            "diverse": {"score": score_diverse, "selected": selected_diverse,
                        "definition": "贪心最远点采样（最大化到已选集合的最小 Bray-Curtis 距离）"},
            "representative": {"score": score_representative, "selected": selected_representative,
                               "definition": "最接近本组 PCoA 质心的样本（按组轮流选取）"},
        },
        "diverse_selection_scores": sel_scores,
    }


def _level_correlation(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "07.CorrelationAnalysis"
    plt = _plt()
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    alpha = float(ctx["alpha"])
    seed = int(ctx["seed"])
    counts: pd.DataFrame = ctx["counts"]
    relative: pd.DataFrame = ctx["relative"]
    taxonomy = ctx["taxonomy"]
    feature_ids = [str(f) for f in counts.index]
    feature_values = relative[samples].to_numpy(dtype=float)

    # taxa-taxa Spearman correlation
    rho_m, p_m = _spearman_feature_matrix(feature_values)
    n_feat = len(feature_ids)
    iu = np.triu_indices(n_feat, 1)
    p_pairs = p_m[iu]
    q_pairs = _bh_adjust(p_pairs)
    rho_pairs = rho_m[iu]
    pair_df = pd.DataFrame({
        "feature_a": [feature_ids[i] for i in iu[0]],
        "feature_b": [feature_ids[j] for j in iu[1]],
        "rho": rho_pairs,
        "p_value": p_pairs,
        "q_value": q_pairs,
        "abs_rho": np.abs(rho_pairs),
        "direction": np.where(rho_pairs >= 0, "positive", "negative"),
        "significant": q_pairs < alpha,
    })
    if len(pair_df):
        pair_df = pair_df.sort_values(["abs_rho", "feature_a", "feature_b"],
                                      ascending=[False, True, True], kind="mergesort").reset_index(drop=True)
    rho_df = pd.DataFrame(rho_m, columns=feature_ids)
    rho_df.insert(0, "feature_id", feature_ids)
    b.write_table(
        rho_df, level, "tables", "taxa_spearman_rho",
        title="特征间 Spearman 相关矩阵",
        caption=f"{n_feat} 个特征两两 Spearman 相关（n={len(samples)} 个样本）；"
                f"非对角 |rho| 中位数 {_fmt(float(np.median(np.abs(rho_pairs))) if len(rho_pairs) else 0.0, 3)}。",
    )
    p_df = pd.DataFrame(p_m, columns=feature_ids)
    p_df.insert(0, "feature_id", feature_ids)
    b.write_table(
        p_df, level, "tables", "taxa_spearman_p",
        title="特征间 Spearman 相关 p 值矩阵",
        caption=f"{n_feat} 个特征两两相关的双侧 p 值（{n_feat * (n_feat - 1) // 2} 个特征对，n={len(samples)}）。",
    )
    b.write_table(
        pair_df, level, "tables", "taxa_spearman_pairs",
        title="特征间 Spearman 相关显著对表",
        caption=f"{len(pair_df)} 个特征对按 |rho| 降序；BH 校正后 q < {alpha:g} 且 |rho| >= {NETWORK_RHO_THRESHOLD} 的"
                f"共 {int(((pair_df['q_value'] < alpha) & (pair_df['abs_rho'] >= NETWORK_RHO_THRESHOLD)).sum()) if len(pair_df) else 0} 对。",
    )
    corr_summary = pd.DataFrame([{
        "n_features": n_feat, "n_samples": len(samples), "n_pairs": int(len(pair_df)),
        "n_significant": int(pair_df["significant"].sum()) if len(pair_df) else 0,
        "n_significant_positive": int(((pair_df["significant"]) & (pair_df["rho"] > 0)).sum()) if len(pair_df) else 0,
        "n_significant_negative": int(((pair_df["significant"]) & (pair_df["rho"] < 0)).sum()) if len(pair_df) else 0,
        "max_abs_rho": float(pair_df["abs_rho"].max()) if len(pair_df) else 0.0,
        "alpha": alpha,
    }])
    b.write_table(
        corr_summary, level, "tables", "taxa_correlation_summary",
        title="特征相关分析摘要",
        caption=f"{n_feat} 个特征共 {len(pair_df)} 对；q < {alpha:g} 显著 "
                f"{int(corr_summary['n_significant'].iloc[0])} 对（正相关 {int(corr_summary['n_significant_positive'].iloc[0])}、"
                f"负相关 {int(corr_summary['n_significant_negative'].iloc[0])}）。",
    )

    # top 30 taxa correlation heatmap (clustered)
    mean_rel = relative[samples].mean(axis=1)
    top_idx = list(mean_rel.sort_values(ascending=False, kind="mergesort").head(min(30, n_feat)).index.map(
        lambda x: feature_ids.index(str(x))))
    sub_rho = rho_m[np.ix_(top_idx, top_idx)]
    order = list(range(len(top_idx)))
    if len(top_idx) >= 3:
        try:
            dist_corr = np.clip(1.0 - sub_rho, 0.0, 2.0)
            np.fill_diagonal(dist_corr, 0.0)
            order = [int(i) for i in leaves_list(linkage(squareform(dist_corr, checks=False), method="average"))]
        except Exception:  # noqa: BLE001
            order = list(range(len(top_idx)))
    sub_ord = sub_rho[np.ix_(order, order)]
    sub_names = [feature_ids[top_idx[i]] for i in order]
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    im = ax.imshow(sub_ord, cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, interpolation="nearest")
    ax.set_xticks(range(len(sub_names)))
    ax.set_xticklabels([str(v)[:22] for v in sub_names], rotation=90, fontsize=6.5)
    ax.set_yticks(range(len(sub_names)))
    ax.set_yticklabels([str(v)[:22] for v in sub_names], fontsize=6.5)
    ax.set_title(f"Top {len(sub_names)} features Spearman correlation (n={len(samples)})")
    fig.colorbar(im, ax=ax, shrink=0.78, label="Spearman rho")
    b.save_figure(
        fig, level, "taxa_correlation_heatmap", title="特征 Spearman 相关热图",
        caption=f"平均相对丰度前 {len(sub_names)} 个特征的相关热图（n={len(samples)} 个样本）；"
                f"显著相关对（q<{alpha:g}）共 {int(corr_summary['n_significant'].iloc[0])} 对，"
                f"本图 |rho| 最大 {_fmt(float(np.max(np.abs(sub_ord - np.eye(len(sub_names))))), 3)}。",
        how_to="行列均为特征并按相关聚类排序，颜色从蓝（负相关）到红（正相关）；对角线为 1。"
               "相邻聚集的特征呈共变模式。",
        method="对过滤后特征相对丰度计算 Spearman 相关矩阵，取平均丰度前 30 个特征，按 1-rho 距离平均连锁聚类后绘制热图。",
        params={"n_features": len(sub_names), "n_samples": len(samples), "alpha": alpha},
        tables=["07.tables.taxa_spearman_rho", "07.tables.taxa_spearman_p"],
    )

    # co-occurrence network
    edge_src = pair_df[(pair_df["q_value"] < NETWORK_Q_THRESHOLD) &
                       (pair_df["abs_rho"] >= NETWORK_RHO_THRESHOLD)] if len(pair_df) else pair_df
    edges_df = edge_src[["feature_a", "feature_b", "rho", "p_value", "q_value", "abs_rho", "direction"]].copy()
    edges_df = edges_df.sort_values(["feature_a", "feature_b"], kind="mergesort").reset_index(drop=True)
    b.write_table(
        edges_df if len(edges_df) else pd.DataFrame(
            columns=["feature_a", "feature_b", "rho", "p_value", "q_value", "abs_rho", "direction"]),
        level, "tables", "network_edges",
        title="共现网络边表",
        caption=f"阈值 |rho| >= {NETWORK_RHO_THRESHOLD} 且 q < {NETWORK_Q_THRESHOLD}；"
                f"共 {len(edges_df)} 条边（正 {int((edges_df['rho'] > 0).sum()) if len(edges_df) else 0}、"
                f"负 {int((edges_df['rho'] < 0).sum()) if len(edges_df) else 0}）。",
    )
    net = _network_metrics(edges_df, feature_ids, taxonomy)
    nodes_df: pd.DataFrame = net["nodes"]
    b.write_table(
        nodes_df, level, "tables", "network_nodes",
        title="共现网络节点中心性",
        caption=f"{len(nodes_df)} 个节点；平均度 {_fmt(float(nodes_df['degree'].mean()) if len(nodes_df) else 0.0, 2)}、"
                f"最大度 {int(nodes_df['degree'].max()) if len(nodes_df) else 0}；"
                "包含 degree、weighted_degree、closeness、betweenness 与 module。",
    )
    # module summary
    if len(nodes_df):
        mod_rows = []
        for module, sub_nodes in nodes_df.groupby("module", sort=True):
            members = set(sub_nodes["feature_id"].astype(str))
            internal = int(edges_df[edges_df["feature_a"].isin(members) &
                                    edges_df["feature_b"].isin(members)].shape[0]) if len(edges_df) else 0
            top_hub = sub_nodes.sort_values(["degree", "weighted_degree", "feature_id"],
                                            ascending=[False, False, True], kind="mergesort")["feature_id"].iloc[0]
            mod_rows.append({
                "module": str(module), "n_nodes": int(len(sub_nodes)),
                "n_internal_edges": internal,
                "mean_degree": float(sub_nodes["degree"].mean()),
                "total_degree": int(sub_nodes["degree"].sum()),
                "top_hub": str(top_hub), "top_hub_degree": int(sub_nodes["degree"].iloc[0]),
            })
        module_df = pd.DataFrame(mod_rows).sort_values(
            ["n_nodes", "total_degree", "module"], ascending=[False, False, True], kind="mergesort")
    else:
        module_df = pd.DataFrame(columns=["module", "n_nodes", "n_internal_edges", "mean_degree",
                                          "total_degree", "top_hub", "top_hub_degree"])
    b.write_table(
        module_df, level, "tables", "network_module_summary",
        title="共现网络模块汇总",
        caption=f"{len(module_df)} 个模块/孤立节点组"
                + ("；" + "；".join(f"{r['module']}: {int(r['n_nodes'])} 节点、{int(r['n_internal_edges'])} 内部边"
                                    for _, r in module_df.head(6).iterrows()) if len(module_df) else "")
                + "。",
    )
    net_summary = pd.DataFrame([{
        **net["summary"],
        "rho_threshold": NETWORK_RHO_THRESHOLD, "q_threshold": NETWORK_Q_THRESHOLD, "seed": seed,
    }])
    b.write_table(
        net_summary, level, "tables", "network_summary",
        title="共现网络摘要指标",
        caption=f"节点 {int(net_summary['n_nodes'].iloc[0])}、边 {int(net_summary['n_edges'].iloc[0])}、"
                f"密度 {_fmt(net_summary['density'].iloc[0], 4)}、连通分量 {int(net_summary['n_components'].iloc[0])}、"
                f"模块度 {_fmt(net_summary['modularity'].iloc[0], 3)}；阈值 |rho|>={NETWORK_RHO_THRESHOLD}、q<{NETWORK_Q_THRESHOLD}。",
    )

    # network figure
    try:
        import networkx as nx
    except Exception:  # optional dependency fallback
        nx = None

    graph = net.get("graph")
    fig, ax = plt.subplots(figsize=(7.4, 6.2))
    node_list = [str(n) for n in nodes_df["feature_id"]]
    if nx is not None and graph is not None and graph.number_of_nodes() > 0:
        try:
            pos = nx.spring_layout(graph, seed=seed, weight="weight", iterations=80)
        except Exception:  # noqa: BLE001
            pos = nx.circular_layout(graph)
        edge_iter = [(a, c, data) for a, c, data in graph.edges(data=True)]
    elif node_list:
        n_nodes_plot = len(node_list)
        pos = {node: (float(np.cos(2 * np.pi * i / max(n_nodes_plot, 1))),
                       float(np.sin(2 * np.pi * i / max(n_nodes_plot, 1))))
               for i, node in enumerate(node_list)}
        edge_iter = []
        for _, erow in edges_df.iterrows():
            a, c = str(erow["feature_a"]), str(erow["feature_b"])
            if a in pos and c in pos:
                edge_iter.append((a, c, {"sign": 1 if float(erow["rho"]) >= 0 else -1,
                                         "weight": abs(float(erow["rho"]))}))
    else:
        pos, edge_iter = {}, []
    if node_list:
        for a, c, data in edge_iter:
            xa, ya = pos[a]
            xc, yc = pos[c]
            color = theme.up_color() if data.get("sign", 1) > 0 else theme.down_color()
            ax.plot([xa, xc], [ya, yc], color=color, alpha=0.28, lw=0.6 + 1.4 * float(data.get("weight", 0.5)))
        deg_map = dict(zip(nodes_df["feature_id"].astype(str), nodes_df["degree"].astype(int)))
        mods = {m: i for i, m in enumerate(sorted(set(nodes_df["module"].astype(str))))}
        palette = theme.categorical_palette()
        xs = [pos[n][0] for n in node_list if n in pos]
        ys = [pos[n][1] for n in node_list if n in pos]
        sizes = [18 + 16 * deg_map.get(n, 0) for n in node_list if n in pos]
        cols = [palette[mods.get(m, 0) % len(palette)] for m in
                nodes_df.set_index(nodes_df["feature_id"].astype(str)).loc[node_list, "module"].astype(str)]
        ax.scatter(xs, ys, s=sizes, c=cols, alpha=0.88, edgecolors=theme.color("ink"), linewidths=0.4)
        label_nodes = nodes_df.head(10)["feature_id"].astype(str).tolist() if len(node_list) > 40 \
            else node_list
        for nn in label_nodes:
            if nn in pos:
                ax.text(pos[nn][0], pos[nn][1], nn[:18], fontsize=6, ha="center", va="bottom",
                        color=theme.color("ink"))
    else:
        ax.text(0.5, 0.5, "no network nodes", ha="center", va="center", transform=ax.transAxes)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"Co-occurrence network (|rho|>={NETWORK_RHO_THRESHOLD}, q<{NETWORK_Q_THRESHOLD})")
    b.save_figure(
        fig, level, "cooccurrence_network", title="特征共现网络图",
        caption=f"共现网络包含 {int(net['summary'].get('n_nodes', 0))} 个节点、"
                f"{int(net['summary'].get('n_edges', 0))} 条边（正相关边红色、负相关边蓝色），"
                f"阈值 |rho|>={NETWORK_RHO_THRESHOLD} 且 q<{NETWORK_Q_THRESHOLD}；"
                f"模块数 {int(net['summary'].get('n_modules', 0))}、模块度 {_fmt(net['summary'].get('modularity', 0.0), 3)}。",
        how_to="节点为特征，大小表示连接度（degree），颜色表示模块/社区；边颜色表示相关方向（红正、蓝负），"
               "连线粗细表示 |rho| 大小；布局为固定随机种子的力导向布局。",
        method="基于 Spearman 相关显著对按 |rho| 与 q 阈值筛选边，构建无向网络，"
               "计算度/加权度/紧密中心性/介数中心性，并用贪心模块度社区发现划分模块，spring 布局绘制（seed 固定）。",
        params={"rho_threshold": NETWORK_RHO_THRESHOLD, "q_threshold": NETWORK_Q_THRESHOLD,
                "seed": seed, "n_edges": int(net["summary"].get("n_edges", 0))},
        tables=["07.tables.network_edges", "07.tables.network_nodes", "07.tables.network_summary"],
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    if len(nodes_df):
        deg_vals = nodes_df["degree"].to_numpy(dtype=int)
        max_deg = int(deg_vals.max()) if deg_vals.size else 0
        bins = np.arange(0, max_deg + 2) - 0.5
        ax.hist(deg_vals, bins=bins, color=theme.color("accent"), edgecolor="white", linewidth=0.6)
        ax.set_xlabel("Node degree")
        ax.set_ylabel("Number of features")
        ax.set_title(f"Degree distribution (n={len(nodes_df)}, max={max_deg})")
    else:
        ax.text(0.5, 0.5, "no nodes", ha="center", va="center", transform=ax.transAxes)
    b.save_figure(
        fig, level, "cooccurrence_degree_distribution", title="共现网络节点度分布",
        caption=f"{int(net['summary'].get('n_nodes', 0))} 个节点的度分布：平均度 "
                f"{_fmt(net['summary'].get('mean_degree', 0.0), 2)}、最大度 {int(net['summary'].get('max_degree', 0))}、"
                f"孤立节点 {int(net['summary'].get('n_isolated', 0))} 个。",
        how_to="横轴为节点连接数（degree），纵轴为特征数量；高度数节点为网络枢纽（hub）。",
        method="统计共现网络各节点的 degree 并绘制直方图（每根柱为整数度）。",
        params={"n_nodes": int(net["summary"].get("n_nodes", 0))},
        tables=["07.tables.network_nodes", "07.tables.network_summary"],
    )
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    if len(module_df):
        show_mod = module_df.head(15).iloc[::-1]
        ax.barh(range(len(show_mod)), show_mod["n_nodes"].to_numpy(dtype=float),
                color=theme.color("accent"), height=0.7)
        ax.set_yticks(range(len(show_mod)))
        ax.set_yticklabels(show_mod["module"].astype(str), fontsize=7.5)
        ax.set_xlabel("Number of features")
        ax.set_title(f"Network modules (n={len(module_df)})")
    else:
        ax.text(0.5, 0.5, "no modules", ha="center", va="center", transform=ax.transAxes)
    b.save_figure(
        fig, level, "cooccurrence_module_sizes", title="共现网络模块规模",
        caption=f"共现网络划分为 {len(module_df)} 个模块/孤立组；最大模块包含 "
                f"{int(module_df['n_nodes'].iloc[0]) if len(module_df) else 0} 个特征，"
                f"模块度 {_fmt(net['summary'].get('modularity', 0.0), 3)}。",
        how_to="纵轴为模块/社区标签，横轴为节点（特征）数；用于查看网络是否具有清晰的模块结构。",
        method="使用 networkx 贪心模块度社区发现（greedy_modularity_communities，权重为 |rho|）对网络划分模块并统计规模。",
        params={"n_modules": int(len(module_df))},
        tables=["07.tables.network_module_summary", "07.tables.network_nodes"],
    )

    # taxa-environment / phenotype associations
    tested_tables, env_all, env_summary = _env_associations(ctx)
    b.write_table(
        env_summary, level, "tables", "env_variable_summary",
        title="环境/表型变量关联摘要",
        caption=f"观测表 {len(env_summary)} 个候选变量中完成检验 {int((env_summary['status'] == 'ok').sum()) if len(env_summary) else 0} 个"
                + ("；" + "；".join(f"{r['variable']}({r['type']}): 显著 {int(r['n_significant'])}"
                                    for _, r in env_summary.iterrows()) if len(env_summary) else "")
                + "。",
    )
    b.write_table(
        env_all, level, "tables", "env_associations_all",
        title="特征-环境/表型关联汇总",
        caption=f"{len(env_all)} 行（{env_all['variable'].nunique() if len(env_all) else 0} 个变量 × "
                f"{env_all['feature_id'].nunique() if len(env_all) else 0} 个特征）；"
                f"连续变量用 Spearman，二水平分类用 Mann-Whitney，多水平用 Kruskal-Wallis，均做 BH 校正。",
    )
    env_tables_map = {"env_variable_summary": "07.tables.env_variable_summary"}
    for df_var in tested_tables:
        var = str(df_var["variable"].iloc[0]) if len(df_var) else "variable"
        tok = _safe_token(var, maxlen=30)
        b.write_table(
            df_var, level, "tables", f"env_assoc_{tok}",
            title=f"特征与变量 {var} 关联检验",
            caption=f"变量 {var}（{df_var['variable_type'].iloc[0] if len(df_var) else ''}，"
                    f"{int(df_var['n_levels'].iloc[0]) if len(df_var) else 0} 个水平）对 "
                    f"{len(df_var)} 个特征的检验；q < {alpha:g} 显著 {int(df_var['significant'].sum()) if len(df_var) else 0} 个，"
                    f"最小 q={_fmt(df_var['q_value'].min() if len(df_var) else 1.0, 4)}。",
        )
        env_tables_map[f"env_assoc_{tok}"] = f"07.tables.env_assoc_{tok}"
        fig, ax = plt.subplots(figsize=(7.0, 4.8))
        show = df_var.head(20).iloc[::-1]
        if len(show):
            neg_log_q = -np.log10(np.clip(show["q_value"].to_numpy(dtype=float), 1e-300, 1.0))
            if str(df_var["variable_type"].iloc[0]) == "continuous":
                bar_colors = [theme.up_color() if float(r["effect"]) >= 0 else theme.down_color()
                              for _, r in show.iterrows()]
            else:
                bar_colors = [theme.color("accent")] * len(show)
            ax.barh(range(len(show)), neg_log_q, color=bar_colors, height=0.7)
            ax.set_yticks(range(len(show)))
            ax.set_yticklabels([str(v)[:32] for v in show["feature_id"]], fontsize=7)
            ax.axvline(-math.log10(alpha), color=theme.color("ink"), lw=0.8, ls="--")
            ax.set_xlabel("-log10(q value)")
            ax.set_title(f"Feature association with {var} ({df_var['test'].iloc[0]})")
        else:
            ax.text(0.5, 0.5, "no features tested", ha="center", va="center", transform=ax.transAxes)
        b.save_figure(
            fig, level, f"env_assoc_bar_{tok}", title=f"特征与 {var} 关联图",
            caption=f"变量 {var}（{df_var['variable_type'].iloc[0] if len(df_var) else ''}）关联前 "
                    f"{min(20, len(df_var))} 个特征；检验={df_var['test'].iloc[0] if len(df_var) else 'none'}，"
                    f"q < {alpha:g} 显著 {int(df_var['significant'].sum()) if len(df_var) else 0}/{len(df_var)} 个；"
                    f"虚线为 q={alpha:g}。",
            how_to="纵轴为特征，横轴为 -log10(q)；柱越长关联越显著。连续变量图红色表示正相关、蓝色负相关，"
                   "分类变量统一朱红色（方向见结果表 effect/effect_note）。",
            method=f"对变量 {var} 按类型选择 Spearman（连续）或 Mann-Whitney/Kruskal-Wallis（分类）检验，"
                   f"对 {len(df_var)} 个特征做 BH 校正后绘制前 20 个显著关联。",
            params={"variable": var, "alpha": alpha, "n_features": int(len(df_var))},
            tables=[f"07.tables.env_assoc_{tok}", "07.tables.env_associations_all"],
        )

    if tested_tables:
        top_union: list[str] = []
        for df_var in tested_tables:
            for fid in df_var.head(10)["feature_id"].astype(str):
                if fid not in top_union:
                    top_union.append(fid)
        # cap 30 features by smallest q across variables
        q_by_feat: dict[str, float] = {}
        for df_var in tested_tables:
            for _, r in df_var.iterrows():
                fid = str(r["feature_id"])
                q_by_feat[fid] = min(q_by_feat.get(fid, 1.0), float(r["q_value"]))
        top_union = sorted(top_union, key=lambda f: (q_by_feat.get(f, 1.0), f))[:30]
        mat_q = np.ones((len(top_union), len(tested_tables)), dtype=float)
        for c_i, df_var in enumerate(tested_tables):
            lookup = {str(r["feature_id"]): float(r["q_value"]) for _, r in df_var.iterrows()}
            for r_i, fid in enumerate(top_union):
                mat_q[r_i, c_i] = lookup.get(fid, 1.0)
        var_names = [str(df["variable"].iloc[0]) for df in tested_tables]
        over_df = pd.DataFrame(mat_q, columns=var_names)
        over_df.insert(0, "feature_id", top_union)
        b.write_table(
            over_df, level, "tables", "env_assoc_overview_matrix",
            title="特征-变量关联概览矩阵（q 值）",
            caption=f"{len(top_union)} 个特征 × {len(tested_tables)} 个变量的 BH q 值矩阵（每变量取前 10 特征并集，按最小 q 保留最多 30 个）。",
        )
        fig, ax = plt.subplots(figsize=(max(4.8, 1.3 * len(tested_tables) + 2.4),
                                        max(4.2, 0.2 * len(top_union) + 1.8)))
        im = ax.imshow(-np.log10(np.clip(mat_q, 1e-300, 1.0)), aspect="auto",
                       cmap=theme.continuous_cmap(), interpolation="nearest")
        ax.set_xticks(range(len(var_names)))
        ax.set_xticklabels(var_names, rotation=30, ha="right", fontsize=8)
        ax.set_yticks(range(len(top_union)))
        ax.set_yticklabels([str(f)[:30] for f in top_union], fontsize=7)
        ax.set_title("Feature-environment association significance (-log10 q)")
        fig.colorbar(im, ax=ax, shrink=0.78, label="-log10(q)")
        b.save_figure(
            fig, level, "env_assoc_overview_heatmap", title="特征-环境变量关联概览热图",
            caption=f"{len(top_union)} 个特征 × {len(tested_tables)} 个变量（{', '.join(var_names)}）的关联显著性热图；"
                    f"颜色为 -log10(q)，最大 -log10(q)={_fmt(float(-np.log10(np.clip(mat_q, 1e-300, 1.0)).max()), 2)}。",
            how_to="行为特征，列为环境/表型变量，颜色越深表示 q 值越小（关联越显著）；"
                   "不同变量的检验类型见 env_variable_summary 表。",
            method="汇总各变量的 BH 校正 q 值矩阵，取 -log10(q) 后用连续色板绘制热图。",
            params={"variables": var_names, "n_features": len(top_union)},
            tables=["07.tables.env_assoc_overview_matrix", "07.tables.env_variable_summary"],
        )

    # MicroPITA representative sample selection
    mp = _micropita_scores(ctx)
    n_select = int(mp["n_select"])
    strategies = list(mp["strategies"].keys())
    all_scores = pd.DataFrame({
        "sample": [str(s) for s in samples],
        "group": [str(groups[s]) for s in samples],
    })
    selected_rows = []
    selected_sets: dict[str, set[str]] = {}
    strategy_summary_rows = []
    for strategy in strategies:
        info = mp["strategies"][strategy]
        score_arr = np.asarray(info["score"], dtype=float)
        sel = [int(i) for i in info["selected"]]
        sel_names = [str(samples[i]) for i in sel]
        selected_sets[strategy] = set(sel_names)
        all_scores[f"score_{strategy}"] = score_arr
        for rank, idx in enumerate(sel, start=1):
            selected_rows.append({
                "strategy": strategy, "rank": int(rank), "sample": str(samples[idx]),
                "group": str(groups[samples[idx]]), "score": float(score_arr[idx]),
            })
        group_counts = {g: sum(1 for s in sel_names if str(groups[s]) == g) for g in group_levels}
        overlap_extreme = len(selected_sets[strategy] & selected_sets.get("extreme", set())) \
            if strategy != "extreme" and "extreme" in selected_sets else len(sel_names)
        strategy_summary_rows.append({
            "strategy": strategy, "n_selected": int(len(sel_names)),
            "group_counts": ";".join(f"{g}={c}" for g, c in group_counts.items()),
            "overlap_with_extreme": int(overlap_extreme),
            "definition": info["definition"],
        })
        # scatter on PCoA
        pcoa_coords = mp["pcoa"]["coords"]
        if pcoa_coords.shape[1] < 2:
            pcoa_coords = np.hstack([pcoa_coords, np.zeros((len(samples), 2 - pcoa_coords.shape[1]))])
        var1 = float(mp["pcoa"]["variance"][0]) if len(mp["pcoa"]["variance"]) else 0.0
        var2 = float(mp["pcoa"]["variance"][1]) if len(mp["pcoa"]["variance"]) > 1 else 0.0
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        sel_mask = np.zeros(len(samples), dtype=bool)
        sel_mask[sel] = True
        ax.scatter(pcoa_coords[~sel_mask, 0], pcoa_coords[~sel_mask, 1], s=14,
                   color=theme.neutral_color(), alpha=0.5, linewidths=0, label="not selected")
        for g in group_levels:
            gmask = np.array([str(groups[s]) == g for s in samples]) & sel_mask
            if gmask.any():
                ax.scatter(pcoa_coords[gmask, 0], pcoa_coords[gmask, 1], s=theme.marker("point_large"),
                           color=colors[g], edgecolors=theme.color("ink"), linewidths=0.5,
                           label=f"{g} selected (n={int(gmask.sum())})")
        ax.set_xlabel(f"PCoA1 ({_fmt(100 * var1, 1)}%)")
        ax.set_ylabel(f"PCoA2 ({_fmt(100 * var2, 1)}%)")
        ax.set_title(f"MicroPITA - {strategy} (n_selected={len(sel_names)})")
        ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.01, 1), loc="upper left")
        b.save_figure(
            fig, level, f"micropita_{strategy}", title=f"MicroPITA 选样图（{strategy}）",
            caption=f"策略 {strategy} 从 {len(samples)} 个样本中选出 {len(sel_names)} 个代表样本"
                    f"（{'、'.join(f'{g}={c}' for g, c in group_counts.items())}）；"
                    f"与 extreme 策略重叠 {int(overlap_extreme)} 个；定义：{info['definition']}。",
            how_to="背景灰点为全部样本，彩色大点为选中的代表样本（颜色表示分组）；"
                   "散点位于 Bray-Curtis PCoA 空间，用于检查选样是否覆盖群落多样性空间。",
            method=f"MicroPITA 策略 {strategy}：{info['definition']}；"
                   f"选择数量 n_select=max(2, min(10, n_samples//10))={n_select}（小样本时取样本数上限）。",
            params={"strategy": strategy, "n_select": n_select, "seed": seed},
            tables=["07.tables.micropita_selected_samples", "07.tables.micropita_strategy_summary"],
        )
    selected_df = pd.DataFrame(selected_rows)
    summary_mp = pd.DataFrame(strategy_summary_rows)
    # mark selected strategies in all_scores
    sel_strategies = ["" for _ in samples]
    for i, name in enumerate(samples):
        hits_s = [st for st in strategies if name in selected_sets[st]]
        sel_strategies[i] = ";".join(hits_s)
    all_scores["selected_strategies"] = sel_strategies
    b.write_table(
        all_scores, level, "tables", "micropita_all_scores",
        title="MicroPITA 各策略样本得分",
        caption=f"{len(all_scores)} 个样本 × {len(strategies)} 种策略得分；"
                f"每策略选出 {n_select} 个样本；被至少一种策略选中的样本 "
                f"{int((all_scores['selected_strategies'].str.len() > 0).sum())} 个。",
    )
    b.write_table(
        selected_df, level, "tables", "micropita_selected_samples",
        title="MicroPITA 选中样本表",
        caption=f"{len(strategies)} 种策略 × {n_select} 个样本 = {len(selected_df)} 行；"
                f"策略：{', '.join(strategies)}。",
    )
    b.write_table(
        summary_mp, level, "tables", "micropita_strategy_summary",
        title="MicroPITA 策略摘要",
        caption=f"{len(strategies)} 种选样策略，每种选出 {n_select} 个样本；"
                + "；".join(f"{r['strategy']}: 与 extreme 重叠 {int(r['overlap_with_extreme'])}"
                            for r in strategy_summary_rows) + "。",
    )

    _write_text(
        b.package / level / "readme.txt",
        "07.CorrelationAnalysis：特征间 Spearman 相关矩阵/显著对/相关热图、共现网络"
        "（阈值化、度/中心性、模块、边表与网络图）、特征-环境/表型关联（连续 Spearman，"
        "分类 Mann-Whitney/Kruskal-Wallis + BH）与 MicroPITA 代表性样本选择。\n"
        f"- 共现网络阈值：|rho| >= {NETWORK_RHO_THRESHOLD} 且 q < {NETWORK_Q_THRESHOLD}；"
        "模块=贪心模块度社区发现；网络布局固定 seed。\n"
        f"- MicroPITA 策略：{', '.join(strategies)}；n_select=max(2, min(10, n_samples//10))。\n"
        "- 若观测表只含分组列或单水平列，单水平变量会记录为 skipped_single_level 而不伪造检验。\n",
    )
    return {"summary": {"n_features": n_feat, "n_corr_pairs": int(len(pair_df)),
                        "network": net["summary"], "env_variables": int(len(env_summary)),
                        "micropita": {"n_select": n_select, "strategies": strategies}}}


# --------------------------------------------------------------------------- level 08


def _level_function(ctx: dict[str, Any], b: _Builder) -> dict[str, Any]:
    level = "08.FunctionPrediction"
    plt = _plt()
    samples: list[str] = ctx["samples"]
    groups: pd.Series = ctx["groups"]
    group_levels: list[str] = ctx["group_levels"]
    colors = _group_palette(group_levels)
    counts: pd.DataFrame = ctx["counts"]
    seed = int(ctx["seed"])
    alpha = float(ctx["alpha"])
    func_path = ctx.get("function_table_path")

    def _write_not_applicable(reason: str) -> dict[str, Any]:
        _write_text(
            b.package / level / "NOT_APPLICABLE.txt",
            "08.FunctionPrediction 不适用：" + reason + "\n\n"
            "所需输入：feature × function 矩阵（首列为 feature_id，其余列为 COG/EC/KO/PFAM 等功能 ID；"
            "本模块按过滤后样本计数求和得到功能丰度），或 function × sample 丰度表（首列为 function_id，其余列为样本）。\n"
            "外部工具路线：PICRUSt2（需独立环境与参考数据库，运行期不联网；本模块不调用外网、不伪造功能丰度）。\n",
        )
        _write_text(
            b.package / level / "readme.txt",
            "08.FunctionPrediction：未生成功能预测图表。\n"
            "- 未提供 function_table 或输入无法解析，因此本目录仅包含 readme.txt 与 NOT_APPLICABLE.txt。\n"
            "- 如需功能预测：提供 feature×function 或 function×sample 丰度表，或使用外部 PICRUSt2 生成功能丰度后再运行。\n",
        )
        return {"status": "not_applicable", "reason": reason}

    if func_path is None or not Path(func_path).is_file():
        return {"summary": _write_not_applicable("未提供 function_table 输入（无 COG/EC/KO/PFAM 功能丰度表）。")}

    try:
        path = Path(func_path)
        sep = "," if path.suffix.lower() == ".csv" else "\t"
        raw = pd.read_csv(path, sep=sep, dtype=str)
        if raw.shape[1] < 2:
            raise ValueError("功能表至少需要 ID 列与 1 个数据列")
        first = str(raw.columns[0])
        raw = raw.rename(columns={raw.columns[0]: "function_or_feature"})
        raw["function_or_feature"] = raw["function_or_feature"].astype(str)
        data_cols = [c for c in raw.columns if c != "function_or_feature"]
        numeric = raw.set_index("function_or_feature")[data_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        feature_ids = [str(f) for f in counts.index]
        sample_set = set(samples)
        feature_set = set(feature_ids)
        id_values = [str(v) for v in numeric.index]
        name_hint = first.strip().lower() in {"feature_id", "feature", "featureid", "taxon", "otu", "asv", "species"}
        matched_features = len(set(id_values) & feature_set)
        sample_overlap = len(set(data_cols) & sample_set)
        if name_hint or (matched_features >= max(1, min(3, len(id_values))) and sample_overlap < len(data_cols) // 2):
            # feature x function -> aggregate through filtered counts
            if matched_features == 0:
                raise ValueError("feature×function 表中没有任何 feature_id 与计数表匹配")
            func_cols = [str(c) for c in data_cols]
            fmat = numeric.reindex(feature_ids).fillna(0.0)
            fmat = fmat[data_cols]
            mat = fmat.to_numpy(dtype=float).T  # functions x features
            func_abs = pd.DataFrame(mat @ counts[samples].to_numpy(dtype=float),
                                    index=func_cols, columns=samples)
            info = {"orientation": "feature_by_function", "n_features_in_table": int(len(id_values)),
                    "n_features_matched": int(matched_features), "n_functions": int(len(func_cols))}
        elif sample_overlap >= 1:
            # function x sample
            func_ids = [str(v) for v in numeric.index]
            func_abs = numeric.reindex(columns=samples).fillna(0.0)
            func_abs.index = pd.Index(func_ids, name="function_id")
            info = {"orientation": "function_by_sample", "n_features_in_table": int(len(func_ids)),
                    "n_features_matched": 0, "n_functions": int(len(func_ids))}
        else:
            raise ValueError("无法判断功能表方向：列名与样本名不匹配且行 ID 与 feature_id 不匹配")
        func_abs = func_abs[func_abs.sum(axis=1) > 0]
        if func_abs.shape[0] == 0:
            raise ValueError("功能表聚合后全为 0")
    except Exception as exc:  # noqa: BLE001
        return {"summary": _write_not_applicable(f"功能表解析失败：{exc}")}

    func_ids = [str(x) for x in func_abs.index]
    func_rel = func_abs.div(func_abs.sum(axis=0).replace(0, np.nan), axis=1).fillna(0.0)
    b.write_table(
        func_abs.reset_index().rename(columns={func_abs.index.name or "index": "function_id"}),
        level, "tables", "function_absolute",
        title="功能绝对丰度表",
        caption=f"{len(func_ids)} 个功能 × {len(samples)} 个样本；"
                f"方向={info['orientation']}，匹配特征 {info['n_features_matched']} 个。",
    )
    b.write_table(
        func_rel.reset_index().rename(columns={func_rel.index.name or "index": "function_id"}),
        level, "tables", "function_relative",
        title="功能相对丰度表",
        caption=f"{len(func_ids)} 个功能 × {len(samples)} 个样本的相对丰度（每样本合计为 1）。",
    )
    stats_df = pd.DataFrame({
        "function_id": func_ids,
        "total_abundance": [float(v) for v in func_abs.sum(axis=1)],
        "mean_relative": [float(v) for v in func_rel.mean(axis=1)],
        "prevalence": [float((func_abs.loc[f] > 0).mean()) for f in func_abs.index],
        "sd_relative": [float(func_rel.loc[f].std(ddof=1)) if len(samples) > 1 else 0.0 for f in func_abs.index],
    }).sort_values(["mean_relative", "function_id"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    b.write_table(
        stats_df, level, "tables", "function_stats",
        title="功能丰度统计",
        caption=f"{len(stats_df)} 个功能；平均相对丰度最高者 {stats_df['function_id'].iloc[0]} "
                f"（{_fmt(stats_df['mean_relative'].iloc[0], 4)}）。",
    )
    top10 = stats_df.head(min(10, len(stats_df))).copy()
    top10.insert(0, "rank", np.arange(1, len(top10) + 1))
    b.write_table(
        top10, level, "tables", "function_top10",
        title="功能丰度前 10",
        caption=f"平均相对丰度前 {len(top10)} 个功能，第一名为 {top10['function_id'].iloc[0]}；"
                f"前 {len(top10)} 名合计占 {_fmt(100 * top10['mean_relative'].sum(), 1)}%。",
    )
    top_ids = stats_df["function_id"].head(min(10, len(stats_df))).tolist()
    top_group_rows = []
    for fid in top_ids:
        row = {"function_id": fid, "overall_mean_relative": float(func_rel.loc[fid].mean())}
        for g in group_levels:
            sub = [s for s in samples if str(groups[s]) == g]
            row[f"mean_relative_{g}"] = float(func_rel.loc[fid, sub].mean()) if sub else 0.0
        top_group_rows.append(row)
    top_group_df = pd.DataFrame(top_group_rows)
    b.write_table(
        top_group_df, level, "tables", "function_top10_by_group",
        title="功能前 10 分组平均相对丰度",
        caption=f"{len(top_group_df)} 个功能在 {len(group_levels)} 个分组中的平均相对丰度。",
    )

    # top 30 matrices & heatmaps
    top_n = min(30, len(func_ids))
    top_func = stats_df["function_id"].head(top_n).tolist()
    mat_rel = func_rel.loc[top_func, samples]
    mat_z = _row_zscore(mat_rel)
    b.write_table(
        mat_rel.reset_index().rename(columns={mat_rel.index.name or "index": "function_id"}),
        level, "tables", "function_matrix_relative_top",
        title=f"前 {top_n} 功能×样本相对丰度矩阵",
        caption=f"前 {top_n} 个高丰度功能 × {len(samples)} 个样本的相对丰度矩阵。",
    )
    b.write_table(
        mat_z.reset_index().rename(columns={mat_z.index.name or "index": "function_id"}),
        level, "tables", "function_matrix_zscore_top",
        title=f"前 {top_n} 功能×样本 z-score 矩阵",
        caption=f"前 {top_n} 个高丰度功能 × {len(samples)} 个样本的行 z-score 矩阵。",
    )

    # group tests
    test_rows = []
    for fid in func_ids:
        arr = func_rel.loc[fid, samples].astype(float)
        groups_vals = [arr[[s for s in samples if str(groups[s]) == g]].to_numpy(dtype=float) for g in group_levels]
        if len(groups_vals) == 2 and all(len(v) > 0 for v in groups_vals):
            try:
                if np.ptp(np.concatenate(groups_vals)) <= 0:
                    st, pv = 0.0, 1.0
                else:
                    res = stats.mannwhitneyu(groups_vals[1], groups_vals[0], alternative="two-sided",
                                             method="asymptotic")
                    st, pv = float(res.statistic), float(res.pvalue)
            except Exception:  # noqa: BLE001
                st, pv = 0.0, 1.0
            test_name = "mann_whitney_u"
            eff = float(groups_vals[1].mean() - groups_vals[0].mean())
        else:
            try:
                valid = [v for v in groups_vals if len(v) > 0]
                if len(valid) >= 2 and np.ptp(np.concatenate(valid)) > 0:
                    res = stats.kruskal(*valid)
                    st, pv = float(res.statistic), float(res.pvalue)
                else:
                    st, pv = 0.0, 1.0
            except Exception:  # noqa: BLE001
                st, pv = 0.0, 1.0
            test_name = "kruskal_wallis"
            means = [float(v.mean()) for v in groups_vals if len(v)]
            eff = (max(means) - min(means)) if means else 0.0
        if not np.isfinite(st):
            st = 0.0
        if not np.isfinite(pv):
            pv = 1.0
        test_rows.append({"function_id": fid, "test": test_name, "statistic": st, "p_value": pv,
                          "effect": eff, "mean_relative": float(arr.mean())})
    tests_df = pd.DataFrame(test_rows)
    tests_df["q_value"] = _bh_adjust(tests_df["p_value"].to_numpy())
    tests_df["significant"] = tests_df["q_value"] < alpha
    tests_df = tests_df.sort_values(["q_value", "p_value", "function_id"],
                                    ascending=[True, True, True], kind="mergesort").reset_index(drop=True)
    b.write_table(
        tests_df, level, "tables", "function_group_tests",
        title="功能丰度分组差异检验",
        caption=f"{len(tests_df)} 个功能在 {len(group_levels)} 个分组间检验；"
                f"q < {alpha:g} 显著 {int(tests_df['significant'].sum())} 个；"
                f"最小 q={_fmt(tests_df['q_value'].min(), 4)}。",
    )

    # PCA on Hellinger functional profiles
    hell = np.sqrt(np.clip(func_rel[samples].T.to_numpy(dtype=float), 0.0, None))
    fpca = _pca_matrix(hell, n_components=min(5, max(1, min(hell.shape) - 1)))
    fn = fpca["coords"].shape[1]
    pca_rows = []
    for i, sample in enumerate(samples):
        row = {"sample": str(sample), "group": str(groups[sample])}
        for c in range(fn):
            row[f"PC{c + 1}"] = float(fpca["coords"][i, c])
        pca_rows.append(row)
    b.write_table(
        pd.DataFrame(pca_rows), level, "tables", "function_pca_coords",
        title="功能丰度 PCA 样本坐标",
        caption=f"{len(samples)} 个样本在 {len(func_ids)} 个功能相对丰度 Hellinger 变换上的 PCA 坐标；"
                f"PC1={_fmt(100 * fpca['variance'][0] if fpca['variance'].size else 0.0, 1)}%。",
    )
    fvar = pd.DataFrame({
        "axis": [f"PC{c + 1}" for c in range(fn)],
        "variance_ratio": [float(v) for v in fpca["variance"]],
        "variance_percent": [float(100 * v) for v in fpca["variance"]],
        "cumulative_percent": list(np.cumsum(fpca["variance"]) * 100.0),
    })
    b.write_table(
        fvar, level, "tables", "function_pca_variance",
        title="功能丰度 PCA 方差解释",
        caption=f"功能 PCA 前 {fn} 个主成分方差解释："
                + "、".join(f"{r['axis']}={_fmt(r['variance_percent'], 1)}%" for _, r in fvar.iterrows()) + "。",
    )
    load_df = pd.DataFrame({
        "function_id": func_ids,
        **{f"PC{c + 1}": fpca["loadings"][:, c] for c in range(fn)},
    })
    b.write_table(
        load_df, level, "tables", "function_pca_loadings",
        title="功能丰度 PCA 功能载荷",
        caption=f"{len(func_ids)} 个功能在 {fn} 个主成分上的载荷（Hellinger 变换后 PCA）。",
    )

    # figures
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    show = top10.iloc[::-1]
    ax.barh(range(len(show)), show["mean_relative"].to_numpy(dtype=float) * 100.0,
            color=theme.color("accent"), height=0.7)
    ax.set_yticks(range(len(show)))
    ax.set_yticklabels([str(v)[:30] for v in show["function_id"]], fontsize=7.5)
    ax.set_xlabel("Mean relative abundance (%)")
    ax.set_title(f"Top {len(show)} predicted functions")
    b.save_figure(
        fig, level, "function_top10_bar", title="功能丰度前 10 柱状图",
        caption=f"{len(func_ids)} 个功能中平均相对丰度前 {len(show)} 个；第一名为 "
                f"{top10['function_id'].iloc[0]}（{_fmt(100 * top10['mean_relative'].iloc[0], 2)}%）。",
        how_to="横轴为平均相对丰度百分比，纵轴为功能 ID；用于查看优势功能类别。",
        method=f"读取功能表（方向 {info['orientation']}），聚合到样本后归一化，取平均相对丰度前 10 绘制柱状图。",
        params={"n_functions": len(func_ids), "orientation": info["orientation"]},
        tables=["08.tables.function_top10", "08.tables.function_stats"],
    )
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    y = np.arange(len(top_group_df))
    height = 0.8 / max(len(group_levels), 1)
    for i, g in enumerate(group_levels):
        col = f"mean_relative_{g}"
        if col in top_group_df.columns:
            ax.barh(y + (i - (len(group_levels) - 1) / 2) * height,
                    top_group_df[col].to_numpy(dtype=float) * 100.0, height=height * 0.95,
                    color=colors[g], label=g)
    ax.set_yticks(y)
    ax.set_yticklabels([str(v)[:28] for v in top_group_df["function_id"]], fontsize=7.5)
    ax.set_xlabel("Mean relative abundance (%)")
    ax.set_title("Top 10 functions by group")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, "function_top10_group_bar", title="功能前 10 分组柱状图",
        caption=f"前 {len(top_group_df)} 个功能在 {len(group_levels)} 个分组（{', '.join(group_levels)}）中的平均相对丰度。",
        how_to="纵轴为功能 ID，横轴为分组平均相对丰度百分比，颜色代表分组。",
        method="取总体平均相对丰度前 10 的功能，分别计算各分组均值并绘制分组柱状图。",
        params={"groups": group_levels},
        tables=["08.tables.function_top10_by_group"],
    )
    fig = _heatmap_figure(
        plt, mat_rel.to_numpy(dtype=float), top_func, samples,
        cmap=theme.continuous_cmap(), title=f"Top {top_n} functions relative abundance",
        xlabel=f"Samples (n={len(samples)})", ylabel="Function", color_label="Relative abundance",
    )
    b.save_figure(
        fig, level, "function_heatmap_relative", title="功能相对丰度热图",
        caption=f"前 {top_n} 个功能在 {len(samples)} 个样本中的相对丰度热图；"
                f"色阶上限 {_fmt(float(mat_rel.to_numpy(dtype=float).max()), 4)}。",
        how_to="行表示功能、列表示样本，颜色越深表示相对丰度越高。",
        method="取平均相对丰度前 30 个功能，按样本原始顺序绘制相对丰度热图（连续色板）。",
        params={"top_n": top_n, "n_samples": len(samples)},
        tables=["08.tables.function_matrix_relative_top"],
    )
    fig = _heatmap_figure(
        plt, mat_z.to_numpy(dtype=float), top_func, samples,
        cmap=theme.diverging_cmap(), title=f"Top {top_n} functions row z-score",
        xlabel=f"Samples (n={len(samples)})", ylabel="Function", color_label="Row z-score", center=True,
    )
    b.save_figure(
        fig, level, "function_heatmap_zscore", title="功能 z-score 热图",
        caption=f"前 {top_n} 个功能在 {len(samples)} 个样本中的行 z-score 热图；"
                "红色高于该功能均值、蓝色低于均值。",
        how_to="颜色以 0 为中心，行内标准化后便于比较功能在不同样本间的相对变化模式。",
        method="对前 30 个功能相对丰度按行计算 z-score，用发散色板绘制热图。",
        params={"top_n": top_n, "n_samples": len(samples)},
        tables=["08.tables.function_matrix_zscore_top"],
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    if fn >= 2:
        for g in group_levels:
            mask = np.array([str(groups[s]) == g for s in samples])
            ax.scatter(fpca["coords"][mask, 0], fpca["coords"][mask, 1], s=theme.marker("point"),
                       color=colors[g], alpha=0.82, linewidths=0, label=f"{g} (n={int(mask.sum())})")
        ax.set_xlabel(f"PC1 ({_fmt(100 * fpca['variance'][0], 1)}%)")
        ax.set_ylabel(f"PC2 ({_fmt(100 * fpca['variance'][1], 1)}%)")
    else:
        ax.scatter(fpca["coords"][:, 0], np.zeros(len(samples)), color=theme.color("accent"))
        ax.set_xlabel("PC1")
    ax.set_title("Functional profile PCA (Hellinger)")
    ax.legend(frameon=False, title="Group", bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(
        fig, level, "function_pca_scatter", title="功能丰度 PCA 图",
        caption=f"{len(samples)} 个样本在 {len(func_ids)} 个功能 Hellinger 变换上的 PCA；"
                f"PC1={_fmt(100 * fpca['variance'][0] if fpca['variance'].size else 0.0, 1)}%、"
                f"PC2={_fmt(100 * fpca['variance'][1] if fpca['variance'].size > 1 else 0.0, 1)}%。",
        how_to="每个点为一个样本，颜色代表分组；点间距离反映功能丰度谱的相似性。",
        method="对功能相对丰度做 Hellinger 变换后执行 PCA（sklearn, full SVD）。",
        params={"n_functions": len(func_ids), "n_samples": len(samples)},
        tables=["08.tables.function_pca_coords", "08.tables.function_pca_variance",
                "08.tables.function_pca_loadings"],
    )
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    show_tests = tests_df.head(20).iloc[::-1]
    if len(show_tests):
        nq = -np.log10(np.clip(show_tests["q_value"].to_numpy(dtype=float), 1e-300, 1.0))
        ax.barh(range(len(show_tests)), nq, color=theme.color("accent"), height=0.7)
        ax.set_yticks(range(len(show_tests)))
        ax.set_yticklabels([str(v)[:30] for v in show_tests["function_id"]], fontsize=7)
        ax.axvline(-math.log10(alpha), color=theme.color("ink"), lw=0.8, ls="--")
        ax.set_xlabel("-log10(q value)")
    else:
        ax.text(0.5, 0.5, "no functions", ha="center", va="center", transform=ax.transAxes)
    ax.set_title(f"Functional group differences (q < {alpha:g}: {int(tests_df['significant'].sum())})")
    b.save_figure(
        fig, level, "function_group_diff_bar", title="功能分组差异图",
        caption=f"{len(tests_df)} 个功能在 {len(group_levels)} 个分组间检验（{tests_df['test'].iloc[0] if len(tests_df) else ''}）；"
                f"q < {alpha:g} 显著 {int(tests_df['significant'].sum())} 个，"
                f"展示前 {min(20, len(tests_df))} 个；虚线为 q={alpha:g}。",
        how_to="纵轴为功能 ID，横轴为 -log10(q)；柱越长为组间差异越显著。",
        method="对每个功能的相对丰度按分组数选择 Mann-Whitney（2 组）或 Kruskal-Wallis（>2 组），BH 校正后绘制前 20。",
        params={"alpha": alpha, "n_functions": int(len(tests_df))},
        tables=["08.tables.function_group_tests"],
    )
    # boxplots of top 5 differential functions
    for _, frow in tests_df.head(min(5, len(tests_df))).iterrows():
        fid = str(frow["function_id"])
        tok = _safe_token(fid, maxlen=40)
        box_df = pd.DataFrame({
            "sample": [str(s) for s in samples],
            "group": [str(groups[s]) for s in samples],
            "relative_abundance": [float(func_rel.loc[fid, s]) for s in samples],
        })
        b.write_table(
            box_df, level, "tables", f"function_box_{tok}",
            title=f"功能 {fid} 样本相对丰度",
            caption=f"功能 {fid} 在 {len(samples)} 个样本中的相对丰度；检验 p={_fmt(frow['p_value'], 4)}、q={_fmt(frow['q_value'], 4)}。",
        )
        fig, ax = plt.subplots(figsize=(5.4, 4.2))
        data = [box_df.loc[box_df["group"] == g, "relative_abundance"].to_numpy(dtype=float) for g in group_levels]
        bp = ax.boxplot(data, tick_labels=group_levels, patch_artist=True, widths=0.55,
                        medianprops={"color": theme.color("ink"), "linewidth": 1.0},
                        whiskerprops={"color": theme.color("spine")},
                        capprops={"color": theme.color("spine")},
                        boxprops={"edgecolor": theme.color("spine")})
        for patch, g in zip(bp["boxes"], group_levels):
            patch.set_facecolor(colors[g]); patch.set_alpha(0.7)
        rng = np.random.default_rng(seed + 1700)
        for i_g, g in enumerate(group_levels, start=1):
            vals = data[i_g - 1]
            jitter = rng.uniform(-0.14, 0.14, size=len(vals))
            ax.scatter(np.full(len(vals), i_g, dtype=float) + jitter, vals, s=10,
                       color=theme.color("ink"), alpha=0.55, linewidths=0)
        ax.set_ylabel("Relative abundance")
        ax.set_xlabel("Group")
        ax.set_title(f"Function: {fid[:34]} (q={_fmt(frow['q_value'], 3)})")
        b.save_figure(
            fig, level, f"function_box_{tok}", title=f"功能 {fid} 分组箱线图",
            caption=f"功能 {fid} 在 {len(samples)} 个样本中的分组相对丰度分布（{', '.join(group_levels)}）；"
                    f"test={frow['test']}，p={_fmt(frow['p_value'], 4)}、q={_fmt(frow['q_value'], 4)}。",
            how_to="箱体为组内四分位距、中线为中位数，散点为单个样本；用于查看显著差异功能在组间的分布。",
            method="取分组差异检验 q 值最小的前 5 个功能，按分组绘制相对丰度箱线图并叠加样本散点。",
            params={"function_id": fid},
            tables=[f"08.tables.function_box_{tok}", "08.tables.function_group_tests"],
        )

    _write_text(
        b.package / level / "readme.txt",
        "08.FunctionPrediction：基于提供的功能丰度表生成功能丰度汇总、top10 柱状图、热图、PCA 与分组差异。\n"
        f"- 输入方向：{info['orientation']}；功能数 {len(func_ids)}；匹配特征 {info['n_features_matched']}；样本 {len(samples)}。\n"
        "- 本模块不做外推式功能预测（PICRUSt2 需外置环境与参考库）；输入为 feature×function 时按当前样本计数求和，"
        "为功能丰度映射而非基因组预测。\n",
    )
    return {"summary": {"status": "ok", "info": info, "n_functions": len(func_ids),
                        "n_significant": int(tests_df["significant"].sum())}}


# --------------------------------------------------------------------------- entry point


def _json_safe(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, Path):
        return obj.as_posix()
    return obj


def _scan_existing_package(package: Path) -> dict[str, Any]:
    inventory: list[dict[str, Any]] = []
    manifest_rel = "0.SupFile/amplicon_deep_manifest.json"
    if package.is_dir():
        for dirpath, dirnames, filenames in os.walk(package):
            dirnames.sort()
            base = Path(dirpath)
            rel_dir = base.relative_to(package).as_posix()
            if rel_dir != ".":
                top = rel_dir.split("/", 1)[0]
                if top in LEVELS:
                    dirnames[:] = []
                    continue
            for name in sorted(filenames):
                full = base / name
                if not (full.is_file() or full.is_symlink()):
                    continue
                rel = full.relative_to(package).as_posix()
                if rel == manifest_rel:
                    continue
                try:
                    size = int(full.stat().st_size)
                except OSError:
                    size = 0
                if rel.startswith("0.SupFile/inputs/"):
                    category = "inputs"
                elif rel.startswith("4.Differential/analysis/"):
                    category = "analysis"
                elif rel.startswith("0.SupFile/"):
                    category = "supfile"
                else:
                    category = "other"
                inventory.append({"path": rel, "size_bytes": size, "category": category})
    da_method_files = sorted(
        Path(item["path"]).name for item in inventory
        if item["path"].startswith("4.Differential/analysis/da/")
        and Path(item["path"]).suffix.lower() == ".tsv"
        and Path(item["path"]).stem in DA_METHODS_R
    )
    return {
        "inventory": inventory,
        "n_files": len(inventory),
        "n_input_files": sum(1 for x in inventory if x["category"] == "inputs"),
        "n_analysis_files": sum(1 for x in inventory if x["category"] == "analysis"),
        "has_inputs": any(x["category"] == "inputs" for x in inventory),
        "has_analysis": any(x["category"] == "analysis" for x in inventory),
        "has_vegan_reference": any("0.SupFile/reference/vegan" in x["path"] for x in inventory),
        "da_method_files": da_method_files,
    }


def run_amplicon_deep(package: str | Path, table: str | Path, observations: str | Path, *,
                      group_column: str = "group", reference: str | None = None,
                      target: str | None = None, taxonomy: str | Path | None = None,
                      function_table: str | Path | None = None, seed: int = 123,
                      alpha: float = 0.05, permutations: int = 999) -> dict[str, Any]:
    """Generate NovoMagic-style numbered 16S delivery levels under ``package``.

    Returns the manifest dict and writes ``<package>/0.SupFile/amplicon_deep_manifest.json``.
    """
    package = Path(package)
    package.mkdir(parents=True, exist_ok=True)
    for level in LEVELS:
        level_dir = package / level
        if level_dir.exists():
            shutil.rmtree(level_dir)
    for level in LEVELS:
        (package / level).mkdir(parents=True, exist_ok=True)

    raw_counts, table_tax = load_counts(table)
    meta = load_observations(observations, group_column)
    group_col = meta.attrs["group_column"]
    samples = [str(s) for s in meta.index]
    missing = [s for s in samples if s not in raw_counts.columns]
    if missing:
        raise AmpliconError(f"样本表中的样本不在计数表里：{missing[:5]}", code="E_AMPLICON_SAMPLES")
    counts_all = raw_counts[samples]
    filtered = filter_features(counts_all)
    if filtered.shape[0] == 0:
        raise AmpliconError("过滤后没有 feature（总计数 >= 10 且在 >= 10% 样本检出）",
                            code="E_AMPLICON_EMPTY")
    counts = filtered[samples]
    groups = meta.loc[samples, group_col].astype(str)
    group_levels = list(dict.fromkeys(groups.tolist()))
    if not group_levels:
        raise AmpliconError("样本表分组列没有有效取值", code="E_AMPLICON_GROUP")

    ref_val = None if reference is None else str(reference)
    tgt_val = None if target is None else str(target)
    if (ref_val is not None and ref_val not in group_levels) or \
            (tgt_val is not None and tgt_val not in group_levels) or \
            (ref_val is not None and ref_val == tgt_val):
        raise AmpliconError(
            f"reference/target 不在分组取值中或相同：reference={reference!r}, target={target!r}，可选 {group_levels}",
            code="E_AMPLICON_GROUP",
        )
    if len(group_levels) >= 2:
        if ref_val is None and tgt_val is None:
            ref_val, tgt_val = group_levels[0], group_levels[1]
        elif ref_val is None:
            ref_val = next(g for g in group_levels if g != tgt_val)
        elif tgt_val is None:
            tgt_val = next(g for g in group_levels if g != ref_val)
    else:
        ref_val, tgt_val = None, None

    tax_path = Path(taxonomy) if taxonomy is not None else None
    func_path = Path(function_table) if function_table is not None else None
    tax_info = _load_taxonomy(tax_path, table_tax, [str(f) for f in counts.index])
    relative = counts.div(counts.sum(axis=0).replace(0, np.nan), axis=1).fillna(0.0)
    existing = _scan_existing_package(package)

    ctx: dict[str, Any] = {
        "package": package,
        "raw_counts": raw_counts,
        "counts": counts,
        "meta": meta,
        "samples": samples,
        "groups": groups,
        "group_levels": group_levels,
        "group_col": group_col,
        "reference": ref_val,
        "target": tgt_val,
        "relative": relative,
        "taxonomy": tax_info,
        "taxonomy_path": tax_path,
        "function_table_path": func_path,
        "input_table": Path(table),
        "input_observations": Path(observations),
        "seed": int(seed),
        "alpha": float(alpha),
        "permutations": int(permutations),
        "existing_package": existing,
    }

    builder = _Builder(package)
    level_outputs: dict[str, Any] = {}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        level_outputs["01.DataInfo"] = _level_data_info(ctx, builder)
        level_outputs["02.FeatureAnalysis"] = _level_feature(ctx, builder)
        level_outputs["03.TaxonVisual"] = _level_taxon_visual(ctx, builder)
        level_outputs["04.AlphaDiversity"] = _level_alpha(ctx, builder)
        beta_out = _level_beta(ctx, builder)
        level_outputs["05.BetaDiversity"] = beta_out
        ctx["beta_stats"] = beta_out["summary"].get("beta_stats", [])
        level_outputs["06.StatTest"] = _level_stat_test(ctx, builder)
        level_outputs["07.CorrelationAnalysis"] = _level_correlation(ctx, builder)
        level_outputs["08.FunctionPrediction"] = _level_function(ctx, builder)

    levels_stats = {level: _scan_level(package / level, level) for level in LEVELS}
    input_hashes = {}
    for label, path in (("table", Path(table)), ("observations", Path(observations)),
                        ("taxonomy", tax_path), ("function_table", func_path)):
        if path is not None and path.is_file():
            input_hashes[label] = {"file_name": path.name, "sha256": _sha256(path),
                                   "size_bytes": int(path.stat().st_size)}

    da_info = level_outputs["06.StatTest"]["summary"].get("da", {})
    func_summary = level_outputs["08.FunctionPrediction"]["summary"]
    not_applicable = ["02.FeatureAnalysis/qzv_denoising"]
    if not tax_info["available"]:
        not_applicable.append("02/03 taxonomy (feature_id fallback)")
    if level_outputs["05.BetaDiversity"]["summary"].get("unifrac") == "not_applicable":
        not_applicable.append("05.BetaDiversity/UniFrac")
    if func_summary.get("status") != "ok":
        not_applicable.append("08.FunctionPrediction")
    rscript_path = shutil.which("Rscript")
    r_info = {
        "rscript_available": bool(rscript_path),
        "used_in_main_flow": False,
        "note": ("Rscript detected; main flow uses deterministic Python implementations and the independent "
                 "R/vegan reference script scripts/references/amplicon_deep_ref.R is available for validation."
                 if rscript_path else
                 "Rscript not found; all statistics computed in Python; R/vegan reference validation skipped gracefully."),
    }
    summary = {
        "params": {
            "seed": int(seed), "alpha": float(alpha), "permutations": int(permutations),
            "group_column": group_col, "reference": ref_val, "target": tgt_val,
            "n_samples": len(samples), "n_features_raw": int(raw_counts.shape[0]),
            "n_features_filtered": int(counts.shape[0]),
            "groups": {g: int((groups == g).sum()) for g in group_levels},
        },
        "taxonomy": {"available": bool(tax_info["available"]), "source": tax_info["source"],
                     "ranks": list(tax_info["ranks"])},
        "function_prediction": func_summary,
        "da": da_info,
        "r_reference": r_info,
        "not_applicable": not_applicable,
        "existing_package": {
            "n_files": int(existing["n_files"]), "n_input_files": int(existing["n_input_files"]),
            "n_analysis_files": int(existing["n_analysis_files"]),
            "has_inputs": bool(existing["has_inputs"]), "has_analysis": bool(existing["has_analysis"]),
            "da_method_files": existing["da_method_files"],
        },
        "inputs": input_hashes,
        "levels_summary": {lvl: level_outputs[lvl]["summary"] for lvl in LEVELS},
        "totals": {
            "files": int(sum(v["files"] for v in levels_stats.values())),
            "figures": int(sum(v["figures"] for v in levels_stats.values())),
            "tables": int(sum(v["tables"] for v in levels_stats.values())),
        },
    }
    manifest = {
        "family": "amplicon_deep",
        "levels": levels_stats,
        "figures": builder.figures,
        "tables": builder.tables,
        "summary": summary,
    }
    manifest = _json_safe(manifest)
    manifest_path = package / "0.SupFile" / "amplicon_deep_manifest.json"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return manifest

