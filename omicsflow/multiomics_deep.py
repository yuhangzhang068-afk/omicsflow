"""Deep multi-omics integration delivery (V2 Epic G).

Entry point :func:`run_multiomics_deep` extends an existing multi-omics delivery package
with deep integration analyses under the existing numbered levels ``4.Differential/deep``,
``5.Enrichment/deep`` and ``0.SupFile`` (manifest/summary/reference), never touching files
owned by other modules.

Two modes are auto-detected through the same entry point:

* ``gene_level_concordance`` — when the package carries gene-level case-control z scores
  (``paired_statistics.csv`` with ``sym`` and two numeric columns, e.g. ``z_rnaseq`` /
  ``score_array``) but no sample-level matrices.  Rich gene-level / pathway-level
  concordance, Hallmark per-set regression, gene-set scoring, ssGSEA-style scores,
  overlap networks and honest status tables for methods that require samples.
* ``sample_level_multiomics`` — when multi-omics view matrices are passed via ``views`` or
  discovered in the package inputs (expression, metabolite, protein, microbiota).  Full
  sample-level integration: alignment/QC/PCA/PLS, cross-view correlation heatmaps and
  networks, CCA, differential gene-metabolite interaction networks, common pathway
  mapping, WGCNA-style module-phenotype association, SVD factor decomposition (MOFA2-style),
  DIABLO-style multi-block PLS-DA (R mixOmics ``block.splsda`` is invoked when available),
  consensus clustering, cross-omics GSVA/ssGSEA-style scoring and an integrated summary.

Everything is offline and deterministic: fixed seeds, sorted iterations, stripped PDF
metadata, byte-identical outputs on repeat runs and relative POSIX paths in the manifest.
Figures use the canonical ``omicsflow_plate`` theme with English in-figure text and Chinese
captions/how-to-read/method text that quote real numbers.  Missing inputs degrade honestly:
no fabricated figures, no copied/renamed files, no network access and no absolute paths.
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
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import hypergeom, rankdata

FAMILY = "multiomics_deep"
SCHEMA = "omicsflow.multiomics_deep/1"
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}
FIGURE_EXTS = {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
TABLE_EXTS = {".tsv", ".csv", ".xls", ".xlsx"}
LEVEL_DIFF = "4.Differential/deep"
LEVEL_ENRICH = "5.Enrichment/deep"
MANIFEST_REL = "0.SupFile/multiomics_deep_manifest.json"
SUMMARY_JSON_REL = "0.SupFile/multiomics_deep_summary.json"
SUMMARY_MD_REL = "0.SupFile/multiomics_deep_summary.md"
REF_DIR_DEFAULT = "0.SupFile/multiomics_deep_reference"
ROLE_PATTERNS = (
    ("transcript", ("transcript", "rnaseq", "rna_seq", "rna-seq", "mrna", "gene", "expr")),
    ("protein", ("protein", "proteom")),
    ("metabolite", ("metabol", "metab", "metabolite", "metabolomic")),
    ("microbiome", ("microb", "taxa", "taxon", "species", "16s", "amplicon", "otu")),
)
_MPL_RC: dict[str, Any] | None = None
_R_WARNED = False


# --------------------------------------------------------------------------- basic helpers


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _safe_token(text: Any, maxlen: int = 44) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    if not token:
        token = "item"
    token = token[:maxlen].rstrip("._-")
    return token or "item"


def _safe_relname(text: Any, maxlen: int = 90) -> str:
    parts = [p for p in str(text).replace("\\", "/").split("/") if p not in ("", ".", "..")]
    cleaned = [_safe_token(p, maxlen) for p in parts]
    return "/".join(cleaned) if cleaned else "item"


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


def _pct(value: Any, digits: int = 1) -> str:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return "NA"
    if not np.isfinite(x):
        return "NA"
    return f"{x:.{digits}f}%"


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float):
        return None if (math.isnan(value) or math.isinf(value)) else value
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, Path):
        return value.as_posix()
    return value


def _sanitize_frame(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_float_dtype(out[col]):
            vals = out[col].astype(float).replace([np.inf, -np.inf], np.nan)
            out[col] = vals
        elif pd.api.types.is_integer_dtype(out[col]) is False and out[col].dtype == object:
            out[col] = out[col].map(
                lambda v: None if (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else v
            )
    return out


def _bh(pvalues: Any) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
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


def _status_table(status: str, reason: str, **extra: Any) -> pd.DataFrame:
    row: dict[str, Any] = {"status": status, "reason": reason}
    row.update(extra)
    return pd.DataFrame([row])


def _p_from_r(r: np.ndarray | float, n: int) -> np.ndarray | float:
    r_arr = np.asarray(r, dtype=float)
    df = max(int(n) - 2, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = r_arr * np.sqrt(df / np.maximum(1.0 - r_arr * r_arr, 1e-300))
    p = 2.0 * stats.t.sf(np.abs(t), df=df)
    p = np.where(np.abs(r_arr) >= 1.0, 0.0, p)
    p = np.where(np.isfinite(r_arr), p, np.nan)
    if np.ndim(r) == 0:
        return float(p)
    return p


def _pearson(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.size < 2 or b.size < 2 or np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.size < 2 or b.size < 2 or np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(stats.spearmanr(a, b).statistic)


def _ccc(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 2:
        return float("nan")
    if x.size > 1:
        sxy = float(np.cov(x, y, ddof=1)[0, 1])
        sx = float(np.var(x, ddof=1))
        sy = float(np.var(y, ddof=1))
    else:
        sxy = sx = sy = 0.0
    denom = sx + sy + (float(np.mean(x)) - float(np.mean(y))) ** 2
    if denom <= 0:
        return float("nan")
    return float(2.0 * sxy / denom)


def _ols(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 2 or np.std(x) == 0:
        return float("nan"), float("nan"), float("nan")
    slope, intercept = np.polyfit(x, y, 1)
    r = _pearson(x, y)
    return float(slope), float(intercept), float(r * r) if np.isfinite(r) else float("nan")


def _parse_gmt(path: Path) -> list[tuple[str, set[str]]]:
    sets: list[tuple[str, set[str]]] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        genes = {g.strip() for g in parts[2:] if g.strip()}
        if genes:
            sets.append((parts[0].strip(), genes))
    return sets


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def _default_gmt() -> Path:
    return _repo_root() / "omicsflow" / "datasets" / "h.all.v2023.2.Hs.symbols.gmt"


def _find_gmt(package: Path) -> Path | None:
    for rel in ("0.SupFile/inputs/h.all.v2023.2.Hs.symbols.gmt", "inputs/h.all.v2023.2.Hs.symbols.gmt"):
        path = package / rel
        if path.is_file():
            return path
    for directory in (package / "0.SupFile" / "inputs", package / "inputs", package):
        if directory.is_dir():
            for path in sorted(directory.glob("*.gmt")):
                if path.is_file():
                    return path
    path = _default_gmt()
    return path if path.is_file() else None


def _reference_script() -> Path:
    return _repo_root() / "scripts" / "references" / "multiomics_deep_ref.R"


def _r_environ() -> dict[str, str]:
    env = dict(os.environ)
    rlib = _repo_root() / ".cache" / "Rlib"
    if rlib.is_dir():
        existing = env.get("R_LIBS")
        env["R_LIBS"] = str(rlib) + (os.pathsep + existing if existing else "")
    return env


def _run_r(args: list[str], *, timeout: float = 60.0) -> dict[str, Any]:
    rscript = shutil.which("Rscript")
    script = _reference_script()
    if not rscript or not script.is_file():
        return {"status": "r_not_available", "reason": "Rscript or reference script not found",
                "returncode": None, "stdout": "", "stderr": ""}
    try:
        proc = subprocess.run(
            [rscript, "--vanilla", str(script), *args],
            capture_output=True, text=True, timeout=timeout, env=_r_environ(),
        )
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "reason": f"R reference exceeded {timeout:g}s",
                "returncode": None, "stdout": "", "stderr": ""}
    except Exception as exc:  # noqa: BLE001
        return {"status": "error", "reason": str(exc), "returncode": None, "stdout": "", "stderr": ""}
    if proc.returncode != 0:
        return {"status": "error", "reason": (proc.stderr or proc.stdout or "").strip()[:400],
                "returncode": proc.returncode, "stdout": proc.stdout, "stderr": proc.stderr}
    return {"status": "ok", "reason": "", "returncode": 0, "stdout": proc.stdout, "stderr": proc.stderr}


# --------------------------------------------------------------------------- plotting / builder


@contextmanager
def _plate():
    """Yield matplotlib pyplot under one cached canonical theme rc context."""
    global _MPL_RC
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from . import theme

    if _MPL_RC is None:
        with plt.rc_context():
            theme.apply_rcparams(plt)
            plt.rcParams["axes.unicode_minus"] = False
            _MPL_RC = dict(plt.rcParams)
    with plt.rc_context(_MPL_RC):
        yield plt


def _theme_colors() -> tuple[list[str], Any, Any, dict[str, str]]:
    from . import theme

    palette = list(theme.categorical_palette())
    cmap_div = theme.diverging_cmap()
    cmap_seq = theme.continuous_cmap()
    colors = theme.load_theme()["colors"]
    return palette, cmap_div, cmap_seq, colors


class _Builder:
    """Write figures/tables under package levels and collect manifest entries."""

    def __init__(self, package: Path):
        self.package = Path(package)
        self.figures: list[dict[str, Any]] = []
        self.tables: list[dict[str, Any]] = []
        self._figure_ids: set[str] = set()
        self._table_ids: set[str] = set()
        self._figure_stems: set[str] = set()

    @staticmethod
    def _prefix(level: str) -> str:
        return level.replace("/", ".")

    def save_figure(self, fig, level: str, name: str, *, title: str, caption: str,
                    how_to: str, method: str, params: dict | None = None) -> str:
        fid = f"{self._prefix(level)}.{name}"
        if fid in self._figure_ids:
            raise ValueError(f"duplicate figure id: {fid}")
        self._figure_ids.add(fid)
        name = _safe_relname(name, 90)
        base = self.package / level / "figures" / name
        stem_key = f"{level}/{name}"
        if stem_key in self._figure_stems:
            raise ValueError(f"duplicate figure stem: {stem_key}")
        self._figure_stems.add(stem_key)
        base.parent.mkdir(parents=True, exist_ok=True)
        png, pdf = base.with_suffix(".png"), base.with_suffix(".pdf")
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            try:
                fig.tight_layout()
            except Exception:  # noqa: BLE001
                pass
        from . import theme

        dpi = int(theme.figure_spec()["dpi"])
        fig.savefig(png, dpi=dpi, facecolor="white")
        fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
        with _plate() as plt:
            plt.close(fig)
        self.figures.append({
            "id": fid,
            "title": title,
            "caption": caption,
            "how_to": how_to,
            "png": png.relative_to(self.package).as_posix(),
            "pdf": pdf.relative_to(self.package).as_posix(),
            "method": method,
            "params": _jsonable(params or {}),
        })
        return png.relative_to(self.package).as_posix()

    def has_table(self, level: str, name: str) -> bool:
        clean = _safe_relname(name, 90)
        tid = f"{self._prefix(level)}.tables.{clean.replace('/', '.')}"
        return tid in self._table_ids

    def write_table(self, df: pd.DataFrame, level: str, name: str, *, title: str,
                    caption: str, digits: int | None = None) -> str:
        name = _safe_relname(name, 90)
        tid = f"{self._prefix(level)}.tables.{name.replace('/', '.')}"
        if tid in self._table_ids:
            raise ValueError(f"duplicate table id: {tid}")
        self._table_ids.add(tid)
        if df is None:
            df = _status_table("NOT_APPLICABLE", "no data")
        if len(df) == 0:
            df = _status_table("NOT_APPLICABLE", "no rows produced")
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
            "id": tid,
            "path": path.relative_to(self.package).as_posix(),
            "title": title,
            "caption": caption,
            "rows": int(len(frame)),
            "columns": columns,
        })
        return path.relative_to(self.package).as_posix()


def _safe_legend(ax, *, loc: str = "best", fontsize: float = 7.0, ncol: int = 1) -> None:
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles, labels, frameon=False, loc=loc, fontsize=fontsize, ncol=ncol)


# --------------------------------------------------------------------------- gene-level mode


def _find_gene_scores(package: Path) -> Path | None:
    candidates = [
        package / "0.SupFile" / "inputs" / "paired_statistics.csv",
        package / "inputs" / "paired_statistics.csv",
        package / "3.Quant" / "paired_statistics.csv",
        package / "0.SupFile" / "paired_statistics.csv",
    ]
    for path in candidates:
        if path.is_file():
            return path
    for path in sorted(package.rglob("paired_statistics.csv")):
        if path.is_file():
            return path
    return None


def _load_gene_frame(path: Path) -> dict[str, Any]:
    raw = pd.read_csv(path)
    cols = [str(c) for c in raw.columns]
    sym_col = "sym" if "sym" in cols else cols[0]
    numeric_cols = []
    for col in raw.columns:
        if col == sym_col:
            continue
        vals = pd.to_numeric(raw[col], errors="coerce")
        if vals.notna().sum() > 0:
            numeric_cols.append(col)
    if "z_rnaseq" in cols and "score_array" in cols:
        x_col, y_col = "z_rnaseq", "score_array"
    elif len(numeric_cols) >= 2:
        x_col, y_col = numeric_cols[0], numeric_cols[1]
    else:
        raise ValueError("paired_statistics.csv must contain two numeric columns")
    raw_sym = raw[sym_col]
    bad_sym = raw_sym.isna() | raw_sym.astype(str).str.strip().eq("")
    n_missing_sym = int(bad_sym.sum())
    valid = raw.loc[~bad_sym].copy()
    sym = valid[sym_col].astype(str).str.strip()
    x = pd.to_numeric(valid[x_col], errors="coerce").to_numpy(dtype=float)
    y = pd.to_numeric(valid[y_col], errors="coerce").to_numpy(dtype=float)
    frame = pd.DataFrame({"sym": sym.to_numpy(), x_col: x, y_col: y})
    n_dup = int(frame["sym"].duplicated().sum())
    if n_dup:
        frame = frame.groupby("sym", as_index=False)[[x_col, y_col]].mean()
    finite_x = frame[x_col].apply(np.isfinite)
    finite_y = frame[y_col].apply(np.isfinite)
    both_mask = finite_x & finite_y
    both = frame.loc[both_mask].copy().reset_index(drop=True)
    return {
        "raw": raw, "frame": frame, "both": both, "sym_col": sym_col,
        "x_col": str(x_col), "y_col": str(y_col),
        "n_rows_raw": int(len(raw)), "n_missing_sym": n_missing_sym,
        "n_duplicate_sym": n_dup, "n_genes": int(len(frame)),
        "n_both": int(len(both)), "file_name": path.name, "path": path,
        "sha256": _sha256(path),
    }


def _gene_mode(package: Path, *, seed: int, alpha: float, top_n: int) -> dict[str, Any]:
    from . import theme

    package = Path(package)
    b = _Builder(package)
    warnings_list: list[str] = []
    not_applicable: list[str] = []
    scores_path = _find_gene_scores(package)
    if scores_path is None:
        manifest = _empty_manifest(
            "gene_level_concordance", "no paired_statistics.csv found in package",
            package, seed=seed, alpha=alpha, top_n=top_n,
        )
        return manifest
    try:
        info = _load_gene_frame(scores_path)
    except Exception as exc:  # noqa: BLE001
        manifest = _empty_manifest(
            "gene_level_concordance", f"cannot read gene-level scores: {exc}",
            package, seed=seed, alpha=alpha, top_n=top_n,
        )
        return manifest
    gmt_path = _find_gmt(package)
    gmt_sets = _parse_gmt(gmt_path) if gmt_path is not None else []
    if gmt_path is None:
        warnings_list.append("Hallmark GMT not found; gene-set layers skipped.")
    gmt_source = gmt_path.name if gmt_path is not None else "missing"
    ora_tables: dict[str, pd.DataFrame] = {}
    set_pearson = set_kendall = float("nan")
    x_col, y_col = info["x_col"], info["y_col"]
    frame = info["frame"]
    both = info["both"]
    n_both = int(len(both))
    x_all = both[x_col].to_numpy(dtype=float)
    y_all = both[y_col].to_numpy(dtype=float)
    syms = both["sym"].astype(str).to_numpy()
    top_n = max(1, int(top_n))
    rng = np.random.default_rng(int(seed))
    palette, cmap_div, cmap_seq, theme_colors = _theme_colors()

    # ---- input QC tables
    finite_x = frame[x_col].apply(np.isfinite)
    finite_y = frame[y_col].apply(np.isfinite)
    qc_summary = pd.DataFrame([
        {"metric": "n_rows_raw", "value": info["n_rows_raw"]},
        {"metric": "n_missing_symbol", "value": info["n_missing_sym"]},
        {"metric": "n_duplicate_symbol", "value": info["n_duplicate_sym"]},
        {"metric": "n_genes", "value": info["n_genes"]},
        {"metric": "n_both", "value": n_both},
        {"metric": "n_only_x", "value": int((finite_x & ~finite_y).sum())},
        {"metric": "n_only_y", "value": int((~finite_x & finite_y).sum())},
        {"metric": "n_missing_x", "value": int((~finite_x).sum())},
        {"metric": "n_missing_y", "value": int((~finite_y).sum())},
    ])
    b.write_table(
        qc_summary, LEVEL_DIFF, "input_qc_summary",
        title="输入 QC 汇总",
        caption=f"基因评分表原始 {info['n_rows_raw']} 行，其中空 sym {info['n_missing_sym']} 行、重复 sym {info['n_duplicate_sym']} 行；有效基因 {info['n_genes']} 个，两列均有限 {n_both} 个。",
    )
    stat_rows = []
    for label, vals in ((x_col, frame[x_col].to_numpy(dtype=float)), (y_col, frame[y_col].to_numpy(dtype=float))):
        v = vals[np.isfinite(vals)]
        if v.size:
            stat_rows.append({
                "column": label, "n": int(v.size), "missing": int(len(vals) - v.size),
                "mean": float(np.mean(v)), "sd": float(np.std(v, ddof=1)) if v.size > 1 else float("nan"),
                "median": float(np.median(v)), "q25": float(np.quantile(v, 0.25)),
                "q75": float(np.quantile(v, 0.75)), "min": float(np.min(v)), "max": float(np.max(v)),
                "skew": float(stats.skew(v)) if v.size > 2 else float("nan"),
                "kurtosis": float(stats.kurtosis(v)) if v.size > 3 else float("nan"),
                "zero_count": int(np.sum(v == 0)),
            })
        else:
            stat_rows.append({"column": label, "n": 0, "missing": int(len(vals))})
    col_stats = pd.DataFrame(stat_rows)
    b.write_table(
        col_stats, LEVEL_DIFF, "column_summary_stats",
        title="两列分布统计",
        caption=f"{x_col} 与 {y_col} 的有效值个数、均值、标准差、分位数、偏度与峰度汇总（{x_col} n={int(col_stats.iloc[0]['n'])}，{y_col} n={int(col_stats.iloc[1]['n'])}）。",
    )
    if n_both < 3:
        manifest = _empty_manifest(
            "gene_level_concordance",
            f"insufficient paired finite gene rows: {n_both}", package, seed=seed, alpha=alpha, top_n=top_n,
        )
        return manifest

    # ---- global consistency metrics + bootstrap + permutation
    pearson = _pearson(x_all, y_all)
    spearman = _spearman(x_all, y_all)
    try:
        kendall = float(stats.kendalltau(x_all, y_all, nan_policy="omit").statistic)
    except Exception:  # noqa: BLE001
        kendall = float("nan")
    ccc = _ccc(x_all, y_all)
    slope, intercept, r2 = _ols(x_all, y_all)
    diff = y_all - x_all
    mean_diff = float(np.mean(diff))
    sd_diff = float(np.std(diff, ddof=1))
    rmse = float(np.sqrt(np.mean(diff ** 2)))
    mae = float(np.mean(np.abs(diff)))
    loa_low, loa_high = mean_diff - 1.96 * sd_diff, mean_diff + 1.96 * sd_diff
    n_boot = 200
    boot_pear, boot_spear, boot_ccc = [], [], []
    n_bs = min(n_both, 20000)
    for _ in range(n_boot):
        idx = rng.integers(0, n_both, size=n_both) if n_both <= 20000 else rng.choice(n_both, size=20000, replace=False)
        bx, by = x_all[idx], y_all[idx]
        if np.std(bx) == 0 or np.std(by) == 0:
            continue
        boot_pear.append(_pearson(bx, by))
        boot_spear.append(_spearman(bx, by))
        boot_ccc.append(_ccc(bx, by))
    def _ci(vals: list[float]) -> tuple[float, float, float, float]:
        arr = np.asarray([v for v in vals if np.isfinite(v)], dtype=float)
        if arr.size == 0:
            return float("nan"), float("nan"), float("nan"), float("nan")
        return float(np.mean(arr)), float(np.std(arr, ddof=1)) if arr.size > 1 else float("nan"), \
            float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))
    boot_rows = []
    for metric_name, est, vals in (("pearson", pearson, boot_pear), ("spearman", spearman, boot_spear), ("ccc", ccc, boot_ccc)):
        bm, bsd, lo, hi = _ci(vals)
        boot_rows.append({"metric": metric_name, "estimate": est, "boot_mean": bm, "boot_sd": bsd,
                          "ci_low": lo, "ci_high": hi, "level": 0.95, "n_boot": int(len(vals))})
    perm_rows = []
    n_perm = 200
    for metric_name, est in (("pearson", pearson), ("spearman", spearman)):
        perm_vals = []
        for _ in range(n_perm):
            perm_y = y_all[rng.permutation(n_both)]
            perm_vals.append(_pearson(x_all, perm_y) if metric_name == "pearson" else _spearman(x_all, perm_y))
        arr = np.asarray([v for v in perm_vals if np.isfinite(v)], dtype=float)
        p_perm = float((np.sum(np.abs(arr) >= abs(est)) + 1) / (arr.size + 1)) if arr.size else float("nan")
        perm_rows.append({"metric": metric_name, "observed": est, "n_perm": int(arr.size),
                          "perm_mean": float(np.mean(arr)) if arr.size else float("nan"),
                          "perm_sd": float(np.std(arr, ddof=1)) if arr.size > 1 else float("nan"),
                          "p_value": p_perm})
    consistency = pd.DataFrame([
        {"metric": "pearson_r", "value": pearson, "note": f"n={n_both}"},
        {"metric": "spearman_rho", "value": spearman, "note": f"n={n_both}"},
        {"metric": "kendall_tau", "value": kendall, "note": f"n={n_both}"},
        {"metric": "lin_ccc", "value": ccc, "note": "ddof=1"},
        {"metric": "ols_slope", "value": slope, "note": f"{y_col} ~ {x_col}"},
        {"metric": "ols_intercept", "value": intercept, "note": f"{y_col} ~ {x_col}"},
        {"metric": "ols_r2", "value": r2, "note": f"{y_col} ~ {x_col}"},
        {"metric": "mean_diff_y_minus_x", "value": mean_diff, "note": f"{y_col} - {x_col}"},
        {"metric": "sd_diff", "value": sd_diff, "note": f"{y_col} - {x_col}"},
        {"metric": "rmse", "value": rmse, "note": f"{y_col} - {x_col}"},
        {"metric": "mae", "value": mae, "note": f"{y_col} - {x_col}"},
        {"metric": "loa_low_95", "value": loa_low, "note": "mean_diff - 1.96*sd_diff"},
        {"metric": "loa_high_95", "value": loa_high, "note": "mean_diff + 1.96*sd_diff"},
        {"metric": "n_both", "value": n_both, "note": "paired finite genes"},
    ])
    b.write_table(
        consistency, LEVEL_DIFF, "consistency_metrics",
        title="两列基因级一致性指标",
        caption=f"n={n_both} 个两列均有限基因：Pearson r={_fmt(pearson,4)}，Spearman rho={_fmt(spearman,4)}，Lin CCC={_fmt(ccc,4)}，OLS 斜率={_fmt(slope,4)}，平均差({y_col}-{x_col})={_fmt(mean_diff,4)}。",
    )
    b.write_table(
        pd.DataFrame(boot_rows), LEVEL_DIFF, "consistency_bootstrap_ci",
        title="Bootstrap 置信区间",
        caption=f"对 {n_both} 个基因做 {n_boot} 次有放回重抽样：Pearson 95% CI [{_fmt(boot_rows[0]['ci_low'],4)}, {_fmt(boot_rows[0]['ci_high'],4)}]，Spearman 95% CI [{_fmt(boot_rows[1]['ci_low'],4)}, {_fmt(boot_rows[1]['ci_high'],4)}]。",
    )
    b.write_table(
        pd.DataFrame(perm_rows), LEVEL_DIFF, "consistency_permutation_test",
        title="置换检验",
        caption=f"对 {y_col} 做 {n_perm} 次随机置换：Pearson 置换 p={_fmt(perm_rows[0]['p_value'],4)}，Spearman 置换 p={_fmt(perm_rows[1]['p_value'],4)}（双尾 |stat| ≥ 观测值）。",
    )
    mapping_rows = [
        {"category": "both_finite", "count": n_both},
        {"category": "only_x_finite", "count": int((finite_x & ~finite_y).sum())},
        {"category": "only_y_finite", "count": int((~finite_x & finite_y).sum())},
        {"category": "missing_symbol_rows", "count": info["n_missing_sym"]},
        {"category": "duplicate_symbol_rows", "count": info["n_duplicate_sym"]},
        {"category": "total_genes_valid_symbol", "count": info["n_genes"]},
    ]
    b.write_table(
        pd.DataFrame(mapping_rows), LEVEL_DIFF, "missingness_mapping",
        title="缺失与符号映射统计",
        caption=f"有效符号基因 {info['n_genes']} 个，两列有限 {n_both} 个，仅 {x_col} 有限 {int((finite_x & ~finite_y).sum())} 个，空符号原始行 {info['n_missing_sym']} 行。",
    )

    # ---- global QC figures
    with _plate() as plt:
        x_std = (x_all - np.mean(x_all)) / (np.std(x_all) or 1.0)
        y_std = (y_all - np.mean(y_all)) / (np.std(y_all) or 1.0)
        fig, ax = plt.subplots(figsize=(4.0, 2.9))
        bins = np.linspace(-4, 4, 65)
        ax.hist(np.clip(x_std, -4, 4), bins=bins, density=True, alpha=0.5, color=palette[0], label=f"{x_col} (std)")
        ax.hist(np.clip(y_std, -4, 4), bins=bins, density=True, alpha=0.5, color=palette[1], label=f"{y_col} (std)")
        ax.set_xlabel("Standardized gene score"); ax.set_ylabel("Density")
        ax.set_title("Gene score distributions (standardized)")
        _safe_legend(ax)
        b.save_figure(
            fig, LEVEL_DIFF, "qc_distribution",
            title="两列基因评分分布",
            caption=f"两列标准化（z 分数）后的直方密度对比；n={n_both}，{x_col} 标准差={_fmt(np.std(x_all, ddof=1),4)}，{y_col} 标准差={_fmt(np.std(y_all, ddof=1),4)}。",
            how_to="横轴为标准化后的基因评分，纵轴为密度；两列分布若接近重合提示整体分布一致。",
            method="直方密度估计（64 bins，截断至 ±4 SD）",
            params={"n": n_both, "x_col": x_col, "y_col": y_col, "bins": 64},
        )
        fig, ax = plt.subplots(figsize=(3.6, 2.9))
        bp = ax.boxplot([x_all, y_all], patch_artist=True, widths=0.5, showfliers=False)
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(palette[i]); patch.set_alpha(0.55)
        ax.set_xticks([1, 2]); ax.set_xticklabels([x_col, y_col], fontsize=8)
        ax.set_ylabel("Gene-level score")
        ax.set_title(f"Score boxplots (n={n_both})")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_box",
            title="两列评分箱线图",
            caption=f"{x_col} 中位数={_fmt(np.median(x_all),4)}、四分位距={_fmt(np.quantile(x_all,0.75)-np.quantile(x_all,0.25),4)}；{y_col} 中位数={_fmt(np.median(y_all),4)}、四分位距={_fmt(np.quantile(y_all,0.75)-np.quantile(y_all,0.25),4)}；n={n_both}，离群点未绘制。",
            how_to="每个箱体展示一列的分布；箱体中心线为中位数，箱高为四分位距。",
            method="箱线图（不显示离群点）",
            params={"n": n_both, "x_col": x_col, "y_col": y_col},
        )
        probs = np.linspace(0.002, 0.998, 99)
        theo = stats.norm.ppf(probs)
        qx = np.quantile(x_std, probs)
        qy = np.quantile(y_std, probs)
        qq_df = pd.DataFrame({"quantile": probs, "theoretical_std_normal": theo,
                              f"{_safe_token(x_col)}_quantile": qx, f"{_safe_token(y_col)}_quantile": qy})
        b.write_table(
            qq_df, LEVEL_DIFF, "qc_qq_quantiles",
            title="QQ 分位数表",
            caption=f"两列标准化评分在 99 个分位点的观测分位数与标准正态理论分位数；用于 QQ 图（n={n_both}）。",
        )
        fig, ax = plt.subplots(figsize=(3.6, 3.2))
        ax.plot(theo, qx, color=palette[0], lw=1.2, label=x_col)
        ax.plot(theo, qy, color=palette[1], lw=1.2, label=y_col)
        lim = float(max(np.max(np.abs(qx)), np.max(np.abs(qy)), 3.0))
        ax.plot([-lim, lim], [-lim, lim], color=theme_colors["muted"], lw=0.8, ls="--")
        ax.set_xlabel("Theoretical standard normal quantile"); ax.set_ylabel("Observed quantile")
        ax.set_title("QQ plot of gene scores")
        _safe_legend(ax)
        b.save_figure(
            fig, LEVEL_DIFF, "qc_qq",
            title="两列基因评分 QQ 图",
            caption=f"标准化后两列相对于标准正态的 QQ 图；{x_col} 偏度={_fmt(col_stats.iloc[0]['skew'],3)}，{y_col} 偏度={_fmt(col_stats.iloc[1]['skew'],3)}；n={n_both}。",
            how_to="点越贴近对角线说明分布越接近正态；尾部偏离提示重尾或极值。",
            method="分位数-分位数图（99 个分位点，标准正态参考）",
            params={"n": n_both, "n_quantiles": 99},
        )
        # scatter subsample deterministic
        if n_both > 4000:
            sub_idx = np.sort(rng.choice(n_both, size=4000, replace=False))
        else:
            sub_idx = np.arange(n_both)
        sx, sy = x_all[sub_idx], y_all[sub_idx]
        fig, ax = plt.subplots(figsize=(3.8, 3.2))
        ax.scatter(sx, sy, s=5, alpha=0.45, color=palette[0], linewidths=0)
        if np.isfinite(slope) and np.isfinite(intercept):
            xg = np.linspace(float(np.min(x_all)), float(np.max(x_all)), 50)
            ax.plot(xg, slope * xg + intercept, color=palette[1], lw=1.2)
        ax.set_xlabel(x_col); ax.set_ylabel(y_col)
        ax.set_title(f"Cross-omics scatter (r={_fmt(pearson,2)})")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_scatter",
            title="两列基因评分散点与回归",
            caption=f"两列基因评分散点（显示 {len(sub_idx)}/{n_both} 个基因）并叠加 OLS 回归线：Pearson r={_fmt(pearson,4)}，Spearman rho={_fmt(spearman,4)}，斜率={_fmt(slope,4)}。",
            how_to="横轴为第一列评分，纵轴为第二列评分；红棕色线为最小二乘回归线，点越贴近直线一致性越强。",
            method="散点图 + OLS 线性回归（n>4000 时固定种子抽样 4000 点显示）",
            params={"n": n_both, "n_shown": int(len(sub_idx)), "pearson": pearson},
        )
        fig, ax = plt.subplots(figsize=(3.8, 3.2))
        hb = ax.hexbin(x_all, y_all, gridsize=45, cmap=cmap_seq, mincnt=1, bins="log")
        ax.set_xlabel(x_col); ax.set_ylabel(y_col)
        ax.set_title(f"Hexbin density (CCC={_fmt(ccc,2)})")
        fig.colorbar(hb, ax=ax, shrink=0.8, label="log10(count)")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_hexbin",
            title="两列评分六边形密度图",
            caption=f"全部 {n_both} 个基因的六边形频数密度，颜色为 log10 计数；Lin 一致性相关系数 CCC={_fmt(ccc,4)}。",
            how_to="颜色越深表示落入该区间的基因越多；密度沿对角线集中说明两列趋势一致。",
            method="Matplotlib hexbin（45×45 网格，log 计数色标）",
            params={"n": n_both, "gridsize": 45, "ccc": ccc},
        )
        # rank plot
        rx = rankdata(x_all, method="average")
        ry = rankdata(y_all, method="average")
        fig, ax = plt.subplots(figsize=(3.6, 3.2))
        ax.plot([1, n_both], [1, n_both], color=theme_colors["muted"], lw=0.8, ls="--")
        ax.scatter(rx[sub_idx], ry[sub_idx], s=4, alpha=0.35, color=palette[2], linewidths=0)
        ax.set_xlabel(f"{x_col} rank"); ax.set_ylabel(f"{y_col} rank")
        ax.set_title(f"Rank concordance (rho={_fmt(spearman,2)})")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_rank_scatter",
            title="两列基因排名一致性图",
            caption=f"两列基因评分升序排名的散点（显示 {len(sub_idx)}/{n_both} 个基因）；Spearman rho={_fmt(spearman,4)}，Kendall tau={_fmt(kendall,4)}。",
            how_to="横轴与纵轴分别为两列中的基因排名，虚线为完全一致的对角线；偏离对角线表示排名不一致的基因。",
            method="平均秩排名 + 散点图",
            params={"n": n_both, "spearman": spearman, "n_shown": int(len(sub_idx))},
        )
        # Bland-Altman
        mean_xy = 0.5 * (x_all + y_all)
        fig, ax = plt.subplots(figsize=(3.8, 3.0))
        ax.axhline(mean_diff, color=palette[1], lw=1.0)
        ax.axhline(loa_low, color=theme_colors["muted"], lw=0.8, ls="--")
        ax.axhline(loa_high, color=theme_colors["muted"], lw=0.8, ls="--")
        ax.scatter(mean_xy[sub_idx], diff[sub_idx], s=4, alpha=0.35, color=palette[0], linewidths=0)
        ax.set_xlabel(f"Mean of {x_col} and {y_col}"); ax.set_ylabel(f"Difference ({y_col} - {x_col})")
        ax.set_title("Bland-Altman difference plot")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_bland_altman",
            title="两列差异 Bland-Altman 图",
            caption=f"平均差={_fmt(mean_diff,4)}，差值标准差={_fmt(sd_diff,4)}，95% 一致性界限 [{_fmt(loa_low,4)}, {_fmt(loa_high,4)}]；显示 {len(sub_idx)}/{n_both} 个基因。",
            how_to="横轴为两列均值，纵轴为差值；实线为平均差，虚线为 ±1.96 标准差一致性界限。",
            method="Bland-Altman 差值图（95% 一致性界限）",
            params={"n": n_both, "mean_diff": mean_diff, "loa_low": loa_low, "loa_high": loa_high},
        )
        diff_std = (diff - mean_diff) / (sd_diff or 1.0)
        ba_bins = pd.qcut(pd.Series(mean_xy), q=min(10, max(2, n_both // 10)), duplicates="drop")
        bin_rows = []
        for i, (label, grp_idx) in enumerate(pd.Series(np.arange(n_both)).groupby(ba_bins.to_numpy(), observed=True)):
            idx = grp_idx.to_numpy()
            d = diff[idx]
            bin_rows.append({"bin": i + 1, "mean_range": str(label), "n": int(idx.size),
                             "mean_of_means": float(np.mean(mean_xy[idx])), "mean_diff": float(np.mean(d)),
                             "sd_diff": float(np.std(d, ddof=1)) if idx.size > 1 else float("nan")})
        b.write_table(
            pd.DataFrame(bin_rows), LEVEL_DIFF, "bland_altman_bins",
            title="Bland-Altman 分箱汇总",
            caption=f"按两列均值分为 {len(bin_rows)} 个分位箱，汇总每箱基因数、均值与差值均值/标准差（总 n={n_both}）。",
        )
        fig, ax = plt.subplots(figsize=(3.8, 2.8))
        ax.hist(diff_std, bins=60, color=palette[3], alpha=0.75)
        ax.axvline(0, color=theme_colors["muted"], lw=0.8, ls="--")
        ax.set_xlabel(f"Standardized difference ({y_col} - {x_col})"); ax.set_ylabel("Gene count")
        ax.set_title("Distribution of paired differences")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_difference_hist",
            title="两列差值分布直方图",
            caption=f"标准化差值（均值 0、标准差 1）直方图；原始平均差={_fmt(mean_diff,4)}，差值标准差={_fmt(sd_diff,4)}，n={n_both}。",
            how_to="横轴为标准化后的成对差值，纵轴为基因数；分布偏离 0 提示系统偏倚，尾部提示不一致基因。",
            method="直方图（60 bins）+ 均值/标准差标准化",
            params={"n": n_both, "mean_diff": mean_diff, "sd_diff": sd_diff},
        )
        nz = (x_all != 0) & (y_all != 0)
        q_counts = [
            {"quadrant": "++", "count": int(np.sum((x_all > 0) & (y_all > 0)))},
            {"quadrant": "+-", "count": int(np.sum((x_all > 0) & (y_all < 0)))},
            {"quadrant": "-+", "count": int(np.sum((x_all < 0) & (y_all > 0)))},
            {"quadrant": "--", "count": int(np.sum((x_all < 0) & (y_all < 0)))},
            {"quadrant": "zero_any", "count": int(np.sum(~((x_all > 0) | (x_all < 0)) | ~((y_all > 0) | (y_all < 0))))},
        ]
        b.write_table(
            pd.DataFrame(q_counts), LEVEL_DIFF, "concordance_quadrants",
            title="方向一致/不一致象限计数",
            caption=f"按两列符号划分象限：同向(++/--)= {q_counts[0]['count'] + q_counts[3]['count']} 个，反向(+-/-+)= {q_counts[1]['count'] + q_counts[2]['count']} 个；非零基因 {int(nz.sum())} 个。",
        )
        fig, ax = plt.subplots(figsize=(3.4, 2.8))
        ax.bar([q["quadrant"] for q in q_counts[:4]], [q["count"] for q in q_counts[:4]],
               color=[palette[0], palette[1], palette[1], palette[0]])
        ax.set_ylabel("Gene count"); ax.set_title("Direction concordance quadrants")
        for i, q in enumerate(q_counts[:4]):
            ax.text(i, q["count"], str(q["count"]), ha="center", va="bottom", fontsize=7)
        b.save_figure(
            fig, LEVEL_DIFF, "qc_quadrant_counts",
            title="两列方向一致象限计数",
            caption=f"两列同号（++ 与 --）共 {q_counts[0]['count'] + q_counts[3]['count']} 个基因，异号（+- 与 -+）共 {q_counts[1]['count'] + q_counts[2]['count']} 个基因；总 n={n_both}。",
            how_to="柱高为落在该符号象限的基因数；同号象限越高说明方向一致性越好。",
            method="按两列符号分象限计数",
            params={"n": n_both, "quadrant_counts": {q["quadrant"]: q["count"] for q in q_counts}},
        )
        fig, ax = plt.subplots(figsize=(4.2, 2.6))
        cats = [m["category"] for m in mapping_rows]
        vals = [m["count"] for m in mapping_rows]
        ax.barh(np.arange(len(cats)), vals, color=[palette[i % len(palette)] for i in range(len(cats))])
        ax.set_yticks(np.arange(len(cats))); ax.set_yticklabels(cats, fontsize=7)
        ax.set_xlabel("Count"); ax.set_title("Gene mapping / missingness categories")
        b.save_figure(
            fig, LEVEL_DIFF, "qc_missingness",
            title="基因映射与缺失类别",
            caption=f"映射类别计数：两列有限 {n_both}，总有效符号基因 {info['n_genes']}，空符号原始行 {info['n_missing_sym']}，重复符号 {info['n_duplicate_sym']}。",
            how_to="横条长度表示每类基因行数；用于检查符号缺失与两列覆盖差异。",
            method="类别计数条形图",
            params={m["category"]: m["count"] for m in mapping_rows},
        )

    # ---- top concordant / discordant genes
    abs_x, abs_y = np.abs(x_all), np.abs(y_all)
    product = x_all * y_all
    sign_conc = np.sign(x_all) == np.sign(y_all)
    nonzero = (x_all != 0) & (y_all != 0)
    score = np.where(sign_conc, np.minimum(abs_x, abs_y), -np.minimum(abs_x, abs_y))
    gene_df = pd.DataFrame({
        "sym": syms, x_col: x_all, y_col: y_all, "abs_x": abs_x, "abs_y": abs_y,
        "product": product, "direction_concordant": sign_conc,
        "concordance_score": score,
    })
    conc = gene_df[(gene_df["direction_concordant"]) & (gene_df[x_col] != 0) & (gene_df[y_col] != 0)].copy()
    disc = gene_df[(~gene_df["direction_concordant"]) & (gene_df[x_col] != 0) & (gene_df[y_col] != 0)].copy()
    top_conc = conc.sort_values("concordance_score", ascending=False, kind="mergesort").head(top_n)
    top_disc = disc.assign(abs_score=disc["concordance_score"].abs()).sort_values("abs_score", ascending=False, kind="mergesort").head(top_n)
    if top_conc.empty:
        top_conc = gene_df.sort_values(["abs_x", "sym"], ascending=[False, True], kind="mergesort").head(top_n)
    if top_disc.empty:
        top_disc = gene_df.sort_values(["abs_x", "sym"], ascending=[False, True], kind="mergesort").head(top_n)
    b.write_table(
        top_conc[["sym", x_col, y_col, "abs_x", "abs_y", "product", "concordance_score"]], LEVEL_DIFF,
        "top_concordant_genes",
        title="Top 一致基因",
        caption=f"按 min(|{x_col}|,|{y_col}|) 排序的两列同号 top {len(top_conc)} 个基因；最高为 {top_conc.iloc[0]['sym']}（{x_col}={_fmt(top_conc.iloc[0][x_col],4)}，{y_col}={_fmt(top_conc.iloc[0][y_col],4)}）。",
    )
    b.write_table(
        top_disc[["sym", x_col, y_col, "abs_x", "abs_y", "product", "concordance_score"]], LEVEL_DIFF,
        "top_discordant_genes",
        title="Top 不一致基因",
        caption=f"按两列异号的 min(|{x_col}|,|{y_col}|) 排序 top {len(top_disc)} 个基因；最高为 {top_disc.iloc[0]['sym']}（{x_col}={_fmt(top_disc.iloc[0][x_col],4)}，{y_col}={_fmt(top_disc.iloc[0][y_col],4)}）。",
    )
    top_x = set(gene_df.sort_values(["abs_x", "sym"], ascending=[False, True], kind="mergesort").head(top_n)["sym"])
    top_y = set(gene_df.sort_values(["abs_y", "sym"], ascending=[False, True], kind="mergesort").head(top_n)["sym"])
    overlap_rows = [
        {"category": "top_x_only", "count": len(top_x - top_y), "genes": ",".join(sorted(top_x - top_y))},
        {"category": "top_y_only", "count": len(top_y - top_x), "genes": ",".join(sorted(top_y - top_x))},
        {"category": "both", "count": len(top_x & top_y), "genes": ",".join(sorted(top_x & top_y))},
    ]
    b.write_table(
        pd.DataFrame(overlap_rows), LEVEL_DIFF, "top_gene_overlap",
        title="两列 top 基因交集",
        caption=f"各取 |score| 前 {top_n} 个基因：{x_col} 独有 {len(top_x - top_y)} 个，{y_col} 独有 {len(top_y - top_x)} 个，交集 {len(top_x & top_y)} 个。",
    )
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(3.2, 2.7))
        ax.bar(["x_only", "y_only", "overlap"], [len(top_x - top_y), len(top_y - top_x), len(top_x & top_y)],
               color=[palette[0], palette[1], palette[2]])
        for i, v in enumerate([len(top_x - top_y), len(top_y - top_x), len(top_x & top_y)]):
            ax.text(i, v, str(v), ha="center", va="bottom", fontsize=7)
        ax.set_ylabel("Gene count"); ax.set_title(f"Top-{top_n} gene overlap (UpSet-style)")
        b.save_figure(
            fig, LEVEL_DIFF, "top_gene_overlap_bar",
            title="两列 top 基因交集条形图",
            caption=f"按 |score| 各取前 {top_n} 个基因：{x_col} 独有 {len(top_x - top_y)}、{y_col} 独有 {len(top_y - top_x)}、交集 {len(top_x & top_y)} 个。",
            how_to="横轴为 top 基因集合关系，纵轴为基因数；交集越高说明两列高效应基因重合越多。",
            method="UpSet 风格集合计数条形图",
            params={"top_n": top_n, "x_only": len(top_x - top_y), "y_only": len(top_y - top_x), "overlap": len(top_x & top_y)},
        )

    # ---- Hallmark per-set concordance
    hallmark_rows = []
    sig_sets = []
    for set_id, set_genes in gmt_sets:
        idx = [i for i, g in enumerate(syms) if g in set_genes]
        n_set = len(idx)
        if n_set >= 1:
            xs, ys = x_all[idx], y_all[idx]
            r_p = _pearson(xs, ys) if n_set >= 2 else float("nan")
            r_s = _spearman(xs, ys) if n_set >= 2 else float("nan")
            sl, ic, r2s = _ols(xs, ys) if n_set >= 2 else (float("nan"), float("nan"), float("nan"))
            tx, px = stats.ttest_1samp(xs, 0.0) if n_set >= 2 and np.std(xs) > 0 else (float("nan"), float("nan"))
            ty, py = stats.ttest_1samp(ys, 0.0) if n_set >= 2 and np.std(ys) > 0 else (float("nan"), float("nan"))
            nz_s = (xs != 0) & (ys != 0)
            prop_conc = float(np.mean(np.sign(xs[nz_s]) == np.sign(ys[nz_s]))) if np.any(nz_s) else float("nan")
            set_df = pd.DataFrame({"sym": np.array(syms)[idx], "x": xs, "y": ys})
            set_df["abs_sum"] = np.abs(set_df["x"]) + np.abs(set_df["y"])
            set_df["concordant"] = np.sign(set_df["x"]) == np.sign(set_df["y"])
            top_genes = ",".join(set_df.sort_values(["abs_sum", "sym"], ascending=[False, True], kind="mergesort").head(3)["sym"].tolist())
            conc_genes = set_df[set_df["concordant"]].sort_values(["abs_sum", "sym"], ascending=[False, True], kind="mergesort")
            disc_genes = set_df[~set_df["concordant"]].sort_values(["abs_sum", "sym"], ascending=[False, True], kind="mergesort")
            top_disc_genes = ",".join(disc_genes.head(2)["sym"].tolist())
            mean_x, mean_y = float(np.mean(xs)), float(np.mean(ys))
            mean_d, med_d = float(np.mean(ys - xs)), float(np.median(ys - xs))
        else:
            xs = np.array([], dtype=float); ys = np.array([], dtype=float)
            r_p = r_s = sl = ic = r2s = tx = px = ty = py = prop_conc = mean_x = mean_y = mean_d = med_d = float("nan")
            top_genes = top_disc_genes = ""
        row = {
            "set_id": set_id, "n_genes": int(n_set), "pearson_r": r_p, "spearman_rho": r_s,
            "slope": sl, "intercept": ic, "ols_r2": r2s,
            "mean_x": mean_x, "mean_y": mean_y, "mean_diff": mean_d, "median_diff": med_d,
            "prop_direction_concordant": prop_conc,
            "t_stat_x": float(tx), "p_value_x": float(px), "t_stat_y": float(ty), "p_value_y": float(py),
            "top_genes": top_genes, "top_discordant_genes": top_disc_genes,
        }
        hallmark_rows.append(row)
        out = set_df.drop(columns=["abs_sum", "concordant"])
        set_table = pd.DataFrame([{k: row[k] for k in (
            "set_id", "n_genes", "pearson_r", "spearman_rho", "slope", "intercept",
            "mean_x", "mean_y", "mean_diff", "median_diff", "prop_direction_concordant",
            "t_stat_x", "p_value_x", "t_stat_y", "p_value_y", "top_genes", "top_discordant_genes")}])
        b.write_table(
            set_table, LEVEL_ENRICH, f"hallmark_sets/{_safe_token(set_id, 90)}",
            title=f"Hallmark 集合 {set_id} 一致性",
            caption=f"{set_id}：n={n_set} 个两列有限基因，Pearson r={_fmt(r_p,4)}，Spearman rho={_fmt(r_s,4)}，均值差({y_col}-{x_col})={_fmt(mean_d,4)}，方向一致比例={_fmt(prop_conc,3)}，top 基因={top_genes or 'NA'}。",
        )
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(3.3, 2.7))
            if n_set >= 1:
                colors_pt = [palette[2] if c else palette[1] for c in (np.sign(xs) == np.sign(ys))]
                ax.scatter(xs, ys, s=8, alpha=0.65, c=colors_pt, linewidths=0)
                if n_set >= 2 and np.isfinite(sl) and np.isfinite(ic):
                    xg = np.linspace(float(np.min(xs)), float(np.max(xs)), 30)
                    ax.plot(xg, sl * xg + ic, color=theme_colors["ink"], lw=0.9)
                ax.text(0.03, 0.97, f"n={n_set}\nr={_fmt(r_p,2)} rho={_fmt(r_s,2)}",
                        transform=ax.transAxes, va="top", ha="left", fontsize=6.5)
            else:
                ax.text(0.5, 0.5, "no genes in dataset", transform=ax.transAxes, ha="center", va="center", fontsize=8)
                ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(set_id, fontsize=6.5)
            ax.set_xlabel(x_col, fontsize=7.5); ax.set_ylabel(y_col, fontsize=7.5)
            ax.tick_params(labelsize=6.5)
            b.save_figure(
                fig, LEVEL_ENRICH, f"hallmark_sets/{_safe_token(set_id, 90)}",
                title=f"Hallmark 集合 {set_id} 两列回归图",
                caption=f"{set_id} 内 {n_set} 个基因的 {x_col} 与 {y_col} 散点及 OLS 回归；Pearson r={_fmt(r_p,4)}，Spearman rho={_fmt(r_s,4)}，均值差={_fmt(mean_d,4)}，方向一致比例={_fmt(prop_conc,3)}。",
                how_to="每个点为一个基因；横轴第一列评分、纵轴第二列评分；绿色为方向一致、红棕色为方向相反；实线为回归线。",
                method="集合内散点图 + OLS 回归 + Spearman 相关（逐 Hallmark 集合）",
                params={"set_id": set_id, "n_genes": int(n_set), "pearson_r": r_p, "spearman_rho": r_s, "mean_diff": mean_d},
            )
    hallmark_df = pd.DataFrame(hallmark_rows)
    if hallmark_df.empty:
        hallmark_df = _status_table("NOT_APPLICABLE", "no Hallmark GMT available")
        b.write_table(
            hallmark_df, LEVEL_ENRICH, "hallmark_set_concordance",
            title="Hallmark 逐集合一致性汇总",
            caption="未找到 Hallmark GMT，无法计算逐集合一致性；请提供 .gmt 文件。",
        )
    else:
        hallmark_df["q_value_x"] = _bh(hallmark_df["p_value_x"].to_numpy(dtype=float))
        hallmark_df["q_value_y"] = _bh(hallmark_df["p_value_y"].to_numpy(dtype=float))
        hallmark_df["direction_concordant"] = np.sign(hallmark_df["mean_x"]) == np.sign(hallmark_df["mean_y"])
        b.write_table(
            hallmark_df, LEVEL_ENRICH, "hallmark_set_concordance",
            title="Hallmark 逐集合一致性汇总",
            caption=f"{len(hallmark_df)} 个 Hallmark 集合的基因数、两列相关、均值差、方向一致比例与 top 基因；集合均值方向一致 {int(hallmark_df['direction_concordant'].sum())}/{len(hallmark_df)}，均值 |Spearman|={_fmt(abs(_spearman(hallmark_df['mean_x'], hallmark_df['mean_y'])),4)}。",
        )
    if len(hallmark_rows) > 1:
        set_pearson = _spearman(hallmark_df["mean_x"], hallmark_df["mean_y"])
        set_kendall = float(stats.kendalltau(hallmark_df["mean_x"], hallmark_df["mean_y"]).statistic)

    sym_to_idx = {s: i for i, s in enumerate(syms)}
    pathway_ok = len(hallmark_rows) > 0
    pathway_metrics: dict[str, Any] = {}
    if pathway_ok:
        diff_rows = []
        for set_id, set_genes in gmt_sets:
            idx = [sym_to_idx[g] for g in set_genes if g in sym_to_idx]
            n_set = len(idx)
            if n_set >= 2:
                d = y_all[idx] - x_all[idx]
                if np.std(d) > 0:
                    td, pd_ = stats.ttest_1samp(d, 0.0)
                else:
                    td, pd_ = float("nan"), float("nan")
                diff_rows.append({
                    "set_id": set_id, "n_genes": n_set,
                    "mean_x": float(np.mean(x_all[idx])), "mean_y": float(np.mean(y_all[idx])),
                    "mean_diff": float(np.mean(d)), "median_diff": float(np.median(d)),
                    "t_diff": float(td), "p_diff": float(pd_),
                })
            else:
                diff_rows.append({"set_id": set_id, "n_genes": n_set, "mean_x": float("nan"),
                                  "mean_y": float("nan"), "mean_diff": float("nan"),
                                  "median_diff": float("nan"), "t_diff": float("nan"), "p_diff": float("nan")})
        diff_df = pd.DataFrame(diff_rows)
        diff_df["q_diff"] = _bh(diff_df["p_diff"].to_numpy(dtype=float))
        merged_q = hallmark_df[["set_id", "mean_x", "mean_y", "q_value_x", "q_value_y", "direction_concordant"]]
        diff_df = diff_df.merge(merged_q[["set_id", "q_value_x", "q_value_y", "direction_concordant"]], on="set_id", how="left")
        diff_df["significant_q05"] = diff_df["q_diff"] < float(alpha)
        diff_df = diff_df.sort_values(["q_diff", "p_diff", "set_id"], kind="mergesort", na_position="last")
        b.write_table(
            diff_df, LEVEL_ENRICH, "differential_pathways",
            title="差异通路 / 基因集均值差表",
            caption=f"{len(diff_df)} 个 Hallmark 集合按基因内 {y_col}-{x_col} 配对 t 检验排序：q<{alpha:g} 的集合 {int(diff_df['significant_q05'].sum())} 个；最大 |mean_diff|={_fmt(diff_df['mean_diff'].abs().max(),4)}。",
        )
        rank_x = hallmark_df["mean_x"].rank(ascending=False, method="average")
        rank_y = hallmark_df["mean_y"].rank(ascending=False, method="average")
        rank_df = pd.DataFrame({
            "set_id": hallmark_df["set_id"], "mean_x": hallmark_df["mean_x"], "mean_y": hallmark_df["mean_y"],
            "rank_x": rank_x, "rank_y": rank_y, "rank_shift": rank_y - rank_x,
        }).sort_values("rank_shift", key=lambda s: s.abs(), ascending=False, kind="mergesort")
        b.write_table(
            rank_df, LEVEL_ENRICH, "pathway_rank_shifts",
            title="通路排名变化表",
            caption=f"按两列集合均值降序排名：rank_shift=rank_{_safe_token(y_col)}-rank_{_safe_token(x_col)}；最大绝对排名变化 {_fmt(rank_df['rank_shift'].abs().max(),2)}（{rank_df.iloc[0]['set_id']}）。",
        )
        top_bottom_parts = []
        for col_name in ("mean_x", "mean_diff"):
            order = hallmark_df.sort_values([col_name, "set_id"], ascending=[False, True], kind="mergesort")
            top_bottom_parts.append(order.head(10).assign(category=f"top_{col_name}"))
            top_bottom_parts.append(order.tail(10).assign(category=f"bottom_{col_name}"))
        top_bottom = pd.concat(top_bottom_parts, ignore_index=True)
        top_bottom = top_bottom[["category", "set_id", "n_genes", "mean_x", "mean_y", "mean_diff", "q_value_x", "q_value_y"]]
        b.write_table(
            top_bottom, LEVEL_ENRICH, "top_bottom_pathways",
            title="通路 top/bottom 汇总",
            caption=f"按 mean_x 与 mean_diff 各取前 10 / 后 10 个 Hallmark 集合（共 {len(top_bottom)} 行）；mean_x 最高为 {hallmark_df.loc[hallmark_df['mean_x'].idxmax(), 'set_id']}（{_fmt(hallmark_df['mean_x'].max(),4)}）。",
        )
        set_names = [s for s, _ in gmt_sets]
        n_sets = len(set_names)
        jac = np.eye(n_sets, dtype=float)
        for i in range(n_sets):
            gi = gmt_sets[i][1]
            for j in range(i + 1, n_sets):
                gj = gmt_sets[j][1]
                inter = len(gi & gj)
                union = len(gi | gj)
                val = inter / union if union else 0.0
                jac[i, j] = jac[j, i] = val
        jac_wide = pd.DataFrame(jac, columns=set_names)
        jac_wide.insert(0, "set_id", set_names)
        b.write_table(
            jac_wide, LEVEL_ENRICH, "pathway_overlap_matrix",
            title="Hallmark 集合 Jaccard 重叠矩阵",
            caption=f"{n_sets}×{n_sets} Hallmark 基因集 Jaccard 重叠系数矩阵（基因交集/并集）；非对角最大重叠 {_fmt(np.max(jac - np.eye(n_sets)),3)}。",
        )
        edge_rows = []
        for i in range(n_sets):
            for j in range(i + 1, n_sets):
                inter = len(gmt_sets[i][1] & gmt_sets[j][1])
                union = len(gmt_sets[i][1] | gmt_sets[j][1])
                edge_rows.append({"set_a": set_names[i], "set_b": set_names[j],
                                  "jaccard": inter / union if union else 0.0, "shared_genes": inter})
        edge_df = pd.DataFrame(edge_rows).sort_values(["jaccard", "set_a", "set_b"], ascending=[False, True, True], kind="mergesort")
        edge_top = edge_df.head(max(200, min(len(edge_df), 400)))
        b.write_table(
            edge_top, LEVEL_ENRICH, "pathway_overlap_edges",
            title="Hallmark 集合重叠边表",
            caption=f"按 Jaccard 排序前 {len(edge_top)} 对 Hallmark 集合重叠关系（共 {len(edge_df)} 对）；最高 Jaccard={_fmt(edge_df.iloc[0]['jaccard'],3)}。",
        )
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(3.8, 3.2))
            ax.scatter(hallmark_df["mean_x"], hallmark_df["mean_y"], s=14, color=palette[0], alpha=0.75, linewidths=0)
            if len(hallmark_df) > 1 and np.isfinite(set_pearson):
                mk = hallmark_df[["mean_x", "mean_y"]].to_numpy(dtype=float)
                try:
                    sl2, ic2, _ = _ols(mk[:, 0], mk[:, 1])
                    if np.isfinite(sl2):
                        xg = np.linspace(float(mk[:, 0].min()), float(mk[:, 0].max()), 30)
                        ax.plot(xg, sl2 * xg + ic2, color=palette[1], lw=1.0)
                except Exception:  # noqa: BLE001
                    pass
            top_label = hallmark_df.assign(abs_diff=hallmark_df["mean_diff"].abs()).sort_values(
                ["abs_diff", "set_id"], ascending=[False, True], kind="mergesort").head(5)
            for _, row in top_label.iterrows():
                ax.annotate(str(row["set_id"]).replace("HALLMARK_", ""), (row["mean_x"], row["mean_y"]), fontsize=5.5)
            ax.set_xlabel(f"Mean {x_col}"); ax.set_ylabel(f"Mean {y_col}")
            ax.set_title(f"Hallmark set means (rho={_fmt(set_pearson,2)})")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_mean_scatter",
                title="Hallmark 集合均值两列一致性散点",
                caption=f"{len(hallmark_df)} 个 Hallmark 集合的均值散点；Pearson r={_fmt(_pearson(hallmark_df['mean_x'], hallmark_df['mean_y']),4)}，Spearman rho={_fmt(set_pearson,4)}，标注 |mean_diff| 前 5 集合。",
                how_to="每个点为 Hallmark 集合；横轴第一列集合均值、纵轴第二列集合均值；右上/左下表示两列同向高/低。",
                method="集合均值散点 + 回归线 + 排名相关",
                params={"n_sets": len(hallmark_df), "set_spearman": set_pearson},
            )
            fig, ax = plt.subplots(figsize=(4.6, 4.2))
            top_bar = hallmark_df.assign(abs_mean_x=hallmark_df["mean_x"].abs()).sort_values(
                ["abs_mean_x", "set_id"], ascending=[False, True], kind="mergesort").head(20).iloc[::-1]
            y_pos = np.arange(len(top_bar))
            ax.barh(y_pos + 0.18, top_bar["mean_x"], height=0.36, color=palette[0], label=x_col)
            ax.barh(y_pos - 0.18, top_bar["mean_y"], height=0.36, color=palette[1], label=y_col)
            ax.set_yticks(y_pos)
            ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:26] for s in top_bar["set_id"]], fontsize=6)
            ax.axvline(0, color=theme_colors["muted"], lw=0.7)
            ax.set_xlabel("Mean gene score"); ax.set_title("Top 20 Hallmark sets by |mean_x|")
            _safe_legend(ax)
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_top_bar",
                title="Top Hallmark 集合两列均值条形图",
                caption=f"按 |mean_{_safe_token(x_col)}| 取前 {len(top_bar)} 个 Hallmark 集合，并列显示两列集合均值；最高 |mean_x|={_fmt(top_bar['mean_x'].abs().max(),4)}。",
                how_to="横轴为集合均值，纵轴为 Hallmark 集合；两种颜色分别代表两列评分，正负方向一致时条形朝向相同。",
                method="分组横向条形图（top 20）",
                params={"n_sets_shown": len(top_bar), "x_col": x_col, "y_col": y_col},
            )
            fig, ax = plt.subplots(figsize=(4.6, 5.0))
            hm = hallmark_df.assign(abs_x=hallmark_df["mean_x"].abs()).sort_values(
                ["abs_x", "set_id"], ascending=[False, True], kind="mergesort").head(25)
            mat = hm[["mean_x", "mean_y"]].to_numpy(dtype=float)
            col_mean = np.nanmean(mat, axis=0, keepdims=True)
            col_sd = np.nanstd(mat, axis=0, keepdims=True)
            col_sd[col_sd == 0] = 1.0
            mat_z = (mat - col_mean) / col_sd
            im = ax.imshow(mat_z, aspect="auto", cmap=cmap_div, vmin=-2.5, vmax=2.5, interpolation="nearest")
            ax.set_yticks(range(len(hm)))
            ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:32] for s in hm["set_id"]], fontsize=6)
            ax.set_xticks([0, 1]); ax.set_xticklabels([x_col, y_col], fontsize=8)
            ax.set_title("Hallmark set means (column z-score)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Column z-score")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_mean_heatmap",
                title="Hallmark 集合均值热图",
                caption=f"按 |mean_x| 取前 {len(hm)} 个 Hallmark 集合（共 {len(hallmark_df)} 个），每列在集合间做 z 分数；红/蓝表示相对集合均值偏高/偏低。",
                how_to="每行一个 Hallmark 集合，每列一个组学评分列；行内两列颜色相反提示两列对该通路方向不一致。",
                method="列标准化热图（diverging 色板）",
                params={"n_sets": len(hallmark_df), "n_shown": len(hm)},
            )
            fig, ax = plt.subplots(figsize=(4.4, 3.4))
            db = diff_df.sort_values(["p_diff", "set_id"], kind="mergesort").head(15).iloc[::-1]
            if len(db):
                colors_d = [palette[1] if q < alpha else palette[4] for q in db["q_diff"].fillna(1.0)]
                ax.barh(np.arange(len(db)), db["mean_diff"], color=colors_d)
                ax.set_yticks(np.arange(len(db)))
                ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:28] for s in db["set_id"]], fontsize=6)
                ax.axvline(0, color=theme_colors["muted"], lw=0.7)
            ax.set_xlabel(f"mean_diff ({y_col} - {x_col})")
            ax.set_title("Differential Hallmark sets")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_diff_bar",
                title="差异 Hallmark 通路条形图",
                caption=f"按配对 t 检验 p 取前 {min(15, len(diff_df))} 个集合的均值差；q<{alpha:g} 的集合以红棕色标出，共 {int(diff_df['significant_q05'].sum())} 个。",
                how_to="横轴为集合内第二列减第一列的均值差，正负表示方向；颜色区分是否通过 BH q 阈值。",
                method="配对 t 检验 + BH q + 横向条形图",
                params={"n_sets": len(diff_df), "alpha": alpha},
            )
            fig, ax = plt.subplots(figsize=(3.8, 3.2))
            ax.plot([1, n_sets], [1, n_sets], color=theme_colors["muted"], lw=0.8, ls="--")
            ax.scatter(rank_df["rank_x"], rank_df["rank_y"], s=16, color=palette[2], alpha=0.75, linewidths=0)
            for _, row in rank_df.head(4).iterrows():
                ax.annotate(str(row["set_id"]).replace("HALLMARK_", "")[:18], (row["rank_x"], row["rank_y"]), fontsize=5.5)
            ax.set_xlabel(f"Rank by mean {x_col}"); ax.set_ylabel(f"Rank by mean {y_col}")
            ax.set_title(f"Pathway rank agreement (tau={_fmt(set_kendall,2)})")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_rank_scatter",
                title="通路排名一致性散点",
                caption=f"{len(rank_df)} 个 Hallmark 集合按两列均值降序排名；Spearman rho={_fmt(set_pearson,4)}，Kendall tau={_fmt(set_kendall,4)}，最大排名变化={_fmt(rank_df['rank_shift'].abs().max(),2)}。",
                how_to="横/纵轴为两列中的通路名次，越贴近对角线说明两列通路排序越一致。",
                method="平均秩排名 + 散点图",
                params={"n_sets": len(rank_df), "set_kendall": set_kendall},
            )
            fig, ax = plt.subplots(figsize=(4.8, 4.4))
            try:
                order = leaves_list(linkage(squareform(1.0 - jac, checks=False), method="average")) if n_sets > 1 else np.arange(n_sets)
            except Exception:  # noqa: BLE001
                order = np.arange(n_sets)
            jac_o = jac[np.ix_(order, order)]
            im = ax.imshow(jac_o, cmap=cmap_seq, vmin=0, vmax=max(float(jac_o.max()), 0.001), interpolation="nearest")
            ax.set_title(f"Hallmark set overlap (Jaccard, n={n_sets})")
            ax.set_xlabel("Hallmark set (clustered)"); ax.set_ylabel("Hallmark set (clustered)")
            ax.set_xticks([]); ax.set_yticks([])
            fig.colorbar(im, ax=ax, shrink=0.78, label="Jaccard")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_overlap_heatmap",
                title="Hallmark 集合重叠热图",
                caption=f"{n_sets} 个 Hallmark 集合两两 Jaccard 重叠系数热图（平均连接聚类排序）；最大非对角重叠={_fmt(np.max(jac - np.eye(n_sets)),3)}。",
                how_to="颜色越深表示两个 Hallmark 集合共享基因比例越高；用于识别重叠功能模块。",
                method="Jaccard 重叠矩阵 + 层次聚类热图",
                params={"n_sets": n_sets},
            )
            fig, ax = plt.subplots(figsize=(4.8, 4.4))
            ang = np.linspace(0, 2 * np.pi, n_sets, endpoint=False)
            pos_x, pos_y = np.cos(ang), np.sin(ang)
            edge_thr = max(0.12, float(np.quantile(jac[np.triu_indices(n_sets, 1)], 0.90)) if n_sets > 2 else 0.0)
            drawn = 0
            for _, row in edge_df.iterrows():
                if row["jaccard"] < edge_thr:
                    continue
                i, j = set_names.index(row["set_a"]), set_names.index(row["set_b"])
                ax.plot([pos_x[i], pos_x[j]], [pos_y[i], pos_y[j]], color=theme_colors["muted"],
                        lw=0.4 + 2.0 * row["jaccard"], alpha=0.5)
                drawn += 1
            sizes = 20 + 3 * hallmark_df["n_genes"].fillna(0).to_numpy(dtype=float)
            ax.scatter(pos_x, pos_y, s=np.clip(sizes, 15, 160), c=[palette[0] if v >= 0 else palette[1] for v in hallmark_df["mean_diff"].fillna(0)], alpha=0.85, linewidths=0)
            ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.25, 1.25)
            ax.set_title(f"Pathway overlap network (edges={drawn})")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_overlap_network",
                title="Hallmark 集合重叠网络",
                caption=f"{n_sets} 个 Hallmark 集合为节点，按 Jaccard≥{_fmt(edge_thr,3)} 连边（{drawn} 条边）；节点大小≈基因数，颜色按 mean_diff 正负（红=正值，蓝=负值）。",
                how_to="节点布局在圆周上；边越粗表示基因重叠越高；紧密相连的节点构成功能重叠簇。",
                method="Jaccard 阈值网络图（圆周布局）",
                params={"n_nodes": n_sets, "n_edges": drawn, "edge_threshold": edge_thr},
            )

        # ORA hypergeometric enrichment of top up/down genes in Hallmark sets
        n_top_ora = max(20, min(250, int(round(0.05 * n_both))))
        ora_tables: dict[str, pd.DataFrame] = {}
        for col_name, vals in ((x_col, x_all), (y_col, y_all)):
            up_idx = np.argsort(-vals, kind="mergesort")[:n_top_ora]
            down_idx = np.argsort(vals, kind="mergesort")[:n_top_ora]
            up_syms = set(syms[up_idx])
            down_syms = set(syms[down_idx])
            rows_ora = []
            for set_id, set_genes in gmt_sets:
                idx = [sym_to_idx[g] for g in set_genes if g in sym_to_idx]
                n_set = len(idx)
                set_syms = set(syms[idx]) if idx else set()
                k_up = len(up_syms & set_syms)
                k_down = len(down_syms & set_syms)
                exp_up = n_top_ora * n_set / n_both if n_both else float("nan")
                exp_dn = exp_up
                p_up = float(hypergeom.sf(k_up - 1, n_both, n_set, n_top_ora)) if n_set > 0 else float("nan")
                p_dn = float(hypergeom.sf(k_down - 1, n_both, n_set, n_top_ora)) if n_set > 0 else float("nan")
                rows_ora.append({
                    "set_id": set_id, "n_set": n_set, "n_selected": n_top_ora,
                    "overlap_up": k_up, "expected_up": exp_up,
                    "fold_up": (k_up / n_top_ora) / (n_set / n_both) if n_set > 0 and n_top_ora > 0 else float("nan"),
                    "p_value_up": p_up,
                    "overlap_down": k_down, "expected_down": exp_dn,
                    "fold_down": (k_down / n_top_ora) / (n_set / n_both) if n_set > 0 and n_top_ora > 0 else float("nan"),
                    "p_value_down": p_dn,
                })
            ora = pd.DataFrame(rows_ora)
            ora["q_value_up"] = _bh(ora["p_value_up"].to_numpy(dtype=float))
            ora["q_value_down"] = _bh(ora["p_value_down"].to_numpy(dtype=float))
            ora_tables[col_name] = ora
            b.write_table(
                ora, LEVEL_ENRICH, f"pathway_ora_{_safe_token(col_name)}",
                title=f"通路超几何富集（{col_name}）",
                caption=f"按 {col_name} 取最高/最低各 {n_top_ora} 个基因（占 n={n_both} 的 {_pct(100*n_top_ora/max(n_both,1))}），对 {len(ora)} 个 Hallmark 集合做超几何检验并 BH 校正；up 显著(q<{alpha:g}) {int((ora['q_value_up']<alpha).sum())} 个，down 显著 {int((ora['q_value_down']<alpha).sum())} 个。",
            )
        with _plate() as plt:
            fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))
            for ax, col_name in zip(axes, (x_col, y_col)):
                ora = ora_tables[col_name].assign(neglog=-np.log10(
                    np.minimum(ora_tables[col_name]["p_value_up"].fillna(1.0), ora_tables[col_name]["p_value_down"].fillna(1.0)).clip(1e-300, 1.0)))
                top = ora.sort_values(["neglog", "set_id"], ascending=[False, True], kind="mergesort").head(12).iloc[::-1]
                ax.barh(np.arange(len(top)), top["neglog"], color=palette[0] if col_name == x_col else palette[1])
                ax.set_yticks(np.arange(len(top)))
                ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:24] for s in top["set_id"]], fontsize=5.5)
                ax.set_xlabel("-log10 p (min up/down)")
                ax.set_title(f"ORA top sets: {col_name}", fontsize=8.5)
            fig.tight_layout()
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_ora_bar",
                title="Hallmark 超几何富集 Top 集合",
                caption=f"每列最高/最低各 {n_top_ora} 个基因的超几何富集；左 {x_col}、右 {y_col} 各显示 -log10 p 前 12 个 Hallmark 集合。",
                how_to="横轴为富集显著性 -log10 p（越大越显著），纵轴为 Hallmark 集合；两面板分别对应两列评分。",
                method="超几何检验（phyper 等价）+ BH q",
                params={"n_top_genes": n_top_ora, "n_both": n_both},
            )
            fig, ax = plt.subplots(figsize=(3.8, 3.2))
            ox, oy = ora_tables[x_col].set_index("set_id"), ora_tables[y_col].set_index("set_id")
            common_idx = [s for s in set_names if s in ox.index and s in oy.index]
            nx = -np.log10(ox.loc[common_idx, "p_value_up"].fillna(1.0).clip(1e-300, 1.0))
            ny = -np.log10(oy.loc[common_idx, "p_value_up"].fillna(1.0).clip(1e-300, 1.0))
            ax.scatter(nx, ny, s=16, color=palette[2], alpha=0.75, linewidths=0)
            top_ora = sorted(common_idx, key=lambda s: -(nx[s] + ny[s]))[:5]
            for s in top_ora:
                ax.annotate(str(s).replace("HALLMARK_", "")[:18], (nx[s], ny[s]), fontsize=5.5)
            ax.set_xlabel(f"-log10 p ({x_col} top-up)"); ax.set_ylabel(f"-log10 p ({y_col} top-up)")
            ax.set_title("ORA enrichment concordance")
            b.save_figure(
                fig, LEVEL_ENRICH, "pathway_ora_scatter",
                title="两列超几何富集一致性散点",
                caption=f"两列各自 top {n_top_ora} 上调基因的 Hallmark 富集 -log10 p 散点（{len(common_idx)} 个集合）；两列富集 Spearman rho={_fmt(_spearman(nx, ny),4)}。",
                how_to="每个点为一个 Hallmark 集合；越靠右上说明该集合在两列中均显著富集。",
                method="超几何富集 -log10 p 散点",
                params={"n_sets": len(common_idx), "n_top_genes": n_top_ora},
            )
        pathway_metrics = {
            "n_sets": len(hallmark_df),
            "set_spearman": set_pearson,
            "set_kendall": set_kendall,
            "n_direction_concordant_sets": int(hallmark_df["direction_concordant"].sum()),
            "n_diff_q_significant": int(diff_df["significant_q05"].sum()),
            "n_frontend_sets?": None,
        }
        pathway_metrics.pop("n_frontend_sets?", None)
    else:
        not_applicable.append("Hallmark pathway layers (GMT missing)")
        for name in ("differential_pathways", "pathway_rank_shifts", "top_bottom_pathways",
                     "pathway_overlap_matrix", "pathway_overlap_edges"):
            b.write_table(
                _status_table("NOT_APPLICABLE", "Hallmark GMT not available"),
                LEVEL_ENRICH, name, title=f"{name}（不可用）",
                caption="未找到 Hallmark GMT，无法计算通路层级指标。",
            )

    # ---- gene-level modules (pathway co-membership + two-column values)
    module_metrics: dict[str, Any] = {}
    if len(gmt_sets) >= 2 and n_both >= 10:
        try:
            from sklearn.cluster import KMeans
            from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

            abs_sum = abs_x + abs_y
            order_sel = np.lexsort((syms, -abs_sum))[: min(1500, n_both)]
            sel_x = x_all[order_sel]; sel_y = y_all[order_sel]; sel_syms = syms[order_sel]
            sel_z = np.column_stack([
                (sel_x - sel_x.mean()) / (sel_x.std() or 1.0),
                (sel_y - sel_y.mean()) / (sel_y.std() or 1.0),
            ])
            sel_membership = np.zeros((len(order_sel), len(gmt_sets)), dtype=float)
            for j, (_, set_genes) in enumerate(gmt_sets):
                for i_sel, g in enumerate(sel_syms):
                    if g in set_genes:
                        sel_membership[i_sel, j] = 1.0
            if sel_membership.sum() > 0:
                m_centered = sel_membership - sel_membership.mean(axis=0, keepdims=True)
                u_m, s_m, _ = np.linalg.svd(m_centered, full_matrices=False)
                k_svd = min(10, u_m.shape[1])
                comp = u_m[:, :k_svd] * s_m[:k_svd]
            else:
                comp = np.zeros((len(order_sel), 0))
            k_mod = int(min(6, max(2, round(math.sqrt(len(order_sel)) / 3.0))))
            feat_mod = np.column_stack([sel_z * 1.5, comp * 0.5]) if comp.size else sel_z * 1.5
            if len(order_sel) < k_mod:
                k_mod = max(1, len(order_sel))
            labels_mod = KMeans(n_clusters=k_mod, n_init=10, random_state=int(seed)).fit_predict(feat_mod)
            uniq = list(dict.fromkeys(labels_mod.tolist()))
            reorder = sorted(uniq, key=lambda c: (-int(np.sum(labels_mod == c)), int(c)))
            remap = {old: new for new, old in enumerate(reorder)}
            mod_names = np.array([f"M{remap[c] + 1}" for c in labels_mod])
            mod_names_unique = [f"M{i + 1}" for i in range(len(reorder))]
            mem_df = pd.DataFrame({
                "sym": sel_syms, "module": mod_names, x_col: sel_x, y_col: sel_y,
                "direction_concordant": np.sign(sel_x) == np.sign(sel_y),
                "abs_sum": abs_sum[order_sel],
            }).sort_values(["module", "abs_sum", "sym"], ascending=[True, False, True], kind="mergesort")
            b.write_table(
                mem_df, LEVEL_DIFF, "gene_module_membership",
                title="基因模块归属表",
                caption=f"按 |{x_col}|+|{y_col}| 取前 {len(mem_df)} 个基因，用两列标准化值与 Hallmark 成员矩阵 SVD 特征做 KMeans（k={k_mod}）得到基因模块；用于基因级 WGCNA 类比。",
            )
            summary_rows, pathway_rows, assoc_rows = [], [], []
            for mod in mod_names_unique:
                sub = mem_df[mem_df["module"] == mod]
                sub_syms = set(sub["sym"])
                mx, my = float(sub[x_col].mean()), float(sub[y_col].mean())
                prop = float(sub["direction_concordant"].mean())
                top_genes_mod = sub.sort_values(["abs_sum", "sym"], ascending=[False, True], kind="mergesort").head(5)
                hub_genes = ",".join(top_genes_mod["sym"].tolist())
                pw_list = []
                for set_id, set_genes in gmt_sets:
                    overlap = len(sub_syms & set_genes)
                    if overlap == 0:
                        continue
                    set_size = len(set_genes)
                    expected = len(sub_syms) * set_size / n_both
                    p_pw = float(hypergeom.sf(overlap - 1, n_both, set_size, len(sub_syms)))
                    fold = overlap / expected if expected > 0 else float("nan")
                    pw_list.append({"module": mod, "set_id": set_id, "overlap_genes": overlap,
                                    "module_size": len(sub_syms), "set_size": set_size,
                                    "fold_enrichment": fold, "p_value": p_pw,
                                    "frac_of_module": overlap / len(sub_syms)})
                pw_list = sorted(pw_list, key=lambda r: (r["p_value"], -r["overlap_genes"], r["set_id"]))[:8]
                if pw_list:
                    pvs = _bh([r["p_value"] for r in pw_list])
                    for r, qv in zip(pw_list, pvs):
                        r["q_value"] = float(qv)
                pathway_rows.extend(pw_list)
                summary_rows.append({
                    "module": mod, "n_genes": int(len(sub)), "mean_x": mx, "mean_y": my,
                    "mean_diff": my - mx, "prop_direction_concordant": prop,
                    "top_pathways": ",".join(r["set_id"] for r in pw_list[:3]),
                    "hub_genes": hub_genes,
                })
                for col_name, vals_m in ((x_col, sub[x_col]), (y_col, sub[y_col])):
                    t_stat, p_val = stats.ttest_1samp(vals_m.to_numpy(dtype=float), 0.0) if len(vals_m) > 1 and vals_m.std() > 0 else (float("nan"), float("nan"))
                    assoc_rows.append({"module": mod, "column": col_name, "n_genes": int(len(sub)),
                                       "mean": float(vals_m.mean()), "sd": float(vals_m.std(ddof=1)) if len(vals_m) > 1 else float("nan"),
                                       "t_stat": float(t_stat), "p_value": float(p_val)})
            summary_df = pd.DataFrame(summary_rows)
            b.write_table(
                summary_df, LEVEL_DIFF, "gene_module_summary",
                title="基因模块汇总与列关联",
                caption=f"{k_mod} 个基因模块的基因数、两列均值/均值差、方向一致比例、top 通路与 hub 基因；模块均值 |mean_x| 最大为 {_fmt(summary_df['mean_x'].abs().max(),4)}。",
            )
            pw_df = pd.DataFrame(pathway_rows) if pathway_rows else _status_table("NOT_APPLICABLE", "no pathway overlap for modules")
            b.write_table(
                pw_df, LEVEL_DIFF, "gene_module_pathways",
                title="基因模块 Hallmark 富集",
                caption=f"每个基因模块在 Hallmark 集合中的重叠与超几何富集（每模块最多 8 条）；共 {len(pw_df)} 行。",
            )
            assoc_df = pd.DataFrame(assoc_rows)
            b.write_table(
                assoc_df, LEVEL_DIFF, "module_column_association",
                title="模块-列关联表",
                caption=f"{k_mod} 个模块 × 2 列（{x_col}, {y_col}）的均值、标准差与单样本 t 检验；n={n_both} 基因。",
            )
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                for i_m, mod in enumerate(mod_names_unique):
                    sub = mem_df[mem_df["module"] == mod]
                    ax.scatter(sub[x_col], sub[y_col], s=8, alpha=0.6, color=palette[i_m % len(palette)], label=mod, linewidths=0, rasterized=True)
                ax.set_xlabel(x_col); ax.set_ylabel(y_col); ax.set_title(f"Gene modules (k={k_mod})")
                _safe_legend(ax, loc="upper left", fontsize=6, ncol=2)
                b.save_figure(
                    fig, LEVEL_DIFF, "gene_module_scatter",
                    title="基因模块两列散点",
                    caption=f"前 {len(mem_df)} 个基因按两列标准化值与 Hallmark 成员 SVD 特征聚类为 {k_mod} 个模块（WGCNA 类比，无样本级共表达矩阵）；点按模块着色。",
                    how_to="横/纵轴为两列基因评分，颜色为模块；同模块基因在两列空间中聚集。",
                    method="KMeans 基因模块（两列值 + 通路成员 SVD 特征）",
                    params={"k": k_mod, "n_genes": int(len(mem_df))},
                )
                fig, ax = plt.subplots(figsize=(4.2, 3.0))
                mat = summary_df[["mean_x", "mean_y"]].to_numpy(dtype=float)
                im = ax.imshow(mat, aspect="auto", cmap=cmap_div, vmin=-max(np.abs(mat).max(), 1e-9), vmax=max(np.abs(mat).max(), 1e-9), interpolation="nearest")
                ax.set_yticks(range(len(summary_df))); ax.set_yticklabels(summary_df["module"], fontsize=8)
                ax.set_xticks([0, 1]); ax.set_xticklabels([x_col, y_col], fontsize=8)
                for i_r in range(mat.shape[0]):
                    for j_c in range(mat.shape[1]):
                        ax.text(j_c, i_r, _fmt(mat[i_r, j_c], 3), ha="center", va="center", fontsize=6.5)
                ax.set_title("Module x column mean")
                fig.colorbar(im, ax=ax, shrink=0.75, label="Mean score")
                b.save_figure(
                    fig, LEVEL_DIFF, "module_column_heatmap",
                    title="基因模块-列均值热图",
                    caption=f"{k_mod} 个基因模块在两列上的平均评分热图，格内数字为均值；最大 |mean|={_fmt(np.abs(mat).max(),4)}。",
                    how_to="行=基因模块，列=两列评分；红/蓝表示相对 0 的正/负均值。",
                    method="模块均值热图",
                    params={"k": k_mod},
                )
                fig, ax = plt.subplots(figsize=(4.8, 3.2))
                hub_parts = [
                    mem_df[mem_df["module"] == m].sort_values(
                        ["abs_sum", "sym"], ascending=[False, True], kind="mergesort"
                    ).head(3)
                    for m in mod_names_unique
                ]
                hubs = pd.concat(hub_parts, ignore_index=True) if hub_parts else mem_df.head(0)
                ax.barh(np.arange(len(hubs)), hubs["abs_sum"], color=[palette[int(str(m)[1:]) % len(palette) if str(m)[1:].isdigit() else 0] for m in hubs["module"]])
                ax.set_yticks(np.arange(len(hubs))); ax.set_yticklabels(hubs["sym"], fontsize=6)
                ax.invert_yaxis(); ax.set_xlabel(f"|{x_col}| + |{y_col}|")
                ax.set_title("Hub genes per module")
                b.save_figure(
                    fig, LEVEL_DIFF, "gene_module_hub_bar",
                    title="基因模块 hub 基因条形图",
                    caption=f"{k_mod} 个模块各取 |{x_col}|+|{y_col}| 前 3 个 hub 基因（共 {len(hubs)} 个）展示；用于模块核心基因解读。",
                    how_to="纵轴为 hub 基因，横轴为两列评分绝对和；颜色区分类别模块。",
                    method="模块内 hub 基因排序条形图",
                    params={"k": k_mod, "n_hub": int(len(hubs))},
                )
            module_metrics = {"n_modules": k_mod, "n_selected_genes": int(len(mem_df)),
                              "max_abs_module_mean": float(np.abs(mem_df[[x_col, y_col]].to_numpy()).max())}
        except Exception as exc:  # noqa: BLE001
            warnings_list.append(f"gene modules skipped: {exc}")
            if not b.has_table(LEVEL_DIFF, "gene_module_summary"):
                b.write_table(_status_table("NOT_APPLICABLE", f"module clustering failed: {exc}"),
                              LEVEL_DIFF, "gene_module_summary", title="基因模块（不可用）",
                              caption="基因模块聚类未完成，详见 summary warnings。")
    else:
        not_applicable.append("gene-level co-membership modules (too few genes or gene sets)")
        b.write_table(_status_table("NOT_APPLICABLE", "need >=10 genes and >=2 gene sets"),
                      LEVEL_DIFF, "gene_module_summary", title="基因模块（不可用）",
                      caption="基因数或 Hallmark 集合数不足，未构建基因模块。")

    # ---- gene-level consistency clustering analogue (two independent 1D partitionings)
    if n_both >= 8:
        try:
            from sklearn.cluster import KMeans
            from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

            k_cl = 4
            x_cl = KMeans(n_clusters=k_cl, n_init=10, random_state=int(seed)).fit_predict(
                ((x_all - x_all.mean()) / (x_all.std() or 1.0)).reshape(-1, 1))
            y_cl = KMeans(n_clusters=k_cl, n_init=10, random_state=int(seed)).fit_predict(
                ((y_all - y_all.mean()) / (y_all.std() or 1.0)).reshape(-1, 1))
            ari_val = float(adjusted_rand_score(x_cl, y_cl))
            nmi_val = float(normalized_mutual_info_score(x_cl, y_cl))
            clousel = pd.DataFrame({"metric": ["n_genes", "k", "ari_x_vs_y", "nmi_x_vs_y"],
                                    "value": [n_both, k_cl, ari_val, nmi_val]})
            b.write_table(
                clousel, LEVEL_DIFF, "gene_consistency_clustering",
                title="基因级一致性聚类类比（ARI/NMI）",
                caption=f"对 {n_both} 个基因分别仅用 {x_col} 与仅用 {y_col} 做 {k_cl} 类 KMeans 划分，两划分 ARI={_fmt(ari_val,4)}、NMI={_fmt(nmi_val,4)}；作为基因级共识聚类类比（真实样本级共识聚类需样本矩阵）。",
            )
            tab = np.zeros((k_cl, k_cl), dtype=int)
            for a, b_ in zip(x_cl, y_cl):
                tab[int(a), int(b_)] += 1
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(3.4, 3.0))
                im = ax.imshow(tab, cmap=cmap_seq, interpolation="nearest")
                for i in range(k_cl):
                    for j in range(k_cl):
                        ax.text(j, i, str(tab[i, j]), ha="center", va="center", fontsize=7)
                ax.set_xlabel(f"Cluster by {y_col}"); ax.set_ylabel(f"Cluster by {x_col}")
                ax.set_title(f"Partition cross-tab (ARI={_fmt(ari_val,2)})")
                fig.colorbar(im, ax=ax, shrink=0.75, label="Gene count")
                b.save_figure(
                    fig, LEVEL_DIFF, "gene_consistency_clustering",
                    title="基因级两列划分交叉表",
                    caption=f"仅用 {x_col} 与仅用 {y_col} 的 {k_cl} 类 KMeans 划分列联表；ARI={_fmt(ari_val,4)}，NMI={_fmt(nmi_val,4)}（n={n_both}）。",
                    how_to="行/列分别为两列独立聚类结果，格内数字为基因数；对角线集中说明两列一致性强。",
                    method="1D KMeans（k=4）交叉列联表 + ARI/NMI",
                    params={"n": n_both, "k": k_cl, "ari": ari_val, "nmi": nmi_val},
                )
        except Exception as exc:  # noqa: BLE001
            warnings_list.append(f"consistency clustering skipped: {exc}")
    else:
        b.write_table(_status_table("NOT_APPLICABLE", "too few paired genes"),
                      LEVEL_DIFF, "gene_consistency_clustering", title="基因一致性聚类（不可用）",
                      caption="两列均有限基因过少，无法做一致性聚类类比。")

    # ---- ssGSEA / GSVA-style cross-omics layers
    gsva_metrics: dict[str, Any] = {}
    if gmt_sets and n_both >= 3:
        rx_pct = (rankdata(x_all, method="average") - 0.5) / n_both
        ry_pct = (rankdata(y_all, method="average") - 0.5) / n_both
        mx_all, my_all = float(np.mean(x_all)), float(np.mean(y_all))
        sx_all = float(np.std(x_all, ddof=1)) if n_both > 1 else 1.0
        sy_all = float(np.std(y_all, ddof=1)) if n_both > 1 else 1.0
        ss_rows = []
        for set_id, set_genes in gmt_sets:
            idx = [sym_to_idx[g] for g in set_genes if g in sym_to_idx]
            n_set = len(idx)
            if n_set:
                ssx, ssy = float(np.mean(rx_pct[idx])), float(np.mean(ry_pct[idx]))
                gx = (float(np.mean(x_all[idx])) - mx_all) / (sx_all or 1.0)
                gy = (float(np.mean(y_all[idx])) - my_all) / (sy_all or 1.0)
            else:
                ssx = ssy = gx = gy = float("nan")
            ss_rows.append({"set_id": set_id, "n_genes": n_set, "ssgsea_x": ssx, "ssgsea_y": ssy,
                            "delta_ssgsea": ssy - ssx, "gsva_x": gx, "gsva_y": gy, "delta_gsva": gy - gx})
        ss = pd.DataFrame(ss_rows)
        ss["rank_ssgsea_x"] = ss["ssgsea_x"].rank(ascending=False, method="average")
        ss["rank_ssgsea_y"] = ss["ssgsea_y"].rank(ascending=False, method="average")
        ss["rank_gsva_x"] = ss["gsva_x"].rank(ascending=False, method="average")
        ss["rank_gsva_y"] = ss["gsva_y"].rank(ascending=False, method="average")
        b.write_table(
            ss, LEVEL_ENRICH, "ssgsea_gsva_scores",
            title="跨组学 ssGSEA/GSVA 风格评分",
            caption=f"对 {len(ss)} 个 Hallmark 集合分别计算两列 rank 类型 ssGSEA 评分（平均百分位秩）与 GSVA 风格 z 评分（集合均值相对全局标准化）；两列 ssGSEA 评分 Spearman rho={_fmt(_spearman(ss['ssgsea_x'], ss['ssgsea_y']),4)}。",
        )
        conc_rows = []
        for metric_name, a_col, b_col_ in (("ssgsea", "ssgsea_x", "ssgsea_y"), ("gsva", "gsva_x", "gsva_y")):
            conc_rows.append({
                "score_type": metric_name, "pearson": _pearson(ss[a_col], ss[b_col_]),
                "spearman": _spearman(ss[a_col], ss[b_col_]),
                "n_sets": int(len(ss)),
                "n_direction_concordant": int((np.sign(ss[a_col]) == np.sign(ss[b_col_])).sum()),
                "mean_abs_delta": float(np.mean(np.abs(ss[a_col] - ss[b_col_]))),
            })
        conc_df = pd.DataFrame(conc_rows)
        b.write_table(
            conc_df, LEVEL_ENRICH, "ssgsea_gsva_concordance",
            title="ssGSEA/GSVA 跨层评分一致性",
            caption=f"两列 ssGSEA 评分 Pearson={_fmt(conc_df.iloc[0]['pearson'],4)}、Spearman={_fmt(conc_df.iloc[0]['spearman'],4)}；GSVA 评分 Spearman={_fmt(conc_df.iloc[1]['spearman'],4)}（n={len(ss)} 集合）。",
        )
        top_ss = ss.assign(abs_delta=ss["delta_ssgsea"].abs()).sort_values(
            ["abs_delta", "set_id"], ascending=[False, True], kind="mergesort").head(min(15, len(ss)))
        b.write_table(
            top_ss, LEVEL_ENRICH, "ssgsea_top_sets",
            title="ssGSEA 差异 Top 集合",
            caption=f"按 |delta_ssgsea| 排序前 {len(top_ss)} 个 Hallmark 集合；最大 |delta|={_fmt(top_ss['delta_ssgsea'].abs().max(),4)}。",
        )
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(3.8, 3.2))
            ax.scatter(ss["ssgsea_x"], ss["ssgsea_y"], s=16, color=palette[0], alpha=0.75, linewidths=0)
            for _, row in top_ss.head(5).iterrows():
                ax.annotate(str(row["set_id"]).replace("HALLMARK_", "")[:18], (row["ssgsea_x"], row["ssgsea_y"]), fontsize=5.5)
            ax.set_xlabel(f"ssGSEA score ({x_col})"); ax.set_ylabel(f"ssGSEA score ({y_col})")
            ax.set_title(f"ssGSEA cross-layer (rho={_fmt(_spearman(ss['ssgsea_x'], ss['ssgsea_y']),2)})")
            b.save_figure(
                fig, LEVEL_ENRICH, "ssgsea_scatter",
                title="两列 ssGSEA 通路活性散点",
                caption=f"{len(ss)} 个 Hallmark 集合的两列 rank ssGSEA 评分散点；Spearman rho={_fmt(_spearman(ss['ssgsea_x'], ss['ssgsea_y']),4)}，Pearson r={_fmt(_pearson(ss['ssgsea_x'], ss['ssgsea_y']),4)}。",
                how_to="每个点为 Hallmark 集合；横/纵轴分别为两列 ssGSEA 评分，越贴近对角说明通路活性趋势一致。",
                method="rank 百分位 ssGSEA 评分 + 散点",
                params={"n_sets": len(ss)},
            )
            fig, ax = plt.subplots(figsize=(4.4, 5.0))
            hm_ss = top_ss if len(top_ss) <= 25 else top_ss.head(25)
            mat_ss = hm_ss[["ssgsea_x", "ssgsea_y"]].to_numpy(dtype=float)
            im = ax.imshow(mat_ss, aspect="auto", cmap=cmap_seq, interpolation="nearest")
            ax.set_yticks(range(len(hm_ss)))
            ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:32] for s in hm_ss["set_id"]], fontsize=6)
            ax.set_xticks([0, 1]); ax.set_xticklabels([x_col, y_col], fontsize=8)
            ax.set_title("ssGSEA scores (top delta sets)")
            fig.colorbar(im, ax=ax, shrink=0.75, label="ssGSEA score")
            b.save_figure(
                fig, LEVEL_ENRICH, "ssgsea_heatmap",
                title="ssGSEA 差异集合评分热图",
                caption=f"按 |delta_ssgsea| 取前 {len(hm_ss)} 个 Hallmark 集合的两列 ssGSEA 评分热图；最大 |delta|={_fmt(top_ss['delta_ssgsea'].abs().max(),4)}。",
                how_to="行=Hallmark 集合，列=两列组学层；颜色越深表示该集合平均排名越高（活性越强）。",
                method="rank ssGSEA 评分热图",
                params={"n_sets": len(ss), "n_shown": len(hm_ss)},
            )
            fig, ax = plt.subplots(figsize=(4.4, 3.4))
            bar_ss = top_ss.head(15).iloc[::-1]
            colors_ss = [palette[0] if v >= 0 else palette[1] for v in bar_ss["delta_ssgsea"]]
            ax.barh(np.arange(len(bar_ss)), bar_ss["delta_ssgsea"], color=colors_ss)
            ax.set_yticks(np.arange(len(bar_ss)))
            ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:28] for s in bar_ss["set_id"]], fontsize=6)
            ax.axvline(0, color=theme_colors["muted"], lw=0.7)
            ax.set_xlabel(f"delta ssGSEA ({y_col} - {x_col})")
            ax.set_title("Top ssGSEA differences")
            b.save_figure(
                fig, LEVEL_ENRICH, "ssgsea_bar",
                title="ssGSEA 跨层差异条形图",
                caption=f"按 |delta_ssgsea| 前 {len(bar_ss)} 个集合的评分差（第二列减第一列）；正值表示 {y_col} 层通路活性更高。",
                how_to="横轴为两列 ssGSEA 评分差，纵轴为 Hallmark 集合；颜色区分正负方向。",
                method="评分差横向条形图",
                params={"n_sets_shown": len(bar_ss)},
            )
            fig, ax = plt.subplots(figsize=(3.8, 3.2))
            ax.scatter(ss["gsva_x"], ss["gsva_y"], s=16, color=palette[3], alpha=0.75, linewidths=0)
            ax.set_xlabel(f"GSVA-style z ({x_col})"); ax.set_ylabel(f"GSVA-style z ({y_col})")
            ax.set_title(f"GSVA cross-layer (rho={_fmt(_spearman(ss['gsva_x'], ss['gsva_y']),2)})")
            b.save_figure(
                fig, LEVEL_ENRICH, "gsva_scatter",
                title="两列 GSVA 风格评分散点",
                caption=f"{len(ss)} 个 Hallmark 集合的两列 GSVA 风格 z 评分散点；Spearman rho={_fmt(_spearman(ss['gsva_x'], ss['gsva_y']),4)}，Pearson r={_fmt(_pearson(ss['gsva_x'], ss['gsva_y']),4)}。",
                how_to="每个点为 Hallmark 集合的集合均值相对全局标准化评分；贴近对角表示两列通路活性一致。",
                method="集合均值 z 标准化（GSVA 风格）+ 散点",
                params={"n_sets": len(ss)},
            )
        gsva_metrics = {
            "n_sets": int(len(ss)),
            "pearson_ssgsea": float(conc_df.iloc[0]["pearson"]),
            "spearman_ssgsea": float(conc_df.iloc[0]["spearman"]),
            "spearman_gsva": float(conc_df.iloc[1]["spearman"]),
        }
    else:
        not_applicable.append("ssGSEA/GSVA cross-layer scores (missing GMT or too few genes)")
        b.write_table(_status_table("NOT_APPLICABLE", "Hallmark GMT or paired genes unavailable"),
                      LEVEL_ENRICH, "ssgsea_gsva_scores", title="ssGSEA/GSVA 评分（不可用）",
                      caption="缺少 Hallmark 集合或成对基因不足，未计算 ssGSEA/GSVA 评分。")

    # ---- honest status table for sample-level-only methods
    method_status = pd.DataFrame([
        {"method": "CCA (canonical correlation)", "requires": "sample-level multi-omics matrices",
         "status": "requires_sample_level",
         "gene_level_analogue": f"两列 1D 典型相关等价于 |Pearson r|={_fmt(abs(pearson),4)}；bivariate OLS 斜率={_fmt(slope,4)}",
         "note": "公开输入只有基因级两列效应量，无样本维；样本级模式完整实现 CCA。"},
        {"method": "WGCNA multi-omics co-expression", "requires": "sample-level matrices for gene-gene correlation",
         "status": "requires_sample_level",
         "gene_level_analogue": "基于两列值与 Hallmark 成员矩阵的基因模块与模块-列关联（见 gene_module_summary）",
         "note": "基因级无样本，无法计算基因间跨样本相关；仅做成员/效应模块类比。"},
        {"method": "MOFA2 factor decomposition", "requires": "sample-level multi-omics views",
         "status": "requires_sample_level", "gene_level_analogue": "无样本维，未计算潜因子",
         "note": "样本级模式用 SVD 块缩放因子分解并做 R base 对照。"},
        {"method": "mixOmics DIABLO discrimination", "requires": "sample-level views + sample labels",
         "status": "requires_sample_level", "gene_level_analogue": "两列方向一致/不一致与 top 基因交集（见 top_gene_overlap）",
         "note": "无样本与分组标签，无法做判别建模。"},
        {"method": "Consensus clustering / molecular typing", "requires": "sample-level multi-view matrices",
         "status": "requires_sample_level", "gene_level_analogue": "仅用两列分别做 KMeans 的划分一致性 ARI/NMI（见 gene_consistency_clustering）",
         "note": "为基因级一致性聚类类比，不等同样本级共识聚类。"},
        {"method": "Transcript-metabolite / protein / microbiome associations", "requires": "sample-level matrices for each view",
         "status": "requires_sample_level", "gene_level_analogue": "R RNA-seq 与 array 两列基因级一致性（见 consistency_metrics）",
         "note": "公开输入没有代谢/蛋白/微生物视图。"},
        {"method": "Differential gene-metabolite interaction network", "requires": "sample-level gene + metabolite views + labels",
         "status": "requires_sample_level", "gene_level_analogue": "两列一致/不一致基因与 Hallmark 模块（见 top_concordant_genes）",
         "note": "无样本级代谢矩阵与样本分组，无法构建差异互作网络。"},
        {"method": "Common pathway mapping", "requires": "gene/metabolite pathway annotations or gene sets per view",
         "status": "partially_available",
         "gene_level_analogue": "Hallmark 50 集合逐集合一致性 + 超几何富集（见 pathway_ora_*）",
         "note": "两列均映射到 Hallmark；无代谢物通路注释。"},
    ])
    b.write_table(
        method_status, LEVEL_DIFF, "sample_level_methods_status",
        title="样本级方法适用性与基因级类比",
        caption="公开输入为两列基因级评分（无样本矩阵），样本级 CCA/WGCNA/MOFA2/DIABLO/共识聚类等在该模式下诚实标注为需要样本级输入，并列出已执行的基因级可做类比。",
    )

    # ---- independent R base reference
    ref_summary: dict[str, Any] = {"status": "skipped", "reason": "", "max_abs_diffs": {}}
    ref_dir_rel = f"{REF_DIR_DEFAULT}/gene"
    ref_dir_pkg = package / REF_DIR_DEFAULT / "gene"
    if gmt_path is not None:
        with tempfile.TemporaryDirectory(prefix="multiomics_ref_gene_") as tmp:
            tmp_dir = Path(tmp)
            rr = _run_r(["--mode", "gene", "--scores", str(scores_path), "--gmt", str(gmt_path),
                         "--out-dir", str(tmp_dir), "--alpha", str(alpha)], timeout=12.0)
            ref_summary["status"] = rr["status"]
            ref_summary["reason"] = rr["reason"]
            if rr["status"] == "ok":
                ref_dir_pkg.mkdir(parents=True, exist_ok=True)
                for fname in ("ref_gene_summary.tsv", "ref_hallmark.tsv", "ref_ssgsea.tsv",
                              "ref_ora_x.tsv", "ref_ora_y.tsv", "ref_status.tsv"):
                    src = tmp_dir / fname
                    if src.is_file():
                        shutil.copyfile(src, ref_dir_pkg / fname)
                comp_rows = []
                def _add_metric(name: str, py_val: float, ref_val: float, n_compared: int = 1) -> None:
                    py_v = float(py_val) if py_val is not None else float("nan")
                    rf_v = float(ref_val) if ref_val is not None else float("nan")
                    diff = abs(py_v - rf_v) if np.isfinite(py_v) and np.isfinite(rf_v) else float("nan")
                    comp_rows.append({"metric": name, "python": py_v, "reference": rf_v,
                                      "abs_diff": diff, "n_compared": int(n_compared), "status": "ok"})
                try:
                    rs = pd.read_csv(tmp_dir / "ref_gene_summary.tsv", sep="\t")
                    rmap = dict(zip(rs["metric"].astype(str), pd.to_numeric(rs["value"], errors="coerce")))
                    _add_metric("gene_pearson", pearson, rmap.get("gene_pearson", float("nan")))
                    _add_metric("gene_spearman", spearman, rmap.get("gene_spearman", float("nan")))
                    _add_metric("gene_ccc", ccc, rmap.get("gene_ccc", float("nan")))
                    _add_metric("ols_slope", slope, rmap.get("ols_slope", float("nan")))
                    _add_metric("ols_intercept", intercept, rmap.get("ols_intercept", float("nan")))
                    _add_metric("set_spearman", set_pearson, rmap.get("set_spearman", float("nan")))
                    if pathway_ok:
                        rh = pd.read_csv(tmp_dir / "ref_hallmark.tsv", sep="\t")
                        m = hallmark_df.merge(rh, on="set_id", suffixes=("_py", "_ref"), how="inner")
                        if len(m):
                            _add_metric("hallmark_mean_x_max_abs_diff",
                                        float(np.nanmax(np.abs(m["mean_x_py"] - m["mean_x_ref"]))), 0.0, len(m))
                            _add_metric("hallmark_mean_y_max_abs_diff",
                                        float(np.nanmax(np.abs(m["mean_y_py"] - m["mean_y_ref"]))), 0.0, len(m))
                            _add_metric("hallmark_mean_diff_max_abs_diff",
                                        float(np.nanmax(np.abs(m["mean_diff_py"] - m["mean_diff_ref"]))), 0.0, len(m))
                            _add_metric("hallmark_pearson_max_abs_diff",
                                        float(np.nanmax(np.abs(m["pearson_r_py"] - m["pearson_r_ref"]))), 0.0, len(m))
                            _add_metric("hallmark_spearman_max_abs_diff",
                                        float(np.nanmax(np.abs(m["spearman_rho_py"] - m["spearman_rho_ref"]))), 0.0, len(m))
                            nmis = int((m["n_genes_py"].astype(int) != m["n_genes_ref"].astype(int)).sum())
                            comp_rows.append({"metric": "hallmark_n_genes_mismatch", "python": nmis,
                                              "reference": 0, "abs_diff": float(nmis), "n_compared": len(m),
                                              "status": "ok" if nmis == 0 else "mismatch"})
                        rss = pd.read_csv(tmp_dir / "ref_ssgsea.tsv", sep="\t")
                        if gsva_metrics and len(rss):
                            mss = ss.merge(rss, on="set_id", suffixes=("_py", "_ref"), how="inner")
                            if len(mss):
                                for col_py, col_ref, label in (("ssgsea_x_py", "ssgsea_x_ref", "ssgsea_x"),
                                                               ("ssgsea_y_py", "ssgsea_y_ref", "ssgsea_y"),
                                                               ("gsva_x_py", "gsva_x_ref", "gsva_x"),
                                                               ("gsva_y_py", "gsva_y_ref", "gsva_y")):
                                    if col_py in mss.columns and col_ref in mss.columns:
                                        _add_metric(f"ssgsea_{label}_max_abs_diff",
                                                    float(np.nanmax(np.abs(mss[col_py] - mss[col_ref]))), 0.0, len(mss))
                        for col_name, key in ((x_col, "ref_ora_x.tsv"), (y_col, "ref_ora_y.tsv")):
                            rp = tmp_dir / key
                            if rp.is_file() and col_name in ora_tables:
                                ro = pd.read_csv(rp, sep="\t")
                                mo = ora_tables[col_name].merge(ro, on="set_id", suffixes=("_py", "_ref"), how="inner")
                                if len(mo):
                                    for stat in ("overlap_up", "overlap_down"):
                                        if f"{stat}_py" in mo.columns and f"{stat}_ref" in mo.columns:
                                            mism = int((mo[f"{stat}_py"].astype(int) != mo[f"{stat}_ref"].astype(int)).sum())
                                            comp_rows.append({"metric": f"ora_{_safe_token(col_name)}_{stat}_mismatch",
                                                              "python": mism, "reference": 0, "abs_diff": float(mism),
                                                              "n_compared": len(mo), "status": "ok" if mism == 0 else "mismatch"})
                                    for stat in ("p_value_up", "q_value_up", "p_value_down", "q_value_down"):
                                        if f"{stat}_py" in mo.columns and f"{stat}_ref" in mo.columns:
                                            _add_metric(f"ora_{_safe_token(col_name)}_{stat}_max_abs_diff",
                                                        float(np.nanmax(np.abs(mo[f"{stat}_py"] - mo[f"{stat}_ref"]))), 0.0, len(mo))
                    ref_summary["max_abs_diffs"] = {
                        r["metric"]: r["abs_diff"] for r in comp_rows if r["metric"].endswith("max_abs_diff")
                    }
                    comp_df = pd.DataFrame(comp_rows)
                    ref_summary["n_metrics"] = int(len(comp_df))
                except Exception as exc:  # noqa: BLE001
                    ref_summary["status"] = "parse_error"
                    ref_summary["reason"] = str(exc)[:200]
                    comp_df = pd.DataFrame([{"metric": "r_reference", "python": float("nan"),
                                             "reference": float("nan"), "abs_diff": float("nan"),
                                             "n_compared": 0, "status": "parse_error"}])
                if not comp_df.empty:
                    b.write_table(
                        comp_df, LEVEL_DIFF, "reference_gene_comparison",
                        title="独立 R base 参考对照（基因级）",
                        caption=f"与 scripts/references/multiomics_deep_ref.R（base R，无 Python 路径）逐项对照：共 {len(comp_df)} 项，最大绝对差={_fmt(float(np.nanmax(comp_df['abs_diff'])) if comp_df['abs_diff'].notna().any() else float('nan'),6)}，状态={ref_summary['status']}。",
                    )
        if ref_summary["status"] != "ok":
            b.write_table(
                pd.DataFrame([{"metric": "r_reference", "python": float("nan"), "reference": float("nan"),
                               "abs_diff": float("nan"), "n_compared": 0,
                               "status": f"{ref_summary['status']}: {ref_summary['reason']}"}]),
                LEVEL_DIFF, "reference_gene_comparison",
                title="独立 R base 参考对照（基因级）",
                caption=f"R 参考未完成（状态 {ref_summary['status']}）；本轮统计全部由确定性 Python 实现完成。",
            )
    else:
        ref_summary["status"] = "skipped_no_gmt"
        b.write_table(
            pd.DataFrame([{"metric": "r_reference", "python": float("nan"), "reference": float("nan"),
                           "abs_diff": float("nan"), "n_compared": 0, "status": "skipped_no_gmt"}]),
            LEVEL_DIFF, "reference_gene_comparison",
            title="独立 R base 参考对照（基因级）",
            caption="缺少 Hallmark GMT，R 参考资料对照跳过。",
        )

    # ---- summary + manifest
    counts = _count_outputs(package)
    summary: dict[str, Any] = {
        "schema": SCHEMA,
        "family": FAMILY,
        "mode": "gene_level_concordance",
        "status": "ok",
        "params": {"seed": int(seed), "alpha": float(alpha), "top_n": int(top_n)},
        "inputs": {
            "scores_file": info["file_name"], "scores_sha256": info["sha256"],
            "gmt_file": gmt_source, "x_col": x_col, "y_col": y_col,
        },
        "counts": {
            "n_rows_raw": info["n_rows_raw"], "n_missing_sym": info["n_missing_sym"],
            "n_genes": info["n_genes"], "n_both": n_both,
            "n_hallmark_sets": int(len(hallmark_df)) if pathway_ok else 0,
            "n_figures": len(b.figures), "n_tables": len(b.tables),
        },
        "key_metrics": {
            "pearson": pearson, "spearman": spearman, "kendall": kendall, "ccc": ccc,
            "ols_slope": slope, "ols_intercept": intercept, "ols_r2": r2,
            "mean_diff": mean_diff, "sd_diff": sd_diff, "rmse": rmse,
            "set_spearman": set_pearson, "set_kendall": set_kendall,
            "n_direction_concordant_sets": int(hallmark_df["direction_concordant"].sum()) if pathway_ok else 0,
            "pathway_metrics": pathway_metrics, "module_metrics": module_metrics,
            "gsva_metrics": gsva_metrics,
        },
        "reference": ref_summary,
        "not_applicable": not_applicable,
        "warnings": warnings_list,
        "limitations": [
            "公开输入只有基因级两列效应量（无样本级矩阵），无法执行样本级差异表达、样本级 CCA/DIABLO/MOFA2/共识聚类。",
            "基因集评分与 ssGSEA 风格评分为基因级汇总，不代表样本级病例对照检验。",
            "样本元数据与基因级评分无样本级对应，未做样本级关联。",
            "Hallmark 集合来自 MSigDB（CC BY 4.0），本包未新增受限许可资产。",
        ],
        "outputs": {"manifest": MANIFEST_REL, "summary_json": SUMMARY_JSON_REL,
                    "summary_md": SUMMARY_MD_REL, "reference_dir": ref_dir_rel,
                    "package_counts_after_run": counts},
    }
    summary = _jsonable(summary)
    _write_side_summary(package, summary)
    manifest = {"family": FAMILY, "mode": "gene_level_concordance",
                "figures": b.figures, "tables": b.tables, "summary": summary}
    _write_manifest(package, manifest)
    return manifest


# --------------------------------------------------------------------------- sample-level loading


def _read_delimited(path: Path) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix == ".csv":
        return pd.read_csv(path)
    if suffix in (".tsv", ".txt", ".tab"):
        return pd.read_csv(path, sep="\t")
    head = path.read_text(encoding="utf-8", errors="replace").splitlines()[:1]
    sep = "\t" if head and "\t" in head[0] else ","
    return pd.read_csv(path, sep=sep)


_SAMPLE_RE = re.compile(r"(?i)^(sample|smp|subj|subject|patient|pt|s|gsm|srr)[_-]?\d+$|^[A-Z]\d{1,2}$")
_GENE_LIKE_RE = re.compile(r"(?i)^(gene|geneid|ensg|g)\d+|^[A-Z0-9]{2,}[._-]\d+$")


def _ratio_sample_like(ids: list[str]) -> float:
    if not ids:
        return 0.0
    return float(sum(1 for x in ids if _SAMPLE_RE.match(str(x)))) / len(ids)


def _matrix_from_df(df: pd.DataFrame, name: str, label_samples: set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    work = df.copy()
    work.columns = [str(c) for c in work.columns]
    info: dict[str, Any] = {"view": name, "input_rows": int(work.shape[0]),
                            "input_cols": int(work.shape[1])}
    # define a sensible index when data came from a flat file (first column is an ID column)
    if work.columns.size >= 2:
        first = work.columns[0]
        others = list(work.columns[1:])
        if not pd.api.types.is_numeric_dtype(work[first]):
            numeric_ok = sum(
                1 for c in others if pd.to_numeric(work[c], errors="coerce").notna().mean() > 0.5
            )
            if numeric_ok >= max(1, int(math.ceil(0.5 * len(others)))):
                work = work.set_index(first)
    if work.index.name is None and work.columns.size and work.columns[0].lower() in ("sample", "samples", "sample_id"):
        work = work.set_index(work.columns[0])
    # coerce all values to numeric
    work = work.apply(lambda s: pd.to_numeric(s, errors="coerce"))
    work = work.dropna(axis=0, how="all").dropna(axis=1, how="all")
    idx_ids = [str(x) for x in work.index]
    col_ids = [str(x) for x in work.columns]
    if label_samples:
        idx_hit = len(set(idx_ids) & label_samples)
        col_hit = len(set(col_ids) & label_samples)
        if idx_hit > col_hit and idx_hit > 0:
            orient = "sample_by_feature"
        elif col_hit > idx_hit and col_hit > 0:
            orient = "feature_by_sample"
        elif _ratio_sample_like(col_ids) > _ratio_sample_like(idx_ids) + 0.15:
            orient = "feature_by_sample"
        elif _ratio_sample_like(idx_ids) > _ratio_sample_like(col_ids) + 0.15:
            orient = "sample_by_feature"
        else:
            orient = "feature_by_sample" if work.shape[0] >= work.shape[1] else "sample_by_feature"
    else:
        r_idx, r_col = _ratio_sample_like(idx_ids), _ratio_sample_like(col_ids)
        if r_col > r_idx + 0.15:
            orient = "feature_by_sample"
        elif r_idx > r_col + 0.15:
            orient = "sample_by_feature"
        else:
            orient = "feature_by_sample" if work.shape[0] >= work.shape[1] else "sample_by_feature"
    if orient == "sample_by_feature":
        work = work.T
        info["orientation_detected"] = "sample_x_feature"
    else:
        info["orientation_detected"] = "feature_x_sample"
    work.index = [str(x) for x in work.index]
    work.columns = [str(x) for x in work.columns]
    if work.index.duplicated().any():
        info["duplicate_features_dropped"] = int(work.index.duplicated().sum())
        work = work.loc[~work.index.duplicated()]
    if work.columns.duplicated().any():
        info["duplicate_samples_dropped"] = int(work.columns.duplicated().sum())
        work = work.loc[:, ~work.columns.duplicated()]
    info["n_features"] = int(work.shape[0])
    info["n_samples"] = int(work.shape[1])
    return work, info


def _load_matrix(obj: Any, name: str, label_samples: set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    if isinstance(obj, pd.DataFrame):
        info_src = {"source": "dataframe"}
        df = obj.copy()
    else:
        path = Path(obj)
        df = _read_delimited(path)
        info_src = {"source": "file", "file_name": path.name,
                    "sha256": _sha256(path) if path.is_file() else None,
                    "size_bytes": int(path.stat().st_size) if path.is_file() else None}
    work, info = _matrix_from_df(df, name, label_samples)
    info.update(info_src)
    return work, info


def _load_labels(labels: Any) -> dict[str, Any] | None:
    if labels is None:
        return None
    if isinstance(labels, pd.DataFrame):
        df = labels.copy()
        source = {"source": "dataframe"}
    else:
        path = Path(labels)
        if not path.is_file():
            return None
        df = _read_delimited(path)
        source = {"source": "file", "file_name": path.name,
                  "sha256": _sha256(path), "size_bytes": int(path.stat().st_size)}
    work = df.copy()
    work.columns = [str(c) for c in work.columns]
    cand_names = ("sample", "sample_id", "samples", "id", "subject", "patient")
    if isinstance(work.index, pd.RangeIndex):
        cand = [c for c in work.columns if c.lower() in cand_names]
        if cand:
            work = work.set_index(cand[0])
        elif work.columns.size >= 1 and not pd.api.types.is_numeric_dtype(work[work.columns[0]]):
            work = work.set_index(work.columns[0])
    work.index = [str(x) for x in work.index]
    if work.index.duplicated().any():
        work = work.loc[~work.index.duplicated()]
    group_candidates = ("group", "condition", "label", "class", "phenotype", "treatment", "status", "type", "group_id")
    group_col = None
    for cand in group_candidates:
        match = [c for c in work.columns if c.lower() == cand]
        if match:
            group_col = match[0]
            break
    if group_col is None:
        for c in work.columns:
            if not pd.api.types.is_numeric_dtype(pd.to_numeric(work[c], errors="coerce")):
                if 2 <= work[c].astype(str).nunique() <= 10:
                    group_col = c
                    break
    groups = work[group_col].astype(str) if group_col is not None else None
    numeric_traits = []
    if group_col is not None:
        for c in work.columns:
            if c == group_col:
                continue
            vals = pd.to_numeric(work[c], errors="coerce")
            if vals.notna().mean() > 0.8:
                numeric_traits.append(c)
    info = {
        "n_samples": int(len(work)), "sample_ids": set(work.index.tolist()),
        "group_col": group_col, "n_groups": int(groups.nunique()) if groups is not None else 0,
        "groups": groups, "traits": numeric_traits, "df": work, **source,
    }
    return info


def _discover_views(package: Path) -> tuple[dict[str, Path], Path | None]:
    views: dict[str, Path] = {}
    labels_path = None
    dirs = [package / "0.SupFile" / "inputs" / "multiomics", package / "0.SupFile" / "inputs",
            package / "inputs" / "multiomics", package / "inputs", package / "views",
            package / "data" / "multiomics"]
    seen: set[Path] = set()
    for directory in dirs:
        if not directory.is_dir():
            continue
        files = []
        for path in sorted(directory.rglob("*")):
            if path.is_file() and path.suffix.lower() in (".tsv", ".csv", ".txt"):
                if path not in seen and path.name.lower() not in ("paired_statistics.csv",):
                    files.append(path)
        for path in files:
            seen.add(path)
            lname = path.name.lower()
            if any(tok in lname for tok in ("label", "labels", "design", "metadata", "samples", "obs")) and labels_path is None:
                labels_path = path
                continue
            if any(tok in lname for tok in ("feature", "annotation", "readme", "provenance", "species_count")):
                continue
            if not any(tok in lname for tok in ("transcript", "rnaseq", "rna", "mrna", "express", "metabol",
                                                "protein", "proteom", "microb", "taxa", "taxon", "species",
                                                "16s", "amplicon", "otu", "view")):
                continue
            name = path.stem
            for prefix in ("metabolomics_", "transcriptomics_", "proteomics_", "microbiome_"):
                if name.startswith(prefix):
                    name = name[len(prefix):]
            views[name] = path
        if len(views) >= 1:
            break
    if not views and labels_path is None:
        # accept any two+ numerical matrices under an inputs/ directory as views
        for directory in dirs:
            if not directory.is_dir():
                continue
            for path in sorted(directory.glob("*")):
                if path.is_file() and path.suffix.lower() in (".tsv", ".csv"):
                    views[path.stem] = path
            if views:
                break
    return views, labels_path


def _preprocess_views(views: dict[str, Any], label_samples: set[str]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    loaded: list[dict[str, Any]] = []
    infos: dict[str, Any] = {}
    for name, obj in views.items():
        try:
            df, info = _load_matrix(obj, str(name), label_samples)
        except Exception as exc:  # noqa: BLE001
            infos[str(name)] = {"view": str(name), "status": "load_failed", "reason": str(exc)[:160]}
            continue
        vals = df.to_numpy(dtype=float)
        n_missing = int(np.sum(~np.isfinite(vals)))
        imputed = df.copy()
        for feat in imputed.index:
            row = imputed.loc[feat].to_numpy(dtype=float)
            finite = np.isfinite(row)
            fill = float(np.median(row[finite])) if np.any(finite) else float("nan")
            row = np.where(finite, row, fill)
            imputed.loc[feat] = row
        imputed = imputed.dropna(axis=0, how="any")
        sd = imputed.std(axis=1, ddof=1) if imputed.shape[1] > 1 else pd.Series(0.0, index=imputed.index)
        dropped_zero = int((sd <= 0).sum())
        keep = sd[sd > 0].index
        imputed = imputed.loc[keep]
        info.update({
            "status": "ok" if len(imputed) > 0 and imputed.shape[1] > 1 else "insufficient",
            "n_features_used": int(imputed.shape[0]), "n_samples_used": int(imputed.shape[1]),
            "missing_frac": float(n_missing / max(vals.size, 1)),
            "n_zero_variance_dropped": dropped_zero,
            "raw_mean": float(np.mean(vals[np.isfinite(vals)])) if np.isfinite(vals).any() else float("nan"),
            "raw_sd": float(np.std(vals[np.isfinite(vals)], ddof=1)) if np.isfinite(vals).sum() > 1 else float("nan"),
            "raw_median": float(np.median(vals[np.isfinite(vals)])) if np.isfinite(vals).any() else float("nan"),
            "raw_min": float(np.min(vals[np.isfinite(vals)])) if np.isfinite(vals).any() else float("nan"),
            "raw_max": float(np.max(vals[np.isfinite(vals)])) if np.isfinite(vals).any() else float("nan"),
            "nonzero_frac": float(np.mean(vals[np.isfinite(vals)] != 0)) if np.isfinite(vals).any() else float("nan"),
        })
        info["all_samples"] = [str(x) for x in imputed.columns.tolist()]
        infos[str(name)] = info
        if info["status"] != "ok":
            continue
        z = (imputed.sub(imputed.mean(axis=1), axis=0)).div(sd.loc[imputed.index], axis=0)
        role = "other"
        lname = str(name).lower()
        for role_name, tokens in ROLE_PATTERNS:
            if any(tok in lname for tok in tokens):
                role = role_name
                break
        loaded.append({"name": str(name), "raw": imputed, "z": z, "info": info, "role": role})
    if not loaded:
        return [], infos
    common = set(loaded[0]["raw"].columns)
    for v in loaded[1:]:
        common &= set(v["raw"].columns)
    common_sorted = sorted(common)
    final_views = []
    for v in loaded:
        if len(common_sorted) < 2:
            v["info"]["status"] = "insufficient_common_samples"
            continue
        v["raw"] = v["raw"].loc[:, common_sorted]
        v["z"] = v["z"].loc[:, common_sorted]
        v["info"]["role"] = v["role"]
        final_views.append(v)
    return final_views, infos


def _view_short(name: str) -> str:
    return _safe_token(name, 24)


def _compute_pca(z_samples_x_features: np.ndarray, k: int = 3) -> dict[str, Any]:
    n, p = z_samples_x_features.shape
    k = int(max(1, min(k, n - 1 if n > 1 else 1, p)))
    u, d, vt = np.linalg.svd(z_samples_x_features, full_matrices=False)
    u, d, vt = u[:, :k], d[:k], vt[:k, :]
    # deterministic sign: largest absolute loading positive
    for c in range(vt.shape[0]):
        idx = int(np.argmax(np.abs(vt[c])))
        if vt[c, idx] < 0:
            vt[c] = -vt[c]
            u[:, c] = -u[:, c]
    total = float(np.sum(z_samples_x_features ** 2))
    var_pct = (d ** 2) / total * 100.0 if total > 0 else np.zeros(k)
    scores = u * d
    return {"scores": scores, "loadings": vt.T, "singular": d, "variance_pct": var_pct, "k": k}


def _pca_pairwise_cca(za: np.ndarray, zb: np.ndarray) -> dict[str, Any]:
    """Full-rank CCA via whitened SVD (matches stats::cancor / base R SVD reference)."""
    n = za.shape[0]
    ua, da, _ = np.linalg.svd(za, full_matrices=False)
    ub, db, _ = np.linalg.svd(zb, full_matrices=False)
    tol_a = max(da.max() * 1e-10 if da.size else 0.0, 1e-12)
    tol_b = max(db.max() * 1e-10 if db.size else 0.0, 1e-12)
    ua = ua[:, da > tol_a]
    ub = ub[:, db > tol_b]
    if ua.shape[1] == 0 or ub.shape[1] == 0:
        return {"correlations": np.array([]), "variates_a": np.zeros((n, 0)), "variates_b": np.zeros((n, 0))}
    m = ua.T @ ub
    pm, sm, qmt = np.linalg.svd(m, full_matrices=False)
    var_a = ua @ pm
    var_b = ub @ qmt.T
    for c in range(var_a.shape[1]):
        idx = int(np.argmax(np.abs(var_a[:, c])))
        if var_a[idx, c] < 0:
            var_a[:, c] = -var_a[:, c]
            var_b[:, c] = -var_b[:, c]
    return {"correlations": np.clip(sm, -1.0, 1.0), "variates_a": var_a, "variates_b": var_b}


def _rank_cols(mat: np.ndarray) -> np.ndarray:
    out = np.empty_like(mat, dtype=float)
    for j in range(mat.shape[1]):
        out[:, j] = rankdata(mat[:, j], method="average")
    return out


def _corr_matrix_pair(x_samples: np.ndarray, y_samples: np.ndarray, *, spearman: bool = False) -> tuple[np.ndarray, np.ndarray]:
    n = x_samples.shape[0]
    if n < 3:
        return np.zeros((x_samples.shape[1], y_samples.shape[1])), np.ones((x_samples.shape[1], y_samples.shape[1]))
    if spearman:
        x_samples = _rank_cols(x_samples)
        y_samples = _rank_cols(y_samples)
    xc = x_samples - x_samples.mean(axis=0, keepdims=True)
    yc = y_samples - y_samples.mean(axis=0, keepdims=True)
    xs = np.sqrt(np.sum(xc ** 2, axis=0))
    ys = np.sqrt(np.sum(yc ** 2, axis=0))
    xs[xs == 0] = np.inf
    ys[ys == 0] = np.inf
    r = (xc.T @ yc) / np.outer(xs, ys)
    r = np.clip(r, -1.0, 1.0)
    p = _p_from_r(r, n)
    p = np.asarray(p, dtype=float)
    return r, p


def _top_variable_features(raw: pd.DataFrame, k: int) -> list[str]:
    sd = raw.std(axis=1, ddof=1).fillna(0.0)
    order = sorted(raw.index.tolist(), key=lambda f: (-float(sd.loc[f]), str(f)))
    return order[: max(1, min(int(k), len(order)))]


def _sample_mode(package: Path, views: dict[str, Any] | None, labels: Any, *,
                 reference: str | None, target: str | None, seed: int, alpha: float, top_n: int) -> dict[str, Any]:
    from . import theme

    package = Path(package)
    b = _Builder(package)
    warnings_list: list[str] = []
    not_applicable: list[str] = []
    top_n = max(1, int(top_n))
    label_info = _load_labels(labels)
    if views is None:
        discovered, labels_path = _discover_views(package)
        views = discovered
        if label_info is None and labels_path is not None:
            label_info = _load_labels(labels_path)
    if not views:
        return _empty_manifest(
            "sample_level_multiomics",
            "no multi-omics view matrices provided or discovered in package inputs",
            package, seed=seed, alpha=alpha, top_n=top_n,
        )
    label_samples = set(label_info["sample_ids"]) if label_info else set()
    valid_views, view_infos = _preprocess_views(views, label_samples)
    view_infos_json = {k: {kk: vv for kk, vv in v.items() if kk not in ("all_samples",)}
                       for k, v in view_infos.items()}
    if not valid_views:
        b.write_table(
            _status_table("NOT_APPLICABLE", "no valid view with >=2 common samples and >=1 non-constant feature",
                          n_views_input=len(views)),
            LEVEL_DIFF, "view_qc_summary", title="视图 QC 汇总（不可用）",
            caption="未发现有效多组学视图（需要至少 2 个共同样本与 1 个非恒定特征），未生成样本级整合图。",
        )
        summary = _degraded_summary("sample_level_multiomics", "no valid views", package, b,
                                    seed=seed, alpha=alpha, top_n=top_n, view_infos=view_infos_json)
        manifest = {"family": FAMILY, "mode": "sample_level_multiomics",
                    "figures": b.figures, "tables": b.tables, "summary": summary}
        _write_side_summary(package, summary)
        _write_manifest(package, manifest)
        return manifest
    view_names = [v["name"] for v in valid_views]
    n_views = len(view_names)
    common_samples = sorted(valid_views[0]["raw"].columns.tolist())
    n_samples = len(common_samples)
    sample_index = {s: i for i, s in enumerate(common_samples)}
    roles = {v["name"]: v["role"] for v in valid_views}
    views_by_name = {v["name"]: v for v in valid_views}
    palette, cmap_div, cmap_seq, theme_colors = _theme_colors()

    # ---- labels alignment
    groups: pd.Series | None = None
    trait_cols: list[str] = []
    label_samples_in_common: list[str] = []
    if label_info is not None and label_info.get("groups") is not None:
        grp = label_info["groups"].reindex(common_samples)
        if grp.notna().sum() >= 2:
            groups = grp
            label_samples_in_common = [s for s in common_samples if s in groups.index and pd.notna(groups.loc[s])]
            trait_cols = list(label_info.get("traits", []))
        else:
            warnings_list.append("labels provided but <2 samples overlap common samples; labels ignored")
    elif label_info is not None:
        warnings_list.append("labels provided without a usable group column; labels ignored")
    group_levels: list[str] = sorted({str(g) for g in groups.dropna().tolist()}) if groups is not None else []
    ref_val, tgt_val = None, None
    if group_levels:
        if reference is not None and reference not in group_levels:
            raise ValueError(f"reference {reference!r} not in label groups {group_levels}")
        if target is not None and target not in group_levels:
            raise ValueError(f"target {target!r} not in label groups {group_levels}")
        if reference is not None and target is not None and reference == target:
            raise ValueError("reference and target must differ")
        if len(group_levels) >= 2:
            if reference is None and target is None:
                ref_val, tgt_val = group_levels[0], group_levels[1]
            elif reference is None:
                ref_val = next(g for g in group_levels if g != target)
            elif target is None:
                tgt_val = next(g for g in group_levels if g != reference)
            else:
                ref_val, tgt_val = str(reference), str(target)

    # ---- view QC table
    qc_rows = []
    for name in list(view_infos.keys()):
        info = view_infos[name]
        qc_rows.append({
            "view": name, "role": info.get("role", roles.get(name, "other")),
            "status": info.get("status", "unknown"),
            "n_features_input": info.get("n_features"), "n_samples_input": info.get("n_samples"),
            "n_features_used": info.get("n_features_used"), "n_samples_used": info.get("n_samples_used"),
            "missing_frac": info.get("missing_frac"), "n_zero_variance_dropped": info.get("n_zero_variance_dropped"),
            "orientation_detected": info.get("orientation_detected"),
            "raw_mean": info.get("raw_mean"), "raw_sd": info.get("raw_sd"),
            "raw_median": info.get("raw_median"), "raw_min": info.get("raw_min"),
            "raw_max": info.get("raw_max"), "nonzero_frac": info.get("nonzero_frac"),
            "source": info.get("source"), "file_name": info.get("file_name"),
        })
    qc_df = pd.DataFrame(qc_rows)
    b.write_table(
        qc_df, LEVEL_DIFF, "view_qc_summary",
        title="多组学视图 QC 汇总",
        caption=f"共 {len(views)} 个输入视图，校验通过 {n_views} 个，共同样本 {n_samples} 个；各视图特征数/样本数/缺失比例/标准化前统计见列。",
    )
    qc_valid = [view_infos[v["name"]] for v in valid_views]
    qc_feat = [int(info.get("n_features_used") or 0) for info in qc_valid]
    qc_samp = [int(info.get("n_samples_used") or 0) for info in qc_valid]
    qc_labels = [v["name"] for v in valid_views]
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(4.2, 0.85 * n_views + 1.8), 3.0))
        pos = np.arange(n_views, dtype=float)
        width = 0.36
        ax.bar(pos - width / 2, qc_feat, width=width, color=palette[0], label="Features used")
        ax.bar(pos + width / 2, qc_samp, width=width, color=palette[1 % len(palette)], label="Samples used")
        ax.set_xticks(pos)
        ax.set_xticklabels([str(x)[:18] for x in qc_labels], rotation=20, ha="right", fontsize=6.5)
        ax.set_ylabel("Count")
        ax.set_title(f"View QC overview (n={n_samples} common samples)")
        for i in range(n_views):
            ax.text(pos[i] - width / 2, qc_feat[i], str(qc_feat[i]), ha="center", va="bottom", fontsize=6)
            ax.text(pos[i] + width / 2, qc_samp[i], str(qc_samp[i]), ha="center", va="bottom", fontsize=6)
        _safe_legend(ax, fontsize=6.5)
        b.save_figure(
            fig, LEVEL_DIFF, "view_qc_overview",
            title="多组学视图 QC 概览",
            caption=f"{n_views} 个有效视图经 QC/标准化后保留 {sum(qc_feat)} 个特征与 {n_samples} 个共同样本（各视图样本数 {min(qc_samp)}–{max(qc_samp)}）；柱上数字为实际保留的特征数与样本数。",
            how_to="横轴为有效视图，左柱为保留的特征数、右柱为进入整合的样本数；比较各视图规模并确认共同样本数一致。",
            method="视图级 QC 条形图（特征数/样本数）",
            params={"n_views": n_views, "n_samples": n_samples,
                    "n_features_used": {lab: val for lab, val in zip(qc_labels, qc_feat)}},
        )
    # ---- sample alignment tables
    union_samples = set()
    for name, info in view_infos.items():
        union_samples.update(info.get("all_samples", []))
    if label_info is not None:
        union_samples.update(label_info.get("sample_ids", set()))
    union_samples = sorted(union_samples)
    align_rows = []
    for s in union_samples:
        row: dict[str, Any] = {"sample": s, "n_views_present": 0}
        for name in view_names:
            present = bool(view_infos.get(name, {}).get("all_samples") and s in set(view_infos[name]["all_samples"]))
            row[f"in_{_view_short(name)}"] = int(present)
            row["n_views_present"] += int(present)
        row["in_labels"] = int(bool(label_info is not None and s in label_info.get("sample_ids", set())))
        row["in_common_samples"] = int(s in sample_index)
        align_rows.append(row)
    align_df = pd.DataFrame(align_rows)
    b.write_table(
        align_df, LEVEL_DIFF, "sample_alignment",
        title="样本对齐与跨视图覆盖表",
        caption=f"样本并集 {len(union_samples)} 个，全视图共同样本 {n_samples} 个（保留进入后续整合），标注每个样本在各视图与标签中的存在性。",
    )
    common_summary = pd.DataFrame([
        {"metric": "n_views_input", "value": len(views)},
        {"metric": "n_views_valid", "value": n_views},
        {"metric": "n_samples_union", "value": len(union_samples)},
        {"metric": "n_samples_common_all_views", "value": n_samples},
        {"metric": "n_samples_common_with_labels", "value": len(label_samples_in_common)},
        {"metric": "n_samples_excluded_from_common", "value": max(0, len(union_samples) - n_samples)},
        {"metric": "n_dropped_views", "value": max(0, len(views) - n_views)},
    ])
    b.write_table(
        common_summary, LEVEL_DIFF, "common_samples_summary",
        title="共同样本检查汇总",
        caption=f"输入 {len(views)} 个视图、有效 {n_views} 个；样本并集 {len(union_samples)} 个，共同样本 {n_samples} 个，其中带标签 {len(label_samples_in_common)} 个。",
    )
    # UpSet-style sample pattern figure
    pattern_counts: dict[tuple[int, ...], int] = {}
    for s in union_samples:
        pat = tuple(
            1 if (view_infos.get(name, {}).get("all_samples") and s in set(view_infos[name]["all_samples"])) else 0
            for name in view_names
        )
        pattern_counts[pat] = pattern_counts.get(pat, 0) + 1
    top_patterns = sorted(pattern_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:8]
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(4.0, 0.75 * len(top_patterns) + 1.6), 3.0))
        labels_p = []
        vals_p = []
        for pat, cnt in top_patterns:
            if sum(pat) == n_views:
                lab = "all views"
            elif sum(pat) == 0:
                lab = "none"
            else:
                lab = "+".join(_view_short(view_names[i]) for i, bval in enumerate(pat) if bval)
            labels_p.append(lab[:28]); vals_p.append(cnt)
        ax.bar(np.arange(len(vals_p)), vals_p, color=palette[0])
        ax.set_xticks(np.arange(len(vals_p))); ax.set_xticklabels(labels_p, rotation=35, ha="right", fontsize=6)
        ax.set_ylabel("Sample count"); ax.set_title("Sample view-membership patterns")
        for i, v in enumerate(vals_p):
            ax.text(i, v, str(v), ha="center", va="bottom", fontsize=6.5)
        b.save_figure(
            fig, LEVEL_DIFF, "sample_alignment_upset",
            title="样本跨视图覆盖 UpSet 风格图",
            caption=f"样本并集 {len(union_samples)} 个，全视图共同 {n_samples} 个；展示前 {len(top_patterns)} 种视图组合的样本数（按数量降序）。",
            how_to="横轴为样本所属视图组合（all views 为所有视图共有），纵轴为样本数；最高柱通常应为全视图共同样本。",
            method="视图成员模式计数条形图（UpSet 风格）",
            params={"n_union": len(union_samples), "n_common": n_samples, "n_patterns_shown": len(top_patterns)},
        )

    # ---- per-view QC distribution, PCA, sample correlation
    pca_var_rows, corr_summary_rows = [], []
    sample_pca_results: dict[str, dict[str, Any]] = {}
    top_var_by_view: dict[str, list[str]] = {}
    for v in valid_views:
        name = v["name"]; tok = _view_short(name); raw = v["raw"]; z = v["z"]
        info = v["info"]
        flat = raw.to_numpy(dtype=float).ravel()
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(3.8, 2.8))
            ax.hist(flat, bins=40, color=palette[0] if tok else palette[0], alpha=0.75)
            ax.set_xlabel("Signal value"); ax.set_ylabel("Count")
            ax.set_title(f"{name} value distribution")
            ax.text(0.03, 0.97, f"n={n_samples} samples\np={raw.shape[0]} features", transform=ax.transAxes,
                    va="top", ha="left", fontsize=6.5)
            b.save_figure(
                fig, LEVEL_DIFF, f"qc_view_{tok}",
                title=f"视图 {name} 信号分布",
                caption=f"{name} 视图（{info.get('role', 'other')}）在共同样本中的原始信号分布：{raw.shape[0]} 特征 × {n_samples} 样本，均值={_fmt(float(np.mean(flat)),4)}，标准差={_fmt(float(np.std(flat, ddof=1)),4)}，缺失比例={_fmt(info.get('missing_frac', 0.0),4)}。",
                how_to="横轴为特征原始信号值，纵轴为数值个数；多峰或长尾提示需要检查标准化或批次效应。",
                method="直方图（40 bins，原始值经中位数缺失填补）",
                params={"view": name, "n_features": int(raw.shape[0]), "n_samples": n_samples},
            )
        # PCA
        X_s = z.T.to_numpy(dtype=float)
        pca = _compute_pca(X_s, k=3)
        sample_pca_results[name] = pca
        for c in range(pca["k"]):
            pca_var_rows.append({"view": name, "PC": f"PC{c + 1}", "singular_value": float(pca["singular"][c]),
                                 "variance_explained_pct": float(pca["variance_pct"][c]),
                                 "cumulative_pct": float(np.sum(pca["variance_pct"][:c + 1]))})
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(3.8, 3.2))
            xp, yp = pca["scores"][:, 0], pca["scores"][:, 1] if pca["k"] > 1 else np.zeros(n_samples)
            if groups is not None and group_levels:
                colors_g = {g: palette[i % len(palette)] for i, g in enumerate(group_levels)}
                for g in group_levels:
                    idx_g = [i for i, s in enumerate(common_samples) if groups.get(s) == g]
                    if idx_g:
                        ax.scatter(xp[idx_g], yp[idx_g], s=22, alpha=0.8, color=colors_g[g], label=str(g)[:14], linewidths=0)
                _safe_legend(ax, fontsize=6)
            else:
                ax.scatter(xp, yp, s=22, alpha=0.8, color=palette[0], linewidths=0)
            ax.set_xlabel(f"PC1 ({_fmt(pca['variance_pct'][0],1)}%)")
            ax.set_ylabel(f"PC2 ({_fmt(pca['variance_pct'][1],1)}%)" if pca["k"] > 1 else "PC2 (NA)")
            ax.set_title(f"{name} PCA (n={n_samples})")
            b.save_figure(
                fig, LEVEL_DIFF, f"pca_view_{tok}",
                title=f"视图 {name} PCA 散点",
                caption=f"{name} 视图标准化后 PCA：PC1 解释 {_fmt(pca['variance_pct'][0],2)}%、PC2 解释 {_fmt(pca['variance_pct'][1] if pca['k'] > 1 else float('nan'),2)}%（{raw.shape[0]} 特征 × {n_samples} 样本）；按标签分组着色。",
                how_to="每个点为共同样本，颜色为样本分组（无标签时为单色）；同组样本聚集提示组学信号与表型相关。",
                method="特征 z 标准化（ddof=1）+ SVD PCA（符号对齐）",
                params={"view": name, "n_features": int(raw.shape[0]), "n_samples": n_samples, "k": pca["k"]},
            )
        # sample-sample correlation heatmap
        k_corr = min(30, raw.shape[0])
        feats = _top_variable_features(raw, k_corr)
        top_var_by_view[name] = feats
        M = z.loc[feats].to_numpy(dtype=float).T  # samples x features
        if M.shape[0] >= 2 and M.shape[1] >= 2:
            with np.errstate(all="ignore"):
                scorr = np.corrcoef(M)
            scorr = np.nan_to_num(scorr, nan=0.0, posinf=1.0, neginf=-1.0)
            try:
                try:
                    order_c = leaves_list(linkage(squareform(np.clip(1.0 - scorr, 0.0, 2.0), checks=False), method="average")) if n_samples > 2 else np.arange(n_samples)
                except Exception:  # noqa: BLE001
                    order_c = np.arange(n_samples)
            except Exception:  # noqa: BLE001
                order_c = np.arange(n_samples)
            scorr_o = scorr[np.ix_(order_c, order_c)]
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(4.4, 4.0))
                im = ax.imshow(scorr_o, cmap=cmap_div, vmin=-1, vmax=1, interpolation="nearest")
                ax.set_xticks([]); ax.set_yticks([])
                ax.set_title(f"{name} sample correlation (top {len(feats)} var.)")
                fig.colorbar(im, ax=ax, shrink=0.78, label="Pearson r")
                b.save_figure(
                    fig, LEVEL_DIFF, f"sample_corr_{tok}",
                    title=f"视图 {name} 样本相关性热图",
                    caption=f"{name} 视图前 {len(feats)} 个高变特征上的样本间 Pearson 相关热图（n={n_samples} 样本，平均连接聚类排序）；平均非对角相关={_fmt(float((np.sum(scorr)-np.trace(scorr))/(n_samples*(n_samples-1))) if n_samples>1 else float('nan'),3)}。",
                    how_to="颜色越红表示两样本在该视图高变特征上越相似；对角线恒为 1；样本按聚类重排。",
                    method="高变特征筛选 + 样本 Pearson 相关 + 层次聚类排序",
                    params={"view": name, "n_samples": n_samples, "n_features_shown": len(feats)},
                )
            off = scorr[~np.eye(n_samples, dtype=bool)]
            within_mean = between_mean = float("nan")
            if groups is not None and group_levels:
                w_vals, b_vals = [], []
                for i in range(n_samples):
                    for j in range(i + 1, n_samples):
                        gi, gj = groups.get(common_samples[i]), groups.get(common_samples[j])
                        if pd.isna(gi) or pd.isna(gj):
                            continue
                        (w_vals if gi == gj else b_vals).append(scorr[i, j])
                within_mean = float(np.mean(w_vals)) if w_vals else float("nan")
                between_mean = float(np.mean(b_vals)) if b_vals else float("nan")
            corr_summary_rows.append({
                "view": name, "n_samples": n_samples, "n_features_used": int(raw.shape[0]),
                "n_features_heatmap": len(feats), "mean_corr": float(np.mean(off)),
                "median_corr": float(np.median(off)), "min_corr": float(np.min(off)), "max_corr": float(np.max(off)),
                "within_group_mean_corr": within_mean, "between_group_mean_corr": between_mean,
            })
        else:
            corr_summary_rows.append({"view": name, "n_samples": n_samples, "n_features_used": int(raw.shape[0]),
                                      "n_features_heatmap": len(feats), "mean_corr": float("nan")})
    pca_var_df = pd.DataFrame(pca_var_rows)
    b.write_table(
        pca_var_df, LEVEL_DIFF, "view_pca_variance",
        title="各视图 PCA 方差解释",
        caption=f"{n_views} 个视图前 3 个主成分的奇异值与方差解释比例（共同样本 n={n_samples}）；最大 PC1 解释度 {_fmt(pca_var_df['variance_explained_pct'].max(),2) if len(pca_var_df) else 'NA'}%。",
    )
    corr_sum_df = pd.DataFrame(corr_summary_rows)
    b.write_table(
        corr_sum_df, LEVEL_DIFF, "sample_correlation_summary",
        title="各视图样本相关性汇总",
        caption=f"{n_views} 个视图样本间相关汇总（n={n_samples}）：平均相关范围 {_fmt(corr_sum_df['mean_corr'].min(),3) if len(corr_sum_df) else 'NA'} – {_fmt(corr_sum_df['mean_corr'].max(),3) if len(corr_sum_df) else 'NA'}。",
    )

    # ---- pairwise cross-view correlation heatmap / top table / network
    pair_list = [(view_names[i], view_names[j]) for i in range(n_views) for j in range(i + 1, n_views)]
    corr_summary_rows = []
    r_reference_pairs: list[dict[str, Any]] = []
    pair_top_tables: dict[tuple[str, str], pd.DataFrame] = {}
    for va, vb in pair_list:
        ta, tb = _view_short(va), _view_short(vb)
        pair_tok = f"{ta}__vs__{tb}"
        fa = top_var_by_view.get(va) or _top_variable_features(views_by_name[va]["raw"], min(25, views_by_name[va]["raw"].shape[0]))
        fb = top_var_by_view.get(vb) or _top_variable_features(views_by_name[vb]["raw"], min(25, views_by_name[vb]["raw"].shape[0]))
        k_a, k_b = min(25, len(fa)), min(25, len(fb))
        fa, fb = fa[:k_a], fb[:k_b]
        xa = views_by_name[va]["z"].loc[fa].to_numpy(dtype=float).T
        xb = views_by_name[vb]["z"].loc[fb].to_numpy(dtype=float).T
        r, p = _corr_matrix_pair(xa, xb, spearman=False)
        rho, p_s = _corr_matrix_pair(xa, xb, spearman=True)
        q = _bh(p.ravel()).reshape(p.shape)
        q_s = _bh(p_s.ravel()).reshape(p_s.shape)
        rows = []
        for i in range(k_a):
            for j in range(k_b):
                rows.append({
                    "view_a": va, "feature_a": fa[i], "view_b": vb, "feature_b": fb[j],
                    "pearson_r": float(r[i, j]), "pearson_p": float(p[i, j]), "pearson_q": float(q[i, j]),
                    "spearman_rho": float(rho[i, j]), "spearman_p": float(p_s[i, j]), "spearman_q": float(q_s[i, j]),
                })
        all_pairs = pd.DataFrame(rows)
        all_pairs["abs_r"] = all_pairs["pearson_r"].abs()
        all_pairs = all_pairs.sort_values(["abs_r", "feature_a", "feature_b"], ascending=[False, True, True], kind="mergesort")
        top_pairs = all_pairs.head(max(top_n, 1)).copy()
        pair_top_tables[(va, vb)] = top_pairs
        for _, rw in top_pairs.iterrows():
            r_reference_pairs.append({
                "pair_id": f"{pair_tok}:{rw['feature_a']}:{rw['feature_b']}",
                "view_a": va, "feature_a": rw["feature_a"],
                "view_b": vb, "feature_b": rw["feature_b"],
                "pearson_py": float(rw["pearson_r"]), "spearman_py": float(rw["spearman_rho"]),
            })
        b.write_table(
            top_pairs.drop(columns=["abs_r"]), LEVEL_DIFF, f"cross_view_corr_top_{pair_tok}",
            title=f"{va} × {vb} 跨视图相关 Top 对",
            caption=f"{va} 与 {vb} 各取前 {k_a}/{k_b} 个高变特征，共 {k_a * k_b} 个特征对，按 |Pearson r| 列出前 {len(top_pairs)} 对；最大 |r|={_fmt(float(top_pairs['pearson_r'].abs().max()),4)}，q<{alpha:g} 对数 {int((all_pairs['pearson_q'] < alpha).sum())}。",
        )
        sig_edges = all_pairs[(all_pairs["pearson_q"] < alpha) & (all_pairs["abs_r"] >= 0.5)].copy()
        used_fallback = False
        if sig_edges.empty:
            sig_edges = all_pairs.head(min(20, len(all_pairs))).copy()
            used_fallback = True
        corr_summary_rows.append({
            "view_a": va, "view_b": vb, "n_features_a": k_a, "n_features_b": k_b,
            "n_feature_pairs": int(k_a * k_b), "max_abs_r": float(all_pairs["abs_r"].max()),
            "max_abs_rho": float(all_pairs["spearman_rho"].abs().max()),
            "n_sig_edges_q05_r05": int(len(sig_edges)) if not used_fallback else 0,
            "n_positive_top": int((top_pairs["pearson_r"] > 0).sum()),
            "n_negative_top": int((top_pairs["pearson_r"] < 0).sum()),
            "top_pair": f"{top_pairs.iloc[0]['feature_a']}~{top_pairs.iloc[0]['feature_b']}",
            "top_pair_r": float(top_pairs.iloc[0]["pearson_r"]),
        })
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(4.8, 4.3))
            im = ax.imshow(r, cmap=cmap_div, vmin=-1, vmax=1, aspect="auto", interpolation="nearest")
            ax.set_xticks(range(k_b)); ax.set_xticklabels([str(x)[:14] for x in fb], rotation=90, fontsize=5.5)
            ax.set_yticks(range(k_a)); ax.set_yticklabels([str(x)[:16] for x in fa], fontsize=5.5)
            ax.set_xlabel(vb); ax.set_ylabel(va)
            ax.set_title(f"{va} x {vb} correlation (max |r|={_fmt(float(all_pairs['abs_r'].max()),2)})")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Pearson r")
            b.save_figure(
                fig, LEVEL_DIFF, f"cross_view_corr_heatmap_{pair_tok}",
                title=f"{va} × {vb} 跨视图相关性热图",
                caption=f"{va}（{k_a} 特征）与 {vb}（{k_b} 特征）前高变特征的两两 Pearson 相关热图（n={n_samples}）；最大 |r|={_fmt(float(all_pairs['abs_r'].max()),4)}，q<{alpha:g} 的特征对 {int((all_pairs['pearson_q'] < alpha).sum())} 个。",
                how_to="行/列分别为两个视图的高变特征，颜色红表示正相关、蓝表示负相关；显著强相关模块提示跨组学协同。",
                method="Pearson 相关 + 逐对 t 检验 + BH q（高变特征 top 25）",
                params={"view_a": va, "view_b": vb, "n_samples": n_samples, "k_a": k_a, "k_b": k_b},
            )
            fig, ax = plt.subplots(figsize=(4.8, 4.0))
            y_a = np.linspace(0, 1, k_a) if k_a > 1 else np.array([0.5])
            y_b = np.linspace(0, 1, k_b) if k_b > 1 else np.array([0.5])
            feat_pos = {("a", f): (0.0, y_a[i]) for i, f in enumerate(fa)}
            feat_pos.update({("b", f): (1.0, y_b[i]) for i, f in enumerate(fb)})
            edge_show = sig_edges.head(60)
            for _, er in edge_show.iterrows():
                x0, y0 = feat_pos[("a", er["feature_a"])]
                x1, y1 = feat_pos[("b", er["feature_b"])]
                col = palette[1] if er["pearson_r"] >= 0 else palette[0]
                ax.plot([x0, x1], [y0, y1], color=col, lw=0.4 + 2.2 * abs(float(er["pearson_r"])), alpha=0.55)
            for i, f in enumerate(fa):
                deg = int((edge_show["feature_a"] == f).sum())
                ax.scatter([0.0], [y_a[i]], s=28 + 6 * deg, color=palette[0], zorder=3)
                if i < 12 or deg >= 2:
                    ax.text(-0.03, y_a[i], str(f)[:18], ha="right", va="center", fontsize=5.5)
            for j, f in enumerate(fb):
                deg = int((edge_show["feature_b"] == f).sum())
                ax.scatter([1.0], [y_b[j]], s=28 + 6 * deg, color=palette[1], zorder=3)
                if j < 12 or deg >= 2:
                    ax.text(1.03, y_b[j], str(f)[:18], ha="left", va="center", fontsize=5.5)
            ax.set_xlim(-0.42, 1.42); ax.set_ylim(-0.05, 1.05)
            ax.set_xticks([0, 1]); ax.set_xticklabels([va[:20], vb[:20]], fontsize=8)
            ax.set_yticks([])
            title_net = f"{va}-{vb} correlation network ({len(edge_show)} edges)"
            if used_fallback:
                title_net = f"{va}-{vb} correlation network (top edges shown)"
            ax.set_title(title_net, fontsize=8.5)
            b.save_figure(
                fig, LEVEL_DIFF, f"cross_view_corr_network_{pair_tok}",
                title=f"{va} × {vb} 跨视图相关网络",
                caption=f"连接 {va} 与 {vb} 高变特征的相关边（共 {len(edge_show)} 条，阈值 |r|≥0.5 且 q<{alpha:g}{'；无达标边时退化为 |r| 前 20 条并在表内标注' if used_fallback else ''}）；边粗细=|r|，红=正相关、蓝=负相关，最大 |r|={_fmt(float(edge_show['abs_r'].max()),4)}。",
                how_to="左右两列节点分别属于两个视图，连线表示跨组学相关；高连接度节点为候选跨组学 hub，可作为后续实验验证候选。",
                method="跨视图特征对相关 + 阈值筛选/退化 + 二分网络图",
                params={"view_a": va, "view_b": vb, "n_edges": int(len(edge_show)), "fallback": used_fallback},
            )
    corr_sum_df = pd.DataFrame(corr_summary_rows) if corr_summary_rows else _status_table(
        "NOT_APPLICABLE", "fewer than two valid views")
    if corr_summary_rows:
        b.write_table(
            corr_sum_df, LEVEL_DIFF, "cross_view_correlation_summary",
            title="跨视图相关性汇总",
            caption=f"{len(pair_list)} 个视图对的最大 |r| 范围 {_fmt(corr_sum_df['max_abs_r'].min(),3)}–{_fmt(corr_sum_df['max_abs_r'].max(),3)}；共检测特征对 {int(corr_sum_df['n_feature_pairs'].sum())} 个（每视图对高变特征 top 25）。",
        )
    else:
        b.write_table(
            corr_sum_df, LEVEL_DIFF, "cross_view_correlation_summary",
            title="跨视图相关性汇总（不可用）",
            caption="有效视图少于 2 个，无法计算跨视图特征相关。",
        )

    # ---- cross-view PLS (predict view B leading PCs from view A)
    pls_rows: list[dict[str, Any]] = []
    if pair_list:
        try:
            from sklearn.cross_decomposition import PLSRegression
            from sklearn.metrics import r2_score

            for va, vb in pair_list:
                za = views_by_name[va]["z"].to_numpy(dtype=float).T
                zb = views_by_name[vb]["z"].to_numpy(dtype=float).T
                pca_b = _compute_pca(zb, k=2)
                scores_b = pca_b["scores"]
                k_pls = int(min(2, n_samples - 1, za.shape[1], scores_b.shape[1], 3))
                if k_pls < 1 or n_samples < 4:
                    pls_rows.append({"view_a": va, "view_b": vb, "n_components": 0,
                                     "r2_pc1": float("nan"), "r2_pc2": float("nan"), "mean_r2": float("nan")})
                    continue
                pls = PLSRegression(n_components=k_pls, scale=False)
                pls.fit(za, scores_b[:, :k_pls])
                pred = np.asarray(pls.predict(za))
                if pred.ndim == 1:
                    pred = pred.reshape(-1, 1)
                r2_list = []
                for j in range(k_pls):
                    r2_list.append(float(r2_score(scores_b[:, j], pred[:, j])))
                pls_rows.append({
                    "view_a": va, "view_b": vb, "n_components": k_pls,
                    "r2_pc1": r2_list[0], "r2_pc2": r2_list[1] if len(r2_list) > 1 else float("nan"),
                    "mean_r2": float(np.mean(r2_list)),
                })
        except Exception as exc:  # noqa: BLE001
            warnings_list.append(f"cross-view PLS skipped: {exc}")
        if pls_rows:
            pls_df = pd.DataFrame(pls_rows)
            b.write_table(
                pls_df, LEVEL_DIFF, "cross_view_pls_summary",
                title="跨视图 PLS 回归汇总",
                caption=f"{len(pls_df)} 个视图对：用视图 A 全部特征做 PLS 回归预测视图 B 前 2 个主成分；平均 R²={_fmt(pls_df['mean_r2'].mean(),4)}，最高 {_fmt(pls_df['mean_r2'].max(),4)}。",
            )
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(max(3.8, 0.7 * len(pls_df) + 1.8), 2.9))
                labels_p = [f"{_view_short(r['view_a'])}->{_view_short(r['view_b'])}" for _, r in pls_df.iterrows()]
                vals_p = pls_df["mean_r2"].fillna(0).to_numpy(dtype=float)
                ax.bar(np.arange(len(vals_p)), vals_p, color=palette[0])
                ax.set_xticks(np.arange(len(vals_p))); ax.set_xticklabels(labels_p, rotation=25, ha="right", fontsize=6)
                ax.set_ylabel("Mean R2 (PC1-2)"); ax.set_ylim(0, max(1.0, float(vals_p.max()) * 1.15))
                ax.set_title("Cross-view PLS predictive R2")
                for i, v in enumerate(vals_p):
                    ax.text(i, v, _fmt(v, 2), ha="center", va="bottom", fontsize=6)
                b.save_figure(
                    fig, LEVEL_DIFF, "cross_view_pls_r2",
                    title="跨视图 PLS 预测 R²",
                    caption=f"以视图 A 预测视图 B 主成分的 PLS 回归平均 R²（n={n_samples} 样本）；最高 {_fmt(pls_df['mean_r2'].max(),4)}，最低 {_fmt(pls_df['mean_r2'].min(),4)}。",
                    how_to="横轴为视图对（A->B），纵轴为 PLS 对 B 前两主成分的平均解释方差 R²；越高说明 A 对 B 的联合结构预测性越强。",
                    method="PLSRegression（2 成分，特征已 z 标准化）+ 训练 R²",
                    params={"n_pairs": len(pls_df), "n_samples": n_samples},
                )
    else:
        b.write_table(_status_table("NOT_APPLICABLE", "fewer than two valid views"),
                      LEVEL_DIFF, "cross_view_pls_summary", title="跨视图 PLS（不可用）",
                      caption="有效视图少于 2 个，未运行跨视图 PLS。")

    # ---- CCA (pairwise canonical correlations via whitened SVD, multi-view overview)
    cca_rows: list[dict[str, Any]] = []
    cca_loading_rows: list[dict[str, Any]] = []
    cca_results: dict[tuple[str, str], dict[str, Any]] = {}
    if pair_list:
        for va, vb in pair_list:
            za = views_by_name[va]["z"].to_numpy(dtype=float).T
            zb = views_by_name[vb]["z"].to_numpy(dtype=float).T
            res = _pca_pairwise_cca(za, zb)
            cca_results[(va, vb)] = res
            corrs = res["correlations"]
            k_show = min(5, len(corrs))
            for c in range(k_show):
                cca_rows.append({"view_a": va, "view_b": vb, "component": c + 1,
                                 "canonical_correlation": float(corrs[c])})
            for c in range(min(2, res["variates_a"].shape[1])):
                for view_name, vec, zdf in ((va, res["variates_a"][:, c], views_by_name[va]["z"]),
                                            (vb, res["variates_b"][:, c], views_by_name[vb]["z"])):
                    vstd = (vec - vec.mean()) / (vec.std(ddof=1) or 1.0)
                    load = (zdf.to_numpy(dtype=float) @ vstd) / max(n_samples - 1, 1)
                    order_l = sorted(range(len(zdf.index)), key=lambda i: (-abs(float(load[i])), str(zdf.index[i])))[:6]
                    for rank_i, idx_f in enumerate(order_l):
                        cca_loading_rows.append({
                            "view_a": va, "view_b": vb, "component": c + 1, "view": view_name,
                            "feature": str(zdf.index[idx_f]), "loading": float(load[idx_f]),
                            "rank_in_view": rank_i + 1,
                        })
        cca_df = pd.DataFrame(cca_rows)
        b.write_table(
            cca_df, LEVEL_DIFF, "cca_correlations",
            title="多视图 CCA 典型相关",
            caption=f"{len(pair_list)} 个视图对的前 5 个典型相关系数（白化 SVD，全秩伪逆）；最高第一典型相关={_fmt(cca_df[cca_df['component'] == 1]['canonical_correlation'].max(),4)}。",
        )
        b.write_table(
            pd.DataFrame(cca_loading_rows) if cca_loading_rows else _status_table("NOT_APPLICABLE", "no CCA loadings"),
            LEVEL_DIFF, "cca_loadings",
            title="CCA 典型变量载荷（Top 特征）",
            caption=f"每个视图对前 2 个典型变量按 |feature-canonical correlation| 取前 6 个特征，共 {len(cca_loading_rows)} 行。",
        )
        top_pair = max(pair_list, key=lambda p: (float(cca_results[p]["correlations"][0]) if len(cca_results[p]["correlations"]) else -1.0, p))
        res_top = cca_results[top_pair]
        n_cv = min(2, res_top["variates_a"].shape[1])
        if n_cv >= 1:
            var_rows = {"sample": common_samples,
                        "view_a": top_pair[0], "view_b": top_pair[1],
                        "view_a_canonical1": res_top["variates_a"][:, 0],
                        "view_b_canonical1": res_top["variates_b"][:, 0]}
            if n_cv >= 2:
                var_rows["view_a_canonical2"] = res_top["variates_a"][:, 1]
                var_rows["view_b_canonical2"] = res_top["variates_b"][:, 1]
            b.write_table(
                pd.DataFrame(var_rows), LEVEL_DIFF, "cca_variates_top_pair",
                title="Top 视图对 CCA 典型变量",
                caption=f"第一典型相关最高的视图对 {top_pair[0]} × {top_pair[1]} 的前 {n_cv} 个典型变量样本得分（n={n_samples}）；第一典型相关={_fmt(float(res_top['correlations'][0]),4)}。",
            )
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(4.2, 3.2))
            for i_p, (va, vb) in enumerate(pair_list):
                corrs = cca_results[(va, vb)]["correlations"][:5]
                ax.plot(np.arange(1, len(corrs) + 1), corrs, marker="o", ms=4, lw=1.2,
                        color=palette[i_p % len(palette)], label=f"{_view_short(va)}-{_view_short(vb)}")
            ax.set_xlabel("Canonical component"); ax.set_ylabel("Canonical correlation")
            ax.set_ylim(0, 1.05); ax.set_title("Multi-view CCA spectrum")
            _safe_legend(ax, fontsize=5.5)
            b.save_figure(
                fig, LEVEL_DIFF, "cca_spectrum",
                title="多视图 CCA 典型相关谱",
                caption=f"{len(pair_list)} 个视图对的前 5 个典型相关；全局最高={_fmt(cca_df['canonical_correlation'].max(),4)}，最低={_fmt(cca_df['canonical_correlation'].min(),4)}。",
                how_to="横轴为典型变量序号（1 为最强共享轴），纵轴为典型相关系数；曲线越高说明两视图共享线性结构越强。",
                method="z 标准化特征矩阵 SVD 白化 + 交叉协方差 SVD（伪逆全秩 CCA）",
                params={"n_pairs": len(pair_list), "n_samples": n_samples},
            )
            for va, vb in pair_list:
                res = cca_results[(va, vb)]
                if res["variates_a"].shape[1] < 1:
                    continue
                pair_tok = f"{_view_short(va)}__vs__{_view_short(vb)}"
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                xv, yv = res["variates_a"][:, 0], res["variates_b"][:, 0]
                if groups is not None and group_levels:
                    colors_g = {g: palette[i % len(palette)] for i, g in enumerate(group_levels)}
                    for g in group_levels:
                        idx_g = [i for i, s in enumerate(common_samples) if groups.get(s) == g]
                        if idx_g:
                            ax.scatter(xv[idx_g], yv[idx_g], s=22, alpha=0.8, color=colors_g[g], label=str(g)[:14], linewidths=0)
                    _safe_legend(ax, fontsize=6)
                else:
                    ax.scatter(xv, yv, s=22, alpha=0.8, color=palette[0], linewidths=0)
                ax.set_xlabel(f"{va} canonical variate 1"); ax.set_ylabel(f"{vb} canonical variate 1")
                ax.set_title(f"CCA1 {_view_short(va)}-{_view_short(vb)} (r={_fmt(float(res['correlations'][0]),2)})")
                b.save_figure(
                    fig, LEVEL_DIFF, f"cca_scatter_{pair_tok}",
                    title=f"{va} × {vb} CCA 第一典型变量散点",
                    caption=f"{va} 与 {vb} 第一对典型变量的样本散点（n={n_samples}）；典型相关 r={_fmt(float(res['correlations'][0]),4)}，第二典型相关={_fmt(float(res['correlations'][1]) if len(res['correlations']) > 1 else float('nan'),4)}。",
                    how_to="每个点为共同样本，横/纵轴为两视图各自的第一典型变量；沿对角线排列说明两视图共享变异强。",
                    method="全秩 CCA 第一典型变量 + 分组着色",
                    params={"view_a": va, "view_b": vb, "canonical_correlation_1": float(res["correlations"][0])},
                )
    else:
        for nm, cap in (("cca_correlations", "有效视图少于 2 个，未运行 CCA。"),
                        ("cca_loadings", "有效视图少于 2 个，无 CCA 载荷。"),
                        ("cca_variates_top_pair", "有效视图少于 2 个，无 CCA 典型变量。")):
            b.write_table(_status_table("NOT_APPLICABLE", "fewer than two valid views"),
                          LEVEL_DIFF, nm, title=f"{nm}（不可用）", caption=cap)

    # ---- per-view differential analysis
    diff_results: dict[str, pd.DataFrame] = {}
    diff_summary_rows: list[dict[str, Any]] = []
    if group_levels and len(group_levels) >= 2 and ref_val and tgt_val:
        pair_samples = [s for s in common_samples
                        if groups is not None and pd.notna(groups.get(s)) and str(groups.get(s)) in (ref_val, tgt_val)]
        n_ref = sum(1 for s in pair_samples if str(groups.get(s)) == ref_val)
        n_tgt = sum(1 for s in pair_samples if str(groups.get(s)) == tgt_val)
        if len(pair_samples) >= 4 and n_ref >= 2 and n_tgt >= 2:
            for v in valid_views:
                name = v["name"]; tok = _view_short(name)
                raw = v["raw"].loc[:, pair_samples]
                is_tgt = np.array([str(groups.get(s)) == tgt_val for s in pair_samples])
                rows_d = []
                for feat in raw.index:
                    vals = raw.loc[feat].to_numpy(dtype=float)
                    a_ref, a_tgt = vals[~is_tgt], vals[is_tgt]
                    m_ref, m_tgt = float(np.mean(a_ref)), float(np.mean(a_tgt))
                    if np.std(a_ref) == 0 and np.std(a_tgt) == 0:
                        t_stat, p_val = float("nan"), 1.0
                    else:
                        try:
                            tt = stats.ttest_ind(a_tgt, a_ref, equal_var=False)
                            t_stat, p_val = float(tt.statistic), float(tt.pvalue)
                        except Exception:  # noqa: BLE001
                            t_stat, p_val = float("nan"), float("nan")
                    if not np.isfinite(p_val):
                        p_val = 1.0
                    rows_d.append({"feature": str(feat), "mean_reference": m_ref, "mean_target": m_tgt,
                                   "diff": m_tgt - m_ref, "t_stat": t_stat, "p_value": p_val})
                dfd = pd.DataFrame(rows_d)
                dfd["q_value"] = _bh(dfd["p_value"].to_numpy(dtype=float))
                dfd["significant"] = dfd["q_value"] < float(alpha)
                dfd["direction"] = np.where(dfd["significant"] & (dfd["diff"] > 0), "up",
                                            np.where(dfd["significant"] & (dfd["diff"] < 0), "down", "ns"))
                dfd = dfd[["feature", "mean_reference", "mean_target", "diff", "t_stat", "p_value", "q_value", "direction", "significant"]]
                diff_results[name] = dfd
                n_up, n_down = int((dfd["direction"] == "up").sum()), int((dfd["direction"] == "down").sum())
                b.write_table(
                    dfd, LEVEL_DIFF, f"differential_{tok}",
                    title=f"{name} 两组差异检验",
                    caption=f"{name} 视图 {ref_val}(n={n_ref}) vs {tgt_val}(n={n_tgt}) Welch t 检验：{len(dfd)} 特征，q<{alpha:g} 上调 {n_up} 个、下调 {n_down} 个；最大 |diff|={_fmt(dfd['diff'].abs().max(),4)}。",
                )
                top_up = dfd[dfd["diff"] > 0].sort_values(["q_value", "p_value", "feature"], ascending=[True, True, True], kind="mergesort")
                top_down = dfd[dfd["diff"] < 0].sort_values(["q_value", "p_value", "feature"], ascending=[True, True, True], kind="mergesort")
                diff_summary_rows.append({
                    "view": name, "reference": ref_val, "target": tgt_val, "n_reference": n_ref, "n_target": n_tgt,
                    "n_features": int(len(dfd)), "n_up": n_up, "n_down": n_down,
                    "n_significant": int(dfd["significant"].sum()),
                    "top_up_feature": str(top_up.iloc[0]["feature"]) if len(top_up) else "",
                    "top_down_feature": str(top_down.iloc[0]["feature"]) if len(top_down) else "",
                    "top_abs_diff": float(dfd["diff"].abs().max()),
                })
                with _plate() as plt:
                    fig, ax = plt.subplots(figsize=(3.8, 3.0))
                    yy = -np.log10(dfd["p_value"].clip(lower=1e-300).to_numpy(dtype=float))
                    xx = dfd["diff"].to_numpy(dtype=float)
                    cols_v = [palette[1] if d == "up" else palette[0] if d == "down" else theme_colors["muted"]
                              for d in dfd["direction"]]
                    ax.scatter(xx, yy, s=14, c=cols_v, alpha=0.75, linewidths=0)
                    ax.axvline(0, color=theme_colors["muted"], lw=0.6, ls="--")
                    top_lab = dfd.sort_values(["q_value", "p_value", "feature"], ascending=[True, True, True], kind="mergesort").head(5)
                    for _, rw in top_lab.iterrows():
                        ax.annotate(str(rw["feature"])[:14], (rw["diff"], -math.log10(max(float(rw["p_value"]), 1e-300))), fontsize=5.5)
                    ax.set_xlabel(f"diff ({tgt_val} - {ref_val})"); ax.set_ylabel("-log10 p")
                    ax.set_title(f"{name} differential (ref={ref_val}, tgt={tgt_val})")
                    b.save_figure(
                        fig, LEVEL_DIFF, f"volcano_{tok}",
                        title=f"{name} 差异火山图",
                        caption=f"{name} 视图 {ref_val}(n={n_ref}) 与 {tgt_val}(n={n_tgt}) 的 Welch t 检验火山图：{len(dfd)} 特征中 q<{alpha:g} 上调 {n_up}、下调 {n_down}；红=上调、蓝=下调、灰=不显著。",
                        how_to="横轴为组间均值差（target-reference），纵轴为 -log10 p；越靠上方两侧越显著，文字标注 p 最小前 5 个特征。",
                        method="Welch t 检验 + BH q + 火山图",
                        params={"view": name, "reference": ref_val, "target": tgt_val, "n_sig": n_up + n_down},
                    )
            if diff_summary_rows:
                diff_sum_df = pd.DataFrame(diff_summary_rows)
                b.write_table(
                    diff_sum_df, LEVEL_DIFF, "differential_summary",
                    title="各视图差异汇总",
                    caption=f"{n_views} 个视图在 {ref_val}(n={n_ref}) vs {tgt_val}(n={n_tgt}) 比较中：q<{alpha:g} 显著特征合计 {int(diff_sum_df['n_significant'].sum())} 个（上调 {int(diff_sum_df['n_up'].sum())}，下调 {int(diff_sum_df['n_down'].sum())}）。",
                )
            # shared differential across views
            if n_views >= 2 and diff_results:
                shared_rows = []
                for va, vb in pair_list:
                    if va not in diff_results or vb not in diff_results:
                        continue
                    sa = set(diff_results[va].loc[diff_results[va]["significant"], "feature"].astype(str))
                    sb = set(diff_results[vb].loc[diff_results[vb]["significant"], "feature"].astype(str))
                    ov = sa & sb
                    union = sa | sb
                    shared_rows.append({
                        "view_a": va, "view_b": vb, "n_sig_a": len(sa), "n_sig_b": len(sb),
                        "n_overlap": len(ov), "overlap_features": ",".join(sorted(ov)[:20]),
                        "jaccard": len(ov) / len(union) if union else 0.0,
                    })
                shared_df = pd.DataFrame(shared_rows) if shared_rows else _status_table("NOT_APPLICABLE", "no pair")
                b.write_table(
                    shared_df, LEVEL_DIFF, "shared_differential_pairwise",
                    title="视图间共有差异特征交集",
                    caption=f"{len(shared_df)} 个视图对的显著差异特征交集（q<{alpha:g}）：最大交集 {int(shared_df['n_overlap'].max()) if 'n_overlap' in shared_df else 0} 个，Jaccard 最大 {_fmt(shared_df['jaccard'].max() if 'jaccard' in shared_df else float('nan'),4)}。",
                )
                with _plate() as plt:
                    fig, ax = plt.subplots(figsize=(max(3.6, 0.8 * len(shared_rows) + 1.6), 2.8))
                    if shared_rows:
                        labels_s = [f"{_view_short(r['view_a'])}&{_view_short(r['view_b'])}" for r in shared_rows]
                        vals_s = [r["jaccard"] for r in shared_rows]
                        ax.bar(np.arange(len(vals_s)), vals_s, color=palette[2])
                        ax.set_xticks(np.arange(len(vals_s))); ax.set_xticklabels(labels_s, rotation=25, ha="right", fontsize=6)
                        for i, r in enumerate(shared_rows):
                            ax.text(i, r["jaccard"], f"{r['n_overlap']}/{r['n_sig_a'] + r['n_sig_b'] - r['n_overlap']}",
                                    ha="center", va="bottom", fontsize=5.5)
                    ax.set_ylabel("Jaccard of significant features"); ax.set_title("Shared differential features")
                    b.save_figure(
                        fig, LEVEL_DIFF, "shared_differential_bar",
                        title="视图间共有差异特征 Jaccard",
                        caption=f"显著差异特征（q<{alpha:g}）在视图对间的 Jaccard 系数；柱顶标注为交集个数/并集个数。",
                        how_to="横轴为视图对，纵轴为显著差异特征集合的 Jaccard 指数；越高说明两视图差异方向集合越重合。",
                        method="显著差异特征集合交集 + Jaccard 条形图",
                        params={"n_pairs": len(shared_rows), "alpha": alpha},
                    )
            else:
                b.write_table(_status_table("NOT_APPLICABLE", "fewer than two views"),
                              LEVEL_DIFF, "shared_differential_pairwise", title="共有差异特征（不可用）",
                              caption="有效视图少于 2 个，未计算共有差异交集。")
        else:
            not_applicable.append("per-view differential (too few samples per group)")
            b.write_table(_status_table("NOT_APPLICABLE", "need >=4 samples and >=2 per group for Welch tests",
                                        reference=ref_val, target=tgt_val),
                          LEVEL_DIFF, "differential_summary", title="各视图差异（不可用）",
                          caption=f"参考/目标分组 {ref_val}/{tgt_val} 样本数不足（n_ref={n_ref}, n_tgt={n_tgt}），未做差异检验。")
    else:
        not_applicable.append("per-view differential (no usable group labels)")
        b.write_table(_status_table("NOT_APPLICABLE", "no labels with >=2 groups; differential analysis skipped"),
                      LEVEL_DIFF, "differential_summary", title="各视图差异（不可用）",
                      caption="未提供含 ≥2 个分组的样本标签，无法执行分组差异检验与火山图。")

    # ---- differential gene-metabolite interaction network
    interaction_metrics: dict[str, Any] = {}
    va_role = next((v["name"] for v in valid_views if v["role"] == "transcript"), None)
    vb_role = next((v["name"] for v in valid_views if v["role"] == "metabolite"), None)
    if va_role is None:
        va_role = view_names[0] if view_names else None
    if vb_role is None or vb_role == va_role:
        vb_role = next((v for v in view_names if v != va_role), None)
    if (n_views >= 2 and group_levels and len(group_levels) >= 2 and va_role and vb_role
            and va_role in diff_results and vb_role in diff_results):
        da_df = diff_results[va_role]; db_df = diff_results[vb_role]
        def _pick_net_features(ddf: pd.DataFrame, k: int = 10) -> list[str]:
            pool = ddf[ddf["significant"]].copy()
            if len(pool) < 2:
                pool = ddf.copy()
            pool["abs_diff"] = pool["diff"].abs()
            pool = pool[pool["abs_diff"] > 0]
            if pool.empty:
                pool = ddf.copy()
            pool = pool.sort_values(["abs_diff", "q_value", "feature"], ascending=[False, True, True], kind="mergesort")
            return pool["feature"].astype(str).head(k).tolist()
        feats_a = _pick_net_features(da_df, 10)
        feats_b = _pick_net_features(db_df, 10)
        if feats_a and feats_b:
            xa = views_by_name[va_role]["z"].loc[feats_a].to_numpy(dtype=float).T
            xb = views_by_name[vb_role]["z"].loc[feats_b].to_numpy(dtype=float).T
            r_ab, p_ab = _corr_matrix_pair(xa, xb, spearman=False)
            q_ab = _bh(p_ab.ravel()).reshape(p_ab.shape)
            map_a = da_df.set_index("feature")
            map_b = db_df.set_index("feature")
            edge_rows = []
            for i, fa in enumerate(feats_a):
                for j, fb in enumerate(feats_b):
                    dir_a = str(map_a.loc[fa, "direction"]) if fa in map_a.index else "ns"
                    dir_b = str(map_b.loc[fb, "direction"]) if fb in map_b.index else "ns"
                    diff_a = float(map_a.loc[fa, "diff"]) if fa in map_a.index else float("nan")
                    diff_b = float(map_b.loc[fb, "diff"]) if fb in map_b.index else float("nan")
                    pattern = "same" if np.sign(diff_a) == np.sign(diff_b) else "opposite"
                    edge_rows.append({
                        "view_a": va_role, "feature_a": fa, "view_b": vb_role, "feature_b": fb,
                        "pearson_r": float(r_ab[i, j]), "correlation_p": float(p_ab[i, j]),
                        "correlation_q": float(q_ab[i, j]),
                        "feature_a_diff": diff_a, "feature_b_diff": diff_b,
                        "feature_a_direction": dir_a, "feature_b_direction": dir_b,
                        "direction_pattern": pattern,
                        "both_significant": bool(dir_a != "ns" and dir_b != "ns"),
                    })
            edges_df = pd.DataFrame(edge_rows)
            edges_df["abs_r"] = edges_df["pearson_r"].abs()
            edges_df = edges_df.sort_values(["abs_r", "feature_a", "feature_b"], ascending=[False, True, True], kind="mergesort")
            edges_out = edges_df.drop(columns=["abs_r"])
            b.write_table(
                edges_out, LEVEL_DIFF, "interaction_network_edges",
                title="差异特征互作网络边表",
                caption=f"{va_role} 与 {vb_role} 各取 {len(feats_a)}/{len(feats_b)} 个差异/高效应特征，共 {len(edges_out)} 条互作边；|r| 最大 {_fmt(float(edges_df['abs_r'].max()),4)}，同向 {int((edges_df['direction_pattern']=='same').sum())} 条、反向 {int((edges_df['direction_pattern']=='opposite').sum())} 条（{ref_val} vs {tgt_val}）。",
            )
            mat_df = pd.DataFrame(r_ab, columns=feats_b)
            mat_df.insert(0, "feature_a", feats_a)
            b.write_table(
                mat_df, LEVEL_DIFF, "interaction_matrix",
                title="差异特征互作相关矩阵",
                caption=f"{va_role}（{len(feats_a)} 特征）× {vb_role}（{len(feats_b)} 特征）跨视图 Pearson 相关矩阵（n={n_samples}）；矩阵范围 {_fmt(float(r_ab.min()),3)}–{_fmt(float(r_ab.max()),3)}。",
            )
            inter_summary = pd.DataFrame([
                {"metric": "view_a", "value": va_role}, {"metric": "view_b", "value": vb_role},
                {"metric": "n_features_a", "value": len(feats_a)}, {"metric": "n_features_b", "value": len(feats_b)},
                {"metric": "n_edges", "value": int(len(edges_out))},
                {"metric": "n_sig_edges_q05", "value": int((edges_df["correlation_q"] < alpha).sum())},
                {"metric": "max_abs_r", "value": float(edges_df["abs_r"].max())},
                {"metric": "n_same_direction", "value": int((edges_df["direction_pattern"] == "same").sum())},
                {"metric": "n_opposite_direction", "value": int((edges_df["direction_pattern"] == "opposite").sum())},
                {"metric": "n_both_significant", "value": int(edges_df["both_significant"].sum())},
            ])
            b.write_table(
                inter_summary, LEVEL_DIFF, "interaction_summary",
                title="差异互作网络汇总",
                caption=f"{va_role} × {vb_role} 互作网络：{len(feats_a)}×{len(feats_b)} 特征对，最大 |r|={_fmt(float(edges_df['abs_r'].max()),4)}，q<{alpha:g} 边 {int((edges_df['correlation_q'] < alpha).sum())} 条；分组 {ref_val} vs {tgt_val}。",
            )
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(5.4, 4.4))
                y_a = np.linspace(0, 1, len(feats_a)) if len(feats_a) > 1 else np.array([0.5])
                y_b = np.linspace(0, 1, len(feats_b)) if len(feats_b) > 1 else np.array([0.5])
                pos_a = {f: (0.0, y_a[i]) for i, f in enumerate(feats_a)}
                pos_b = {f: (1.0, y_b[i]) for i, f in enumerate(feats_b)}
                show_edges = edges_df.head(60)
                for _, er in show_edges.iterrows():
                    x0, y0 = pos_a[er["feature_a"]]; x1, y1 = pos_b[er["feature_b"]]
                    col = palette[1] if er["pearson_r"] >= 0 else palette[0]
                    ax.plot([x0, x1], [y0, y1], color=col, lw=0.35 + 2.4 * abs(float(er["pearson_r"])), alpha=0.55)
                dir_color = {"up": palette[1], "down": palette[0], "ns": theme_colors["muted"]}
                deg_a = show_edges.groupby("feature_a").size().to_dict()
                deg_b = show_edges.groupby("feature_b").size().to_dict()
                for i, f in enumerate(feats_a):
                    ax.scatter([0.0], [y_a[i]], s=34 + 5 * deg_a.get(f, 0),
                               color=dir_color.get(str(map_a.loc[f, "direction"]) if f in map_a.index else "ns", theme_colors["muted"]),
                               zorder=3, edgecolor="white", linewidth=0.5)
                    ax.text(-0.03, y_a[i], str(f)[:22], ha="right", va="center", fontsize=5.5)
                for j, f in enumerate(feats_b):
                    ax.scatter([1.0], [y_b[j]], s=34 + 5 * deg_b.get(f, 0),
                               color=dir_color.get(str(map_b.loc[f, "direction"]) if f in map_b.index else "ns", theme_colors["muted"]),
                               zorder=3, edgecolor="white", linewidth=0.5)
                    ax.text(1.03, y_b[j], str(f)[:22], ha="left", va="center", fontsize=5.5)
                ax.set_xlim(-0.48, 1.48); ax.set_ylim(-0.05, 1.05)
                ax.set_xticks([0, 1]); ax.set_xticklabels([va_role[:20], vb_role[:20]], fontsize=8)
                ax.set_yticks([])
                ax.set_title(f"Differential interaction network ({len(show_edges)} edges)")
                b.save_figure(
                    fig, LEVEL_DIFF, "interaction_network",
                    title="差异基因-代谢物互作网络",
                    caption=f"{va_role} 与 {vb_role} 差异特征互作网络：节点颜色按差异方向（红=up、蓝=down、灰=ns，{ref_val} vs {tgt_val}），边红/蓝表示正/负相关，线宽=|r|；展示 {len(show_edges)} 条边，最大 |r|={_fmt(float(edges_df['abs_r'].max()),4)}。",
                    how_to="左/右两列为两个视图的特征节点；连线表示跨组学相关，粗线为强相关；结合节点差异方向可筛选同向/反向的候选互作对。",
                    method="分组 Welch 差异方向 + 跨视图 Pearson 相关 + 二分网络图",
                    params={"view_a": va_role, "view_b": vb_role, "n_edges": int(len(show_edges)),
                            "reference": ref_val, "target": tgt_val},
                )
                fig, ax = plt.subplots(figsize=(4.8, 4.3))
                im = ax.imshow(r_ab, cmap=cmap_div, vmin=-1, vmax=1, aspect="auto", interpolation="nearest")
                ax.set_xticks(range(len(feats_b))); ax.set_xticklabels([str(x)[:14] for x in feats_b], rotation=90, fontsize=6)
                ax.set_yticks(range(len(feats_a))); ax.set_yticklabels([str(x)[:16] for x in feats_a], fontsize=6)
                ax.set_xlabel(vb_role); ax.set_ylabel(va_role)
                ax.set_title("Differential feature interaction matrix")
                fig.colorbar(im, ax=ax, shrink=0.78, label="Pearson r")
                b.save_figure(
                    fig, LEVEL_DIFF, "interaction_heatmap",
                    title="差异特征互作相关热图",
                    caption=f"{va_role} 差异特征（{len(feats_a)}）与 {vb_role} 差异特征（{len(feats_b)}）跨样本相关热图（n={n_samples}）；范围 {_fmt(float(r_ab.min()),3)}–{_fmt(float(r_ab.max()),3)}，分组 {ref_val} vs {tgt_val}。",
                    how_to="行/列分别为两视图差异特征，颜色红为正相关、蓝为负相关；强相关格子对应潜在互作候选。",
                    method="差异特征选择 + Pearson 相关热图",
                    params={"view_a": va_role, "view_b": vb_role, "n_samples": n_samples},
                )
            interaction_metrics = {"view_a": va_role, "view_b": vb_role,
                                   "n_edges": int(len(edges_out)), "max_abs_r": float(edges_df["abs_r"].max())}
        else:
            not_applicable.append("interaction network (no features)")
            b.write_table(_status_table("NOT_APPLICABLE", "no differential features selected"),
                          LEVEL_DIFF, "interaction_summary", title="差异互作网络（不可用）",
                          caption="未能选出足够的差异特征，未构建互作网络。")
    else:
        reason = ("labels with >=2 groups and differential results are required" if not group_levels
                  else "need at least two valid views with differential results")
        not_applicable.append("differential gene-metabolite interaction network")
        b.write_table(_status_table("NOT_APPLICABLE", reason),
                      LEVEL_DIFF, "interaction_summary", title="差异互作网络（不可用）",
                      caption="缺少分组标签或有效视图/差异结果，无法构建结合分组差异方向的基因-代谢物互作网络；已诚实降级。")

    # ---- common pathway mapping (gene set intersection)
    pathway_metrics: dict[str, Any] = {}
    gmt_path = _find_gmt(package)
    gmt_sets = _parse_gmt(gmt_path) if gmt_path is not None else []
    gmt_source = gmt_path.name if gmt_path is not None else "missing"
    pathway_enr: dict[str, pd.DataFrame] = {}
    coverage_rows = []
    if gmt_sets:
        union_genes = set()
        for _, gs in gmt_sets:
            union_genes |= gs
        for v in valid_views:
            name = v["name"]; tok = _view_short(name)
            feats = [str(f) for f in v["raw"].index]
            mapped = [f for f in feats if f in union_genes]
            n_mapped = len(mapped)
            sets_hit = sum(1 for _, gs in gmt_sets if any(f in gs for f in mapped)) if n_mapped else 0
            status = "ok" if (n_mapped >= 5 and sets_hit >= 1) else "insufficient_mapping"
            coverage_rows.append({
                "view": name, "role": v["role"], "n_features": len(feats),
                "n_mapped_features": n_mapped, "frac_mapped": n_mapped / max(len(feats), 1),
                "n_sets_hit": int(sets_hit), "status": status,
            })
            if status != "ok":
                continue
            mapped_set = set(mapped)
            if name in diff_results:
                ddf = diff_results[name]
                sig_feats = [f for f in ddf.loc[ddf["significant"], "feature"].astype(str) if f in mapped_set]
                if len(sig_feats) >= 2:
                    sel_feats = sig_feats
                    sel_type = "significant_q"
                else:
                    pool = ddf[ddf["feature"].astype(str).isin(mapped_set)].copy()
                    pool["abs_diff"] = pool["diff"].abs()
                    pool = pool.sort_values(["abs_diff", "q_value", "feature"], ascending=[False, True, True], kind="mergesort")
                    k_sel = min(50, max(10, int(round(0.10 * n_mapped))))
                    sel_feats = pool["feature"].astype(str).head(min(k_sel, len(pool))).tolist()
                    sel_type = "exploratory_top_abs_diff"
                diff_map = dict(zip(ddf["feature"].astype(str), ddf["diff"].astype(float)))
            else:
                raw_var = v["raw"].loc[mapped].var(axis=1, ddof=1).fillna(0.0)
                order_var = sorted(mapped, key=lambda f: (-float(raw_var.loc[f]), f))
                k_sel = min(50, max(10, int(round(0.10 * n_mapped))))
                sel_feats = order_var[: min(k_sel, len(order_var))]
                sel_type = "top_variance_no_labels"
                diff_map = {}
            sel_set = set(sel_feats)
            n_sel = len(sel_set)
            rows_e = []
            for set_id, gs in gmt_sets:
                gs_in = gs & mapped_set
                n_set = len(gs_in)
                if n_set < 1:
                    rows_e.append({"set_id": set_id, "n_set_in_view": 0, "n_selected": n_sel,
                                   "n_selected_total": n_sel, "overlap": 0, "expected": 0.0,
                                   "fold_enrichment": float("nan"), "p_value": 1.0,
                                   "selection_type": sel_type, "mean_diff": float("nan")})
                    continue
                overlap = len(sel_set & gs_in)
                expected = n_sel * n_set / n_mapped
                p_val = float(hypergeom.sf(overlap - 1, n_mapped, n_set, n_sel)) if n_sel > 0 else 1.0
                fold = (overlap / n_sel) / (n_set / n_mapped) if n_sel > 0 else float("nan")
                diffs_set = [diff_map[f] for f in gs_in if f in diff_map and np.isfinite(diff_map[f])]
                rows_e.append({"set_id": set_id, "n_set_in_view": n_set, "n_selected": n_sel,
                               "n_selected_total": n_sel, "overlap": overlap, "expected": expected,
                               "fold_enrichment": fold, "p_value": p_val,
                               "selection_type": sel_type,
                               "mean_diff": float(np.mean(diffs_set)) if diffs_set else float("nan")})
            enr = pd.DataFrame(rows_e)
            enr["q_value"] = _bh(enr["p_value"].to_numpy(dtype=float))
            enr = enr.sort_values(["q_value", "p_value", "set_id"], kind="mergesort")
            pathway_enr[name] = enr
            b.write_table(
                enr, LEVEL_ENRICH, f"pathway_enrichment_{tok}",
                title=f"{name} 通路映射富集",
                caption=f"{name} 视图 {n_mapped}/{len(feats)} 个特征映射到 {gmt_source}（{len(gmt_sets)} 集合）；选取 {n_sel} 个特征（{sel_type}），超几何富集 q<{alpha:g} 的集合 {int((enr['q_value'] < alpha).sum())} 个。",
            )
        cov_df = pd.DataFrame(coverage_rows) if coverage_rows else _status_table("NOT_APPLICABLE", "no views")
        b.write_table(
            cov_df, LEVEL_DIFF, "pathway_mapping_coverage",
            title="通路映射覆盖",
            caption=f"{len(valid_views)} 个视图中映射到 {gmt_source} 的特征比例：" + "，".join(
                f"{r['view']} {r['n_mapped_features']}/{r['n_features']}（{_pct(100*r['frac_mapped'])}）"
                for r in coverage_rows) + "。",
        )
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(max(3.6, 0.8 * len(coverage_rows) + 1.6), 2.8))
            if coverage_rows:
                labels_c = [_view_short(r["view"]) for r in coverage_rows]
                vals_c = [r["frac_mapped"] * 100 for r in coverage_rows]
                ax.bar(np.arange(len(vals_c)), vals_c, color=palette[0])
                ax.set_xticks(np.arange(len(vals_c))); ax.set_xticklabels(labels_c, rotation=20, ha="right", fontsize=7)
                for i, r in enumerate(coverage_rows):
                    ax.text(i, r["frac_mapped"] * 100, f"{r['n_mapped_features']}", ha="center", va="bottom", fontsize=6)
            ax.set_ylabel("Mapped features (%)"); ax.set_ylim(0, 105)
            ax.set_title(f"Pathway mapping coverage ({gmt_source})")
            b.save_figure(
                fig, LEVEL_DIFF, "pathway_mapping_coverage",
                title="各视图通路基因集映射覆盖率",
                caption=f"各视图特征与 {gmt_source} 基因并集重叠比例；最高覆盖 {_pct(100*max([r['frac_mapped'] for r in coverage_rows], default=0.0))}，柱顶数字为映射特征数。",
                how_to="横轴为视图，纵轴为可映射到通路基因集的特征比例；比例低说明该视图特征命名空间与基因符号不一致，通路映射受限。",
                method="特征符号与 GMT 基因并集求交",
                params={"gmt": gmt_source, "n_sets": len(gmt_sets),
                        "coverage": {r["view"]: r["n_mapped_features"] for r in coverage_rows}},
            )
        mappable = list(pathway_enr.keys())
        if len(mappable) >= 2:
            merged = None
            for name in mappable:
                tok = _view_short(name)
                sub = pathway_enr[name][["set_id", "n_set_in_view", "overlap", "fold_enrichment",
                                         "p_value", "q_value", "mean_diff"]].rename(columns={
                    "n_set_in_view": f"n_set_{tok}", "overlap": f"overlap_{tok}",
                    "fold_enrichment": f"fold_{tok}", "p_value": f"p_{tok}",
                    "q_value": f"q_{tok}", "mean_diff": f"mean_diff_{tok}",
                })
                merged = sub if merged is None else merged.merge(sub, on="set_id", how="outer")
            q_cols = [f"q_{_view_short(nm)}" for nm in mappable]
            merged["n_views_q_significant"] = sum((merged[c].fillna(1.0) < alpha).astype(int) for c in q_cols)
            merged["min_q"] = merged[q_cols].min(axis=1)
            merged["shared_significant"] = merged["n_views_q_significant"] == len(mappable)
            merged = merged.sort_values(["n_views_q_significant", "min_q", "set_id"],
                                        ascending=[False, True, True], kind="mergesort")
            b.write_table(
                merged, LEVEL_ENRICH, "common_pathways",
                title="跨视图共同通路映射",
                caption=f"{len(mappable)} 个可映射视图的 {len(merged)} 个共同 Hallmark 集合富集结果；所有视图均 q<{alpha:g} 的共有显著通路 {int(merged['shared_significant'].sum())} 个，至少 2 个视图显著 {int((merged['n_views_q_significant'] >= 2).sum())} 个。",
            )
            status_common = pd.DataFrame([{
                "status": "ok", "n_mappable_views": len(mappable),
                "mappable_views": ",".join(mappable), "n_sets": int(len(merged)),
                "n_shared_significant": int(merged["shared_significant"].sum()),
                "alpha": float(alpha), "gmt": gmt_source,
            }])
            b.write_table(
                status_common, LEVEL_ENRICH, "common_pathway_status",
                title="共同通路映射状态",
                caption=f"共同通路映射完成：{len(mappable)} 个视图可映射，{len(merged)} 个集合，共有显著 {int(merged['shared_significant'].sum())} 个（q<{alpha:g}）。",
            )
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(4.8, 4.8))
                hm = merged.head(20)
                mat_q = np.column_stack([-np.log10(hm[c].fillna(1.0).clip(1e-300, 1.0).to_numpy(dtype=float)) for c in q_cols])
                im = ax.imshow(mat_q, cmap=cmap_seq, aspect="auto", interpolation="nearest")
                ax.set_yticks(range(len(hm)))
                ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:30] for s in hm["set_id"]], fontsize=6)
                ax.set_xticks(range(len(mappable)))
                ax.set_xticklabels([_view_short(nm) for nm in mappable], rotation=20, ha="right", fontsize=7)
                ax.set_title("Common pathway enrichment (-log10 q)")
                fig.colorbar(im, ax=ax, shrink=0.75, label="-log10 q")
                b.save_figure(
                    fig, LEVEL_ENRICH, "common_pathway_heatmap",
                    title="跨视图共同通路富集热图",
                    caption=f"按多视图显著数与最小 q 取前 {len(hm)} 个 Hallmark 集合，展示 {len(mappable)} 个视图各自 -log10 q；共有显著通路 {int(merged['shared_significant'].sum())} 个。",
                    how_to="行=Hallmark 集合，列=可映射视图；颜色越深富集越显著，多列同时深色即为共同通路候选。",
                    method="超几何富集 q 值 -log10 变换热图",
                    params={"n_views": len(mappable), "n_sets_shown": len(hm)},
                )
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                nm_a, nm_b = mappable[0], mappable[1]
                tok_a, tok_b = _view_short(nm_a), _view_short(nm_b)
                ex = merged.dropna(subset=[f"mean_diff_{tok_a}", f"mean_diff_{tok_b}"])
                if len(ex) >= 2:
                    xv = ex[f"mean_diff_{tok_a}"].to_numpy(dtype=float)
                    yv = ex[f"mean_diff_{tok_b}"].to_numpy(dtype=float)
                    xlabel, ylabel = f"Mean diff ({nm_a})", f"Mean diff ({nm_b})"
                    rho_sc = _spearman(xv, yv)
                    for _, rw in ex.head(5).iterrows():
                        ax.annotate(str(rw["set_id"]).replace("HALLMARK_", "")[:18],
                                    (rw[f"mean_diff_{tok_a}"], rw[f"mean_diff_{tok_b}"]), fontsize=5.5)
                else:
                    xv = ex[f"fold_{tok_a}"].fillna(0).to_numpy(dtype=float) if len(ex) else np.array([0.0, 0.0])
                    yv = ex[f"fold_{tok_b}"].fillna(0).to_numpy(dtype=float) if len(ex) else np.array([0.0, 0.0])
                    xlabel, ylabel = f"Fold enrichment ({nm_a})", f"Fold enrichment ({nm_b})"
                    rho_sc = _spearman(xv, yv) if len(xv) > 1 else float("nan")
                ax.scatter(xv, yv, s=16, color=palette[2], alpha=0.75, linewidths=0)
                ax.axhline(0, color=theme_colors["muted"], lw=0.6, ls="--")
                ax.axvline(0, color=theme_colors["muted"], lw=0.6, ls="--")
                ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
                ax.set_title(f"Common pathway effects (rho={_fmt(rho_sc,2)})")
                b.save_figure(
                    fig, LEVEL_ENRICH, "common_pathway_scatter",
                    title="跨视图共同通路效应散点",
                    caption=f"{nm_a} 与 {nm_b} 两视图共同通路均值差散点（{len(ex)} 个集合，Spearman rho={_fmt(rho_sc,4)}）；标注多视图同时显著的前 5 个集合。",
                    how_to="每个点为 Hallmark 集合，横/纵轴为两视图中的平均差异方向；同象限聚集表示通路效应方向一致。",
                    method="路径富集效应（mean_diff/fold）跨视图散点",
                    params={"view_a": nm_a, "view_b": nm_b, "n_sets": int(len(ex))},
                )
            pathway_metrics = {
                "n_mappable_views": len(mappable), "mappable_views": mappable,
                "n_shared_significant": int(merged["shared_significant"].sum()),
                "n_sets_common": int(len(merged)),
            }
        else:
            status_common = pd.DataFrame([{
                "status": "NOT_APPLICABLE" if len(mappable) < 2 else "ok",
                "reason": "need >=2 views with >=5 mapped features to compare common pathways",
                "n_mappable_views": len(mappable), "mappable_views": ",".join(mappable),
                "alpha": float(alpha), "gmt": gmt_source,
            }])
            b.write_table(
                status_common, LEVEL_ENRICH, "common_pathway_status",
                title="共同通路映射状态",
                caption=f"可映射视图数={len(mappable)}（需要 ≥2 个且每个 ≥5 个映射特征），未比较跨视图共同通路；缺失如实说明。",
            )
            b.write_table(
                _status_table("NOT_APPLICABLE", f"only {len(mappable)} mappable view(s)"),
                LEVEL_ENRICH, "common_pathways", title="跨视图共同通路（不可用）",
                caption="可映射到 Hallmark 的视图不足 2 个，未计算共同通路表。",
            )
    else:
        not_applicable.append("common pathway mapping (no GMT)")
        b.write_table(_status_table("NOT_APPLICABLE", "no GMT pathway file found"),
                      LEVEL_DIFF, "pathway_mapping_coverage", title="通路映射覆盖（不可用）",
                      caption="未找到 GMT 基因集文件，未进行通路映射。")
        b.write_table(_status_table("NOT_APPLICABLE", "no GMT pathway file found"),
                      LEVEL_ENRICH, "common_pathway_status", title="共同通路映射状态",
                      caption="缺少基因集通路文件，共同通路映射不可用。")

    # ---- WGCNA-style multi-omics co-expression modules + phenotype association
    wgcna_out: dict[str, Any] | None = None
    if n_samples >= 3 and n_views >= 1:
        sel_feat_keys: list[str] = []
        sel_views: list[str] = []
        sel_labels: list[str] = []
        cols_z = []
        for v in valid_views:
            name = v["name"]; raw = v["raw"]; z = v["z"]
            feats = _top_variable_features(raw, min(40, raw.shape[0]))
            for f in feats:
                sel_feat_keys.append(f"{name}::{f}")
                sel_views.append(name)
                sel_labels.append(f)
                cols_z.append(z.loc[f].to_numpy(dtype=float))
        if len(sel_feat_keys) >= 4:
            F = np.column_stack(cols_z)  # samples x features
            S = (F.T @ F) / max(n_samples - 1, 1)
            S = np.clip(S, -1.0, 1.0)
            np.fill_diagonal(S, 1.0)
            D = np.clip(1.0 - S, 0.0, 2.0)
            np.fill_diagonal(D, 0.0)
            k_mod = int(min(6, max(2, round(math.sqrt(len(sel_feat_keys)) / 2.0))))
            if len(sel_feat_keys) < k_mod:
                k_mod = max(1, len(sel_feat_keys))
            try:
                link = linkage(squareform(D, checks=False), method="average")
                raw_cl = fcluster(link, t=k_mod, criterion="maxclust")
                uniq = list(dict.fromkeys(raw_cl.tolist()))
                order_mod = sorted(uniq, key=lambda c: (-int(np.sum(raw_cl == c)), int(c)))
                remap_mod = {old: new for new, old in enumerate(order_mod)}
                mods = np.array([f"M{remap_mod[c] + 1}" for c in raw_cl])
                module_names = [f"M{i + 1}" for i in range(len(order_mod))]
                eigengenes = np.zeros((n_samples, len(module_names)), dtype=float)
                eig_var_pct = np.zeros(len(module_names), dtype=float)
                feat_loading = np.zeros(len(sel_feat_keys), dtype=float)
                for m_idx, m_name in enumerate(module_names):
                    idx_m = np.where(mods == m_name)[0]
                    sub = F[:, idx_m]
                    if idx_m.size >= 2:
                        u_m, d_m, vt_m = np.linalg.svd(sub, full_matrices=False)
                        load_m = vt_m[0, :]
                        if load_m[int(np.argmax(np.abs(load_m)))] < 0:
                            load_m = -load_m; u_m[:, 0] = -u_m[:, 0]
                        eig = u_m[:, 0] * d_m[0]
                        feat_loading[idx_m] = load_m
                        eig_var_pct[m_idx] = (d_m[0] ** 2 / np.sum(d_m ** 2) * 100.0) if len(d_m) else 0.0
                    else:
                        vec = sub[:, 0]
                        sd_v = vec.std(ddof=1) or 1.0
                        eig = (vec - vec.mean()) / sd_v
                        feat_loading[idx_m] = 1.0
                        eig_var_pct[m_idx] = 100.0
                    eigengenes[:, m_idx] = eig
                # traits
                trait_source = "labels"
                trait_samples = common_samples
                trait_df = pd.DataFrame(index=common_samples)
                if groups is not None and group_levels:
                    labeled = [s for s in common_samples if pd.notna(groups.get(s))]
                    if len(labeled) >= 4:
                        trait_samples = labeled
                        for g in group_levels:
                            trait_df[f"group_{_safe_token(g, 18)}"] = [
                                1.0 if (pd.notna(groups.get(s)) and str(groups.get(s)) == g) else 0.0
                                for s in common_samples
                            ]
                        if label_info is not None:
                            ldf = label_info.get("df")
                            for tc in trait_cols:
                                if ldf is not None and tc in ldf.columns:
                                    vals_t = pd.to_numeric(ldf[tc].reindex(common_samples), errors="coerce")
                                    if vals_t.notna().sum() >= 4:
                                        trait_df[str(tc)] = vals_t.astype(float).to_numpy()
                    else:
                        trait_samples = common_samples
                if trait_source == "labels" and trait_df.shape[1] == 0:
                    trait_source = "joint_pcs_no_labels"
                if trait_source == "joint_pcs_no_labels":
                    mofa_tmp = _mofa_svd(valid_views)
                    k_tr = min(3, mofa_tmp["scores"].shape[1])
                    trait_df = pd.DataFrame(index=common_samples)
                    for c in range(k_tr):
                        trait_df[f"joint_PC{c + 1}"] = mofa_tmp["scores"][:, c]
                    trait_samples = common_samples
                trait_df = trait_df.reindex(trait_samples)
                trait_df.insert(0, "sample", trait_samples)
                eig_df = pd.DataFrame(eigengenes, columns=module_names)
                eig_df.insert(0, "sample", common_samples)
                # module trait association on trait_samples
                idx_tr = [common_samples.index(s) for s in trait_samples]
                eig_tr = eigengenes[idx_tr, :]
                trait_names = [c for c in trait_df.columns if c != "sample"]
                assoc_rows = []
                if trait_names:
                    for m_idx, m_name in enumerate(module_names):
                        e_vec = eig_tr[:, m_idx]
                        for t_name in trait_names:
                            t_vec = pd.to_numeric(trait_df[t_name], errors="coerce").to_numpy(dtype=float)
                            r_val = _pearson(e_vec, t_vec)
                            p_val = _p_from_r(r_val, len(trait_samples))
                            assoc_rows.append({"module": m_name, "trait": t_name, "r": r_val,
                                               "p_value": p_val, "n_samples": len(trait_samples)})
                assoc_df = pd.DataFrame(assoc_rows) if assoc_rows else pd.DataFrame(
                    [{"module": module_names[0], "trait": "NA", "r": float("nan"), "p_value": float("nan"), "n_samples": len(trait_samples)}])
                if len(assoc_df) > 1:
                    assoc_df["q_value"] = _bh(assoc_df["p_value"].to_numpy(dtype=float))
                else:
                    assoc_df["q_value"] = assoc_df["p_value"]
                assoc_df["significant"] = assoc_df["q_value"] < float(alpha)
                assoc_df = assoc_df[["module", "trait", "r", "p_value", "q_value", "significant", "n_samples"]]
                # tables
                feat_mod_df = pd.DataFrame({
                    "view": sel_views, "feature": sel_labels, "module": mods,
                    "eigengene_loading": feat_loading,
                }).sort_values(["module", "view", "feature"], kind="mergesort")
                b.write_table(
                    feat_mod_df, LEVEL_DIFF, "wgcna_feature_modules",
                    title="WGCNA 风格特征模块归属",
                    caption=f"每视图取前 40 个高变特征（共 {len(feat_mod_df)} 个），按跨样本相关距离层次聚类切为 {len(module_names)} 个模块（平均连接），并给出模块特征向量载荷。",
                )
                b.write_table(
                    eig_df, LEVEL_DIFF, "wgcna_module_eigengenes",
                    title="模块特征向量（eigengene）",
                    caption=f"{len(module_names)} 个模块在 {n_samples} 个共同样本上的第一主成分特征向量（已符号对齐）；模块特征向量方差解释均值 {_fmt(float(eig_var_pct.mean()),2)}%。",
                )
                b.write_table(
                    trait_df, LEVEL_DIFF, "wgcna_traits",
                    title="WGCNA 表型/性状矩阵",
                    caption=f"用于模块-表型关联的 {len(trait_names)} 个性状（来源：{trait_source}），覆盖 {len(trait_samples)} 个样本；数值已按原始标签编码/联合主成分得分。",
                )
                b.write_table(
                    assoc_df, LEVEL_DIFF, "wgcna_module_trait_association",
                    title="WGCNA 模块-表型关联",
                    caption=f"{len(module_names)} 模块 × {len(trait_names)} 性状 = {len(assoc_df)} 个相关检验（n={len(trait_samples)} 样本），BH q<{alpha:g} 显著 {int(assoc_df['significant'].sum())} 对；最大 |r|={_fmt(assoc_df['r'].abs().max(),4)}。",
                )
                mod_summary_rows = []
                for m_idx, m_name in enumerate(module_names):
                    idx_m = np.where(mods == m_name)[0]
                    views_m = pd.Series([sel_views[i] for i in idx_m]).value_counts().to_dict()
                    top_f = sorted(idx_m.tolist(), key=lambda i: (-abs(float(feat_loading[i])), sel_feat_keys[i]))[:5]
                    sub_a = assoc_df[assoc_df["module"] == m_name].copy()
                    sub_a["abs_r"] = sub_a["r"].abs()
                    top_tr = sub_a.sort_values(["q_value", "abs_r", "trait"], ascending=[True, False, True], kind="mergesort").head(1)
                    mod_summary_rows.append({
                        "module": m_name, "n_features": int(len(idx_m)),
                        "n_views": len(views_m),
                        "view_composition": ";".join(f"{k}:{v}" for k, v in sorted(views_m.items())),
                        "variance_explained_pct": float(eig_var_pct[m_idx]),
                        "top_features": ",".join(sel_labels[i] for i in top_f),
                        "top_trait": str(top_tr.iloc[0]["trait"]) if len(top_tr) else "",
                        "top_r": float(top_tr.iloc[0]["r"]) if len(top_tr) else float("nan"),
                        "top_q": float(top_tr.iloc[0]["q_value"]) if len(top_tr) else float("nan"),
                    })
                mod_summary_df = pd.DataFrame(mod_summary_rows)
                b.write_table(
                    mod_summary_df, LEVEL_DIFF, "wgcna_module_summary",
                    title="WGCNA 模块汇总",
                    caption=f"{len(module_names)} 个跨组学模块的规模、视图组成、特征向量方差解释与最强表型关联；最大 |top_r|={_fmt(mod_summary_df['top_r'].abs().max(),4)}。",
                )
                with _plate() as plt:
                    fig, ax = plt.subplots(figsize=(5.0, 2.8))
                    try:
                        from scipy.cluster.hierarchy import dendrogram
                        dendrogram(link, no_labels=True, ax=ax, color_threshold=0.7 * float(link[:, 2].max()))
                    except Exception:  # noqa: BLE001
                        ax.plot(np.arange(len(sel_feat_keys)), np.zeros(len(sel_feat_keys)), "|")
                    ax.set_title(f"Feature dendrogram ({len(sel_feat_keys)} features)")
                    ax.set_ylabel("Distance (1 - r)")
                    b.save_figure(
                        fig, LEVEL_DIFF, "wgcna_dendrogram",
                        title="WGCNA 风格特征聚类树",
                        caption=f"{len(sel_feat_keys)} 个跨视图高变特征基于 1-Pearson 相关距离的平均连接层次聚类，切为 {len(module_names)} 个模块（模块大小 {', '.join(f'{m}:{int(np.sum(mods==m))}' for m in module_names)}）。",
                        how_to="横轴为特征，纵轴为 1-r 距离；分支低的特征共表达/共变化强，彩色分支大致对应模块。",
                        method="特征间 Pearson 相关 + 1-r 距离 + 平均连接层次聚类",
                        params={"n_features": len(sel_feat_keys), "k_modules": len(module_names)},
                    )
                    fig, ax = plt.subplots(figsize=(5.0, 3.0))
                    hm_e = (eigengenes.T - eigengenes.T.mean(axis=1, keepdims=True)) / np.where(
                        eigengenes.T.std(axis=1, keepdims=True) == 0, 1, eigengenes.T.std(axis=1, keepdims=True))
                    im = ax.imshow(hm_e, aspect="auto", cmap=cmap_div, vmin=-2.5, vmax=2.5, interpolation="nearest")
                    ax.set_yticks(range(len(module_names))); ax.set_yticklabels(module_names, fontsize=7)
                    ax.set_xticks([]); ax.set_xlabel("Samples"); ax.set_ylabel("Module eigengene")
                    ax.set_title("Module eigengene profiles")
                    fig.colorbar(im, ax=ax, shrink=0.75, label="Row z-score")
                    b.save_figure(
                        fig, LEVEL_DIFF, "wgcna_eigengene_heatmap",
                        title="模块特征向量热图",
                        caption=f"{len(module_names)} 个模块特征向量在 {n_samples} 个样本上的行标准化热图；平均方差解释 {_fmt(float(eig_var_pct.mean()),2)}%。",
                        how_to="每行一个模块的特征向量（PC1），颜色表示相对该模块均值的标准化得分；同色块对应样本在模块上的协同高低。",
                        method="模块 PC1 特征向量 + 行 z 分数热图",
                        params={"n_modules": len(module_names), "n_samples": n_samples},
                    )
                    if trait_names:
                        mat_r = assoc_df.pivot(index="module", columns="trait", values="r").reindex(index=module_names, columns=trait_names)
                        fig, ax = plt.subplots(figsize=(max(3.8, 0.7 * len(trait_names) + 2.0), max(2.8, 0.45 * len(module_names) + 1.4)))
                        im = ax.imshow(mat_r.to_numpy(dtype=float), aspect="auto", cmap=cmap_div, vmin=-1, vmax=1, interpolation="nearest")
                        ax.set_xticks(range(len(trait_names))); ax.set_xticklabels([str(t)[:16] for t in trait_names], rotation=35, ha="right", fontsize=6)
                        ax.set_yticks(range(len(module_names))); ax.set_yticklabels(module_names, fontsize=7)
                        for i_m in range(len(module_names)):
                            for j_t in range(len(trait_names)):
                                val = mat_r.iloc[i_m, j_t]
                                ax.text(j_t, i_m, _fmt(val, 2), ha="center", va="center", fontsize=5.5)
                        ax.set_title("Module-trait correlation")
                        fig.colorbar(im, ax=ax, shrink=0.78, label="Pearson r")
                        b.save_figure(
                            fig, LEVEL_DIFF, "wgcna_module_trait_heatmap",
                            title="模块-表型关联热图",
                            caption=f"{len(module_names)} 模块 × {len(trait_names)} 性状 Pearson 相关热图（n={len(trait_samples)} 样本，性状来源={trait_source}）；最大 |r|={_fmt(assoc_df['r'].abs().max(),4)}。",
                            how_to="行=共表达模块，列=表型/分组/数值性状；红/蓝表示正/负相关，格内数字为 r。",
                            method="模块特征向量 vs 性状 Pearson 相关 + BH q",
                            params={"n_modules": len(module_names), "n_traits": len(trait_names), "trait_source": trait_source},
                        )
                        mat_q = assoc_df.pivot(index="module", columns="trait", values="q_value").reindex(index=module_names, columns=trait_names)
                        mat_neg = -np.log10(np.clip(mat_q.to_numpy(dtype=float), 1e-300, 1.0))
                        fig, ax = plt.subplots(figsize=(max(3.8, 0.7 * len(trait_names) + 2.0), max(2.8, 0.45 * len(module_names) + 1.4)))
                        im = ax.imshow(mat_neg, aspect="auto", cmap=cmap_seq, interpolation="nearest")
                        ax.set_xticks(range(len(trait_names))); ax.set_xticklabels([str(t)[:16] for t in trait_names], rotation=35, ha="right", fontsize=6)
                        ax.set_yticks(range(len(module_names))); ax.set_yticklabels(module_names, fontsize=7)
                        ax.set_title("Module-trait significance (-log10 q)")
                        fig.colorbar(im, ax=ax, shrink=0.78, label="-log10 q")
                        b.save_figure(
                            fig, LEVEL_DIFF, "wgcna_module_trait_q_heatmap",
                            title="模块-表型关联显著性热图",
                            caption=f"{len(module_names)} 模块 × {len(trait_names)} 性状的 BH q 值 -log10 变换热图；q<{alpha:g} 显著 {int(assoc_df['significant'].sum())} 对（n={len(trait_samples)}）。",
                            how_to="颜色越深表示该模块-表型关联越显著（q 越小）；可用于筛选与分组/表型最相关的模块。",
                            method="Pearson 相关 BH q -log10 热图",
                            params={"n_modules": len(module_names), "n_traits": len(trait_names)},
                        )
                    view_comp_mat = np.zeros((len(module_names), n_views), dtype=float)
                    for m_idx, m_name in enumerate(module_names):
                        idx_m = np.where(mods == m_name)[0]
                        for v_idx, vname in enumerate(view_names):
                            view_comp_mat[m_idx, v_idx] = sum(1 for i in idx_m if sel_views[i] == vname)
                    fig, ax = plt.subplots(figsize=(4.6, 3.0))
                    bottom = np.zeros(len(module_names))
                    for v_idx, vname in enumerate(view_names):
                        vals_v = view_comp_mat[:, v_idx]
                        ax.bar(np.arange(len(module_names)), vals_v, bottom=bottom,
                               color=palette[v_idx % len(palette)], label=_view_short(vname), width=0.7)
                        bottom += vals_v
                    ax.set_xticks(range(len(module_names))); ax.set_xticklabels(module_names, fontsize=7)
                    ax.set_ylabel("Feature count"); ax.set_title("Module composition across views")
                    _safe_legend(ax, fontsize=6)
                    b.save_figure(
                        fig, LEVEL_DIFF, "wgcna_module_composition",
                        title="模块跨视图组成堆叠图",
                        caption=f"{len(module_names)} 个模块在 {n_views} 个视图中的高变特征数量构成（总特征 {len(sel_feat_keys)}）；跨视图混合的模块提示跨组学共变化。",
                        how_to="横轴为模块，纵轴为特征数量，颜色为所属视图；含多种颜色的模块为跨组学模块。",
                        method="模块特征按视图计数 + 堆叠柱状图",
                        params={"n_modules": len(module_names), "n_features": len(sel_feat_keys)},
                    )
                wgcna_out = {
                    "module_names": module_names, "mods": mods, "eigengenes": eigengenes,
                    "eig_df": eig_df, "trait_df": trait_df, "trait_samples": trait_samples,
                    "trait_names": trait_names, "trait_source": trait_source,
                    "assoc_df": assoc_df, "link": link, "feat_mod_df": feat_mod_df,
                    "mod_summary_df": mod_summary_df, "n_features": len(sel_feat_keys),
                }
            except Exception as exc:  # noqa: BLE001
                warnings_list.append(f"WGCNA module block skipped: {exc}")
                if not b.has_table(LEVEL_DIFF, "wgcna_module_summary"):
                    b.write_table(_status_table("NOT_APPLICABLE", f"module clustering failed: {exc}"),
                                  LEVEL_DIFF, "wgcna_module_summary", title="WGCNA 模块（不可用）",
                                  caption="WGCNA 风格模块聚类未完成，详见 summary warnings。")
        else:
            not_applicable.append("WGCNA modules (too few variable features)")
            b.write_table(_status_table("NOT_APPLICABLE", "need >=4 variable features"),
                          LEVEL_DIFF, "wgcna_module_summary", title="WGCNA 模块（不可用）",
                          caption="高变特征数量不足（<4），未构建 WGCNA 风格模块。")
    else:
        not_applicable.append("WGCNA modules (too few samples/views)")

    # ---- MOFA2-style SVD block factor decomposition
    mofa_out: dict[str, Any] | None = None
    if n_samples >= 3 and n_views >= 1:
        try:
            mofa_out = _mofa_svd(valid_views)
            f_scores = mofa_out["scores"]
            f_std = mofa_out["overall_variance_pct"]
            k_f = f_scores.shape[1]
            fv_rows = []
            cum = 0.0
            for c in range(k_f):
                cum += float(f_std[c])
                fv_rows.append({"factor": f"F{c + 1}", "singular_value": float(mofa_out["singular"][c]),
                                "variance_explained_pct": float(f_std[c]), "cumulative_pct": cum})
            fv_df = pd.DataFrame(fv_rows)
            b.write_table(
                fv_df, LEVEL_DIFF, "mofa_factor_variance",
                title="多视图因子分解方差解释",
                caption=f"块缩放标准化多视图联合 SVD 的 {k_f} 个因子：前 3 因子累计解释 {_fmt(float(fv_df['cumulative_pct'].iloc[min(2, len(fv_df)-1)]),2)}%（总方差按视图各 1 权重）。",
            )
            view_var_rows = []
            view_var_mat = np.zeros((n_views, k_f))
            for v_idx, vname in enumerate(view_names):
                for c in range(k_f):
                    val = float(mofa_out["view_variance_pct"][vname][c])
                    view_var_mat[v_idx, c] = val
                    view_var_rows.append({"factor": f"F{c + 1}", "view": vname,
                                          "variance_explained_pct": val})
            view_var_df = pd.DataFrame(view_var_rows)
            f1_view_txt = ", ".join(
                f"{_view_short(v)}={_fmt(mofa_out['view_variance_pct'][v][0], 1)}%" for v in view_names
            )
            b.write_table(
                view_var_df, LEVEL_DIFF, "mofa_view_variance",
                title="各视图因子方差解释",
                caption=f"{k_f} 个因子在 {n_views} 个视图中的方差解释比例（每个视图各因子之和≈100%）；因子 F1 在各视图解释 {f1_view_txt}。",
            )
            scores_df = pd.DataFrame(f_scores, columns=[f"F{c + 1}" for c in range(k_f)])
            scores_df.insert(0, "sample", common_samples)
            if groups is not None:
                scores_df["group"] = [str(groups.get(s)) if pd.notna(groups.get(s)) else "NA" for s in common_samples]
            b.write_table(
                scores_df, LEVEL_DIFF, "mofa_factor_scores",
                title="多视图因子样本得分",
                caption=f"{k_f} 个联合因子在 {n_samples} 个共同样本上的得分；F1 解释 {_fmt(float(f_std[0]),2)}%，F1/F2 累计 {_fmt(float(f_std[0] + (f_std[1] if k_f > 1 else 0)),2)}%。",
            )
            load_df = mofa_out["loadings_top"]
            b.write_table(
                load_df, LEVEL_DIFF, "mofa_factor_loadings",
                title="因子载荷 Top 特征",
                caption=f"每个因子在每个视图按 |loading| 取前 10 个特征（共 {len(load_df)} 行）；总因子数 {k_f}。",
            )
            top_per_factor = []
            for c in range(k_f):
                sub_l = mofa_out["loadings_full"].get(f"F{c + 1}")
                vv = view_var_df[view_var_df["factor"] == f"F{c + 1}"]
                top_v = vv.sort_values(["variance_explained_pct", "view"], ascending=[False, True], kind="mergesort").iloc[0]["view"] if len(vv) else ""
                top_feat = ""
                if sub_l is not None and len(sub_l):
                    top_feat = str(sub_l.iloc[0]["feature"])
                top_per_factor.append({
                    "factor": f"F{c + 1}", "singular_value": float(mofa_out["singular"][c]),
                    "variance_explained_pct": float(f_std[c]),
                    "top_view": str(top_v),
                    "top_view_variance_pct": float(vv["variance_explained_pct"].max()) if len(vv) else float("nan"),
                    "top_feature": top_feat,
                })
            topf_df = pd.DataFrame(top_per_factor)
            b.write_table(
                topf_df, LEVEL_DIFF, "mofa_factor_summary",
                title="多视图因子汇总",
                caption=f"{k_f} 个因子中 F1 方差解释最高（{_fmt(float(f_std.max()),2)}%），其主贡献视图为 {topf_df.iloc[0]['top_view']}（{_fmt(float(topf_df.iloc[0]['top_view_variance_pct']),1)}%）；方法为 MOFA2 式块缩放 SVD（本机 MOFA2 Python 后端不可用时以确定性 SVD 等价实现并在方法注明）。",
            )
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(3.8, 2.8))
                ax.bar(np.arange(k_f), f_std, color=palette[0])
                ax.set_xticks(np.arange(k_f)); ax.set_xticklabels([f"F{c + 1}" for c in range(k_f)], fontsize=7)
                ax.set_ylabel("Variance explained (%)"); ax.set_title("Multi-view factor variance")
                for c in range(k_f):
                    ax.text(c, f_std[c], _fmt(float(f_std[c]), 1), ha="center", va="bottom", fontsize=6)
                b.save_figure(
                    fig, LEVEL_DIFF, "mofa_variance_bar",
                    title="多视图因子方差解释条形图",
                    caption=f"{k_f} 个多视图因子的总方差解释比例（块缩放 SVD，各视图等权）；F1={_fmt(float(f_std[0]),2)}%，前 min(3,{k_f}) 因子累计 {_fmt(float(np.sum(f_std[:min(3, k_f)])),2)}%。",
                    how_to="横轴为因子，纵轴为占总方差比例；前几个因子解释越高说明跨组学共享结构越集中。",
                    method="MOFA2 式块缩放联合 SVD（每视图除以 sqrt(特征数)）",
                    params={"n_factors": k_f, "n_views": n_views, "variance_pct": [float(x) for x in f_std]},
                )
                fig, ax = plt.subplots(figsize=(4.2, 2.9))
                im = ax.imshow(view_var_mat, aspect="auto", cmap=cmap_seq, interpolation="nearest")
                ax.set_yticks(range(n_views)); ax.set_yticklabels([_view_short(v) for v in view_names], fontsize=7)
                ax.set_xticks(range(k_f)); ax.set_xticklabels([f"F{c + 1}" for c in range(k_f)], fontsize=7)
                for i_v in range(n_views):
                    for c in range(k_f):
                        ax.text(c, i_v, _fmt(view_var_mat[i_v, c], 1), ha="center", va="center", fontsize=5.5)
                ax.set_title("Per-view variance explained (%)")
                fig.colorbar(im, ax=ax, shrink=0.78, label="Variance (%)")
                b.save_figure(
                    fig, LEVEL_DIFF, "mofa_view_variance_heatmap",
                    title="各视图因子方差解释热图",
                    caption=f"{k_f} 个因子 × {n_views} 个视图的方差解释比例热图；每行各因子之和≈100%，最大格为 {_fmt(float(view_var_mat.max()),1)}%。",
                    how_to="行=视图，列=因子；颜色越深表示该因子在该视图中解释的方差越多，可判断因子是共享还是视图特异。",
                    method="块缩放联合 SVD 的视图方差分解",
                    params={"n_factors": k_f, "n_views": n_views},
                )
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                x_f = f_scores[:, 0]; y_f = f_scores[:, 1] if k_f > 1 else np.zeros(n_samples)
                if groups is not None and group_levels:
                    colors_g = {g: palette[i % len(palette)] for i, g in enumerate(group_levels)}
                    for g in group_levels:
                        idx_g = [i for i, s in enumerate(common_samples) if groups.get(s) == g]
                        if idx_g:
                            ax.scatter(x_f[idx_g], y_f[idx_g], s=22, alpha=0.8, color=colors_g[g], label=str(g)[:14], linewidths=0)
                    _safe_legend(ax, fontsize=6)
                else:
                    ax.scatter(x_f, y_f, s=22, alpha=0.8, color=palette[0], linewidths=0)
                ax.set_xlabel(f"Factor1 ({_fmt(float(f_std[0]),1)}%)")
                ax.set_ylabel(f"Factor2 ({_fmt(float(f_std[1]) if k_f > 1 else float('nan'),1)}%)")
                ax.set_title(f"Joint factor scores (n={n_samples})")
                b.save_figure(
                    fig, LEVEL_DIFF, "mofa_factor_scatter",
                    title="多视图因子得分散点",
                    caption=f"联合 SVD 前 2 个因子在 {n_samples} 个样本上的得分散点；F1 解释 {_fmt(float(f_std[0]),2)}%、F2 解释 {_fmt(float(f_std[1]) if k_f > 1 else float('nan'),2)}%（按标签分组着色）。",
                    how_to="每个点为共同样本，横/纵轴为前两个多视图因子得分；按组别看是否沿因子轴分离。",
                    method="块缩放联合 SVD 样本得分（符号对齐）",
                    params={"n_samples": n_samples, "variance_pct": [float(x) for x in f_std[:2]]},
                )
                top_hm = load_df.copy()
                top_hm["key"] = top_hm["view"].astype(str) + "::" + top_hm["feature"].astype(str)
                led = top_hm.sort_values(["abs_loading", "key"], ascending=[False, True], kind="mergesort").drop_duplicates("key").head(20).iloc[::-1]
                hm_mat = np.zeros((len(led), k_f), dtype=float)
                for i_row, (_, rw) in enumerate(led.iterrows()):
                    for c in range(k_f):
                        sub_row = top_hm[(top_hm["view"] == rw["view"]) & (top_hm["feature"] == rw["feature"]) & (top_hm["factor"] == f"F{c + 1}")]
                        hm_mat[i_row, c] = float(sub_row.iloc[0]["loading"]) if len(sub_row) else 0.0
                fig, ax = plt.subplots(figsize=(4.6, 5.0))
                lim = max(float(np.abs(hm_mat).max()), 1e-9)
                im = ax.imshow(hm_mat, aspect="auto", cmap=cmap_div, vmin=-lim, vmax=lim, interpolation="nearest")
                ax.set_yticks(range(len(led)))
                ax.set_yticklabels([f"{_view_short(r['view'])}:{str(r['feature'])[:16]}" for _, r in led.iterrows()], fontsize=5.5)
                ax.set_xticks(range(k_f)); ax.set_xticklabels([f"F{c + 1}" for c in range(k_f)], fontsize=7)
                ax.set_title("Factor loadings (top features)")
                fig.colorbar(im, ax=ax, shrink=0.75, label="Loading")
                b.save_figure(
                    fig, LEVEL_DIFF, "mofa_loadings_heatmap",
                    title="多视图因子载荷热图",
                    caption=f"按所有因子最大 |loading| 取前 {len(led)} 个特征，展示其在 {k_f} 个因子上的载荷；载荷绝对值最大 {_fmt(lim,4)}。",
                    how_to="行=特征（前缀为视图），列=因子；红/蓝表示正/负载荷，大载荷特征驱动对应因子。",
                    method="块缩放联合 SVD 载荷热图",
                    params={"n_features_shown": len(led), "n_factors": k_f},
                )
        except Exception as exc:  # noqa: BLE001
            warnings_list.append(f"MOFA-style SVD skipped: {exc}")
            if not b.has_table(LEVEL_DIFF, "mofa_factor_summary"):
                b.write_table(_status_table("NOT_APPLICABLE", f"factor decomposition failed: {exc}"),
                              LEVEL_DIFF, "mofa_factor_summary", title="多视图因子分解（不可用）",
                              caption="多视图 SVD 因子分解未完成，详见 summary warnings。")
    else:
        not_applicable.append("MOFA2-style factor decomposition (too few samples)")

    # ---- independent R base (+ optional mixOmics) reference for sample-level outputs
    r_ref: dict[str, Any] = {"status": "skipped", "reason": "", "max_abs_diffs": {},
                             "mixomics_status": "not_run", "mofa2_status": "not_run"}
    ref_dir_rel = f"{REF_DIR_DEFAULT}/sample"
    ref_dir_pkg = package / REF_DIR_DEFAULT / "sample"
    r_ref_tmp: tempfile.TemporaryDirectory | None = None
    r_ref_out_status = "skipped"
    try:
        r_ref_tmp = tempfile.TemporaryDirectory(prefix="multiomics_ref_sample_")
        tmp_root = Path(r_ref_tmp.name)
        in_dir, out_dir = tmp_root / "in", tmp_root / "out"
        in_dir.mkdir(parents=True, exist_ok=True); out_dir.mkdir(parents=True, exist_ok=True)
        views_manifest_rows = []
        for idx_v, v in enumerate(valid_views):
            fname = f"view_{idx_v}_{_safe_token(v['name'], 30)}.tsv"
            mat_out = v["raw"].T.copy()
            mat_out.insert(0, "sample", mat_out.index.astype(str))
            mat_out.to_csv(in_dir / fname, sep="\t", index=False)
            views_manifest_rows.append({"view": v["name"], "file": fname, "role": v["role"]})
        pd.DataFrame(views_manifest_rows).to_csv(in_dir / "views.tsv", sep="\t", index=False)
        labels_out = pd.DataFrame({"sample": common_samples})
        if groups is not None:
            labels_out["group"] = [str(groups.get(s)) if pd.notna(groups.get(s)) else "" for s in common_samples]
        elif label_info is not None and label_info.get("df") is not None:
            labels_out["group"] = ["" for _ in common_samples]
        else:
            labels_out["group"] = ["" for _ in common_samples]
        if label_info is not None and label_info.get("df") is not None:
            ldf = label_info["df"]
            for tc in trait_cols:
                if tc in ldf.columns:
                    vals_t = pd.to_numeric(ldf[tc].reindex(common_samples), errors="coerce")
                    labels_out[str(tc)] = vals_t.to_numpy()
        labels_out.to_csv(in_dir / "labels.tsv", sep="\t", index=False)
        if wgcna_out is not None:
            tr_samples = wgcna_out["trait_samples"]
            eig_out = wgcna_out["eig_df"].set_index("sample").reindex(tr_samples).reset_index()
            eig_out.to_csv(in_dir / "eigengenes.tsv", sep="\t", index=False)
            wgcna_out["trait_df"].to_csv(in_dir / "traits.tsv", sep="\t", index=False)
        else:
            pd.DataFrame({"sample": common_samples}).to_csv(in_dir / "eigengenes.tsv", sep="\t", index=False)
            pd.DataFrame({"sample": common_samples}).to_csv(in_dir / "traits.tsv", sep="\t", index=False)
        pair_src = r_reference_pairs
        pd.DataFrame(pair_src if pair_src else [{
            "pair_id": "", "view_a": "", "feature_a": "", "view_b": "", "feature_b": "",
            "pearson_py": float("nan"), "spearman_py": float("nan")}
        ]).to_csv(in_dir / "corr_pairs.tsv", sep="\t", index=False)
        rr = _run_r(["--mode", "sample", "--input-dir", str(in_dir), "--out-dir", str(out_dir),
                     "--seed", str(int(seed)), "--alpha", str(alpha), "--ncomp", "2", "--keepx", "10"],
                    timeout=35.0)
        r_ref_out_status = rr["status"]
        r_ref["status"] = rr["status"]
        r_ref["reason"] = rr["reason"]
        if rr["status"] == "ok":
            ref_files = [
                "ref_summary.tsv", "ref_pca_variance.tsv", "ref_cca.tsv", "ref_joint_svd.tsv",
                "ref_corr_pairs.tsv", "ref_module_traits.tsv",
                "mixomics_diablo_status.tsv", "mixomics_diablo_selected.tsv",
                "mixomics_diablo_variates.tsv", "mixomics_diablo_predictions.tsv",
                "mixomics_diablo_ave.tsv",
            ]
            ref_dir_pkg.mkdir(parents=True, exist_ok=True)
            for fname in ref_files:
                src = out_dir / fname
                if src.is_file():
                    shutil.copyfile(src, ref_dir_pkg / fname)
            comp_rows: list[dict[str, Any]] = []
            def _cmp(name: str, py_v: Any, ref_v: Any, n_compared: int = 1) -> None:
                try:
                    pv = float(py_v)
                except (TypeError, ValueError):
                    pv = float("nan")
                try:
                    rv = float(ref_v)
                except (TypeError, ValueError):
                    rv = float("nan")
                diff = abs(pv - rv) if np.isfinite(pv) and np.isfinite(rv) else float("nan")
                comp_rows.append({"metric": name, "python": pv, "reference": rv,
                                  "abs_diff": diff, "n_compared": int(n_compared), "status": "ok"})
            # per-view PCA variance
            rp = out_dir / "ref_pca_variance.tsv"
            if rp.is_file() and pca_var_df is not None and len(pca_var_df):
                ref_pca = pd.read_csv(rp, sep="\t")
                mp = pca_var_df.merge(ref_pca[["view", "PC", "variance_pct", "singular_value"]],
                                      on=["view", "PC"], suffixes=("_py", "_ref"), how="inner")
                if len(mp):
                    _cmp("pca_variance_pct_max_abs_diff",
                         float(np.nanmax(np.abs(mp["variance_explained_pct"] - mp["variance_pct"]))), 0.0, len(mp))
                    _cmp("pca_singular_max_abs_diff",
                         float(np.nanmax(np.abs(mp["singular_value_py"] - mp["singular_value_ref"]))), 0.0, len(mp))
            # CCA
            rc = out_dir / "ref_cca.tsv"
            if rc.is_file() and cca_rows:
                ref_cca = pd.read_csv(rc, sep="\t")
                mc = pd.DataFrame(cca_rows).merge(ref_cca[["view_a", "view_b", "component", "canonical_correlation"]],
                                                  on=["view_a", "view_b", "component"], suffixes=("_py", "_ref"), how="inner")
                if len(mc):
                    _cmp("cca_correlation_max_abs_diff",
                         float(np.nanmax(np.abs(mc["canonical_correlation_py"] - mc["canonical_correlation_ref"]))), 0.0, len(mc))
            # joint SVD
            rj = out_dir / "ref_joint_svd.tsv"
            if rj.is_file() and "fv_df" in locals() and len(fv_df):
                ref_j = pd.read_csv(rj, sep="\t")
                ref_j["factor"] = [f"F{int(x)}" if str(x).isdigit() else str(x) for x in ref_j["factor"]]
                mj = fv_df.merge(ref_j[["factor", "singular_value", "variance_pct"]],
                                 on="factor", suffixes=("_py", "_ref"), how="inner")
                if len(mj):
                    _cmp("joint_svd_singular_max_abs_diff",
                         float(np.nanmax(np.abs(mj["singular_value_py"] - mj["singular_value_ref"]))), 0.0, len(mj))
                    _cmp("joint_svd_variance_max_abs_diff",
                         float(np.nanmax(np.abs(mj["variance_explained_pct"] - mj["variance_pct"]))), 0.0, len(mj))
            # correlation pairs
            rcor = out_dir / "ref_corr_pairs.tsv"
            if rcor.is_file() and r_reference_pairs:
                ref_cor = pd.read_csv(rcor, sep="\t")
                mco = pd.DataFrame(r_reference_pairs).merge(ref_cor[["pair_id", "pearson_ref", "spearman_ref"]],
                                                            on="pair_id", how="inner")
                if len(mco):
                    _cmp("corr_pearson_max_abs_diff",
                         float(np.nanmax(np.abs(mco["pearson_py"] - mco["pearson_ref"]))), 0.0, len(mco))
                    _cmp("corr_spearman_max_abs_diff",
                         float(np.nanmax(np.abs(mco["spearman_py"] - mco["spearman_ref"]))), 0.0, len(mco))
            # module-trait correlations
            rmt = out_dir / "ref_module_traits.tsv"
            if rmt.is_file() and wgcna_out is not None and len(wgcna_out["assoc_df"]):
                ref_mt = pd.read_csv(rmt, sep="\t")
                mmt = wgcna_out["assoc_df"].merge(ref_mt[["module", "trait", "r_ref", "p_ref"]],
                                                  on=["module", "trait"], how="inner")
                if len(mmt):
                    _cmp("wgcna_module_trait_r_max_abs_diff",
                         float(np.nanmax(np.abs(mmt["r"] - mmt["r_ref"]))), 0.0, len(mmt))
                    _cmp("wgcna_module_trait_p_max_abs_diff",
                         float(np.nanmax(np.abs(mmt["p_value"] - mmt["p_ref"]))), 0.0, len(mmt))
            # mixOmics status
            rms = out_dir / "mixomics_diablo_status.tsv"
            if rms.is_file():
                st = pd.read_csv(rms, sep="\t")
                if len(st):
                    first = st.iloc[0].to_dict()
                    r_ref["mixomics_status"] = str(first.get("status", "unknown"))
                    r_ref["mixomics_version"] = str(first.get("version", ""))
                    r_ref["mixomics_ncomp"] = first.get("ncomp")
                    r_ref["mixomics_reason"] = str(first.get("reason", ""))
            rsum = out_dir / "ref_summary.tsv"
            if rsum.is_file():
                rs_df = pd.read_csv(rsum, sep="\t")
                rmap_s = dict(zip(rs_df.iloc[:, 0].astype(str), rs_df.iloc[:, 1])) if rs_df.shape[1] >= 2 else {}
                r_ref["mofa2_status"] = str(rmap_s.get("mofa2_status", "unknown"))
            comp_df = pd.DataFrame(comp_rows) if comp_rows else pd.DataFrame(
                [{"metric": "r_reference", "python": float("nan"), "reference": float("nan"),
                  "abs_diff": float("nan"), "n_compared": 0, "status": "ok_no_metrics"}])
            r_ref["max_abs_diffs"] = {r["metric"]: r["abs_diff"] for r in comp_rows}
            r_ref["n_metrics"] = int(len(comp_rows))
            b.write_table(
                comp_df, LEVEL_DIFF, "reference_sample_comparison",
                title="独立 R 参考对照（样本级）",
                caption=f"与 scripts/references/multiomics_deep_ref.R（base R SVD/CCA/cor，加可选 mixOmics block.splsda）逐项对照：共 {len(comp_df)} 项，最大绝对差={_fmt(float(np.nanmax(comp_df['abs_diff'])) if comp_df['abs_diff'].notna().any() else float('nan'),8)}；mixOmics 状态={r_ref['mixomics_status']}。",
            )
        else:
            b.write_table(
                pd.DataFrame([{"metric": "r_reference", "python": float("nan"), "reference": float("nan"),
                               "abs_diff": float("nan"), "n_compared": 0,
                               "status": f"{rr['status']}: {rr['reason']}"}]),
                LEVEL_DIFF, "reference_sample_comparison",
                title="独立 R 参考对照（样本级）",
                caption=f"R 参考未完成（状态 {rr['status']}）；主分析由确定性 Python 实现完成，未伪造对照。",
            )
    except Exception as exc:  # noqa: BLE001
        r_ref["status"] = "error"
        r_ref["reason"] = str(exc)[:200]
        r_ref_out_status = "error"
        warnings_list.append(f"R sample reference error: {exc}")
        b.write_table(
            pd.DataFrame([{"metric": "r_reference", "python": float("nan"), "reference": float("nan"),
                           "abs_diff": float("nan"), "n_compared": 0, "status": f"error: {exc}"[:180]}]),
            LEVEL_DIFF, "reference_sample_comparison",
            title="独立 R 参考对照（样本级）",
            caption="R 样本级参考调用失败；主分析由 Python 完成，详见 summary warnings。",
        )
    finally:
        if r_ref_tmp is not None:
            try:
                r_ref_tmp.cleanup()
            except Exception:  # noqa: BLE001
                pass
    # load R mixOmics selected variables if available
    r_mixomics_selected: set[tuple[str, str]] = set()
    if r_ref.get("mixomics_status") == "ok" and (ref_dir_pkg / "mixomics_diablo_selected.tsv").is_file():
        try:
            ms_df = pd.read_csv(ref_dir_pkg / "mixomics_diablo_selected.tsv", sep="\t")
            for _, rw in ms_df.iterrows():
                r_mixomics_selected.add((str(rw["view"]), str(rw["feature"])))
        except Exception:  # noqa: BLE001
            pass

    # ---- mixOmics DIABLO-style multi-block PLS-DA discrimination + variable selection
    diablo_metrics: dict[str, Any] = {}
    labeled_all = [s for s in common_samples if groups is not None and pd.notna(groups.get(s))]
    diablo_classes = sorted({str(groups.get(s)) for s in labeled_all}) if labeled_all else []
    if len(diablo_classes) >= 2 and len(labeled_all) >= 4 and n_views >= 1:
        try:
            from sklearn.cross_decomposition import PLSRegression
            from sklearn.metrics import roc_auc_score, roc_curve, balanced_accuracy_score
            from sklearn.model_selection import StratifiedKFold

            y_labels = np.array([str(groups.get(s)) for s in labeled_all])
            n_lab = len(labeled_all)
            idx_lab = [common_samples.index(s) for s in labeled_all]
            n_cls = len(diablo_classes)
            x_blocks = []
            block_slices: dict[str, slice] = {}
            start = 0
            for v in valid_views:
                zb = v["z"].to_numpy(dtype=float)[:, idx_lab].T  # samples x features
                zb = zb / math.sqrt(max(zb.shape[1], 1))
                x_blocks.append(zb)
                block_slices[v["name"]] = slice(start, start + zb.shape[1])
                start += zb.shape[1]
            X_all = np.column_stack(x_blocks)
            Y_one = np.zeros((n_lab, n_cls), dtype=float)
            for i, lab in enumerate(y_labels):
                Y_one[i, diablo_classes.index(lab)] = 1.0
            k_comp = int(min(2, n_lab - 1, X_all.shape[1]))
            min_cls_n = min(int(np.sum(y_labels == c)) for c in diablo_classes)
            n_splits = int(min(5, min_cls_n)) if min_cls_n >= 2 else 0
            oof = np.full((n_lab, n_cls), np.nan, dtype=float)
            cv_fold_ids = np.full(n_lab, -1, dtype=int)
            if n_splits >= 2 and k_comp >= 1:
                skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=int(seed))
                for f_idx, (tr, te) in enumerate(skf.split(X_all, y_labels)):
                    pls_cv = PLSRegression(n_components=min(k_comp, len(tr) - 1), scale=False)
                    pls_cv.fit(X_all[tr], Y_one[tr])
                    pred_te = np.asarray(pls_cv.predict(X_all[te]))
                    if pred_te.ndim == 1:
                        pred_te = pred_te.reshape(-1, 1)
                    oof[te, :pred_te.shape[1]] = pred_te[:, :n_cls]
                    cv_fold_ids[te] = f_idx
            valid_oof = np.isfinite(oof).all(axis=1)
            auc_oof = float("nan"); bal_acc = float("nan")
            pred_class_oof = np.array([diablo_classes[int(np.argmax(oof[i]))] if valid_oof[i] else "NA" for i in range(n_lab)])
            if valid_oof.any():
                if n_cls == 2:
                    score_bin = oof[:, 1] - oof[:, 0]
                    y_bin = (y_labels == diablo_classes[1]).astype(int)
                    try:
                        auc_oof = float(roc_auc_score(y_bin, score_bin))
                    except Exception:  # noqa: BLE001
                        auc_oof = float("nan")
                else:
                    try:
                        auc_oof = float(roc_auc_score(y_labels, oof, multi_class="ovr", labels=diablo_classes))
                    except Exception:  # noqa: BLE001
                        auc_oof = float("nan")
                try:
                    bal_acc = float(balanced_accuracy_score(y_labels, pred_class_oof))
                except Exception:  # noqa: BLE001
                    bal_acc = float("nan")
            pls_full = PLSRegression(n_components=k_comp, scale=False).fit(X_all, Y_one)
            full_scores = np.asarray(pls_full.x_scores_)
            if full_scores.ndim == 1:
                full_scores = full_scores.reshape(n_lab, -1)
            weights = np.asarray(pls_full.x_weights_)
            if weights.ndim == 1:
                weights = weights.reshape(-1, 1)
            comp_var = full_scores.var(axis=0, ddof=1) if full_scores.shape[0] > 1 else np.ones(full_scores.shape[1])
            vw = comp_var / (comp_var.sum() or 1.0)
            imp_all = np.zeros(X_all.shape[1])
            for c_i in range(weights.shape[1]):
                imp_all += np.abs(weights[:, c_i]) * float(vw[c_i])
            imp_rows = []
            for v in valid_views:
                name = v["name"]; tok = _view_short(name)
                sl = block_slices[name]
                feats_v = [str(f) for f in v["raw"].index]
                imp_v = imp_all[sl]
                max_imp = float(np.max(imp_v)) if imp_v.size else 0.0
                order_v = sorted(range(len(feats_v)), key=lambda i: (-float(imp_v[i]), feats_v[i]))
                k_sel = min(15, len(feats_v))
                rank_map = {idx_i: r + 1 for r, idx_i in enumerate(order_v)}
                for i_f, feat in enumerate(feats_v):
                    is_sel = (rank_map[i_f] <= k_sel) or ((name, feat) in r_mixomics_selected)
                    imp_rows.append({
                        "view": name, "feature": feat,
                        "importance": float(imp_v[i_f]),
                        "importance_pct": float(100.0 * imp_v[i_f] / max_imp) if max_imp > 0 else 0.0,
                        "loading_comp1": float(weights[sl.start + i_f, 0]) if weights.shape[1] > 0 else float("nan"),
                        "loading_comp2": float(weights[sl.start + i_f, 1]) if weights.shape[1] > 1 else float("nan"),
                        "rank_in_view": int(rank_map[i_f]),
                        "mixomics_selected": bool((name, feat) in r_mixomics_selected),
                        "selected": bool(is_sel),
                    })
            imp_df = pd.DataFrame(imp_rows)
            b.write_table(
                imp_df, LEVEL_DIFF, "diablo_variable_importance",
                title="DIABLO 风格变量重要性",
                caption=f"{n_views} 个视图 {int(X_all.shape[1])} 个特征的多块 PLS-DA 重要性（{k_comp} 成分）；每视图前 {min(15, max(1, min(v['raw'].shape[0] for v in valid_views)))} 个特征或 mixOmics 选中特征标记为 selected；R mixOmics 状态={r_ref.get('mixomics_status')}。",
            )
            sel_df = imp_df[imp_df["selected"]].sort_values(["view", "rank_in_view", "feature"], kind="mergesort")
            if r_ref.get("mixomics_status") == "ok" and r_mixomics_selected:
                sel_df = sel_df.assign(selected_by="mixomics_block_splsda+python")
            else:
                sel_df = sel_df.assign(selected_by="python_multiblock_plsda")
            b.write_table(
                sel_df, LEVEL_DIFF, "diablo_selected_variables",
                title="DIABLO 选中变量",
                caption=f"判别模型选中 {len(sel_df)} 个特征（按视图与重要性排序）；R mixOmics block.splsda 状态={r_ref.get('mixomics_status')}，选中来源={sel_df['selected_by'].iloc[0] if len(sel_df) else 'NA'}。",
            )
            scores_df = pd.DataFrame({"sample": labeled_all, "true_class": y_labels,
                                      "predicted_oof_class": pred_class_oof})
            for c in range(k_comp):
                scores_df[f"component{c + 1}"] = full_scores[:, c] if c < full_scores.shape[1] else float("nan")
            b.write_table(
                scores_df, LEVEL_DIFF, "diablo_scores",
                title="DIABLO 判别样本得分",
                caption=f"{len(labeled_all)} 个带标签样本的全数据多块 PLS-DA 样本得分（{k_comp} 成分）与交叉验证预测类别；类别数={n_cls}，各类别样本数 {', '.join(f'{c}:{int(np.sum(y_labels == c))}' for c in diablo_classes)}。",
            )
            cv_df = pd.DataFrame({"sample": labeled_all, "true_class": y_labels,
                                  "predicted_class": pred_class_oof, "fold": cv_fold_ids})
            for ci, cname in enumerate(diablo_classes):
                cv_df[f"score_{_safe_token(cname, 16)}"] = oof[:, ci]
            b.write_table(
                cv_df, LEVEL_DIFF, "diablo_cv_predictions",
                title="DIABLO 交叉验证预测",
                caption=f"{n_splits} 折分层交叉验证的 out-of-fold 判别得分与预测类别（n={n_lab} 样本，{n_cls} 类）；二分类 AUC={_fmt(auc_oof,4)}，平衡准确率={_fmt(bal_acc,4)}。",
            )
            auc_df = pd.DataFrame([
                {"metric": "n_samples", "value": n_lab}, {"metric": "n_classes", "value": n_cls},
                {"metric": "n_components", "value": k_comp}, {"metric": "n_splits", "value": n_splits},
                {"metric": "auc_oof", "value": auc_oof}, {"metric": "balanced_accuracy_oof", "value": bal_acc},
                {"metric": "mixomics_status", "value": r_ref.get("mixomics_status", "not_run")},
                {"metric": "mixomics_version", "value": r_ref.get("mixomics_version", "")},
                {"metric": "method", "value": "R mixOmics block.splsda when available + Python multi-block PLS-DA CV"},
            ])
            b.write_table(
                auc_df, LEVEL_DIFF, "diablo_auc_summary",
                title="DIABLO 判别性能汇总",
                caption=f"{n_lab} 样本 {n_cls} 类、{n_splits} 折交叉验证多块 PLS-DA：AUC={_fmt(auc_oof,4)}，平衡准确率={_fmt(bal_acc,4)}；mixOmics 状态={r_ref.get('mixomics_status')}。",
            )
            method_status = pd.DataFrame([{
                "method": "mixOmics DIABLO (block.splsda)" if r_ref.get("mixomics_status") == "ok" else "Python multi-block PLS-DA (DIABLO-style)",
                "r_mixomics_status": r_ref.get("mixomics_status", "not_run"),
                "r_mixomics_version": r_ref.get("mixomics_version", ""),
                "r_mixomics_ncomp": r_ref.get("mixomics_ncomp", ""),
                "python_plsda_components": k_comp,
                "python_auc_oof": auc_oof,
                "note": ("R mixOmics block.splsda 已运行并提供变量选择，Python 多块 PLS-DA 提供分层交叉验证 AUC。"
                         if r_ref.get("mixomics_status") == "ok" else
                         "R mixOmics 不可用/未成功，使用 Python 多块 PLS-DA 等价实现（DIABLO 风格块加权与变量选择）。"),
            }])
            b.write_table(
                method_status, LEVEL_DIFF, "diablo_method_status",
                title="DIABLO 方法状态",
                caption=f"判别方法状态：mixOmics={r_ref.get('mixomics_status')}（版本 {r_ref.get('mixomics_version') or 'NA'}），Python PLS-DA 成分数={k_comp}，OOF AUC={_fmt(auc_oof,4)}。",
            )
            with _plate() as plt:
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                if n_cls == 2 and valid_oof.any():
                    score_bin = oof[:, 1] - oof[:, 0]
                    y_bin = (y_labels == diablo_classes[1]).astype(int)
                    fpr, tpr, _ = roc_curve(y_bin, score_bin)
                    ax.plot(fpr, tpr, color=palette[1], lw=1.5, label=f"AUC={_fmt(auc_oof,3)}")
                elif n_cls > 2 and valid_oof.any():
                    for ci, cname in enumerate(diablo_classes):
                        y_ci = (y_labels == cname).astype(int)
                        try:
                            fpr, tpr, _ = roc_curve(y_ci, oof[:, ci])
                            ax.plot(fpr, tpr, lw=1.2, color=palette[ci % len(palette)],
                                    label=f"{str(cname)[:10]} AUC={_fmt(roc_auc_score(y_ci, oof[:, ci]),3)}")
                        except Exception:  # noqa: BLE001
                            continue
                ax.plot([0, 1], [0, 1], color=theme_colors["muted"], lw=0.7, ls="--")
                ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
                ax.set_title(f"DIABLO OOF ROC (AUC={_fmt(auc_oof,2)})")
                _safe_legend(ax, fontsize=6)
                b.save_figure(
                    fig, LEVEL_DIFF, "diablo_roc",
                    title="DIABLO 交叉验证 ROC",
                    caption=f"{n_splits} 折交叉验证多块 PLS-DA 的 out-of-fold ROC 曲线（n={n_lab}，{n_cls} 类）；AUC={_fmt(auc_oof,4)}，平衡准确率={_fmt(bal_acc,4)}。",
                    how_to="横轴为假阳性率，纵轴为真阳性率；曲线越靠左上判别性能越好，虚线为随机水平。",
                    method="多块 PLS-DA（每视图等权缩放）+ 分层 CV + ROC",
                    params={"n_samples": n_lab, "n_classes": n_cls, "n_splits": n_splits, "auc": auc_oof},
                )
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                xs = full_scores[:, 0]; ys = full_scores[:, 1] if full_scores.shape[1] > 1 else np.zeros(n_lab)
                colors_g = {g: palette[i % len(palette)] for i, g in enumerate(diablo_classes)}
                for g in diablo_classes:
                    idx_g = [i for i, lab in enumerate(y_labels) if lab == g]
                    if idx_g:
                        ax.scatter(xs[idx_g], ys[idx_g], s=24, alpha=0.8, color=colors_g[g], label=str(g)[:14], linewidths=0)
                _safe_legend(ax, fontsize=6)
                ax.set_xlabel("PLS-DA component 1"); ax.set_ylabel("PLS-DA component 2")
                ax.set_title(f"Multi-block PLS-DA scores (AUC={_fmt(auc_oof,2)})")
                b.save_figure(
                    fig, LEVEL_DIFF, "diablo_score_scatter",
                    title="多块 PLS-DA 判分散点",
                    caption=f"{n_lab} 个带标签样本在 {k_comp} 成分多块 PLS-DA 前两成分上的得分（按真实类别着色）；交叉验证 AUC={_fmt(auc_oof,4)}。",
                    how_to="每点为样本，颜色为真实分组；不同颜色沿判别轴分离越清说明跨组学联合判别能力越强。",
                    method="多块 PLS-DA（每视图除以 sqrt(特征数) 等权）+ 样本得分",
                    params={"n_samples": n_lab, "n_classes": n_cls, "auc": auc_oof},
                )
                for v in valid_views:
                    name = v["name"]; tok = _view_short(name)
                    sub_i = imp_df[imp_df["view"] == name].sort_values(["importance", "feature"], ascending=[False, True], kind="mergesort").head(15).iloc[::-1]
                    fig, ax = plt.subplots(figsize=(4.2, max(2.8, 0.22 * len(sub_i) + 1.4)))
                    ax.barh(np.arange(len(sub_i)), sub_i["importance_pct"], color=[palette[1] if s else palette[0] for s in sub_i["selected"]])
                    ax.set_yticks(np.arange(len(sub_i))); ax.set_yticklabels([str(f)[:24] for f in sub_i["feature"]], fontsize=5.5)
                    ax.set_xlabel("Relative importance (%)"); ax.set_title(f"{name} PLS-DA importance")
                    b.save_figure(
                        fig, LEVEL_DIFF, f"diablo_importance_{tok}",
                        title=f"{name} 视图 DIABLO 变量重要性",
                        caption=f"{name} 视图前 {len(sub_i)} 个高重要性特征（归一化 0-100%）；高亮为选中变量（视图 top15 或 mixOmics 选中），R mixOmics 状态={r_ref.get('mixomics_status')}。",
                        how_to="横轴为相对重要性百分比，纵轴为特征；柱越长表示对判别贡献越大，高亮柱为变量选择结果。",
                        method="多块 PLS-DA 权重 × 成分方差权重；可选 mixOmics 选中标记",
                        params={"view": name, "n_features_shown": int(len(sub_i))},
                    )
            diablo_metrics = {"auc_oof": auc_oof, "balanced_accuracy": bal_acc, "n_classes": n_cls,
                              "n_samples": n_lab, "mixomics_status": r_ref.get("mixomics_status")}
        except Exception as exc:  # noqa: BLE001
            warnings_list.append(f"DIABLO-style PLS-DA skipped: {exc}")
            if not b.has_table(LEVEL_DIFF, "diablo_auc_summary"):
                b.write_table(_status_table("NOT_APPLICABLE", f"PLS-DA failed: {exc}"),
                              LEVEL_DIFF, "diablo_auc_summary", title="DIABLO 判别（不可用）",
                              caption="DIABLO 风格判别分析未完成，详见 summary warnings。")
    else:
        not_applicable.append("DIABLO/PLS-DA discrimination (needs >=2 groups and >=4 labeled samples)")
        b.write_table(_status_table("NOT_APPLICABLE", "need labels with >=2 groups and >=4 labeled samples"),
                      LEVEL_DIFF, "diablo_auc_summary", title="DIABLO 判别（不可用）",
                      caption="缺少 ≥2 类样本标签或带标签样本不足，未运行 DIABLO/PLS-DA 判别与变量选择。")

    # ---- consensus clustering / molecular typing (multi-view)
    consensus_metrics: dict[str, Any] = {}
    if n_samples >= 6 and n_views >= 1 and mofa_out is not None:
        try:
            from sklearn.cluster import KMeans
            from sklearn.metrics import (
                adjusted_rand_score, normalized_mutual_info_score, silhouette_samples, silhouette_score,
            )

            # multi-view sample distance: RMS euclidean distance averaged across views
            dist_list = []
            for v in valid_views:
                raw = v["raw"]; z = v["z"]
                feats = _top_variable_features(raw, min(30, raw.shape[0]))
                Xv = z.loc[feats].to_numpy(dtype=float).T
                if Xv.shape[0] < 2 or Xv.shape[1] < 1:
                    continue
                d2 = np.sum((Xv[:, None, :] - Xv[None, :, :]) ** 2, axis=2) / max(Xv.shape[1], 1)
                dist_list.append(np.sqrt(np.maximum(d2, 0.0)))
            if not dist_list:
                raise RuntimeError("no valid view distance")
            dist = np.mean(np.stack(dist_list, axis=0), axis=0)
            np.fill_diagonal(dist, 0.0)
            k_max = min(5, n_samples - 1)
            k_values = list(range(2, k_max + 1))
            X_cl = mofa_out["scores"][:, : min(5, mofa_out["scores"].shape[1])]
            n_points = 40
            metrics_rows = []
            consensus_results: dict[int, dict[str, Any]] = {}
            true_label_map = {}
            if groups is not None:
                for i_s, s in enumerate(common_samples):
                    if pd.notna(groups.get(s)):
                        true_label_map[i_s] = str(groups.get(s))
            for k in k_values:
                counts = np.zeros((n_samples, n_samples), dtype=float)
                totals = np.zeros((n_samples, n_samples), dtype=float)
                resample_labels = []
                for b_idx in range(n_points):
                    rng_b = np.random.default_rng(int(seed) * 10007 + int(k) * 101 + int(b_idx))
                    n_sub = max(k + 1, int(round(0.8 * n_samples)))
                    n_sub = min(n_sub, n_samples)
                    sub_idx = np.sort(rng_b.choice(n_samples, size=n_sub, replace=False))
                    try:
                        km = KMeans(n_clusters=k, n_init=10, random_state=int(seed) + b_idx * 17 + k).fit(X_cl[sub_idx])
                        lab_sub = km.labels_.astype(int)
                    except Exception:  # noqa: BLE001
                        continue
                    same = (lab_sub[:, None] == lab_sub[None, :]).astype(float)
                    idx_grid = np.ix_(sub_idx, sub_idx)
                    counts[idx_grid] += same
                    totals[idx_grid] += 1.0
                    resample_labels.append((sub_idx, lab_sub))
                C = np.where(totals > 0, counts / np.maximum(totals, 1.0), 0.0)
                np.fill_diagonal(C, 1.0)
                Dc = np.clip(1.0 - C, 0.0, 1.0)
                np.fill_diagonal(Dc, 0.0)
                try:
                    link_c = linkage(squareform(Dc, checks=False), method="average")
                    cl = fcluster(link_c, t=k, criterion="maxclust")
                except Exception:  # noqa: BLE001
                    cl = (np.arange(n_samples) % k) + 1
                f1 = mofa_out["scores"][:, 0] if mofa_out["scores"].shape[1] >= 1 else np.zeros(n_samples)
                order_cl = sorted(set(int(c) for c in cl.tolist()),
                                  key=lambda c: (float(np.mean(f1[cl == c])), int(c)))
                remap_c = {old: i + 1 for i, old in enumerate(order_cl)}
                cl = np.array([remap_c[int(c)] for c in cl])
                sil = float("nan"); ari_lab = float("nan"); nmi_lab = float("nan")
                if len(set(cl.tolist())) >= 2:
                    try:
                        sil = float(silhouette_score(dist, cl, metric="precomputed"))
                    except Exception:  # noqa: BLE001
                        sil = float("nan")
                if len(true_label_map) >= 4:
                    known_idx = sorted(true_label_map.keys())
                    t_lab = [true_label_map[i] for i in known_idx]
                    p_lab = cl[known_idx]
                    if len(set(t_lab)) >= 2 and len(set(p_lab.tolist())) >= 2:
                        ari_lab = float(adjusted_rand_score(t_lab, p_lab))
                        nmi_lab = float(normalized_mutual_info_score(t_lab, p_lab))
                stab_vals = []
                for sub_idx, lab_sub in resample_labels:
                    if len(set(lab_sub.tolist())) >= 2 and len(set(cl[sub_idx].tolist())) >= 2:
                        stab_vals.append(float(adjusted_rand_score(cl[sub_idx], lab_sub)))
                stability = float(np.mean(stab_vals)) if stab_vals else float("nan")
                off = C[~np.eye(n_samples, dtype=bool)]
                pac = float(np.mean((off > 0.1) & (off < 0.9))) if off.size else float("nan")
                metrics_rows.append({
                    "k": int(k), "silhouette": sil, "ari_labels": ari_lab, "nmi_labels": nmi_lab,
                    "stability_mean_ari": stability, "pac": pac,
                })
                consensus_results[k] = {"matrix": C, "labels": cl, "silhouette": sil, "stability": stability}
            metrics_df = pd.DataFrame(metrics_rows)
            best_row = metrics_df.sort_values(
                ["silhouette", "stability_mean_ari", "k"], ascending=[False, False, True], na_position="last", kind="mergesort"
            ).iloc[0]
            best_k = int(best_row["k"])
            best_res = consensus_results[best_k]
            best_labels = best_res["labels"]
            b.write_table(
                metrics_df, LEVEL_DIFF, "consensus_metrics",
                title="多视图共识聚类指标",
                caption=f"k=2..{k_max} 每个 k 做 {n_points} 次 80% 样本重抽样 KMeans 共识聚类（多视图 RMS 距离平均）：最佳 k={best_k}，silhouette={_fmt(best_res['silhouette'],4)}，"
                        f"与标签 ARI={_fmt(float(best_row['ari_labels']),4)}、NMI={_fmt(float(best_row['nmi_labels']),4)}，稳定性平均 ARI={_fmt(best_res['stability'],4)}。",
            )
            cluster_out = pd.DataFrame({"sample": common_samples, "best_k": best_k,
                                        "cluster": best_labels})
            if true_label_map:
                cluster_out["label"] = [true_label_map.get(i, "NA") for i in range(n_samples)]
            for k in k_values:
                cluster_out[f"cluster_k{k}"] = consensus_results[k]["labels"]
            b.write_table(
                cluster_out, LEVEL_DIFF, "consensus_clusters",
                title="共识聚类样本分型",
                caption=f"最佳 k={best_k} 的多视图共识聚类样本分型（n={n_samples}）；各类别样本数："
                        + ", ".join(f"C{c}={int(np.sum(best_labels == c))}" for c in sorted(set(best_labels.tolist())))
                        + (f"；与真实标签 ARI={_fmt(float(best_row['ari_labels']),4)}" if true_label_map else ""),
            )
            mat_best = pd.DataFrame(best_res["matrix"], columns=common_samples)
            mat_best.insert(0, "sample", common_samples)
            b.write_table(
                mat_best, LEVEL_DIFF, "consensus_matrix_best",
                title=f"共识聚类矩阵（k={best_k}）",
                caption=f"最佳 k={best_k} 的 {n_samples}×{n_samples} 样本共聚类频率矩阵（{n_points} 次重抽样）；对角为 1，PAC={_fmt(float(best_row['pac']),4)}。",
            )
            with _plate() as plt:
                for k in k_values:
                    C_k = consensus_results[k]["matrix"]
                    cl_k = consensus_results[k]["labels"]
                    f1 = mofa_out["scores"][:, 0] if mofa_out["scores"].shape[1] >= 1 else np.zeros(n_samples)
                    order_o = sorted(range(n_samples), key=lambda i: (int(cl_k[i]), float(f1[i]), common_samples[i]))
                    C_o = C_k[np.ix_(order_o, order_o)]
                    fig, ax = plt.subplots(figsize=(4.0, 3.6))
                    im = ax.imshow(C_o, cmap=cmap_seq, vmin=0, vmax=1, interpolation="nearest")
                    ax.set_xticks([]); ax.set_yticks([])
                    ax.set_title(f"Consensus matrix k={k} (sil={_fmt(consensus_results[k]['silhouette'],2)})")
                    fig.colorbar(im, ax=ax, shrink=0.78, label="Consensus index")
                    b.save_figure(
                        fig, LEVEL_DIFF, f"consensus_k{k}",
                        title=f"共识聚类矩阵（k={k}）",
                        caption=f"k={k} 时 {n_samples} 个样本的共识矩阵（{n_points} 次 80% 重抽样 KMeans），样本按聚类与第一因子排序；silhouette={_fmt(consensus_results[k]['silhouette'],4)}，稳定性 ARI={_fmt(consensus_results[k]['stability'],4)}。",
                        how_to="颜色越深表示两个样本被分到同一簇的频率越高；沿对角线的清晰方块对应稳定分型。",
                        method=f"多视图共识聚类（KMeans，k={k}，重抽样 {n_points} 次，平均连接切树）",
                        params={"k": k, "n_resamples": n_points, "silhouette": consensus_results[k]["silhouette"]},
                    )
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                try:
                    sil_samples = silhouette_samples(dist, best_labels, metric="precomputed")
                    order_sil = np.argsort(sil_samples)
                    colors_sil = [palette[int(best_labels[i]) % len(palette)] for i in order_sil]
                    ax.barh(np.arange(n_samples), sil_samples[order_sil], color=colors_sil)
                    ax.axvline(0, color=theme_colors["muted"], lw=0.6)
                except Exception:  # noqa: BLE001
                    pass
                ax.set_yticks([]); ax.set_xlabel("Silhouette value")
                ax.set_title(f"Silhouette (k={best_k}, mean={_fmt(best_res['silhouette'],2)})")
                b.save_figure(
                    fig, LEVEL_DIFF, "consensus_silhouette",
                    title="共识聚类轮廓系数图",
                    caption=f"最佳 k={best_k} 共识聚类的样本轮廓系数（n={n_samples}），平均值={_fmt(best_res['silhouette'],4)}；正轮廓越接近 1 表示分型越紧致。",
                    how_to="纵轴为按轮廓系数排序的样本，横轴为轮廓系数，颜色为所属簇；整体越靠右且为正说明分型合理。",
                    method="预计算多视图距离 + silhouette_samples",
                    params={"k": best_k, "silhouette": best_res["silhouette"]},
                )
                fig, ax = plt.subplots(figsize=(3.8, 3.2))
                xs_c = mofa_out["scores"][:, 0]
                ys_c = mofa_out["scores"][:, 1] if mofa_out["scores"].shape[1] > 1 else np.zeros(n_samples)
                for c in sorted(set(best_labels.tolist())):
                    idx_c = np.where(best_labels == c)[0]
                    ax.scatter(xs_c[idx_c], ys_c[idx_c], s=24, alpha=0.8,
                               color=palette[(int(c) - 1) % len(palette)], label=f"C{c} (n={len(idx_c)})", linewidths=0)
                _safe_legend(ax, fontsize=6)
                ax.set_xlabel("Joint factor 1"); ax.set_ylabel("Joint factor 2")
                ax.set_title(f"Consensus clusters (k={best_k})")
                b.save_figure(
                    fig, LEVEL_DIFF, "consensus_cluster_scatter",
                    title="共识聚类分型散点",
                    caption=f"最佳 k={best_k} 共识聚类在联合因子 F1/F2 空间中的样本分布（n={n_samples}），silhouette={_fmt(best_res['silhouette'],4)}"
                            + (f"，与真实标签 ARI={_fmt(float(best_row['ari_labels']),4)}" if true_label_map else "") + "。",
                    how_to="每个点为样本，颜色为共识聚类簇；簇在低维因子空间分离越清楚，分型越稳定。",
                    method="共识聚类标签 + 联合 SVD 因子得分散点",
                    params={"k": best_k, "n_samples": n_samples},
                )
                fig, ax = plt.subplots(figsize=(4.0, 2.9))
                x_k = np.arange(len(metrics_df))
                width = 0.2
                for j, (col_m, label_m) in enumerate((("silhouette", "Silhouette"), ("ari_labels", "ARI vs labels"),
                                                      ("nmi_labels", "NMI vs labels"), ("stability_mean_ari", "Stability ARI"))):
                    if col_m in metrics_df.columns:
                        ax.bar(x_k + (j - 1.5) * width, metrics_df[col_m].fillna(0).to_numpy(dtype=float),
                               width=width, label=label_m, color=palette[j % len(palette)])
                ax.set_xticks(x_k); ax.set_xticklabels([str(int(k)) for k in metrics_df["k"]], fontsize=7)
                ax.set_xlabel("k (number of clusters)"); ax.set_ylabel("Score")
                ax.set_title("Consensus clustering metrics")
                _safe_legend(ax, fontsize=5.5)
                b.save_figure(
                    fig, LEVEL_DIFF, "consensus_metrics_bar",
                    title="共识聚类指标随 k 变化",
                    caption=f"k={', '.join(str(int(k)) for k in metrics_df['k'])} 的 silhouette、与标签 ARI/NMI 及重抽样稳定性 ARI 对比；最佳 silhouette k={best_k}（{_fmt(best_res['silhouette'],3)}）。",
                    how_to="横轴为簇数 k，纵轴为指标值；综合轮廓系数/稳定性/ARI 选择最佳分型 k。",
                    method="多视图共识聚类指标汇总",
                    params={"best_k": best_k, "n_points": n_points},
                )
                fig, ax = plt.subplots(figsize=(3.8, 3.0))
                for k in k_values:
                    C_k = consensus_results[k]["matrix"]
                    vals_cdf = np.sort(C_k[~np.eye(n_samples, dtype=bool)])
                    ax.plot(vals_cdf, np.linspace(0, 1, len(vals_cdf)), lw=1.1,
                            color=palette[(k - 2) % len(palette)], label=f"k={k}")
                ax.set_xlabel("Consensus index"); ax.set_ylabel("CDF")
                ax.set_title("Consensus CDF")
                _safe_legend(ax, fontsize=6)
                b.save_figure(
                    fig, LEVEL_DIFF, "consensus_cdf",
                    title="共识聚类 CDF 曲线",
                    caption=f"k=2..{k_max} 各共识矩阵非对角元素的累积分布曲线；曲线越靠近两端且平坦表示共识分型越稳定。",
                    how_to="横轴为共识指数（0-1），纵轴为累积概率；理想共识矩阵的 CDF 在 0/1 附近陡升。",
                    method="共识矩阵经验 CDF",
                    params={"k_values": k_values, "n_points": n_points},
                )
            consensus_metrics = {
                "best_k": best_k, "silhouette": float(best_res["silhouette"]),
                "ari_labels": float(best_row["ari_labels"]) if np.isfinite(best_row["ari_labels"]) else None,
                "nmi_labels": float(best_row["nmi_labels"]) if np.isfinite(best_row["nmi_labels"]) else None,
                "stability_mean_ari": float(best_res["stability"]),
                "n_resamples": n_points,
            }
        except Exception as exc:  # noqa: BLE001
            warnings_list.append(f"consensus clustering skipped: {exc}")
            if not b.has_table(LEVEL_DIFF, "consensus_metrics"):
                b.write_table(_status_table("NOT_APPLICABLE", f"consensus clustering failed: {exc}"),
                              LEVEL_DIFF, "consensus_metrics", title="共识聚类（不可用）",
                              caption="多视图共识聚类未完成，详见 summary warnings。")
    else:
        not_applicable.append("consensus clustering (too few samples/views)")
        b.write_table(_status_table("NOT_APPLICABLE", "need >=6 common samples and >=1 valid view"),
                      LEVEL_DIFF, "consensus_metrics", title="共识聚类（不可用）",
                      caption="共同样本或有效视图不足，未运行多视图共识聚类。")

    # ---- cross-omics GSVA/ssGSEA scoring using repository gene sets
    gsva_metrics: dict[str, Any] = {}
    mappable_views = [r["view"] for r in coverage_rows if r.get("status") == "ok"] if "coverage_rows" in locals() else []
    if gmt_sets and mappable_views:
        from .genesets import load_registry  # noqa: F401 - ensure bundled gene set source is available
        score_rows = []
        view_score_mats: dict[str, dict[str, Any]] = {}
        for vname in mappable_views:
            v = views_by_name[vname]; tok = _view_short(vname)
            zdf = v["z"]
            Z = zdf.to_numpy(dtype=float)
            feats = [str(f) for f in zdf.index]
            feat_set = set(feats)
            P = np.zeros_like(Z)
            for s_i in range(Z.shape[1]):
                P[:, s_i] = (rankdata(Z[:, s_i], method="average") - 0.5) / max(Z.shape[0], 1)
            set_scores: dict[str, dict[str, Any]] = {}
            for set_id, gs in gmt_sets:
                idx = [i for i, f in enumerate(feats) if f in gs]
                if len(idx) < 3:
                    continue
                gs_arr = Z[idx].mean(axis=0)
                ss_arr = P[idx].mean(axis=0)
                set_scores[set_id] = {"n_genes": len(idx), "gsva": gs_arr, "ssgsea": ss_arr}
                for s_i, s_id in enumerate(common_samples):
                    score_rows.append({
                        "view": vname, "set_id": set_id, "n_genes": len(idx), "sample": s_id,
                        "gsva_score": float(gs_arr[s_i]), "ssgsea_score": float(ss_arr[s_i]),
                    })
            view_score_mats[vname] = set_scores
        if score_rows:
            score_df = pd.DataFrame(score_rows)
            b.write_table(
                score_df, LEVEL_ENRICH, "cross_omics_pathway_scores",
                title="跨组学 GSVA/ssGSEA 通路评分",
                caption=f"{len(mappable_views)} 个可映射视图（{', '.join(mappable_views)}）在 {len(gmt_sets)} 个 Hallmark 集合上的 GSVA 风格 z 评分与 rank ssGSEA 评分；共 {len(score_df)} 行（含 {n_samples} 样本）。",
            )
            with _plate() as plt:
                for vname in mappable_views:
                    tok = _view_short(vname)
                    set_scores = view_score_mats[vname]
                    if not set_scores:
                        continue
                    ids = sorted(set_scores.keys())
                    arr = np.vstack([set_scores[s]["gsva"] for s in ids])
                    var_s = np.var(arr, axis=1)
                    top_idx = np.argsort(-var_s)[: min(15, len(ids))]
                    hm = arr[top_idx, :]
                    fig, ax = plt.subplots(figsize=(5.0, 4.3))
                    im = ax.imshow(hm, aspect="auto", cmap=cmap_div, interpolation="nearest")
                    ax.set_yticks(range(len(top_idx)))
                    ax.set_yticklabels([ids[i].replace("HALLMARK_", "")[:28] for i in top_idx], fontsize=6)
                    ax.set_xticks(range(n_samples))
                    ax.set_xticklabels(common_samples, rotation=90, fontsize=4.5)
                    ax.set_xlabel("Samples"); ax.set_title(f"{vname} GSVA scores (top {len(top_idx)} sets)")
                    fig.colorbar(im, ax=ax, shrink=0.75, label="GSVA-style score")
                    b.save_figure(
                        fig, LEVEL_ENRICH, f"cross_omics_gsva_heatmap_{tok}",
                        title=f"{vname} 视图通路 GSVA 评分热图",
                        caption=f"{vname} 视图 {len(ids)} 个 Hallmark 集合中按样本方差取前 {len(top_idx)} 个的 GSVA 风格通路评分（n={n_samples} 样本）；评分最高 {_fmt(float(hm.max()),3)}、最低 {_fmt(float(hm.min()),3)}。",
                        how_to="行=Hallmark 集合（按变异度筛选），列=样本；红/蓝表示相对高/低的基因集平均标准化表达。",
                        method="特征 z 标准化 + 集合内均值（GSVA 风格）",
                        params={"view": vname, "n_sets_total": len(ids), "n_sets_shown": int(len(top_idx))},
                    )
            if len(mappable_views) >= 2:
                pair_gsva_rows = []
                summary_gsva_rows = []
                first_pair_rows = None
                for ia in range(len(mappable_views)):
                    for ib in range(ia + 1, len(mappable_views)):
                        va_name, vb_name = mappable_views[ia], mappable_views[ib]
                        sa_d, sb_d = view_score_mats[va_name], view_score_mats[vb_name]
                        common_sets = sorted(set(sa_d.keys()) & set(sb_d.keys()))
                        rows_p = []
                        for sid in common_sets:
                            ga, gb = sa_d[sid]["gsva"], sb_d[sid]["gsva"]
                            ssa, ssb = sa_d[sid]["ssgsea"], sb_d[sid]["ssgsea"]
                            rows_p.append({
                                "view_a": va_name, "view_b": vb_name, "set_id": sid,
                                "n_genes_a": sa_d[sid]["n_genes"], "n_genes_b": sb_d[sid]["n_genes"],
                                "gsva_pearson": _pearson(ga, gb), "gsva_spearman": _spearman(ga, gb),
                                "ssgsea_pearson": _pearson(ssa, ssb), "ssgsea_spearman": _spearman(ssa, ssb),
                                "mean_gsva_diff": float(np.mean(gb) - np.mean(ga)),
                                "mean_ssgsea_diff": float(np.mean(ssb) - np.mean(ssa)),
                            })
                        rows_df = pd.DataFrame(rows_p)
                        pair_gsva_rows.append(rows_df)
                        if first_pair_rows is None:
                            first_pair_rows = rows_df
                        summary_gsva_rows.append({
                            "view_a": va_name, "view_b": vb_name, "n_common_sets": len(rows_df),
                            "mean_gsva_correlation": float(rows_df["gsva_pearson"].mean()),
                            "median_gsva_correlation": float(rows_df["gsva_pearson"].median()),
                            "mean_ssgsea_correlation": float(rows_df["ssgsea_pearson"].mean()),
                            "n_positive_gsva_corr": int((rows_df["gsva_pearson"] > 0).sum()),
                            "n_negative_gsva_corr": int((rows_df["gsva_pearson"] < 0).sum()),
                        })
                concat_pairs = pd.concat(pair_gsva_rows, ignore_index=True) if pair_gsva_rows else _status_table("NOT_APPLICABLE", "no pairs")
                b.write_table(
                    concat_pairs, LEVEL_ENRICH, "cross_omics_pathway_concordance",
                    title="跨视图通路活性一致性",
                    caption=f"{len(mappable_views)} 个可映射视图两两比较共同 Hallmark 集合的 GSVA/ssGSEA 样本评分相关；首对 {mappable_views[0]}–{mappable_views[1]} 平均 GSVA Pearson r={_fmt(float(first_pair_rows['gsva_pearson'].mean()),4) if first_pair_rows is not None and len(first_pair_rows) else 'NA'}。",
                )
                sum_gsva_df = pd.DataFrame(summary_gsva_rows)
                b.write_table(
                    sum_gsva_df, LEVEL_ENRICH, "cross_omics_pathway_summary",
                    title="跨视图通路活性一致性汇总",
                    caption=f"{len(sum_gsva_df)} 个视图对的平均 GSVA 相关范围 {_fmt(sum_gsva_df['mean_gsva_correlation'].min(),3)}–{_fmt(sum_gsva_df['mean_gsva_correlation'].max(),3)}；首对共同集合 {int(sum_gsva_df.iloc[0]['n_common_sets'])} 个。",
                )
                if first_pair_rows is not None and len(first_pair_rows):
                    va_name, vb_name = mappable_views[0], mappable_views[1]
                    tok_a, tok_b = _view_short(va_name), _view_short(vb_name)
                    sa_d, sb_d = view_score_mats[va_name], view_score_mats[vb_name]
                    mean_a = np.array([float(np.mean(sa_d[s]["gsva"])) for s in first_pair_rows["set_id"]])
                    mean_b = np.array([float(np.mean(sb_d[s]["gsva"])) for s in first_pair_rows["set_id"]])
                    rho_mean = _spearman(mean_a, mean_b)
                    with _plate() as plt:
                        fig, ax = plt.subplots(figsize=(3.8, 3.2))
                        ax.scatter(mean_a, mean_b, s=18, color=palette[0], alpha=0.75, linewidths=0)
                        top_sets = first_pair_rows.assign(abs_diff=first_pair_rows["mean_gsva_diff"].abs()).sort_values(
                            ["abs_diff", "set_id"], ascending=[False, True], kind="mergesort").head(5)
                        mean_map_a = dict(zip(first_pair_rows["set_id"], mean_a))
                        mean_map_b = dict(zip(first_pair_rows["set_id"], mean_b))
                        for _, rw in top_sets.iterrows():
                            ax.annotate(str(rw["set_id"]).replace("HALLMARK_", "")[:18],
                                        (mean_map_a[rw["set_id"]], mean_map_b[rw["set_id"]]), fontsize=5.5)
                        ax.set_xlabel(f"Mean GSVA score ({va_name})"); ax.set_ylabel(f"Mean GSVA score ({vb_name})")
                        ax.set_title(f"Cross-omics pathway activity (rho={_fmt(rho_mean,2)})")
                        b.save_figure(
                            fig, LEVEL_ENRICH, "cross_omics_gsva_scatter",
                            title="跨视图通路活性均值散点",
                            caption=f"{va_name} 与 {vb_name} 两视图 {len(first_pair_rows)} 个共同 Hallmark 集合的平均 GSVA 风格评分散点；Spearman rho={_fmt(rho_mean,4)}，标注集合均值差前 5 集合。",
                            how_to="每个点为 Hallmark 集合，横/纵轴为两视图中的平均通路活性；沿对角线说明两视图通路活性一致。",
                            method="GSVA 风格集合均值 z 评分（样本均值）+ 散点",
                            params={"view_a": va_name, "view_b": vb_name, "n_sets": len(first_pair_rows)},
                        )
                        fig, ax = plt.subplots(figsize=(4.6, 3.4))
                        bar_c = first_pair_rows.sort_values(["gsva_spearman", "set_id"], ascending=[True, True], kind="mergesort").head(15).iloc[::-1]
                        ax.barh(np.arange(len(bar_c)), bar_c["gsva_spearman"],
                                color=[palette[2] if v >= 0 else palette[1] for v in bar_c["gsva_spearman"]])
                        ax.set_yticks(np.arange(len(bar_c)))
                        ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:28] for s in bar_c["set_id"]], fontsize=6)
                        ax.axvline(0, color=theme_colors["muted"], lw=0.7)
                        ax.set_xlabel("GSVA score Pearson r across samples")
                        ax.set_title(f"Pathway concordance {tok_a} vs {tok_b}")
                        b.save_figure(
                            fig, LEVEL_ENRICH, "cross_omics_gsva_corr_bar",
                            title="跨视图通路活性相关条形图",
                            caption=f"{va_name} 与 {vb_name} 共同集合中样本级 GSVA 评分 Pearson r 最低/最高前 15 个集合展示（全部 {len(first_pair_rows)} 个）；负相关以红棕色标出。",
                            how_to="横轴为两视图中样本级通路评分的 Pearson 相关，纵轴为 Hallmark 集合；正值表示两视图通路活性同向变化。",
                            method="逐集合样本级评分相关 + 条形图",
                            params={"view_a": va_name, "view_b": vb_name, "n_sets_shown": int(len(bar_c))},
                        )
                # group differential pathway activity on first mappable view
                if group_levels and len(group_levels) >= 2 and ref_val and tgt_val:
                    vname = mappable_views[0]; sa_d = view_score_mats[vname]
                    lab_samples = [s for s in common_samples if groups is not None and pd.notna(groups.get(s)) and str(groups.get(s)) in (ref_val, tgt_val)]
                    n_r = sum(1 for s in lab_samples if str(groups.get(s)) == ref_val)
                    n_t = sum(1 for s in lab_samples if str(groups.get(s)) == tgt_val)
                    if len(lab_samples) >= 4 and n_r >= 2 and n_t >= 2:
                        idx_r = [common_samples.index(s) for s in lab_samples if str(groups.get(s)) == ref_val]
                        idx_t = [common_samples.index(s) for s in lab_samples if str(groups.get(s)) == tgt_val]
                        rows_gd = []
                        for sid in sorted(sa_d.keys()):
                            vals_s = sa_d[sid]["gsva"]
                            vr, vt = vals_s[idx_r], vals_s[idx_t]
                            try:
                                tt = stats.ttest_ind(vt, vr, equal_var=False)
                                t_st, p_v = float(tt.statistic), float(tt.pvalue)
                            except Exception:  # noqa: BLE001
                                t_st, p_v = float("nan"), float("nan")
                            rows_gd.append({"set_id": sid, "n_genes": sa_d[sid]["n_genes"],
                                            "mean_reference": float(np.mean(vr)), "mean_target": float(np.mean(vt)),
                                            "diff": float(np.mean(vt) - np.mean(vr)), "t_stat": t_st, "p_value": p_v})
                        gd_df = pd.DataFrame(rows_gd)
                        gd_df["q_value"] = _bh(gd_df["p_value"].fillna(1.0).to_numpy(dtype=float))
                        gd_df["significant"] = gd_df["q_value"] < float(alpha)
                        gd_df = gd_df.sort_values(["q_value", "p_value", "set_id"], kind="mergesort")
                        b.write_table(
                            gd_df, LEVEL_ENRICH, "cross_omics_gsva_group_diff",
                            title="通路活性分组差异",
                            caption=f"{vname} 视图 GSVA 通路评分在 {ref_val}(n={n_r}) vs {tgt_val}(n={n_t}) 的 Welch t 检验：{len(gd_df)} 集合，q<{alpha:g} 显著 {int(gd_df['significant'].sum())} 个；最大 |diff|={_fmt(gd_df['diff'].abs().max(),4)}。",
                        )
                        with _plate() as plt:
                            fig, ax = plt.subplots(figsize=(4.4, 3.2))
                            top_gd = gd_df.head(15).iloc[::-1]
                            ax.barh(np.arange(len(top_gd)), top_gd["diff"],
                                    color=[palette[1] if s else palette[0] for s in top_gd["significant"]])
                            ax.set_yticks(np.arange(len(top_gd)))
                            ax.set_yticklabels([str(s).replace("HALLMARK_", "")[:28] for s in top_gd["set_id"]], fontsize=6)
                            ax.axvline(0, color=theme_colors["muted"], lw=0.7)
                            ax.set_xlabel(f"GSVA score diff ({tgt_val} - {ref_val})")
                            ax.set_title(f"{vname} pathway activity by group")
                            b.save_figure(
                                fig, LEVEL_ENRICH, "cross_omics_gsva_group_diff",
                                title="通路活性分组差异条形图",
                                caption=f"{vname} 视图 {ref_val}(n={n_r}) vs {tgt_val}(n={n_t}) 的 GSVA 通路评分差异前 15 集合（q<{alpha:g} 显著 {int(gd_df['significant'].sum())} 个，红棕色为显著）。",
                                how_to="横轴为第二组减第一组的平均通路活性差，纵轴为 Hallmark 集合；颜色区分是否通过 BH q 阈值。",
                                method="GSVA 风格评分 + Welch t 检验 + BH q",
                                params={"view": vname, "reference": ref_val, "target": tgt_val},
                            )
                status_gsva = pd.DataFrame([{
                    "status": "ok", "n_mappable_views": len(mappable_views),
                    "mappable_views": ",".join(mappable_views), "n_sets_scored": len(set(score_df["set_id"])),
                    "n_sets_first_view": len(view_score_mats[mappable_views[0]]),
                    "gmt": gmt_source, "within_view_scoring": "GSVA-style mean z + rank percentile ssGSEA",
                }])
                b.write_table(
                    status_gsva, LEVEL_ENRICH, "cross_omics_gsva_status",
                    title="跨组学 GSVA/ssGSEA 评分状态",
                    caption=f"GSVA/ssGSEA 跨组学评分完成：{len(mappable_views)} 个可映射视图，首视图 {len(view_score_mats[mappable_views[0]])} 个集合；使用仓库自带 {gmt_source}。",
                )
                gsva_metrics = {
                    "n_mappable_views": len(mappable_views), "mappable_views": mappable_views,
                    "n_sets_first_view": int(len(view_score_mats[mappable_views[0]])),
                    "n_score_rows": int(len(score_df)),
                }
                if first_pair_rows is not None and len(first_pair_rows):
                    gsva_metrics["first_pair_mean_gsva_correlation"] = float(first_pair_rows["gsva_pearson"].mean())
            else:
                status_gsva = pd.DataFrame([{
                    "status": "NOT_APPLICABLE", "reason": "need >=2 mappable views for cross-omics comparison",
                    "n_mappable_views": len(mappable_views), "mappable_views": ",".join(mappable_views),
                    "gmt": gmt_source,
                }])
                b.write_table(
                    status_gsva, LEVEL_ENRICH, "cross_omics_gsva_status",
                    title="跨组学 GSVA/ssGSEA 评分状态",
                    caption=f"仅 {len(mappable_views)} 个视图可映射到 Hallmark（需要 ≥2 个才能比较跨组学通路活性）；已产出单视图评分表/热图，跨视图比较诚实降级。",
                )
                gsva_metrics = {"n_mappable_views": len(mappable_views), "mappable_views": mappable_views}
        else:
            not_applicable.append("GSVA/ssGSEA scores (no Hallmark sets with >=3 mapped features)")
            b.write_table(_status_table("NOT_APPLICABLE", "no Hallmark set has >=3 features in mappable views"),
                          LEVEL_ENRICH, "cross_omics_gsva_status", title="跨组学 GSVA/ssGSEA 评分（不可用）",
                          caption="可映射视图的 Hallmark 集合均少于 3 个特征，未计算 GSVA/ssGSEA 评分。")
    else:
        not_applicable.append("cross-omics GSVA/ssGSEA scoring (no mappable views or GMT)")
        b.write_table(_status_table("NOT_APPLICABLE", "no view with sufficient Hallmark mapping or GMT missing"),
                      LEVEL_ENRICH, "cross_omics_gsva_status", title="跨组学 GSVA/ssGSEA 评分（不可用）",
                      caption="缺少 GMT 或没有特征可映射到基因集（特征命名需为基因符号），未计算跨组学 GSVA/ssGSEA 评分；已诚实降级。")

    # ---- summary + manifest
    counts = _count_outputs(package)
    key_metrics: dict[str, Any] = {
        "n_views_valid": n_views, "n_samples_common": n_samples,
        "n_samples_labeled": len(label_samples_in_common),
        "group_levels": group_levels, "reference": ref_val, "target": tgt_val,
        "wgcna": {
            "n_modules": len(wgcna_out["module_names"]) if wgcna_out is not None else 0,
            "max_abs_module_trait_r": float(wgcna_out["assoc_df"]["r"].abs().max()) if wgcna_out is not None else None,
            "trait_source": wgcna_out["trait_source"] if wgcna_out is not None else None,
        },
        "mofa": {
            "n_factors": int(mofa_out["scores"].shape[1]) if mofa_out is not None else 0,
            "top_variance_explained_pct": float(mofa_out["overall_variance_pct"][0]) if mofa_out is not None else None,
        },
        "diablo": diablo_metrics, "consensus": consensus_metrics,
        "pathway": pathway_metrics, "gsva": gsva_metrics,
        "interaction": interaction_metrics,
        "cross_view_correlation": {
            "n_pairs": len(corr_summary_rows),
            "max_abs_r": float(max([r["max_abs_r"] for r in corr_summary_rows], default=float("nan"))),
        },
    }
    summary = {
        "schema": SCHEMA,
        "family": FAMILY,
        "mode": "sample_level_multiomics",
        "status": "ok",
        "params": {"seed": int(seed), "alpha": float(alpha), "top_n": int(top_n),
                   "reference": ref_val, "target": tgt_val},
        "inputs": {
            "views": [
                {"view": v["name"], "role": v["role"], "file_name": v["info"].get("file_name"),
                 "sha256": v["info"].get("sha256"), "source": v["info"].get("source"),
                 "n_features_used": int(v["raw"].shape[0]), "n_samples_used": n_samples}
                for v in valid_views
            ],
            "labels": {
                "file_name": label_info.get("file_name") if label_info is not None else None,
                "sha256": label_info.get("sha256") if label_info is not None else None,
                "group_col": label_info.get("group_col") if label_info is not None else None,
                "n_groups": len(group_levels),
            },
            "gmt": gmt_source,
        },
        "counts": {
            "n_figures": len(b.figures), "n_tables": len(b.tables),
            "n_views_valid": n_views, "n_samples_common": n_samples,
            "package_counts_after_run": counts,
        },
        "key_metrics": _jsonable(key_metrics),
        "reference": _jsonable(r_ref),
        "not_applicable": not_applicable,
        "warnings": warnings_list,
        "limitations": [
            "样本级整合要求各视图样本 ID 可对齐；共同样本交集外的样本不参与整合分析。",
            "MOFA2 采用 MOFA2 式块缩放联合 SVD 等价实现（本机 MOFA2 R 包依赖的 mofapy2 Python 后端不可用），并在 R base 参考中对照奇异值/方差。",
            "DIABLO 判别在 R mixOmics 可用时调用 block.splsda 做变量选择，并用 Python 多块 PLS-DA 分层交叉验证给出 OOF AUC；若 mixOmics 不可用则仅用 Python 等价实现。",
            "通路映射与跨组学 GSVA/ssGSEA 需要视图特征为可映射的基因符号；非基因命名空间的特征（如代谢物编号）以覆盖表与状态表诚实说明。",
            "所有通路基因集来自仓库自带 MSigDB Hallmark（CC BY 4.0），未新增受限许可资产；运行期不联网。",
        ],
        "outputs": {"manifest": MANIFEST_REL, "summary_json": SUMMARY_JSON_REL,
                    "summary_md": SUMMARY_MD_REL, "reference_dir": ref_dir_rel},
    }
    summary = _jsonable(summary)
    _write_side_summary(package, summary)
    manifest = {"family": FAMILY, "mode": "sample_level_multiomics",
                "figures": b.figures, "tables": b.tables, "summary": summary}
    _write_manifest(package, manifest)
    return manifest


# --------------------------------------------------------------------------- shared helpers


def _mofa_svd(valid_views: list[dict[str, Any]]) -> dict[str, Any]:
    """MOFA2-style block-scaled joint SVD factor decomposition.

    Each view is z-standardized per feature (ddof=1) and divided by sqrt(n_features)
    so every view carries equal total variance weight.  Deterministic sign alignment
    keeps the largest absolute loading positive per factor.
    """
    blocks = []
    slices: dict[str, slice] = {}
    view_names = [v["name"] for v in valid_views]
    start = 0
    for v in valid_views:
        Z = v["z"].to_numpy(dtype=float).T  # samples x features
        p_v = Z.shape[1]
        W = Z / math.sqrt(max(p_v, 1))
        blocks.append(W)
        slices[v["name"]] = slice(start, start + p_v)
        start += p_v
    W_all = np.column_stack(blocks)
    n, total_p = W_all.shape
    u, d_all, vt = np.linalg.svd(W_all, full_matrices=False)
    k = int(max(1, min(5, n - 1 if n > 1 else 1, total_p)))
    u, d, vt = u[:, :k], d_all[:k], vt[:k, :]
    for c in range(k):
        idx = int(np.argmax(np.abs(vt[c])))
        if vt[c, idx] < 0:
            vt[c] = -vt[c]
            u[:, c] = -u[:, c]
    scores = u * d
    total_sq = float(np.sum(d_all ** 2))
    overall_pct = (d ** 2) / total_sq * 100.0 if total_sq > 0 else np.zeros(k)
    view_variance_pct: dict[str, list[float]] = {}
    for v in valid_views:
        name = v["name"]
        sl = slices[name]
        share = np.sum(vt[:, sl] ** 2, axis=1)
        vpct = (d ** 2) * share / max(n - 1, 1) * 100.0
        view_variance_pct[name] = [float(x) for x in vpct]
    loadings_full: dict[str, pd.DataFrame] = {}
    top_rows = []
    for c in range(k):
        factor_name = f"F{c + 1}"
        per_view_rows = []
        for v in valid_views:
            name = v["name"]
            sl = slices[name]
            feats = [str(f) for f in v["z"].index]
            loadings = vt[c, sl]
            order = sorted(range(len(feats)), key=lambda i: (-abs(float(loadings[i])), feats[i]))
            for rank_i, idx_f in enumerate(order[:10]):
                row = {"factor": factor_name, "view": name, "feature": feats[idx_f],
                       "loading": float(loadings[idx_f]), "abs_loading": abs(float(loadings[idx_f])),
                       "rank_in_view": rank_i + 1}
                top_rows.append(row)
                per_view_rows.append(row)
        per_view_rows = sorted(per_view_rows, key=lambda r: (-r["abs_loading"], r["view"], r["feature"]))
        loadings_full[factor_name] = pd.DataFrame(per_view_rows)
    top_df = pd.DataFrame(top_rows)
    return {
        "scores": scores, "singular": d, "overall_variance_pct": overall_pct,
        "view_variance_pct": view_variance_pct,
        "loadings_full": loadings_full, "loadings_top": top_df,
        "slices": slices, "view_names": view_names,
    }


def _count_outputs(package: Path) -> dict[str, Any]:
    package = Path(package)
    files = [p for p in package.rglob("*") if p.is_file()] if package.is_dir() else []
    fig_stems: set[str] = set()
    fig_files = 0
    table_files = 0
    table_text_files = 0
    memory_mb = 0.0
    for p in files:
        try:
            memory_mb += p.stat().st_size / 1e6
        except OSError:
            pass
        suffix = p.suffix.lower()
        if suffix in FIGURE_EXTS:
            fig_files += 1
            fig_stems.add(p.with_suffix("").relative_to(package).as_posix())
        if suffix in TABLE_EXTS:
            table_files += 1
            if suffix in (".tsv", ".csv"):
                table_text_files += 1
    return {
        "total_files": int(len(files)),
        "figure_files": int(fig_files),
        "distinct_figures": int(len(fig_stems)),
        "table_files": int(table_files),
        "distinct_tables": int(table_text_files),
        "size_mb": round(memory_mb, 3),
    }


def _write_manifest(package: Path, manifest: dict[str, Any]) -> None:
    path = Path(package) / MANIFEST_REL
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_jsonable(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _write_side_summary(package: Path, summary: dict[str, Any]) -> None:
    package = Path(package)
    (package / "0.SupFile").mkdir(parents=True, exist_ok=True)
    json_path = package / SUMMARY_JSON_REL
    json_path.write_text(json.dumps(_jsonable(summary), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# 多组学深度整合摘要",
        "",
        f"- 模块: `{FAMILY}` (schema `{SCHEMA}`)",
        f"- 模式: `{summary.get('mode', '')}`",
        f"- 状态: `{summary.get('status', '')}`" + (f"（{summary.get('reason', '')}）" if summary.get("reason") else ""),
        f"- 参数: seed={summary.get('params', {}).get('seed')}, alpha={summary.get('params', {}).get('alpha')}, top_n={summary.get('params', {}).get('top_n')}",
    ]
    counts = summary.get("counts", {})
    if counts:
        lines.append(
            "- 输出规模: 图 {n_fig} 张（PNG+PDF 同 stem 去重），表 {n_tab} 张；包内文件统计 {pkg}".format(
                n_fig=counts.get("n_figures", 0), n_tab=counts.get("n_tables", 0),
                pkg=json.dumps(counts.get("package_counts_after_run", {}), ensure_ascii=False),
            )
        )
    if summary.get("inputs"):
        lines.append(f"- 输入: `{json.dumps(summary.get('inputs'), ensure_ascii=False)}`")
    if summary.get("key_metrics"):
        lines.append("- 关键指标（真实计算值）:")
        lines.append("```json")
        lines.extend(json.dumps(summary["key_metrics"], ensure_ascii=False, indent=2).splitlines())
        lines.append("```")
    if summary.get("reference"):
        ref = summary["reference"]
        lines.append(f"- 独立参考对照: status=`{ref.get('status', '')}`" +
                     (f", mixOmics=`{ref.get('mixomics_status', '')}`" if ref.get("mixomics_status") else "") +
                     (f", max_abs_diffs=`{json.dumps(ref.get('max_abs_diffs', {}), ensure_ascii=False)}`" if ref.get("max_abs_diffs") else ""))
    if summary.get("not_applicable"):
        lines.append("- 不可用/需样本级输入的方法:")
        lines.extend(f"  - {item}" for item in summary["not_applicable"])
    if summary.get("warnings"):
        lines.append("- 警告:")
        lines.extend(f"  - {item}" for item in summary["warnings"])
    if summary.get("limitations"):
        lines.append("- 限制与口径说明:")
        lines.extend(f"  - {item}" for item in summary["limitations"])
    lines.append("")
    lines.append(f"清单文件: `{MANIFEST_REL}`")
    lines.append("")
    (package / SUMMARY_MD_REL).write_text("\n".join(lines), encoding="utf-8")


def _degraded_summary(mode: str, reason: str, package: Path, builder: _Builder | None, *,
                      seed: int, alpha: float, top_n: int,
                      view_infos: dict[str, Any] | None = None) -> dict[str, Any]:
    counts = _count_outputs(package)
    summary = {
        "schema": SCHEMA,
        "family": FAMILY,
        "mode": mode,
        "status": "degraded",
        "reason": reason,
        "params": {"seed": int(seed), "alpha": float(alpha), "top_n": int(top_n)},
        "counts": {
            "n_figures": len(builder.figures) if builder is not None else 0,
            "n_tables": len(builder.tables) if builder is not None else 0,
            "package_counts_after_run": counts,
        },
        "key_metrics": {},
        "reference": {"status": "skipped", "reason": reason},
        "not_applicable": [reason],
        "warnings": [reason],
        "limitations": [reason],
        "outputs": {"manifest": MANIFEST_REL, "summary_json": SUMMARY_JSON_REL,
                    "summary_md": SUMMARY_MD_REL, "reference_dir": REF_DIR_DEFAULT},
    }
    if view_infos:
        summary["view_infos"] = _jsonable(view_infos)
    return _jsonable(summary)


def _empty_manifest(mode: str, reason: str, package: Path, *, seed: int, alpha: float,
                    top_n: int) -> dict[str, Any]:
    package = Path(package)
    package.mkdir(parents=True, exist_ok=True)
    summary = _degraded_summary(mode, reason, package, None, seed=seed, alpha=alpha, top_n=top_n)
    _write_side_summary(package, summary)
    manifest = {"family": FAMILY, "mode": mode, "figures": [], "tables": [], "summary": summary}
    _write_manifest(package, manifest)
    return manifest


def run_multiomics_deep(
    package: Path,
    *,
    views: dict[str, Path | pd.DataFrame] | None = None,
    labels: Path | pd.DataFrame | None = None,
    reference: str | None = None,
    target: str | None = None,
    seed: int = 123,
    alpha: float = 0.05,
    top_n: int = 20,
) -> dict[str, Any]:
    """Run deep multi-omics integration into an existing delivery ``package``.

    Auto-detection:
    1. ``views`` explicitly supplied (non-empty mapping) -> sample-level multi-omics mode.
    2. Otherwise a gene-level scores file (``paired_statistics.csv``) found in the package ->
       gene-level concordance mode.
    3. Otherwise multi-omics view matrices discovered in package inputs -> sample-level mode.
    4. Otherwise a degraded manifest is written (no fabricated figures/tables).
    """
    package = Path(package)
    package.mkdir(parents=True, exist_ok=True)
    if views is not None:
        return _sample_mode(package, views, labels, reference=reference, target=target,
                            seed=int(seed), alpha=float(alpha), top_n=int(top_n))
    if _find_gene_scores(package) is not None:
        return _gene_mode(package, seed=int(seed), alpha=float(alpha), top_n=int(top_n))
    return _sample_mode(package, None, labels, reference=reference, target=target,
                        seed=int(seed), alpha=float(alpha), top_n=int(top_n))


__all__ = ["run_multiomics_deep"]










