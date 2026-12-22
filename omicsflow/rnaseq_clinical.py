"""Clinical / phenotype association module for bulk RNA-seq delivery (Epic V2-B).

Automatically detects phenotype variables from ``ctx['observations']`` /
``ctx['samplesheet']`` (binary/grouping, continuous, survival time/event) and runs:
grouping associations (Wilcoxon rank-sum or Kruskal-Wallis, reusing ``ctx['differential']``
standard results when available), continuous Spearman correlations, and univariate Cox
regression / Kaplan-Meier risk stratification when survival columns are present.
Missing continuous or survival variables are skipped explicitly and recorded in the
summary.  Outputs land under ``<package>/9.Advanced/clinical`` and follow the shared
deep-family manifest contract; deterministic, offline, fixed seed.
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

FAMILY = "clinical"
LEVEL = "9.Advanced"
REL = Path(LEVEL) / "clinical"
MANIFEST_NAME = "manifest.json"
MIN_SAMPLES = 4
MIN_GENES = 10
ALPHA = 0.05
MAX_PATHWAY_SETS = 300
TOP_TABLE_N = 100
TOP_EFFECT_N = 50
TOP_STATS_N = 15
TOP_EXPR_N = 20
COX_REFIT_MAX = 200
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}
_PDF_DATE = re.compile(rb"/(CreationDate|ModDate)\s*\([^)]*\)")

ID_COLUMNS = {"sample", "sample_id", "sampleid", "id", "subject", "subject_id", "patient", "patient_id"}
TECHNICAL_COLUMNS = {"batch", "lane", "run", "replicate", "replicate_id", "block", "flowcell",
                     "pool", "fastq", "file", "path", "filename", "library", "library_id",
                     "read1", "read2", "fastq_1", "fastq_2", "bam"}
_EVENT_POS = {"1", "true", "yes", "y", "dead", "deceased", "death", "event", "recurrence",
              "relapsed", "recurred", "progressed", "progress", "progression", "positive"}
_EVENT_NEG = {"0", "false", "no", "n", "alive", "living", "censored", "censor", "negative",
              "none", "diseasefree", "disease_free"}
_TIME_RE = re.compile(r"(^|[_-])(time|days|months|duration|followup|follow_up|survival)($|[_-])|_time$|time$")
_TIME_NAMES = {"os", "dfs", "pfs", "rfs", "dss", "efs", "ostime", "dfstime", "pfstime"}
_EVENT_RE = re.compile(r"(^|[_-])(event|status|vital|censor|censored|dead|death|recurrence|relapse|progress)($|[_-])")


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


def _safe_token(text: Any, maxlen: int = 48) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    if not token:
        token = "var"
    if len(token) > maxlen:
        token = token[:maxlen].rstrip("._-")
    return token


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
        except Exception:  # noqa: BLE001
            pass
        with _plate() as plt:
            fig.savefig(png, dpi=dpi, facecolor="white")
            fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
            plt.close(fig)
        _sanitize_pdf(pdf)
        entry = {
            "id": fid, "title": title, "caption": caption, "how_to": how_to,
            "png": png.relative_to(self.package).as_posix(),
            "pdf": pdf.relative_to(self.package).as_posix(),
            "method": method, "params": _jsonable(params or {}),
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
            "id": tid, "path": out.relative_to(self.package).as_posix(),
            "title": title, "caption": caption,
            "rows": int(len(frame)), "columns": int(len(frame.columns)),
        }
        self.tables.append(entry)
        return entry


# --------------------------------------------------------------------------- inputs
def _prepare_expression(ctx: dict[str, Any]) -> tuple[pd.DataFrame | None, str]:
    expr = ctx.get("vst")
    if not isinstance(expr, pd.DataFrame) or expr.empty:
        expr = ctx.get("normalised")
    if not isinstance(expr, pd.DataFrame) or expr.empty:
        return None, "ctx 中缺少非空的 vst/normalised 表达矩阵，跳过临床关联分析。"
    frame = expr.copy()
    frame.index = frame.index.astype(str)
    frame.columns = [str(c) for c in frame.columns]
    if frame.columns.duplicated().any():
        frame = frame.loc[:, ~frame.columns.duplicated()]
    frame = frame.apply(pd.to_numeric, errors="coerce")
    frame = frame.dropna(how="all")
    if frame.empty:
        return None, "表达矩阵没有可用的数值行，跳过临床关联分析。"
    frame = frame.dropna(axis=1, how="all")
    if frame.isna().any().any():
        row_means = frame.mean(axis=1, skipna=True)
        frame = frame.T.fillna(row_means).T.fillna(0.0)
    if frame.shape[1] < MIN_SAMPLES:
        return None, f"样本数 {frame.shape[1]} < {MIN_SAMPLES}，样本不足，跳过临床关联分析。"
    if frame.shape[0] < MIN_GENES:
        return None, f"基因数 {frame.shape[0]} < {MIN_GENES}，基因不足，跳过临床关联分析。"
    return frame.astype(float), ""


def _package_symbol_map(ctx: dict[str, Any]) -> dict[str, str]:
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
        except Exception:  # noqa: BLE001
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
    mapped = mapped.where(~bad, pd.Series(ids, index=ids)).astype(str).str.strip()
    mapped.index = ids
    real_symbols = (mapped != pd.Series(ids, index=ids)).mean() if len(ids) else 1.0
    if len(ids) and real_symbols < 0.05:
        extra = _package_symbol_map(ctx)
        if extra:
            mapped = mapped.where(mapped != pd.Series(ids, index=ids),
                                  pd.Series(extra).reindex(ids).fillna(mapped))
    return mapped


def _package_differential(ctx: dict[str, Any]) -> tuple[dict[str, pd.DataFrame], list[dict[str, Any]]]:
    """Read-only fallback to ctx['out_dir']/4.Differential when ctx lacks diff/contrasts."""
    out_dir = ctx.get("out_dir")
    if not out_dir:
        return {}, []
    try:
        diff_root = Path(out_dir) / "4.Differential"
    except (TypeError, ValueError):
        return {}, []
    if not diff_root.is_dir():
        return {}, []
    engine_path = diff_root / "engine.json"
    engine: dict[str, Any] = {}
    if engine_path.is_file():
        try:
            engine = json.loads(engine_path.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            engine = {}
    differential: dict[str, pd.DataFrame] = {}
    contrasts: list[dict[str, Any]] = []
    for item in engine.get("contrasts", []) or []:
        if not isinstance(item, dict):
            continue
        cid = str(item.get("id", "") or "")
        if not cid:
            continue
        table = str(item.get("table") or f"{cid}.tsv")
        candidates = [
            diff_root / table,
            diff_root / "differential" / Path(table).name,
            diff_root / "differential" / table,
        ]
        path = next((p for p in candidates if p.is_file()), None)
        if path is None:
            continue
        try:
            frame = pd.read_csv(path, sep="\t")
        except Exception:  # noqa: BLE001
            continue
        differential[cid] = frame
        contrasts.append({
            "id": cid,
            "reference": item.get("reference"),
            "target": item.get("target"),
            "variable": item.get("variable") or "group",
            "n_significant": item.get("n_significant"),
            "n_up": item.get("n_up"),
            "n_down": item.get("n_down"),
        })
    return differential, contrasts


def _metadata_for_samples(ctx: dict[str, Any], samples: list[str]) -> pd.DataFrame:
    meta = pd.DataFrame(index=pd.Index(samples, name="sample"))
    for key in ("observations", "samplesheet"):
        frame = ctx.get(key)
        if not isinstance(frame, pd.DataFrame) or frame.empty:
            continue
        work = frame.copy()
        sample_col = None
        for col in work.columns:
            if str(col).strip().lower() in {"sample", "sample_id", "sampleid"}:
                sample_col = col
                break
        if sample_col is not None:
            work[sample_col] = work[sample_col].astype(str)
            work = work.drop_duplicates(subset=[sample_col], keep="first").set_index(sample_col)
        elif len(set(map(str, work.index)) & set(samples)) > 0:
            work.index = work.index.astype(str)
            work = work.drop_duplicates(keep="first")
        else:
            first = work.columns[0]
            work[first] = work[first].astype(str)
            work = work.drop_duplicates(subset=[first], keep="first").set_index(first)
        for col in work.columns:
            vals = work[col].reindex(samples)
            if col not in meta.columns:
                meta[col] = vals
            else:
                meta[col] = meta[col].where(meta[col].notna(), vals)
    raw_groups = ctx.get("groups")
    if isinstance(raw_groups, pd.Series):
        series = raw_groups.copy()
        series.index = series.index.astype(str)
        name = str(series.name).strip() if series.name is not None and str(series.name).strip() else "group"
        vals = series.reindex(samples)
        if name in meta.columns:
            meta[name] = meta[name].where(meta[name].notna(), vals)
        else:
            meta.insert(0, name, vals)
    elif isinstance(raw_groups, dict):
        vals = pd.Series(raw_groups).reindex(samples)
        meta.insert(0, "group", vals)
    meta = meta.reset_index()
    return meta


def _fmt_level(value: Any) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    if isinstance(value, (bool, np.bool_)):
        return "TRUE" if bool(value) else "FALSE"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        num = float(value)
        if num.is_integer():
            return str(int(num))
        return f"{num:g}"
    return str(value).strip()


def _parse_event_value(value: Any) -> float:
    if value is None:
        return float("nan")
    try:
        if pd.isna(value):
            return float("nan")
    except (TypeError, ValueError):
        pass
    if isinstance(value, (bool, np.bool_)):
        return 1.0 if bool(value) else 0.0
    if isinstance(value, (int, np.integer)):
        return 1.0 if int(value) == 1 else 0.0 if int(value) == 0 else float("nan")
    if isinstance(value, (float, np.floating)):
        num = float(value)
        if math.isnan(num):
            return float("nan")
        return 1.0 if num == 1.0 else 0.0 if num == 0.0 else float("nan")
    text = str(value).strip().lower()
    if text in _EVENT_POS:
        return 1.0
    if text in _EVENT_NEG:
        return 0.0
    try:
        num = float(text)
    except ValueError:
        return float("nan")
    return 1.0 if num == 1.0 else 0.0 if num == 0.0 else float("nan")


def _detect_variables(ctx: dict[str, Any], meta: pd.DataFrame, samples: list[str]) -> dict[str, Any]:
    """Classify metadata columns into grouping / continuous / survival variables."""
    if "sample" in meta.columns:
        meta = meta.set_index("sample")
    design = ctx.get("design") if isinstance(ctx.get("design"), dict) else {}
    design_levels = [str(v) for v in (design.get("levels") or [])]
    contrasts = [c for c in (ctx.get("contrasts") or []) if isinstance(c, dict)]
    contrast_vars = {str(c.get("variable", "")).strip().lower() for c in contrasts if c.get("variable")}

    inventory: list[dict[str, Any]] = []
    grouping: list[dict[str, Any]] = []
    continuous: list[dict[str, Any]] = []
    time_cols: list[dict[str, Any]] = []
    event_cols: list[dict[str, Any]] = []

    id_cols = {str(c).strip().lower() for c in ID_COLUMNS}
    for col in meta.columns:
        if str(col) == "sample":
            continue
        name = str(col)
        lower = name.strip().lower()
        series = meta[col]
        non_null = series.dropna()
        n_valid = int(len(non_null))
        base_row = {"variable": name, "n_total": int(len(series)), "n_valid": n_valid,
                    "n_levels": 0, "levels": "", "note": ""}
        if lower in id_cols:
            inventory.append({**base_row, "role": "ignored_id", "note": "样本标识列"})
            continue
        if lower in TECHNICAL_COLUMNS or any(lower.startswith(p + "_") for p in TECHNICAL_COLUMNS):
            inventory.append({**base_row, "role": "ignored_technical", "note": "技术批次/文件列，未作为临床表型"})
            continue
        if n_valid < 2 or non_null.nunique() < 2:
            inventory.append({**base_row, "role": "ignored_constant", "n_levels": int(non_null.nunique()),
                              "note": "有效值不足或常数"})
            continue
        num = pd.to_numeric(series, errors="coerce")
        numeric_ratio = float(num.notna().sum()) / max(n_valid, 1)
        is_numeric = numeric_ratio >= 0.95
        looks_event = bool(_EVENT_RE.search(lower)) or lower in {"event", "status", "dead", "death"}
        looks_time = (bool(_TIME_RE.search(lower)) or lower in _TIME_NAMES) and not looks_event
        # event-like column that parses to binary
        if looks_event or (not looks_time and is_numeric and set(np.unique(num.dropna())).issubset({0.0, 1.0})):
            parsed = series.map(_parse_event_value)
            if parsed.notna().sum() >= 2 and parsed.dropna().nunique() == 2:
                n_events = int((parsed == 1).sum())
                event_cols.append({"variable": name, "values": parsed, "n_events": n_events})
                inventory.append({**base_row, "role": "survival_event", "n_levels": 2,
                                  "levels": "0;1", "note": f"二值生存事件（事件数={n_events}）"})
                continue
        if looks_time:
            finite = num.replace([np.inf, -np.inf], np.nan).dropna()
            if len(finite) >= 3 and finite.nunique() >= 2 and (finite > 0).any():
                time_cols.append({"variable": name, "values": num})
                inventory.append({**base_row, "role": "survival_time", "n_levels": int(finite.nunique()),
                                  "levels": "", "note": "生存/随访时间（数值）"})
                continue
        if is_numeric:
            finite = num.replace([np.inf, -np.inf], np.nan).dropna()
            if len(finite) < 2:
                inventory.append({**base_row, "role": "ignored_constant", "note": "数值有效值不足"})
                continue
            uniq = sorted(set(float(v) for v in finite.tolist()))
            if len(uniq) >= 5:
                continuous.append({"variable": name, "values": finite.reindex(samples)})
                inventory.append({**base_row, "role": "continuous", "n_levels": len(uniq),
                                  "levels": "", "note": "数值连续表型（Spearman 关联）"})
                continue
            levels = [_fmt_level(v) for v in uniq]
            vals_str = series.map(_fmt_level)
            role = "grouping_binary" if len(levels) == 2 else "grouping_multilevel"
            grouping.append({"variable": name, "values": vals_str, "levels": levels})
            inventory.append({**base_row, "role": role, "n_levels": len(levels),
                              "levels": ";".join(levels), "note": "分类/分组表型（Wilcoxon 或 Kruskal-Wallis）"})
            continue
        vals_str = series.map(_fmt_level)
        levels = sorted({v for v in vals_str.tolist() if v != ""})
        if 2 <= len(levels) <= 10:
            role = "grouping_binary" if len(levels) == 2 else "grouping_multilevel"
            grouping.append({"variable": name, "values": vals_str, "levels": levels})
            inventory.append({**base_row, "role": role, "n_levels": len(levels),
                              "levels": ";".join(levels), "note": "分类/分组表型（Wilcoxon 或 Kruskal-Wallis）"})
        else:
            inventory.append({**base_row, "role": "ignored_high_cardinality", "n_levels": len(levels),
                              "levels": "", "note": f"非数值且水平数={len(levels)}，未纳入"})

    # reorder preferred levels with design/contrast levels
    def _ordered_levels(levels: list[str], var: str) -> list[str]:
        present = set(levels)
        ordered: list[str] = []
        if design_levels:
            if all(lv in present for lv in design_levels if lv):
                for lv in design_levels:
                    if lv in present and lv not in ordered:
                        ordered.append(lv)
        contrast = next((c for c in contrasts if str(c.get("variable", "")).strip().lower() == var.lower()), None)
        if contrast:
            for key in ("reference", "target"):
                lv = contrast.get(key)
                if lv is not None and str(lv) in present and str(lv) not in ordered:
                    ordered.append(str(lv))
        # try numeric sort when all levels parse as numbers and not already ordered
        if len(ordered) < len(levels):
            try:
                numeric_levels = sorted(levels, key=lambda x: (float(x), x))
                candidates = numeric_levels
            except (TypeError, ValueError):
                candidates = sorted(levels)
            for lv in candidates:
                if lv not in ordered:
                    ordered.append(lv)
        return ordered

    # pair survival time/event
    survival_pairs: list[dict[str, Any]] = []
    used_events: set[str] = set()
    for tinfo in time_cols:
        base_t = re.sub(r"(?i)([_-]?(time|status|event|days|months|followup|follow_up)?)$", "", tinfo["variable"]).strip("_-").lower()
        match = None
        for einfo in event_cols:
            base_e = re.sub(r"(?i)([_-]?(time|status|event|dead|death|censor|censored)?)$", "", einfo["variable"]).strip("_-").lower()
            if base_t and base_e and (base_t == base_e or base_t in base_e or base_e in base_t):
                match = einfo
                break
        if match is None and event_cols:
            for einfo in event_cols:
                if einfo["variable"] not in used_events:
                    match = einfo
                    break
        if match is None and event_cols:
            match = event_cols[0]
        if match is None:
            continue
        used_events.add(match["variable"])
        survival_pairs.append({
            "time_variable": tinfo["variable"], "event_variable": match["variable"],
            "time": tinfo["values"], "event": match["values"],
        })
        if len(survival_pairs) >= 2:
            break

    # annotate inventory notes for primary selection
    for item in inventory:
        if item["role"] in {"grouping_binary", "grouping_multilevel", "continuous"}:
            if item["variable"].strip().lower() in contrast_vars:
                item["note"] += "；与 contrasts 变量对应"
    for grp in grouping:
        grp["levels"] = _ordered_levels(grp["levels"], grp["variable"])
    for cont in continuous:
        cont["values"] = pd.to_numeric(cont["values"], errors="coerce")
    inventory_df = pd.DataFrame(inventory) if inventory else pd.DataFrame(
        [{"variable": "none", "role": "none", "n_total": 0, "n_valid": 0, "n_levels": 0,
          "levels": "none", "note": "未检测到临床表型列"}])
    if "levels" in inventory_df.columns:
        inventory_df["levels"] = inventory_df["levels"].astype(object).where(
            inventory_df["levels"].astype(str).str.strip() != "", "none")
    if "note" in inventory_df.columns:
        inventory_df["note"] = inventory_df["note"].astype(object).where(
            inventory_df["note"].astype(str).str.strip() != "", "none")
    return {
        "inventory": inventory_df,
        "grouping": grouping,
        "continuous": continuous,
        "survival": survival_pairs,
        "contrast_vars": contrast_vars,
    }


# --------------------------------------------------------------------------- stats
def _tie_sum_rows(x: np.ndarray) -> np.ndarray:
    """Sum(t^3 - t) over ties for each row of x (vectorised over columns)."""
    n_genes, n = x.shape
    if n < 2:
        return np.zeros(n_genes, dtype=float)
    sorted_x = np.sort(x, axis=1)
    run_len = np.ones((n_genes, n), dtype=int)
    for j in range(1, n):
        same = sorted_x[:, j] == sorted_x[:, j - 1]
        run_len[:, j] = np.where(same, run_len[:, j - 1] + 1, 1)
    ends = np.ones((n_genes, n), dtype=bool)
    ends[:, :-1] = sorted_x[:, :-1] != sorted_x[:, 1:]
    tie_sum = np.zeros(n_genes, dtype=float)
    for j in range(n):
        mask = ends[:, j]
        if mask.any():
            t = run_len[mask, j].astype(float)
            tie_sum[mask] += t ** 3 - t
    return tie_sum


def _wilcoxon_all(expr: pd.DataFrame, group_values: pd.Series, g1: str, g2: str) -> pd.DataFrame:
    """Vectorised two-sided Wilcoxon rank-sum (normal approximation, tie correction)."""
    valid = group_values.isin([g1, g2]).to_numpy()
    samples = list(expr.columns[valid])
    labels = group_values.loc[samples].to_numpy(dtype=str)
    idx1 = np.flatnonzero(labels == g1)
    idx2 = np.flatnonzero(labels == g2)
    n1, n2 = len(idx1), len(idx2)
    n = n1 + n2
    gene_ids = [str(g) for g in expr.index]
    if n1 < 2 or n2 < 2:
        return pd.DataFrame({
            "gene_id": gene_ids, "mean_group1": np.nan, "mean_group2": np.nan,
            "delta_mean": np.nan, "effect_size": np.nan, "statistic": np.nan,
            "p_value": np.nan, "padj": np.nan, "n_samples": n,
        })
    x = expr.loc[:, samples].to_numpy(dtype=float)
    ranks = stats.rankdata(x, axis=1, method="average")
    r1 = ranks[:, idx1].sum(axis=1)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u2 = n1 * n2 - u1
    tie_sum = _tie_sum_rows(x)
    var_u = (n1 * n2 / 12.0) * ((n + 1) - tie_sum / (n * (n - 1)))
    mean_u = n1 * n2 / 2.0
    valid_var = var_u > 0
    z = np.zeros(len(gene_ids), dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        z_calc = (u2 - mean_u) / np.sqrt(var_u)
    z = np.where(valid_var, z_calc, 0.0)
    z[~np.isfinite(z)] = 0.0
    p = np.where(valid_var, 2.0 * stats.norm.sf(np.abs(z)), 1.0)
    p = np.clip(p, 0.0, 1.0)
    r_rb = 2.0 * u2 / (n1 * n2) - 1.0
    mean1 = x[:, idx1].mean(axis=1)
    mean2 = x[:, idx2].mean(axis=1)
    padj = _bh_adjust(p)
    return pd.DataFrame({
        "gene_id": gene_ids,
        "mean_group1": mean1,
        "mean_group2": mean2,
        "delta_mean": mean2 - mean1,
        "effect_size": r_rb,
        "statistic": z,
        "p_value": p,
        "padj": padj,
        "n_samples": n,
    })


def _kruskal_all(expr: pd.DataFrame, group_values: pd.Series, levels: list[str]) -> pd.DataFrame:
    """Vectorised Kruskal-Wallis H test with tie correction across all genes."""
    valid_levels = [lv for lv in levels if (group_values.values == lv).sum() >= 2]
    if len(valid_levels) < 2:
        return pd.DataFrame({
            "gene_id": [str(g) for g in expr.index], "effect_size": np.nan,
            "statistic": np.nan, "p_value": np.nan, "padj": np.nan,
            "n_samples": 0,
        })
    valid = group_values.isin(valid_levels).to_numpy()
    samples = list(expr.columns[valid])
    labels = group_values.loc[samples].to_numpy(dtype=str)
    x = expr.loc[:, samples].to_numpy(dtype=float)
    n = x.shape[1]
    k = len(valid_levels)
    ranks = stats.rankdata(x, axis=1, method="average")
    n_g = np.asarray([(labels == lv).sum() for lv in valid_levels], dtype=float)
    indicator = np.asarray([(labels == lv).astype(float) for lv in valid_levels], dtype=float)  # k x n
    rbar = (indicator @ ranks.T) / n_g[:, None]  # k x G
    h = 12.0 / (n * (n + 1)) * (n_g[:, None] * (rbar ** 2)).sum(axis=0) - 3.0 * (n + 1)
    tie_sum = _tie_sum_rows(x)
    correction = 1.0 - tie_sum / float(n ** 3 - n) if n > 1 else np.zeros_like(h)
    with np.errstate(invalid="ignore", divide="ignore"):
        h_corr = np.where(correction > 0, h / correction, 0.0)
    h_corr = np.where(np.isfinite(h_corr), np.maximum(h_corr, 0.0), 0.0)
    p = stats.chi2.sf(h_corr, df=k - 1)
    p = np.where(np.isfinite(p), p, 1.0)
    padj = _bh_adjust(p)
    epsilon2 = np.maximum(0.0, (h_corr - k + 1) / max(n - k, 1))
    return pd.DataFrame({
        "gene_id": [str(g) for g in expr.index],
        "effect_size": epsilon2,
        "statistic": h_corr,
        "p_value": p,
        "padj": padj,
        "n_samples": n,
    })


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


def _spearman_all(expr: pd.DataFrame, phenotype: pd.Series) -> pd.DataFrame:
    """Vectorised Spearman correlation of every gene against one continuous phenotype."""
    gene_ids = [str(g) for g in expr.index]
    pheno = pd.to_numeric(phenotype, errors="coerce")
    valid = pheno.notna()
    samples = [s for s in expr.columns if valid.get(s, False)]
    n = len(samples)
    if n < 4:
        return pd.DataFrame({
            "gene_id": gene_ids, "effect_size": np.nan, "statistic": np.nan,
            "p_value": np.nan, "padj": np.nan, "n_samples": n,
        })
    x = expr.loc[:, samples].to_numpy(dtype=float)
    y = pheno.loc[samples].to_numpy(dtype=float)
    rank_y = stats.rankdata(y, method="average")
    rank_x = stats.rankdata(x, axis=1, method="average")
    yc = rank_y - rank_y.mean()
    xc = rank_x - rank_x.mean(axis=1, keepdims=True)
    denom = np.sqrt((xc ** 2).sum(axis=1)) * math.sqrt(float((yc ** 2).sum()))
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (xc @ yc) / denom
    rho = np.where(np.isfinite(rho), np.clip(rho, -1.0, 1.0), 0.0)
    clipped = np.clip(rho, -1.0 + 1e-15, 1.0 - 1e-15)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = clipped * np.sqrt((n - 2) / (1.0 - clipped ** 2))
    p = np.where(np.abs(rho) >= 1.0, 0.0, 2.0 * stats.t.sf(np.abs(t), df=n - 2))
    p = np.clip(np.where(np.isfinite(p), p, 1.0), 0.0, 1.0)
    padj = _bh_adjust(p)
    return pd.DataFrame({
        "gene_id": gene_ids,
        "effect_size": rho,
        "statistic": t,
        "p_value": p,
        "padj": padj,
        "n_samples": n,
    })


def _kaplan_meier(times: np.ndarray, events: np.ndarray) -> pd.DataFrame:
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=float)
    order = np.argsort(times, kind="mergesort")
    t_sorted = times[order]
    e_sorted = events[order]
    unique_times = np.unique(t_sorted)
    surv = 1.0
    rows: list[dict[str, Any]] = [{"time": 0.0, "n_at_risk": int(len(times)), "n_events": 0,
                                   "survival": 1.0}]
    for ut in unique_times:
        at_risk = int((t_sorted >= ut).sum())
        d = int(((t_sorted == ut) & (e_sorted == 1)).sum())
        if at_risk > 0 and d > 0:
            surv *= (1.0 - d / at_risk)
        rows.append({"time": float(ut), "n_at_risk": at_risk, "n_events": d, "survival": float(surv)})
    return pd.DataFrame(rows)


def _logrank(times: np.ndarray, events: np.ndarray, group_high: np.ndarray) -> dict[str, float]:
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=float)
    group_high = np.asarray(group_high, dtype=bool)
    event_times = np.unique(times[events == 1])
    obs_minus_exp = 0.0
    variance = 0.0
    for ut in event_times:
        at_risk = times >= ut
        n = int(at_risk.sum())
        n1 = int((at_risk & group_high).sum())
        d = int(((times == ut) & (events == 1)).sum())
        d1 = int(((times == ut) & (events == 1) & group_high).sum())
        if n <= 1 or d == 0:
            continue
        expected = d * n1 / n
        var = n1 * (n - n1) * d * (n - d) / (n ** 2 * (n - 1))
        obs_minus_exp += d1 - expected
        variance += var
    if variance <= 0:
        chi2 = 0.0
        p = 1.0
    else:
        chi2 = (obs_minus_exp ** 2) / variance
        p = float(stats.chi2.sf(chi2, 1))
    return {"chi2": float(chi2), "p_value": float(p)}


def _cox_screen(expr: pd.DataFrame, times: np.ndarray, events: np.ndarray) -> pd.DataFrame:
    """Vectorised univariate Cox score test (Breslow risk sets) for all genes."""
    gene_ids = [str(g) for g in expr.index]
    x = expr.to_numpy(dtype=float).T  # samples x genes
    n_samples, n_genes = x.shape
    event_idx = np.flatnonzero(events == 1)
    if len(event_idx) == 0 or n_samples < 4:
        return pd.DataFrame({
            "gene_id": gene_ids, "effect_size": np.nan, "statistic": np.nan,
            "p_value": np.nan, "padj": np.nan, "hr_score": np.nan,
        })
    risk = (times[None, :] >= times[event_idx][:, None]).astype(float)  # events x samples
    n_risk = risk.sum(axis=1)
    keep = n_risk > 0
    risk = risk[keep]
    n_risk = n_risk[keep]
    a = risk / n_risk[:, None]  # events x samples
    c = (events == 1).astype(float) - a.sum(axis=0)  # samples
    u = c @ x  # genes
    b = a.sum(axis=0)
    m = a @ x  # events x genes
    info = b @ (x ** 2) - (m ** 2).sum(axis=0)
    valid = info > 0
    z = np.zeros(n_genes, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        z_calc = u / np.sqrt(info)
    z = np.where(valid, z_calc, 0.0)
    z[~np.isfinite(z)] = 0.0
    p = np.where(valid, 2.0 * stats.norm.sf(np.abs(z)), 1.0)
    p = np.clip(p, 0.0, 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        beta = np.where(valid, u / info, 0.0)
    hr = np.exp(np.clip(beta, -50, 50))
    padj = _bh_adjust(p)
    return pd.DataFrame({
        "gene_id": gene_ids,
        "effect_size": beta,
        "statistic": z,
        "p_value": p,
        "padj": padj,
        "hr_score": hr,
    })


def _cox_refit(expr: pd.DataFrame, times: np.ndarray, events: np.ndarray,
               gene_ids: list[str]) -> tuple[pd.DataFrame, str]:
    """Exact univariate Cox fits with statsmodels PHReg (Efron ties), coxph-equivalent."""
    columns = ["gene_id", "coef", "se", "z", "hr", "hr_ci_low", "hr_ci_high", "p_value"]
    try:
        from statsmodels.duration.hazard_regression import PHReg  # noqa: PLC0415
    except Exception as exc:  # noqa: BLE001
        return pd.DataFrame(columns=columns), f"statsmodels/lifelines/R survival 不可用：{exc}"
    rows: list[dict[str, Any]] = []
    gene_set = [g for g in gene_ids if g in expr.index]
    for gid in gene_set:
        values = expr.loc[gid].to_numpy(dtype=float)
        if np.nanstd(values) <= 0:
            continue
        exog = values
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                model = PHReg(times, exog[:, None], status=events, ties="efron")
                res = model.fit(disp=0)
            coef = float(res.params[0])
            se = float(res.bse[0])
            z = float(res.tvalues[0]) if hasattr(res, "tvalues") else float(coef / se if se > 0 else 0.0)
            pval = float(res.pvalues[0])
            if not np.isfinite(pval):
                pval = float(2.0 * stats.norm.sf(abs(z)))
            rows.append({
                "gene_id": gid, "coef": coef, "se": se, "z": z,
                "hr": float(math.exp(min(max(coef, -50), 50))),
                "hr_ci_low": float(math.exp(min(max(coef - 1.959963984540054 * se, -50), 50))),
                "hr_ci_high": float(math.exp(min(max(coef + 1.959963984540054 * se, -50), 50))),
                "p_value": pval,
            })
        except Exception:  # noqa: BLE001 - singular/failed fit skipped deterministically
            continue
    if not rows:
        return pd.DataFrame(columns=columns), "Cox 精确拟合失败（statsmodels PHReg 未返回有效结果）"
    frame = pd.DataFrame(rows)
    frame["padj"] = _bh_adjust(frame["p_value"].to_numpy(dtype=float))
    return frame, ""


def _pathway_score_matrix(ctx: dict[str, Any], expr: pd.DataFrame, symbols: pd.Series,
                          samples: list[str]) -> tuple[pd.DataFrame | None, str]:
    """Per-sample pathway scores = mean z-scored expression of matched GMT genes."""
    raw = ctx.get("gene_sets")
    gmt_path: Path | None = None
    if isinstance(raw, dict):
        for key in ("hallmark", "reactome", "wikipathways", "go:bp", "go:cc", "go:mf"):
            val = raw.get(key)
            if val is not None and Path(val).is_file():
                gmt_path = Path(val)
                break
        if gmt_path is None:
            for val in raw.values():
                if val is not None and Path(val).is_file():
                    gmt_path = Path(val)
                    break
    elif isinstance(raw, (str, Path)) and Path(raw).is_file():
        gmt_path = Path(raw)
    if gmt_path is None:
        return None, "ctx['gene_sets'] 中没有可用的 GMT 文件，通路评分关联跳过。"
    try:
        lines = gmt_path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None, "GMT 文件读取失败，通路评分关联跳过。"
    set_genes: list[tuple[str, list[str]]] = []
    for line in lines:
        if not line.strip():
            continue
        parts = line.rstrip("\r\n").split("\t")
        if len(parts) < 3:
            continue
        term = parts[0].strip()
        genes = [g.strip().upper() for g in parts[2:] if g.strip()]
        if term and genes:
            set_genes.append((term, genes))
        if len(set_genes) >= MAX_PATHWAY_SETS:
            break
    if not set_genes:
        return None, "GMT 文件没有解析到基因集，通路评分关联跳过。"
    # unique uppercase symbol -> gene_id with highest mean |expression|
    abs_mean = expr.abs().mean(axis=1)
    lookup: dict[str, str] = {}
    order = sorted(zip([str(s).upper() for s in symbols.reindex(expr.index)], abs_mean.to_numpy(dtype=float),
                       [str(g) for g in expr.index]),
                   key=lambda item: (item[0], -item[1], item[2]))
    for upper, _, gid in order:
        if upper not in lookup:
            lookup[upper] = gid
    values = expr.loc[:, samples].to_numpy(dtype=float)
    mean = values.mean(axis=1, keepdims=True)
    std = values.std(axis=1, ddof=1, keepdims=True) if values.shape[1] > 1 else np.zeros((values.shape[0], 1))
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (values - mean) / std
    z[~np.isfinite(z)] = 0.0
    row_pos = {str(g): i for i, g in enumerate(expr.index)}
    terms: list[str] = []
    cols: list[np.ndarray] = []
    for term, genes in set_genes:
        rows = sorted({row_pos[lookup[g]] for g in genes if g in lookup})
        if len(rows) < 5:
            continue
        terms.append(term)
        cols.append(z[rows, :].mean(axis=0))
    if not terms:
        return None, "GMT 基因集与表达矩阵匹配到的基因不足（<5），通路评分关联跳过。"
    frame = pd.DataFrame(np.column_stack(cols), index=samples, columns=terms)
    return frame, ""


def _pca_by_group(expr: pd.DataFrame, samples: list[str], max_genes: int = 500) -> tuple[np.ndarray, np.ndarray]:
    """Deterministic PCA on top-variance genes; returns scores (samples x 2) and variance ratio."""
    sub = expr.loc[:, samples]
    if sub.shape[0] < 2 or sub.shape[1] < 2:
        return np.zeros((len(samples), 2)), np.zeros(2)
    variances = sub.var(axis=1, ddof=1).fillna(0.0).to_numpy(dtype=float)
    gene_ids = [str(g) for g in sub.index]
    order = sorted(range(len(gene_ids)), key=lambda i: (-variances[i], gene_ids[i]))[:max_genes]
    mat = sub.iloc[order].to_numpy(dtype=float).T  # samples x genes
    centered = mat - mat.mean(axis=0, keepdims=True)
    try:
        u, s, vt = np.linalg.svd(centered, full_matrices=False)
    except np.linalg.LinAlgError:
        return np.zeros((len(samples), 2)), np.zeros(2)
    for i in range(vt.shape[0]):
        j = int(np.argmax(np.abs(vt[i])))
        if vt[i, j] < 0:
            vt[i] = -vt[i]
            u[:, i] = -u[:, i]
    total = float((s ** 2).sum())
    var_ratio = (s ** 2) / total if total > 0 else np.zeros_like(s)
    scores = u * s
    if scores.shape[1] < 2:
        scores = np.hstack([scores, np.zeros((scores.shape[0], 2 - scores.shape[1]))])
        var_ratio = np.concatenate([var_ratio, np.zeros(2 - len(var_ratio))])
    return scores[:, :2], var_ratio[:2]


def _compute_roc(assoc_sorted: pd.DataFrame, expr: pd.DataFrame, symbols: pd.Series,
                 values: pd.Series, valid_samples: list[str], g1: str, g2: str,
                 alpha: float, seed: int) -> dict[str, Any]:
    gene_ids_all = [str(g) for g in assoc_sorted["gene_id"]]
    candidates: list[str] = []
    for gid in gene_ids_all:
        if gid not in expr.index:
            continue
        vals = expr.loc[gid, valid_samples].to_numpy(dtype=float)
        if len(vals) > 1 and float(np.nanstd(vals)) > 0:
            candidates.append(gid)
        if len(candidates) >= 5:
            break
    y = (values.loc[valid_samples].to_numpy(dtype=str) == g2).astype(int)
    n1 = int((y == 0).sum())
    n2 = int((y == 1).sum())
    metrics_rows: list[dict[str, Any]] = []
    threshold_rows: list[dict[str, Any]] = []
    curves: dict[str, dict[str, Any]] = {}
    cv_curve: dict[str, Any] | None = None
    cv_note = "未计算交叉验证"
    if candidates:
        try:
            from sklearn.metrics import roc_auc_score, roc_curve  # noqa: PLC0415
            usable = True
        except Exception as exc:  # noqa: BLE001
            usable = False
            cv_note = f"scikit-learn 不可用：{exc}"
        if usable:
            for gid in candidates:
                score = expr.loc[gid, valid_samples].to_numpy(dtype=float)
                try:
                    auc_raw = float(roc_auc_score(y, score))
                except Exception:  # noqa: BLE001
                    continue
                orientation = 1.0 if auc_raw >= 0.5 else -1.0
                oriented = score * orientation
                auc = max(auc_raw, 1.0 - auc_raw)
                fpr, tpr, thresholds = roc_curve(y, oriented)
                youden = tpr - fpr
                best = int(np.argmax(youden))
                gname = str(symbols.get(gid, gid))
                label = f"{gname} (AUC={auc:.2f})"
                curves[label] = {"fpr": fpr, "tpr": tpr, "auc": auc, "label": gname}
                direction = f"higher_in_{g2}" if orientation > 0 else f"higher_in_{g1}"
                metrics_rows.append({
                    "model_or_gene": gname, "gene_id": gid, "gene_name": gname,
                    "auc_apparent": float(auc), "auc_direction": direction,
                    "cv_auc_pooled": float("nan"), "cv_auc_mean": float("nan"),
                    "cv_auc_sd": float("nan"), "n_splits": 0, "n_samples": int(len(y)),
                    "note": f"single marker apparent ROC; direction {direction}",
                })
                threshold_rows.append({
                    "gene_id": gid, "gene_name": gname, "threshold": float(thresholds[best]),
                    "sensitivity": float(tpr[best]), "specificity": float(1.0 - fpr[best]),
                    "youden_index": float(youden[best]), "auc": float(auc),
                    "direction": direction,
                })
            # multi-gene logistic regression with stratified cross-validation
            try:
                from sklearn.linear_model import LogisticRegression  # noqa: PLC0415
                from sklearn.pipeline import make_pipeline  # noqa: PLC0415
                from sklearn.preprocessing import StandardScaler  # noqa: PLC0415
                from sklearn.model_selection import StratifiedKFold, cross_val_predict, cross_val_score  # noqa: PLC0415
                min_class = min(n1, n2)
                if min_class >= 2 and candidates:
                    n_splits = min(5, min_class)
                    feature_ids = candidates
                    x_feat = expr.loc[feature_ids, valid_samples].to_numpy(dtype=float).T
                    pipe = make_pipeline(
                        StandardScaler(),
                        LogisticRegression(solver="lbfgs", max_iter=2000, random_state=seed),
                    )
                    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        oof = cross_val_predict(pipe, x_feat, y, cv=skf, method="predict_proba")[:, 1]
                        fold_aucs = cross_val_score(pipe, x_feat, y, cv=skf, scoring="roc_auc")
                        pipe.fit(x_feat, y)
                        apparent_proba = pipe.predict_proba(x_feat)[:, 1]
                    cv_pooled = float(roc_auc_score(y, oof))
                    apparent = float(roc_auc_score(y, apparent_proba))
                    fpr, tpr, _ = roc_curve(y, oof)
                    cv_curve = {"fpr": fpr, "tpr": tpr, "auc": cv_pooled}
                    gene_names = [str(symbols.get(g, g)) for g in feature_ids]
                    metrics_rows.append({
                        "model_or_gene": "multi_gene_logistic_regression",
                        "gene_id": ";".join(feature_ids), "gene_name": ";".join(gene_names),
                        "auc_apparent": apparent, "auc_direction": "model_score",
                        "cv_auc_pooled": cv_pooled,
                        "cv_auc_mean": float(np.mean(fold_aucs)),
                        "cv_auc_sd": float(np.std(fold_aucs, ddof=1)) if len(fold_aucs) > 1 else 0.0,
                        "n_splits": int(n_splits), "n_samples": int(len(y)),
                        "note": (f"top {len(feature_ids)} genes logistic regression; stratified {n_splits}-fold CV; "
                                 f"n={len(y)} small-sample AUC may be optimistic/unstable"),
                    })
                    cv_note = (f"{n_splits}-fold stratified CV on top {len(feature_ids)} genes; "
                               f"pooled AUC={cv_pooled:.2f}; n={len(y)} (small-sample estimate)")
                else:
                    cv_note = f"每个分组至少需要 2 个样本才能做交叉验证（n1={n1}, n2={n2}）"
            except Exception as exc:  # noqa: BLE001
                cv_note = f"多基因交叉验证 ROC 不可用：{type(exc).__name__}: {exc}"
    else:
        cv_note = "没有可用的非恒定标记基因，ROC 不可用"
    if not metrics_rows:
        metrics_rows.append({
            "model_or_gene": "NA", "gene_id": "", "gene_name": "", "auc_apparent": float("nan"),
            "auc_direction": "", "cv_auc_pooled": float("nan"), "cv_auc_mean": float("nan"),
            "cv_auc_sd": float("nan"), "n_splits": 0, "n_samples": int(len(y)), "note": cv_note,
        })
    if not threshold_rows:
        threshold_rows.append({
            "gene_id": "", "gene_name": "", "threshold": float("nan"), "sensitivity": float("nan"),
            "specificity": float("nan"), "youden_index": float("nan"), "auc": float("nan"),
            "direction": "",
        })
    return {
        "metrics": pd.DataFrame(metrics_rows),
        "thresholds": pd.DataFrame(threshold_rows),
        "curves": curves,
        "cv_curve": cv_curve,
        "cv_note": cv_note,
        "n1": n1, "n2": n2,
    }


def _analyze_grouping(ctx: dict[str, Any], expr: pd.DataFrame, symbols: pd.Series,
                      var: str, values: pd.Series, levels: list[str],
                      alpha: float, seed: int) -> dict[str, Any]:
    values = values.reindex(expr.columns).map(_fmt_level)
    contrasts = [c for c in (ctx.get("contrasts") or []) if isinstance(c, dict)]
    contrast = next((c for c in contrasts if str(c.get("variable", "")).strip().lower() == var.lower()), None)
    counts = {lv: int((values == lv).sum()) for lv in levels}
    levels_valid = [lv for lv in levels if counts.get(lv, 0) >= 2]
    if len(levels) >= 2 and len(levels_valid) < 2:
        # drop levels with <2 samples but keep original levels with >=2 only
        if len(levels_valid) < 2:
            return {"skipped": True, "reason": f"分组变量 {var} 的有效组样本不足（<2/组），跳过"}
    if len(levels_valid) < 2:
        return {"skipped": True, "reason": f"分组变量 {var} 的有效组数不足，跳过"}
    mode = "binary" if len(levels_valid) == 2 else "multiclass"
    result: dict[str, Any] = {"skipped": False, "var": var, "levels_all": levels, "levels": levels_valid,
                              "mode": mode, "values": values}
    if mode == "binary":
        g1, g2 = levels_valid[0], levels_valid[1]
        if contrast and contrast.get("reference") is not None and contrast.get("target") is not None:
            ref, tgt = str(contrast.get("reference")), str(contrast.get("target"))
            if ref in levels_valid and tgt in levels_valid and ref != tgt:
                g1, g2 = ref, tgt
        valid_mask = values.isin([g1, g2])
        valid_samples = list(expr.columns[valid_mask.to_numpy()])
        n1 = int((values.loc[valid_samples] == g1).sum())
        n2 = int((values.loc[valid_samples] == g2).sum())
        if n1 < 2 or n2 < 2:
            return {"skipped": True, "reason": f"分组变量 {var} 的组样本不足（{g1}:{n1}, {g2}:{n2}），跳过"}
        comparison = f"{g2}_vs_{g1}"
        diff_reused = False
        assoc = None
        method_text = ""
        effect_metric = ""
        diff_map = ctx.get("differential")
        diff_frame = None
        if isinstance(diff_map, dict) and contrast is not None:
            cid = contrast.get("id")
            if cid is not None and isinstance(diff_map.get(cid), pd.DataFrame):
                diff_frame = diff_map.get(cid)
        if isinstance(diff_frame, pd.DataFrame) and not diff_frame.empty:
            needed = {"gene_id", "pvalue", "padj", "log2FoldChange"}
            if needed <= set(diff_frame.columns):
                frame = diff_frame.copy()
                frame["gene_id"] = frame["gene_id"].astype(str)
                frame = frame.drop_duplicates("gene_id", keep="first")
                expr_by_id = expr.loc[:, valid_samples]
                labels = values.loc[valid_samples]
                mean1 = expr_by_id.loc[:, labels.to_numpy() == g1].mean(axis=1)
                mean2 = expr_by_id.loc[:, labels.to_numpy() == g2].mean(axis=1)
                stats_df = pd.DataFrame({
                    "gene_id": [str(g) for g in expr_by_id.index],
                    "mean_group1": mean1.to_numpy(dtype=float),
                    "mean_group2": mean2.to_numpy(dtype=float),
                })
                stats_df["delta_mean"] = stats_df["mean_group2"] - stats_df["mean_group1"]
                merged = frame.merge(stats_df, on="gene_id", how="left")
                if "gene_name" not in merged.columns:
                    merged["gene_name"] = symbols.reindex(merged["gene_id"]).to_numpy()
                merged["gene_name"] = merged["gene_name"].astype(object).where(
                    merged["gene_name"].notna() & (merged["gene_name"].astype(str).str.strip() != ""),
                    symbols.reindex(merged["gene_id"]).to_numpy(),
                ).astype(str)
                p_val = pd.to_numeric(merged["pvalue"], errors="coerce")
                merged["p_value"] = p_val
                merged["padj"] = pd.to_numeric(merged["padj"], errors="coerce")
                merged["effect_size"] = pd.to_numeric(merged["log2FoldChange"], errors="coerce")
                merged["statistic"] = (pd.to_numeric(merged["stat"], errors="coerce")
                                       if "stat" in merged.columns else np.nan)
                merged = merged.loc[p_val.notna()].copy()
                merged["effect_metric"] = "log2FoldChange"
                merged["method"] = "DESeq2 Wald test (reused from ctx['differential'] standard table)"
                merged["n_samples"] = n1 + n2
                sig = merged["padj"].notna() & (merged["padj"] < alpha) & (merged["delta_mean"] > 0)
                sig_down = merged["padj"].notna() & (merged["padj"] < alpha) & (merged["delta_mean"] < 0)
                merged["direction"] = np.where(sig, "up", np.where(sig_down, "down", "ns"))
                assoc = merged[[
                    "gene_id", "gene_name", "mean_group1", "mean_group2", "delta_mean",
                    "effect_size", "effect_metric", "statistic", "p_value", "padj",
                    "direction", "method", "n_samples",
                ]].copy()
                diff_reused = True
                method_text = ("组间关联复用 ctx['differential'] 中的 DESeq2 Wald 标准结果"
                               "（log2FoldChange/pvalue/padj），并按表达矩阵补充组均值差；"
                               "未重复执行慢速全基因差异检验。")
                effect_metric = "log2FoldChange"
        if assoc is None:
            base = _wilcoxon_all(expr, values, g1, g2)
            base["gene_name"] = symbols.reindex(base["gene_id"]).to_numpy(dtype=object)
            base["gene_name"] = base["gene_name"].where(base["gene_name"].notna(), base["gene_id"]).astype(str)
            base["effect_metric"] = "rank_biserial"
            base["method"] = "Wilcoxon rank-sum (normal approximation, tie-corrected, no continuity correction)"
            base["n_samples"] = n1 + n2
            sig = (base["padj"] < alpha) & (base["delta_mean"] > 0)
            sig_down = (base["padj"] < alpha) & (base["delta_mean"] < 0)
            base["direction"] = np.where(sig, "up", np.where(sig_down, "down", "ns"))
            assoc = base[[
                "gene_id", "gene_name", "mean_group1", "mean_group2", "delta_mean",
                "effect_size", "effect_metric", "statistic", "p_value", "padj",
                "direction", "method", "n_samples",
            ]].copy()
            method_text = ("全基因 Wilcoxon 秩和检验（向量化正态近似，含 ties 校正、无连续性校正，"
                           "双侧 p 值，Benjamini-Hochberg FDR）；效应量为秩二列相关 rank_biserial。")
            effect_metric = "rank_biserial"
        assoc_sorted = assoc.sort_values(["padj", "p_value", "gene_id"], na_position="last", kind="mergesort")
        top_df = assoc_sorted.head(TOP_TABLE_N).reset_index(drop=True)
        top_effect = assoc.assign(_abs_effect=assoc["effect_size"].abs()).sort_values(
            ["_abs_effect", "padj", "gene_id"], ascending=[False, True, True], na_position="last", kind="mergesort"
        ).head(TOP_EFFECT_N).drop(columns=["_abs_effect"]).reset_index(drop=True)
        sig_mask = assoc["padj"].notna() & (assoc["padj"] < alpha)
        top_row = assoc_sorted.iloc[0] if len(assoc_sorted) else None
        summary_row = {
            "variable": var, "comparison": comparison, "mode": mode,
            "group1": g1, "group2": g2, "n_group1": n1, "n_group2": n2,
            "n_samples": n1 + n2, "n_genes_tested": int(len(assoc)),
            "n_fdr_significant": int(sig_mask.sum()),
            "n_up_in_target": int((sig_mask & (assoc["delta_mean"] > 0)).sum()),
            "n_down_in_target": int((sig_mask & (assoc["delta_mean"] < 0)).sum()),
            "min_p_value": float(assoc["p_value"].min()) if assoc["p_value"].notna().any() else float("nan"),
            "min_padj": float(assoc["padj"].min()) if assoc["padj"].notna().any() else float("nan"),
            "top_gene_id": str(top_row["gene_id"]) if top_row is not None else "",
            "top_gene_name": str(top_row["gene_name"]) if top_row is not None else "",
            "top_gene_effect": float(top_row["effect_size"]) if top_row is not None else float("nan"),
            "effect_metric": effect_metric,
            "method": method_text,
            "differential_reused": bool(diff_reused),
        }
        # top gene group stats
        stat_genes = [str(g) for g in top_df["gene_id"].head(TOP_STATS_N) if str(g) in expr.index]
        stat_rows: list[dict[str, Any]] = []
        for gid in stat_genes:
            gene_row = assoc_sorted.loc[assoc_sorted["gene_id"] == gid].iloc[0]
            gname = str(gene_row["gene_name"])
            for lv in [g1, g2]:
                vals_lv = expr.loc[gid, [s for s in valid_samples if values.get(s) == lv]].to_numpy(dtype=float)
                if len(vals_lv) == 0:
                    continue
                q1, q3 = np.percentile(vals_lv, [25, 75])
                stat_rows.append({
                    "gene_id": gid, "gene_name": gname, "group": lv, "n": int(len(vals_lv)),
                    "mean": float(np.mean(vals_lv)),
                    "sd": float(np.std(vals_lv, ddof=1)) if len(vals_lv) > 1 else 0.0,
                    "median": float(np.median(vals_lv)), "q1": float(q1), "q3": float(q3),
                    "iqr": float(q3 - q1),
                    "delta_mean": float(gene_row["delta_mean"]),
                    "effect_size": float(gene_row["effect_size"]),
                    "p_value": float(gene_row["p_value"]),
                    "padj": float(gene_row["padj"]) if pd.notna(gene_row["padj"]) else float("nan"),
                })
        top_stats_df = pd.DataFrame(stat_rows) if stat_rows else pd.DataFrame([{
            "gene_id": "", "gene_name": "", "group": "", "n": 0, "mean": float("nan"),
            "sd": float("nan"), "median": float("nan"), "q1": float("nan"), "q3": float("nan"),
            "iqr": float("nan"), "delta_mean": float("nan"), "effect_size": float("nan"),
            "p_value": float("nan"), "padj": float("nan"),
        }])
        # top genes expression long + heatmap matrix
        top_expr_ids = [str(g) for g in top_df["gene_id"].head(TOP_EXPR_N) if str(g) in expr.index]
        expr_long_rows: list[dict[str, Any]] = []
        for gid in top_expr_ids:
            gname = str(symbols.get(gid, gid))
            vals = expr.loc[gid, valid_samples].to_numpy(dtype=float)
            mean = float(np.mean(vals))
            std = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
            z = (vals - mean) / std if std > 0 else np.zeros_like(vals)
            for s, val, zv in zip(valid_samples, vals, z):
                expr_long_rows.append({
                    "gene_id": gid, "gene_name": gname, "sample": s,
                    "group": str(values.get(s, "")), "expression": float(val), "zscore": float(zv),
                })
        top_expr_df = pd.DataFrame(expr_long_rows) if expr_long_rows else pd.DataFrame([{
            "gene_id": "", "gene_name": "", "sample": "", "group": "", "expression": float("nan"),
            "zscore": float("nan"),
        }])
        # ROC
        roc = _compute_roc(assoc_sorted, expr, symbols, values, valid_samples, g1, g2, alpha, seed)
        # signature score
        up_ids = assoc_sorted.loc[sig_mask & (assoc_sorted["delta_mean"] > 0), "gene_id"].astype(str).head(10).tolist()
        down_ids = assoc_sorted.loc[sig_mask & (assoc_sorted["delta_mean"] < 0), "gene_id"].astype(str).head(10).tolist()
        if not up_ids and not down_ids:
            fallback = assoc_sorted.sort_values(["p_value", "gene_id"], kind="mergesort")
            up_ids = fallback.loc[fallback["delta_mean"] > 0, "gene_id"].astype(str).head(10).tolist()
            down_ids = fallback.loc[fallback["delta_mean"] < 0, "gene_id"].astype(str).head(10).tolist()
        up_ids = [g for g in up_ids if g in expr.index]
        down_ids = [g for g in down_ids if g in expr.index]
        sig_ids = up_ids + down_ids
        if sig_ids:
            mat = expr.loc[sig_ids, valid_samples].to_numpy(dtype=float)
            mean = mat.mean(axis=1, keepdims=True)
            std = mat.std(axis=1, ddof=1, keepdims=True) if mat.shape[1] > 1 else np.zeros((mat.shape[0], 1))
            with np.errstate(invalid="ignore", divide="ignore"):
                zmat = (mat - mean) / std
            zmat[~np.isfinite(zmat)] = 0.0
            up_pos = [i for i in range(len(up_ids))]
            down_pos = [len(up_ids) + i for i in range(len(down_ids))]
            if up_pos and down_pos:
                score = zmat[up_pos].mean(axis=0) - zmat[down_pos].mean(axis=0)
            elif up_pos:
                score = zmat[up_pos].mean(axis=0)
            else:
                score = -zmat[down_pos].mean(axis=0)
            sig_scores = pd.DataFrame({
                "sample": valid_samples, "group": values.loc[valid_samples].to_numpy(),
                "signature_score": score, "n_up_genes": len(up_ids), "n_down_genes": len(down_ids),
            })
        else:
            sig_scores = pd.DataFrame({
                "sample": valid_samples, "group": values.loc[valid_samples].to_numpy(),
                "signature_score": np.zeros(len(valid_samples)), "n_up_genes": 0, "n_down_genes": 0,
            })
        result.update({
            "group1": g1, "group2": g2, "comparison": comparison,
            "valid_samples": valid_samples, "n1": n1, "n2": n2,
            "assoc": assoc, "assoc_sorted": assoc_sorted, "top": top_df, "top_effect": top_effect,
            "summary_df": pd.DataFrame([summary_row]), "top_stats": top_stats_df,
            "top_expr": top_expr_df, "top_expr_ids": top_expr_ids,
            "roc": roc, "roc_metrics": roc["metrics"], "roc_thresholds": roc["thresholds"],
            "roc_curves": roc["curves"], "cv_curve": roc["cv_curve"], "cv_note": roc["cv_note"],
            "signature_scores": sig_scores,
            "method": method_text, "effect_metric": effect_metric, "differential_reused": diff_reused,
            "primary_effect": effect_metric,
        })
        return result

    # multiclass Kruskal-Wallis
    valid_mask = values.isin(levels_valid)
    valid_samples = list(expr.columns[valid_mask.to_numpy()])
    base = _kruskal_all(expr, values, levels_valid)
    base["gene_name"] = symbols.reindex(base["gene_id"]).to_numpy(dtype=object)
    base["gene_name"] = base["gene_name"].where(base["gene_name"].notna(), base["gene_id"]).astype(str)
    base["effect_metric"] = "kruskal_epsilon_squared"
    base["method"] = "Kruskal-Wallis H test across groups (vectorised, tie-corrected) + BH FDR"
    base["direction"] = np.where(base["padj"] < alpha, "associated", "ns")
    assoc = base[[
        "gene_id", "gene_name", "effect_size", "effect_metric", "statistic",
        "p_value", "padj", "direction", "method", "n_samples",
    ]].copy()
    assoc_sorted = assoc.sort_values(["padj", "p_value", "gene_id"], na_position="last", kind="mergesort")
    top_df = assoc_sorted.head(TOP_TABLE_N).reset_index(drop=True)
    top_effect = assoc.sort_values(["effect_size", "padj", "gene_id"], ascending=[False, True, True],
                                   kind="mergesort").head(TOP_EFFECT_N).reset_index(drop=True)
    sig_mask = assoc["padj"].notna() & (assoc["padj"] < alpha)
    top_row = assoc_sorted.iloc[0] if len(assoc_sorted) else None
    summary_row = {
        "variable": var, "comparison": "multi_group_kruskal_wallis", "mode": mode,
        "group1": ";".join(levels_valid), "group2": "",
        "n_group1": int(len(valid_samples)), "n_group2": len(levels_valid),
        "n_samples": int(len(valid_samples)), "n_genes_tested": int(len(assoc)),
        "n_fdr_significant": int(sig_mask.sum()),
        "n_up_in_target": int(sig_mask.sum()), "n_down_in_target": 0,
        "min_p_value": float(assoc["p_value"].min()) if assoc["p_value"].notna().any() else float("nan"),
        "min_padj": float(assoc["padj"].min()) if assoc["padj"].notna().any() else float("nan"),
        "top_gene_id": str(top_row["gene_id"]) if top_row is not None else "",
        "top_gene_name": str(top_row["gene_name"]) if top_row is not None else "",
        "top_gene_effect": float(top_row["effect_size"]) if top_row is not None else float("nan"),
        "effect_metric": "kruskal_epsilon_squared", "method": base["method"].iloc[0],
        "differential_reused": False,
    }
    stat_genes = [str(g) for g in top_df["gene_id"].head(TOP_STATS_N) if str(g) in expr.index]
    stat_rows: list[dict[str, Any]] = []
    for gid in stat_genes:
        gene_row = assoc_sorted.loc[assoc_sorted["gene_id"] == gid].iloc[0]
        gname = str(gene_row["gene_name"])
        for lv in levels_valid:
            vals_lv = expr.loc[gid, [s for s in valid_samples if values.get(s) == lv]].to_numpy(dtype=float)
            if len(vals_lv) == 0:
                continue
            q1, q3 = np.percentile(vals_lv, [25, 75])
            stat_rows.append({
                "gene_id": gid, "gene_name": gname, "group": lv, "n": int(len(vals_lv)),
                "mean": float(np.mean(vals_lv)),
                "sd": float(np.std(vals_lv, ddof=1)) if len(vals_lv) > 1 else 0.0,
                "median": float(np.median(vals_lv)), "q1": float(q1), "q3": float(q3),
                "iqr": float(q3 - q1), "delta_mean": float("nan"),
                "effect_size": float(gene_row["effect_size"]),
                "p_value": float(gene_row["p_value"]),
                "padj": float(gene_row["padj"]) if pd.notna(gene_row["padj"]) else float("nan"),
            })
    top_stats_df = pd.DataFrame(stat_rows) if stat_rows else pd.DataFrame([{
        "gene_id": "", "gene_name": "", "group": "", "n": 0, "mean": float("nan"),
        "sd": float("nan"), "median": float("nan"), "q1": float("nan"), "q3": float("nan"),
        "iqr": float("nan"), "delta_mean": float("nan"), "effect_size": float("nan"),
        "p_value": float("nan"), "padj": float("nan"),
    }])
    top_expr_ids = [str(g) for g in top_df["gene_id"].head(TOP_EXPR_N) if str(g) in expr.index]
    expr_long_rows: list[dict[str, Any]] = []
    for gid in top_expr_ids:
        gname = str(symbols.get(gid, gid))
        vals = expr.loc[gid, valid_samples].to_numpy(dtype=float)
        mean = float(np.mean(vals))
        std = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
        z = (vals - mean) / std if std > 0 else np.zeros_like(vals)
        for s, val, zv in zip(valid_samples, vals, z):
            expr_long_rows.append({
                "gene_id": gid, "gene_name": gname, "sample": s,
                "group": str(values.get(s, "")), "expression": float(val), "zscore": float(zv),
            })
    top_expr_df = pd.DataFrame(expr_long_rows) if expr_long_rows else pd.DataFrame([{
        "gene_id": "", "gene_name": "", "sample": "", "group": "", "expression": float("nan"),
        "zscore": float("nan"),
    }])
    result.update({
        "group1": "", "group2": "", "comparison": "multi_group_kruskal_wallis",
        "valid_samples": valid_samples, "n1": int(len(valid_samples)), "n2": len(levels_valid),
        "assoc": assoc, "assoc_sorted": assoc_sorted, "top": top_df, "top_effect": top_effect,
        "summary_df": pd.DataFrame([summary_row]), "top_stats": top_stats_df,
        "top_expr": top_expr_df, "top_expr_ids": top_expr_ids,
        "roc": None, "roc_metrics": None, "roc_thresholds": None, "roc_curves": {}, "cv_curve": None,
        "cv_note": "多分类变量不做 ROC", "signature_scores": None,
        "method": base["method"].iloc[0], "effect_metric": "kruskal_epsilon_squared",
        "differential_reused": False, "primary_effect": "kruskal_epsilon_squared",
    })
    return result


def _analyze_continuous(expr: pd.DataFrame, symbols: pd.Series, var: str,
                        values: pd.Series, alpha: float) -> dict[str, Any] | None:
    values = pd.to_numeric(values.reindex(expr.columns), errors="coerce")
    valid = values.notna()
    valid_samples = [s for s in expr.columns if valid.get(s, False)]
    if len(valid_samples) < 4:
        return None
    base = _spearman_all(expr, values)
    base["gene_name"] = symbols.reindex(base["gene_id"]).to_numpy(dtype=object)
    base["gene_name"] = base["gene_name"].where(base["gene_name"].notna(), base["gene_id"]).astype(str)
    base["effect_metric"] = "spearman_rho"
    base["method"] = "Spearman correlation (rank-based, t approximation p-value) + BH FDR"
    sig = base["padj"].notna() & (base["padj"] < alpha)
    base["direction"] = np.where(sig & (base["effect_size"] > 0), "up",
                                 np.where(sig & (base["effect_size"] < 0), "down", "ns"))
    assoc = base[[
        "gene_id", "gene_name", "effect_size", "effect_metric", "statistic",
        "p_value", "padj", "direction", "method", "n_samples",
    ]].copy()
    assoc_sorted = assoc.sort_values(["padj", "p_value", "gene_id"], na_position="last", kind="mergesort")
    top_df = assoc_sorted.head(TOP_TABLE_N).reset_index(drop=True)
    top_effect = assoc.assign(_abs=assoc["effect_size"].abs()).sort_values(
        ["_abs", "padj", "gene_id"], ascending=[False, True, True], kind="mergesort"
    ).drop(columns=["_abs"]).head(TOP_EFFECT_N).reset_index(drop=True)
    sig_mask = assoc["padj"].notna() & (assoc["padj"] < alpha)
    top_row = assoc_sorted.iloc[0] if len(assoc_sorted) else None
    summary_row = {
        "variable": var, "mode": "continuous", "n_samples": int(len(valid_samples)),
        "n_genes_tested": int(len(assoc)), "n_fdr_significant": int(sig_mask.sum()),
        "n_positive": int((sig_mask & (assoc["effect_size"] > 0)).sum()),
        "n_negative": int((sig_mask & (assoc["effect_size"] < 0)).sum()),
        "min_p_value": float(assoc["p_value"].min()) if assoc["p_value"].notna().any() else float("nan"),
        "min_padj": float(assoc["padj"].min()) if assoc["padj"].notna().any() else float("nan"),
        "top_gene_id": str(top_row["gene_id"]) if top_row is not None else "",
        "top_gene_name": str(top_row["gene_name"]) if top_row is not None else "",
        "top_gene_effect": float(top_row["effect_size"]) if top_row is not None else float("nan"),
        "effect_metric": "spearman_rho", "method": base["method"].iloc[0],
    }
    top_ids = [str(g) for g in top_df["gene_id"].head(TOP_STATS_N) if str(g) in expr.index]
    rows: list[dict[str, Any]] = []
    for gid in top_ids:
        gene_row = assoc_sorted.loc[assoc_sorted["gene_id"] == gid].iloc[0]
        gname = str(gene_row["gene_name"])
        vals = expr.loc[gid, valid_samples].to_numpy(dtype=float)
        for s, val in zip(valid_samples, vals):
            rows.append({
                "gene_id": gid, "gene_name": gname, "sample": s,
                "phenotype": float(values.loc[s]), "expression": float(val),
                "rho": float(gene_row["effect_size"]), "p_value": float(gene_row["p_value"]),
                "padj": float(gene_row["padj"]) if pd.notna(gene_row["padj"]) else float("nan"),
            })
    top_values_df = pd.DataFrame(rows) if rows else pd.DataFrame([{
        "gene_id": "", "gene_name": "", "sample": "", "phenotype": float("nan"),
        "expression": float("nan"), "rho": float("nan"), "p_value": float("nan"), "padj": float("nan"),
    }])
    return {
        "var": var, "valid_samples": valid_samples, "phenotype": values.loc[valid_samples],
        "assoc": assoc, "assoc_sorted": assoc_sorted, "top": top_df, "top_effect": top_effect,
        "summary_df": pd.DataFrame([summary_row]), "top_values": top_values_df,
        "top_ids": top_ids, "method": base["method"].iloc[0],
    }


def _analyze_survival(expr: pd.DataFrame, symbols: pd.Series, pair: dict[str, Any],
                      alpha: float) -> dict[str, Any] | None:
    time_var = pair["time_variable"]
    event_var = pair["event_variable"]
    times = pd.to_numeric(pair["time"].reindex(expr.columns), errors="coerce")
    events = pd.to_numeric(pair["event"].reindex(expr.columns), errors="coerce")
    valid = times.notna() & events.notna() & (times >= 0) & events.isin([0.0, 1.0])
    valid_samples = [s for s in expr.columns if valid.get(s, False)]
    if len(valid_samples) < 4:
        return None
    t_vals = times.loc[valid_samples].to_numpy(dtype=float)
    e_vals = events.loc[valid_samples].to_numpy(dtype=float)
    n_events = int(e_vals.sum())
    if n_events < 2 or int((e_vals == 0).sum()) < 1:
        return None
    sub = expr.loc[:, valid_samples]
    screen = _cox_screen(sub, t_vals, e_vals)
    screen["gene_name"] = symbols.reindex(screen["gene_id"]).to_numpy(dtype=object)
    screen["gene_name"] = screen["gene_name"].where(screen["gene_name"].notna(), screen["gene_id"]).astype(str)
    sig = screen["padj"].notna() & (screen["padj"] < alpha)
    screen["direction"] = np.where(sig & (screen["effect_size"] > 0), "risk",
                                   np.where(sig & (screen["effect_size"] < 0), "protective", "ns"))
    screen = screen[[
        "gene_id", "gene_name", "effect_size", "statistic", "p_value", "padj", "hr_score",
        "direction",
    ]].copy()
    screen["effect_metric"] = "cox_score_beta"
    screen["method"] = "univariate Cox score test (Breslow risk sets) screening"
    screen_sorted = screen.sort_values(["p_value", "gene_id"], kind="mergesort").reset_index(drop=True)
    refit_ids = [str(g) for g in screen_sorted["gene_id"].head(COX_REFIT_MAX)]
    cox_top, cox_note = _cox_refit(sub, t_vals, e_vals, refit_ids)
    backend = "statsmodels PHReg (Efron ties)"
    if len(cox_top):
        cox_top["gene_name"] = symbols.reindex(cox_top["gene_id"]).to_numpy(dtype=object)
        cox_top["gene_name"] = cox_top["gene_name"].where(cox_top["gene_name"].notna(), cox_top["gene_id"]).astype(str)
        sig_top = cox_top["padj"].notna() & (cox_top["padj"] < alpha)
        cox_top["direction"] = np.where(sig_top & (cox_top["coef"] > 0), "risk",
                                        np.where(sig_top & (cox_top["coef"] < 0), "protective", "ns"))
        cox_top["n_samples"] = len(valid_samples)
        cox_top["n_events"] = n_events
        cox_top["method"] = "univariate Cox PH (statsmodels PHReg, Efron ties), Wald p + BH FDR"
        cox_top = cox_top[[
            "gene_id", "gene_name", "coef", "se", "z", "hr", "hr_ci_low", "hr_ci_high",
            "p_value", "padj", "direction", "n_samples", "n_events", "method",
        ]].sort_values(["p_value", "gene_id"], kind="mergesort").reset_index(drop=True)
    else:
        backend = "score-test fallback (statsmodels unavailable or failed)"
    # risk score from significant exact Cox genes (or top 5 by p)
    risk_ids: list[str] = []
    risk_coefs: list[float] = []
    if len(cox_top):
        cand = cox_top[cox_top["padj"] < alpha] if cox_top["padj"].notna().any() else cox_top.iloc[0:0]
        if len(cand) == 0:
            cand = cox_top.head(5)
        for row in cand.head(10).itertuples(index=False):
            gid = str(row.gene_id)
            if gid in sub.index:
                risk_ids.append(gid)
                risk_coefs.append(float(row.coef))
    else:
        top_screen = screen_sorted.head(5)
        for row in top_screen.itertuples(index=False):
            gid = str(row.gene_id)
            if gid in sub.index:
                risk_ids.append(gid)
                risk_coefs.append(float(row.effect_size))
    risk_scores = None
    km_summary = None
    logrank = None
    if risk_ids:
        X_risk = sub.loc[risk_ids].to_numpy(dtype=float).T  # samples x genes
        coefs = np.asarray(risk_coefs, dtype=float)
        risk = X_risk @ coefs
        median_risk = float(np.median(risk))
        risk_group = np.where(risk > median_risk, "High_risk", "Low_risk")
        if not (np.any(risk_group == "High_risk") and np.any(risk_group == "Low_risk")):
            order = np.argsort(risk, kind="mergesort")
            risk_group = np.full(len(risk), "Low_risk", dtype=object)
            risk_group[order[len(order) // 2:]] = "High_risk"
        risk_df = pd.DataFrame({
            "sample": valid_samples, "time": t_vals, "event": e_vals,
            "risk_score": risk, "risk_group": risk_group,
        })
        km_rows = []
        for label in ("High_risk", "Low_risk"):
            mask = risk_group == label
            km = _kaplan_meier(t_vals[mask], e_vals[mask])
            km["risk_group"] = label
            km_rows.append(km)
        km_summary = pd.concat(km_rows, ignore_index=True)[["risk_group", "time", "n_at_risk", "n_events", "survival"]]
        lr = _logrank(t_vals, e_vals, risk_group == "High_risk")
        med_high = _median_survival(km_summary[km_summary["risk_group"] == "High_risk"])
        med_low = _median_survival(km_summary[km_summary["risk_group"] == "Low_risk"])
        logrank = pd.DataFrame([{
            "comparison": "High_risk_vs_Low_risk",
            "n_high": int((risk_group == "High_risk").sum()),
            "n_low": int((risk_group == "Low_risk").sum()),
            "events_high": int(e_vals[risk_group == "High_risk"].sum()),
            "events_low": int(e_vals[risk_group == "Low_risk"].sum()),
            "median_survival_high": med_high, "median_survival_low": med_low,
            "logrank_chi2": lr["chi2"], "df": 1, "p_value": lr["p_value"],
            "risk_genes": ";".join(risk_ids),
            "risk_coefficients": ";".join(f"{c:.6g}" for c in coefs),
        }])
        risk_scores = risk_df
    return {
        "time_variable": time_var, "event_variable": event_var,
        "valid_samples": valid_samples, "n_samples": len(valid_samples),
        "n_events": n_events, "screen": screen, "screen_sorted": screen_sorted,
        "cox_top": cox_top if len(cox_top) else pd.DataFrame([{
            "gene_id": "", "gene_name": "", "coef": float("nan"), "se": float("nan"),
            "z": float("nan"), "hr": float("nan"), "hr_ci_low": float("nan"),
            "hr_ci_high": float("nan"), "p_value": float("nan"), "padj": float("nan"),
            "direction": "", "n_samples": len(valid_samples), "n_events": n_events,
            "method": cox_note or "unavailable",
        }]),
        "cox_note": cox_note, "backend": backend,
        "risk_scores": risk_scores, "km_summary": km_summary, "logrank": logrank,
        "risk_ids": risk_ids,
    }


def _median_survival(km: pd.DataFrame | None) -> float:
    if km is None or len(km) == 0:
        return float("nan")
    below = km[km["survival"] <= 0.5]
    if len(below) == 0:
        return float("nan")
    return float(below["time"].iloc[0])


def _level_colors(levels: list[str]) -> dict[str, str]:
    return {lv: theme.categorical(i) for i, lv in enumerate(levels)}


def _group_method_zh(grp: dict[str, Any]) -> str:
    if grp.get("mode") == "multiclass":
        return ("Kruskal-Wallis H 检验（向量化、ties 校正）评估多组表达差异，"
                "Benjamini-Hochberg FDR 校正；多分类变量不做 ROC。")
    if grp.get("differential_reused"):
        return ("组间关联复用 ctx['differential'] 的标准 DESeq2 Wald 检验结果"
                "（log2FoldChange、pvalue、padj，BH FDR），并由表达矩阵补充组均值差；未重复执行慢速全基因差异检验。")
    return ("全基因 Wilcoxon 秩和检验（向量化正态近似，含 ties 校正、无连续性校正，双侧 p 值），"
            "Benjamini-Hochberg FDR 校正；效应量为秩二列相关 rank_biserial。")


def _cont_method_zh() -> str:
    return ("Spearman 秩相关（秩平均处理 ties，t 近似双侧 p 值），"
            "Benjamini-Hochberg FDR 校正；表型缺失样本按样本对剔除。")


def _effect_label(metric: str) -> str:
    return {
        "log2FoldChange": "log2FoldChange (DESeq2)",
        "rank_biserial": "Rank-biserial correlation",
        "kruskal_epsilon_squared": "Kruskal-Wallis epsilon-squared",
        "spearman_rho": "Spearman rho",
        "cox_score_beta": "Cox score beta",
    }.get(str(metric), str(metric))


def _placeholder(ax, message: str) -> None:
    ax.axis("off")
    ax.text(0.5, 0.5, message, ha="center", va="center", fontsize=theme.type_scale("subtitle"),
            color=theme.color("muted"), wrap=True)


def _volcano_subset(assoc: pd.DataFrame, max_points: int = 6000) -> pd.DataFrame:
    effect = pd.to_numeric(assoc["effect_size"], errors="coerce")
    pval = pd.to_numeric(assoc["p_value"], errors="coerce")
    finite = np.isfinite(effect.to_numpy(dtype=float)) & np.isfinite(pval.to_numpy(dtype=float))
    frame = assoc.loc[finite].copy()
    if len(frame) <= max_points:
        return frame
    frame["_abs"] = frame["effect_size"].abs()
    top_p = frame.sort_values(["p_value", "gene_id"], kind="mergesort").head(max_points // 2).index
    top_e = frame.sort_values(["_abs", "gene_id"], ascending=[False, True], kind="mergesort").head(max_points // 3).index
    sig = frame.loc[frame["padj"].notna() & (frame["padj"] < ALPHA)].index
    keep = sorted(set(top_p) | set(top_e) | set(sig))
    if len(keep) > max_points:
        keep = keep[:max_points]
    return frame.loc[keep].drop(columns=["_abs"])


def _fig_phenotype_overview(registry: _Registry, inventory_df: pd.DataFrame, primary_var: str | None,
                            primary_levels: list[str], primary_counts: dict[str, int]) -> dict[str, Any]:
    with _plate() as plt:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, max(3.4, 0.34 * len(inventory_df) + 1.4)))
        roles = [r for r in inventory_df["role"].tolist() if r != "ignored_id"] or inventory_df["role"].tolist()
        sub = inventory_df[inventory_df["role"] != "ignored_id"].copy()
        if len(sub) == 0:
            sub = inventory_df.copy()
        role_order = ["grouping_binary", "grouping_multilevel", "continuous", "survival_time",
                      "survival_event", "ignored_technical", "ignored_constant",
                      "ignored_high_cardinality", "none"]
        sub["_role_rank"] = sub["role"].map(lambda r: role_order.index(r) if r in role_order else 99)
        sub = sub.sort_values(["_role_rank", "variable"], kind="mergesort")
        role_colors = {role: theme.categorical(i) for i, role in enumerate(role_order)}
        y = np.arange(len(sub))
        ax1.barh(y, sub["n_valid"].to_numpy(dtype=float),
                 color=[role_colors.get(r, theme.color("neutral")) for r in sub["role"]],
                 height=0.62)
        for yi, (_, rec) in enumerate(sub.iterrows()):
            ax1.text(float(rec["n_valid"]) + max(0.1, float(sub["n_valid"].max()) * 0.01), yi,
                     f"{int(rec['n_valid'])}", va="center", fontsize=theme.type_scale("annotation"),
                     color=theme.color("ink"))
        ax1.set_yticks(y)
        ax1.set_yticklabels(sub["variable"].astype(str).tolist())
        ax1.invert_yaxis()
        ax1.set_xlabel("Valid samples")
        ax1.set_title("Detected phenotype variables")
        ax1.grid(axis="x", visible=True)
        handles = [plt.Line2D([0], [0], marker="s", linestyle="", markersize=7,
                              color=role_colors[r], label=r.replace("_", " "))
                   for r in role_order if r in set(sub["role"])]
        if handles:
            ax1.legend(handles=handles, loc="lower right", frameon=False, fontsize=theme.type_scale("annotation"))
        if primary_var and primary_levels:
            colors = _level_colors(primary_levels)
            counts = [int(primary_counts.get(lv, 0)) for lv in primary_levels]
            ax2.bar(range(len(primary_levels)), counts,
                    color=[colors.get(lv, theme.color("neutral")) for lv in primary_levels], width=0.6)
            for i, c in enumerate(counts):
                ax2.text(i, c, str(c), ha="center", va="bottom", fontsize=theme.type_scale("annotation"))
            ax2.set_xticks(range(len(primary_levels)))
            ax2.set_xticklabels(primary_levels, rotation=20, ha="right")
            ax2.set_ylabel("Samples")
            ax2.set_title(f"Primary phenotype: {primary_var}")
            ax2.grid(axis="y", visible=True)
        else:
            _placeholder(ax2, "No grouping variable detected\n(continuous / survival only)")
        return registry.figure(
            "F01_phenotype_overview", fig,
            title="Phenotype variable overview",
            caption=(f"自动识别的临床/表型变量概览（共 {len(inventory_df)} 列候选），"
                     f"左图显示各变量有效样本数与角色，右图为{primary_var or '分组'}的主表型分组样本数。"),
            how_to="左图按角色着色（分组/连续/生存/忽略），右图展示主分组变量各水平样本量；样本量小的分组统计不稳定。",
            method="从 samplesheet/observations/groups 自动识别列类型：二值/低基数分类为分组，≥5 个不同数值为连续，时间/事件列命名为生存变量。",
            params={"primary_variable": primary_var or "", "n_variables": int(len(inventory_df))},
        )


def _fig_grouping_figures(registry: _Registry, grp: dict[str, Any], expr: pd.DataFrame,
                          symbols: pd.Series, alpha: float, seed: int, tok: str,
                          primary_pca: dict[str, Any] | None = None) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = []
    var = grp["var"]
    mode = grp["mode"]
    levels = [grp["group1"], grp["group2"]] if mode == "binary" else grp["levels"]
    colors = _level_colors(levels)
    assoc = grp["assoc"]
    metric = grp["effect_metric"]
    method = _group_method_zh(grp)
    valid_samples = grp["valid_samples"]
    values = grp["values"]
    comparison = grp["comparison"]

    # 1 volcano
    sub = _volcano_subset(assoc)
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.6, 5.0))
        if len(sub):
            effect = sub["effect_size"].to_numpy(dtype=float)
            pval = np.clip(sub["p_value"].to_numpy(dtype=float), 1e-300, 1.0)
            yval = -np.log10(pval)
            padj = pd.to_numeric(sub["padj"], errors="coerce").to_numpy(dtype=float)
            sig = np.isfinite(padj) & (padj < alpha)
            direction = sub["direction"].astype(str).to_numpy() if "direction" in sub.columns else np.full(len(sub), "ns")
            col = np.where(sig & (effect > 0), theme.up_color(),
                           np.where(sig & (effect < 0), theme.down_color(), theme.neutral_color()))
            ax.scatter(effect, yval, s=9 if len(sub) > 3000 else 16, c=col, alpha=0.75,
                       edgecolors="none", zorder=2)
            ax.axhline(-math.log10(alpha), color=theme.color("muted"), linestyle="--",
                       linewidth=theme.line_width("threshold"), zorder=1)
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("grid"), zorder=1)
            finite_padj = sub[np.isfinite(padj)].copy()
            finite_padj["_padj"] = padj[np.isfinite(padj)]
            top_lab = finite_padj.sort_values(["_padj", "gene_id"], kind="mergesort").head(5)
            for row in top_lab.itertuples(index=False):
                yy = -math.log10(max(float(row.p_value), 1e-300))
                ax.annotate(str(row.gene_name), (float(row.effect_size), yy), xytext=(4, 3),
                            textcoords="offset points", fontsize=theme.type_scale("annotation") - 1.5,
                            color=theme.color("ink"))
            handles = [
                plt.Line2D([0], [0], marker="o", linestyle="", markersize=6,
                           markerfacecolor=theme.up_color(), markeredgecolor="none", label="Up / positive (FDR)"),
                plt.Line2D([0], [0], marker="o", linestyle="", markersize=6,
                           markerfacecolor=theme.down_color(), markeredgecolor="none", label="Down / negative (FDR)"),
                plt.Line2D([0], [0], marker="o", linestyle="", markersize=6,
                           markerfacecolor=theme.neutral_color(), markeredgecolor="none", label="Not significant"),
            ]
            ax.legend(handles=handles, loc="upper right", frameon=False, fontsize=theme.type_scale("annotation"))
            ax.set_xlabel(_effect_label(metric))
            ax.set_ylabel("-log10(p-value)")
            ax.set_title(f"{var}: gene association ({comparison})")
            ax.grid(axis="y", visible=True)
            n_sig = int(sig.sum())
        else:
            _placeholder(ax, "No finite gene associations available")
            n_sig = 0
        entries.append(registry.figure(
            f"F_group_{tok}_association_volcano", fig,
            title=f"{var} gene association volcano",
            caption=(f"{var} 分组关联火山图（{comparison}）：检验基因 {int(grp['summary_df'].iloc[0]['n_genes_tested'])} 个，"
                     f"FDR<{alpha} 显著 {int(grp['summary_df'].iloc[0]['n_fdr_significant'])} 个；"
                     f"横轴为 {_effect_label(metric)}，纵轴为 -log10(p)。"),
            how_to="点越靠上表示 p 值越小；朱红/蓝分别表示 FDR 显著的升高/降低（或正/负效应）；标注为最显著的 5 个基因。",
            method=method,
            params={"alpha": alpha, "effect_metric": metric, "n_plotted": int(len(sub)),
                    "max_points": 6000},
        ))

    # 2 lollipop top genes by FDR
    top_lab = grp["top"].head(20).copy()
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.8, max(3.6, 0.34 * max(len(top_lab), 1) + 1.2)))
        if len(top_lab):
            y = np.arange(len(top_lab))
            eff = pd.to_numeric(top_lab["effect_size"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
            direction = top_lab["direction"].astype(str).to_numpy()
            col = [theme.up_color() if d in {"up", "associated", "positive"} else
                   theme.down_color() if d in {"down", "negative"} else theme.neutral_color()
                   for d in direction]
            ax.hlines(y, 0, eff, color=col, linewidth=1.4, alpha=0.85)
            ax.scatter(eff, y, color=col, s=theme.marker("point"), zorder=3,
                       edgecolors=theme.color("background"), linewidths=0.4)
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("axis"))
            ax.set_yticks(y)
            ax.set_yticklabels(top_lab["gene_name"].astype(str).tolist())
            ax.invert_yaxis()
            ax.set_xlabel(_effect_label(metric))
            ax.set_title(f"{var}: top associated genes")
            ax.grid(axis="x", visible=True)
        else:
            _placeholder(ax, "No genes available")
        entries.append(registry.figure(
            f"F_group_{tok}_association_lollipop", fig,
            title=f"{var} top gene association lollipop",
            caption=f"{var} 关联最显著的前 {len(top_lab)} 个基因及其效应量（{_effect_label(metric)}），颜色表示方向。",
            how_to="每行一个基因；点和线段相对 0 的位置表示效应方向与大小，越靠上越显著。",
            method=method,
            params={"n_genes": int(len(top_lab)), "effect_metric": metric},
        ))

    # 3 top gene boxplots
    box_ids = [g for g in grp["top_expr_ids"][:6] if g in expr.index]
    with _plate() as plt:
        ncols = min(3, max(1, len(box_ids)))
        nrows = int(math.ceil(max(len(box_ids), 1) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 2.6, nrows * 2.4), squeeze=False)
        rng = np.random.default_rng(seed + 11)
        for idx, gid in enumerate(box_ids):
            ax = axes[idx // ncols][idx % ncols]
            vals = expr.loc[gid, valid_samples].to_numpy(dtype=float)
            groups_arr = values.loc[valid_samples].astype(str).to_numpy()
            data = [vals[groups_arr == lv] for lv in levels]
            positions = np.arange(1, len(levels) + 1)
            bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                            showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.0})
            for patch, lv in zip(bp["boxes"], levels):
                patch.set_facecolor(colors.get(lv, theme.color("neutral")))
                patch.set_alpha(0.55)
                patch.set_edgecolor(theme.color("spine"))
            for pos, vals_g, lv in zip(positions, data, levels):
                jitter = rng.uniform(-0.18, 0.18, size=len(vals_g))
                ax.scatter(np.full(len(vals_g), pos) + jitter, vals_g, s=theme.marker("point") * 0.6,
                           color=colors.get(lv, theme.color("neutral")), alpha=0.85,
                           edgecolors=theme.color("background"), linewidths=0.3, zorder=3)
            ax.set_xticks(positions)
            ax.set_xticklabels(levels, rotation=20, ha="right")
            ax.set_title(str(symbols.get(gid, gid)), fontsize=theme.type_scale("subtitle"))
            ax.set_ylabel("Expression")
            ax.grid(axis="y", visible=True)
        for idx in range(len(box_ids), nrows * ncols):
            axes[idx // ncols][idx % ncols].axis("off")
        if not box_ids:
            _placeholder(axes[0][0], "No gene expression available")
        fig.suptitle(f"{var}: expression of top associated genes", fontsize=theme.type_scale("title"))
        entries.append(registry.figure(
            f"F_group_{tok}_top_genes_boxplot", fig,
            title=f"{var} top gene expression by group",
            caption=f"{var} 关联最显著的前 {len(box_ids)} 个基因按分组的表达分布（{', '.join(levels)}）。",
            how_to="每个子图一个基因；箱体展示中位数与四分位距，散点为样本，颜色区分分组。",
            method=method,
            params={"genes": box_ids, "groups": levels},
        ))

    # 4 top genes heatmap
    heat_ids = [g for g in grp["top_expr_ids"] if g in expr.index]
    with _plate() as plt:
        fig = plt.figure(figsize=(max(7.0, 0.35 * len(valid_samples) + 3.0),
                                    max(3.6, 0.27 * max(len(heat_ids), 1) + 2.0)))
        gs = fig.add_gridspec(2, 3, height_ratios=[0.06, 1.0], width_ratios=[1.0, 0.04, 0.16],
                              hspace=0.04, wspace=0.05)
        ax_strip = fig.add_subplot(gs[0, 0])
        ax = fig.add_subplot(gs[1, 0])
        cax = fig.add_subplot(gs[1, 1])
        ax_leg = fig.add_subplot(gs[1, 2])
        ax_leg.axis("off")
        if heat_ids:
            mat = expr.loc[heat_ids, valid_samples].to_numpy(dtype=float)
            mean = mat.mean(axis=1, keepdims=True)
            std = mat.std(axis=1, ddof=1, keepdims=True) if mat.shape[1] > 1 else np.zeros((mat.shape[0], 1))
            with np.errstate(invalid="ignore", divide="ignore"):
                zmat = (mat - mean) / std
            zmat[~np.isfinite(zmat)] = 0.0
            groups_arr = values.loc[valid_samples].astype(str).to_numpy()
            group_idx = np.asarray([[levels.index(g) if g in levels else 0 for g in groups_arr]], dtype=float)
            ax_strip.imshow(group_idx, aspect="auto", cmap=theme.categorical_listed_cmap(),
                            vmin=0, vmax=max(len(levels) - 1, 1), interpolation="nearest")
            ax_strip.set_xticks([])
            ax_strip.set_yticks([])
            for spine in ax_strip.spines.values():
                spine.set_visible(False)
            im = ax.imshow(zmat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.0, vmax=2.0,
                           interpolation="nearest")
            ax.set_xticks(range(len(valid_samples)))
            ax.set_xticklabels(valid_samples, rotation=45, ha="right")
            ax.set_yticks(range(len(heat_ids)))
            ax.set_yticklabels([str(symbols.get(g, g)) for g in heat_ids])
            ax.set_xlabel("Sample")
            ax.set_ylabel("Gene")
            ax.set_title(f"{var}: top gene expression z-scores")
            cbar = fig.colorbar(im, cax=cax)
            cbar.set_label("z-score")
            handles = [plt.Line2D([0], [0], marker="s", linestyle="", markersize=7,
                                  color=colors.get(lv, theme.color("neutral")), label=str(lv))
                       for lv in levels]
            ax_leg.legend(handles=handles, title=str(var), loc="upper left", frameon=False,
                          fontsize=theme.type_scale("annotation"))
        else:
            _placeholder(ax, "No gene expression available")
        entries.append(registry.figure(
            f"F_group_{tok}_top_genes_heatmap", fig,
            title=f"{var} top gene expression heatmap",
            caption=f"{var} 关联最显著的前 {len(heat_ids)} 个基因在 {len(valid_samples)} 个样本中的 z 分数热图，顶部色条为分组。",
            how_to="红色表示相对高表达、蓝色相对低表达；列按样本、行按基因（按显著性排序），顶部色条区分分组。",
            method=method,
            params={"genes": heat_ids, "n_samples": len(valid_samples)},
        ))

    # ROC figures for binary variables
    roc_curves = grp.get("roc_curves") or {}
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(5.4, 4.8))
        if roc_curves:
            for i, (label, curve) in enumerate(list(roc_curves.items())[:6]):
                ax.plot(curve["fpr"], curve["tpr"], linewidth=theme.line_width("series"),
                        color=theme.categorical(i), label=label)
            ax.plot([0, 1], [0, 1], linestyle="--", color=theme.color("muted"),
                    linewidth=theme.line_width("threshold"))
            ax.set_xlabel("False positive rate")
            ax.set_ylabel("True positive rate")
            ax.set_title(f"{var}: single-marker ROC")
            ax.legend(loc="lower right", frameon=False, fontsize=theme.type_scale("annotation"))
            ax.set_xlim(-0.02, 1.02)
            ax.set_ylim(-0.02, 1.02)
        else:
            _placeholder(ax, grp.get("cv_note") or "ROC not available for this variable")
        entries.append(registry.figure(
            f"F_group_{tok}_roc_markers", fig,
            title=f"{var} single-marker ROC curves",
            caption=(f"{var} 分组（{grp['group2']} vs {grp['group1']}）的单基因 ROC 曲线"
                     f"（{len(roc_curves)} 个标记基因，n1={grp['n1']}, n2={grp['n2']}）；"
                     "小样本时表观 AUC 偏乐观。"),
            how_to="曲线越靠左上表示单基因区分能力越强；对角线为随机猜测（AUC=0.5）；样本量限制见方法说明。",
            method="单基因 ROC（sklearn roc_auc_score/roc_curve，按训练方向自动翻转使 AUC≥0.5）；"
                   "未做独立验证集，样本量较小时 AUC 不稳定。",
            params={"n_markers": len(roc_curves), "n1": grp["n1"], "n2": grp["n2"]},
        ))

    cv_curve = grp.get("cv_curve")
    cv_note = grp.get("cv_note") or ""
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(5.4, 4.8))
        if cv_curve:
            ax.plot(cv_curve["fpr"], cv_curve["tpr"], linewidth=theme.line_width("series") + 0.3,
                    color=theme.categorical(1), label=f"Out-of-fold ROC (AUC={cv_curve['auc']:.2f})")
            ax.plot([0, 1], [0, 1], linestyle="--", color=theme.color("muted"),
                    linewidth=theme.line_width("threshold"))
            ax.text(0.98, 0.04, cv_note, transform=ax.transAxes, ha="right", va="bottom",
                    fontsize=theme.type_scale("annotation") - 1.0, color=theme.color("muted"), wrap=True)
            ax.set_xlabel("False positive rate")
            ax.set_ylabel("True positive rate")
            ax.set_title(f"{var}: cross-validated multi-gene ROC")
            ax.legend(loc="lower right", frameon=False, fontsize=theme.type_scale("annotation"))
            ax.set_xlim(-0.02, 1.02)
            ax.set_ylim(-0.02, 1.02)
        else:
            _placeholder(ax, cv_note or "Cross-validated ROC unavailable")
        entries.append(registry.figure(
            f"F_group_{tok}_roc_cv", fig,
            title=f"{var} cross-validated multi-gene ROC",
            caption=(f"{var} 分组的多基因 logistic 回归交叉验证 ROC（{cv_note}）；"
                     "样本量有限，交叉验证 AUC 仅作探索性参考。"),
            how_to="曲线为分层 K 折交叉验证的 out-of-fold 预测 ROC；小样本（尤其是每组 <10）时估计不稳定且可能偏乐观。",
            method="StandardScaler + LogisticRegression(solver=lbfgs) 包装于分层 K 折交叉验证（固定随机种子），"
                   "汇总 out-of-fold 预测计算 ROC；未做外部验证。",
            params={"cv": cv_note, "seed": seed},
        ))

    # 5 effect histogram
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.0, 4.2))
        eff_all = pd.to_numeric(assoc["effect_size"], errors="coerce")
        eff_finite = eff_all[np.isfinite(eff_all.to_numpy(dtype=float))]
        if len(eff_finite):
            bins = min(40, max(10, int(math.sqrt(len(eff_finite)))))
            ax.hist(eff_finite.to_numpy(dtype=float), bins=bins, color=theme.neutral_color(), alpha=0.55,
                    label="All genes")
            sig = assoc["padj"].notna() & (assoc["padj"] < alpha) & eff_all.notna()
            up_vals = eff_all[sig & (eff_all > 0)].to_numpy(dtype=float)
            down_vals = eff_all[sig & (eff_all < 0)].to_numpy(dtype=float)
            if len(up_vals):
                ax.hist(up_vals, bins=bins, color=theme.up_color(), alpha=0.8, label=f"Significant positive ({len(up_vals)})")
            if len(down_vals):
                ax.hist(down_vals, bins=bins, color=theme.down_color(), alpha=0.8, label=f"Significant negative ({len(down_vals)})")
            ax.set_xlabel(_effect_label(metric))
            ax.set_ylabel("Gene count")
            ax.set_title(f"{var}: effect size distribution")
            ax.legend(frameon=False, fontsize=theme.type_scale("annotation"))
            ax.grid(axis="y", visible=True)
        else:
            _placeholder(ax, "No finite effect sizes")
        entries.append(registry.figure(
            f"F_group_{tok}_effect_histogram", fig,
            title=f"{var} effect size distribution",
            caption=(f"{var} 全部关联基因的效应量分布（{_effect_label(metric)}），"
                     f"高亮 FDR<{alpha} 的正/负效应基因。"),
            how_to="灰色为全部基因，朱红/蓝为 FDR 显著的正/负效应基因；分布偏移或双峰可提示分组相关表达程序。",
            method=method,
            params={"effect_metric": metric, "alpha": alpha},
        ))

    # 6 signature score boxplot (binary)
    sig_scores = grp.get("signature_scores")
    if sig_scores is not None and len(sig_scores):
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(5.4, 4.2))
            rng = np.random.default_rng(seed + 12)
            data = []
            positions = np.arange(1, len(levels) + 1)
            for lv in levels:
                data.append(sig_scores.loc[sig_scores["group"].astype(str) == lv, "signature_score"].to_numpy(dtype=float))
            bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                            showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.0})
            for patch, lv in zip(bp["boxes"], levels):
                patch.set_facecolor(colors.get(lv, theme.color("neutral")))
                patch.set_alpha(0.55)
                patch.set_edgecolor(theme.color("spine"))
            for pos, vals_g, lv in zip(positions, data, levels):
                jitter = rng.uniform(-0.18, 0.18, size=len(vals_g))
                ax.scatter(np.full(len(vals_g), pos) + jitter, vals_g, s=theme.marker("point") * 0.65,
                           color=colors.get(lv, theme.color("neutral")), alpha=0.85,
                           edgecolors=theme.color("background"), linewidths=0.3, zorder=3)
            ax.set_xticks(positions)
            ax.set_xticklabels(levels, rotation=20, ha="right")
            ax.set_ylabel("Signature score")
            ax.set_xlabel(str(var))
            ax.set_title(f"{var}: top-gene signature score")
            ax.grid(axis="y", visible=True)
            entries.append(registry.figure(
                f"F_group_{tok}_signature_score_boxplot", fig,
                title=f"{var} top-gene signature score",
                caption=(f"{var} 分组间 top 上调/下调基因签名评分（上 {int(sig_scores['n_up_genes'].iloc[0])} 个/下 "
                         f"{int(sig_scores['n_down_genes'].iloc[0])} 个基因）的分布。"),
                how_to="评分为 top 上调基因平均 z 分数减去 top 下调基因平均 z 分数；两组分离提示签名具有区分度。",
                method="按 FDR/效应方向选 top 基因，逐基因 z 标准化后取均值差；未做独立验证。",
                params={"n_up": int(sig_scores["n_up_genes"].iloc[0]),
                        "n_down": int(sig_scores["n_down_genes"].iloc[0])},
            ))

    # 7 PCA by primary grouping
    if primary_pca is not None:
        pca_scores = primary_pca["scores"]
        pca_var = primary_pca["variance"]
        pca_samples = primary_pca["samples"]
        pca_values = values.reindex(pca_samples).astype(str)
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(5.8, 4.8))
            for lv in levels:
                mask = pca_values.to_numpy() == lv
                if not mask.any():
                    continue
                ax.scatter(pca_scores[mask, 0], pca_scores[mask, 1], s=theme.marker("point_large"),
                           color=colors.get(lv, theme.color("neutral")), alpha=0.9,
                           edgecolors=theme.color("background"), linewidths=0.5, label=lv)
            ax.axhline(0, color=theme.color("grid"), linewidth=theme.line_width("grid"), zorder=0)
            ax.axvline(0, color=theme.color("grid"), linewidth=theme.line_width("grid"), zorder=0)
            ax.set_xlabel(f"PC1 ({pca_var[0] * 100:.1f}%)")
            ax.set_ylabel(f"PC2 ({pca_var[1] * 100:.1f}%)")
            ax.set_title(f"Expression PCA colored by {var}")
            ax.legend(title=str(var), loc="best")
            entries.append(registry.figure(
                f"F_group_{tok}_pca_by_group", fig,
                title=f"{var} expression PCA",
                caption=(f"基于高变基因（最多 500 个）的表达 PCA 投影（{len(pca_samples)} 个样本），按 {var} 着色；"
                         f"PC1 解释 {pca_var[0] * 100:.1f}% 方差。"),
                how_to="点越近表示整体表达谱越类似；若分组在 PC1/PC2 上分离，提示分组是主要表达变异来源之一。",
                method="选取表达方差最大的前 500 个基因，中心化后全 SVD（确定性符号固定）。",
                params={"n_samples": len(pca_samples), "n_genes": 500},
            ))

    # 8 pathway association volcano
    pw = grp.get("pathway_assoc")
    if isinstance(pw, pd.DataFrame) and len(pw):
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.4, 4.8))
            eff = pd.to_numeric(pw["effect_size"], errors="coerce")
            pv = pd.to_numeric(pw["p_value"], errors="coerce")
            fin = np.isfinite(eff.to_numpy(dtype=float)) & np.isfinite(pv.to_numpy(dtype=float))
            pw_f = pw.loc[fin].copy()
            if len(pw_f):
                y = -np.log10(np.clip(pw_f["p_value"].to_numpy(dtype=float), 1e-300, 1.0))
                sig = pw_f["padj"].notna().to_numpy() & (pw_f["padj"].to_numpy(dtype=float) < alpha)
                col = np.where(sig, theme.up_color(), theme.color("neutral"))
                ax.scatter(pw_f["effect_size"].to_numpy(dtype=float), y, c=col, s=24, alpha=0.85,
                           edgecolors=theme.color("background"), linewidths=0.3)
                ax.axhline(-math.log10(alpha), color=theme.color("muted"), linestyle="--",
                           linewidth=theme.line_width("threshold"))
                ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("grid"))
                top_pw = pw_f.sort_values(["padj", "p_value"], kind="mergesort").head(6)
                for row in top_pw.itertuples(index=False):
                    label = str(row.term)
                    if len(label) > 28:
                        label = label[:27] + "..."
                    ax.annotate(label, (float(row.effect_size),
                                        -math.log10(max(float(row.p_value), 1e-300))),
                                xytext=(4, 3), textcoords="offset points",
                                fontsize=theme.type_scale("annotation") - 2.0, color=theme.color("ink"))
                ax.set_xlabel(_effect_label(metric))
                ax.set_ylabel("-log10(p-value)")
                ax.set_title(f"{var}: pathway score association")
                ax.grid(axis="y", visible=True)
            else:
                _placeholder(ax, "No finite pathway associations")
            entries.append(registry.figure(
                f"F_group_{tok}_pathway_association", fig,
                title=f"{var} pathway score association",
                caption=(f"{var} 分组与通路评分（GMT 基因集平均 z 分数）关联火山图，共 {len(pw)} 个通路，"
                         f"FDR<{alpha} 显著 {int((pw['padj'] < alpha).sum()) if 'padj' in pw else 0} 个。"),
                how_to="每个点为一个通路评分；横轴为效应量，纵轴为 -log10(p)；右侧标签为最显著通路。",
                method="通路评分 = GMT 中匹配基因（≥5 个）的逐基因 z 分数均值；组间 Wilcoxon/Kruskal-Wallis + BH FDR。",
                params={"alpha": alpha, "n_pathways": int(len(pw))},
            ))
    return entries


def _fig_continuous_figures(registry: _Registry, cont: dict[str, Any], expr: pd.DataFrame,
                            symbols: pd.Series, continuous_all: list[dict[str, Any]],
                            alpha: float, tok: str) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = []
    var = cont["var"]
    assoc = cont["assoc"]
    valid_samples = cont["valid_samples"]
    phenotype = cont["phenotype"]
    method = _cont_method_zh()

    # volcano
    sub = _volcano_subset(assoc)
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.4, 4.8))
        if len(sub):
            rho = sub["effect_size"].to_numpy(dtype=float)
            y = -np.log10(np.clip(sub["p_value"].to_numpy(dtype=float), 1e-300, 1.0))
            padj = pd.to_numeric(sub["padj"], errors="coerce").to_numpy(dtype=float)
            sig = np.isfinite(padj) & (padj < alpha)
            col = np.where(sig & (rho > 0), theme.up_color(),
                           np.where(sig & (rho < 0), theme.down_color(), theme.neutral_color()))
            ax.scatter(rho, y, s=9 if len(sub) > 3000 else 16, c=col, alpha=0.75, edgecolors="none")
            ax.axhline(-math.log10(alpha), color=theme.color("muted"), linestyle="--",
                       linewidth=theme.line_width("threshold"))
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("grid"))
            fin = sub[np.isfinite(padj)].copy()
            fin["_padj"] = padj[np.isfinite(padj)]
            for row in fin.sort_values(["_padj", "gene_id"], kind="mergesort").head(5).itertuples(index=False):
                ax.annotate(str(row.gene_name), (float(row.effect_size),
                            -math.log10(max(float(row.p_value), 1e-300))),
                            xytext=(4, 3), textcoords="offset points",
                            fontsize=theme.type_scale("annotation") - 1.5, color=theme.color("ink"))
            ax.set_xlabel("Spearman rho")
            ax.set_ylabel("-log10(p-value)")
            ax.set_title(f"{var}: Spearman correlation volcano")
            ax.grid(axis="y", visible=True)
        else:
            _placeholder(ax, "No finite gene correlations")
        entries.append(registry.figure(
            f"F_cont_{tok}_correlation_volcano", fig,
            title=f"{var} gene correlation volcano",
            caption=(f"{var} 连续表型 Spearman 相关火山图（{len(valid_samples)} 个样本，"
                     f"检验基因 {int(cont['summary_df'].iloc[0]['n_genes_tested'])} 个，"
                     f"FDR<{alpha} 显著 {int(cont['summary_df'].iloc[0]['n_fdr_significant'])} 个）。"),
            how_to="横轴为 Spearman rho（正=表型值升高时基因表达升高），纵轴为 -log10(p)；朱红/蓝表示 FDR 显著的正/负相关。",
            method=method,
            params={"alpha": alpha, "n_plotted": int(len(sub))},
        ))

    # scatter panels
    scatter_ids = [g for g in cont["top_ids"][:4] if g in expr.index]
    with _plate() as plt:
        ncols = min(2, max(1, len(scatter_ids)))
        nrows = int(math.ceil(max(len(scatter_ids), 1) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.2, nrows * 2.8), squeeze=False)
        lookup = cont["assoc_sorted"].drop_duplicates("gene_id").set_index("gene_id")
        x = phenotype.loc[valid_samples].to_numpy(dtype=float)
        for idx, gid in enumerate(scatter_ids):
            ax = axes[idx // ncols][idx % ncols]
            y = expr.loc[gid, valid_samples].to_numpy(dtype=float)
            ax.scatter(x, y, s=theme.marker("point"), color=theme.categorical(2), alpha=0.85,
                       edgecolors=theme.color("background"), linewidths=0.4)
            if len(x) >= 2 and np.std(x) > 0:
                slope, intercept = np.polyfit(x, y, 1)
                xs = np.linspace(float(np.min(x)), float(np.max(x)), 50)
                ax.plot(xs, slope * xs + intercept, color=theme.color("ink"),
                        linewidth=theme.line_width("threshold"))
            gname = str(symbols.get(gid, gid))
            rho = float(lookup.loc[gid, "effect_size"]) if gid in lookup.index else float("nan")
            padj_val = float(lookup.loc[gid, "padj"]) if gid in lookup.index else float("nan")
            ax.set_title(gname, fontsize=theme.type_scale("subtitle"))
            ax.set_xlabel(str(var))
            ax.set_ylabel("Expression")
            ax.text(0.03, 0.97, f"rho={rho:.2f}\npadj={_fmt(padj_val, 2)}", transform=ax.transAxes,
                    ha="left", va="top", fontsize=theme.type_scale("annotation"),
                    color=theme.color("ink"))
            ax.grid(visible=True)
        for idx in range(len(scatter_ids), nrows * ncols):
            axes[idx // ncols][idx % ncols].axis("off")
        if not scatter_ids:
            _placeholder(axes[0][0], "No gene expression available")
        fig.suptitle(f"{var}: top correlated genes", fontsize=theme.type_scale("title"))
        entries.append(registry.figure(
            f"F_cont_{tok}_top_genes_scatter", fig,
            title=f"{var} top correlated gene scatter plots",
            caption=f"{var} 与表达最相关的前 {len(scatter_ids)} 个基因的散点图（n={len(valid_samples)}），附线性趋势线与 Spearman rho/FDR。",
            how_to="每个点为一个样本；横轴为表型值，纵轴为基因表达；趋势线仅作可视化，统计显著性看 rho 与 padj。",
            method=method,
            params={"genes": scatter_ids, "n_samples": len(valid_samples)},
        ))

    # correlation heatmap: top genes x all continuous variables
    heat_ids = [g for g in cont["top_ids"][:15] if g in expr.index]
    var_specs = continuous_all or [{"variable": var, "values": phenotype}]
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(max(3.6, 1.1 * len(var_specs) + 2.6),
                                         max(3.6, 0.32 * max(len(heat_ids), 1) + 1.5)))
        if heat_ids:
            mat = np.zeros((len(heat_ids), len(var_specs)), dtype=float)
            for j, spec in enumerate(var_specs):
                pheno = pd.to_numeric(spec["values"].reindex(expr.columns), errors="coerce")
                valid_mask = pheno.notna()
                samples_use = [s for s in expr.columns if valid_mask.get(s, False)]
                if len(samples_use) < 3:
                    continue
                x_mat = expr.loc[heat_ids, samples_use].to_numpy(dtype=float)
                xr = stats.rankdata(x_mat, axis=1, method="average")
                yr = stats.rankdata(pheno.loc[samples_use].to_numpy(dtype=float), method="average")
                xc = xr - xr.mean(axis=1, keepdims=True)
                yc = yr - yr.mean()
                denom = np.sqrt((xc ** 2).sum(axis=1)) * math.sqrt(float((yc ** 2).sum()))
                with np.errstate(invalid="ignore", divide="ignore"):
                    rho = (xc @ yc) / denom
                mat[:, j] = np.where(np.isfinite(rho), np.clip(rho, -1, 1), 0.0)
            im = ax.imshow(mat, cmap=theme.diverging_cmap(), vmin=-1.0, vmax=1.0, aspect="auto",
                           interpolation="nearest")
            ax.set_xticks(range(len(var_specs)))
            ax.set_xticklabels([str(s["variable"]) for s in var_specs], rotation=35, ha="right")
            ax.set_yticks(range(len(heat_ids)))
            ax.set_yticklabels([str(symbols.get(g, g)) for g in heat_ids])
            if mat.size <= 300:
                for i in range(mat.shape[0]):
                    for j in range(mat.shape[1]):
                        ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center",
                                fontsize=theme.type_scale("annotation") - 1.5,
                                color="white" if abs(mat[i, j]) > 0.6 else theme.color("ink"))
            ax.set_title(f"{var}: correlation heatmap")
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label("Spearman rho")
        else:
            _placeholder(ax, "No genes available")
        entries.append(registry.figure(
            f"F_cont_{tok}_correlation_heatmap", fig,
            title=f"{var} correlation heatmap",
            caption=(f"{var} 最相关的前 {len(heat_ids)} 个基因与 {len(var_specs)} 个连续表型的 Spearman 相关热图。"),
            how_to="红色为正相关、蓝色为负相关；数值为 Spearman rho，可快速比较不同连续表型与同一组基因的关联方向。",
            method=method,
            params={"genes": heat_ids, "variables": [str(s["variable"]) for s in var_specs]},
        ))

    # lollipop top by FDR
    top_lab = cont["top"].head(20).copy()
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.6, max(3.6, 0.34 * max(len(top_lab), 1) + 1.2)))
        if len(top_lab):
            y = np.arange(len(top_lab))
            rho = pd.to_numeric(top_lab["effect_size"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
            direction = top_lab["direction"].astype(str).to_numpy()
            col = [theme.up_color() if d == "up" else theme.down_color() if d == "down" else theme.neutral_color()
                   for d in direction]
            ax.hlines(y, 0, rho, color=col, linewidth=1.4, alpha=0.85)
            ax.scatter(rho, y, color=col, s=theme.marker("point"), zorder=3,
                       edgecolors=theme.color("background"), linewidths=0.4)
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("axis"))
            ax.set_yticks(y)
            ax.set_yticklabels(top_lab["gene_name"].astype(str).tolist())
            ax.invert_yaxis()
            ax.set_xlabel("Spearman rho")
            ax.set_title(f"{var}: top correlated genes")
            ax.grid(axis="x", visible=True)
        else:
            _placeholder(ax, "No genes available")
        entries.append(registry.figure(
            f"F_cont_{tok}_lollipop", fig,
            title=f"{var} top gene correlation lollipop",
            caption=f"{var} 最相关的前 {len(top_lab)} 个基因的 Spearman rho，颜色表示相关方向与显著性。",
            how_to="每行一个基因；点相对 0 的位置表示 rho 的方向与大小，越靠上越显著。",
            method=method,
            params={"n_genes": int(len(top_lab))},
        ))

    pw = cont.get("pathway_assoc")
    if isinstance(pw, pd.DataFrame) and len(pw):
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(6.4, 4.8))
            eff = pd.to_numeric(pw["effect_size"], errors="coerce")
            pv = pd.to_numeric(pw["p_value"], errors="coerce")
            fin = np.isfinite(eff.to_numpy(dtype=float)) & np.isfinite(pv.to_numpy(dtype=float))
            pw_f = pw.loc[fin].copy()
            if len(pw_f):
                y = -np.log10(np.clip(pw_f["p_value"].to_numpy(dtype=float), 1e-300, 1.0))
                sig = pw_f["padj"].notna().to_numpy() & (pw_f["padj"].to_numpy(dtype=float) < alpha)
                col = np.where(sig & (pw_f["effect_size"].to_numpy(dtype=float) > 0), theme.up_color(),
                               np.where(sig, theme.down_color(), theme.color("neutral")))
                ax.scatter(pw_f["effect_size"].to_numpy(dtype=float), y, c=col, s=22, alpha=0.85,
                           edgecolors=theme.color("background"), linewidths=0.3)
                ax.axhline(-math.log10(alpha), color=theme.color("muted"), linestyle="--",
                           linewidth=theme.line_width("threshold"))
                ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("grid"))
                top_pw = pw_f.sort_values(["padj", "p_value"], kind="mergesort").head(6)
                for row in top_pw.itertuples(index=False):
                    label = str(row.term)
                    if len(label) > 28:
                        label = label[:27] + "..."
                    ax.annotate(label, (float(row.effect_size),
                                        -math.log10(max(float(row.p_value), 1e-300))),
                                xytext=(4, 3), textcoords="offset points",
                                fontsize=theme.type_scale("annotation") - 2.0, color=theme.color("ink"))
                ax.set_xlabel("Spearman rho")
                ax.set_ylabel("-log10(p-value)")
                ax.set_title(f"{var}: pathway score correlation")
                ax.grid(axis="y", visible=True)
            else:
                _placeholder(ax, "No finite pathway correlations")
            entries.append(registry.figure(
                f"F_cont_{tok}_pathway_correlation", fig,
                title=f"{var} pathway score correlation",
                caption=(f"{var} 连续表型与通路评分的 Spearman 相关火山图（{len(pw)} 个通路，"
                         f"FDR<{alpha} 显著 {int((pw['padj'] < alpha).sum())} 个）。"),
                how_to="每个点为一个通路评分；横轴为 rho，纵轴为 -log10(p)；右侧标签为最显著通路。",
                method="通路评分 = GMT 匹配基因（≥5 个）的逐基因 z 分数均值；Spearman 相关 + BH FDR。",
                params={"alpha": alpha, "n_pathways": int(len(pw))},
            ))
    return entries


def _fig_survival_figures(registry: _Registry, surv: dict[str, Any], alpha: float,
                          tok: str) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = []
    time_var = surv["time_variable"]
    event_var = surv["event_variable"]
    cox_top = surv["cox_top"]
    method = "单变量 Cox 比例风险模型（statsmodels PHReg，Efron ties；与 R survival::coxph 等价），BH FDR。"

    # forest plot
    with _plate() as plt:
        top_show = cox_top[np.isfinite(cox_top["hr"].to_numpy(dtype=float))].sort_values(
            ["p_value", "gene_id"], kind="mergesort").head(15)
        fig, ax = plt.subplots(figsize=(6.6, max(3.6, 0.36 * max(len(top_show), 1) + 1.3)))
        if len(top_show):
            y = np.arange(len(top_show))
            hr = top_show["hr"].to_numpy(dtype=float)
            lo = top_show["hr_ci_low"].to_numpy(dtype=float)
            hi = top_show["hr_ci_high"].to_numpy(dtype=float)
            coef = top_show["coef"].to_numpy(dtype=float)
            col = [theme.up_color() if c > 0 else theme.down_color() for c in coef]
            ax.hlines(y, lo, hi, color=col, linewidth=1.5)
            ax.scatter(hr, y, color=col, s=theme.marker("point"), zorder=3,
                       edgecolors=theme.color("background"), linewidths=0.4)
            ax.axvline(1.0, color=theme.color("spine"), linestyle="--", linewidth=theme.line_width("axis"))
            ax.set_xscale("log")
            ax.set_yticks(y)
            ax.set_yticklabels(top_show["gene_name"].astype(str).tolist())
            ax.invert_yaxis()
            ax.set_xlabel("Hazard ratio (95% CI, log scale)")
            ax.set_title(f"Cox HR forest plot: {time_var}")
            ax.grid(axis="x", visible=True)
        else:
            _placeholder(ax, "No Cox model results available")
        entries.append(registry.figure(
            f"F_surv_{tok}_cox_forest", fig,
            title="Univariate Cox forest plot",
            caption=(f"生存终点（{time_var}/{event_var}，n={surv['n_samples']}，事件数={surv['n_events']}）"
                     f"单变量 Cox 前 {len(top_show)} 个基因的 HR 与 95% CI。"),
            how_to="HR>1（朱红）提示表达越高风险越高，HR<1（蓝）提示保护；横线为 95% 置信区间，越远离 1 且不跨 1 越显著。",
            method=method,
            params={"time_variable": time_var, "event_variable": event_var, "n_events": surv["n_events"]},
        ))

    # cox volcano
    with _plate() as plt:
        fig, ax = plt.subplots(figsize=(6.2, 4.8))
        fin = cox_top[np.isfinite(cox_top["coef"].to_numpy(dtype=float)) &
                      np.isfinite(cox_top["p_value"].to_numpy(dtype=float))]
        if len(fin):
            x = fin["coef"].to_numpy(dtype=float)
            y = -np.log10(np.clip(fin["p_value"].to_numpy(dtype=float), 1e-300, 1.0))
            sig = fin["padj"].notna().to_numpy() & (fin["padj"].to_numpy(dtype=float) < alpha)
            col = np.where(sig & (x > 0), theme.up_color(),
                           np.where(sig & (x < 0), theme.down_color(), theme.neutral_color()))
            ax.scatter(x, y, c=col, s=22, alpha=0.85, edgecolors="none")
            ax.axhline(-math.log10(alpha), color=theme.color("muted"), linestyle="--",
                       linewidth=theme.line_width("threshold"))
            ax.axvline(0, color=theme.color("spine"), linewidth=theme.line_width("grid"))
            for row in fin.sort_values(["p_value", "gene_id"], kind="mergesort").head(5).itertuples(index=False):
                ax.annotate(str(row.gene_name), (float(row.coef),
                            -math.log10(max(float(row.p_value), 1e-300))),
                            xytext=(4, 3), textcoords="offset points",
                            fontsize=theme.type_scale("annotation") - 1.5, color=theme.color("ink"))
            ax.set_xlabel("Cox coefficient (log hazard ratio)")
            ax.set_ylabel("-log10(p-value)")
            ax.set_title(f"Cox association: {time_var}")
            ax.grid(axis="y", visible=True)
        else:
            _placeholder(ax, "No Cox model results available")
        entries.append(registry.figure(
            f"F_surv_{tok}_cox_volcano", fig,
            title="Univariate Cox volcano plot",
            caption=(f"单变量 Cox 关联火山图（{time_var}，n={surv['n_samples']}，事件数={surv['n_events']}），"
                     f"FDR<{alpha} 显著基因 {int((cox_top['padj'] < alpha).sum()) if 'padj' in cox_top else 0} 个。"),
            how_to="横轴为 Cox 系数（正=风险基因，负=保护基因），纵轴为 -log10(p)；朱红/蓝表示 FDR 显著的风险/保护基因。",
            method=method,
            params={"alpha": alpha, "n_genes": int(len(fin))},
        ))

    km_summary = surv.get("km_summary")
    logrank = surv.get("logrank")
    if km_summary is not None and logrank is not None and len(km_summary):
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(5.8, 4.6))
            colors = {"High_risk": theme.categorical(1), "Low_risk": theme.categorical(0)}
            for grp_name in ("High_risk", "Low_risk"):
                sub = km_summary[km_summary["risk_group"] == grp_name].sort_values("time", kind="mergesort")
                if len(sub) == 0:
                    continue
                ax.step(sub["time"], sub["survival"], where="post",
                        linewidth=theme.line_width("series"),
                        color=colors.get(grp_name, theme.color("neutral")),
                        label=f"{grp_name} (n={int(sub['n_at_risk'].iloc[0])})")
            lr = logrank.iloc[0]
            ax.set_xlabel(str(time_var))
            ax.set_ylabel("Survival probability")
            ax.set_ylim(0, 1.02)
            ax.set_title(f"Kaplan-Meier: {time_var} (log-rank p={_fmt(lr['p_value'], 2)})")
            ax.legend(loc="best", frameon=False, fontsize=theme.type_scale("annotation"))
            ax.grid(axis="y", visible=True)
            entries.append(registry.figure(
                f"F_surv_{tok}_km_curve", fig,
                title="Kaplan-Meier risk score curves",
                caption=(f"按 Cox 风险评分中位数分组（High/Low risk）的 Kaplan-Meier 曲线（{time_var}，"
                         f"事件数 {surv['n_events']}），log-rank p={_fmt(lr['p_value'], 3)}。"),
                how_to="横轴为随访时间，纵轴为生存概率；曲线下降越快预后越差；两条曲线分离程度用 log-rank 检验评估。",
                method="风险评分取 top Cox 基因线性预测值，按中位数分为高/低风险；Kaplan-Meier 估计与 log-rank 检验。",
                params={"time_variable": time_var, "event_variable": event_var,
                        "risk_genes": surv.get("risk_ids", [])},
            ))

    risk_df = surv.get("risk_scores")
    if risk_df is not None and len(risk_df):
        with _plate() as plt:
            fig, ax = plt.subplots(figsize=(5.8, 4.4))
            ev = risk_df["event"].to_numpy(dtype=float)
            ax.scatter(risk_df.loc[ev == 1, "risk_score"], risk_df.loc[ev == 1, "time"],
                       s=theme.marker("point_large"), color=theme.up_color(), alpha=0.85,
                       edgecolors=theme.color("background"), linewidths=0.4, label="Event")
            ax.scatter(risk_df.loc[ev == 0, "risk_score"], risk_df.loc[ev == 0, "time"],
                       s=theme.marker("point_large"), color=theme.down_color(), alpha=0.85,
                       edgecolors=theme.color("background"), linewidths=0.4, label="Censored")
            ax.axvline(float(np.median(risk_df["risk_score"])), color=theme.color("muted"),
                       linestyle="--", linewidth=theme.line_width("threshold"))
            ax.set_xlabel("Cox risk score (linear predictor)")
            ax.set_ylabel(str(time_var))
            ax.set_title(f"Risk score vs {time_var}")
            ax.legend(loc="best", frameon=False, fontsize=theme.type_scale("annotation"))
            ax.grid(visible=True)
            entries.append(registry.figure(
                f"F_surv_{tok}_risk_scatter", fig,
                title="Risk score distribution",
                caption=(f"Cox 风险评分与随访时间（{time_var}）及事件状态的关系（n={len(risk_df)}，事件数 {surv['n_events']}）；"
                         "虚线为中位数分割。"),
                how_to="横轴为风险评分，纵轴为随访时间；朱红为发生事件样本，蓝为删失样本；高风险区域事件更密集提示预后差。",
                method="风险评分 = 选定 Cox 基因表达 × 系数之和（线性预测值）。",
                params={"time_variable": time_var, "n_samples": int(len(risk_df))},
            ))
    return entries


def run_clinical(package: Path, ctx: dict[str, Any]) -> dict[str, Any]:
    """Detect clinical phenotypes and run grouping/continuous/survival associations."""
    package = Path(package)
    ctx = dict(ctx)
    if not ctx.get("differential") or not ctx.get("contrasts"):
        pkg_diff, pkg_contrasts = _package_differential(ctx)
        if not ctx.get("differential") and pkg_diff:
            ctx["differential"] = pkg_diff
        if not ctx.get("contrasts") and pkg_contrasts:
            ctx["contrasts"] = pkg_contrasts
    expr, reason = _prepare_expression(ctx)
    if expr is None:
        return _empty(reason)
    samples = [str(c) for c in expr.columns]
    symbols = _symbol_map(ctx, expr.index)
    meta = _metadata_for_samples(ctx, samples)
    detected = _detect_variables(ctx, meta, samples)
    inventory_df = detected["inventory"]
    grouping = detected["grouping"]
    continuous_vars = detected["continuous"]
    survival_pairs = detected["survival"]
    if not grouping and not continuous_vars and not survival_pairs:
        return _empty("未检测到可用的临床/表型变量（分组、连续或生存），跳过临床关联分析。")
    try:
        seed = int(ctx.get("seed", 123) or 123)
    except (TypeError, ValueError):
        seed = 123
    try:
        alpha = float(ctx.get("alpha", ALPHA))
    except (TypeError, ValueError):
        alpha = ALPHA
    alpha = min(max(alpha, 1e-6), 0.5)

    # primary grouping first (contrast variable > canonical names > metadata order)
    def _group_priority(item: dict[str, Any]) -> tuple[int, int]:
        name = str(item["variable"])
        lower = name.strip().lower()
        if lower in detected["contrast_vars"]:
            return (0, 0)
        if lower in {"treatment", "group", "condition", "genotype", "sex", "gender"}:
            return (1, 0 if lower == "treatment" else 1)
        return (2, 0)

    grouping_ordered = sorted(grouping, key=_group_priority) if grouping else []

    # pathway score matrix computed once (optional)
    pw_scores, pw_note = _pathway_score_matrix(ctx, expr, symbols, samples)

    notes: list[str] = []
    group_results: list[dict[str, Any]] = []
    skipped_grouping: list[dict[str, Any]] = []
    for gin in grouping_ordered:
        grp = _analyze_grouping(ctx, expr, symbols, gin["variable"], gin["values"],
                                gin["levels"], alpha, seed)
        if grp.get("skipped"):
            skipped_grouping.append({"variable": gin["variable"], "reason": grp.get("reason", "")})
            notes.append(grp.get("reason", ""))
            continue
        if pw_scores is not None:
            try:
                pw_expr = pw_scores.T.copy()
                pw_expr.index = pw_expr.index.astype(str)
                if grp["mode"] == "binary":
                    pw_base = _wilcoxon_all(pw_expr, grp["values"].reindex(pw_expr.columns),
                                            grp["group1"], grp["group2"])
                    pw_base["term"] = pw_base["gene_id"].astype(str)
                    pw_sig = pw_base["padj"] < alpha
                    pw_base["direction"] = np.where(pw_sig & (pw_base["delta_mean"] > 0), "up",
                                                    np.where(pw_sig & (pw_base["delta_mean"] < 0), "down", "ns"))
                    pw_base["effect_metric"] = "rank_biserial"
                    pw_base["method"] = "pathway mean z-score; Wilcoxon rank-sum (asymptotic, tie-corrected) + BH"
                    pw_table = pw_base[[
                        "term", "mean_group1", "mean_group2", "delta_mean", "effect_size",
                        "statistic", "p_value", "padj", "direction", "n_samples",
                        "effect_metric", "method",
                    ]].sort_values(["padj", "p_value", "term"], na_position="last", kind="mergesort").reset_index(drop=True)
                else:
                    pw_base = _kruskal_all(pw_expr, grp["values"].reindex(pw_expr.columns), grp["levels"])
                    pw_base["term"] = pw_base["gene_id"].astype(str)
                    pw_base["direction"] = np.where(pw_base["padj"] < alpha, "associated", "ns")
                    pw_base["effect_metric"] = "kruskal_epsilon_squared"
                    pw_base["method"] = "pathway mean z-score; Kruskal-Wallis (tie-corrected) + BH"
                    pw_table = pw_base[[
                        "term", "effect_size", "statistic", "p_value", "padj", "direction",
                        "n_samples", "effect_metric", "method",
                    ]].sort_values(["padj", "p_value", "term"], na_position="last", kind="mergesort").reset_index(drop=True)
                grp["pathway_assoc"] = pw_table if len(pw_table) else None
            except Exception as exc:  # noqa: BLE001 - optional pathway block
                notes.append(f"分组变量 {grp['var']} 的通路评分关联失败：{type(exc).__name__}: {exc}")
                grp["pathway_assoc"] = None
        else:
            grp["pathway_assoc"] = None
        group_results.append(grp)

    cont_results: list[dict[str, Any]] = []
    for cin in continuous_vars:
        cont = _analyze_continuous(expr, symbols, cin["variable"], cin["values"], alpha)
        if cont is None:
            notes.append(f"连续变量 {cin['variable']} 有效样本不足（<4），跳过。")
            continue
        if pw_scores is not None:
            try:
                pw_expr = pw_scores.T.copy()
                pw_expr.index = pw_expr.index.astype(str)
                pw_base = _spearman_all(pw_expr, cont["phenotype"].reindex(pw_expr.columns))
                pw_base["term"] = pw_base["gene_id"].astype(str)
                pw_sig = pw_base["padj"] < alpha
                pw_base["direction"] = np.where(pw_sig & (pw_base["effect_size"] > 0), "up",
                                                np.where(pw_sig & (pw_base["effect_size"] < 0), "down", "ns"))
                pw_base["effect_metric"] = "spearman_rho"
                pw_base["method"] = "pathway mean z-score; Spearman correlation (t approximation) + BH"
                pw_table = pw_base[[
                    "term", "effect_size", "statistic", "p_value", "padj", "direction",
                    "n_samples", "effect_metric", "method",
                ]].sort_values(["padj", "p_value", "term"], na_position="last", kind="mergesort").reset_index(drop=True)
                cont["pathway_assoc"] = pw_table if len(pw_table) else None
            except Exception as exc:  # noqa: BLE001
                notes.append(f"连续变量 {cont['var']} 的通路评分关联失败：{type(exc).__name__}: {exc}")
                cont["pathway_assoc"] = None
        else:
            cont["pathway_assoc"] = None
        cont_results.append(cont)

    surv_results: list[dict[str, Any]] = []
    skipped_survival: list[dict[str, Any]] = []
    for pair in survival_pairs:
        surv = _analyze_survival(expr, symbols, pair, alpha)
        if surv is None:
            skipped_survival.append({"time_variable": pair["time_variable"],
                                     "event_variable": pair["event_variable"]})
            notes.append(f"生存变量 {pair['time_variable']}/{pair['event_variable']} 有效样本或事件数不足，跳过。")
            continue
        surv_results.append(surv)

    if not group_results and not cont_results and not surv_results:
        return _empty("检测到表型列但有效分组/连续/生存数据不足，无法进行临床关联分析。")

    # ---- notes about missing analysis families --------------------------
    continuous_note = (
        "" if cont_results else "未检测到连续临床表型变量（或有效样本不足），连续表型分析跳过。"
    )
    if not survival_pairs:
        survival_note = "未检测到生存（time/event）临床变量，生存分析跳过。"
    elif not surv_results:
        survival_note = "生存变量有效样本或事件数不足，生存分析跳过。"
    else:
        survival_note = ""
    if continuous_note:
        notes.append(continuous_note)
    if survival_note:
        notes.append(survival_note)
    if not cont_results and not surv_results:
        notes.append("未检测到连续/生存临床变量，连续与生存分析跳过。")
    if pw_scores is None and pw_note:
        notes.append(pw_note)

    # ====================================================================
    # output directory, registry, tables and figures
    # ====================================================================
    out_dir = package / REL
    if out_dir.exists():
        shutil.rmtree(out_dir)
    registry = _Registry(package)
    used_tokens: set[str] = set()

    primary_grp = group_results[0] if group_results else None
    if primary_grp is not None:
        p_levels = ([primary_grp["group1"], primary_grp["group2"]]
                    if primary_grp["mode"] == "binary" else list(primary_grp["levels"]))
        p_counts = {lv: int((primary_grp["values"] == lv).sum()) for lv in p_levels}
        p_var: str | None = primary_grp["var"]
    else:
        p_levels, p_counts, p_var = [], {}, None
    _fig_phenotype_overview(registry, inventory_df, p_var, p_levels, p_counts)

    def _unique_tok(var: str) -> str:
        base = _safe_token(var)
        tok = base
        k = 2
        while tok in used_tokens:
            tok = f"{base}_{k}"
            k += 1
        used_tokens.add(tok)
        return tok

    # T01 phenotype inventory
    registry.table(
        "T01_phenotype_variables", inventory_df,
        title="Detected clinical phenotype variables",
        caption=(f"从 observations/samplesheet/groups 自动识别的 {len(inventory_df)} 个候选表型列及其角色："
                 f"分组 {len(grouping)} 个、连续 {len(continuous_vars)} 个、生存时间 {len(detected['survival'])} 对。"),
        method="列类型自动判定：样本 ID/技术列排除；可解析二值事件列归为生存事件；时间列归为生存时间；"
               "数值列 ≥5 个不同值归为连续表型，2–4 个离散值或 2–10 水平分类列归为分组表型。",
        params={"alpha": alpha, "seed": seed},
    )
    # T02 sample-level phenotype table
    usable_roles = {"grouping_binary", "grouping_multilevel", "continuous", "survival_time", "survival_event"}
    role_by_col = {str(r["variable"]): str(r["role"]) for _, r in inventory_df.iterrows()}
    keep_cols = [c for c in meta.columns if str(c) == "sample" or role_by_col.get(str(c)) in usable_roles]
    sample_meta = meta.loc[:, keep_cols].copy() if keep_cols else meta.loc[:, ["sample"]].copy()
    registry.table(
        "T02_phenotype_sample_table", sample_meta,
        title="Sample-level phenotype table",
        caption=f"纳入分析的样本级表型/分组/生存列（{len(sample_meta)} 个样本 × {max(len(sample_meta.columns) - 1, 0)} 个表型列），用于核对分组与缺失。",
        method="从 ctx observations/samplesheet/groups 对齐到表达矩阵样本顺序；仅保留被识别为可用的表型列。",
    )
    # pathway sample scores (once)
    if pw_scores is not None and len(pw_scores.columns):
        pw_sample_table = pd.concat([pd.DataFrame({"sample": pw_scores.index.astype(str)}),
                                     pw_scores.reset_index(drop=True)], axis=1)
        registry.table(
            "T_pathway_scores", pw_sample_table,
            title="Pathway scores per sample",
            caption=(f"由 ctx['gene_sets'] 首个可用 GMT 计算的通路评分矩阵（{len(pw_scores)} 个样本 × {pw_scores.shape[1]} 个通路；"
                     "每个通路为匹配基因（≥5）的逐基因 z 分数均值）。"),
            method="对每个基因按样本 z 标准化（ddof=1，零方差置 0），通路评分 = GMT 匹配基因 z 分数均值。",
            params={"max_pathway_sets": MAX_PATHWAY_SETS},
        )

    # ---- grouping tables + figures --------------------------------------
    for gi, grp in enumerate(group_results):
        var = grp["var"]
        tok = _unique_tok(var)
        grp["tok"] = tok
        mode = grp["mode"]
        summ = grp["summary_df"].iloc[0]
        reused_note = "复用 ctx['differential'] 标准差异结果" if grp.get("differential_reused") else "本模块向量化计算全基因检验"
        registry.table(
            f"T_group_{tok}_association_all", grp["assoc_sorted"].reset_index(drop=True),
            title=f"{var} gene association (all genes)",
            caption=(f"{var} 分组关联全基因表（{mode}，{grp['comparison']}）：检验 {int(summ['n_genes_tested'])} 个基因，"
                     f"FDR<{alpha} 显著 {int(summ['n_fdr_significant'])} 个；{reused_note}。"),
            method=_group_method_zh(grp),
            params={"alpha": alpha, "effect_metric": grp["effect_metric"],
                    "differential_reused": bool(grp.get("differential_reused"))},
        )
        registry.table(
            f"T_group_{tok}_association_top", grp["top"],
            title=f"{var} top associated genes",
            caption=(f"{var} 按 padj/p value 排序的前 {len(grp['top'])} 个关联基因，"
                     f"最显著基因为 {summ['top_gene_name']}（effect={_fmt(summ['top_gene_effect'])}, padj={_fmt(summ['min_padj'])}）。"),
            method=_group_method_zh(grp),
            params={"alpha": alpha, "effect_metric": grp["effect_metric"]},
        )
        registry.table(
            f"T_group_{tok}_association_top_effect", grp["top_effect"],
            title=f"{var} top genes by effect size",
            caption=f"{var} 按 |效应量| 排序的前 {len(grp['top_effect'])} 个基因（{_effect_label(grp['effect_metric'])}）。",
            method=_group_method_zh(grp),
            params={"effect_metric": grp["effect_metric"]},
        )
        summary_display = grp["summary_df"].copy()
        summary_display["method"] = _group_method_zh(grp)
        registry.table(
            f"T_group_{tok}_test_summary", summary_display,
            title=f"{var} association test summary",
            caption=(f"{var} 关联检验摘要：n={int(summ['n_samples'])}，显著 {int(summ['n_fdr_significant'])} 个"
                     f"（升高/正效应 {int(summ['n_up_in_target'])}，降低/负效应 {int(summ['n_down_in_target'])}）。"),
            method=_group_method_zh(grp),
            params={"alpha": alpha},
        )
        registry.table(
            f"T_group_{tok}_top_gene_group_stats", grp["top_stats"],
            title=f"{var} top gene group statistics",
            caption=f"{var} 前 {len(grp['top'])} 个关联基因（取前 {TOP_STATS_N}）在各组内的样本量、均值、标准差、中位数与四分位距。",
            method=_group_method_zh(grp),
        )
        registry.table(
            f"T_group_{tok}_top_genes_expression", grp["top_expr"],
            title=f"{var} top genes expression values",
            caption=f"{var} 前 {len(grp['top_expr_ids'])} 个关联基因在各样本中的原始表达与 z 分数（长表，{len(grp['top_expr'])} 行）。",
            method="表达取输入 vst/normalised 矩阵；z 分数在每个基因内跨样本计算（ddof=1）。",
        )
        if grp.get("roc_metrics") is not None:
            registry.table(
                f"T_group_{tok}_roc_metrics", grp["roc_metrics"],
                title=f"{var} marker ROC metrics",
                caption=(f"{var} 分组 ROC 指标：前 {len(grp['roc_curves'])} 个单基因表观 AUC 与多基因 logistic 模型"
                         f"交叉验证 AUC（n1={grp['n1']}, n2={grp['n2']}；小样本估计不稳定）。"),
                method="sklearn roc_auc_score/roc_curve；多基因模型为 StandardScaler+LogisticRegression 的分层 K 折"
                       "交叉验证 out-of-fold 预测；未见外部验证集。",
                params={"n1": grp["n1"], "n2": grp["n2"], "seed": seed},
            )
        if grp.get("roc_thresholds") is not None:
            registry.table(
                f"T_group_{tok}_roc_thresholds", grp["roc_thresholds"],
                title=f"{var} ROC Youden thresholds",
                caption=f"{var} 单基因 ROC 的 Youden 最优阈值、敏感度、特异度与方向（{len(grp['roc_thresholds'])} 行，n 较小时阈值不稳定）。",
                method="ROC 曲线按方向翻转后最大化 sensitivity + specificity - 1（Youden index）。",
            )
        if grp.get("signature_scores") is not None:
            registry.table(
                f"T_group_{tok}_signature_scores", grp["signature_scores"],
                title=f"{var} top-gene signature scores",
                caption=(f"{var} 每样本 top 基因签名评分（上 {int(grp['signature_scores']['n_up_genes'].iloc[0])} 个 / "
                         f"下 {int(grp['signature_scores']['n_down_genes'].iloc[0])} 个基因），{len(grp['signature_scores'])} 个样本。"),
                method="按 FDR/效应方向选 top 10 上/下调基因；逐基因 z 标准化后取均值差（上 - 下）。",
            )
        if grp.get("pathway_assoc") is not None and len(grp["pathway_assoc"]):
            pw_t = grp["pathway_assoc"]
            registry.table(
                f"T_group_{tok}_pathway_association", pw_t,
                title=f"{var} pathway score association",
                caption=(f"{var} 分组与通路评分关联表（{len(pw_t)} 个通路，FDR<{alpha} 显著 "
                         f"{int((pw_t['padj'] < alpha).sum())} 个）。"),
                method="通路评分 = GMT 匹配基因（≥5 个）的逐基因 z 分数均值；组间/连续关联检验 + Benjamini-Hochberg FDR。",
                params={"alpha": alpha},
            )
        primary_pca = None
        if gi == 0:
            pca_scores, pca_var = _pca_by_group(expr, grp["valid_samples"])
            primary_pca = {"scores": pca_scores, "variance": pca_var, "samples": grp["valid_samples"]}
        _fig_grouping_figures(registry, grp, expr, symbols, alpha, seed, tok, primary_pca=primary_pca)

    # ---- continuous tables + figures ------------------------------------
    for cont in cont_results:
        var = cont["var"]
        tok = _unique_tok(var)
        summ = cont["summary_df"].iloc[0]
        registry.table(
            f"T_cont_{tok}_association_all", cont["assoc_sorted"].reset_index(drop=True),
            title=f"{var} gene Spearman correlation (all genes)",
            caption=(f"{var} 连续表型全基因 Spearman 相关表：检验 {int(summ['n_genes_tested'])} 个基因，"
                     f"FDR<{alpha} 显著 {int(summ['n_fdr_significant'])} 个（正相关 {int(summ['n_positive'])}，"
                     f"负相关 {int(summ['n_negative'])}）。"),
            method=_cont_method_zh(),
            params={"alpha": alpha, "n_samples": int(summ["n_samples"])},
        )
        registry.table(
            f"T_cont_{tok}_association_top", cont["top"],
            title=f"{var} top correlated genes",
            caption=(f"{var} 按 padj/p value 排序的前 {len(cont['top'])} 个相关基因，"
                     f"最相关基因为 {summ['top_gene_name']}（rho={_fmt(summ['top_gene_effect'])}）。"),
            method=_cont_method_zh(),
            params={"alpha": alpha},
        )
        registry.table(
            f"T_cont_{tok}_association_top_effect", cont["top_effect"],
            title=f"{var} top genes by |rho|",
            caption=f"{var} 按 |Spearman rho| 排序的前 {len(cont['top_effect'])} 个基因。",
            method=_cont_method_zh(),
        )
        cont_summary_display = cont["summary_df"].copy()
        cont_summary_display["method"] = _cont_method_zh()
        registry.table(
            f"T_cont_{tok}_test_summary", cont_summary_display,
            title=f"{var} correlation test summary",
            caption=(f"{var} 连续表型相关分析摘要：n={int(summ['n_samples'])}，显著 {int(summ['n_fdr_significant'])} 个"
                     f"（正 {int(summ['n_positive'])}，负 {int(summ['n_negative'])}）。"),
            method=_cont_method_zh(),
            params={"alpha": alpha},
        )
        registry.table(
            f"T_cont_{tok}_top_genes_values", cont["top_values"],
            title=f"{var} top correlated gene values",
            caption=f"{var} 前 {len(cont['top_ids'])} 个相关基因的样本级表型值、表达值与 rho/p 长表（{len(cont['top_values'])} 行）。",
            method="表达取输入 vst/normalised；表型取数值列原始值。",
        )
        if cont.get("pathway_assoc") is not None and len(cont["pathway_assoc"]):
            pw_t = cont["pathway_assoc"]
            registry.table(
                f"T_cont_{tok}_pathway_association", pw_t,
                title=f"{var} pathway score correlation",
                caption=(f"{var} 连续表型与通路评分相关表（{len(pw_t)} 个通路，FDR<{alpha} 显著 "
                         f"{int((pw_t['padj'] < alpha).sum())} 个）。"),
                method="通路评分 = GMT 匹配基因（≥5 个）的逐基因 z 分数均值；组间/连续关联检验 + Benjamini-Hochberg FDR。",
                params={"alpha": alpha},
            )
        _fig_continuous_figures(registry, cont, expr, symbols, continuous_vars, alpha, tok)

    # ---- survival tables + figures --------------------------------------
    for surv in surv_results:
        time_var = surv["time_variable"]
        event_var = surv["event_variable"]
        tok = _unique_tok(f"{time_var}_{event_var}")
        screen = surv["screen"].copy()
        top_row = surv["cox_top"].iloc[0] if len(surv["cox_top"]) else None
        registry.table(
            f"T_surv_{tok}_cox_screening", screen,
            title=f"Cox score-test screening ({time_var})",
            caption=(f"单变量 Cox score test 全基因筛选表（时间={time_var}，事件={event_var}，"
                     f"n={surv['n_samples']}，事件数={surv['n_events']}，{len(screen)} 个基因）。"),
            method="单变量 Cox score test（Breslow 风险集，β=0 处得分与信息矩阵），p 值经 BH 校正；用于快速筛选。",
            params={"time_variable": time_var, "event_variable": event_var, "n_events": surv["n_events"]},
        )
        registry.table(
            f"T_surv_{tok}_cox_top", surv["cox_top"],
            title=f"Univariate Cox top genes ({time_var})",
            caption=(f"单变量 Cox 精确拟合（{surv['backend']}）前 {min(COX_REFIT_MAX, len(screen))} 个候选基因："
                     f"n={surv['n_samples']}，事件数={surv['n_events']}"
                     + (f"，最显著基因 {top_row['gene_name']}（HR={_fmt(top_row['hr'])}, padj={_fmt(top_row['padj'])}）"
                        if top_row is not None else "") + "。"),
            method=("对 screening 前 200 个基因用 statsmodels PHReg（Efron ties）拟合单变量 Cox，"
                    "给出 coef/se/z/HR/95%CI/Wald p 与 BH FDR；与 R survival::coxph 等价。"),
            params={"time_variable": time_var, "event_variable": event_var,
                    "n_events": surv["n_events"], "seed": seed},
        )
        if surv.get("risk_scores") is not None:
            registry.table(
                f"T_surv_{tok}_risk_scores", surv["risk_scores"],
                title=f"Cox risk scores ({time_var})",
                caption=(f"每样本 Cox 风险评分、风险分组（中位数分割）、随访时间与事件状态（风险基因："
                         f"{', '.join(surv.get('risk_ids', [])) or 'NA'}）。"),
                method="风险评分 = 显著/前列 Cox 基因表达 × 对应系数之和；按中位数分为 High/Low risk。",
                params={"risk_genes": surv.get("risk_ids", [])},
            )
        if surv.get("km_summary") is not None:
            registry.table(
                f"T_surv_{tok}_km_summary", surv["km_summary"],
                title=f"Kaplan-Meier estimates ({time_var})",
                caption=f"高/低风险组的 Kaplan-Meier 生存估计阶梯表（{len(surv['km_summary'])} 行）。",
                method="Kaplan-Meier 乘积极限估计；按风险组分别计算每个事件时间的生存概率与风险人数。",
            )
        if surv.get("logrank") is not None:
            registry.table(
                f"T_surv_{tok}_logrank", surv["logrank"],
                title=f"Log-rank test ({time_var})",
                caption=(f"高/低风险组 log-rank 检验结果（p={_fmt(surv['logrank'].iloc[0]['p_value'])}），"
                         "并给出两组中位生存时间。"),
                method="标准 log-rank 卡方检验（df=1）。",
            )
        _fig_survival_figures(registry, surv, alpha, tok)

    # ---- analysis summary table -----------------------------------------
    summary_rows: list[dict[str, Any]] = []
    for grp in group_results:
        summ = grp["summary_df"].iloc[0]
        summary_rows.append({
            "analysis": "grouping", "variable": grp["var"], "status": "ok",
            "comparison": grp["comparison"], "n_samples": int(summ["n_samples"]),
            "n_tests": int(summ["n_genes_tested"]),
            "n_significant": int(summ["n_fdr_significant"]),
            "top_feature_or_gene": str(summ["top_gene_name"]),
            "top_effect": float(summ["top_gene_effect"]),
            "min_padj": float(summ["min_padj"]),
            "note": _group_method_zh(grp),
        })
    for cont in cont_results:
        summ = cont["summary_df"].iloc[0]
        summary_rows.append({
            "analysis": "continuous", "variable": cont["var"], "status": "ok",
            "comparison": "spearman", "n_samples": int(summ["n_samples"]),
            "n_tests": int(summ["n_genes_tested"]),
            "n_significant": int(summ["n_fdr_significant"]),
            "top_feature_or_gene": str(summ["top_gene_name"]),
            "top_effect": float(summ["top_gene_effect"]),
            "min_padj": float(summ["min_padj"]), "note": _cont_method_zh(),
        })
    for surv in surv_results:
        cox_top = surv["cox_top"]
        best = cox_top.iloc[0] if len(cox_top) else None
        summary_rows.append({
            "analysis": "survival", "variable": f"{surv['time_variable']}/{surv['event_variable']}",
            "status": "ok", "comparison": "univariate_cox",
            "n_samples": surv["n_samples"], "n_tests": int(len(surv["screen"])),
            "n_significant": int((cox_top["padj"] < alpha).sum()) if "padj" in cox_top else 0,
            "top_feature_or_gene": str(best["gene_name"]) if best is not None else "",
            "top_effect": float(best["hr"]) if best is not None else float("nan"),
            "min_padj": float(best["padj"]) if best is not None else float("nan"),
            "note": surv["backend"],
        })
    for item in skipped_grouping:
        summary_rows.append({
            "analysis": "grouping", "variable": item["variable"], "status": "skipped",
            "comparison": "", "n_samples": 0, "n_tests": 0, "n_significant": 0,
            "top_feature_or_gene": "", "top_effect": float("nan"), "min_padj": float("nan"),
            "note": item["reason"],
        })
    if continuous_note:
        summary_rows.append({
            "analysis": "continuous", "variable": "", "status": "skipped",
            "comparison": "", "n_samples": 0, "n_tests": 0, "n_significant": 0,
            "top_feature_or_gene": "", "top_effect": float("nan"), "min_padj": float("nan"),
            "note": continuous_note,
        })
    if survival_note:
        summary_rows.append({
            "analysis": "survival", "variable": "", "status": "skipped",
            "comparison": "", "n_samples": 0, "n_tests": 0, "n_significant": 0,
            "top_feature_or_gene": "", "top_effect": float("nan"), "min_padj": float("nan"),
            "note": survival_note,
        })
    if not summary_rows:
        summary_rows.append({
            "analysis": "none", "variable": "", "status": "skipped", "comparison": "",
            "n_samples": 0, "n_tests": 0, "n_significant": 0, "top_feature_or_gene": "",
            "top_effect": float("nan"), "min_padj": float("nan"), "note": "无可用表型分析",
        })
    analysis_summary_df = pd.DataFrame(summary_rows)
    registry.table(
        "T03_analysis_summary", analysis_summary_df,
        title="Clinical association analysis summary",
        caption=(f"临床关联分析摘要表：分组 {len(group_results)} 个、连续 {len(cont_results)} 个、"
                 f"生存 {len(surv_results)} 个已运行；跳过/说明见 status 与 note 列。"),
        method="汇总各表型变量的检验数量、显著数量、首位基因与缺失分析族说明。",
        params={"alpha": alpha, "seed": seed},
    )

    # ---- summary dict ---------------------------------------------------
    n_sig_total = int(analysis_summary_df["n_significant"].sum())
    top_group = group_results[0] if group_results else None
    top_cont = cont_results[0] if cont_results else None
    top_surv = surv_results[0] if surv_results else None
    headline_parts = []
    if top_group is not None:
        srow = top_group["summary_df"].iloc[0]
        headline_parts.append(
            f"{top_group['var']} 分组关联：{int(srow['n_fdr_significant'])}/{int(srow['n_genes_tested'])} 个基因 FDR<{alpha}，"
            f"最显著 {srow['top_gene_name']}"
        )
    if top_cont is not None:
        crow = top_cont["summary_df"].iloc[0]
        headline_parts.append(
            f"{top_cont['var']} 连续相关：{int(crow['n_fdr_significant'])} 个显著，最相关 {crow['top_gene_name']}"
        )
    if top_surv is not None:
        best = top_surv["cox_top"].iloc[0] if len(top_surv["cox_top"]) else None
        if best is not None:
            headline_parts.append(f"{top_surv['time_variable']} Cox 最显著 {best['gene_name']}（HR={_fmt(best['hr'])}）")
    headline = "临床/表型关联：" + "；".join(headline_parts) if headline_parts else "临床/表型关联分析完成"
    detail_parts = list(notes[:3])
    value = 0.0
    if top_group is not None:
        try:
            value = max(value, abs(float(top_group["summary_df"].iloc[0]["top_gene_effect"])))
        except (TypeError, ValueError):
            pass
    if top_cont is not None:
        try:
            value = max(value, abs(float(top_cont["summary_df"].iloc[0]["top_gene_effect"])))
        except (TypeError, ValueError):
            pass
    if top_surv is not None and len(top_surv["cox_top"]):
        try:
            value = max(value, abs(float(top_surv["cox_top"].iloc[0]["coef"])))
        except (TypeError, ValueError):
            pass
    first_fig = registry.figures[0]["png"] if registry.figures else ""
    summary = {
        "status": "ok",
        "method": "自动表型识别 + 分组 Wilcoxon/Kruskal-Wallis（可复用 DESeq2 结果）+ Spearman 相关 + 单变量 Cox/KM",
        "n_samples": len(samples),
        "n_genes": int(expr.shape[0]),
        "alpha": alpha,
        "seed": seed,
        "group_variables": [g["var"] for g in group_results],
        "continuous_variables": [c["var"] for c in cont_results],
        "survival_variables": [f"{s['time_variable']}/{s['event_variable']}" for s in surv_results],
        "n_significant_total": n_sig_total,
        "grouping_analyses": [
            {
                "variable": g["var"], "comparison": g["comparison"], "mode": g["mode"],
                "n_genes_tested": int(g["summary_df"].iloc[0]["n_genes_tested"]),
                "n_fdr_significant": int(g["summary_df"].iloc[0]["n_fdr_significant"]),
                "top_gene": str(g["summary_df"].iloc[0]["top_gene_name"]),
                "differential_reused": bool(g.get("differential_reused")),
            } for g in group_results
        ],
        "continuous_analyses": [
            {
                "variable": c["var"],
                "n_genes_tested": int(c["summary_df"].iloc[0]["n_genes_tested"]),
                "n_fdr_significant": int(c["summary_df"].iloc[0]["n_fdr_significant"]),
                "top_gene": str(c["summary_df"].iloc[0]["top_gene_name"]),
                "top_rho": float(c["summary_df"].iloc[0]["top_gene_effect"]),
            } for c in cont_results
        ],
        "survival_analyses": [
            {
                "time_variable": s["time_variable"], "event_variable": s["event_variable"],
                "n_samples": s["n_samples"], "n_events": s["n_events"],
                "backend": s["backend"], "risk_genes": s.get("risk_ids", []),
            } for s in surv_results
        ],
        "phenotype_roles": inventory_df["role"].value_counts().to_dict(),
        "continuous_note": continuous_note,
        "survival_note": survival_note,
        "pathway_note": pw_note,
        "notes": notes,
        "note": " ".join([n for n in notes if n]) or "所有检测到的表型变量均已完成关联分析。",
        "headline": headline,
        "detail": "；".join(detail_parts),
        "value": value,
        "figure": first_fig,
        "n_figures": len(registry.figures),
        "n_tables": len(registry.tables),
    }

    manifest = {
        "schema": "omicsflow.clinical/1",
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



