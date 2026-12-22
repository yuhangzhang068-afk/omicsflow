"""WGCNA downstream module for bulk RNA-seq delivery (Epic V2-B, B5).

The heavy lifting (gene preselection, soft-threshold selection, ``WGCNA::blockwiseModules``,
module eigengenes, module-trait correlation, hub networks, figures and tables) is done by
``scripts/figures/rnaseq_wgcna.R``.  This module

* prepares the temporary inputs from ``ctx`` (expression matrix, numeric trait table,
  gene names, sample groups, optional gene sets and differential genes),
* runs the R script with the fixed seed,
* reads the manifest it produces and returns package-relative figure/table descriptors.

Outputs always land under ``<package>/8.WGCNA/`` (``figures/``, ``tables/``,
``manifest.json``).  If the inputs are too small or R/WGCNA fails, an empty result with
``skipped``/``error`` is returned instead of aborting the whole delivery.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

LEVEL = "8.WGCNA"
REPO_ROOT = Path(__file__).resolve().parents[1]
R_SCRIPT = REPO_ROOT / "scripts" / "figures" / "rnaseq_wgcna.R"
MIN_SAMPLES = 6
MIN_GENES = 50
DEFAULT_MAX_GENES = 3000
R_TIMEOUT = 600

_ID_COLUMNS = {"sample", "sample_id", "sampleid", "id", "bam", "fastq_1", "fastq_2"}
_PDF_DATE = re.compile(rb"/(CreationDate|ModDate)\s*\([^)]*\)")


def _empty(message: str, *, skipped: bool = True) -> dict[str, Any]:
    return {
        "family": "wgcna",
        "figures": [],
        "tables": [],
        "summary": {},
        "skipped": bool(skipped),
        "error": str(message),
    }


def _sanitize_trait(name: Any, used: set[str]) -> str:
    text = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).strip("_") or "trait"
    if re.match(r"^\d", text):
        text = f"t_{text}"
    candidate = text
    k = 2
    while candidate in used:
        candidate = f"{text}_{k}"
        k += 1
    used.add(candidate)
    return candidate


def _frame_indexed_by_sample(frame: Any, samples: list[str]) -> pd.DataFrame | None:
    if frame is None:
        return None
    if not isinstance(frame, pd.DataFrame):
        try:
            frame = pd.DataFrame(frame)
        except Exception:  # noqa: BLE001 - non-tabular metadata is ignored
            return None
    if frame.empty:
        return None
    sample_set = set(samples)
    out = frame.copy()
    sample_col = None
    for col in out.columns:
        if str(col).strip().lower() in {"sample", "sample_id", "sampleid"}:
            sample_col = col
            break
    if sample_col is not None:
        out[sample_col] = out[sample_col].astype(str)
        out = out.drop_duplicates(subset=[sample_col], keep="first")
        out = out.set_index(sample_col)
    else:
        out.index = out.index.astype(str)
    if len(sample_set & set(out.index.astype(str))) == 0:
        return None
    return out.reindex(samples)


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


def _values_for_variable(
    variable: str | None,
    groups: pd.Series | None,
    obs: pd.DataFrame | None,
    sheet: pd.DataFrame | None,
    samples: list[str],
) -> tuple[str | None, pd.Series | None]:
    candidates: list[tuple[str, pd.Series | None]] = []
    if variable:
        for frame in (obs, sheet):
            if frame is not None and variable in frame.columns:
                candidates.append((variable, frame[variable].reindex(samples)))
        if groups is not None and (groups.name == variable or variable in ("group", "groups", "treatment", "condition")):
            candidates.append((variable, groups))
        if not candidates and groups is not None:
            candidates.append((variable, groups))
    else:
        if groups is not None:
            name = str(groups.name) if groups.name is not None else "group"
            candidates.append((name, groups))
    for name, series in candidates:
        if series is not None and series.notna().any():
            return name, series.astype(str)
    if groups is not None:
        name = str(groups.name) if groups.name is not None else "group"
        return name, groups.astype(str)
    return None, None


def _infer_group_series(
    obs: pd.DataFrame | None,
    sheet: pd.DataFrame | None,
    samples: list[str],
) -> pd.Series | None:
    for frame in (obs, sheet):
        if frame is None:
            continue
        for col in frame.columns:
            if str(col).strip().lower() in _ID_COLUMNS:
                continue
            series = frame[col]
            if series.dtype == object or isinstance(series.dtype, pd.CategoricalDtype):
                cleaned = series.astype(str).reindex(samples)
                uniq = sorted(set(cleaned.dropna()))
                if 2 <= len(uniq) <= 20:
                    return pd.Series(cleaned.to_numpy(), index=samples, name=str(col))
    return None


def _build_traits(
    samples: list[str], ctx: dict[str, Any]
) -> tuple[pd.DataFrame | None, pd.DataFrame, str, str | None]:
    """Build the numeric trait table (sample x traits), groups table and primary trait."""
    obs = _frame_indexed_by_sample(ctx.get("observations"), samples)
    sheet = _frame_indexed_by_sample(ctx.get("samplesheet"), samples)
    groups = _align_series(ctx.get("groups"), samples)
    if groups is not None:
        if groups.name is None:
            groups.name = "group"
        groups = groups.astype(str)

    contrasts = [c for c in (ctx.get("contrasts") or []) if isinstance(c, dict)]
    primary_var: str | None = None
    primary_values: pd.Series | None = None
    if contrasts:
        first = contrasts[0]
        primary_var, primary_values = _values_for_variable(
            first.get("variable"), groups, obs, sheet, samples
        )
    if primary_values is None and groups is not None:
        primary_var = str(groups.name) if groups.name is not None else "group"
        primary_values = groups.astype(str)
    if primary_values is None:
        inferred = _infer_group_series(obs, sheet, samples)
        if inferred is not None:
            primary_values = inferred.astype(str)
            primary_var = str(inferred.name) if inferred.name is not None else "group"
            groups = primary_values.copy()

    used: set[str] = set()
    traits: dict[str, pd.Series] = {}
    group_frame = pd.DataFrame({"sample": samples}, index=samples)
    if primary_values is not None and primary_var is not None:
        vals = primary_values.reindex(samples).fillna("NA").astype(str)
        group_frame["group"] = vals
        if groups is None:
            groups = vals.copy()
            groups.name = primary_var
        levels: list[str] = []
        if contrasts:
            first = contrasts[0]
            for key in ("target", "reference"):
                lv = first.get(key)
                if lv is not None and str(lv) in set(vals):
                    if str(lv) not in levels:
                        levels.append(str(lv))
        for lv in sorted(set(vals)):
            if lv not in levels:
                levels.append(lv)
        if len(levels) >= 2:
            for lv in levels:
                name = _sanitize_trait(f"{primary_var}_{lv}", used)
                traits[name] = (vals == lv).astype(float)
        # Additional contrasts on other variables: target indicator columns.
        for contrast in contrasts[1:]:
            var = contrast.get("variable")
            _, values = _values_for_variable(var, groups, obs, sheet, samples)
            if values is None or var is None:
                continue
            target = contrast.get("target")
            if target is None:
                continue
            vals_c = values.reindex(samples).fillna("NA").astype(str)
            name = _sanitize_trait(f"{var}_{target}", used)
            if name not in traits:
                traits[name] = (vals_c == str(target)).astype(float)
    else:
        group_frame["group"] = "All"

    excluded = set(_ID_COLUMNS)
    for contrast in contrasts:
        if contrast.get("variable"):
            excluded.add(str(contrast["variable"]).strip().lower())
    if primary_var is not None:
        excluded.add(primary_var.strip().lower())
    if groups is not None and groups.name is not None:
        excluded.add(str(groups.name).strip().lower())
    for frame in (obs, sheet):
        if frame is None:
            continue
        for col in frame.columns:
            if str(col).strip().lower() in excluded:
                continue
            series = frame[col]
            if not pd.api.types.is_numeric_dtype(series):
                continue
            values = pd.to_numeric(series.reindex(samples), errors="coerce").astype(float)
            finite = values[np.isfinite(values)]
            if finite.nunique() < 2:
                continue
            name = _sanitize_trait(col, used)
            traits[name] = values

    if not traits:
        return None, group_frame, "", primary_var
    trait_df = pd.DataFrame({name: values.reindex(samples).to_numpy() for name, values in traits.items()},
                            index=pd.Index(samples, name="sample"))
    trait_df = trait_df.dropna(how="all")
    if trait_df.empty:
        return None, group_frame, "", primary_var
    primary_trait = list(trait_df.columns)[0]
    group_frame = group_frame.reset_index(drop=True)
    return trait_df, group_frame, primary_trait, primary_var


def _gene_name_map(ctx: dict[str, Any], gene_ids: list[str]) -> pd.Series:
    raw = ctx.get("gene_names")
    if isinstance(raw, pd.Series):
        series = raw.copy()
        series.index = series.index.astype(str)
        mapped = series.reindex(gene_ids)
    elif isinstance(raw, dict):
        mapped = pd.Series(raw).reindex(gene_ids)
    else:
        mapped = pd.Series(index=gene_ids, dtype=object)
    mapped = mapped.astype(object)
    missing = mapped.isna() | (mapped.astype(str).str.strip() == "") | (mapped.astype(str) == "nan")
    mapped[missing] = pd.Series(gene_ids, index=gene_ids)[missing]
    return mapped.astype(str)


def _wgcna_params(ctx: dict[str, Any]) -> dict[str, Any]:
    merged: dict[str, Any] = {}
    for key in ("wgcna_params", "wgcna"):
        val = ctx.get(key)
        if isinstance(val, dict):
            merged.update(val)
    aliases = {
        "max_genes": ("max_genes", "wgcna_max_genes"),
        "min_module_size": ("min_module_size",),
        "merge_cut_height": ("merge_cut_height",),
        "deep_split": ("deep_split",),
        "power": ("power",),
        "network_type": ("network_type",),
        "cor_type": ("cor_type",),
        "rsq_cut": ("rsq_cut",),
        "hub_top_n": ("hub_top_n",),
        "edge_top_n": ("edge_top_n",),
    }
    params: dict[str, Any] = {"max_genes": int(merged.get("max_genes", ctx.get("max_genes", DEFAULT_MAX_GENES)) or DEFAULT_MAX_GENES)}
    for canonical, names in aliases.items():
        if canonical in merged and merged[canonical] is not None:
            params[canonical] = merged[canonical]
            continue
        for alias in names:
            if alias in ctx and ctx[alias] is not None:
                params[canonical] = ctx[alias]
                break
    if "max_genes" in params:
        try:
            params["max_genes"] = max(10, int(params["max_genes"]))
        except (TypeError, ValueError):
            params["max_genes"] = DEFAULT_MAX_GENES
    for key in ("min_module_size", "deep_split", "hub_top_n", "edge_top_n"):
        if key in params:
            try:
                params[key] = int(params[key])
            except (TypeError, ValueError):
                params.pop(key, None)
    for key in ("merge_cut_height", "rsq_cut"):
        if key in params:
            try:
                params[key] = float(params[key])
            except (TypeError, ValueError):
                params.pop(key, None)
    if "power" in params:
        try:
            params["power"] = int(params["power"])
        except (TypeError, ValueError):
            params.pop("power", None)
    for key in ("network_type", "cor_type"):
        if key in params:
            params[key] = str(params[key])
    return params


def _gene_sets_text(ctx: dict[str, Any]) -> str | None:
    raw = ctx.get("gene_sets")
    if raw is None and isinstance(ctx.get("wgcna"), dict):
        raw = ctx["wgcna"].get("gene_sets")
    if raw is None:
        return None
    if isinstance(raw, (str, Path)):
        path = Path(raw)
        if path.is_file():
            return path.read_text(encoding="utf-8")
        return None
    if isinstance(raw, dict):
        gmt_paths = [Path(v) for v in raw.values()
                     if isinstance(v, (str, Path)) and Path(v).is_file() and str(v).lower().endswith(".gmt")]
        if gmt_paths:
            chosen = [p for p in gmt_paths if "hallmark" in p.name.lower()] or gmt_paths[:1]
            gmt_lines: list[str] = []
            for gmt in chosen:
                gmt_lines.extend(line for line in gmt.read_text(encoding="utf-8").splitlines() if line.strip())
            return ("\n".join(gmt_lines) + "\n") if gmt_lines else None
    lines: list[str] = []
    if isinstance(raw, dict):
        items = list(raw.items())
    elif isinstance(raw, (list, tuple)):
        items = []
        for item in raw:
            if isinstance(item, dict):
                name = item.get("name") or item.get("id") or item.get("term")
                genes = item.get("genes") or item.get("gene_ids") or item.get("members")
                if name is not None and genes is not None:
                    items.append((name, genes))
            elif isinstance(item, (list, tuple)) and len(item) == 2:
                items.append((item[0], item[1]))
    else:
        return None
    for name, genes in items:
        if isinstance(genes, str):
            genes = [g for g in re.split(r"[,\s;]+", genes) if g]
        genes = [str(g) for g in (genes or []) if str(g).strip()]
        if not genes:
            continue
        term = re.sub(r"[\t\r\n]+", " ", str(name)).strip() or "gene_set"
        lines.append("\t".join([term, "na"] + genes))
    if not lines:
        return None
    return "\n".join(lines) + "\n"


def _find_col(columns: list[Any], candidates: tuple[str, ...]) -> Any | None:
    lookup = {str(col).strip().lower(): col for col in columns}
    for cand in candidates:
        if cand.lower() in lookup:
            return lookup[cand.lower()]
    return None


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def _explicit_deg_tables(ctx: dict[str, Any]) -> dict[str, pd.DataFrame]:
    found: dict[str, pd.DataFrame] = {}
    raw_candidates = [ctx.get("differential"), ctx.get("differential_tables"), ctx.get("de_results")]
    for raw in raw_candidates:
        if raw is None:
            continue
        if isinstance(raw, dict):
            for key, value in raw.items():
                frame = _frame_from_value(value)
                if frame is not None and _find_col(list(frame.columns), ("gene_id", "gene", "feature_id", "id")) is not None:
                    found.setdefault(str(key), frame)
        elif isinstance(raw, (list, tuple)):
            for item in raw:
                if isinstance(item, dict) and not isinstance(item, pd.DataFrame):
                    ident = item.get("id") or item.get("contrast")
                    frame = _frame_from_value(item.get("table") or item.get("frame") or item.get("path"))
                    if ident and frame is not None:
                        found.setdefault(str(ident), frame)
                    continue
                frame = _frame_from_value(item)
                if frame is not None:
                    cid = _find_col(list(frame.columns), ("contrast", "contrast_id", "id"))
                    if cid is not None and frame[cid].nunique() >= 1:
                        for ident, sub in frame.groupby(frame[cid].astype(str)):
                            found.setdefault(str(ident), sub.copy())
                    else:
                        found.setdefault("__single__", frame)
        elif isinstance(raw, pd.DataFrame):
            frame = raw
            cid = _find_col(list(frame.columns), ("contrast", "contrast_id"))
            if cid is not None and frame[cid].nunique() >= 1:
                for ident, sub in frame.groupby(frame[cid].astype(str)):
                    found.setdefault(str(ident), sub.copy())
            else:
                found.setdefault("__single__", frame)
        else:
            frame = _frame_from_value(raw)
            if frame is not None:
                found.setdefault("__single__", frame)
    return found


def _frame_from_value(value: Any) -> pd.DataFrame | None:
    if isinstance(value, pd.DataFrame):
        return value
    if isinstance(value, (str, Path)):
        path = Path(value)
        if path.is_file():
            try:
                return pd.read_csv(path, sep="\t")
            except Exception:  # noqa: BLE001
                return None
    if isinstance(value, dict):
        try:
            return pd.DataFrame(value)
        except Exception:  # noqa: BLE001
            return None
    return None


def _extract_deg_from_frame(
    frame: pd.DataFrame, alpha: float, lfc_threshold: float
) -> tuple[pd.DataFrame, int, int]:
    cols = list(frame.columns)
    gene_col = _find_col(cols, ("gene_id", "gene", "feature_id", "id"))
    if gene_col is None:
        return pd.DataFrame(columns=["gene_id", "log2FC", "pvalue", "padj"]), 0, 0
    lfc_col = _find_col(cols, ("log2foldchange", "log2fc", "logfc", "lfc"))
    p_col = _find_col(cols, ("pvalue", "p_value", "pval", "p"))
    q_col = _find_col(cols, ("padj", "qvalue", "q_value", "fdr", "adj_p", "adjp"))
    sig_col = _find_col(cols, ("significant", "is_significant", "sig"))
    name_col = _find_col(cols, ("gene_name", "symbol", "name"))
    out = pd.DataFrame({"gene_id": frame[gene_col].astype(str).to_numpy()})
    out["gene_name"] = frame[name_col].astype(str).to_numpy() if name_col is not None else out["gene_id"]
    out["log2FC"] = pd.to_numeric(frame[lfc_col], errors="coerce").to_numpy() if lfc_col is not None else np.nan
    out["pvalue"] = pd.to_numeric(frame[p_col], errors="coerce").to_numpy() if p_col is not None else np.nan
    if q_col is not None:
        out["padj"] = pd.to_numeric(frame[q_col], errors="coerce").to_numpy()
    else:
        p = out["pvalue"].to_numpy(dtype=float)
        finite_mask = np.isfinite(p)
        padj = np.full(len(out), np.nan)
        if finite_mask.any():
            padj[finite_mask] = _bh_adjust(p[finite_mask])
        out["padj"] = padj
    if sig_col is not None:
        raw = frame[sig_col]
        if raw.dtype == bool:
            sig = raw.to_numpy()
        else:
            sig = raw.astype(str).str.strip().str.lower().isin({"true", "1", "yes", "t"})
    else:
        with np.errstate(invalid="ignore"):
            sig = (out["padj"].to_numpy(dtype=float) < alpha) & (
                np.abs(out["log2FC"].to_numpy(dtype=float)) >= lfc_threshold
            )
    sig = np.asarray(sig, dtype=bool)
    tested = np.isfinite(out["padj"].to_numpy(dtype=float)) | np.isfinite(out["pvalue"].to_numpy(dtype=float))
    deg = out.loc[sig].copy()
    deg = deg.sort_values(["padj", "gene_id"], kind="mergesort")
    return deg, int(tested.sum()), int(len(deg))


def _compute_deg(
    ctx: dict[str, Any],
    vst: pd.DataFrame,
    samples: list[str],
    gene_names: pd.Series,
    alpha: float,
    lfc_threshold: float,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], str]:
    contrasts = [c for c in (ctx.get("contrasts") or []) if isinstance(c, dict)]
    obs = _frame_indexed_by_sample(ctx.get("observations"), samples)
    sheet = _frame_indexed_by_sample(ctx.get("samplesheet"), samples)
    groups = _align_series(ctx.get("groups"), samples)
    if groups is not None:
        groups = groups.astype(str)

    explicit = _explicit_deg_tables(ctx)
    rows: list[dict[str, Any]] = []
    summary: list[dict[str, Any]] = []
    if not contrasts:
        return rows, summary, "ctx 未提供 contrasts，未计算差异基因与模块交集。"

    for contrast in contrasts:
        cid = str(contrast.get("id") or "_".join(
            str(contrast.get(k, "")) for k in ("variable", "reference", "target")
        ) or "contrast")
        frame = explicit.get(cid)
        if frame is None:
            frame = explicit.get("__single__")
        if frame is not None:
            deg, n_tested, n_sig = _extract_deg_from_frame(frame, alpha, lfc_threshold)
            method = "ctx_differential_table"
            if len(deg):
                for _, rec in deg.iterrows():
                    rows.append({
                        "contrast": cid,
                        "gene_id": str(rec["gene_id"]),
                        "gene_name": gene_names.get(str(rec["gene_id"]), str(rec["gene_id"])),
                        "log2FC": float(rec["log2FC"]) if pd.notna(rec["log2FC"]) else float("nan"),
                        "pvalue": float(rec["pvalue"]) if pd.notna(rec["pvalue"]) else float("nan"),
                        "padj": float(rec["padj"]) if pd.notna(rec["padj"]) else float("nan"),
                    })
            summary.append({
                "contrast": cid, "method": method, "n_tested": n_tested,
                "n_significant": n_sig, "alpha": alpha, "lfc_threshold": lfc_threshold,
            })
            continue

        ref = contrast.get("reference")
        tgt = contrast.get("target")
        var = contrast.get("variable")
        _, values = _values_for_variable(var, groups, obs, sheet, samples)
        if values is None or ref is None or tgt is None:
            continue
        values = values.reindex(samples).astype(str)
        target_samples = [s for s in samples if values.get(s) == str(tgt)]
        reference_samples = [s for s in samples if values.get(s) == str(ref)]
        if len(target_samples) < 2 or len(reference_samples) < 2:
            continue
        try:
            from scipy import stats  # noqa: PLC0415
        except Exception:  # noqa: BLE001
            return rows, summary, "scipy 不可用，未计算差异基因交集。"
        tgt_mat = vst[target_samples].to_numpy(dtype=float)
        ref_mat = vst[reference_samples].to_numpy(dtype=float)
        with np.errstate(invalid="ignore", divide="ignore"):
            lfc = np.nanmean(tgt_mat, axis=1) - np.nanmean(ref_mat, axis=1)
        finite = np.isfinite(lfc)
        if finite.sum() == 0:
            continue
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ttest = stats.ttest_ind(tgt_mat[finite], ref_mat[finite], axis=1,
                                    equal_var=False, nan_policy="omit")
        pvals = np.asarray(ttest.pvalue, dtype=float)
        pvals[~np.isfinite(pvals)] = 1.0
        padj = _bh_adjust(pvals)
        gene_ids_finite = np.asarray(vst.index.astype(str))[finite]
        lfc_finite = lfc[finite]
        sig_mask = (padj < float(alpha)) & (np.abs(lfc_finite) >= float(lfc_threshold))
        n_tested = int(finite.sum())
        n_sig = int(sig_mask.sum())
        for idx in np.flatnonzero(sig_mask):
            gid = str(gene_ids_finite[idx])
            rows.append({
                "contrast": cid,
                "gene_id": gid,
                "gene_name": str(gene_names.get(gid, gid)),
                "log2FC": float(lfc_finite[idx]),
                "pvalue": float(pvals[idx]),
                "padj": float(padj[idx]),
            })
        summary.append({
            "contrast": cid, "method": "welch_t_test", "n_tested": n_tested,
            "n_significant": n_sig, "alpha": alpha, "lfc_threshold": lfc_threshold,
        })

    if not summary:
        return rows, summary, "对比的分组样本不足，未计算模块-差异基因交集。"
    rows.sort(key=lambda r: (r["contrast"], r["padj"], r["gene_id"]))
    return rows, summary, ""


def _sanitize_pdf(path: Path) -> None:
    try:
        data = path.read_bytes()
    except OSError:
        return
    cleaned = _PDF_DATE.sub(lambda m: b" " * len(m.group(0)), data)
    if cleaned != data:
        try:
            path.write_bytes(cleaned)
        except OSError:
            pass


def _rebase_path(path: Any, out_dir: Path, package: Path) -> str:
    raw = str(path or "").replace("\\", "/").lstrip("/")
    if raw.startswith(LEVEL + "/"):
        return raw
    candidate = out_dir / raw
    try:
        rel = candidate.relative_to(package).as_posix()
        if rel.startswith(LEVEL + "/"):
            return rel
    except ValueError:
        pass
    return f"{LEVEL}/{raw.lstrip('./')}"


def _figure_entry(item: dict[str, Any], out_dir: Path, package: Path) -> dict[str, Any]:
    png = _rebase_path(item.get("png") or item.get("file_png") or "", out_dir, package)
    pdf_raw = item.get("pdf") or item.get("file_pdf")
    pdf = _rebase_path(pdf_raw, out_dir, package) if pdf_raw else png[:-4] + ".pdf" if png.endswith(".png") else png
    params = item.get("params")
    if params is None:
        params = {}
    return {
        "id": str(item.get("id", "")),
        "title": str(item.get("title", "") or ""),
        "caption": str(item.get("caption") or item.get("caption_zh") or ""),
        "how_to": str(item.get("how_to") or item.get("how_to_zh") or item.get("how_to_read_zh") or ""),
        "png": png,
        "pdf": pdf,
        "method": str(item.get("method", "") or ""),
        "params": params if isinstance(params, dict) else {"value": params},
    }


def _table_entry(item: dict[str, Any], out_dir: Path, package: Path) -> dict[str, Any]:
    path = _rebase_path(item.get("path") or item.get("file") or "", out_dir, package)
    columns = item.get("columns", 0)
    if isinstance(columns, (list, tuple)):
        columns = len(columns)
    try:
        columns_int = int(columns)
    except (TypeError, ValueError):
        columns_int = 0
    try:
        rows_int = int(item.get("rows", 0))
    except (TypeError, ValueError):
        rows_int = 0
    return {
        "id": str(item.get("id", "")),
        "path": path,
        "title": str(item.get("title", "") or ""),
        "caption": str(item.get("caption") or item.get("caption_zh") or ""),
        "rows": rows_int,
        "columns": columns_int,
    }


def run_wgcna(package: Path, ctx: dict[str, Any]) -> dict[str, Any]:
    """Run WGCNA on ``ctx['vst']`` and write figures/tables under ``package/8.WGCNA/``."""
    package = Path(package).resolve()
    out_dir = package / LEVEL

    vst = ctx.get("vst")
    if not isinstance(vst, pd.DataFrame) or vst.empty:
        return _empty("ctx['vst'] 缺失或为空，跳过 WGCNA。")
    samples = [str(s) for s in vst.columns]
    vst = vst.copy()
    vst.index = vst.index.astype(str)
    vst.columns = samples
    if len(samples) < MIN_SAMPLES:
        return _empty(f"样本数 {len(samples)} < {MIN_SAMPLES}，样本不足，跳过 WGCNA。")
    numeric_vst = vst.apply(pd.to_numeric, errors="coerce")
    numeric_vst = numeric_vst.dropna(how="all")
    if len(numeric_vst) < MIN_GENES:
        return _empty(f"基因数 {len(numeric_vst)} < {MIN_GENES}，基因不足，跳过 WGCNA。")
    vst = numeric_vst

    rscript = shutil.which("Rscript")
    if rscript is None:
        return _empty("未找到 Rscript，跳过 WGCNA。")
    if not R_SCRIPT.is_file():
        return _empty("WGCNA R 脚本缺失，跳过 WGCNA。")

    traits_df, groups_df, primary_trait, _ = _build_traits(samples, ctx)
    if traits_df is None or traits_df.shape[1] == 0:
        return _empty("没有可用的数值性状（分组编码或表型列），跳过 WGCNA。")

    params = _wgcna_params(ctx)
    gene_names = _gene_name_map(ctx, list(vst.index))
    try:
        alpha = float(ctx.get("alpha", 0.1))
    except (TypeError, ValueError):
        alpha = 0.1
    try:
        lfc_threshold = float(ctx.get("lfc_threshold", 1.0))
    except (TypeError, ValueError):
        lfc_threshold = 1.0
    try:
        seed = int(ctx.get("seed", 123))
    except (TypeError, ValueError):
        seed = 123

    deg_rows, deg_summary, deg_note = _compute_deg(
        ctx, vst, samples, gene_names, alpha, lfc_threshold
    )
    gene_sets_text = _gene_sets_text(ctx)

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    repo_root = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(prefix="omicsflow_wgcna_") as tmp_name:
        tmp = Path(tmp_name)
        vst_path = tmp / "vst.tsv"
        traits_path = tmp / "traits.tsv"
        out_df = vst.copy()
        out_df.index.name = "gene_id"
        out_df.to_csv(vst_path, sep="\t", index_label="gene_id")
        trait_df = traits_df.copy()
        trait_df.index.name = "sample"
        trait_df.reset_index().to_csv(traits_path, sep="\t", index=False)
        pd.DataFrame({
            "gene_id": gene_names.index.astype(str),
            "gene_name": gene_names.to_numpy(),
        }).to_csv(tmp / "gene_names.tsv", sep="\t", index=False)
        groups_df.to_csv(tmp / "groups.tsv", sep="\t", index=False)
        (tmp / "wgcna_params.json").write_text(
            json.dumps(params, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        if gene_sets_text is not None:
            (tmp / "gene_sets.gmt").write_text(gene_sets_text, encoding="utf-8")
        if deg_summary:
            pd.DataFrame(deg_rows, columns=["contrast", "gene_id", "gene_name", "log2FC", "pvalue", "padj"]).to_csv(
                tmp / "deg_genes.tsv", sep="\t", index=False
            )
            pd.DataFrame(deg_summary).to_csv(tmp / "deg_summary.tsv", sep="\t", index=False)
        profile = tmp / "r_profile.R"
        profile.write_text("options(stringsAsFactors = FALSE)\n", encoding="utf-8")
        env = dict(os.environ)
        env["OMICSFLOW_ROOT"] = str(repo_root)
        env["R_PROFILE_USER"] = str(profile)
        env["R_ENVIRON_USER"] = str(tmp / "Renviron.empty")
        env.setdefault("SOURCE_DATE_EPOCH", "1767225600")
        try:
            proc = subprocess.run(
                [rscript, str(R_SCRIPT), str(vst_path), str(traits_path), str(out_dir), str(seed)],
                cwd=str(repo_root), env=env, capture_output=True, text=True, timeout=R_TIMEOUT,
            )
        except subprocess.TimeoutExpired:
            shutil.rmtree(out_dir, ignore_errors=True)
            return _empty(f"WGCNA R 脚本运行超时（>{R_TIMEOUT}s）。")
        except Exception as exc:  # noqa: BLE001
            shutil.rmtree(out_dir, ignore_errors=True)
            return _empty(f"WGCNA R 脚本调用失败：{exc}")

    if proc.returncode != 0:
        message = (proc.stderr or proc.stdout or "").strip()
        message = message.replace(str(repo_root), "<repo>").replace(str(tmp_name), "<tmp>")
        shutil.rmtree(out_dir, ignore_errors=True)
        return _empty("WGCNA R 脚本失败：" + message[-800:])

    manifest_path = out_dir / "manifest.json"
    if not manifest_path.is_file():
        shutil.rmtree(out_dir, ignore_errors=True)
        return _empty("WGCNA R 脚本未生成 manifest.json。")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return _empty(f"WGCNA manifest.json 无法解析：{exc}")
    if not isinstance(manifest, dict):
        return _empty("WGCNA manifest.json 格式不正确。")

    # Normalise PDF metadata once more in Python (defensive; R already strips timestamps).
    fig_dir = out_dir / "figures"
    if fig_dir.is_dir():
        for pdf in sorted(fig_dir.glob("*.pdf")):
            _sanitize_pdf(pdf)

    figures = [
        _figure_entry(item, out_dir, package)
        for item in manifest.get("figures", []) if isinstance(item, dict)
    ]
    tables = [
        _table_entry(item, out_dir, package)
        for item in manifest.get("tables", []) if isinstance(item, dict)
    ]

    # Rebase the on-disk manifest to package-relative paths and keep it deterministic.
    for raw_item, entry in zip(manifest.get("figures", []), figures):
        if isinstance(raw_item, dict):
            raw_item["png"] = entry["png"]
            raw_item["pdf"] = entry["pdf"]
    for raw_item, entry in zip(manifest.get("tables", []), tables):
        if isinstance(raw_item, dict):
            raw_item["path"] = entry["path"]
    summary = dict(manifest.get("summary") or {})
    summary["n_figures"] = len(figures)
    summary["n_tables"] = len(tables)
    summary["primary_trait"] = summary.get("primary_trait") or primary_trait
    summary["gene_sets_provided"] = gene_sets_text is not None
    summary["deg_intersection_provided"] = bool(deg_summary)
    if deg_note:
        summary["deg_intersection_note"] = deg_note
    manifest["summary"] = summary
    manifest["figures"] = manifest.get("figures", [])
    manifest["tables"] = manifest.get("tables", [])
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    return {
        "family": "wgcna",
        "figures": figures,
        "tables": tables,
        "summary": summary,
    }
