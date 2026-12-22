"""Cell/gene QC with MAD adaptive thresholds and scrublet doublet detection."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .common import ScrnaError, set_seeds

MT_PATTERN = re.compile(r"^(MT-|mt-)")
RIBO_PATTERN = re.compile(r"^(RP[SL]\d|Rp[sl]\d)")
MAD_SCALE = 1.4826  # normal-consistent MAD scale (scipy median_abs_deviation scale="normal")


def _dense_vals(matrix) -> np.ndarray:
    if sp.issparse(matrix):
        return np.asarray(matrix.data, dtype=np.float64)
    return np.asarray(matrix, dtype=np.float64).ravel()


def compute_qc_metrics(adata, organism: str = "human") -> pd.DataFrame:
    """Per-cell QC metrics from raw counts (does not trust pre-existing obs columns)."""
    counts = adata.layers["counts"] if "counts" in adata.layers else adata.X
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    n_counts = np.asarray(counts.sum(axis=1)).ravel()
    n_genes = np.asarray((counts > 0).sum(axis=1)).ravel()
    var_names = np.asarray(adata.var_names.astype(str))
    mt_mask = np.array([bool(MT_PATTERN.match(g)) for g in var_names])
    ribo_mask = np.array([bool(RIBO_PATTERN.match(g)) for g in var_names])
    mt_counts = np.asarray(counts[:, mt_mask].sum(axis=1)).ravel() if mt_mask.any() else np.zeros(counts.shape[0])
    ribo_counts = np.asarray(counts[:, ribo_mask].sum(axis=1)).ravel() if ribo_mask.any() else np.zeros(counts.shape[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        pct_mt = np.where(n_counts > 0, 100.0 * mt_counts / n_counts, 0.0)
        pct_ribo = np.where(n_counts > 0, 100.0 * ribo_counts / n_counts, 0.0)
    return pd.DataFrame({
        "cell": adata.obs_names.astype(str),
        "n_feature": n_genes.astype(int),
        "n_count": n_counts.astype(float),
        "pct_mt": pct_mt.astype(float),
        "pct_ribo": pct_ribo.astype(float),
    }), bool(mt_mask.any()), bool(ribo_mask.any())


def mad_thresholds(values: np.ndarray, direction: str, k: float = 3.0) -> dict:
    """median +/- k*MAD on the raw metric scale (pre-registered rule, method note updated).

    MAD = 1.4826 * median(|x - median(x)|) (normal-consistent MAD, scipy scale='normal');
    the unscaled value is recorded as mad_raw. If MAD == 0, fall back to Q1/Q3 +/- 1.5*IQR
    and record fallback_iqr=True. Bounds are clamped at 0 for non-negative metrics.
    direction: 'lower' (remove below lower), 'upper' (remove above upper).
    """
    x = np.asarray(values, dtype=float)
    med = float(np.median(x))
    mad_raw = float(np.median(np.abs(x - med)))
    mad = MAD_SCALE * mad_raw  # normal-consistent MAD (scipy median_abs_deviation scale='normal')
    fallback = False
    lower = upper = None
    if mad_raw > 0:
        lower = med - k * mad
        upper = med + k * mad
    else:
        q1, q3 = np.percentile(x, [25, 75])
        iqr = float(q3 - q1)
        if iqr > 0:
            fallback = True
            lower = float(q1 - 1.5 * iqr)
            upper = float(q3 + 1.5 * iqr)
        else:
            fallback = True
            lower = upper = None
    clamped = False
    if lower is not None and lower < 0:
        lower = 0.0
        clamped = True
    return {
        "scale": "raw",
        "median": med,
        "mad_raw": mad_raw,
        "mad": mad,
        "mad_scale": MAD_SCALE,
        "k": k,
        "fallback_iqr": fallback,
        "clamped_at_zero": clamped,
        "lower_value": None if lower is None else float(lower),
        "upper_value": None if upper is None else float(upper),
        "direction": direction,
    }


def run_qc(adata, organism: str = "human", seed: int = 123, min_cells: int = 3,
           expected_doublet_rate: float = 0.06, batch_key: str | None = None,
           do_doublets: bool = True) -> tuple[object, dict, dict]:
    """Filter cells/genes and detect doublets.

    Returns (adata_filtered, qc_dict, tables) where tables holds per-cell QC, threshold and
    doublet tables for writing into 02.QC/.
    """
    set_seeds(seed)
    metrics, has_mt, has_ribo = compute_qc_metrics(adata, organism)
    warnings: list[dict] = []
    if not has_mt:
        warnings.append({
            "code": "W_NO_MT_GENES", "level": "yellow",
            "zh": "未在基因名中找到线粒体基因（MT-/mt-），线粒体比例未参与过滤。",
            "en": "No mitochondrial genes (MT-/mt-) found; mitochondrial fraction was not used for filtering.",
        })
    if not has_ribo:
        warnings.append({
            "code": "W_NO_RIBO_GENES", "level": "blue",
            "zh": "未在基因名中找到核糖体基因（RPS/RPL），核糖体比例记为 0。",
            "en": "No ribosomal genes (RPS/RPL) found; ribosomal fraction recorded as 0.",
        })

    th_nfeat = mad_thresholds(metrics["n_feature"].to_numpy(), "lower")
    th_ncount = mad_thresholds(metrics["n_count"].to_numpy(), "lower")
    th_mt = mad_thresholds(metrics["pct_mt"].to_numpy(), "upper") if has_mt else None
    th_ribo = mad_thresholds(metrics["pct_ribo"].to_numpy(), "upper") if has_ribo else None

    keep = np.ones(len(metrics), dtype=bool)
    details: dict = {}
    for name, th, values, direction in (
        ("n_feature", th_nfeat, metrics["n_feature"].to_numpy(), "lower"),
        ("n_count", th_ncount, metrics["n_count"].to_numpy(), "lower"),
        ("pct_mt", th_mt, metrics["pct_mt"].to_numpy(), "upper"),
    ):
        if th is None:
            continue
        x = values.astype(float)
        fail = np.zeros(len(metrics), dtype=bool)
        applied = False
        bound = th.get("lower_value" if direction == "lower" else "upper_value")
        if bound is not None and np.isfinite(bound):
            if direction == "lower":
                fail = x < bound
            else:
                fail = x > bound
            applied = True
        keep &= ~fail
        details[name] = {
            **{k: v for k, v in th.items() if k in ("scale", "median", "mad", "k", "fallback_iqr",
                                                      "clamped_at_zero", "lower_value", "upper_value", "direction")},
            "applied": applied,
            "n_failed": int(fail.sum()),
        }
    # ribosomal fraction is recorded but never used to remove cells
    if th_ribo is not None:
        details["pct_ribo"] = {
            **{k: v for k, v in th_ribo.items() if k in ("scale", "median", "mad", "k", "fallback_iqr",
                                                           "clamped_at_zero", "lower_value", "upper_value", "direction")},
            "applied": False, "n_failed": 0,
            "note": "ribosomal fraction recorded; not used for filtering",
        }
    fallback_metrics = [k for k, v in details.items() if v.get("fallback_iqr")]
    if fallback_metrics:
        warnings.append({
            "code": "W_MAD_ZERO_FALLBACK", "level": "yellow",
            "zh": f"以下指标的 MAD 为 0，阈值回退为 IQR 规则：{', '.join(fallback_metrics)}。",
            "en": f"MAD was 0 for {', '.join(fallback_metrics)}; threshold fell back to the IQR rule.",
        })

    metrics["pass_qc"] = keep
    n_cells_raw = int(adata.n_obs)
    n_genes_raw = int(adata.n_vars)
    adata = adata[keep].copy()
    n_cells_after_qc = int(adata.n_obs)

    # gene filter: expressed in >= min_cells cells
    counts = adata.layers["counts"]
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    gene_cells = np.asarray((counts > 0).sum(axis=0)).ravel()
    gene_keep = gene_cells >= min_cells
    adata = adata[:, gene_keep].copy()
    n_genes_filtered = int(adata.n_vars)

    # doublet detection on QC-passed cells (raw counts)
    doublet_table = pd.DataFrame({"cell": adata.obs_names.astype(str), "doublet_score": np.nan,
                                  "predicted_doublet": False})
    doublet_count = 0
    doublet_rate = 0.0
    doublet_status = "not_run"
    if do_doublets and adata.n_obs >= 50:
        try:
            import scanpy as sc
            tmp = adata[:, :].copy()
            tmp.X = sp.csr_matrix(tmp.layers["counts"]).astype(np.float32)
            sc.pp.scrublet(tmp, batch_key=batch_key if batch_key and batch_key in tmp.obs.columns
                           and tmp.obs[batch_key].nunique() > 1 else None,
                           expected_doublet_rate=expected_doublet_rate, random_state=seed, verbose=False)
            scores = tmp.obs["doublet_score"].astype(float).to_numpy() if "doublet_score" in tmp.obs else np.nan
            pred = tmp.obs["predicted_doublet"].astype(bool).to_numpy() if "predicted_doublet" in tmp.obs else np.zeros(tmp.n_obs, dtype=bool)
            doublet_table = pd.DataFrame({
                "cell": tmp.obs_names.astype(str),
                "doublet_score": scores,
                "predicted_doublet": pred,
            })
            doublet_count = int(pred.sum())
            doublet_rate = round(doublet_count / max(n_cells_after_qc, 1), 6)
            doublet_status = "scrublet"
            adata = adata[~pred].copy()
        except Exception as exc:  # noqa: BLE001 - scrublet failure must not abort the pipeline
            doublet_status = f"failed: {type(exc).__name__}"
            warnings.append({
                "code": "W_DOUBLET_SKIPPED", "level": "yellow",
                "zh": f"scrublet 双细胞检测失败（{type(exc).__name__}），未过滤双细胞；结果需谨慎。",
                "en": f"scrublet doublet detection failed ({type(exc).__name__}); no doublet filtering applied.",
            })
    elif do_doublets:
        doublet_status = "skipped_small"
        warnings.append({
            "code": "W_DOUBLET_SKIPPED", "level": "yellow",
            "zh": f"细胞数过少（{adata.n_obs} < 50），未运行 scrublet，未过滤双细胞。",
            "en": f"Too few cells ({adata.n_obs} < 50) for scrublet; no doublet filtering applied.",
        })

    pred_series = (doublet_table.set_index("cell")["predicted_doublet"]
                   .reindex(metrics["cell"]).fillna(False).astype(bool))
    metrics["pass_doublet"] = (~pred_series).to_numpy(dtype=bool)
    n_cells_filtered = int(adata.n_obs)

    qc = {
        "n_cells_raw": n_cells_raw,
        "n_cells_after_qc_filter": n_cells_after_qc,
        "n_cells_filtered": n_cells_filtered,
        "n_genes_raw": n_genes_raw,
        "n_genes_filtered": n_genes_filtered,
        "gene_filter_min_cells": int(min_cells),
        "mad_thresholds": details,
        "doublet_method": doublet_status,
        "doublet_count": int(doublet_count),
        "doublet_rate": doublet_rate,
        "has_mt_genes": has_mt,
        "has_ribo_genes": has_ribo,
        "warnings": warnings,
    }
    tables = {
        "cell_qc": metrics,
        "doublets": doublet_table,
        "thresholds": pd.DataFrame([
            {"metric": k, "direction": v.get("direction"), "median": v.get("median"),
             "mad": v.get("mad"), "lower_value": v.get("lower_value"),
             "upper_value": v.get("upper_value"), "fallback_iqr": v.get("fallback_iqr"),
             "applied": v.get("applied"), "n_failed": v.get("n_failed")}
            for k, v in details.items()
        ]),
    }
    return adata, qc, tables