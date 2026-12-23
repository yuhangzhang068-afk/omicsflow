"""J2 muscat pseudo-bulk differential expression (stage ``pseudobulk``)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .common import JointError, read_json, run_r, write_json

CELL_TYPES = ["alpha", "beta", "delta", "gamma", "acinar", "ductal"]


def _read_tsv(path: Path) -> pd.DataFrame:
    if not Path(path).is_file():
        raise JointError(f"missing input table: {path}", code="E_JOINT_TABLE")
    return pd.read_csv(path, sep="\t")


def _sig_column(df: pd.DataFrame) -> str:
    for col in ("p_adj.loc", "p_adj", "p_adj.glb", "adj.P.Val"):
        if col in df.columns:
            return col
    raise JointError("muscat DE table has no adjusted p-value column", code="E_JOINT_TABLE")


def summarize_pseudobulk(out_root: Path) -> dict:
    out_root = Path(out_root)
    pdir = out_root / "05.PseudobulkDE"
    mdir = out_root / "04.BulkCellMapping"
    run_info = read_json(pdir / "pseudobulk_run.json")
    de = _read_tsv(pdir / "muscat_de_all.tsv")
    design = _read_tsv(pdir / "pseudobulk_design.tsv")
    retained = _read_tsv(pdir / "pseudobulk_design_retained.tsv")
    bulk_de = _read_tsv(mdir / "bulk_de_limma_voom.tsv")
    markers_path = mdir / "cell_type_markers.tsv"
    markers = _read_tsv(markers_path) if markers_path.is_file() else None

    if "gene" not in de.columns:
        raise JointError("muscat_de_all.tsv has no gene column", code="E_JOINT_TABLE")
    adj_col = "p_adj.loc" if "p_adj.loc" in de.columns else ("p_adj" if "p_adj" in de.columns else _sig_column(de))
    de[adj_col] = pd.to_numeric(de[adj_col], errors="coerce")
    de["logFC"] = pd.to_numeric(de["logFC"], errors="coerce")

    # Deduplicate bulk symbols once for comparison (largest |logFC|, ties first) — same rule as decoupleR input.
    bulk = bulk_de.copy()
    bulk["logFC"] = pd.to_numeric(bulk["logFC"], errors="coerce")
    bulk["adj.P.Val"] = pd.to_numeric(bulk["adj.P.Val"], errors="coerce")
    bulk["_abs"] = bulk["logFC"].abs()
    bulk = bulk.sort_values(["gene", "_abs"], ascending=[True, False]).drop_duplicates("gene", keep="first")
    bulk_sig = bulk[bulk["adj.P.Val"] < 0.05]
    bulk_sig_genes = set(bulk_sig["gene"].astype(str))

    per_type = {}
    comparison_rows = []
    for ct in CELL_TYPES:
        sub = de[de["cell_type"] == ct].copy()
        sig = sub[sub[adj_col] < 0.05]
        n_up = int((sig["logFC"] > 0).sum())
        n_down = int((sig["logFC"] < 0).sum())
        sub["gene"] = sub["gene"].astype(str)
        merged = sub[["gene", "logFC", adj_col]].merge(
            bulk[["gene", "logFC", "adj.P.Val"]], on="gene", how="inner", suffixes=("_muscat", "_bulk")
        )
        common_n = int(len(merged))
        if common_n >= 3:
            rho, pval = stats.spearmanr(merged["logFC_muscat"], merged["logFC_bulk"])
            rho = float(rho) if np.isfinite(rho) else None
            pval = float(pval) if np.isfinite(pval) else None
        else:
            rho, pval = None, None
        muscat_sig_genes = set(sub.loc[sub[adj_col] < 0.05, "gene"])
        overlap = muscat_sig_genes & bulk_sig_genes
        ov = merged[merged["gene"].isin(overlap)]
        same_dir = int((np.sign(ov["logFC_muscat"]) == np.sign(ov["logFC_bulk"])).sum()) if len(ov) else 0
        frac_same = float(same_dir / len(ov)) if len(ov) else None
        ret = retained[retained["cell_type"] == ct]
        per_type[ct] = {
            "n_genes_tested": int(len(sub)),
            "n_significant": int(len(sig)),
            "up": n_up,
            "down": n_down,
            "adjusted_p_column": adj_col,
            "threshold": "p_adj.loc < 0.05" if adj_col == "p_adj.loc" else f"{adj_col} < 0.05",
            "n_samples_retained": int(len(ret)),
            "retained_samples": ret["donor"].astype(str).tolist(),
            "n_normal_samples": int((ret["group"] == "Normal").sum()) if len(ret) else 0,
            "n_t2d_samples": int((ret["group"] == "T2D").sum()) if len(ret) else 0,
        }
        comparison_rows.append({
            "cell_type": ct,
            "n_genes_muscat": int(len(sub)),
            "n_genes_common_with_bulk": common_n,
            "spearman_logfc_muscat_vs_bulk": rho,
            "spearman_p_value": pval,
            "n_sig_muscat": int(len(sig)),
            "n_sig_bulk": int(len(bulk_sig)),
            "n_overlap_sig": int(len(overlap)),
            "n_overlap_same_direction": same_dir,
            "frac_overlap_same_direction": frac_same,
        })
    comp = pd.DataFrame(comparison_rows)
    comp.to_csv(pdir / "pseudobulk_vs_bulk.tsv", sep="\t", index=False)

    # Descriptive check: beta marker genes inside the beta pseudobulk comparison (within-cell-type change,
    # distinct from the composition trend; no pass/fail threshold, recorded factually).
    beta_marker_info = None
    if markers is not None and "cell_type" in markers.columns:
        mbeta = markers[markers["cell_type"] == "beta"]
        beta_de = de[de["cell_type"] == "beta"]
        m = beta_de[beta_de["gene"].isin(set(mbeta["gene"].astype(str)))]
        sig_m = m[m[adj_col] < 0.05]
        bmerged = m[["gene", "logFC"]].merge(
            bulk[["gene", "logFC"]], on="gene", how="inner", suffixes=("_muscat", "_bulk")
        )
        beta_marker_info = {
            "n_beta_markers": int(len(mbeta)),
            "n_markers_tested_muscat": int(len(m)),
            "mean_logfc_muscat_beta": float(m["logFC"].mean()) if len(m) else None,
            "n_markers_sig_muscat": int(len(sig_m)),
            "n_sig_up_muscat": int((sig_m["logFC"] > 0).sum()),
            "n_sig_down_muscat": int((sig_m["logFC"] < 0).sum()),
            "n_markers_common_with_bulk": int(len(bmerged)),
            "mean_logfc_bulk_beta_markers": float(bmerged["logFC_bulk"].mean()) if len(bmerged) else None,
            "note": (
                "muscat tests within-cell-type change in beta pseudobulks (composition removed); this is a "
                "descriptive contrast with the bulk decoupleR beta activity and the MuSiC tutorial beta proportion trend, "
                "not a test of composition."
            ),
        }

    summary = {
        "schema": "omicsflow.joint.pseudobulk_summary/1",
        "contrast": run_info.get("contrast") or {"reference": "Normal", "target": "T2D"},
        "design": {
            "input_cells": run_info.get("input", {}).get("cells"),
            "input_genes": run_info.get("input", {}).get("genes"),
            "cells_per_type": run_info.get("input", {}).get("cells_per_type"),
            "donors": run_info.get("input", {}).get("donors"),
            "groups": run_info.get("input", {}).get("groups"),
            "n_design_rows": int(len(design)),
            "n_retained_rows": int(len(retained)),
            "design_table": "pseudobulk_design.tsv",
            "retained_table": "pseudobulk_design_retained.tsv",
        },
        "de": {
            "method": run_info.get("de", {}).get("method"),
            "min_cells": run_info.get("de", {}).get("min_cells"),
            "filter": run_info.get("de", {}).get("filter"),
            "alpha": 0.05,
            "adjusted_p_column": adj_col,
            "adjusted_p_columns_all": run_info.get("de", {}).get("result_columns"),
            "de_table": "muscat_de_all.tsv",
            "comparison_table": "pseudobulk_vs_bulk.tsv",
        },
        "per_cell_type": per_type,
        "vs_bulk": comparison_rows,
        "beta_marker_direction": beta_marker_info,
        "direction_vs_music_trend": {
            "reference": "04.BulkCellMapping/bulk_marker_summary.json direction_vs_music_trend (bulk decoupleR beta activity; MuSiC tutorial beta slope -0.061396)",
            "note": "pseudo-bulk DE measures within-cell-type change (composition removed); compare descriptively, do not equate with proportion change.",
        },
        "status": "computed",
        "run": run_info,
    }
    write_json(pdir / "pseudobulk_summary.json", summary)
    return summary


def run_pseudobulk(raw_dir: Path, out_root: Path, work_dir: Path, *, reference: str = "Normal") -> dict:
    out_root = Path(out_root)
    work_dir = Path(work_dir)
    mdir = out_root / "04.BulkCellMapping"
    for req in (mdir / "cell_type_markers.tsv", mdir / "bulk_de_limma_voom.tsv"):
        if not req.is_file():
            raise JointError(f"missing {req}; run --stage mapping first (or --stage all)", code="E_JOINT_STAGE")
    work_dir.mkdir(parents=True, exist_ok=True)
    run_r("scripts/joint/pseudobulk_muscat.R",
          ["--raw-dir", str(Path(raw_dir)), "--out-dir", str(out_root), "--work-dir", str(work_dir),
           "--reference", reference],
          log_path=work_dir / "logs" / "pseudobulk_muscat.log", timeout=3600)
    return summarize_pseudobulk(out_root)
