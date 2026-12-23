"""J2 bulk differential expression -> cell-type marker mapping via decoupleR (stage ``mapping``)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .common import JointError, read_json, run_r, write_json
from .contrast import diff_column, label, target_of

CELL_TYPES = ["alpha", "beta", "delta", "gamma", "acinar", "ductal"]
TUTORIAL_BETA_HBA1C_SLOPE = -0.061396


def _read_tsv(path: Path) -> pd.DataFrame:
    if not Path(path).is_file():
        raise JointError(f"missing input table: {path}", code="E_JOINT_TABLE")
    return pd.read_csv(path, sep="\t")


def _sign(value: float) -> str:
    if value > 0:
        return "positive"
    if value < 0:
        return "negative"
    return "zero"


def summarize_mapping(out_root: Path) -> dict:
    out_root = Path(out_root)
    mdir = out_root / "04.BulkCellMapping"
    run_info = read_json(mdir / "bulk_mapping_run.json")
    act = _read_tsv(mdir / "decoupler_celltype_activity.tsv")
    markers = _read_tsv(mdir / "cell_type_markers.tsv")
    bulk_de = _read_tsv(mdir / "bulk_de_limma_voom.tsv")
    gd = _read_tsv(out_root / "02.Deconvolution" / "group_differences.tsv")

    missing = [c for c in ["statistic", "source", "condition", "score"] if c not in act.columns]
    if missing:
        raise JointError(f"decoupler output missing columns {missing}", code="E_JOINT_TABLE")
    score_by_type = {str(r["source"]): float(r["score"]) for _, r in act.iterrows()}
    p_by_type = {str(r["source"]): (float(r["p_value"]) if "p_value" in act.columns and pd.notna(r["p_value"]) else None)
                 for _, r in act.iterrows()}

    reference = (run_info.get("contrast") or {}).get("reference", "Normal")
    target = target_of(reference)
    dcol = diff_column(reference)
    # pre-registered criterion: beta marker activity is lower on the T2D side
    beta_sign = "negative" if target == "T2D" else "positive"
    cmp_text = "<" if target == "T2D" else ">"

    music_gd = gd[gd["method"] == "music"].set_index("cell_type")
    per_type = []
    for ct in CELL_TYPES:
        score = score_by_type.get(ct)
        diff = float(music_gd.loc[ct, dcol])
        dec_sign = _sign(score) if score is not None else "missing"
        j1_sign = _sign(diff)
        per_type.append({
            "cell_type": ct,
            "decoupler_score": score,
            "decoupler_p_value": p_by_type.get(ct),
            "decoupler_sign": dec_sign,
            f"j1_music_{dcol}": diff,
            "j1_music_sign": j1_sign,
            "sign_agree": bool(dec_sign == j1_sign and dec_sign in ("positive", "negative")),
        })
    beta = next(r for r in per_type if r["cell_type"] == "beta")
    beta_ok = bool(beta["decoupler_score"] is not None and _sign(beta["decoupler_score"]) == beta_sign)
    beta_status = "consistent" if beta_ok else "discrepancy"
    if not beta_ok:
        beta_reason = (
            f"bulk decoupleR beta marker activity score is not {beta_sign} ({label(reference)}); does not match the MuSiC "
            "tutorial negative HbA1c slope for beta proportion (T2D side lower beta). Recorded as discrepancy, thresholds unchanged."
        )
    else:
        beta_reason = (
            f"bulk decoupleR beta marker activity score {cmp_text} 0 in {label(reference)} (lower beta markers in T2D bulk), "
            "matching the MuSiC tutorial negative HbA1c slope for beta proportion and the J1 MuSiC beta difference."
        )
    n_agree = sum(1 for r in per_type if r["sign_agree"])
    summary = {
        "schema": "omicsflow.joint.bulk_marker_summary/1",
        "contrast": {"reference": reference, "target": target},
        "bulk_de": run_info.get("bulk", {}),
        "markers": {
            "method": run_info.get("markers", {}).get("method"),
            "reference": run_info.get("markers", {}).get("reference"),
            "n_cells": run_info.get("markers", {}).get("n_cells"),
            "n_genes": run_info.get("markers", {}).get("n_genes"),
            "per_cell_type": {ct: int((markers["cell_type"] == ct).sum()) for ct in CELL_TYPES},
            "marker_table": "cell_type_markers.tsv",
        },
        "decoupler": {
            "statistic": str(act["statistic"].iloc[0]) if len(act) else "ulm",
            "network_edges": int(run_info.get("decoupler", {}).get("network_edges", 0)),
            "scores": score_by_type,
            "p_values": p_by_type,
            "activity_table": "decoupler_celltype_activity.tsv",
        },
        "direction_vs_music_trend": {
            "reference": {
                "tutorial_beta_hba1c_slope": TUTORIAL_BETA_HBA1C_SLOPE,
                "j1_music_group_differences": "02.Deconvolution/group_differences.tsv",
                "criterion": f"beta decoupleR score {cmp_text} 0 in {label(reference)} (lower beta marker activity in T2D), matching tutorial beta decrease with HbA1c",
            },
            "beta": {
                "decoupler_score": beta["decoupler_score"],
                "decoupler_p_value": beta["decoupler_p_value"],
                "beta_score_negative": bool(beta["decoupler_score"] is not None and beta["decoupler_score"] < 0),
                f"j1_music_{dcol}": beta[f"j1_music_{dcol}"],
                "j1_music_sign": beta["j1_music_sign"],
                "status": beta_status,
                "reason": beta_reason,
            },
            "per_cell_type": per_type,
            "n_sign_agree_with_j1_music": int(n_agree),
            "n_cell_types": len(CELL_TYPES),
            "discordant_types": [r["cell_type"] for r in per_type if not r["sign_agree"]],
        },
        "status": beta_status,
        "thresholds": {
            "bulk_de": "limma-voom adj.P.Val < 0.05 (BH)",
            "beta_direction": f"decoupleR run_ulm beta marker score {cmp_text} 0",
        },
        "run": run_info,
    }
    write_json(mdir / "bulk_marker_summary.json", summary)
    return summary


def run_mapping(raw_dir: Path, out_root: Path, work_dir: Path, *, reference: str = "Normal") -> dict:
    out_root = Path(out_root)
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    run_r("scripts/joint/bulk_mapping.R",
          ["--raw-dir", str(Path(raw_dir)), "--out-dir", str(out_root), "--work-dir", str(work_dir),
           "--reference", reference],
          log_path=work_dir / "logs" / "bulk_mapping.log", timeout=3600)
    return summarize_mapping(out_root)
