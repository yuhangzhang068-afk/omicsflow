"""Cell type annotation: marker-score method with confidence, plus reference marker table.

No hard annotation: a cell/cluster is labelled "未注释" / "Unannotated" when confidence < 0.60
or margin (top minus second probability) < 0.05 (pre-registered in docs/SC_SPATIAL_RULES.md).
All panels are public canonical PBMC marker sets (literature; no private data).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

# Canonical human PBMC marker panels (literature consensus; symbols are HGNC).
MARKER_PANELS: dict[str, list[str]] = {
    "CD4 T": ["CD3D", "CD3E", "CD3G", "CD4", "IL7R", "CCR7", "TCF7", "LEF1"],
    "CD8 T": ["CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "GZMK", "CCL5"],
    "NK": ["NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1", "PRF1", "GZMB"],
    "B": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CD22"],
    "CD14 Mono": ["CD14", "S100A8", "S100A9", "VCAN", "FCN1", "CLEC4E", "SERPINA1",
                  "LYZ", "CTSB", "CD68", "LGALS3"],
    "FCGR3A Mono": ["FCGR3A", "MS4A7", "CDKN1C", "LST1", "CFD"],
    "DC": ["FCER1A", "CST3", "CD1C", "CLEC10A", "HLA-DQA1", "HLA-DQB1"],
    "Platelet": ["PPBP", "PF4", "GP9", "ITGA2B", "SDPR", "TUBB1"],
}

# Harmonised label mapping for public reference labels (Kang 2018 / GSE96583 naming).
REFERENCE_LABEL_MAP = {
    "CD4 T cells": "CD4 T",
    "CD8 T cells": "CD8 T",
    "NK cells": "NK",
    "B cells": "B",
    "CD14+ Monocytes": "CD14 Mono",
    "FCGR3A+ Monocytes": "FCGR3A Mono",
    "Dendritic cells": "DC",
    "Megakaryocytes": "Platelet",
}

UNANNOTATED = "未注释"
CONFIDENCE_MIN = 0.60
MARGIN_MIN = 0.05


def _zscore_genes(adata, genes: list[str]) -> tuple[np.ndarray, list[str]]:
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros((adata.n_obs, 0), dtype=np.float32), []
    X = adata[:, present].layers["lognorm"]
    X = np.asarray(X.todense(), dtype=np.float32) if sp.issparse(X) else np.asarray(X, dtype=np.float32)
    mean = X.mean(axis=0)
    std = X.std(axis=0)
    std[std == 0] = 1.0
    return (X - mean) / std, present


def _ratio_confidence(scores: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Relative confidence from top vs runner-up panel score (deterministic, scale-free).

    confidence = top / (top + max(runner_up, 0)); margin = confidence - runner_up/(top + runner_up).
    If the top score is <= 0 there is no positive marker evidence and confidence is set to 0.
    """
    order = np.argsort(-scores, axis=1)
    top_idx = order[:, 0]
    second_idx = order[:, 1] if scores.shape[1] > 1 else order[:, 0]
    rows = np.arange(scores.shape[0])
    top = scores[rows, top_idx]
    second = np.maximum(scores[rows, second_idx], 0.0)
    denom = top + second
    conf = np.where((top > 0) & (denom > 0), top / denom, 0.0)
    sec_frac = np.where((top > 0) & (denom > 0), second / denom, 0.0)
    margin = conf - sec_frac
    return conf, margin, top_idx, second_idx


def annotate_cells(adata, marker_table: pd.DataFrame | None = None,
                   seed: int = 123) -> tuple[dict, dict]:
    """Return (tables, info) with per-cell and per-cluster annotation tables.

    Annotation is performed at cluster level from marker-panel scores (mean z-score of panel
    genes per cell, averaged within cluster). A cluster is labelled only when the relative
    confidence >= 0.60 and margin >= 0.05; otherwise every cell in it is labelled "未注释".
    Confidence is the top/(top+runner-up) ratio, not an arbitrary softmax temperature.
    """
    del seed  # deterministic
    types = list(MARKER_PANELS.keys())
    union_genes = sorted({g for genes in MARKER_PANELS.values() for g in genes})
    zmat, present_union = _zscore_genes(adata, union_genes)
    present_set = set(present_union)
    scores = np.zeros((adata.n_obs, len(types)), dtype=np.float32)
    for j, t in enumerate(types):
        genes = [g for g in MARKER_PANELS[t] if g in present_set]
        if genes:
            idx = [present_union.index(g) for g in genes]
            scores[:, j] = zmat[:, idx].mean(axis=1)
    missing_all = len(present_union) == 0

    cell_conf, cell_margin, cell_top_idx, cell_second_idx = _ratio_confidence(scores)
    clusters = adata.obs["cluster"].astype(str).to_numpy()
    cluster_names = sorted(np.unique(clusters), key=lambda x: (len(x), x))
    cluster_rows = []
    cluster_label: dict[str, str] = {}
    cluster_conf: dict[str, float] = {}
    cluster_mean_scores = pd.DataFrame(index=cluster_names, columns=types, dtype=float)
    cell_scores = pd.DataFrame(scores, columns=types)
    cell_scores.insert(0, "cell", adata.obs_names.astype(str))
    for cl in cluster_names:
        mask = clusters == cl
        cluster_mean_scores.loc[cl] = scores[mask].mean(axis=0)

    # reference marker table method: z-score each cell type's cluster mean score across clusters,
    # then argmax per cluster (used as an independent within-package cross-check of labels).
    ref_z = cluster_mean_scores.astype(float)
    ref_z = (ref_z - ref_z.mean(axis=0)) / ref_z.std(axis=0).replace(0, 1.0)
    ref_scores = ref_z.fillna(0.0).to_numpy()
    ref_top = np.argmax(ref_scores, axis=1)
    for i, cl in enumerate(cluster_names):
        mask = clusters == cl
        mean_scores = cluster_mean_scores.loc[cl].to_numpy(dtype=float).reshape(1, -1)
        cconf, cmargin, ctop_arr, csecond_arr = _ratio_confidence(mean_scores)
        ctop, csecond = int(ctop_arr[0]), int(csecond_arr[0])
        conf_v, margin_v = float(cconf[0]), float(cmargin[0])
        label = types[ctop] if (not missing_all and conf_v >= CONFIDENCE_MIN and margin_v >= MARGIN_MIN) else UNANNOTATED
        cluster_label[cl] = label
        cluster_conf[cl] = conf_v if label != UNANNOTATED else conf_v
        ref_label = types[int(ref_top[i])] if not missing_all else UNANNOTATED
        ref_conf = float(_ratio_confidence(ref_scores[i].reshape(1, -1))[0][0]) if not missing_all else 0.0
        supporting = []
        if marker_table is not None and label != UNANNOTATED:
            sub = marker_table[marker_table["cluster"].astype(str) == cl].head(30)
            panel = set(MARKER_PANELS[label])
            supporting = [g for g in sub["gene"].astype(str) if g in panel][:8]
        cluster_rows.append({
            "cluster": cl,
            "n_cells": int(mask.sum()),
            "cell_type": label,
            "confidence": round(conf_v, 6),
            "margin": round(margin_v, 6),
            "top_score": round(float(scores[mask, ctop].mean()), 6),
            "second_type": types[csecond],
            "second_score": round(float(scores[mask, csecond].mean()), 6),
            "reference_label": ref_label,
            "reference_confidence": round(ref_conf, 6),
            "supporting_markers": ";".join(supporting),
        })
    cluster_table = pd.DataFrame(cluster_rows)

    # Per-cell labels inherit the confident cluster label (no hard annotation: failed clusters are
    # "未注释"). Per-cell top panel and confidence are retained as descriptive columns.
    cell_type = np.array([cluster_label.get(cl, UNANNOTATED) for cl in clusters], dtype=object)
    cell_cluster_conf = np.array([cluster_conf.get(cl, 0.0) for cl in clusters], dtype=float)
    cell_top_type = np.array(types, dtype=object)[cell_top_idx]
    notes = []
    for i in range(adata.n_obs):
        if cell_type[i] == UNANNOTATED:
            notes.append("cluster_below_confidence_threshold")
        else:
            notes.append(f"cluster_level;runner_up={types[cell_second_idx[i]]};cell_margin={cell_margin[i]:.3f}")
    cell_table = pd.DataFrame({
        "cell": adata.obs_names.astype(str),
        "cluster": clusters,
        "cell_type": cell_type,
        "confidence": np.round(cell_cluster_conf, 6),
        "method": "marker_score_cluster_level+reference_table",
        "cell_top_type": cell_top_type,
        "cell_top_confidence": np.round(cell_conf, 6),
        "cell_top_margin": np.round(cell_margin, 6),
        "notes": notes,
    })
    info = {
        "types": types,
        "marker_genes_present": int(len(present_union)),
        "marker_genes_missing": int(len(union_genes) - len(present_union)),
        "confidence_definition": "top/(top+max(runner_up,0)) on cluster-mean marker z-scores; margin=conf-second_fraction",
        "confidence_min": CONFIDENCE_MIN,
        "margin_min": MARGIN_MIN,
        "missing_all_markers": bool(missing_all),
        "n_assigned": int((cell_type != UNANNOTATED).sum()),
        "n_unannotated": int((cell_type == UNANNOTATED).sum()),
        "assigned_fraction": round(float((cell_type != UNANNOTATED).mean()), 6),
        "cluster_summary": cluster_table[["cluster", "n_cells", "cell_type", "confidence", "reference_label"]].to_dict("records"),
        "marker_panels": MARKER_PANELS,
    }
    tables = {
        "cell_types": cell_table,
        "cluster_annotation": cluster_table,
        "cell_type_scores": cluster_mean_scores.reset_index().rename(columns={"index": "cluster"}),
        "cell_scores": cell_scores,
    }
    return tables, info


def evaluate_annotation(cell_table: pd.DataFrame, reference_labels: pd.DataFrame,
                        label_map: dict | None = None) -> dict:
    """Weighted accuracy vs reference labels (pre-registered definition).

    reference_labels: columns cell, reference_label. Only cells with a non-empty reference label
    are counted; our "未注释" counts as wrong. Weighted accuracy = sum_type w_type * recall_type
    with w_type = n_type / N (equals overall accuracy on labelled cells); macro recall reported.
    """
    label_map = label_map or REFERENCE_LABEL_MAP
    ref = reference_labels.copy()
    ref["reference_label"] = ref["reference_label"].astype(str).map(lambda x: label_map.get(x, x))
    ref = ref[ref["reference_label"].notna() & ~ref["reference_label"].isin(["", "nan", "NA", "None"])]
    merged = ref.merge(cell_table[["cell", "cell_type"]], on="cell", how="inner")
    if merged.empty:
        return {"evaluated": False, "reason": "no overlapping cells with reference labels"}
    merged["correct"] = merged["cell_type"].astype(str) == merged["reference_label"].astype(str)
    per_type = []
    for t, sub in merged.groupby("reference_label"):
        n = len(sub)
        recall = float(sub["correct"].sum()) / n
        per_type.append({"reference_label": t, "n_cells": int(n),
                         "recall": round(recall, 6),
                         "assigned_as": sub["cell_type"].value_counts().to_dict()})
    n_total = len(merged)
    weighted = float(merged["correct"].sum()) / n_total
    macro = float(np.mean([p["recall"] for p in per_type])) if per_type else 0.0
    return {
        "evaluated": True,
        "metric": "weighted_accuracy",
        "definition": "sum_type (n_type/N) * recall_type; unannotated counts as wrong; labelled cells only",
        "n_labelled_cells": int(n_total),
        "n_reference_types": int(len(per_type)),
        "weighted_accuracy": round(weighted, 6),
        "macro_recall": round(macro, 6),
        "per_type": per_type,
        "unannotated_fraction_in_labelled": round(float((merged["cell_type"] == UNANNOTATED).mean()), 6),
    }