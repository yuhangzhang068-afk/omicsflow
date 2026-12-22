#!/usr/bin/env python
"""Independent reference comparison for the scrna engine (Python vs R).

Runs scripts/scrna/reference_scran.R on the same filtered matrix (same cells / gene universe)
and reports, in 98.SupFile/engine_reference.json:
  * HVG top-2000 overlap (Python scanpy seurat_v3 vs R scran modelGeneVar)
  * clustering ARI (Python Leiden vs R SNN-graph Leiden)
  * per-cluster top-20 marker gene Jaccard (Wilcoxon, matched by maximal cell overlap)
  * scDblFinder vs scrublet doublet overlap (descriptive)
  * optional SingleR (Monaco immune reference) annotation agreement with the Python labels
Thresholds are pre-registered in docs/SC_SPATIAL_RULES.md and are never changed here.

Usage:
  python scripts/scrna/reference_compare.py --delivery <dir> --input <10x_dir> \
      [--singler-labels <tsv>] [--skip-r]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from omicsflow.scrna.annotation import REFERENCE_LABEL_MAP, evaluate_annotation  # noqa: E402

THRESHOLDS = {"hvg_overlap": 0.80, "cluster_ari": 0.70, "marker_jaccard_median": 0.50}

# SingleR MonacoImmuneData reference labels -> canonical label used by this package.
# Covers both label.main and the finer label.fine (the latter is preferred when present).
# Labels that cannot be mapped unambiguously to one of the 8 canonical PBMC types
# (e.g. gd T cells, MAIT, progenitors, neutrophils, basophils, generic "T cells") stay
# unmapped and are excluded from the accuracy denominator.
SINGLER_LABEL_RULES = [
    (r"Classical monocytes|Intermediate monocytes|Monocytes, CD14", "CD14 Mono"),
    (r"Non classical monocytes|Monocytes, CD16", "FCGR3A Mono"),
    (r"Naive CD4|T regulatory|Th2 cells|Follicular helper T|Th17|Th1|Terminal effector CD4|T cells, CD4", "CD4 T"),
    (r"Naive CD8|Central memory CD8|Effector memory CD8|Terminal effector CD8|T cells, CD8", "CD8 T"),
    (r"Natural killer|NK cells", "NK"),
    (r"Plasmablasts|Exhausted B|Naive B|memory B|B cells", "B"),
    (r"Myeloid dendritic|Plasmacytoid dendritic|Dendritic", "DC"),
    (r"Megakaryocyte|Platelet", "Platelet"),
]


def map_singler_label(label: str) -> str | None:
    import re
    for pattern, canon in SINGLER_LABEL_RULES:
        if re.search(pattern, str(label), flags=re.IGNORECASE):
            return canon
    return None


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    return len(a & b) / max(len(a | b), 1)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--delivery", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--seed", type=int, default=123)
    ap.add_argument("--singler-labels", default=None)
    ap.add_argument("--skip-r", action="store_true")
    args = ap.parse_args()

    delivery = Path(args.delivery).resolve()
    sup = delivery / "98.SupFile"
    workdir = Path(args.workdir).resolve() if args.workdir else sup / "r_reference"
    out_path = Path(args.out).resolve() if args.out else sup / "engine_reference.json"
    workdir.mkdir(parents=True, exist_ok=True)

    r_summary = None
    r_summary_path = workdir / "r_summary.json"
    if not args.skip_r or not r_summary_path.is_file():
        cmd = ["Rscript", str(REPO / "scripts" / "scrna" / "reference_scran.R"),
               "--input", str(Path(args.input).resolve()), "--delivery", str(delivery),
               "--out", str(workdir), "--seed", str(args.seed)]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        (workdir / "r_run.log").write_text(proc.stdout + "\n" + proc.stderr)
        if proc.returncode != 0:
            print(proc.stdout[-2000:])
            print(proc.stderr[-2000:], file=sys.stderr)
            raise SystemExit(f"reference_scran.R failed with code {proc.returncode}")
    if r_summary_path.is_file():
        r_summary = json.loads(r_summary_path.read_text())

    # ---- Python side ----
    py_clusters = pd.read_csv(delivery / "05.DimReduction_Clustering" / "clusters.tsv", sep="\t")
    py_hvg = pd.read_csv(delivery / "03.Normalization_HVG" / "hvg.tsv", sep="\t")["gene"].astype(str).tolist()
    py_markers = pd.read_csv(delivery / "06.MarkerGenes" / "markers.tsv", sep="\t")
    r_hvg = pd.read_csv(workdir / "r_hvg.tsv", sep="\t")["gene"].astype(str).tolist()
    r_clusters = pd.read_csv(workdir / "r_clusters.tsv", sep="\t")
    r_markers = pd.read_csv(workdir / "r_markers.tsv", sep="\t")

    n_hvg = min(len(py_hvg), len(r_hvg))
    overlap = len(set(py_hvg[:2000]) & set(r_hvg[:2000]))
    hvg_overlap = overlap / max(n_hvg, 1)

    merged = py_clusters[["cell", "cluster"]].merge(r_clusters, on="cell", how="inner")
    ari = float(adjusted_rand_score(merged["cluster"].astype(str), merged["r_cluster"].astype(str)))

    # per-cluster marker Jaccard: match each R cluster to its dominant Python cluster
    crosstab = pd.crosstab(merged["r_cluster"].astype(str), merged["cluster"].astype(str))
    r_to_py = crosstab.idxmax(axis=1).to_dict()
    py_top20 = {str(c): set(g["gene"].astype(str).head(20))
                for c, g in py_markers.sort_values(["cluster", "rank"]).groupby("cluster")}
    r_top20 = {str(c): set(g.sort_values("rank")["gene"].astype(str).head(20))
               for c, g in r_markers.groupby("r_cluster")}
    per_cluster = []
    for rc, pc in r_to_py.items():
        if pc not in py_top20:
            continue
        j = _jaccard(r_top20.get(rc, set()), py_top20[pc])
        n_overlap = int(crosstab.loc[rc, pc]) if pc in crosstab.columns else 0
        per_cluster.append({"r_cluster": rc, "python_cluster": pc, "n_cells_in_python_cluster": n_overlap,
                            "jaccard_top20": round(j, 6)})
    jac_vals = [x["jaccard_top20"] for x in per_cluster if x["n_cells_in_python_cluster"] >= 20]
    jac_median = float(np.median(jac_vals)) if jac_vals else 0.0

    metrics = [
        {"metric": "hvg_top2000_overlap", "python": "scanpy seurat_v3", "r": "scran modelGeneVar",
         "value": round(hvg_overlap, 6), "overlap_n": int(overlap), "n_compared": int(n_hvg),
         "threshold": THRESHOLDS["hvg_overlap"],
         "status": "pass" if hvg_overlap >= THRESHOLDS["hvg_overlap"] else "deviation"},
        {"metric": "cluster_ari", "python": "scanpy Leiden (leidenalg, res=1.0)", "r": "scran SNN + igraph cluster_leiden",
         "value": round(ari, 6), "n_cells": int(len(merged)), "threshold": THRESHOLDS["cluster_ari"],
         "status": "pass" if ari >= THRESHOLDS["cluster_ari"] else "deviation"},
        {"metric": "marker_jaccard_top20_median", "python": "Wilcoxon per Python cluster", "r": "scran::findMarkers Wilcoxon",
         "value": round(jac_median, 6), "n_clusters": int(len(jac_vals)),
         "threshold": THRESHOLDS["marker_jaccard_median"],
         "status": "pass" if jac_median >= THRESHOLDS["marker_jaccard_median"] else "deviation"},
    ]

    # doublet method concordance (descriptive, not a pass/fail gate)
    dbl_path = workdir / "r_doublets.tsv"
    if dbl_path.is_file() and (delivery / "02.QC" / "doublets.tsv").is_file():
        py_dbl = pd.read_csv(delivery / "02.QC" / "doublets.tsv", sep="\t")
        r_dbl = pd.read_csv(dbl_path, sep="\t")
        dd = py_dbl.merge(r_dbl, on="cell", how="inner")
        py_set = set(dd.loc[dd["predicted_doublet"].astype(str) == "True", "cell"])
        r_set = set(dd.loc[dd["scdblfinder_class"].astype(str) == "doublet", "cell"])
        metrics.append({
            "metric": "doublet_method_concordance", "python": "scrublet", "r": "scDblFinder",
            "value": round(_jaccard(py_set, r_set), 6), "n_python_doublets": len(py_set),
            "n_r_doublets": len(r_set), "n_overlap": len(py_set & r_set),
            "threshold": None, "status": "descriptive",
        })

    notes_zh = ("R 参考实现为独立进程（scran/scater/igraph/scDblFinder，GPL 系包仅交付时调用，不拷代码）；"
                "同一批 QC 后细胞与过滤基因，HVG 口径为 scanpy seurat_v3 vs scran modelGeneVar，"
                "聚类口径为 scanpy Leiden vs scran rank-SNN(k=15)+igraph cluster_leiden(res=1.0)，"
                "marker Jaccard 按 R 簇与细胞重叠最大的 Python 簇配对后取 top-20 Wilcoxon 基因。")

    # ---- optional SingleR labels ----
    singler_path = Path(args.singler_labels).resolve() if args.singler_labels else workdir / "singler_labels.tsv"
    if singler_path.is_file():
        sr = pd.read_csv(singler_path, sep="\t")
        cols = {c.lower(): c for c in sr.columns}
        cell_col = cols.get("cell") or sr.columns[0]
        fine_col = cols.get("singler_label_fine")
        label_col = fine_col or cols.get("singler_label") or cols.get("label") or sr.columns[1]
        sr = sr[[cell_col, label_col]].rename(columns={cell_col: "cell", label_col: "singler_label"})
        sr["canonical_label"] = sr["singler_label"].astype(str).map(map_singler_label)
        cells = pd.read_csv(delivery / "07.CellAnnotation" / "cell_types.tsv", sep="\t")
        evaluation = evaluate_annotation(
            cells,
            sr.loc[sr["canonical_label"].notna(), ["cell", "canonical_label"]]
            .rename(columns={"canonical_label": "reference_label"}),
            label_map={},
        ) if sr["canonical_label"].notna().any() else {"evaluated": False}
        evaluation["singler_reference"] = "celldex::MonacoImmuneData (label.fine preferred)"
        evaluation["n_excluded_unmapped_reference_labels"] = int(sr["canonical_label"].isna().sum())
        evaluation["singler_label_counts"] = sr["singler_label"].value_counts().to_dict()
        # Cluster-level concordance: SingleR labels are per-cell and noisier than a Leiden
        # cluster; take the majority mapped canonical label within each cluster (only when at
        # least max(10 cells, 20% of the cluster) carry a mapped label) and compare to the
        # cluster-level label assigned by this package, weighted by cluster size.
        merged_sr = cells[["cell", "cluster", "cell_type"]].merge(
            sr[["cell", "canonical_label"]], on="cell", how="left")
        cluster_rows, w_num, w_den = [], 0, 0
        for cl, g in merged_sr.groupby("cluster", sort=False):
            gg = g[g["canonical_label"].notna()]
            n, n_map = int(len(g)), int(len(gg))
            ours = str(g["cell_type"].iloc[0])
            if n_map < max(10, 0.2 * n):
                cluster_rows.append({"cluster": str(cl), "n_cells": n, "n_mapped": n_map,
                                     "ours": ours, "singler_majority": None, "agreement": None})
                continue
            vc = gg["canonical_label"].value_counts()
            top, top_n = str(vc.index[0]), int(vc.iloc[0])
            agree = top == ours
            cluster_rows.append({"cluster": str(cl), "n_cells": n, "n_mapped": n_map,
                                 "ours": ours, "singler_majority": top,
                                 "majority_n": top_n, "majority_fraction": round(top_n / n_map, 4),
                                 "agreement": bool(agree)})
            w_den += n
            if agree:
                w_num += n
        cluster_acc = (w_num / w_den) if w_den else None
        evaluation["cluster_level_concordance"] = {
            "weighted_accuracy": round(cluster_acc, 6) if cluster_acc is not None else None,
            "n_cells_evaluable": int(w_den), "n_clusters_evaluable": int(sum(
                1 for r in cluster_rows if r["agreement"] is not None)),
            "n_clusters_agree": int(sum(1 for r in cluster_rows if r["agreement"] is True)),
            "per_cluster": cluster_rows,
        }
        evaluation["notes_zh"] = (
            "主口径为簇级多数一致度（按簇内细胞数加权）：SingleR 逐细胞标签噪声大，"
            "先对每个簇取有明确参考标签细胞的多数类，再与本引擎的簇级注释比较；"
            "逐细胞加权一致度作为诊断指标保留（受 CD4/CD8、CD14/DC 亚型粒度差异影响，偏低）。")
        (sup / "singler_annotation_eval.json").write_text(
            json.dumps(evaluation, ensure_ascii=False, indent=2), encoding="utf-8")
        metrics.append({
            "metric": "singler_cluster_majority_weighted_accuracy", "python": "marker panel (cluster level)",
            "r": "SingleR + celldex MonacoImmuneData (label.fine, cluster-majority)",
            "value": evaluation["cluster_level_concordance"]["weighted_accuracy"],
            "n_cells": evaluation["cluster_level_concordance"]["n_cells_evaluable"],
            "n_clusters": evaluation["cluster_level_concordance"]["n_clusters_evaluable"],
            "threshold": 0.85,
            "status": "pass" if (cluster_acc or 0) >= 0.85 else "deviation",
        })
        metrics.append({
            "metric": "singler_cell_level_weighted_accuracy_diagnostic",
            "python": "marker panel (cluster level)", "r": "SingleR + celldex MonacoImmuneData (label.fine)",
            "value": evaluation.get("weighted_accuracy"),
            "n_labelled_cells": evaluation.get("n_labelled_cells"),
            "threshold": None, "status": "descriptive",
        })

    payload = {
        "status": "executed",
        "engine_python": "scanpy/anndata (this package)",
        "engine_r": (r_summary or {}).get("engine", "R scran/scater + igraph cluster_leiden"),
        "r_summary": r_summary,
        "thresholds": THRESHOLDS,
        "metrics": metrics,
        "marker_jaccard_per_cluster": per_cluster,
        "notes_zh": notes_zh,
        "command": "scripts/scrna/reference_compare.py",
    }
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    if (delivery / "MD5.txt").is_file():
        from omicsflow.scrna.delivery import write_md5
        write_md5(delivery)
    print(json.dumps({"out": str(out_path), "metrics": metrics}, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())