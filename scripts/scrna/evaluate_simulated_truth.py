#!/usr/bin/env python
"""Evaluate the scrna delivery against known truth from the splatter simulation.

Metrics (pre-registered in docs/SC_SPATIAL_RULES.md §2.2 sc_simulated):
  * clustering ARI vs truth_cells.tsv (cluster labels mapped by majority overlap to CT1..CT4)
  * pseudobulk DE at padj < 0.05: TP requires significant AND direction matches truth_de.tsv
    recall = TP/(TP+FN), precision = TP/(TP+FP), evaluated per mapped cell type.

Usage:
  python scripts/scrna/evaluate_simulated_truth.py \
      --delivery .cache/scrna_runs/simulated_final \
      --truth-dir .cache/scrna/simulated
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_rand_score

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--delivery", required=True)
    ap.add_argument("--truth-dir", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    delivery = Path(args.delivery).resolve()
    truth_dir = Path(args.truth_dir).resolve()

    truth_cells = pd.read_csv(truth_dir / "truth_cells.tsv", sep="\t")
    truth_de = pd.read_csv(truth_dir / "truth_de.tsv", sep="\t")
    clusters = pd.read_csv(delivery / "05.DimReduction_Clustering" / "clusters.tsv", sep="\t")

    merged = truth_cells[["barcode", "cell_type"]].merge(
        clusters[["cell", "cluster"]], left_on="barcode", right_on="cell", how="inner")
    ct = pd.crosstab(merged["cluster"].astype(str), merged["cell_type"].astype(str))
    cluster_to_ct = ct.idxmax(axis=1).to_dict()
    mapped = merged["cluster"].astype(str).map(cluster_to_ct)
    ari = float(adjusted_rand_score(merged["cell_type"].astype(str), mapped.astype(str)))
    purity = float(ct.max(axis=1).sum() / ct.to_numpy().sum())

    de = pd.read_csv(delivery / "08.DifferentialExpression" / "pseudobulk_de.tsv", sep="\t")
    de["cluster"] = de["cell_type"].astype(str).str.replace(r"^cluster_", "", regex=True)
    de["ct"] = de["cluster"].map(cluster_to_ct)
    if de["ct"].isna().any():
        raise SystemExit("could not map pseudobulk DE cell_type labels to simulated truth clusters: "
                         + str(sorted(de.loc[de['ct'].isna(), 'cluster'].unique())))
    sig = de[de["padj"].astype(float) < 0.05].copy()
    truth_key = set(zip(truth_de["cell_type"].astype(str), truth_de["gene"].astype(str),
                        truth_de["direction"].astype(str)))
    sig_correct = sig[sig.apply(lambda r: (str(r["ct"]), str(r["gene"]), str(r["direction"])) in truth_key, axis=1)]
    tp = len(sig_correct)
    n_sig = len(sig)
    n_truth = len(truth_de)
    recall = tp / n_truth if n_truth else 0.0
    precision = tp / n_sig if n_sig else 0.0

    per_type = {}
    for ct_name, g in de.groupby("ct"):
        g_sig = g[g["padj"].astype(float) < 0.05]
        tset = truth_de[truth_de["cell_type"].astype(str) == str(ct_name)]
        corr = int(g_sig.apply(
            lambda r: (str(r["ct"]), str(r["gene"]), str(r["direction"])) in truth_key, axis=1).sum())
        per_type[str(ct_name)] = {
            "n_truth_de": int(len(tset)), "n_significant": int(len(g_sig)),
            "n_correct_direction": corr,
            "recall": round(corr / len(tset), 6) if len(tset) else None,
            "precision": round(corr / len(g_sig), 6) if len(g_sig) else None,
        }

    summary = json.loads((delivery / "summary.json").read_text())
    payload = {
        "dataset": "sc_simulated",
        "cluster_to_truth": cluster_to_ct,
        "clustering_ari": round(ari, 6),
        "clustering_purity": round(purity, 6),
        "n_cells_evaluated": int(len(merged)),
        "de": {
            "significance": "padj < 0.05 and direction matches truth",
            "n_truth_de": int(n_truth), "n_significant_tested": int(n_sig),
            "tp": int(tp), "recall": round(recall, 6), "precision": round(precision, 6),
            "per_cell_type": per_type,
        },
        "integration": summary.get("integration"),
        "thresholds": {"clustering_ari_min": 0.85, "de_recall_min": 0.80, "de_precision_min": 0.80,
                       "mixing_after_min": 0.65},
        "criteria": {
            "clustering_ari": "pass" if ari >= 0.85 else "deviation",
            "de_recall": "pass" if recall >= 0.80 else "deviation",
            "de_precision": "pass" if precision >= 0.80 else "deviation",
            "integration_after": ("pass" if (summary.get("integration", {}).get("after") or {}).get(
                "batch_mixing_score", 0) >= 0.65 else "deviation"),
        },
        "command": "scripts/scrna/evaluate_simulated_truth.py",
    }
    out = Path(args.out).resolve() if args.out else delivery / "98.SupFile" / "simulated_truth_eval.json"
    out.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    if (delivery / "MD5.txt").is_file():
        from omicsflow.scrna.delivery import write_md5
        write_md5(delivery)
    print(json.dumps(payload, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())