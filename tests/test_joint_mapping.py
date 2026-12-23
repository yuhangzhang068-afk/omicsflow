"""Tests for J2 bulk->marker mapping (decoupleR) and muscat pseudo-bulk summaries (no R calls)."""

from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path

try:
    import statsmodels  # noqa: F401  (analysis environment only)
except ImportError as exc:
    raise unittest.SkipTest("joint tests run in the analysis environment (.venv-sc)") from exc

import pandas as pd

from omicsflow.joint.mapping import CELL_TYPES, summarize_mapping
from omicsflow.joint.pseudobulk import summarize_pseudobulk

ROOT = Path(__file__).resolve().parents[1]
RUNS = Path(os.environ.get("OMICSFLOW_JOINT_RUNS", ROOT / ".cache" / "joint_runs"))


def _write(path: Path, df: pd.DataFrame):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def _write_json(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj))


class JointMappingTests(unittest.TestCase):
    def _make_package(self, td: Path, beta_score: float):
        _write(td / "02.Deconvolution/group_differences.tsv", pd.DataFrame({
            "method": ["music"] * 6,
            "cell_type": CELL_TYPES,
            "mean_diff_t2d_minus_normal": [-0.1, -0.12, -0.01, -0.01, 0.06, 0.07],
        }))
        scores = {"alpha": -5.0, "beta": beta_score, "delta": -10.0, "gamma": -8.0,
                  "acinar": 9.0, "ductal": 8.0}
        _write(td / "04.BulkCellMapping/decoupler_celltype_activity.tsv", pd.DataFrame({
            "statistic": ["ulm"] * 6, "source": CELL_TYPES,
            "condition": ["T2D_vs_Normal"] * 6,
            "score": [scores[c] for c in CELL_TYPES],
            "p_value": [1e-5] * 6,
        }))
        pd.DataFrame({
            "cell_type": [c for c in CELL_TYPES for _ in range(2)],
            "rank": [1, 2] * 6, "gene": [f"G{i}" for i in range(12)],
            "cohen_d": [2.0] * 12, "auc": [0.9] * 12,
        }).to_csv(td / "04.BulkCellMapping/cell_type_markers.tsv", sep="\t", index=False)
        _write(td / "04.BulkCellMapping/bulk_de_limma_voom.tsv", pd.DataFrame({
            "gene": ["G1", "G2"], "logFC": [-0.5, 0.4], "t": [-3.0, 2.5],
            "adj.P.Val": [0.01, 0.02],
        }))
        _write_json(td / "04.BulkCellMapping/bulk_mapping_run.json", {
            "bulk": {"genes_tested": 2, "significant_bh_0.05": 2},
            "markers": {"method": "test", "n_cells": 10, "n_genes": 2},
            "decoupler": {"network_edges": 12},
        })

    def test_mapping_direction_consistent(self):
        with tempfile.TemporaryDirectory() as t:
            td = Path(t)
            self._make_package(td, beta_score=-14.0)
            summary = summarize_mapping(td)
            self.assertEqual(summary["status"], "consistent")
            self.assertTrue(summary["direction_vs_music_trend"]["beta"]["beta_score_negative"])
            self.assertEqual(summary["direction_vs_music_trend"]["n_sign_agree_with_j1_music"], 6)
            self.assertEqual(summary["direction_vs_music_trend"]["discordant_types"], [])

    def test_mapping_direction_discrepancy_is_recorded_not_hidden(self):
        with tempfile.TemporaryDirectory() as t:
            td = Path(t)
            self._make_package(td, beta_score=3.5)
            summary = summarize_mapping(td)
            self.assertEqual(summary["status"], "discrepancy")
            beta = summary["direction_vs_music_trend"]["beta"]
            self.assertFalse(beta["beta_score_negative"])
            self.assertEqual(beta["status"], "discrepancy")
            self.assertIn("discrepancy", beta["reason"])
            self.assertEqual(summary["direction_vs_music_trend"]["n_sign_agree_with_j1_music"], 5)

    def test_pseudobulk_summary_on_synthetic_tables(self):
        with tempfile.TemporaryDirectory() as t:
            td = Path(t)
            # minimal 04 inputs required by summarize_pseudobulk
            _write(td / "04.BulkCellMapping/bulk_de_limma_voom.tsv", pd.DataFrame({
                "gene": ["g1", "g2", "g3", "g4"],
                "logFC": [1.0, -1.0, 0.5, -0.2],
                "adj.P.Val": [0.01, 0.02, 0.5, 0.6],
            }))
            _write(td / "04.BulkCellMapping/cell_type_markers.tsv", pd.DataFrame({
                "cell_type": ["beta", "beta"], "rank": [1, 2], "gene": ["g1", "g2"],
                "cohen_d": [2.0, 1.8], "auc": [0.9, 0.85],
            }))
            _write_json(td / "05.PseudobulkDE/pseudobulk_run.json", {
                "input": {"cells": 20, "genes": 4, "cells_per_type": {"beta": 20},
                          "donors": ["H1", "T2D1"], "groups": {"Normal": 10, "T2D": 10}},
                "de": {"method": "muscat::pbDS", "min_cells": 3, "filter": "both",
                       "result_columns": ["cell_type", "gene", "logFC", "p_adj.loc"]},
            })
            rows = []
            for ct in CELL_TYPES:
                for g, lfc, padj in (("g1", -0.8, 0.01), ("g2", -0.7, 0.04), ("g3", 0.2, 0.5), ("g4", -0.1, 0.9)):
                    rows.append({"cell_type": ct, "gene": g, "cluster_id": ct, "logFC": lfc,
                                 "logCPM": 5.0, "F": 2.0, "p_val": padj, "p_adj.loc": padj,
                                 "p_adj.glb": padj, "coef": "group_idT2D"})
            _write(td / "05.PseudobulkDE/muscat_de_all.tsv", pd.DataFrame(rows))
            design_rows = []
            for ct in CELL_TYPES:
                design_rows.append({"cell_type": ct, "donor": "H1", "group": "Normal", "n_cells": 10, "retained_min_cells_3": True})
                design_rows.append({"cell_type": ct, "donor": "T2D1", "group": "T2D", "n_cells": 10, "retained_min_cells_3": True})
            _write(td / "05.PseudobulkDE/pseudobulk_design.tsv", pd.DataFrame(design_rows))
            _write(td / "05.PseudobulkDE/pseudobulk_design_retained.tsv",
                   pd.DataFrame([{k: r[k] for k in ("cell_type", "donor", "group", "n_cells")} for r in design_rows]))
            summary = summarize_pseudobulk(td)
            self.assertEqual(summary["de"]["adjusted_p_column"], "p_adj.loc")
            beta = summary["per_cell_type"]["beta"]
            self.assertEqual(beta["n_genes_tested"], 4)
            self.assertEqual(beta["n_significant"], 2)
            self.assertEqual(beta["down"], 2)
            self.assertEqual(beta["n_samples_retained"], 2)
            self.assertEqual(beta["n_normal_samples"], 1)
            self.assertEqual(beta["n_t2d_samples"], 1)
            comp = {r["cell_type"]: r for r in summary["vs_bulk"]}
            self.assertEqual(comp["beta"]["n_overlap_sig"], 2)
            self.assertEqual(comp["beta"]["n_overlap_same_direction"], 1)
            self.assertEqual(comp["beta"]["frac_overlap_same_direction"], 0.5)
            self.assertIsNotNone(comp["beta"]["spearman_logfc_muscat_vs_bulk"])
            self.assertAlmostEqual(summary["beta_marker_direction"]["mean_logfc_muscat_beta"], -0.75)
            self.assertEqual(summary["beta_marker_direction"]["n_markers_sig_muscat"], 2)

    def test_generated_j2_outputs(self):
        d = RUNS / "pancreas_joint"
        if not d.is_dir():
            self.skipTest(f"joint package {d} not generated")
        m = json.loads((d / "04.BulkCellMapping/bulk_marker_summary.json").read_text())
        self.assertEqual(m["bulk_de"]["input_samples"], 77)
        self.assertEqual(m["bulk_de"]["n_normal"], 66)
        self.assertEqual(m["bulk_de"]["n_t2d"], 11)
        self.assertEqual(m["markers"]["per_cell_type"], {c: 100 for c in CELL_TYPES})
        self.assertEqual(len(pd.read_csv(d / "04.BulkCellMapping/cell_type_markers.tsv", sep="\t")), 600)
        self.assertEqual(m["status"], "consistent")
        self.assertTrue(m["direction_vs_music_trend"]["beta"]["beta_score_negative"])
        self.assertEqual(m["direction_vs_music_trend"]["n_sign_agree_with_j1_music"], 6)
        pb = json.loads((d / "05.PseudobulkDE/pseudobulk_summary.json").read_text())
        self.assertEqual(pb["de"]["min_cells"], 3)
        self.assertEqual(pb["design"]["input_cells"], 2038)
        self.assertEqual(sum(v["n_samples_retained"] for v in pb["per_cell_type"].values()), 56)
        de = pd.read_csv(d / "05.PseudobulkDE/muscat_de_all.tsv", sep="\t")
        self.assertEqual(len(de), 75652)
        self.assertEqual(de["cell_type"].nunique(), 6)
        comp = pd.read_csv(d / "05.PseudobulkDE/pseudobulk_vs_bulk.tsv", sep="\t")
        self.assertEqual(len(comp), 6)


if __name__ == "__main__":
    unittest.main()
