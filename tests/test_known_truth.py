"""Known-truth benchmark tests (OP 2.5): simulation determinism, scoring, criteria, saved result."""

from __future__ import annotations

import importlib.util
import json
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "benchmark_known_truth.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("benchmark_known_truth", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


KT = _load_script()


class SimulationTest(unittest.TestCase):
    def test_mixed_simulation_shape_truth_and_determinism(self):
        small = (("strong", 2.0, 20), ("moderate", 1.0, 20), ("weak", 0.5, 20))
        counts, truth = KT.simulate_counts(123, n_genes=400, n_per_group=3, de_spec=small)
        self.assertEqual(list(counts.columns[:2]), ["gene_id", "gene_name"])
        self.assertEqual(counts.shape, (400, 2 + 6))
        self.assertEqual(list(counts.columns[2:]), ["C1", "C2", "C3", "T1", "T2", "T3"])
        values = counts.iloc[:, 2:].to_numpy()
        self.assertTrue(np.issubdtype(values.dtype, np.integer))
        self.assertGreaterEqual(values.min(), 0)
        self.assertEqual(len(truth), 400)
        counts_again, truth_again = KT.simulate_counts(123, n_genes=400, n_per_group=3, de_spec=small)
        pd.testing.assert_frame_equal(counts, counts_again)
        pd.testing.assert_frame_equal(truth, truth_again)

    def test_truth_contains_three_tiers_and_pure_null_has_none(self):
        _, truth = KT.simulate_counts(KT.SEEDS["mixed"])
        self.assertEqual(len(truth), KT.N_GENES)
        self.assertEqual(len(truth), 8000)
        self.assertEqual(int((truth["tier"] != "null").sum()), 800)
        counts_by_tier = truth["tier"].value_counts().to_dict()
        self.assertEqual(counts_by_tier, {"strong": 200, "moderate": 300, "weak": 300, "null": 7200})
        strong = truth[truth["tier"] == "strong"]
        self.assertEqual(int((strong["true_log2fc"] > 0).sum()), 100)
        self.assertEqual(int((strong["true_log2fc"] < 0).sum()), 100)
        _, null_truth = KT.simulate_counts(KT.SEEDS["null"], n_genes=200, n_per_group=3, de_spec=())
        self.assertTrue((null_truth["tier"] == "null").all())
        self.assertTrue((null_truth["true_log2fc"] == 0).all())

    def test_group_effect_direction_is_planted(self):
        counts, truth = KT.simulate_counts(7, n_genes=600, n_per_group=6,
                                           de_spec=(("strong", 2.0, 40), ("moderate", 1.0, 40), ("weak", 0.5, 40)))
        merged = truth.merge(counts[["gene_id", "C1", "C2", "T1", "T2"]], on="gene_id")
        up = merged[merged["true_log2fc"] == 2.0]
        down = merged[merged["true_log2fc"] == -2.0]
        self.assertGreater(up[["T1", "T2"]].to_numpy().mean(), up[["C1", "C2"]].to_numpy().mean())
        self.assertLess(down[["T1", "T2"]].to_numpy().mean(), down[["C1", "C2"]].to_numpy().mean())


class ScoringTest(unittest.TestCase):
    def _fixture(self):
        truth = pd.DataFrame({
            "gene_id": ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8"],
            "true_log2fc": [2.0, -2.0, 1.0, 1.0, 0.5, 0.5, 0.0, 0.0],
            "tier": ["strong", "strong", "moderate", "moderate", "weak", "weak", "null", "null"],
        })
        table = pd.DataFrame({
            "gene_id": ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8"],
            "log2FoldChange": [2.1, 2.0, 0.9, 0.9, 0.4, 0.4, 0.3, 0.0],
            # G1 true positive; G2 wrong direction; G3 true positive; G4 ns; G5, G6 ns;
            # G7 false positive null; G8 ns
            "pvalue": [1e-6, 1e-6, 1e-4, 0.2, 0.05, 0.2, 1e-4, 0.9],
            "padj": [1e-5, 1e-5, 1e-3, 0.4, 0.2, 0.4, 1e-3, 0.95],
        })
        return table, truth

    def test_score_table_counts_tp_fp_direction_and_tiers(self):
        table, truth = self._fixture()
        result = KT.score_table(table, truth, 0.05)
        self.assertEqual(result["n_true_de"], 6)
        self.assertEqual(result["n_null"], 2)
        self.assertEqual(result["n_significant"], 4)  # G1, G2, G3, G7
        self.assertEqual(result["tp"], 2)
        self.assertEqual(result["wrong_direction"], 1)
        self.assertEqual(result["fp_null"], 1)
        self.assertEqual(result["fn"], 3)
        self.assertEqual(result["recall_strong"], 0.5)  # G1 found, G2 flipped
        self.assertEqual(result["recall_moderate"], 0.5)  # G3 found, G4 not
        self.assertEqual(result["recall_weak"], 0.0)
        self.assertEqual(result["fpr_null"], 0.5)
        self.assertAlmostEqual(result["fdp"], 2 / 4, places=4)  # 1 wrong direction + 1 null FP
        self.assertAlmostEqual(result["direction"], 2 / 3, places=4)

    def test_null_scoring_and_criteria(self):
        table = pd.DataFrame({"pvalue": [0.001, 0.5, 0.03], "padj": [0.05, 0.9, 0.08]})
        null = KT.score_null(table)
        self.assertEqual(null["null_rejections"], 0)
        self.assertAlmostEqual(null["null_p_lt_005"], 2 / 3, places=4)
        good = {"recall_strong": 1.0, "recall_moderate": 0.8, "fpr_null": 0.005, "fdp": 0.05,
                "direction": 1.0, "null_rejections": 0, "null_p_lt_005": 0.05}
        verdict = KT.evaluate(good)
        self.assertEqual(verdict["status"], "PASS")
        bad = {**good, "fpr_null": 0.02, "null_rejections": 6}
        verdict = KT.evaluate(bad)
        self.assertEqual(verdict["status"], "FAIL")
        self.assertEqual(set(verdict["failures"]), {"fpr_null", "null_rejections"})

    def test_thresholds_match_preregistered_rules_document(self):
        rules = (ROOT / "docs" / "KNOWN_TRUTH_RULES.md").read_text(encoding="utf-8")
        for name, (op, value) in KT.THRESHOLDS.items():
            self.assertIn(name, rules)
            symbol = "≥" if op == ">=" else "≤"
            self.assertIn(symbol, rules)
            self.assertIn(f"{value:g}", rules)


class SavedResultTest(unittest.TestCase):
    def test_committed_benchmark_result_is_consistent(self):
        path = ROOT / "docs" / "BENCHMARK_KNOWN_TRUTH.json"
        report = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(report["schema"], "omicsflow.known_truth/1")
        self.assertEqual(report["alpha_primary"], 0.05)
        self.assertEqual(report["seeds"], KT.SEEDS)
        self.assertEqual(report["status"], "PASS")
        self.assertEqual(report["failures"], [])
        for name, check in report["checks"]["checks"].items():
            op, threshold = KT.THRESHOLDS[name]
            self.assertEqual(check["op"], op)
            self.assertEqual(check["threshold"], threshold)
            self.assertTrue(check["ok"])
        mixed = report["mixed"]["alpha_005"]
        self.assertGreaterEqual(mixed["recall_strong"], 0.90)
        self.assertGreaterEqual(mixed["recall_moderate"], 0.60)
        self.assertLessEqual(mixed["fpr_null"], 0.010)
        self.assertLessEqual(mixed["fdp"], 0.080)
        self.assertEqual(mixed["wrong_direction"], 0)
        md = (ROOT / "docs" / "BENCHMARK_KNOWN_TRUTH.md").read_text(encoding="utf-8")
        self.assertIn("总结论：**PASS**", md)
        self.assertIn("KNOWN_TRUTH_RULES.md", md)


if __name__ == "__main__":
    unittest.main()