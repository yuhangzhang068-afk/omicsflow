"""Known-truth benchmark tests for 16S amplicon (OP 3.3): simulation, scoring, criteria, saved result."""

from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "benchmark_amplicon.py"
RESULT_JSON = ROOT / "docs" / "BENCHMARK_AMPLICON.json"


def _load_script():
    spec = importlib.util.spec_from_file_location("benchmark_amplicon", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BA = _load_script()


class SimulationTest(unittest.TestCase):
    def test_mixed_simulation_shape_truth_and_determinism(self):
        frame, truth, prop = BA.simulate(BA.SEED_MIXED, with_de=True)
        self.assertEqual(frame.shape, (BA.N_TAXA, 1 + 2 * BA.N_PER_GROUP))
        self.assertEqual(frame.columns[0], "feature_id")
        self.assertEqual(len(truth), BA.N_TAXA)
        self.assertEqual(int((truth["class"] == "up_target").sum()), BA.N_DE_EACH)
        self.assertEqual(int((truth["class"] == "down_target").sum()), BA.N_DE_EACH)
        self.assertEqual(int((truth["class"] == "null").sum()), BA.N_TAXA - 2 * BA.N_DE_EACH)
        self.assertEqual(prop.shape, (BA.N_TAXA, 2 * BA.N_PER_GROUP))
        np.testing.assert_allclose(prop.sum(axis=0), 1.0)
        frame2, truth2, _ = BA.simulate(BA.SEED_MIXED, with_de=True)
        pd.testing.assert_frame_equal(frame, frame2)
        pd.testing.assert_frame_equal(truth, truth2)

    def test_null_simulation_has_no_planted_difference(self):
        _, truth, prop = BA.simulate(BA.SEED_NULL, with_de=False)
        self.assertTrue((truth["true_log2fc"] == 0).all())
        self.assertTrue((truth["class"] == "null").all())
        # 两组真实比例相同
        half = BA.N_PER_GROUP
        np.testing.assert_allclose(prop[:, :half], prop[:, half:], atol=1e-12)

    def test_planted_direction_in_counts(self):
        frame, truth, _ = BA.simulate(7, with_de=True)
        merged = truth.merge(frame, on="feature_id")
        half = BA.N_PER_GROUP
        a_cols = frame.columns[1:1 + half]
        b_cols = frame.columns[1 + half:1 + 2 * half]
        up = merged[merged["class"] == "up_target"]
        down = merged[merged["class"] == "down_target"]
        up_ratio = up[list(b_cols)].mean(axis=1).to_numpy() / np.maximum(up[list(a_cols)].mean(axis=1).to_numpy(), 1e-9)
        down_ratio = down[list(b_cols)].mean(axis=1).to_numpy() / np.maximum(down[list(a_cols)].mean(axis=1).to_numpy(), 1e-9)
        self.assertGreater(float(np.median(up_ratio)), 1.5)
        self.assertLess(float(np.median(down_ratio)), 0.67)

    def test_abundance_reconstruction_is_high_on_simulated_counts(self):
        frame, _, prop = BA.simulate(BA.SEED_MIXED, with_de=True)
        recon = BA.abundance_reconstruction(frame, prop)
        self.assertGreaterEqual(recon["spearman_mean"], 0.90)
        self.assertLessEqual(recon["log2_abs_dev_median"], 0.5)


class ScoringAndCriteriaTest(unittest.TestCase):
    def test_score_counts_tp_fp_direction(self):
        truth = pd.DataFrame({
            "feature_id": ["T1", "T2", "T3", "T4", "T5", "T6"],
            "true_log2fc": [1.5, 1.5, -1.5, -1.5, 0.0, 0.0],
            "class": ["up_target", "up_target", "down_target", "down_target", "null", "null"],
        })
        cons = pd.DataFrame({
            "feature_id": ["T1", "T2", "T3", "T4", "T5", "T6"],
            "consensus_significant": [True, True, True, False, True, False],
            # T1 正确正；T2 正确但方向错；T3 真 DE 但方向错；T5 null 假阳
            "direction": ["+", "-", "+", "", "+", ""],
        })
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            cons.to_csv(out / "differential_consensus.tsv", sep="\t", index=False)
            res = {
                "beta_diversity": {"bray_curtis": {"permanova": {
                    "pseudo_f": 3.0, "r2": 0.5, "p_value": 0.001, "significant": True}}},
                "da": {"methods": {m: {"status": "ok"} for m in ("ancombc", "maaslin2", "linda", "aldex2")}},
            }
            scored = BA.score(res, out, truth)
        self.assertEqual(scored["consensus_calls"], 4)
        self.assertEqual(scored["true_positives"], 3)
        self.assertEqual(scored["false_positives"], 1)
        self.assertEqual(scored["recall_strong"], 0.75)
        self.assertEqual(scored["fpr_null"], 0.5)
        self.assertAlmostEqual(scored["direction_accuracy"], 1 / 3, places=4)
        self.assertIsNone(scored["fdp_consensus"])  # calls = 4 < 5 → 按预登记不计算

    def test_evaluate_pass_and_fail(self):
        mixed = {
            "permanova_bray_curtis": {"p_value": 0.001, "r2": 0.50},
            "recall_strong": 0.90, "fpr_null": 0.02, "direction_accuracy": 0.95, "fdp_consensus": 0.10,
        }
        recon = {"spearman_mean": 0.97, "log2_abs_dev_median": 0.2}
        null = {"fpr_null": 0.01, "consensus_calls": 1}
        verdict = BA.evaluate(mixed, recon, null)
        self.assertEqual(verdict["status"], "PASS")
        bad = dict(mixed, recall_strong=0.10)
        verdict_bad = BA.evaluate(bad, recon, null)
        self.assertEqual(verdict_bad["status"], "FAIL")
        self.assertIn("recall_strong", verdict_bad["failures"])

    def test_evaluate_nulls_fdp_na_is_allowed(self):
        mixed = {
            "permanova_bray_curtis": {"p_value": 0.001, "r2": 0.50},
            "recall_strong": 0.90, "fpr_null": 0.02, "direction_accuracy": 0.95, "fdp_consensus": None,
        }
        verdict = BA.evaluate(mixed, {"spearman_mean": 0.97, "log2_abs_dev_median": 0.2},
                              {"fpr_null": 0.0, "consensus_calls": 0})
        self.assertEqual(verdict["status"], "PASS")
        self.assertIsNone(verdict["checks"]["fdp_consensus"]["passed"])


class SavedResultTest(unittest.TestCase):
    def test_saved_benchmark_passes_and_matches_preregistered_thresholds(self):
        self.assertTrue(RESULT_JSON.exists(), "先运行 scripts/benchmark_amplicon.py 生成结果")
        report = json.loads(RESULT_JSON.read_text(encoding="utf-8"))
        self.assertEqual(report["schema"], "omicsflow.amplicon_benchmark/1")
        self.assertEqual(report["status"], "PASS")
        self.assertEqual(report["failures"], [])
        self.assertEqual(report["seeds"], {"mixed": BA.SEED_MIXED, "null": BA.SEED_NULL})
        self.assertEqual(report["design"]["n_taxa"], 60)
        self.assertEqual(report["design"]["n_per_group"], 8)
        self.assertEqual(report["design"]["lfc_strong"], 1.5)
        self.assertEqual(report["design"]["alpha_da"], 0.10)
        # 所有预登记检查都必须有记录且通过
        for key, (op, threshold) in BA.THRESHOLDS.items():
            self.assertIn(key, report["checks"])
            check = report["checks"][key]
            self.assertEqual(check["threshold"], threshold)
            self.assertEqual(check["op"], op)
            self.assertTrue(check["passed"], msg=f"{key}: {check}")
        self.assertEqual(report["mixed"]["da_method_status"],
                         {m: "ok" for m in ("ancombc", "maaslin2", "linda", "aldex2")})
        self.assertEqual(report["null"]["da_method_status"],
                         {m: "ok" for m in ("ancombc", "maaslin2", "linda", "aldex2")})
        self.assertTrue((ROOT / "docs" / "AMPLICON_RULES.md").exists())


if __name__ == "__main__":
    unittest.main()