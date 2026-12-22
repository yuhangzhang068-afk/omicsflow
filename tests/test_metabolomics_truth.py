"""Known-truth benchmark tests for metabolomics (OP 4.1–4.3): simulation, scoring, criteria, saved result."""

from __future__ import annotations

import importlib.util
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "benchmark_metabolomics.py"
RESULT_JSON = ROOT / "docs" / "BENCHMARK_METABOLOMICS.json"


def _load_script():
    spec = importlib.util.spec_from_file_location("benchmark_metabolomics", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BM = _load_script()


def _r_available() -> bool:
    if shutil.which("Rscript") is None:
        return False
    proc = subprocess.run(
        ["Rscript", "-e", "suppressPackageStartupMessages(library(impute)); cat('ok')"],
        capture_output=True, text=True,
    )
    return proc.returncode == 0 and "ok" in proc.stdout


class SimulationTest(unittest.TestCase):
    def test_mixed_simulation_shape_truth_determinism(self):
        raw, meta, truth, raw_full = BM.simulate(BM.SEED_MIXED, with_de=True)
        self.assertEqual(raw.shape, (BM.N_FEATURES, 2 * BM.N_PER_GROUP + BM.N_QC))
        self.assertEqual(int((truth["class"] == "up_target").sum()), BM.N_DE_EACH)
        self.assertEqual(int((truth["class"] == "down_target").sum()), BM.N_DE_EACH)
        self.assertEqual(meta["sample_type"].tolist().count("QC"), BM.N_QC)
        self.assertTrue(0 < int(raw.isna().sum().sum()) < raw.size * 0.2)
        self.assertEqual(int(raw_full.isna().sum().sum()), 0)
        raw2, meta2, truth2, _ = BM.simulate(BM.SEED_MIXED, with_de=True)
        pd.testing.assert_frame_equal(raw, raw2)
        pd.testing.assert_frame_equal(truth, truth2)

    def test_null_simulation_has_no_planted_effect(self):
        _, _, truth, _ = BM.simulate(BM.SEED_NULL, with_de=False)
        self.assertTrue((truth["true_log2fc"] == 0).all())
        self.assertTrue((truth["class"] == "null").all())

    def test_planted_direction_in_log2_medians(self):
        raw, meta, truth, raw_full = BM.simulate(7, with_de=True)
        log2_full = np.log2(raw_full)
        a_cols = [s for s in meta.index if meta.at[s, "group"] == "A"]
        b_cols = [s for s in meta.index if meta.at[s, "group"] == "B"]
        m = truth.merge(pd.DataFrame({"feature_id": log2_full.index,
                                      "diff": log2_full[b_cols].mean(axis=1).to_numpy()
                                      - log2_full[a_cols].mean(axis=1).to_numpy()}), on="feature_id")
        up = m[m["class"] == "up_target"]["diff"].median()
        down = m[m["class"] == "down_target"]["diff"].median()
        null_abs = m[m["class"] == "null"]["diff"].abs().median()
        self.assertGreater(up, 0.7)
        self.assertLess(down, -0.7)
        self.assertLess(null_abs, 0.4)


class ScoringTest(unittest.TestCase):
    def test_score_linear_counts(self):
        truth = pd.DataFrame({
            "feature_id": ["T1", "T2", "T3", "N1", "N2"],
            "true_log2fc": [1.0, 1.0, -1.0, 0.0, 0.0],
            "class": ["up_target", "up_target", "down_target", "null", "null"],
        })
        lin = pd.DataFrame({
            "feature_id": ["T1", "T2", "T3", "N1", "N2"],
            "log2FC": [0.9, 0.8, 0.5, 0.1, 0.2],  # T3 方向错；N1 假阳
            "pvalue": [1e-4, 1e-4, 1e-4, 0.01, 0.3],
            "significant": [True, True, True, True, False],
        })
        s = BM.score_linear(lin, truth)
        self.assertEqual(s["true_positives"], 3)
        self.assertEqual(s["false_positives"], 1)
        self.assertAlmostEqual(s["recall"], 1.0)
        self.assertAlmostEqual(s["fpr_null"], 0.5)
        self.assertAlmostEqual(s["direction_accuracy"], 2 / 3, places=4)

    def test_score_ratio_counts(self):
        truth = pd.DataFrame({
            "ratio_id": ["R1", "R2", "R3", "N1", "N2"],
            "true_log2fc": [2.0, -2.0, 2.0, 0.0, 0.0],
            "class": ["true", "true", "true", "null", "null"],
        })
        out = pd.DataFrame({
            "ratio_id": ["R1", "R2", "R3", "N1", "N2"],
            "log2FC": [1.9, 1.5, 1.8, 0.1, 0.2],  # R2 方向错；N1 假阳
            "pvalue": [1e-3, 1e-3, 1e-3, 0.01, 0.2],
            "significant": [True, True, True, True, False],
        })
        s = BM.score_ratio(out, truth)
        self.assertEqual(s["true_positives"], 3)
        self.assertEqual(s["false_positives"], 1)
        self.assertAlmostEqual(s["direction_accuracy"], 2 / 3, places=4)


class SavedResultTest(unittest.TestCase):
    def test_saved_json_exists_and_all_checks_pass(self):
        self.assertTrue(RESULT_JSON.exists())
        rep = json.loads(RESULT_JSON.read_text(encoding="utf-8"))
        self.assertEqual(rep["status"], "PASS")
        self.assertEqual(rep["failures"], [])
        checks = rep["checks"]
        self.assertTrue(checks["linear_recall"]["passed"])
        self.assertTrue(checks["linear_fpr_null"]["passed"])
        self.assertTrue(checks["linear_direction_accuracy"]["passed"])
        self.assertTrue(checks["linear_fdp"]["passed"])
        self.assertTrue(checks["ratio_recall"]["passed"])
        self.assertTrue(checks["ratio_fpr_null"]["passed"])
        self.assertTrue(checks["plsda_mixed_cv_ba"]["passed"])
        self.assertTrue(checks["plsda_null_cv_ba"]["passed"])
        self.assertTrue(checks["qc_cv_median_in_range"]["passed"])
        self.assertTrue(checks["imputation_rmse_vs_r"]["passed"])
        self.assertTrue(checks["reference_lm_p"]["passed"])
        self.assertTrue(checks["reference_pqn_factor"]["passed"])
        self.assertEqual(rep["seeds"], {"mixed": 20261220, "null": 20261221})
        self.assertLessEqual(rep["linear"]["recall"], 1.0)
        self.assertGreaterEqual(rep["linear"]["recall"], 0.70)

    def test_saved_markdown_mentions_key_numbers(self):
        md = (ROOT / "docs" / "BENCHMARK_METABOLOMICS.md").read_text(encoding="utf-8")
        self.assertIn("总结论：PASS", md)
        self.assertIn("imputation_rmse_vs_r", md)
        self.assertIn("未验证", md)


@unittest.skipUnless(_r_available(), "Rscript + impute::impute.knn 不可用")
class ReproduceTest(unittest.TestCase):
    def test_rerun_benchmark_reproduces_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            proc = subprocess.run(
                [str(Path(__import__("sys").executable)), str(SCRIPT),
                 "--out-dir", str(tmp / "docs"), "--cache-dir", str(tmp / "cache")],
                capture_output=True, text=True, timeout=600,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stdout[-800:] + proc.stderr[-800:])
            rep = json.loads((tmp / "docs" / "BENCHMARK_METABOLOMICS.json").read_text(encoding="utf-8"))
            self.assertEqual(rep["status"], "PASS")
            self.assertEqual(rep["failures"], [])


if __name__ == "__main__":
    unittest.main()
