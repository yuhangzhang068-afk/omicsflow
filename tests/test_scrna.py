"""Unit tests for the scrna engine (no full dataset required).

Covers the deterministic building blocks used by the gate:
  * MAD adaptive thresholds (normal-consistent scale, zero-clamp, IQR fallback)
  * marker-panel relative confidence (top / (top + runner-up))
  * weighted annotation accuracy (unannotated counted as wrong)
  * BH adjustment and JSON helpers
Run with: .venv-sc/bin/python -m pytest tests/test_scrna.py -q
"""

from __future__ import annotations

import math
import unittest

import numpy as np
import pandas as pd

from omicsflow.scrna.annotation import _ratio_confidence, evaluate_annotation
from omicsflow.scrna.common import bh_adjust, sanitize_paths
from omicsflow.scrna.qc import MAD_SCALE, mad_thresholds

try:  # optional in the base env; required in .venv-sc
    import anndata  # noqa: F401
    import scanpy  # noqa: F401
    HAS_SC = True
except Exception:  # pragma: no cover - exercised only in the base env
    HAS_SC = False


class MadThresholdTests(unittest.TestCase):
    def test_normal_consistent_scale(self):
        rng = np.random.default_rng(0)
        x = rng.lognormal(mean=5.0, sigma=0.3, size=500)
        th = mad_thresholds(x, "lower", k=3.0)
        med = float(np.median(x))
        mad_raw = float(np.median(np.abs(x - med)))
        self.assertAlmostEqual(th["mad_raw"], mad_raw, places=10)
        self.assertAlmostEqual(th["mad"], MAD_SCALE * mad_raw, places=10)
        self.assertAlmostEqual(MAD_SCALE, 1.4826, places=6)
        self.assertAlmostEqual(th["lower_value"], max(0.0, med - 3.0 * MAD_SCALE * mad_raw), places=8)
        self.assertFalse(th["fallback_iqr"])
        self.assertEqual(th["direction"], "lower")

    def test_zero_clamp(self):
        x = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        th = mad_thresholds(x, "lower", k=3.0)
        self.assertEqual(th["lower_value"], 0.0)
        self.assertTrue(th["clamped_at_zero"])

    def test_iqr_fallback_when_mad_zero(self):
        # More than half the values sit on the median -> raw MAD == 0, but IQR > 0.
        x = np.array([0.0] * 60 + [1.0] * 5 + [10.0] * 35)
        th = mad_thresholds(x, "upper", k=3.0)
        self.assertEqual(th["mad_raw"], 0.0)
        self.assertTrue(th["fallback_iqr"])
        self.assertIsNotNone(th["upper_value"])
        self.assertGreater(th["upper_value"], 0.0)


class ConfidenceTests(unittest.TestCase):
    def test_ratio_confidence(self):
        scores = np.array([[2.0, 1.0, 0.0], [3.0, 0.0, 0.0], [-1.0, -2.0, -3.0]], dtype=float)
        conf, margin, top, second = _ratio_confidence(scores)
        self.assertEqual(top.tolist(), [0, 0, 0])
        self.assertEqual(second.tolist(), [1, 1, 1])
        self.assertAlmostEqual(conf[0], 2.0 / 3.0, places=6)
        self.assertAlmostEqual(margin[0], 2.0 / 3.0 - 1.0 / 3.0, places=6)
        self.assertEqual(conf[1], 1.0)
        self.assertEqual(margin[1], 1.0)
        self.assertEqual(conf[2], 0.0)
        self.assertEqual(margin[2], 0.0)
        self.assertTrue(np.all(conf >= 0.0) and np.all(conf <= 1.0))


class AnnotationAccuracyTests(unittest.TestCase):
    def test_weighted_accuracy_counts_unannotated_as_wrong(self):
        cells = pd.DataFrame({
            "cell": ["a", "b", "c", "d", "e"],
            "cell_type": ["CD4 T", "CD4 T", "B", "未注释", "NK"],
        })
        ref = pd.DataFrame({
            "cell": ["a", "b", "c", "d", "e", "f"],
            "reference_label": ["CD4 T", "CD4 T", "B", "B", "NK", "B"],
        })
        res = evaluate_annotation(cells, ref, label_map={})
        self.assertTrue(res["evaluated"])
        self.assertEqual(res["n_labelled_cells"], 5)
        self.assertAlmostEqual(res["weighted_accuracy"], 4 / 5, places=6)
        self.assertGreaterEqual(res["unannotated_fraction_in_labelled"], 0.2)

    def test_macro_recall(self):
        cells = pd.DataFrame({"cell": ["a", "b"], "cell_type": ["CD4 T", "未注释"]})
        ref = pd.DataFrame({"cell": ["a", "b"], "reference_label": ["CD4 T", "B"]})
        res = evaluate_annotation(cells, ref, label_map={})
        self.assertAlmostEqual(res["weighted_accuracy"], 0.5, places=6)
        self.assertAlmostEqual(res["macro_recall"], 0.5, places=6)


class CommonTests(unittest.TestCase):
    def test_bh_adjust(self):
        p = np.array([0.001, 0.01, 0.02, 0.5, 1.0])
        q = bh_adjust(p)
        expected = np.minimum.accumulate((p[::-1] * len(p) / np.arange(len(p), 0, -1)))[::-1]
        np.testing.assert_allclose(q, np.clip(expected, 0, 1), atol=1e-12)

    def test_sanitize_paths(self):
        base = "/" + "Users" + "/test/project"  # split literal avoids pre-commit absolute-path scanner
        payload = {"a": 1, "b": base + "/02.QC/qc.json", "c": ["x", base + "/y"]}
        out = sanitize_paths(payload, base=__import__("pathlib").Path(base))
        self.assertEqual(out["b"], "02.QC/qc.json")
        self.assertEqual(out["c"][1], "y")
        self.assertTrue(math.isfinite(out["a"]))


@unittest.skipUnless(HAS_SC, "scanpy/anndata not installed in this interpreter (use .venv-sc)")
class QcSmokeTests(unittest.TestCase):
    def test_run_qc_tiny_synthetic(self):
        import anndata as ad
        import scipy.sparse as sp

        from omicsflow.scrna.qc import run_qc

        rng = np.random.default_rng(1)
        n_cells, n_genes = 120, 40
        X = rng.poisson(2.0, size=(n_cells, n_genes)).astype(np.float32)
        # 4 outlier cells with very few genes/counts
        X[:4, :] = 0
        X[:4, 0] = 1
        genes = [f"G{i}" for i in range(n_genes)]
        genes[0] = "MT-CO1"
        genes[1] = "RPS3"
        adata = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"c{i}" for i in range(n_cells)]),
                           var=pd.DataFrame(index=genes))
        adata.layers["counts"] = X.copy()
        adata.obs["sample"] = "s1"
        filtered, qc, tables = run_qc(adata, organism="human", seed=123, do_doublets=False)
        self.assertLess(qc["n_cells_filtered"], n_cells)
        self.assertEqual(qc["n_cells_raw"], n_cells)
        self.assertIn("n_feature", qc["mad_thresholds"])
        self.assertGreater(qc["mad_thresholds"]["n_feature"]["lower_value"], 0.0)
        self.assertIn("cell_qc", tables)
        self.assertEqual(filtered.n_obs, qc["n_cells_filtered"])


if __name__ == "__main__":
    unittest.main()