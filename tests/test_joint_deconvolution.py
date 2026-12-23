"""Tests for J1 joint deconvolution statistics and generated outputs (no R calls)."""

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

import numpy as np
import pandas as pd

from omicsflow.joint.deconvolution import (
    AGREEMENT_THRESHOLDS,
    CELL_TYPES,
    KNOWN_TRUTH_THRESHOLDS,
    TOLERANCE,
    TUTORIAL,
    fit_beta_regression,
    group_differences,
    known_truth_metrics,
    method_agreement,
    tutorial_comparison,
)

ROOT = Path(__file__).resolve().parents[1]
RUNS = Path(os.environ.get("OMICSFLOW_JOINT_RUNS", ROOT / ".cache" / "joint_runs"))


def _tutorial_regressions():
    regs = {}
    for method in ("music", "nnls"):
        ref = TUTORIAL[method]
        regs[method] = {
            "n": 77, "r_squared": ref["r_squared"], "adj_r_squared": ref["adj_r_squared"],
            "residual_se": 0.1, "f_statistic": 5.0, "f_pvalue": 0.001,
            "terms": {
                "intercept": {"term": "Intercept", "estimate": ref["intercept"],
                              "std_error": 0.01, "t_value": 80.0, "p_value": 1e-10},
                "hba1c": {"term": "HbA1c", "estimate": ref["hba1c"],
                          "std_error": ref["hba1c_se"], "t_value": -2.4,
                          "p_value": ref["hba1c_p"]},
                "age": {"term": "Age", "estimate": ref["age"],
                        "std_error": 0.01, "t_value": 0.3, "p_value": 0.7},
                "bmi": {"term": "BMI", "estimate": ref["bmi"],
                        "std_error": 0.01, "t_value": -1.0, "p_value": 0.3},
                "genderFemale": {"term": "GenderFemale", "estimate": ref["genderFemale"],
                                 "std_error": 0.01, "t_value": -1.0, "p_value": 0.3},
            },
        }
    return regs


class JointStatisticsTests(unittest.TestCase):
    def test_beta_regression_recovers_known_coefficients(self):
        rng = np.random.default_rng(7)
        n = 60
        hba1c = rng.uniform(5.0, 9.0, n)
        age = rng.uniform(30, 70, n)
        bmi = rng.uniform(20, 35, n)
        gender = rng.choice(["Male", "Female"], n)
        beta = 0.9 - 0.06 * hba1c + 0.002 * age - 0.01 * bmi - 0.08 * (gender == "Female")
        meta = pd.DataFrame({
            "sample": [f"S{i}" for i in range(n)], "hba1c": hba1c, "age": age,
            "bmi": bmi, "gender": gender,
        })
        prop = pd.DataFrame({"sample": meta["sample"], "beta": beta})
        for ct in CELL_TYPES:
            if ct != "beta":
                prop[ct] = 0.0
        res = fit_beta_regression(prop, meta)
        self.assertEqual(res["n"], n)
        self.assertAlmostEqual(res["terms"]["hba1c"]["estimate"], -0.06, places=6)
        self.assertAlmostEqual(res["r_squared"], 1.0, places=6)
        self.assertEqual(set(res["terms"]), {"intercept", "hba1c", "age", "bmi", "genderFemale"})

    def test_tutorial_comparison_thresholds(self):
        regs = _tutorial_regressions()
        df, summary = tutorial_comparison(regs)
        self.assertEqual(len(df), 14)
        self.assertTrue(summary["methods"]["music"]["passed"])
        self.assertTrue(summary["methods"]["nnls"]["passed"])
        self.assertEqual(summary["tolerance"], TOLERANCE)
        # A slope outside the pre-registered tolerance must fail, not be tuned away.
        bad = _tutorial_regressions()
        bad["music"]["terms"]["hba1c"]["estimate"] = TUTORIAL["music"]["hba1c"] + 0.01
        _, bad_summary = tutorial_comparison(bad)
        self.assertFalse(bad_summary["methods"]["music"]["passed"])
        self.assertFalse(bad_summary["methods"]["music"]["checks"]["slope_within_tolerance"])

    def test_group_differences_flags_shifted_type(self):
        rng = np.random.default_rng(11)
        samples = [f"S{i}" for i in range(40)]
        meta = pd.DataFrame({
            "sample": samples,
            "disease_group": ["T2D"] * 10 + ["Normal"] * 30,
        })
        rows = []
        for i in range(40):
            vals = {"sample": samples[i]}
            for j, ct in enumerate(CELL_TYPES):
                base = 0.15
                vals[ct] = base + rng.normal(0, 0.005)
            if i < 10:
                vals["beta"] -= 0.08
                vals["acinar"] += 0.08
            rows.append(vals)
        prop = pd.DataFrame(rows)
        gd = group_differences(prop, meta, "music")
        self.assertEqual(len(gd), 6)
        beta = gd[gd["cell_type"] == "beta"].iloc[0]
        self.assertLess(beta["mean_diff_t2d_minus_normal"], -0.05)
        self.assertLess(beta["welch_q"], 0.05)
        self.assertEqual(int(beta["n_t2d"]), 10)
        self.assertEqual(int(beta["n_normal"]), 30)

    def test_group_differences_flips_with_reference_group(self):
        meta = pd.DataFrame({"sample": [f"s{i}" for i in range(8)],
                             "disease_group": ["T2D"] * 4 + ["Normal"] * 4})
        prop = pd.DataFrame({"sample": meta["sample"]})
        for k, ct in enumerate(CELL_TYPES):
            prop[ct] = [0.1 + 0.01 * ((i * (k + 1)) % 5) for i in range(8)]
        default = group_differences(prop, meta, "music")
        swapped = group_differences(prop, meta, "music", "T2D")
        self.assertNotIn("mean_diff_t2d_minus_normal", swapped.columns)
        for a, b in zip(default["mean_diff_t2d_minus_normal"], swapped["mean_diff_normal_minus_t2d"]):
            self.assertAlmostEqual(a, -b)
        self.assertEqual(default["n_t2d"].tolist(), swapped["n_t2d"].tolist())

    def test_method_agreement_identical_and_deviating(self):
        samples = [f"S{i}" for i in range(20)]
        music = pd.DataFrame({"sample": samples})
        bisque = pd.DataFrame({"sample": samples})
        rng = np.random.default_rng(3)
        for ct in CELL_TYPES:
            v = rng.dirichlet(np.ones(6), size=20)[:, CELL_TYPES.index(ct)]
            music[ct] = v
            bisque[ct] = v
        per_type, summary = method_agreement(music, bisque)
        self.assertEqual(len(per_type), 6)
        self.assertAlmostEqual(summary["median_type_pearson_r"], 1.0, places=6)
        self.assertAlmostEqual(summary["overall_pearson_r"], 1.0, places=6)
        self.assertEqual(summary["status"], "pass")
        self.assertEqual(summary["thresholds"], AGREEMENT_THRESHOLDS)
        # Reverse sample order in BisqueRNA -> per-type and overall correlations fail.
        bad = music.copy()
        for ct in CELL_TYPES:
            bad[ct] = music[ct].to_numpy()[::-1]
        _, bad_summary = method_agreement(music, bad)
        self.assertEqual(bad_summary["status"], "deviation")
        self.assertFalse(bad_summary["checks"]["overall_pearson"])
        self.assertFalse(bad_summary["checks"]["median_type_pearson"])

    def test_known_truth_metrics_pass_and_deviation(self):
        rng = np.random.default_rng(5)
        n = 50
        rows = []
        for i in range(n):
            p = rng.dirichlet(np.ones(6))
            for j, ct in enumerate(CELL_TYPES):
                noise = rng.normal(0, 0.01)
                pred = max(0.0, p[j] + noise)
                rows.append({
                    "pseudo_bulk": f"PB{i:02d}", "cell_type": ct,
                    "true_proportion": p[j], "music_proportion": pred,
                    "music_nnls_proportion": pred,
                    # Shifted cell-type assignment: a deliberately wrong secondary method.
                    "bisque_proportion": p[(j + 3) % 6],
                })
        long_df = pd.DataFrame(rows)
        metrics, summary = known_truth_metrics(long_df)
        self.assertEqual(summary["thresholds"], KNOWN_TRUTH_THRESHOLDS)
        self.assertEqual(summary["status"], "deviation")
        self.assertEqual(summary["methods"]["music"]["status"], "pass")
        self.assertLess(summary["methods"]["music"]["rmsd"], 0.10)
        self.assertNotIn("status", summary["methods"]["music_nnls"])
        self.assertEqual(summary["methods"]["bisque"]["status"], "deviation")
        self.assertFalse(summary["methods"]["bisque"]["checks"]["rmsd_le_threshold"])
        music_rows = metrics[metrics["method"] == "music"]
        self.assertEqual(len(music_rows), 6 * 2 + 4)

    def test_known_truth_generated_outputs(self):
        d = RUNS / "pancreas_joint"
        if not d.is_dir():
            self.skipTest(f"joint package {d} not generated")
        summary = json.loads((d / "02.Deconvolution/deconvolution_summary.json").read_text())
        self.assertEqual(summary["reference"]["genes"], 25453)
        self.assertEqual(summary["reference"]["cells"], 995)
        self.assertEqual(summary["bulk"]["samples"], 89)
        self.assertTrue(summary["tutorial_check"]["methods"]["music"]["passed"])
        self.assertTrue(summary["tutorial_check"]["methods"]["nnls"]["passed"])
        kt = json.loads((d / "03.KnownTruth/known_truth_summary.json").read_text())
        self.assertEqual(kt["thresholds"], KNOWN_TRUTH_THRESHOLDS)
        self.assertEqual(kt["methods"]["music"]["status"], "pass")
        self.assertEqual(kt["methods"]["bisque"]["status"], "deviation")
        long_df = pd.read_csv(d / "03.KnownTruth/known_truth_proportions.tsv", sep="\t")
        self.assertEqual(len(long_df), 300)
        self.assertEqual(long_df["pseudo_bulk"].nunique(), 50)
        for col in ("true_proportion", "music_proportion", "music_nnls_proportion", "bisque_proportion"):
            sums = long_df.groupby("pseudo_bulk")[col].sum()
            self.assertLess((sums - 1).abs().max(), 1e-6, col)
        agreement = json.loads((d / "02.Deconvolution/method_agreement.json").read_text())
        self.assertEqual(agreement["thresholds"], AGREEMENT_THRESHOLDS)
        self.assertEqual(agreement["status"], "deviation")
        self.assertLess(agreement["overall_pearson_r"], 0.75)
        self.assertGreaterEqual(agreement["median_type_pearson_r"], 0.70)


if __name__ == "__main__":
    unittest.main()
