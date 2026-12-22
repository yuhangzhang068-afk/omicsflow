"""16S amplicon downstream tests (OP 3.2 + 3.4 rules): pure Python parts + optional R integration."""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.amplicon import (
    AmpliconError,
    WARNING_TEXTS,
    alpha_diversity,
    assess_warnings,
    beta_distances,
    clr_transform,
    filter_features,
    permdisp,
    permanova,
    run_amplicon,
)


def _counts(seed: int = 7, n_taxa: int = 12, n_samples: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    base = rng.lognormal(3.0, 1.0, n_taxa)
    base = base / base.sum()
    mu = np.outer(base, np.ones(n_samples)) * 5000
    if n_samples >= 8:
        mu[:3, n_samples // 2:] *= 4.0
    counts = rng.poisson(mu).astype(float)
    return pd.DataFrame(counts, index=[f"T{i:02d}" for i in range(n_taxa)],
                        columns=[f"S{i}" for i in range(n_samples)])


def _meta(n_samples: int = 8, extra: dict | None = None) -> pd.DataFrame:
    rows = []
    for i in range(n_samples):
        row = {"sample": f"S{i}", "group": "A" if i < n_samples // 2 else "B"}
        if extra:
            for k, v in extra.items():
                row[k] = v(i) if callable(v) else v
        rows.append(row)
    return pd.DataFrame(rows).set_index("sample")


def _write_inputs(tmp: str, counts: pd.DataFrame, meta: pd.DataFrame) -> tuple[Path, Path]:
    cpath = Path(tmp) / "table.tsv"
    opath = Path(tmp) / "obs.tsv"
    frame = counts.copy()
    frame.insert(0, "feature_id", frame.index)
    frame.to_csv(cpath, sep="\t", index=False)
    meta.reset_index().to_csv(opath, sep="\t", index=False)
    return cpath, opath


def _has_r_da() -> bool:
    if not shutil.which("Rscript"):
        return False
    try:
        proc = subprocess.run(
            ["Rscript", "-e", "suppressPackageStartupMessages({library(ANCOMBC); library(Maaslin2); library(MicrobiomeStat); library(ALDEx2)})"],
            capture_output=True, text=True, timeout=180)
        return proc.returncode == 0
    except Exception:  # noqa: BLE001
        return False


class CoreMathTest(unittest.TestCase):
    def test_filter_features_thresholds(self):
        counts = pd.DataFrame({
            "S1": [10.0, 1.0, 3.0, 0.0],
            "S2": [0.0, 1.0, 3.0, 0.0],
            "S3": [5.0, 0.0, 3.0, 0.0],
            "S4": [5.0, 0.0, 3.0, 0.0],
        }, index=["keep", "lowtotal", "keep2", "zero"])
        out = filter_features(counts, min_total=10, min_prevalence=0.25)
        self.assertEqual(list(out.index), ["keep", "keep2"])
        self.assertEqual(list(filter_features(counts, min_total=10, min_prevalence=0.9).index), ["keep2"])

    def test_clr_transform_zero_sum_and_positive_extreme(self):
        counts = pd.DataFrame({"S1": [1.0, 10.0, 100.0], "S2": [0.0, 5.0, 20.0]}, index=list("abc"))
        clr = clr_transform(counts, pseudocount=0.5)
        self.assertAlmostEqual(float(clr["S1"].sum()), 0.0, places=10)
        self.assertAlmostEqual(float(clr["S2"].sum()), 0.0, places=10)
        # S1 中 b 是 a 的 10 倍 → 比值 = log((10.5)/(1.5))
        self.assertAlmostEqual(float(clr.at["b", "S1"] - clr.at["a", "S1"]), np.log(10.5 / 1.5), places=10)
        self.assertTrue(np.isfinite(clr.to_numpy()).all())

    def test_alpha_diversity_known_values(self):
        counts = pd.DataFrame({"S1": [5.0, 5.0, 0.0], "S2": [10.0, 0.0, 0.0]}, index=list("abc"))
        ad = alpha_diversity(counts)
        self.assertEqual(int(ad.at["S1", "observed"]), 2)
        self.assertAlmostEqual(float(ad.at["S1", "shannon"]), np.log(2), places=4)
        self.assertAlmostEqual(float(ad.at["S1", "simpson"]), 0.5, places=4)
        self.assertEqual(int(ad.at["S2", "observed"]), 1)
        self.assertAlmostEqual(float(ad.at["S2", "shannon"]), 0.0, places=4)
        self.assertAlmostEqual(float(ad.at["S2", "simpson"]), 0.0, places=4)

    def test_beta_distances_symmetric_and_known_bray(self):
        counts = pd.DataFrame({
            "S1": [1.0, 3.0],
            "S2": [3.0, 1.0],
            "S3": [1.0, 3.0],
        }, index=["a", "b"])
        dists = beta_distances(counts)
        bc = dists["bray_curtis"]
        self.assertAlmostEqual(float(bc[0, 1]), 0.5, places=10)
        self.assertEqual(float(bc[0, 2]), 0.0)
        self.assertEqual(float(dists["jaccard"][0, 1]), 0.0)  # 都检出 a,b
        self.assertTrue(np.allclose(dists["aitchison"], dists["aitchison"].T))
        np.testing.assert_allclose(np.diag(dists["aitchison"]), 0.0, atol=1e-12)

    def test_permanova_separated_groups_significant(self):
        rng = np.random.default_rng(3)
        n = 12
        x = np.vstack([rng.normal(0, 0.1, (n // 2, 4)), rng.normal(5, 0.1, (n // 2, 4))])
        d = np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(-1))
        labels = ["A"] * (n // 2) + ["B"] * (n // 2)
        res = permanova(d, labels, permutations=199, seed=11)
        self.assertTrue(res["significant"])
        self.assertGreater(res["r2"], 0.9)
        self.assertLessEqual(res["p_value"], 0.01)

    def test_permanova_identical_groups_not_significant(self):
        d = np.zeros((4, 4), dtype=float)
        res = permanova(d, ["A", "A", "B", "B"], permutations=99, seed=1)
        self.assertEqual(res["pseudo_f"], 0.0)
        self.assertEqual(res["p_value"], 1.0)
        self.assertFalse(res["significant"])

    def test_permdisp_detects_different_dispersion(self):
        rng = np.random.default_rng(5)
        x = np.vstack([rng.normal(0, 0.1, (6, 3)), rng.normal(0, 2.0, (6, 3))])
        d = np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(-1))
        labels = ["A"] * 6 + ["B"] * 6
        res = permdisp(d, labels, permutations=299, seed=4)
        self.assertTrue(res["significant"])
        self.assertGreater(res["mean_distance_to_centroid"]["B"], res["mean_distance_to_centroid"]["A"])

    def test_run_amplicon_python_only(self):
        counts = _counts()
        meta = _meta()
        with tempfile.TemporaryDirectory() as tmp:
            cpath, opath = _write_inputs(tmp, counts, meta)
            out = Path(tmp) / "out"
            res = run_amplicon(cpath, opath, out, permutations=99, seed=1, skip_da=True)
            self.assertEqual(res["da"]["status"], "skipped")
            self.assertTrue((out / "amplicon.json").exists())
            self.assertTrue((out / "amplicon_report.md").exists())
            self.assertTrue((out / "alpha_diversity.tsv").exists())
            self.assertTrue((out / "permanova.tsv").exists())
            saved = json.loads((out / "amplicon.json").read_text(encoding="utf-8"))
            self.assertEqual(saved["input"]["n_samples"], 8)
            self.assertIn("W_NO_NEGATIVE_CONTROL", [w["code"] for w in saved["warnings"]])
            rep = (out / "amplicon_report.md").read_text(encoding="utf-8")
            self.assertIn("未提供阴性对照", rep)

    def test_run_amplicon_rejects_empty_after_filter(self):
        counts = _counts(n_taxa=3, n_samples=4)
        counts.iloc[:, :] = 0
        counts.iloc[0, 0] = 5  # 总计数 5 < 10 → 全被过滤
        meta = _meta(4)
        with tempfile.TemporaryDirectory() as tmp:
            cpath, opath = _write_inputs(tmp, counts, meta)
            with self.assertRaises(AmpliconError) as ctx:
                run_amplicon(cpath, opath, Path(tmp) / "out", skip_da=True, permutations=9)
            self.assertEqual(ctx.exception.code, "E_AMPLICON_EMPTY")


class WarningsTest(unittest.TestCase):
    def test_no_negative_control_warning_text(self):
        counts = _counts()
        meta = _meta()
        info = assess_warnings(counts, meta)
        self.assertFalse(info["negative_control_present"])
        codes = [w["code"] for w in info["warnings"]]
        self.assertEqual(codes, ["W_NO_NEGATIVE_CONTROL"])
        self.assertEqual(info["warnings"][0]["message"], WARNING_TEXTS["W_NO_NEGATIVE_CONTROL"])

    def test_low_biomass_warning(self):
        counts = _counts()
        counts["S1"] = 0
        counts.iloc[0, 1] = 500
        counts.iloc[1:, 1] = 0  # 总读数 500 < 1000
        meta = _meta()
        info = assess_warnings(counts, meta)
        self.assertIn("S1", info["low_biomass_samples"])
        lw = [w for w in info["warnings"] if w["code"] == "W_LOW_BIOMASS"]
        self.assertEqual(len(lw), 1)
        self.assertIn("S1", lw[0]["message"])
        self.assertIn("1000 reads", lw[0]["message"])

    def test_contamination_suspected_with_negative_control(self):
        counts = _counts()
        counts["NEG"] = 0
        counts.loc["T00", "NEG"] = 900   # 对照中 90%，且生物学样本很低
        counts.loc["T01":, "NEG"] = 10
        counts.loc["T00", ["S0", "S1", "S4", "S5"]] = 0
        meta = pd.concat([_meta(), pd.DataFrame([{"sample": "NEG", "group": "NC"}]).set_index("sample")])
        meta["control_type"] = ["sample"] * 8 + ["negative_control"]
        counts = counts[["S0", "S1", "S2", "S3", "NEG", "S4", "S5", "S6", "S7"]]
        info = assess_warnings(counts, meta)
        self.assertTrue(info["negative_control_present"])
        codes = [w["code"] for w in info["warnings"]]
        self.assertNotIn("W_NO_NEGATIVE_CONTROL", codes)
        self.assertIn("W_CONTAMINATION_SUSPECTED", codes)
        self.assertIn("T00", info["contamination_suspected_features"])

    def test_negative_control_only_no_contamination_warning(self):
        counts = _counts()
        # 阴性对照的群落组成与生物学样本相同（只是深度约一半）：不应触发污染警示
        counts["NEG"] = counts.mean(axis=1) * 0.5
        meta = pd.concat([_meta(), pd.DataFrame([{"sample": "NEG", "group": "blank"}]).set_index("sample")])
        info = assess_warnings(counts, meta)
        self.assertTrue(info["negative_control_present"])
        self.assertNotIn("W_CONTAMINATION_SUSPECTED", [w["code"] for w in info["warnings"]])

    def test_no_negative_control_never_claims_clean(self):
        info = assess_warnings(_counts(), _meta())
        for w in info["warnings"]:
            self.assertNotIn("未发现污染", w["message"])
        self.assertFalse(info["negative_control_present"])


class RIntegrationTest(unittest.TestCase):
    @unittest.skipUnless(_has_r_da(), "需要本机 Rscript + ANCOMBC + Maaslin2 + MicrobiomeStat + ALDEx2")
    def test_end_to_end_all_four_methods_and_consensus(self):
        rng = np.random.default_rng(11)
        n_taxa, n_samples = 15, 8
        base = rng.lognormal(4.0, 0.8, n_taxa)
        base = base / base.sum()
        mu = np.outer(base, np.ones(n_samples)) * 4000
        mu[: 3, 4:] *= 4.0
        counts = pd.DataFrame(rng.poisson(mu).astype(float), index=[f"T{i:02d}" for i in range(n_taxa)],
                              columns=[f"S{i}" for i in range(n_samples)])
        meta = _meta(n_samples)
        with tempfile.TemporaryDirectory() as tmp:
            cpath, opath = _write_inputs(tmp, counts, meta)
            out = Path(tmp) / "out"
            res = run_amplicon(cpath, opath, out, permutations=99, seed=1, timeout=1200)
            self.assertEqual(res["da"]["status"], "ok")
            for method in ("ancombc", "maaslin2", "linda", "aldex2"):
                self.assertEqual(res["da"]["methods"][method]["status"], "ok", msg=res["da"]["methods"][method])
            cons = pd.read_csv(out / "differential_consensus.tsv", sep="\t")
            self.assertEqual(len(cons), 15)
            self.assertIn("consensus_significant", cons.columns)
            self.assertGreater(int(cons["consensus_significant"].sum()), 0)
            for method in ("ancombc", "maaslin2", "linda", "aldex2"):
                self.assertTrue((out / "da" / f"{method}.tsv").exists())
            self.assertTrue((out / "amplicon_report.md").exists())


if __name__ == "__main__":
    unittest.main()