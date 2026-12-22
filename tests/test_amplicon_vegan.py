"""Wave 3 closeout tests: PERMANOVA/PERMDISP vs vegan cross-check + Jaccard F=0 report note."""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.amplicon import beta_distances, filter_features, format_amplicon_report, run_amplicon

ROOT = Path(__file__).resolve().parents[1]
RESULT_JSON = ROOT / "docs" / "BENCHMARK_AMPLICON_VEGAN.json"


def _has_vegan() -> bool:
    if not shutil.which("Rscript"):
        return False
    try:
        p = subprocess.run(["Rscript", "-e", "library(vegan)"], capture_output=True, text=True, timeout=120)
        return p.returncode == 0
    except Exception:  # noqa: BLE001
        return False


class VeganSavedResultTest(unittest.TestCase):
    def test_saved_vegan_crosscheck_passes(self):
        self.assertTrue(RESULT_JSON.exists(), "先运行 scripts/benchmark_amplicon_vegan.py")
        report = json.loads(RESULT_JSON.read_text(encoding="utf-8"))
        self.assertEqual(report["schema"], "omicsflow.amplicon_vegan/1")
        self.assertEqual(report["status"], "PASS")
        metrics = {r["metric"] for r in report["rows"]}
        self.assertEqual(metrics, {"bray_curtis", "jaccard", "aitchison"})
        for row in report["rows"]:
            self.assertTrue(row["pass"], msg=row["metric"])
            e = row["errors"]
            self.assertLessEqual(e["permanova_f_rel"], 1e-4)
            self.assertLessEqual(e["permanova_r2_abs"], 1e-4)
            self.assertLessEqual(e["permanova_p_abs"], 0.10)
            self.assertLessEqual(e["permdisp_f_rel"], 1e-4)
            self.assertLessEqual(e["permdisp_p_abs"], 0.10)
        # 确定性统计量必须完全匹配（至少两位小数内）
        bray = [r for r in report["rows"] if r["metric"] == "bray_curtis"][0]
        self.assertEqual(bray["ours"]["permanova_f"], bray["vegan"]["permanova_f"])
        self.assertEqual(bray["ours"]["permdisp_f"], bray["vegan"]["permdisp_f"])

    @unittest.skipUnless(_has_vegan(), "需要本机 Rscript + vegan")
    def test_live_vegan_matches_on_fixture(self):
        rng = np.random.default_rng(21)
        n_taxa, n = 20, 10
        base = rng.lognormal(2.5, 1.0, n_taxa)
        base = base / base.sum()
        mu = np.outer(base, np.ones(n)) * 3000
        mu[:4, 5:] *= 3
        counts = pd.DataFrame(rng.poisson(mu).astype(float), index=[f"T{i:02d}" for i in range(n_taxa)],
                              columns=[f"S{i}" for i in range(n)])
        # 人为制造部分零检出，让 Jaccard 距离有变异
        counts.iloc[-5:, :5] = 0
        filtered = filter_features(counts)
        labels = np.array(["A"] * 5 + ["B"] * 5)
        d = beta_distances(filtered)["bray_curtis"]
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            dist_path = tmp / "d.tsv"
            obs_path = tmp / "obs.tsv"
            out_path = tmp / "out.tsv"
            np.savetxt(dist_path, d, delimiter="\t")
            pd.DataFrame({"sample": list(filtered.columns), "group": labels}).to_csv(obs_path, sep="\t", index=False)
            proc = subprocess.run(["Rscript", str(ROOT / "scripts" / "amplicon" / "vegan_reference.R"),
                                   "--dist", str(dist_path), "--obs", str(obs_path), "--out", str(out_path),
                                   "--seed", "7", "--permutations", "199"],
                                  capture_output=True, text=True, timeout=300)
            self.assertEqual(proc.returncode, 0, msg=proc.stderr[-500:])
            ref = pd.read_csv(out_path, sep="\t").iloc[0]
        from omicsflow.amplicon import permanova, permdisp
        ours_pm = permanova(d, labels, 199, 7)
        ours_pd = permdisp(d, labels, 199, 7)
        self.assertAlmostEqual(ours_pm["pseudo_f"], float(ref["adonis_f"]), places=3)
        self.assertAlmostEqual(ours_pm["r2"], float(ref["adonis_r2"]), places=4)
        self.assertAlmostEqual(ours_pd["pseudo_f"], float(ref["betadisper_f"]), places=3)
        self.assertLessEqual(abs(ours_pm["p_value"] - float(ref["adonis_p"])), 0.15)
        self.assertLessEqual(abs(ours_pd["p_value"] - float(ref["betadisper_p"])), 0.15)


class JaccardNoteTest(unittest.TestCase):
    def test_report_explains_jaccard_f0_when_all_taxa_present_in_every_sample(self):
        rng = np.random.default_rng(3)
        counts = pd.DataFrame(rng.poisson(50, size=(8, 8)).astype(float),
                              index=[f"T{i}" for i in range(8)], columns=[f"S{i}" for i in range(8)])
        # 确保每个样本都检出全部 8 个 taxa（二元 Jaccard 距离全 0）
        counts = counts.clip(lower=1)
        counts.iloc[:3, 4:] *= 3
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            frame = counts.copy()
            frame.insert(0, "feature_id", frame.index)
            cpath = tmp / "table.tsv"
            opath = tmp / "obs.tsv"
            frame.to_csv(cpath, sep="\t", index=False)
            pd.DataFrame({"sample": list(counts.columns),
                          "group": ["A"] * 4 + ["B"] * 4}).to_csv(opath, sep="\t", index=False)
            res = run_amplicon(cpath, opath, tmp / "out", permutations=99, seed=1, skip_da=True)
        self.assertEqual(res["beta_diversity"]["jaccard"]["permanova"]["pseudo_f"], 0.0)
        text = format_amplicon_report(res)
        self.assertIn("Jaccard 距离说明", text)
        self.assertIn("不能解读为“两组没有差异”", text)

    def test_report_omits_jaccard_note_when_jaccard_has_variation(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            # 使用与 benchmark 类似的存在/缺失变异数据
            rng = np.random.default_rng(5)
            counts = rng.poisson(4, size=(15, 8)).astype(float) + 1.0
            drop = rng.random((15, 8)) < 0.35
            drop[:, 0] = False
            counts[drop] = 0.0
            frame = pd.DataFrame(counts, index=[f"T{i}" for i in range(15)],
                                 columns=[f"S{i}" for i in range(8)])
            frame.insert(0, "feature_id", frame.index)
            cpath, opath = tmp / "table.tsv", tmp / "obs.tsv"
            frame.to_csv(cpath, sep="\t", index=False)
            pd.DataFrame({"sample": list(frame.columns[1:]),
                          "group": ["A"] * 4 + ["B"] * 4}).to_csv(opath, sep="\t", index=False)
            res = run_amplicon(cpath, opath, tmp / "out", permutations=49, seed=1, skip_da=True)
            self.assertGreater(res["beta_diversity"]["jaccard"]["permanova"]["pseudo_f"], 0.0)
            self.assertNotIn("Jaccard 距离说明", format_amplicon_report(res))


if __name__ == "__main__":
    unittest.main()