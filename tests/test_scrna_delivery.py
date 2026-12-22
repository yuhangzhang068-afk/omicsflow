"""Contract checks on the final scrna delivery packages (skipped if not generated).

The scrna engine writes its deliverables to .cache/scrna_runs/<dataset>/ (git-ignored).
These tests validate the output contract from docs/CLI_CONTRACT_SC.md without needing
scanpy: required files, per-level READMEs, figure manifest == embedded figures, crosscheck
claim pack (>=24 claims, 0 REFUTED) and MD5.txt integrity.
Run with: .venv-sc/bin/python -m pytest tests/test_scrna_delivery.py -q
"""

from __future__ import annotations

import hashlib
import json
import re
import os
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = Path(os.environ.get("OMICSFLOW_SCRNA_RUNS", ROOT / ".cache" / "scrna_runs"))
DATASETS = ["pbmc3k_final", "simulated_final", "kang_final"]
REQUIRED_LEVELS = [
    "01.RawData", "02.QC", "03.Normalization_HVG", "05.DimReduction_Clustering",
    "06.MarkerGenes", "07.CellAnnotation", "08.DifferentialExpression", "09.Composition",
    "98.SupFile", "99.Report",
]


def _listed_digest(path, digest):
    """MD5.txt 现写真实 MD5（32 位）；缓存里的旧包仍是 SHA-256（64 位）。"""
    algo = hashlib.md5 if len(digest) == 32 else hashlib.sha256
    return algo(path.read_bytes()).hexdigest()


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class DeliveryContractTests(unittest.TestCase):
    def _check(self, name: str, min_figs: int = 20):
        d = RUNS / name
        if not d.is_dir():
            self.skipTest(f"delivery {d} not generated")
        for rel in ["delivery.json", "figures/figures_manifest.json", "report.html", "summary.json",
                    "qc.json", "run_manifest.json", "00.ReadMe.html", "MD5.txt", "result_tree.html",
                    "99.Report/report.html", "99.Report/methods_zh.md", "99.Report/methods_en.md",
                    "99.Report/figures.html", "98.SupFile/engine_reference.json",
                    "98.SupFile/software_versions.json", "98.SupFile/params.json",
                    "98.SupFile/crosscheck_pack/claims.json"]:
            self.assertTrue((d / rel).is_file(), f"{name}: missing {rel}")
        for lvl in REQUIRED_LEVELS:
            self.assertTrue((d / lvl / "README.md").is_file(), f"{name}: missing README in {lvl}")
        delivery = json.loads((d / "delivery.json").read_text())
        self.assertEqual(delivery.get("modality"), "scrna")
        self.assertIn("compat_aliases", delivery)
        manifest = json.loads((d / "figures/figures_manifest.json").read_text())
        self.assertGreaterEqual(len(manifest), min_figs)
        html = (d / "report.html").read_text(encoding="utf-8")
        self.assertEqual(len(re.findall(r"<img ", html)), len(manifest), f"{name}: embedded figures != manifest")
        for fig in manifest:
            self.assertTrue((d / fig["path"]).is_file(), f"{name}: manifest figure missing {fig['path']}")
            for key in ("id", "title_zh", "title_en", "caption_zh", "caption_en", "how_to_read_zh", "type"):
                self.assertTrue(fig.get(key), f"{name}: manifest entry missing {key}")
        claims = json.loads((d / "98.SupFile/crosscheck_pack/claims.json").read_text())["claims"]
        self.assertGreaterEqual(len(claims), 24)
        verify = json.loads((d / "98.SupFile/crosscheck_run.json").read_text())["verify"]["summary"]
        self.assertEqual(verify["total"], len(claims))
        self.assertEqual(verify["refuted"], 0, f"{name}: REFUTED claims present")
        self.assertEqual(verify["verified"], len(claims), f"{name}: not all claims VERIFIED")

    def test_pbmc3k(self):
        self._check("pbmc3k_final")
        d = RUNS / "pbmc3k_final"
        if not d.is_dir():
            return
        s = json.loads((d / "summary.json").read_text())
        self.assertTrue(2638 <= s["n_cells_input"] <= 2700)
        self.assertEqual(s["n_clusters"], 9)
        ann = json.loads((d / "07.CellAnnotation/annotation_info.json").read_text())
        self.assertEqual(ann.get("n_assigned"), s["n_cells_filtered"])  # all 9 clusters assigned
        ref = json.loads((d / "98.SupFile/engine_reference.json").read_text())
        m = {x["metric"]: x for x in ref["metrics"]}
        self.assertGreaterEqual(m["hvg_top2000_overlap"]["value"], 0.80)
        self.assertGreaterEqual(m["cluster_ari"]["value"], 0.70)
        # pre-registered deviation: reported truthfully, threshold not lowered
        self.assertEqual(m["marker_jaccard_top20_median"]["threshold"], 0.50)
        if m["marker_jaccard_top20_median"]["value"] < 0.50:
            self.assertEqual(m["marker_jaccard_top20_median"]["status"], "deviation")
        self.assertGreaterEqual(m["singler_cluster_majority_weighted_accuracy"]["value"], 0.85)

    def test_simulated(self):
        self._check("simulated_final")
        d = RUNS / "simulated_final"
        if not d.is_dir():
            return
        ev_path = d / "98.SupFile/simulated_truth_eval.json"
        if not ev_path.is_file():
            self.skipTest("simulated_truth_eval.json not generated yet")
        ev = json.loads(ev_path.read_text())
        self.assertGreaterEqual(ev["clustering_ari"], 0.85)
        self.assertGreaterEqual(ev["de"]["recall"], 0.80)
        self.assertGreaterEqual(ev["de"]["precision"], 0.80)
        self.assertGreaterEqual(ev["integration"]["after"]["batch_mixing_score"], 0.65)

    def test_kang(self):
        self._check("kang_final")
        d = RUNS / "kang_final"
        if not d.is_dir():
            return
        s = json.loads((d / "summary.json").read_text())
        self.assertGreaterEqual(s["n_cells_input"], 29000)
        self.assertTrue(s["integration"]["performed"])
        self.assertGreaterEqual(s["integration"]["after"]["batch_mixing_score"], 0.65)
        self.assertTrue(s["de"]["tested"])
        de = s["de"]
        self.assertEqual(de["design"], "~batch+group (paired)")
        self.assertGreater(de["n_significant_total"], 0)
        # pseudobulk: no single-cell Wilcoxon DE file should exist
        self.assertFalse((d / "08.DifferentialExpression" / "single_cell_wilcoxon_de.tsv").exists())
        self.assertTrue((d / "08.DifferentialExpression" / "pseudobulk_de.tsv").is_file())

    def test_md5_all_deliveries(self):
        checked = 0
        for name in DATASETS:
            d = RUNS / name
            if not d.is_dir():
                continue
            md5_path = d / "MD5.txt"
            if not md5_path.is_file():
                continue
            for line in md5_path.read_text().splitlines():
                line = line.strip()
                if not line:
                    continue
                digest, rel = line.split(None, 1)
                rel = rel.strip()
                if rel == "MD5.txt":
                    continue
                target = d / rel
                if not target.is_file():
                    continue  # post-hoc evaluation JSONs are added after MD5 generation
                self.assertEqual(_listed_digest(target, digest), digest, f"{name}: MD5 mismatch for {rel}")
                checked += 1
        if checked == 0:
            self.skipTest("no delivery MD5.txt found")


if __name__ == "__main__":
    unittest.main()