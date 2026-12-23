"""Contract checks on the final joint delivery package (skipped if not generated).

The joint engine writes its deliverable to .cache/joint_runs/pancreas_joint/ (git-ignored).
These tests validate the J3 delivery contract: numbered levels, per-level bilingual READMEs,
figures manifest == embedded figures, crosscheck claim pack (>=24 claims, 0 REFUTED),
MD5 integrity, report/methods exclusions and key computational numbers, and licence records.
Run with: .venv-sc/bin/python -m pytest tests/test_joint_delivery.py -q
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
import unittest
from pathlib import Path

try:
    import statsmodels  # noqa: F401  (analysis environment only)
except ImportError as exc:
    raise unittest.SkipTest("joint tests run in the analysis environment (.venv-sc)") from exc

from omicsflow.joint.common import JointError
from omicsflow.joint.package import run_deliver

ROOT = Path(__file__).resolve().parents[1]
RUNS = Path(os.environ.get("OMICSFLOW_JOINT_RUNS", ROOT / ".cache" / "joint_runs"))
PACKAGE = RUNS / "pancreas_joint"
REQUIRED_LEVELS = [
    "01.RawData", "02.Deconvolution", "03.KnownTruth", "04.BulkCellMapping",
    "05.PseudobulkDE", "98.SupFile", "99.Report",
]
FIGURE_IDS = [
    "deconvolution_proportions_stacked",
    "deconvolution_group_differences",
    "deconvolution_tutorial_regression",
    "deconvolution_method_agreement",
    "known_truth_scatter",
    "known_truth_per_type_metrics",
    "bulk_de_volcano",
    "cell_type_markers_top8",
    "decoupler_celltype_activity",
    "pseudobulk_muscat_summary",
    "pseudobulk_vs_bulk_logfc",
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


class JointDeliveryContractTests(unittest.TestCase):
    def _pkg(self) -> Path:
        if not PACKAGE.is_dir():
            self.skipTest(f"delivery {PACKAGE} not generated")
        return PACKAGE

    def test_required_files_and_levels(self):
        d = self._pkg()
        for rel in [
            "delivery.json", "joint_stage.json", "00.ReadMe.html", "result_tree.html", "MD5.txt",
            "figures/figures_manifest.json",
            "99.Report/report.html", "99.Report/methods_zh.md", "99.Report/methods_en.md",
            "99.Report/figures.html",
            "98.SupFile/engine_reference.json", "98.SupFile/software_versions.json",
            "98.SupFile/params.json", "98.SupFile/timing.json",
            "98.SupFile/THIRD_PARTY/licenses.json", "98.SupFile/THIRD_PARTY/README.md",
            "98.SupFile/crosscheck_pack/claims.json", "98.SupFile/crosscheck_pack/report.md",
            "98.SupFile/crosscheck_pack/manifest.json",
            "98.SupFile/crosscheck_pack/verify_report.json",
            "98.SupFile/crosscheck_pack/heuristic_report.json",
            "98.SupFile/crosscheck_pack/data/summary_metrics.csv",
            "98.SupFile/crosscheck_run.json",
            "02.Deconvolution/music_proportions.tsv",
            "02.Deconvolution/group_differences.tsv",
            "02.Deconvolution/tutorial_comparison.tsv",
            "03.KnownTruth/known_truth_summary.json",
            "04.BulkCellMapping/decoupler_celltype_activity.tsv",
            "05.PseudobulkDE/pseudobulk_summary.json",
        ]:
            self.assertTrue((d / rel).is_file(), f"missing {rel}")
        for lvl in REQUIRED_LEVELS:
            readme = d / lvl / "README.md"
            self.assertTrue(readme.is_file(), f"missing README in {lvl}")
            text = readme.read_text(encoding="utf-8")
            self.assertIn("**中文**", text)
            self.assertIn("**English**", text)

    def test_delivery_manifest(self):
        d = self._pkg()
        delivery = json.loads((d / "delivery.json").read_text(encoding="utf-8"))
        self.assertEqual(delivery.get("modality"), "joint")
        self.assertEqual(delivery.get("name"), "pancreas_joint")
        self.assertEqual(delivery.get("levels"), REQUIRED_LEVELS)
        self.assertIsInstance(delivery.get("compat_aliases"), dict)
        self.assertEqual(delivery.get("figures"), len(FIGURE_IDS))
        self.assertEqual(delivery.get("verify_summary", {}).get("refuted"), 0)
        self.assertEqual(delivery.get("status", {}).get("pseudobulk"), "computed")
        self.assertIn("MD5.txt", delivery.get("files", []))
        actual = {p.relative_to(d).as_posix() for p in d.rglob("*") if p.is_file()}
        listed = set(delivery.get("files", [])) | {"delivery.json"}
        self.assertEqual(actual, listed, "delivery.json files != package files")

        stage = json.loads((d / "joint_stage.json").read_text(encoding="utf-8"))
        self.assertEqual(stage.get("stage"), "deliver")
        self.assertEqual(stage.get("report_date"), "2026-12-21")
        self.assertEqual(stage.get("figures"), len(FIGURE_IDS))
        self.assertEqual(stage.get("claims"), 116)
        for item in ("Scissor", "BayesPrism", "CIBERSORT"):
            self.assertTrue(any(item in x for x in stage.get("not_included", [])), item)

    def test_figures_manifest_and_embedding(self):
        d = self._pkg()
        manifest = json.loads((d / "figures/figures_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual([f["id"] for f in manifest], FIGURE_IDS)
        html = (d / "report.html").read_text(encoding="utf-8")
        self.assertEqual(len(re.findall(r"<img ", html)), len(manifest))
        gallery = (d / "99.Report/figures.html").read_text(encoding="utf-8")
        for fig in manifest:
            self.assertEqual(fig.get("path"), f"figures/{fig['id']}.png")
            self.assertEqual(fig.get("file_png"), fig["path"])
            self.assertTrue((d / fig["path"]).is_file(), f"manifest figure missing {fig['path']}")
            for key in ("id", "title_zh", "title_en", "caption_zh", "caption_en",
                        "how_to_read_zh", "how_to_read_en", "type"):
                self.assertTrue(fig.get(key), f"manifest entry missing {key}")
            self.assertIn(f'../{fig["path"]}', gallery)
        self.assertEqual(html, (d / "99.Report/report.html").read_text(encoding="utf-8"))

    def test_crosscheck_claims_and_run(self):
        d = self._pkg()
        pack = json.loads((d / "98.SupFile/crosscheck_pack/claims.json").read_text(encoding="utf-8"))
        self.assertEqual(pack.get("schema"), "crosscheck.claims/0.1")
        claims = pack["claims"]
        self.assertGreaterEqual(len(claims), 24)
        self.assertEqual(len(claims), 116)
        kinds = {c.get("kind") for c in claims}
        self.assertTrue({"csv_cell", "text_number", "file_hash"} <= kinds)
        ids = [c["id"] for c in claims]
        self.assertEqual(len(ids), len(set(ids)))
        manifest = json.loads((d / "98.SupFile/crosscheck_pack/manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest.get("schema"), "crosscheck.manifest/0.1")
        self.assertIn("report.md", manifest.get("files", {}))
        run = json.loads((d / "98.SupFile/crosscheck_run.json").read_text(encoding="utf-8"))
        self.assertTrue(run.get("ran"))
        verify = run.get("verify", {})
        summary = verify.get("summary", {})
        self.assertEqual(verify.get("exit_code"), 0)
        self.assertEqual(summary.get("total"), len(claims))
        self.assertEqual(summary.get("verified"), len(claims))
        self.assertEqual(summary.get("refuted"), 0)
        self.assertEqual(summary.get("unverifiable"), 0)
        self.assertEqual(summary.get("invalid"), 0)
        self.assertEqual(run.get("heuristic", {}).get("findings"), 0)
        self.assertEqual(json.loads((d / "delivery.json").read_text(encoding="utf-8"))["claims"], len(claims))

    def test_md5_integrity_and_rawdata(self):
        d = self._pkg()
        lines = [ln for ln in (d / "MD5.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
        actual = {p.relative_to(d).as_posix() for p in d.rglob("*") if p.is_file()} - {"MD5.txt"}
        listed = set()
        for line in lines:
            digest, rel = line.split(None, 1)
            rel = rel.strip()
            listed.add(rel)
            self.assertTrue((d / rel).is_file(), f"listed file missing: {rel}")
            self.assertEqual(_listed_digest(d / rel, digest), digest, f"MD5 mismatch for {rel}")
        self.assertEqual(listed, actual)
        raw_files = {p.name for p in (d / "01.RawData").iterdir() if p.is_file()}
        self.assertEqual(
            raw_files,
            {"README.md", "data_sources.json", "fetch_data.py", "rawdata_summary.json", "sha256sums.txt"},
        )
        self.assertTrue((d / "01.RawData/fetch_data.py").is_file())
        self.assertGreater((d / "01.RawData/sha256sums.txt").stat().st_size, 0)

    def test_report_numbers_and_exclusions(self):
        d = self._pkg()
        html = (d / "report.html").read_text(encoding="utf-8")
        text = re.sub(r"<[^>]+>", " ", html)
        for needle in [
            "未包含", "Scissor", "BayesPrism", "CIBERSORT", "甲方三问",
            "比例准不准", "能否复现", "为何不用 CIBERSORT",
            "0.071614", "0.891367", "0.950796", "0.671507", "-14.332372",
            "98.SupFile/timing.json", "verify_report.json", "MD5.txt",
        ]:
            self.assertIn(needle, text, f"report missing {needle!r}")
        mzh = (d / "99.Report/methods_zh.md").read_text(encoding="utf-8")
        men = (d / "99.Report/methods_en.md").read_text(encoding="utf-8")
        for needle in ["未包含", "Scissor", "BayesPrism", "CIBERSORT", "verify_report.json"]:
            self.assertIn(needle, mzh)
        for needle in ["Not included", "Scissor", "BayesPrism", "CIBERSORT", "verify_report.json"]:
            self.assertIn(needle, men)

    def test_engine_reference_versions_and_licences(self):
        d = self._pkg()
        ref = json.loads((d / "98.SupFile/engine_reference.json").read_text(encoding="utf-8"))
        self.assertEqual(ref.get("schema"), "omicsflow.joint.engine_reference/1")
        metrics = {m["id"]: m for m in ref.get("metrics", [])}
        self.assertEqual(metrics["known_truth_music_rmsd"]["status"], "pass")
        self.assertAlmostEqual(metrics["known_truth_music_rmsd"]["value"], 0.07161423635665931, places=12)
        self.assertEqual(metrics["known_truth_music_pearson_r"]["status"], "pass")
        self.assertEqual(metrics["known_truth_bisque_rmsd"]["status"], "deviation")
        self.assertEqual(metrics["method_agreement_overall_pearson_r"]["status"], "deviation")
        self.assertEqual(metrics["decoupler_beta_score"]["status"], "consistent")
        self.assertEqual(metrics["muscat_total_significant"]["value"], 1)

        versions = json.loads((d / "98.SupFile/software_versions.json").read_text(encoding="utf-8"))
        self.assertEqual(versions.get("schema"), "omicsflow.joint.software_versions/1")
        self.assertIn("MuSiC", versions["r"]["packages"])
        self.assertIn("BisqueRNA", versions["r"]["packages"])
        self.assertIn("muscat", versions["r"]["packages"])
        self.assertIn("decoupleR", versions["r"]["packages"])
        self.assertIn("python", versions)

        params = json.loads((d / "98.SupFile/params.json").read_text(encoding="utf-8"))
        self.assertEqual(params.get("schema"), "omicsflow.joint.params/1")
        self.assertEqual(params.get("seed"), 123)
        self.assertIn("not_included", params)
        self.assertEqual(len(params.get("rawdata", {}).get("files", [])), 4)
        self.assertTrue(all(f.get("redistributable") is False
                            for f in params["rawdata"]["files"]))

        lic = json.loads((d / "98.SupFile/THIRD_PARTY/licenses.json").read_text(encoding="utf-8"))
        self.assertEqual(lic.get("schema"), "omicsflow.joint.third_party/1")
        pkgs = {p["name"]: p for p in lic.get("packages", [])}
        self.assertEqual(pkgs["MuSiC"]["license"], "GPL (>= 3)")
        self.assertEqual(pkgs["BisqueRNA"]["license"], "GPL-3")
        self.assertEqual(pkgs["BayesPrism"]["status"], "skipped_not_installed")
        self.assertEqual(pkgs["CIBERSORT / CIBERSORTx"]["status"], "not_included")
        self.assertTrue(all(r.get("redistributable") is False for r in lic.get("raw_data", [])))

    def test_deliver_without_stage_inputs_raises(self):
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(JointError) as ctx:
                run_deliver(td)
            self.assertEqual(ctx.exception.code, "E_JOINT_DELIVER_MISSING")


if __name__ == "__main__":
    unittest.main()
