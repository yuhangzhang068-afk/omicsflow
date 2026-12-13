"""Report tests: the rendered file is self-contained and states results only."""

import tempfile
import unittest
from pathlib import Path

from omicsflow.deliver import deliver
from omicsflow.report import ReportError, build_context, render_report
from tests.test_deliver import _fake_engine_dir, _fake_enrichment_dir


class ReportTest(unittest.TestCase):
    def _package(self, tmp: Path) -> Path:
        package = tmp / "package"
        deliver(package, differential=_fake_engine_dir(tmp), enrichment=_fake_enrichment_dir(tmp),
                project="unit-test")
        return package

    def test_renders_a_single_self_contained_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = self._package(tmp_path)
            target = render_report(package)
            self.assertEqual(target, package / "6.Report" / "report.html")
            html = target.read_text(encoding="utf-8")
            for section in ("实验设计", "质控", "差异分析", "基因集富集", "方法与软件版本",
                            "可复现信息", "生物学解读"):
                self.assertIn(section, html)
            self.assertIn("请在此补充生物学解读", html)
            self.assertIn("data:image/png;base64,", html)
            self.assertNotIn("http://", html)
            self.assertNotIn("https://", html)
            self.assertNotIn("<script src", html)
            self.assertNotIn("<link ", html)
            self.assertIn('"PingFang SC", "Noto Sans SC", "Microsoft YaHei", sans-serif', html)
            self.assertIn("table.sortable", html)

    def test_context_reports_numbers_from_the_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = self._package(tmp_path)
            context = build_context(package)
            self.assertEqual(context["project"], "unit-test")
            self.assertEqual(context["engine"]["name"], "pydeseq2")
            self.assertEqual(len(context["contrasts"]), 1)
            contrast = context["contrasts"][0]
            self.assertEqual(contrast["n_significant"], 1)
            self.assertEqual(len(contrast["top_genes"]), 1)
            self.assertEqual(contrast["top_genes"][0]["gene_id"], "G1")
            self.assertEqual(len(contrast["figures"]), 0)  # the fake package has no volcano/MA files
            self.assertEqual(len(context["global_figures"]), 1)  # pca.png exists
            self.assertTrue(context["enrichment"]["contrasts"][0]["top_terms"])
            self.assertTrue(any(row["name"] == "PyDESeq2" for row in context["software"]))

    def test_refresh_adds_the_report_to_readme_and_tree(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = self._package(tmp_path)
            render_report(package)
            readme = (package / "6.Report" / "readme.txt").read_text(encoding="utf-8")
            self.assertIn("report.html", readme)
            self.assertIn("report.html", (package / "result_tree.html").read_text(encoding="utf-8"))

    def test_refuses_a_directory_that_is_not_a_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ReportError):
                build_context(Path(tmp))


if __name__ == "__main__":
    unittest.main()
