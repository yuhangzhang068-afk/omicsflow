"""Report tests: the rendered file is self-contained and states results only."""

import json
import tempfile
import unittest
from pathlib import Path

from omicsflow.deliver import deliver
from omicsflow.report import ReportError, build_context, render_report
from tests.test_deliver import _fake_engine_dir, _fake_enrichment_dir


def _run_record(verified: int, total: int = 24, ran: bool = True) -> dict:
    return {
        "ran": ran,
        "reason": None if ran else "未检测到 agent-crosscheck",
        "sentences": 11,
        "tool": {"name": "agent-crosscheck", "version": "0.1.0", "commit": "e1e451b"},
        "verify": {"exit_code": 0 if verified == total else 1,
                   "summary": {"verified": verified, "total": total,
                               "refuted": total - verified, "unverifiable": 0, "invalid": 0}},
        "heuristic": {"findings": 0},
    }


class ReportTest(unittest.TestCase):
    def _package(self, tmp: Path) -> Path:
        package = tmp / "package"
        deliver(package, differential=_fake_engine_dir(tmp), enrichment=_fake_enrichment_dir(tmp),
                project="unit-test")
        return package

    def _with_crosscheck(self, package: Path, record: dict) -> None:
        pack = package / "0.SupFile" / "crosscheck_pack"
        pack.mkdir(parents=True, exist_ok=True)
        (pack / "claims.json").write_text(json.dumps({"claims": [{"id": n} for n in range(24)]}),
                                          encoding="utf-8")
        (pack / "report.md").write_text("\n".join(f"句子 {n}" for n in range(11)), encoding="utf-8")
        (package / "0.SupFile" / "crosscheck_run.json").write_text(json.dumps(record), encoding="utf-8")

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

    def test_badge_links_to_the_check_when_every_claim_was_verified(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            self._with_crosscheck(package, _run_record(verified=24))
            badge = build_context(package)["crosscheck_badge"]
            self.assertEqual(badge["state"], "ok")
            self.assertEqual(badge["text"], "✓ 24/24 数值核对通过")
            self.assertEqual(badge["href"], "#crosscheck")
            html = render_report(package).read_text(encoding="utf-8")
            self.assertIn('<a class="badge ok" href="#crosscheck">✓ 24/24 数值核对通过</a>', html)

    def test_badge_says_not_run_without_a_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            for record in (None, _run_record(verified=0, ran=False)):
                if record is not None:
                    self._with_crosscheck(package, record)
                badge = build_context(package)["crosscheck_badge"]
                self.assertEqual(badge["state"], "skip")
                self.assertEqual(badge["text"], "数值核对：未运行")
                html = render_report(package).read_text(encoding="utf-8")
                self.assertIn("数值核对：未运行", html)
                self.assertNotIn("数值核对通过", html)

    def test_badge_counts_unverified_claims_as_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            self._with_crosscheck(package, _run_record(verified=21))
            badge = build_context(package)["crosscheck_badge"]
            self.assertEqual(badge["state"], "fail")
            self.assertEqual(badge["text"], "数值核对：3 项未通过")
            html = render_report(package).read_text(encoding="utf-8")
            self.assertIn("数值核对：3 项未通过", html)
            self.assertNotIn("数值核对通过", html)

    def test_significant_rows_are_marked_and_commands_are_wrapped(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            context = build_context(package)
            self.assertTrue(context["contrasts"][0]["top_genes"][0]["significant"])
            html = render_report(package).read_text(encoding="utf-8")
            self.assertIn('<tr class="sig"><td>G1</td>', html)
            self.assertIn('<pre class="commands">', html)
            self.assertIn(" \\\n    --", html)


if __name__ == "__main__":
    unittest.main()
