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
                            "可复现信息", "数值核对", "客户填写区", "局限"):
                self.assertIn(section, html)
            self.assertIn("客户填写区（由客户或分析人员填写）", html)
            self.assertNotIn("请在此补充生物学解读", html)
            self.assertIn("data:image/png;base64,", html)
            self.assertNotIn("http://", html)
            self.assertNotIn("https://", html)
            self.assertNotIn("<script src", html)
            self.assertNotIn("<link ", html)
            self.assertIn('"Songti SC","Noto Serif CJK SC"', html)
            self.assertIn("@media print", html)
            self.assertIn('size: A4', html)
            self.assertIn("<details class=\"fold\">", html)
            self.assertIn("cursor:zoom-in", html)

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
            self.assertIn('<a class="badge ok" href="#crosscheck"><strong>数值核对</strong> · ✓ 24/24 数值核对通过</a>', html)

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

    def test_report_v2_layout_cover_toc_checkbars_and_captions(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            # add one extra plate via the t5 figure sidecar so panel/caption rows render
            extra_dir = package / "0.SupFile" / "figures_extra"
            extra_dir.mkdir(parents=True, exist_ok=True)
            import shutil
            shutil.copy(package / "4.Differential" / "plots" / "pca.png", extra_dir / "t5.png")
            (package / "0.SupFile" / "t5_figures.json").write_text(json.dumps([
                {"png": "0.SupFile/figures_extra/t5.png", "title": "示例图", "caption": "示例图注",
                 "how_to": "看图例与坐标轴", "method": "DESeq2 Wald 检验"}]), encoding="utf-8")
            context = build_context(package)
            # counts are derived from real content, not hard-coded
            self.assertEqual(context["n_figures"], len(context["figure_plates"]))
            self.assertEqual(context["n_pages"], 2 + len(context["toc"]))
            self.assertGreaterEqual(len(context["toc"]), 6)
            self.assertTrue(context["modules"])
            self.assertEqual(context["n_figures"], 1)
            html = render_report(package).read_text(encoding="utf-8")
            # TOC
            self.assertIn('nav class="toc"', html)
            self.assertIn("目录 / Contents", html)
            # cover module checklist
            self.assertIn('class="module-check"', html)
            # cover page/figure counts, digits come from context
            self.assertIn(f"版面 <b>{context['n_pages']}</b> 页 · 图件 <b>{context['n_figures']}</b> 幅", html)
            # check bar: lamp + explicit text label (not colour only)
            self.assertIn('class="check-bar', html)
            self.assertIn('class="lamp"', html)
            self.assertIn("lamp-label", html)
            # panel letters and unified caption blocks
            self.assertIn('class="panel"', html)
            for label in ("标题 / Title", "方法 / Method", "如何阅读 / How to read", "数据文件 / Data file"):
                self.assertIn(label, html)
            # print CSS: A4 page
            self.assertIn("@page", html)
            self.assertIn("size: A4", html)
            # offline: no external request
            self.assertNotIn("<script src", html)
            self.assertNotIn("<link ", html)
            self.assertNotIn("http://", html)
            self.assertNotIn("https://", html)

    def test_significant_rows_are_marked_and_commands_are_wrapped(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            context = build_context(package)
            self.assertTrue(context["contrasts"][0]["top_genes"][0]["significant"])
            html = render_report(package).read_text(encoding="utf-8")
            self.assertIn("<tr><td>G1</td>", html)
            self.assertIn("<td>是</td><td>是</td>", html)
            self.assertIn('<pre class="commands">', html)
            self.assertIn(" \\\n    --", html)


if __name__ == "__main__":
    unittest.main()
