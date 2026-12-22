"""Wave 5 tests: bilingual report, commercial templates, quote estimator, offline check, disclaimer."""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from omicsflow import commercial
from omicsflow.commercial import (CommercialError, estimate_quote, render_change_log, render_destruction,
                                  render_manifest, render_scope, write_templates)
from omicsflow.deliver import deliver
from omicsflow.report import build_context, render_report
from omicsflow.security import audit_network_imports, run_offline_check
from tests.test_deliver import _fake_engine_dir, _fake_enrichment_dir

ROOT = Path(__file__).resolve().parents[1]


class BilingualReportTest(unittest.TestCase):
    def _package(self, tmp: Path) -> Path:
        package = tmp / "package"
        deliver(package, differential=_fake_engine_dir(tmp), enrichment=_fake_enrichment_dir(tmp),
                project="bilingual-test")
        return package

    def test_both_languages_render(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            render_report(package, lang="both")
            zh = (package / "6.Report" / "report.html").read_text(encoding="utf-8")
            en = (package / "6.Report" / "report_en.html").read_text(encoding="utf-8")
            self.assertIn("结论摘要", zh)
            self.assertIn("5. 方法与软件版本", zh)
            self.assertIn("10. 免责声明", zh)
            self.assertIn("Summary", en)
            self.assertIn("5. Methods and software versions", en)
            self.assertIn("10. Disclaimer", en)
            self.assertIn("Differential expression was computed with", en)
            self.assertIn("padj &lt;", en)
            self.assertNotIn("http://", en)
            self.assertNotIn("https://", en)
            self.assertNotIn("请在此补充生物学解读", en)
            self.assertIn("<html lang=\"en\">", en)
            self.assertIn("data:image/png;base64,", en)

    def test_context_findings_are_evidence_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            ctx_zh = build_context(package)
            ctx_en = build_context(package, "en")
            self.assertTrue(any("对比 " in item and "padj" in item for item in ctx_zh["findings"]))
            self.assertTrue(any("Contrast " in item and "padj" in item for item in ctx_en["findings"]))
            self.assertIn("不包含生物学结论", ctx_zh["disclaimer"])
            self.assertIn("does not contain biological conclusions", ctx_en["disclaimer"])
            self.assertTrue(any("Differential expression was computed with" in p for p in ctx_en["methods_text"]))

    def test_unknown_language_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = self._package(Path(tmp))
            with self.assertRaises(Exception):
                render_report(package, lang="fr")


class TemplatesTest(unittest.TestCase):
    def test_all_five_templates_written_with_required_sections(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = write_templates(tmp, project="P", client="C")
            names = sorted(p.name for p in paths)
            self.assertEqual(names, ["01_intake_checklist.md", "02_scope_statement.md", "03_delivery_manifest.md",
                                     "04_change_log.md", "05_data_destruction_record.md"])
            intake = (Path(tmp) / "01_intake_checklist.md").read_text(encoding="utf-8")
            self.assertIn("数据接收清单", intake)
            self.assertIn("数据来源与使用许可", intake)
            scope = (Path(tmp) / "02_scope_statement.md").read_text(encoding="utf-8")
            self.assertIn("范围声明", scope)
            self.assertIn("不包含", scope)
            self.assertIn("未验证", scope)
            manifest = (Path(tmp) / "03_delivery_manifest.md").read_text(encoding="utf-8")
            self.assertIn("交付清单", manifest)
            change = render_change_log("P", [{"date": "2026-12-16", "version": "v1", "change": "阈值 0.1→0.05",
                                              "reason": "客户要求", "impact": "差异表", "rerun": "是",
                                              "command": "omicsflow differential", "checker": "QA"}])
            self.assertIn("变更与重跑记录", change)
            self.assertIn("阈值 0.1→0.05", change)
            destruction = render_destruction("P", ["工作目录", "交付副本"])
            self.assertIn("数据销毁记录", destruction)
            self.assertIn("销毁方式", destruction)

    def test_manifest_with_real_package_contains_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            package = tmp / "package"
            deliver(package, differential=_fake_engine_dir(tmp), enrichment=_fake_enrichment_dir(tmp), project="M")
            text = render_manifest("M", package)
            self.assertIn("delivery.json", text)
            self.assertIn("6.Report", text)  # 目录路径或文件
            self.assertTrue(any(len(part.strip()) == 16 and part.strip().isalnum() for part in text.split("|")))

    def test_cli_templates_default_all(self):
        with tempfile.TemporaryDirectory() as tmp:
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = commercial.cmd_templates(argparse.Namespace(
                    out=tmp, kind="all", project="Proj", client="Client", package=None))
            self.assertEqual(rc, 0)
            self.assertEqual(len(list(Path(tmp).glob("*.md"))), 5)


class QuoteTest(unittest.TestCase):
    def test_quote_scales_with_samples_and_complexity(self):
        q1 = estimate_quote(6, ["rnaseq"], "standard")
        q2 = estimate_quote(12, ["rnaseq"], "standard")
        q3 = estimate_quote(12, ["rnaseq"], "complex")
        q4 = estimate_quote(12, ["rnaseq"], "basic")
        self.assertEqual(q1["items"][0]["subtotal"], 1500 + 60 * 6)
        self.assertGreater(q2["total"], q1["total"])
        self.assertAlmostEqual(q3["total"], q2["total"] * 1.5)
        self.assertAlmostEqual(q4["total"], q2["total"] * 0.8)
        self.assertEqual(len(q2["assumptions"]) >= 5, True)

    def test_quote_multi_analysis_extra_hours_and_custom_rates(self):
        q = estimate_quote(10, ["rnaseq", "metabolomics"], "standard", hour_rate=400, extra_hours=2.5)
        subtotal = (1500 + 60 * 10) + (1500 + 80 * 10)
        self.assertEqual(q["subtotal"], subtotal)
        self.assertEqual(q["expert_fee"], 1000.0)
        self.assertEqual(q["total"], subtotal + 1000.0)
        custom = estimate_quote(10, ["rnaseq"], "standard", rates={"rnaseq": {"base": 1000, "per_sample": 10}})
        self.assertEqual(custom["total"], 1100.0)
        text = commercial.render_quote(q)
        self.assertIn("合计", text)
        self.assertIn("假设与可调项", text)

    def test_invalid_inputs_raise(self):
        with self.assertRaises(CommercialError):
            estimate_quote(0, ["rnaseq"])
        with self.assertRaises(CommercialError):
            estimate_quote(5, ["unknown"])
        with self.assertRaises(CommercialError):
            estimate_quote(5, ["rnaseq"], complexity="extreme")

    def test_cli_writes_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "quote.json"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = commercial.cmd_quote(argparse.Namespace(
                    samples=8, analyses="rnaseq,enrichment", complexity="standard", currency="CNY",
                    hour_rate=500.0, extra_hours=0.0, rates_json=None, out=str(out)))
            self.assertEqual(rc, 0)
            data = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(data["samples"], 8)
            self.assertEqual(data["total"], (1500 + 60 * 8) + 800)


class SecurityTest(unittest.TestCase):
    def test_static_network_import_audit_clean(self):
        audit = audit_network_imports()
        self.assertTrue(audit["clean"], audit)
        self.assertEqual(audit["unexpected"], [])
        # allowlisted: explicit fetch commands + loopback-only developer QA scripts
        allowed = {"omicsflow/genesets.py", "omicsflow/geo.py", "scripts/fetch_extra_genesets.py",
                   "scripts/fetch_advanced_data.py", "scripts/red_team_checks.py", "scripts/stress_web.py"}
        self.assertTrue(all(h["file"] in allowed for h in audit["network_imports"]))

    def test_demo_runs_with_socket_blocked(self):
        result = run_offline_check(timeout=600)
        self.assertEqual(result["status"], "PASS", result.get("stderr_tail"))
        self.assertTrue(result["demo_completed"])
        self.assertFalse(result["network_block_triggered"])
        self.assertIsNotNone(result["report_html_bytes"])

    def test_saved_offline_check_json_is_pass(self):
        saved = json.loads((ROOT / "docs" / "offline_check.json").read_text(encoding="utf-8"))
        self.assertEqual(saved["status"], "PASS")
        self.assertFalse(saved["network_block_triggered"])

    def test_disclaimer_documents_scope(self):
        text = (ROOT / "docs" / "DISCLAIMER.md").read_text(encoding="utf-8")
        self.assertIn("不提供医疗、临床、诊断", text)
        self.assertIn("未验证", text)
        self.assertIn("OP 2.3", text)  # consistency FAIL is disclosed, not claimed as verified
        self.assertIn("(FAIL)" if "(FAIL)" in text else "FAIL", text)


if __name__ == "__main__":
    unittest.main()
