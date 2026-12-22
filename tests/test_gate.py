"""Public Dataset Gate: registry, structured claims, report sanitation."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from omicsflow import gate

ROOT = Path(__file__).resolve().parents[1]


class GateRegistryTest(unittest.TestCase):
    def test_registry_pre_registers_public_datasets(self):
        registry = gate._load_registry(ROOT / "datasets" / "gate_registry.json")
        ids = [d["id"] for d in registry["datasets"]]
        self.assertEqual(ids, ["rnaseq_o19", "amplicon_dietswap",
                               "metabolomics_nutrimouse",
                               "sp_dlpfc", "sp_mouse_brain", "sp_simulated",
                               "sc_pbmc3k", "sc_pbmc_multi", "sc_simulated"])
        kinds = {d["kind"] for d in registry["datasets"]}
        self.assertEqual(kinds, {"rnaseq", "amplicon", "metabolomics",
                                 "spatial", "scrna"})
        text = (ROOT / "datasets" / "gate_registry.json").read_text(encoding="utf-8")
        self.assertNotIn("/Users/", text)
        for entry in registry["datasets"]:
            self.assertGreater(entry["size_bytes"], 0)
            self.assertTrue(entry["source"] and entry["license"] and entry["reference"])
            self.assertIn("budget_seconds", entry["criteria"])
            self.assertIn("budget_peak_rss_bytes", entry["criteria"])
        deferred = {item["name"].split()[0] for item in registry["deferred"]}
        self.assertTrue(any("airway" in name for name in deferred))
        self.assertTrue(all(item["status"] == "pending_approval" for item in registry["deferred"]))

    def test_registry_rejects_missing_fields_and_unknown_kind(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad = Path(tmp) / "bad.json"
            bad.write_text(json.dumps({"datasets": [{"id": "x", "kind": "rnaseq"}]}), encoding="utf-8")
            with self.assertRaises(ValueError):
                gate._load_registry(bad)
            unknown = Path(tmp) / "unknown.json"
            entry = json.loads((ROOT / "datasets" / "gate_registry.json").read_text(encoding="utf-8"))
            entry["datasets"][0]["kind"] = "not-a-kind"
            unknown.write_text(json.dumps(entry), encoding="utf-8")
            with self.assertRaises(ValueError):
                gate._load_registry(unknown)


class GateBookTest(unittest.TestCase):
    def test_claims_declare_structured_fields_and_count_statistic(self):
        with tempfile.TemporaryDirectory() as tmp:
            pack = Path(tmp) / "pack"
            (pack / "data").mkdir(parents=True)
            (pack / "data" / "summary.csv").write_text("metric,value\nn,40\n", encoding="utf-8")
            book = gate.GateBook("测试", "说明")
            book.numeric_cell(pack, "样本数：40。", file="data/summary.csv", where={"metric": "n"},
                              column="value", value=40, decimals=0, quote="样本数：{v}",
                              metric_key="n", statistic="count")
            book.write(pack)
            claims = json.loads((pack / "claims.json").read_text(encoding="utf-8"))["claims"]
            self.assertEqual(len(claims), 3)  # file_hash + csv_cell + text_number
            for claim in claims:
                for field in ("comparison", "unit", "asserts_direction", "design", "statistic"):
                    self.assertIn(field, claim)
            by_kind = {claim["kind"]: claim for claim in claims}
            self.assertEqual(by_kind["file_hash"]["statistic"], "hash")
            self.assertEqual(by_kind["csv_cell"]["statistic"], "value")
            self.assertEqual(by_kind["text_number"]["statistic"], "count")


class GateHelpersTest(unittest.TestCase):
    def test_sanitise_removes_local_absolute_paths(self):
        dirty = {"path": "/" + "Users/someone/secret/file.txt", "note": "see /" + "Users/a/b"}
        clean = gate._sanitise(dirty, ROOT)
        self.assertNotIn("/Users/", json.dumps(clean))

    def test_generic_report_template_has_toc_modules_checkbar_and_limitations(self):
        summary = {"total": 3, "verified": 3, "refuted": 0, "partial": 0,
                   "needs_review": 0, "unverifiable": 0, "invalid": 0}
        html = gate._render_gate_html(
            "zh", "demo", "示例", "amplicon", gate.FIXED_TIMESTAMP,
            [{"id": "summary", "title": "1. 摘要", "paragraphs": ["p"]},
             {"id": "limitations", "title": "6. 局限与声明", "paragraphs": ["l"]}],
            summary, True, {"ran": True, "tool": {"name": "agent-crosscheck"}},
            figures=[{"title": "图", "caption": "c", "how_to": "h", "png": "a.png",
                      "pdf": "a.pdf", "data_uri": "data:image/png;base64,AAAA"}],
            package=None,
            cover_facts=[("样本 samples", 6)],
            modules=[{"label_zh": "质控", "label_en": "QC", "state": "ok"}])
        self.assertIn('<nav class="toc">', html)
        self.assertIn('href="#summary"', html)
        self.assertIn('href="#figures"', html)
        self.assertIn('href="#crosscheck"', html)
        self.assertIn('class="module-check"', html)
        self.assertIn('class="check-bar ok"', html)
        self.assertIn("3/3 数值核对通过", html)
        self.assertIn("局限与声明", html)
        self.assertIn("版面 <b>6</b> 页 · 图件 <b>1</b> 幅", html)

    def test_generic_report_checkbar_tracks_failed_numeric_check(self):
        summary = {"total": 3, "verified": 1, "refuted": 2, "partial": 0,
                   "needs_review": 0, "unverifiable": 0, "invalid": 0, "invalidated": 0}
        html = gate._render_gate_html("en", "demo", "demo", "metabolomics", gate.FIXED_TIMESTAMP,
                                      [{"id": "summary", "title": "1. Summary", "paragraphs": ["p"]}],
                                      summary, True, {"ran": True})
        self.assertIn('class="check-bar fail"', html)
        self.assertIn("Numeric check: 2 failed", html)

    def test_gmt_parser_and_bh(self):
        with tempfile.TemporaryDirectory() as tmp:
            gmt = Path(tmp) / "sets.gmt"
            gmt.write_text("SET_A\tdesc\tG1\tG2\n\nSET_B\tdesc\tG2\tG3\tG4\n", encoding="utf-8")
            parsed = gate._parse_gmt(gmt)
            self.assertEqual(parsed, [("SET_A", {"G1", "G2"}), ("SET_B", {"G2", "G3", "G4"})])
        q = gate._bh([0.01, 0.04, 0.03])
        self.assertEqual([round(x, 4) for x in q], [0.03, 0.04, 0.04])

    def test_evaluator_fails_on_refuted_and_marks_low_power_edger(self):
        entry = {"kind": "rnaseq", "criteria": {
            "reference": {"deseq2": {"lfc_spearman_min": 0.98, "jaccard_min": 0.85},
                          "edger": {"lfc_spearman_min": 0.98, "direction_min": 0.95,
                                    "jaccard_min": 0.85, "low_power_min_sig": 5}},
            "budget_seconds": 10, "budget_peak_rss_bytes": 1000}}
        metrics = {
            "validation": {"ok": True},
            "qc": {"status": "warn", "verdict": "done"},
            "delivery_check": {"passed": True, "methods": True, "software_versions": True},
            "crosscheck_record": {"ran": True},
            "crosscheck_summary": {"total": 1, "verified": 0, "refuted": 1},
            "crosscheck_fields": {"claims": 1, "all_structured": True},
            "pairs": {
                "pydeseq2__deseq2": {"metrics": {"lfc_spearman": 1.0, "jaccard": 0.95}},
                "pydeseq2__edger": {"metrics": {"lfc_spearman": 0.999, "direction": 1.0,
                                                "jaccard": 0.0, "n_sig_a": 45, "n_sig_b": 0}},
            },
        }
        perf = {"single_run_seconds": 1, "peak_rss_bytes": 100}
        repro = {"params_equal": True, "hashes_equal": True}
        passed, results, root = gate._evaluate_criteria(entry, metrics, repro, perf)
        self.assertFalse(passed)
        self.assertIn("crosscheck_refuted_zero", root)
        by_id = {r["id"]: r for r in results}
        self.assertFalse(by_id["crosscheck_refuted_zero"]["passed"])
        self.assertFalse(by_id["reference_edger"]["passed"])
        self.assertIn("not met: effect sizes agree, significant sets disagree", by_id["reference_edger"]["detail"])
        self.assertTrue(by_id["reference_edger"].get("deviation"))
        self.assertEqual(by_id["reference_edger"].get("status_text"), "未达标（效应量一致，显著集合不一致）")

    def test_low_power_edger_is_a_deviation_not_a_hard_failure(self):
        entry = {"kind": "rnaseq", "criteria": {
            "reference": {"deseq2": {"lfc_spearman_min": 0.98, "jaccard_min": 0.85},
                          "edger": {"lfc_spearman_min": 0.98, "direction_min": 0.95,
                                    "jaccard_min": 0.85, "low_power_min_sig": 5}},
            "budget_seconds": 10, "budget_peak_rss_bytes": 1000}}
        metrics = {
            "validation": {"ok": True}, "qc": {"status": "warn", "verdict": "done"},
            "delivery_check": {"passed": True, "methods": True, "software_versions": True},
            "crosscheck_record": {"ran": True},
            "crosscheck_summary": {"total": 1, "verified": 1, "refuted": 0},
            "crosscheck_fields": {"claims": 1, "all_structured": True},
            "pairs": {
                "pydeseq2__deseq2": {"metrics": {"lfc_spearman": 1.0, "jaccard": 0.95}},
                "pydeseq2__edger": {"metrics": {"lfc_spearman": 0.999, "direction": 1.0,
                                                "jaccard": 0.0, "n_sig_a": 45, "n_sig_b": 0}},
            },
        }
        passed, results, root = gate._evaluate_criteria(
            entry, metrics, {"params_equal": True, "hashes_equal": True},
            {"single_run_seconds": 1, "peak_rss_bytes": 100})
        self.assertTrue(passed)
        self.assertIsNone(root)
        edger = next(r for r in results if r["id"] == "reference_edger")
        self.assertFalse(edger["passed"])
        self.assertTrue(edger.get("deviation"))
        self.assertEqual(edger["status_text"], "未达标（效应量一致，显著集合不一致）")


if __name__ == "__main__":
    unittest.main()
