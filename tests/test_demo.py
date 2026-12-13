"""Demo test: one command produces a complete package and one line per step."""

import argparse
import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from omicsflow.demo import cmd_demo

STEP_NAMES = ("演示数据", "实验设计", "差异分析", "基因集富集", "交付目录", "中文报告", "目录树与校验")


def _run_demo(out: Path) -> tuple[int, str]:
    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer):
        status = cmd_demo(argparse.Namespace(out=str(out), engine="pydeseq2", work=None))
    return status, buffer.getvalue()


class DemoTest(unittest.TestCase):
    def test_demo_runs_eight_steps_and_builds_a_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "demo"
            status, text = _run_demo(out)
            self.assertEqual(status, 0)
            for index, name in enumerate(STEP_NAMES, 1):
                self.assertIn(f"[{index}/8] {name} … 完成（耗时 ", text)
            # the eighth step is optional: it either ran crosscheck or said it skipped it
            self.assertIn("[8/8] 数值核对 …", text)
            self.assertTrue("VERIFIED" in text or "未检测到 crosscheck" in text, text)
            self.assertIn("总耗时 ", text)

            for name in ("0.SupFile", "1.QC", "2.Mapping", "3.Quant", "4.Differential", "5.Enrichment", "6.Report"):
                self.assertTrue((out / name / "readme.txt").is_file(), name)
            self.assertTrue((out / "delivery.json").is_file())
            self.assertTrue((out / "result_tree.html").is_file())
            pack = out / "0.SupFile" / "crosscheck_pack"
            for name in ("report.md", "claims.json", "manifest.json", "data/samples.csv", "data/differential.csv"):
                self.assertTrue((pack / name).is_file(), name)
            record = json.loads((out / "0.SupFile" / "crosscheck_run.json").read_text(encoding="utf-8"))
            self.assertEqual(record["ran"], "VERIFIED" in text)
            self.assertGreater(record["claims"], 0)
            report = (out / "6.Report" / "report.html").read_text(encoding="utf-8")
            self.assertIn("请在此补充生物学解读", report)
            self.assertIn("data:image/png;base64,", report)
            self.assertIn('<section id="crosscheck">', report)

    def test_demo_skips_the_numeric_check_when_crosscheck_is_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "demo"
            with mock.patch("omicsflow.demo.find_crosscheck", return_value=None):
                status, text = _run_demo(out)
            self.assertEqual(status, 0)
            self.assertIn("[8/8] 数值核对 … 未检测到 crosscheck，跳过（可选步骤）", text)
            record = json.loads((out / "0.SupFile" / "crosscheck_run.json").read_text(encoding="utf-8"))
            self.assertFalse(record["ran"])
            self.assertIn("未检测到 crosscheck", record["reason"])
            report = (out / "6.Report" / "report.html").read_text(encoding="utf-8")
            self.assertIn("未运行", report)
            self.assertNotIn("VERIFIED", report)

    def test_demo_refuses_the_docker_engine(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cmd_demo(argparse.Namespace(out="unused", engine="da", work=None))
        self.assertEqual(status, 2)
        self.assertIn("需要 Docker", buffer.getvalue())


if __name__ == "__main__":
    unittest.main()
