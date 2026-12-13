"""Demo test: one command produces a complete package and one line per step."""

import argparse
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from omicsflow.demo import cmd_demo


class DemoTest(unittest.TestCase):
    def test_demo_runs_seven_steps_and_builds_a_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "demo"
            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                status = cmd_demo(argparse.Namespace(out=str(out), engine="pydeseq2", work=None))
            self.assertEqual(status, 0)
            text = buffer.getvalue()
            for index, name in enumerate(
                ("演示数据", "实验设计", "差异分析", "基因集富集", "交付目录", "中文报告", "目录树与校验"), 1
            ):
                self.assertIn(f"[{index}/7] {name} … 完成（耗时 ", text)
            self.assertIn("总耗时 ", text)

            for name in ("0.SupFile", "1.QC", "2.Mapping", "3.Quant", "4.Differential", "5.Enrichment", "6.Report"):
                self.assertTrue((out / name / "readme.txt").is_file(), name)
            self.assertTrue((out / "delivery.json").is_file())
            self.assertTrue((out / "result_tree.html").is_file())
            report = (out / "6.Report" / "report.html").read_text(encoding="utf-8")
            self.assertIn("请在此补充生物学解读", report)
            self.assertIn("data:image/png;base64,", report)

    def test_demo_refuses_the_docker_engine(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cmd_demo(argparse.Namespace(out="unused", engine="da", work=None))
        self.assertEqual(status, 2)
        self.assertIn("需要 Docker", buffer.getvalue())


if __name__ == "__main__":
    unittest.main()
