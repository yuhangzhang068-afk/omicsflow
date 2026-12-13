"""Tests for the command line surface (no analysis is run here)."""

import contextlib
import io
import unittest

from omicsflow import __version__
from omicsflow.cli import build_parser, main


class BuildParserTest(unittest.TestCase):
    def test_help_lists_every_subcommand(self):
        text = build_parser().format_help()
        for name in ("init", "differential", "enrichment", "deliver", "report", "demo"):
            self.assertIn(name, text)

    def test_differential_defaults(self):
        args = build_parser().parse_args(
            ["differential", "--counts", "c.tsv", "--observations", "o.tsv", "--contrasts", "x.yaml",
             "--out", "out"]
        )
        self.assertEqual(args.engine, "pydeseq2")
        self.assertAlmostEqual(args.alpha, 0.1)
        self.assertEqual(args.handler, ("engine_pydeseq2", "cmd_differential"))

    def test_demo_default_outdir(self):
        args = build_parser().parse_args(["demo"])
        self.assertEqual(args.out, "deliverables/demo")

    def test_unknown_engine_is_rejected(self):
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            build_parser().parse_args(["demo", "--engine", "edger"])


class MainTest(unittest.TestCase):
    def test_no_command_prints_help(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            code = main([])
        self.assertEqual(code, 0)
        self.assertIn("omicsflow", buffer.getvalue())

    def test_version_flag(self):
        buffer = io.StringIO()
        with self.assertRaises(SystemExit) as ctx, contextlib.redirect_stdout(buffer):
            main(["--version"])
        self.assertEqual(ctx.exception.code, 0)
        self.assertIn(__version__, buffer.getvalue())


if __name__ == "__main__":
    unittest.main()
