"""Engine consistency check tests (OP 2.3): pure comparison metrics, CLI, optional R integration."""

from __future__ import annotations

import contextlib
import io
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow import cli
from omicsflow.consistency import (
    CONSISTENCY_SCHEMA,
    PAIR_RULES,
    ConsistencyError,
    compare_tables,
    format_summary,
    run_consistency,
)

ROOT = Path(__file__).resolve().parents[1]
DEMO_COUNTS = ROOT / "omicsflow" / "datasets" / "demo" / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"


def _table(n: int = 60, *, lfc_scale: float = 1.0, sig: int = 6, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    genes = [f"G{i:04d}" for i in range(n)]
    lfc = rng.normal(0, lfc_scale, n)
    padj = np.full(n, 0.5)
    padj[:sig] = 0.001
    padj[sig:sig + 4] = 0.05
    frame = pd.DataFrame({
        "gene_id": genes, "gene_name": genes,
        "baseMean": rng.uniform(10, 1000, n),
        "log2FoldChange": lfc, "lfcSE": 0.2, "stat": lfc / 0.2,
        "pvalue": padj, "padj": padj,
    })
    return frame.set_index("gene_id")


def _write_tsv(frame: pd.DataFrame, path: Path) -> Path:
    frame.reset_index().to_csv(path, sep="\t", index=False)
    return path


class CompareTablesTest(unittest.TestCase):
    def test_identical_tables_pass_all_checks(self):
        a = _table()
        result = compare_tables(a, a.copy(), 0.1, PAIR_RULES["pydeseq2__deseq2"])
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["failures"], [])
        m = result["metrics"]
        self.assertEqual(m["common_frac"], 1.0)
        self.assertEqual(m["lfc_spearman"], 1.0)
        self.assertEqual(m["lfc_pearson"], 1.0)
        self.assertEqual(m["padj_spearman"], 1.0)
        self.assertEqual(m["n_sig_a"], 10)
        self.assertEqual(m["jaccard"], 1.0)
        self.assertEqual(m["overlap"], 1.0)
        self.assertEqual(m["direction"], 1.0)

    def test_sign_flip_fails_direction_and_low_jaccard_fails(self):
        a = _table()
        b = a.copy()
        b.loc[b.index[:6], "log2FoldChange"] *= -1
        b.loc[b.index[4:20], "padj"] = 0.9
        result = compare_tables(a, b, 0.1, PAIR_RULES["pydeseq2__deseq2"])
        self.assertEqual(result["status"], "FAIL")
        self.assertIn("direction", result["failures"])
        self.assertIn("jaccard", result["failures"])
        self.assertLess(result["metrics"]["direction"], 1.0)
        self.assertEqual(result["metrics"]["n_both"], 4)
        self.assertEqual(result["metrics"]["n_sig_a"], 10)
        self.assertEqual(result["metrics"]["n_sig_b"], 4)

    def test_common_frac_counts_missing_padj_as_not_tested(self):
        a = _table()
        b = _table()
        b.loc[b.index[:30], "padj"] = np.nan
        result = compare_tables(a, b, 0.1, PAIR_RULES["pydeseq2__deseq2"])
        self.assertEqual(result["metrics"]["n_tested_a"], 60)
        self.assertEqual(result["metrics"]["n_tested_b"], 30)
        self.assertEqual(result["metrics"]["common_frac"], 0.5)
        self.assertIn("common_frac", result["failures"])

    def test_one_side_zero_significant_no_division_error(self):
        a = _table()
        b = _table()
        b["padj"] = 0.9
        result = compare_tables(a, b, 0.1, PAIR_RULES["pydeseq2__edger"])
        self.assertEqual(result["status"], "FAIL")
        self.assertIsNone(result["metrics"]["overlap"])
        self.assertTrue(result["checks"]["overlap"].get("na"))
        self.assertEqual(result["metrics"]["jaccard"], 0.0)
        self.assertIn("jaccard", result["failures"])
        self.assertNotIn("overlap", result["failures"])

    def test_both_zero_significant_marks_significance_checks_na(self):
        a = _table()
        b = _table()
        a["padj"] = np.linspace(0.2, 0.9, len(a))
        b["padj"] = np.linspace(0.25, 0.95, len(b))
        result = compare_tables(a, b, 0.1, PAIR_RULES["pydeseq2__deseq2"])
        self.assertEqual(result["status"], "PASS")
        for name in ("jaccard", "overlap", "direction"):
            self.assertTrue(result["checks"][name].get("na"))

    def test_missing_column_and_duplicate_gene_raise(self):
        a = _table()
        with tempfile.TemporaryDirectory() as tmp:
            path = _write_tsv(a.drop(columns=["padj"]), Path(tmp) / "bad.tsv")
            with self.assertRaises(ConsistencyError):
                compare_tables(path, path, 0.1)
            dup = a.copy()
            dup.index = ["G0000"] * len(dup)
            path2 = _write_tsv(dup, Path(tmp) / "dup.tsv")
            with self.assertRaises(ConsistencyError):
                compare_tables(path2, path2, 0.1)

    def test_tables_can_be_file_paths(self):
        a = _table()
        with tempfile.TemporaryDirectory() as tmp:
            pa = _write_tsv(a, Path(tmp) / "a.tsv")
            pb = _write_tsv(a, Path(tmp) / "b.tsv")
            result = compare_tables(pa, pb, 0.1, PAIR_RULES["pydeseq2__deseq2"])
            self.assertEqual(result["status"], "PASS")


class ConsistencyCliTest(unittest.TestCase):
    def test_missing_rscript_raises_clear_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            obs = tmp / "obs.tsv"
            pd.DataFrame({"sample": ["S1", "S2", "S3", "S4", "S5", "S6"],
                          "group": ["A", "A", "A", "B", "B", "B"]}).to_csv(obs, sep="\t", index=False)
            con = tmp / "contrasts.yaml"
            con.write_text("contrasts:\n- id: g_A_B\n  comparison: [group, A, B]\n", encoding="utf-8")
            with self.assertRaises(ConsistencyError) as ctx:
                run_consistency(DEMO_COUNTS, obs, con, tmp / "out", rscript=str(tmp / "no-such-Rscript"))
            self.assertEqual(ctx.exception.code, "E_CONSISTENCY")
            self.assertEqual(ctx.exception.exit_code, 3)

    def test_parser_help(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as ctx:
                cli.main(["consistency", "--help"])
        self.assertEqual(ctx.exception.code, 0)
        text = out.getvalue()
        for flag in ("--counts", "--observations", "--contrasts", "--out", "--alpha", "--rscript"):
            self.assertIn(flag, text)


def _has_r_engines() -> bool:
    rscript = shutil.which("Rscript")
    if not rscript:
        return False
    code = 'ok <- requireNamespace("DESeq2", quietly=TRUE) && requireNamespace("edgeR", quietly=TRUE); quit(status=if (ok) 0 else 1)'
    return subprocess.run([rscript, "-e", code], capture_output=True).returncode == 0


class ConsistencyIntegrationTest(unittest.TestCase):
    @unittest.skipUnless(_has_r_engines(), "需要本机 Rscript + DESeq2 + edgeR（只用于对照）")
    def test_end_to_end_on_demo_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            counts = tmp / "counts.tsv"
            frame = pd.read_csv(DEMO_COUNTS, sep="\t").iloc[:120].copy()
            frame.to_csv(counts, sep="\t", index=False)
            samples = list(frame.columns[2:])
            obs = tmp / "obs.tsv"
            pd.DataFrame({"sample": samples,
                          "group": ["A", "A", "A", "B", "B", "B"]}).to_csv(obs, sep="\t", index=False)
            con = tmp / "contrasts.yaml"
            con.write_text("contrasts:\n- id: g_A_B\n  comparison: [group, A, B]\n", encoding="utf-8")
            out = tmp / "out"
            report = run_consistency(counts, obs, con, out, alpha=0.1)

            self.assertEqual(report["schema"], CONSISTENCY_SCHEMA)
            self.assertTrue((out / "consistency.json").exists())
            self.assertTrue((out / "consistency_report.md").exists())
            for engine in ("pydeseq2", "deseq2", "edger"):
                self.assertTrue((out / engine).exists())
            self.assertEqual(json.loads((out / "consistency.json").read_text(encoding="utf-8"))["status"],
                             report["status"])
            contrast = report["contrasts"][0]
            self.assertEqual(contrast["id"], "g_A_B")
            self.assertEqual(set(contrast["pairs"]), {"pydeseq2__deseq2", "pydeseq2__edger", "deseq2__edger"})
            for pair in contrast["pairs"].values():
                self.assertIn(pair["status"], ("PASS", "FAIL"))
                for name in ("common_frac", "lfc_spearman", "padj_spearman"):
                    self.assertIn(name, pair["metrics"])
            self.assertEqual(report["passed"], all(p["status"] == "PASS"
                                                   for p in contrast["pairs"].values()))
            self.assertIn("总结论", format_summary(report))
            md = (out / "consistency_report.md").read_text(encoding="utf-8")
            self.assertIn("引擎一致性对照报告", md)
            self.assertIn(report["status"], md)

            # CLI exit code: 0 for PASS, 3 for FAIL (needs human, not released)
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                rc = cli.main(["consistency", "--counts", str(counts), "--observations", str(obs),
                               "--contrasts", str(con), "--out", str(tmp / "out2")])
            self.assertEqual(rc, 0 if report["status"] == "PASS" else 3)


if __name__ == "__main__":
    unittest.main()