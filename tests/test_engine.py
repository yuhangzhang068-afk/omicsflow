"""Engine tests: input parsing, the standard column contract, and a tiny end-to-end run.

The end-to-end test uses a synthetic 60-gene x 6-sample matrix (fixed seed) so it runs in a
couple of seconds and never touches the network.
"""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from omicsflow.engine_pydeseq2 import (
    STANDARD_COLUMNS,
    EngineError,
    load_contrasts,
    load_counts,
    load_observations,
    run_differential,
)

FIXTURES = Path(__file__).resolve().parent / "fixtures"
DEMO = Path(__file__).resolve().parents[1] / "omicsflow" / "datasets" / "demo"


class LoadCountsTest(unittest.TestCase):
    def test_demo_matrix_is_genes_by_samples(self):
        counts, names = load_counts(DEMO / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv")
        self.assertEqual(counts.shape, (1000, 6))
        self.assertEqual(list(counts.columns), [f"SRX804238{i}" for i in range(1, 7)])
        self.assertEqual(names.loc["ENSMUSG00000023978"], "Prph2")  # first row of the matrix

    def test_duplicate_gene_ids_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "counts.tsv"
            path.write_text("gene_id\tgene_name\ts1\ts2\nG1\tA\t1\t2\nG1\tB\t3\t4\n", encoding="utf-8")
            with self.assertRaises(EngineError):
                load_counts(path)

    def test_too_few_columns_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "counts.tsv"
            path.write_text("gene_id\ts1\nG1\t1\n", encoding="utf-8")
            with self.assertRaises(EngineError):
                load_counts(path)


class LoadContrastsTest(unittest.TestCase):
    def test_upstream_contrasts_are_parsed(self):
        contrasts = load_contrasts(DEMO / "SRP254919.contrasts.yaml")
        self.assertEqual(len(contrasts), 2)
        self.assertEqual(contrasts[1]["blocking_factors"], ["sample_number"])
        self.assertEqual(contrasts[0]["variable"], "treatment")

    def test_bad_comparison_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "contrasts.yaml"
            path.write_text("contrasts:\n  - id: x\n    comparison: [a, b]\n", encoding="utf-8")
            with self.assertRaises(EngineError):
                load_contrasts(path)


def _synthetic_study(tmp: Path) -> tuple[Path, Path, Path]:
    rng = np.random.default_rng(7)
    genes = [f"G{i:03d}" for i in range(60)]
    samples = [f"S{i}" for i in range(1, 7)]
    counts = rng.poisson(lam=40, size=(60, 6))
    counts[:10, 3:] *= 6  # first ten genes are up-regulated in the second group
    matrix = pd.DataFrame(counts, columns=samples)
    matrix.insert(0, "gene_name", [f"gene{i}" for i in range(60)])
    matrix.insert(0, "gene_id", genes)
    counts_path = tmp / "counts.tsv"
    matrix.to_csv(counts_path, sep="\t", index=False)

    observations = pd.DataFrame({"sample": samples, "treatment": ["ctrl"] * 3 + ["treat"] * 3})
    observations_path = tmp / "observations.tsv"
    observations.to_csv(observations_path, sep="\t", index=False)

    contrasts_path = tmp / "contrasts.yaml"
    contrasts_path.write_text(yaml.safe_dump(
        {"contrasts": [{"id": "treatment_ctrl_treat", "comparison": ["treatment", "ctrl", "treat"]}]}),
        encoding="utf-8")
    return counts_path, observations_path, contrasts_path


class RunDifferentialTest(unittest.TestCase):
    def test_end_to_end_writes_the_standard_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            counts_path, observations_path, contrasts_path = _synthetic_study(tmp_path)
            out = tmp_path / "engine"
            info = run_differential(counts_path, observations_path, contrasts_path, out, alpha=0.1)

            self.assertEqual(info["engine"], "pydeseq2")
            self.assertEqual(info["n_genes"], 60)
            self.assertEqual(info["n_samples"], 6)
            self.assertFalse(info["counts_rounded"])

            table = pd.read_csv(out / "differential" / "treatment_ctrl_treat.tsv", sep="\t")
            self.assertEqual(list(table.columns), STANDARD_COLUMNS)
            self.assertEqual(len(table), 60)
            self.assertTrue(table["padj"].is_monotonic_increasing or table["padj"].isna().any())
            # the planted genes are the significant ones, and they are up-regulated
            significant = table[table["padj"] < 0.1]
            self.assertTrue(set(significant["gene_id"]) <= {f"G{i:03d}" for i in range(10)})
            self.assertTrue((significant["log2FoldChange"] > 0).all())

            for figure in (out / "plots" / "pca.png", out / "plots" / "sample_distance.png",
                           out / "plots" / "treatment_ctrl_treat_volcano.png",
                           out / "plots" / "treatment_ctrl_treat_ma.png"):
                self.assertTrue(figure.exists() and figure.stat().st_size > 1000, figure)
            self.assertTrue((out / "normalised_counts.tsv").exists())
            self.assertTrue((out / "vst_counts.tsv").exists())
            self.assertTrue((out / "engine.json").exists())

    def test_non_integer_counts_are_rounded_like_nf_core(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            counts_path, observations_path, contrasts_path = _synthetic_study(tmp_path)
            frame = pd.read_csv(counts_path, sep="\t")
            frame["S1"] = frame["S1"].astype(float)
            frame.loc[0, "S1"] = 41.6  # length-scaled style value
            frame.to_csv(counts_path, sep="\t", index=False)
            info = run_differential(counts_path, observations_path, contrasts_path, tmp_path / "engine")
            self.assertTrue(info["counts_rounded"])
            self.assertEqual(info["non_integer_cells"], 1)

    def test_missing_sample_column_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            counts_path, observations_path, contrasts_path = _synthetic_study(tmp_path)
            observations = pd.read_csv(observations_path, sep="\t")
            observations.loc[0, "sample"] = "NOT_IN_MATRIX"
            observations.to_csv(observations_path, sep="\t", index=False)
            with self.assertRaises(EngineError) as ctx:
                run_differential(counts_path, observations_path, contrasts_path, tmp_path / "engine")
            self.assertIn("NOT_IN_MATRIX", str(ctx.exception))

    def test_observations_must_not_repeat_a_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "observations.tsv"
            path.write_text("sample\ttreatment\nS1\tctrl\nS1\tctrl\n", encoding="utf-8")
            with self.assertRaises(EngineError):
                load_observations(path)


if __name__ == "__main__":
    unittest.main()
