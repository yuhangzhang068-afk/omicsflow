"""Plot tests: the Top-gene heatmap matrix (selection, ordering, scaling) and its figure."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.plots import top_gene_matrix, top_genes_heatmap


def _study() -> tuple[pd.DataFrame, pd.DataFrame, pd.Series]:
    """Four genes x four samples; G4 has no padj, so it can never be ranked."""
    samples = ["S1", "S2", "S3", "S4"]
    groups = pd.Series(["ctrl", "ctrl", "treat", "treat"], index=samples, name="group")
    vst = pd.DataFrame(
        {"S1": [1.0, 2.0, 3.0, 4.0], "S2": [2.0, 2.5, 3.5, 4.5],
         "S3": [5.0, 1.0, 3.0, 4.2], "S4": [6.0, 1.5, 3.2, 4.4]},
        index=["G1", "G2", "G3", "G4"])
    results = pd.DataFrame({
        "gene_id": ["G1", "G2", "G3", "G4"],
        "gene_name": ["alpha", "beta", "gamma", "delta"],
        "padj": [0.05, 0.01, 0.2, np.nan],
    })
    return vst, results, groups


class TopGeneMatrixTest(unittest.TestCase):
    def test_takes_the_top_n_by_padj_in_that_order(self):
        vst, results, groups = _study()
        z = top_gene_matrix(vst, results, groups, level_order=["ctrl", "treat"], n=2)
        self.assertEqual(list(z.index), ["beta", "alpha"])
        self.assertEqual(list(z.columns), ["S1", "S2", "S3", "S4"])

    def test_columns_follow_the_level_order(self):
        vst, results, groups = _study()
        z = top_gene_matrix(vst, results, groups, level_order=["treat", "ctrl"], n=2)
        self.assertEqual(list(z.columns), ["S3", "S4", "S1", "S2"])

    def test_rows_are_z_scores(self):
        vst, results, groups = _study()
        z = top_gene_matrix(vst, results, groups, level_order=["ctrl", "treat"], n=3)
        self.assertTrue(np.allclose(z.mean(axis=1).to_numpy(), 0.0))
        self.assertTrue(np.allclose(z.std(axis=1, ddof=1).to_numpy(), 1.0))

    def test_genes_without_padj_are_never_ranked(self):
        vst, results, groups = _study()
        z = top_gene_matrix(vst, results, groups, level_order=["ctrl", "treat"], n=30)
        self.assertEqual(list(z.index), ["beta", "alpha", "gamma"])

    def test_missing_gene_name_falls_back_to_the_id(self):
        vst, results, groups = _study()
        results.loc[results["gene_id"] == "G2", "gene_name"] = "nan"
        z = top_gene_matrix(vst, results, groups, level_order=["ctrl", "treat"], n=1)
        self.assertEqual(list(z.index), ["G2"])

    def test_none_when_no_gene_has_a_padj(self):
        vst, results, groups = _study()
        results["padj"] = np.nan
        self.assertIsNone(top_gene_matrix(vst, results, groups, level_order=["ctrl", "treat"]))


class TopGenesHeatmapTest(unittest.TestCase):
    def test_writes_a_figure(self):
        vst, results, groups = _study()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "heatmap.png"
            written = top_genes_heatmap(vst, results, groups, path, level_order=["ctrl", "treat"],
                                        n=3, title="treat vs ctrl")
            self.assertEqual(written, str(path))
            self.assertTrue(path.is_file() and path.stat().st_size > 1000)

    def test_nothing_to_draw_returns_none_and_writes_nothing(self):
        vst, results, groups = _study()
        results["padj"] = np.nan
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "heatmap.png"
            self.assertIsNone(top_genes_heatmap(vst, results, groups, path))
            self.assertFalse(path.exists())


if __name__ == "__main__":
    unittest.main()
