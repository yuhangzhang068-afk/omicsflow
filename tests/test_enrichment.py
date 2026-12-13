"""Enrichment tests: ranking construction and a small prerank run against a local GMT."""

import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from omicsflow.enrichment import EnrichmentError, build_ranking, run_enrichment

GMT = "\n".join([
    "SET_A\thttp://example.org/a\t" + "\t".join(f"g{i}" for i in range(1, 21)),
    "SET_B\thttp://example.org/b\t" + "\t".join(f"g{i}" for i in range(21, 41)),
]) + "\n"


def _table() -> pd.DataFrame:
    rows = []
    for index in range(60):
        rows.append({
            "gene_id": f"G{index:03d}", "gene_name": f"g{index + 1}",
            "baseMean": 100.0, "log2FoldChange": 2.0 if index < 20 else -1.0,
            "lfcSE": 0.3, "stat": 6.0 - index * 0.2, "pvalue": 0.001, "padj": 0.01,
        })
    return pd.DataFrame(rows)


class BuildRankingTest(unittest.TestCase):
    def test_sorted_descending_and_indexed_by_gene_name(self):
        ranking = build_ranking(_table())
        self.assertEqual(ranking.index.name, "gene_name")
        self.assertTrue(ranking.is_monotonic_decreasing)
        self.assertEqual(len(ranking), 60)

    def test_duplicate_names_keep_the_strongest_signal(self):
        table = pd.concat([_table(), _table().head(1).assign(stat=-9.0)], ignore_index=True)
        ranking = build_ranking(table)
        self.assertEqual(len(ranking), 60)  # g1 appears twice, once only
        self.assertEqual(ranking.loc["g1"], -9.0)  # |−9| > |6|, so the duplicate kept is −9

    def test_unknown_metric_is_rejected(self):
        with self.assertRaises(EnrichmentError):
            build_ranking(_table(), metric="t_stat")


class RunEnrichmentTest(unittest.TestCase):
    def _differential_dir(self, tmp: Path) -> Path:
        out = tmp / "differential"
        (out / "differential").mkdir(parents=True)
        _table().to_csv(out / "differential" / "c1.tsv", sep="\t", index=False)
        (out / "engine.json").write_text(json.dumps({
            "engine": "pydeseq2",
            "contrasts": [{"id": "c1", "target": "treat", "reference": "ctrl",
                           "table": "differential/c1.tsv"}],
        }), encoding="utf-8")
        return out

    def test_writes_table_figure_and_parameters(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            differential = self._differential_dir(tmp_path)
            gmt = tmp_path / "sets.gmt"
            gmt.write_text(GMT, encoding="utf-8")
            info = run_enrichment(differential, gmt, tmp_path / "enrichment", min_size=10,
                                  permutation_num=200, seed=7)
            self.assertEqual(info["n_gene_sets_in_gmt"], 2)
            self.assertEqual(info["parameters"]["seed"], 7)
            self.assertEqual(info["parameters"]["permutation_num"], 200)
            self.assertTrue(info["parameters"]["offline"])
            contrast = info["contrasts"][0]
            self.assertEqual(contrast["n_ranked_genes"], 60)
            self.assertTrue((tmp_path / "enrichment" / contrast["table"]).exists())
            self.assertTrue((tmp_path / "enrichment" / contrast["figure"]).exists())
            frame = pd.read_csv(tmp_path / "enrichment" / contrast["table"], sep="\t")
            self.assertIn("FDR q-val", frame.columns)
            self.assertIn("NES", frame.columns)

    def test_missing_gmt_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            differential = self._differential_dir(tmp_path)
            with self.assertRaises(EnrichmentError):
                run_enrichment(differential, tmp_path / "nope.gmt", tmp_path / "enrichment")


if __name__ == "__main__":
    unittest.main()
