"""Enrichment tests: ranking construction, bundled gene sets and a small prerank run."""

import argparse
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from omicsflow.enrichment import (EnrichmentError, build_ranking, bundled_gene_set, cmd_enrichment,
                                  identify_gene_set, run_enrichment)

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


def _differential_dir(tmp: Path) -> Path:
    """A one-contrast engine output whose gene names are g1..g60 (no real symbols)."""
    out = tmp / "differential"
    (out / "differential").mkdir(parents=True)
    _table().to_csv(out / "differential" / "c1.tsv", sep="\t", index=False)
    (out / "engine.json").write_text(json.dumps({
        "engine": "pydeseq2",
        "contrasts": [{"id": "c1", "target": "treat", "reference": "ctrl",
                       "table": "differential/c1.tsv"}],
    }), encoding="utf-8")
    return out


class RunEnrichmentTest(unittest.TestCase):
    def _differential_dir(self, tmp: Path) -> Path:
        return _differential_dir(tmp)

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


class BundledGeneSetTest(unittest.TestCase):
    def test_human_hallmark_is_bundled(self):
        path = bundled_gene_set("human")
        self.assertTrue(path.is_file())
        names = [line.split("\t", 1)[0] for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        self.assertEqual(len(names), 50)
        self.assertTrue(all(name.startswith("HALLMARK_") for name in names))

    def test_mouse_hallmark_is_bundled(self):
        self.assertTrue(bundled_gene_set("mouse").is_file())

    def test_unknown_organism_is_rejected(self):
        with self.assertRaises(EnrichmentError):
            bundled_gene_set("rat")

    def test_identify_by_content_not_by_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            renamed = Path(tmp) / "renamed.gmt"
            renamed.write_bytes(bundled_gene_set("mouse").read_bytes())
            organism, label = identify_gene_set(renamed)
            self.assertEqual(organism, "mouse")
            self.assertIn("小鼠 Hallmark", label)
            custom = Path(tmp) / "custom.gmt"
            custom.write_text(GMT, encoding="utf-8")
            self.assertEqual(identify_gene_set(custom), (None, None))


class OrganismOptionTest(unittest.TestCase):
    def _human_differential_dir(self, tmp: Path) -> Path:
        """A ranking whose gene names are real human symbols (first Hallmark set + fillers)."""
        genes = bundled_gene_set("human").read_text(encoding="utf-8").splitlines()[0].split("\t")[2:]
        rows = [{
            "gene_id": f"ENSG{index:06d}", "gene_name": name, "baseMean": 100.0,
            "log2FoldChange": 1.0, "lfcSE": 0.3, "stat": 8.0 - index * 0.02,
            "pvalue": 0.001, "padj": 0.01,
        } for index, name in enumerate(list(genes) + [f"ZZZ{i}" for i in range(400)])]
        out = tmp / "differential"
        (out / "differential").mkdir(parents=True)
        pd.DataFrame(rows).to_csv(out / "differential" / "c1.tsv", sep="\t", index=False)
        (out / "engine.json").write_text(json.dumps({
            "engine": "pydeseq2",
            "contrasts": [{"id": "c1", "target": "treat", "reference": "ctrl",
                           "table": "differential/c1.tsv"}],
        }), encoding="utf-8")
        return out

    def test_human_organism_is_recorded(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            info = run_enrichment(self._human_differential_dir(tmp_path), bundled_gene_set("human"),
                                  tmp_path / "enrichment", permutation_num=10, seed=7, organism="human")
            self.assertEqual(info["organism"], "human")
            self.assertIn("人源 Hallmark", info["gene_set_label"])
            self.assertGreater(info["contrasts"][0]["n_gene_sets_tested"], 0)

    def test_custom_gmt_declares_no_organism(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            gmt = tmp_path / "sets.gmt"
            gmt.write_text(GMT, encoding="utf-8")
            info = run_enrichment(_differential_dir(tmp_path), gmt, tmp_path / "enrichment",
                                  permutation_num=10, seed=7)
            self.assertIsNone(info["organism"])
            self.assertIsNone(info["gene_set_label"])

    def test_wrong_organism_explains_the_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            with self.assertRaises(EnrichmentError) as ctx:
                run_enrichment(_differential_dir(tmp_path), bundled_gene_set("human"),
                               tmp_path / "enrichment", permutation_num=10, organism="human")
            self.assertIn("物种不匹配", str(ctx.exception))

    def test_gmt_and_organism_are_mutually_exclusive(self):
        args = argparse.Namespace(differential="d", gmt="x.gmt", organism="human", out="o")
        with self.assertRaises(EnrichmentError):
            cmd_enrichment(args)

    def test_one_of_gmt_or_organism_is_required(self):
        args = argparse.Namespace(differential="d", gmt=None, organism=None, out="o")
        with self.assertRaises(EnrichmentError):
            cmd_enrichment(args)


if __name__ == "__main__":
    unittest.main()
