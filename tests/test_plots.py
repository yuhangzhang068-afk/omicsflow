"""Plot tests: the Top-gene heatmap matrix (selection, ordering, scaling) and its figure."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.plots import (all_significant_heatmap, build_rnaseq_figures,
                             contrast_overlap_plot, expression_distribution_plot,
                             gsea_bubble_plot, gsea_curve_plot, ma_plot,
                             running_enrichment, sample_correlation_heatmap,
                             top_gene_matrix, top_genes_heatmap, volcano_plot)


def _results() -> pd.DataFrame:
    rows = []
    for index in range(12):
        rows.append({
            "gene_id": f"G{index}", "gene_name": f"g{index}",
            "baseMean": 100.0 + index, "log2FoldChange": [2.5, -2.0, 0.4, -0.3][index % 4],
            "lfcSE": 0.2, "stat": [5.0, -4.0, 3.0, -2.5][index % 4],
            "pvalue": 1e-4, "padj": 0.001 * (index + 1),
        })
    return pd.DataFrame(rows)


def _vst_samples_by_genes() -> pd.DataFrame:
    rng = np.random.default_rng(0)
    genes = [f"G{index}" for index in range(12)]
    samples = ["S1", "S2", "S3", "S4"]
    values = rng.normal(8.0, 1.0, size=(4, 12))
    values[2:, :2] += 3.0
    return pd.DataFrame(values, index=samples, columns=genes)


def _groups() -> pd.Series:
    return pd.Series(["ctrl", "ctrl", "treat", "treat"], index=["S1", "S2", "S3", "S4"], name="group")


def _study() -> tuple[pd.DataFrame, pd.DataFrame, pd.Series]:
    """Four genes x four samples; G4 has no padj, so it can never be ranked."""
    samples = ["S1", "S2", "S3", "S4"]
    groups = _groups()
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


class DoubleThresholdPlotsTest(unittest.TestCase):
    def test_volcano_and_ma_write_png_300dpi_and_vector_pdf(self):
        results = _results()
        with tempfile.TemporaryDirectory() as tmp:
            for plot in (volcano_plot, ma_plot):
                path = Path(tmp) / f"{plot.__name__}.png"
                written = plot(results, path, alpha=0.1, lfc_threshold=1.0, title="t vs c")
                self.assertEqual(written, str(path))
                self.assertGreater(path.stat().st_size, 1000)
                pdf = path.with_suffix(".pdf")
                self.assertTrue(pdf.is_file() and pdf.stat().st_size > 1000)
                self.assertEqual(pdf.read_bytes()[:4], b"%PDF")
            from matplotlib.image import imread
            png = imread(Path(tmp) / "volcano_plot.png")
            self.assertGreaterEqual(png.shape[1], 2000)  # 9.2 in x 320 dpi

    def test_volcano_legend_reports_the_five_classes_with_counts(self):
        results = _results()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "volcano.png"
            volcano_plot(results, path, alpha=0.1, lfc_threshold=1.0)
            # 12 genes: padj 0.001..0.012 all < 0.1; lfc alternates 2.5, -2.0, 0.4, -0.3
            self.assertTrue(path.exists())
            from omicsflow.plots import _volcano_classes
            classes = _volcano_classes(results, 0.1, 1.0)
            self.assertEqual(int(classes["up_both"].sum()), 3)
            self.assertEqual(int(classes["down_both"].sum()), 3)
            self.assertEqual(int(classes["up_padj"].sum()), 3)
            self.assertEqual(int(classes["down_padj"].sum()), 3)
            self.assertEqual(int(classes["neutral"].sum()), 0)

    def test_missing_gene_name_falls_back_to_the_gene_id(self):
        results = _results()
        results.loc[0, "gene_name"] = np.nan
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "volcano.png"
            self.assertTrue(volcano_plot(results, path).endswith(".png"))
            self.assertTrue(path.is_file())


class RnaFigureSuiteTest(unittest.TestCase):
    def test_all_significant_heatmap_includes_every_both_threshold_gene(self):
        vst = _vst_samples_by_genes().T  # genes x samples
        results = _results()
        groups = _groups()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "all_sig.png"
            written = all_significant_heatmap(vst, results, groups, path, alpha=0.1,
                                              lfc_threshold=1.0)
            self.assertEqual(written, str(path))
            self.assertTrue(path.is_file() and path.with_suffix(".pdf").is_file())
            # no gene passes both thresholds -> explicit empty-state panel, not an exception
            results["padj"] = 0.5
            empty = Path(tmp) / "empty.png"
            self.assertTrue(all_significant_heatmap(vst, results, groups, empty).endswith(".png"))
            self.assertTrue(empty.is_file())

    def test_correlation_and_expression_distribution_figures(self):
        vst = _vst_samples_by_genes()
        groups = _groups()
        with tempfile.TemporaryDirectory() as tmp:
            corr = sample_correlation_heatmap(vst, groups, Path(tmp) / "corr.png")
            expr = expression_distribution_plot(vst, groups, Path(tmp) / "expr.png")
            for written in (corr, expr):
                self.assertTrue(Path(written).is_file())
                self.assertTrue(Path(written).with_suffix(".pdf").is_file())

    def test_running_enrichment_score_matches_hand_computed_peak(self):
        ranking = pd.Series([5.0, 4.0, 3.0, 2.0, 1.0], index=list("ABCDE"))
        curve = running_enrichment(ranking, {"A", "B"})
        self.assertEqual(curve["n_hits"], 2)
        self.assertEqual(curve["n_ranked"], 5)
        self.assertAlmostEqual(curve["es"], 1.0, places=6)  # both hits at the top -> ES = 1
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "curve.png"
            result = gsea_curve_plot(ranking, {"A", "B"}, path, term="SET_A", nes=1.5, fdr=0.01)
            self.assertIsNotNone(result)
            self.assertTrue(path.is_file() and path.with_suffix(".pdf").is_file())
            self.assertIsNone(gsea_curve_plot(ranking, {"ZZZ"}, Path(tmp) / "none.png"))

    def test_gsea_bubble_plot(self):
        frame = pd.DataFrame({
            "Term": ["HALLMARK_A", "HALLMARK_B", "HALLMARK_C"],
            "NES": [2.0, -1.8, 0.5],
            "FDR q-val": [0.001, 0.05, 0.4],
        })
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bubble.png"
            self.assertEqual(gsea_bubble_plot(frame, path, fdr_threshold=0.25), str(path))
            self.assertTrue(path.is_file() and path.with_suffix(".pdf").is_file())

    def test_overlap_plot_venn_and_upset(self):
        with tempfile.TemporaryDirectory() as tmp:
            two = contrast_overlap_plot({"c1": {"a", "b", "c"}, "c2": {"b", "c", "d"}},
                                        Path(tmp) / "venn2.png")
            three = contrast_overlap_plot({"c1": {"a", "b"}, "c2": {"b", "c"}, "c3": {"a", "c", "d"}},
                                          Path(tmp) / "venn3.png")
            four = contrast_overlap_plot({"c1": {"a", "b"}, "c2": {"b", "c"}, "c3": {"a", "c", "d"},
                                          "c4": {"d"}}, Path(tmp) / "upset.png")
            for written in (two, three, four):
                self.assertTrue(Path(written).is_file())
                self.assertTrue(Path(written).with_suffix(".pdf").is_file())
            self.assertIsNone(contrast_overlap_plot({"c1": {"a"}}, Path(tmp) / "none.png"))

    def test_suite_reads_gene_by_sample_vst_and_writes_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            diff = tmp_path / "work" / "differential"
            (diff / "differential").mkdir(parents=True)
            (tmp_path / "work" / "inputs").mkdir(parents=True)
            vst = _vst_samples_by_genes()
            # vst_counts.tsv is written genes x samples, exactly like the engine does
            vst.T.to_csv(diff / "vst_counts.tsv", sep="\t", index_label="gene_id")
            results = _results()
            results.to_csv(diff / "differential" / "c1.tsv", sep="\t", index=False)
            (diff / "engine.json").write_text(json.dumps({
                "engine": "pydeseq2", "alpha": 0.1, "lfc_threshold": 1.0,
                "contrasts": [{"id": "c1", "target": "treat", "reference": "ctrl",
                               "variable": "group", "table": "differential/c1.tsv"}],
            }), encoding="utf-8")
            (tmp_path / "work" / "inputs" / "observations.tsv").write_text(
                "sample\tgroup\nS1\tctrl\nS2\tctrl\nS3\ttreat\nS4\ttreat\n", encoding="utf-8")
            enrichment = tmp_path / "work" / "enrichment"
            (enrichment / "enrichment").mkdir(parents=True)
            (enrichment / "enrichment.json").write_text(json.dumps({
                "parameters": {"fdr_threshold": 0.25, "metric": "stat",
                               "permutation_num": 100, "seed": 1},
                "contrasts": [{"id": "c1"}],
            }), encoding="utf-8")
            pd.DataFrame({
                "Name": ["prerank", "prerank"],
                "Term": ["SET_A", "SET_B"],
                "ES": [0.7, -0.6], "NES": [2.1, -1.8],
                "NOM p-val": [0.0, 0.0], "FDR q-val": [0.01, 0.1],
                "FWER p-val": [0.01, 0.2], "Tag %": ["3/3", "1/3"],
                "Gene %": ["20%", "10%"], "Lead_genes": ["g1;g2;g3", "g4"],
            }).to_csv(enrichment / "enrichment" / "c1_gsea.tsv", sep="\t", index=False)
            gmt = tmp_path / "sets.gmt"
            gmt.write_text("SET_A\thttp://example.org/a\tg0\tg1\tg2\n"
                           "SET_B\thttp://example.org/b\tg4\tg5\n", encoding="utf-8")
            out_dir = enrichment / "plots"
            manifest = build_rnaseq_figures(diff, out_dir, gmt=gmt, enrichment_dir=enrichment)
            ids = {item["id"] for item in manifest}
            self.assertTrue({"pca", "sample_distance", "sample_correlation",
                             "expression_distribution", "c1_volcano", "c1_ma",
                             "c1_top_genes_heatmap", "c1_all_significant_heatmap",
                             "c1_gsea_bubble", "c1_gsea_curve_01"} <= ids)
            self.assertEqual(len(manifest), 12)
            for item in manifest:
                self.assertEqual({"id", "file_png", "file_pdf", "title", "caption_zh",
                                  "how_to_read_zh", "n", "test"}, set(item))
                self.assertTrue((out_dir / item["file_png"]).is_file())
                self.assertTrue((out_dir / item["file_pdf"]).is_file())
            # the sample-level figures must report 4 samples, never 12 genes
            by_id = {item["id"]: item for item in manifest}
            self.assertEqual(by_id["sample_correlation"]["n"], 4)
            self.assertEqual(by_id["expression_distribution"]["n"], 4)
            self.assertEqual(by_id["c1_all_significant_heatmap"]["n"], 6)
            saved = json.loads((out_dir / "figures_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(len(saved), len(manifest))


if __name__ == "__main__":
    unittest.main()
