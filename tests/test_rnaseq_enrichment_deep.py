"""Known-truth and R-reference tests for the deep RNA-seq enrichment module."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from omicsflow.rnaseq_enrichment_deep import _bh_adjust, run_enrichment_deep

REPO_ROOT = Path(__file__).resolve().parents[1]
REF_SCRIPT = REPO_ROOT / "scripts" / "references" / "rnaseq_enrichment_ref.R"


def _write_gmt(sets: dict[str, list[str]], path: Path) -> None:
    lines = [name + "\thttp://example.invalid/" + name + "\t" + "\t".join(genes)
             for name, genes in sets.items()]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _synthetic(root: Path) -> dict:
    """300 genes x 12 samples (6 vs 6); 15 planted genes up in Treated with strong co-expression."""
    rng = np.random.default_rng(42)
    n_genes, n_samples = 300, 12
    samples = [f"S{i + 1}" for i in range(n_samples)]
    genes = [f"G{i:03d}" for i in range(n_genes)]
    base = rng.normal(8.0, 1.0, size=n_genes)
    log_expr = base[:, None] + rng.normal(0, 0.25, size=(n_genes, n_samples))
    log_expr[:15, 6:] += 1.8  # planted gene set: 15 genes up-regulated in Treated
    counts = np.maximum(np.round(np.exp2(log_expr)), 1)
    groups = np.array(["Control"] * 6 + ["Treated"] * 6)
    lfc = log_expr[:, 6:].mean(axis=1) - log_expr[:, :6].mean(axis=1)
    tstat, pval = stats.ttest_ind(log_expr[:, 6:], log_expr[:, :6], axis=1, equal_var=False)
    padj = _bh_adjust(pval)
    differential = pd.DataFrame({
        "gene_id": [f"ID{i:03d}" for i in range(n_genes)],
        "gene_name": genes,
        "baseMean": counts.mean(axis=1),
        "log2FoldChange": lfc,
        "lfcSE": 0.2,
        "stat": tstat,
        "pvalue": pval,
        "padj": padj,
    })
    hallmark_sets = {
        "SET_PLANTED": genes[:15],
        "SET_NULL1": genes[30:50],
        "SET_NULL2": genes[60:85],
        "SET_NULL3": genes[100:130],
    }
    go_cc_sets = {
        "GOCC_MEMBRANE": genes[:20] + genes[150:170],
        "GOCC_NUCLEUS": genes[40:70],
        "GOCC_CYTOPLASM": genes[15:35] + genes[77:99],
    }
    hallmark = root / "hallmark.gmt"
    go_cc = root / "go_cc.gmt"
    _write_gmt(hallmark_sets, hallmark)
    _write_gmt(go_cc_sets, go_cc)
    differential.to_csv(root / "differential.tsv", sep="\t", index=False)
    contrast = {"id": "c1", "reference": "Control", "target": "Treated", "variable": "treatment"}
    ctx = {
        "differential": {"c1": differential},
        "contrasts": [contrast],
        "organism": "mouse",
        "alpha": 0.05,
        "lfc_threshold": 1.0,
        "seed": 123,
        "reproducible": True,
        "gene_sets": {"hallmark": hallmark, "go:cc": go_cc, "go:bp": root / "missing.gmt"},
        "out_dir": root / "pkg",
        "groups": pd.Series(groups, index=samples),
        "samplesheet": pd.DataFrame({"sample": samples, "treatment": groups}),
        "vst": pd.DataFrame(log_expr, index=differential["gene_id"], columns=samples),
    }
    return {"ctx": ctx, "differential": differential, "hallmark": hallmark, "root": root}


class DeepEnrichmentSharedRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp_path = Path(cls._tmp.name)
        data = _synthetic(cls.tmp_path)
        cls.data = data
        ctx = dict(data["ctx"])
        ctx["out_dir"] = cls.tmp_path / "pkg"
        ctx["top_n"] = 2
        cls.pkg = ctx["out_dir"]
        cls.result = run_enrichment_deep(cls.pkg, ctx)
        cls.manifest_path = cls.pkg / "5.Enrichment" / "deep" / "enrichment_deep_manifest.json"

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def _table_by_id(self, table_id: str) -> dict:
        return next(t for t in self.result["tables"] if t["id"] == table_id)

    def test_manifest_and_records_are_complete(self):
        self.assertEqual(self.result["family"], "enrichment")
        self.assertTrue(self.manifest_path.is_file())
        manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["family"], "enrichment")
        self.assertEqual(len(manifest["figures"]), len(self.result["figures"]))
        self.assertEqual(len(manifest["tables"]), len(self.result["tables"]))
        self.assertGreater(len(self.result["figures"]), 10)
        self.assertGreater(len(self.result["tables"]), 10)
        figure_ids = [f["id"] for f in self.result["figures"]]
        table_ids = [t["id"] for t in self.result["tables"]]
        self.assertEqual(len(figure_ids), len(set(figure_ids)))
        self.assertEqual(len(table_ids), len(set(table_ids)))
        for fig in self.result["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params", "tables"):
                self.assertIn(key, fig)
            self.assertTrue(fig["caption"].strip())
            self.assertTrue(fig["how_to"].strip())
            self.assertRegex(fig["caption"], r"\d", f"caption should contain numeric results: {fig['id']}")
            self.assertFalse(Path(fig["png"]).is_absolute())
            self.assertFalse(Path(fig["pdf"]).is_absolute())
            png = self.pkg / fig["png"]
            pdf = self.pkg / fig["pdf"]
            self.assertTrue(png.is_file(), fig["png"])
            self.assertTrue(pdf.is_file(), fig["pdf"])
            self.assertEqual(png.stem, pdf.stem)
            self.assertGreater(png.stat().st_size, 1000)
            self.assertGreater(pdf.stat().st_size, 500)
            for table_id in fig["tables"]:
                self.assertIn(table_id, table_ids)
        for table in self.result["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, table)
            self.assertFalse(Path(table["path"]).is_absolute())
            path = self.pkg / table["path"]
            self.assertTrue(path.is_file(), table["path"])
            self.assertGreaterEqual(table["rows"], 0)
            self.assertIsInstance(table["columns"], list)
            self.assertIn("n=", table["caption"])

    def test_ora_recovers_planted_gene_set(self):
        up = pd.read_csv(self.pkg / "5.Enrichment" / "tables" / "ora" / "hallmark" / "c1_ORA_up.tsv",
                         sep="\t")
        self.assertFalse(up.empty)
        top = up.iloc[0]
        self.assertEqual(top["term"], "SET_PLANTED")
        self.assertEqual(int(top["overlap_count"]), 15)
        self.assertEqual(int(top["query_size"]), 15)
        self.assertEqual(int(top["set_size"]), 15)
        self.assertEqual(int(top["universe_size"]), 90)
        self.assertLess(float(top["padj"]), 1e-10)
        # expected hypergeometric upper tail, checked independently
        expected_p = stats.hypergeom.sf(14, 90, 15, 15)
        self.assertAlmostEqual(float(top["pvalue"]), float(expected_p), places=10)
        down = pd.read_csv(self.pkg / "5.Enrichment" / "tables" / "ora" / "hallmark" / "c1_ORA_down.tsv",
                           sep="\t")
        self.assertTrue(down.empty or int(down["overlap_count"].max()) == 0)

    def test_gsea_recovers_planted_gene_set_and_curves(self):
        gsea = pd.read_csv(self.pkg / "5.Enrichment" / "tables" / "gsea" / "hallmark" / "c1_GSEA.tsv",
                           sep="\t")
        self.assertEqual(len(gsea), 4)
        row = gsea[gsea["term"] == "SET_PLANTED"].iloc[0]
        self.assertGreater(float(row["es"]), 0.9)
        self.assertGreater(float(row["nes"]), 1.0)
        self.assertLess(float(row["padj"]), 0.05)
        self.assertEqual(int(row["set_size"]), 15)
        self.assertEqual(int(row["leading_edge_n"]), 15)
        self.assertEqual(gsea.iloc[0]["term"], "SET_PLANTED")
        edge_path = (self.pkg / "5.Enrichment" / "deep" / "hallmark" / "c1" / "leading_edge"
                     / "SET_PLANTED.tsv")
        self.assertTrue(edge_path.is_file())
        edge = pd.read_csv(edge_path, sep="\t")
        self.assertEqual(list(edge.columns), ["gene", "stat", "rank", "in_set", "leading_edge"])
        self.assertEqual(len(edge), 15)
        self.assertTrue((edge["in_set"] == 1).all())
        self.assertEqual(int(edge["leading_edge"].sum()), 15)
        self.assertEqual(sorted(edge["gene"]), [f"G{i:03d}" for i in range(15)])
        for stem in ("gsea_bubble.png", "gsea_bar.png", "gsea_ridge.png", "gsea_core_heatmap.png",
                     "pathway_gene_heatmap.png", "ora_bubble.png", "ora_bar.png"):
            self.assertTrue((self.pkg / "5.Enrichment" / "deep" / "hallmark" / "c1" / stem).is_file(), stem)
        curves = list((self.pkg / "5.Enrichment" / "deep" / "hallmark" / "c1" / "curves").glob("*.png"))
        self.assertEqual(len(curves), 2)  # top_n=2
        self.assertIn("missing", json.dumps(self.result["summary"]["skipped_collections"]))

    def test_go_classification_and_ppi_outputs(self):
        counts = pd.read_csv(self.pkg / "0.SupFile" / "GOclassification" / "go_classification_counts.tsv",
                             sep="\t")
        self.assertEqual(set(counts["ontology"]), {"GO CC"})
        cyto = counts[counts["term"] == "GOCC_CYTOPLASM"].iloc[0]
        self.assertEqual(int(cyto["n_genes"]), 42)
        self.assertEqual(int(counts["n_genes"].max()), 42)
        self.assertTrue((self.pkg / "0.SupFile" / "GOclassification" / "go_classification_GO_CC.png").is_file())
        self.assertTrue((self.pkg / "0.SupFile" / "GOclassification" / "go_classification_GO_CC.pdf").is_file())
        ppi_dir = self.pkg / "5.Enrichment" / "4.PPI"
        for name in ("c1_nodes_all.tsv", "c1_nodes_up.tsv", "c1_nodes_down.tsv",
                     "c1_edges_all.tsv", "c1_edges_up.tsv", "c1_edges_down.tsv"):
            self.assertTrue((ppi_dir / name).is_file(), name)
        nodes_all = pd.read_csv(ppi_dir / "c1_nodes_all.tsv", sep="\t")
        edges_all = pd.read_csv(ppi_dir / "c1_edges_all.tsv", sep="\t")
        self.assertEqual(len(nodes_all), 15)
        self.assertGreater(len(edges_all), 0)
        self.assertTrue({"gene", "degree", "weighted_degree"}.issubset(nodes_all.columns))
        self.assertTrue({"gene_a", "gene_b", "score", "evidence", "source"}.issubset(edges_all.columns))
        self.assertTrue("fallback" in " ".join(edges_all["source"].astype(str).unique()).lower()
                        or "STRING" in " ".join(edges_all["source"].astype(str).unique()))
        self.assertEqual(int(self.result["summary"]["n_ppi_tables"]), 6)

    def test_r_reference_agreement(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not available; independent R reference skipped")
        ref_dir = self.tmp_path / "r_ref"
        proc = subprocess.run(
            [rscript, str(REF_SCRIPT), "--differential", str(self.tmp_path / "differential.tsv"),
             "--gmt", str(self.data["hallmark"]), "--out", str(ref_dir),
             "--alpha", "0.05", "--lfc", "1", "--min-size", "10", "--max-size", "500", "--seed", "123"],
            capture_output=True, text=True, timeout=120,
        )
        if proc.returncode != 0:
            self.skipTest(f"R reference packages unavailable/failed: {proc.stderr[-500:]}")
        ref_ora = pd.read_csv(ref_dir / "ora_up.tsv", sep="\t")
        py_ora = pd.read_csv(self.pkg / "5.Enrichment" / "tables" / "ora" / "hallmark" / "c1_ORA_up.tsv",
                            sep="\t")
        merged = py_ora.merge(ref_ora, on="term", suffixes=("_py", "_r"))
        self.assertTrue((merged["term"] == "SET_PLANTED").any())
        for _, row in merged.iterrows():
            self.assertAlmostEqual(float(row["pvalue_py"]), float(row["pvalue_r"]), places=9)
            self.assertAlmostEqual(float(row["padj_py"]), float(row["padj_r"]), places=9)
            self.assertEqual(int(row["overlap_count_py"]), int(row["overlap_count_r"]))
            self.assertEqual(int(row["set_size_py"]), int(row["set_size_r"]))
            self.assertEqual(int(row["universe_size_py"]), int(row["universe_size_r"]))
        ref_gsea = pd.read_csv(ref_dir / "gsea.tsv", sep="\t")
        py_gsea = pd.read_csv(self.pkg / "5.Enrichment" / "tables" / "gsea" / "hallmark" / "c1_GSEA.tsv",
                             sep="\t")
        m = py_gsea.merge(ref_gsea, on="term", suffixes=("_py", "_r"))
        self.assertEqual(len(m), 4)
        for _, row in m.iterrows():
            self.assertAlmostEqual(float(row["es_py"]), float(row["es_r"]), places=5)
            self.assertEqual(np.sign(float(row["nes_py"])), np.sign(float(row["nes_r"])))
        spearman = stats.spearmanr(m["nes_py"], m["nes_r"]).statistic
        self.assertGreater(float(spearman), 0.8)
        planted_py = py_gsea[py_gsea["term"] == "SET_PLANTED"].iloc[0]
        planted_r = ref_gsea[ref_gsea["term"] == "SET_PLANTED"].iloc[0]
        self.assertLess(float(planted_py["padj"]), 0.05)
        self.assertLess(float(planted_r["padj"]), 0.05)
        self.assertEqual(ref_gsea.iloc[0]["term"], "SET_PLANTED")


class DeepEnrichmentReproducibility(unittest.TestCase):
    def _hash(self, path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    def test_repeated_runs_are_byte_identical(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = _synthetic(root)
            outputs = []
            for index in (1, 2):
                pkg = root / f"pkg{index}"
                ctx = dict(data["ctx"])
                ctx["gene_sets"] = {"hallmark": data["hallmark"]}
                ctx["out_dir"] = pkg
                ctx["top_n"] = 1
                result = run_enrichment_deep(pkg, ctx)
                outputs.append((pkg, result))
            pkg1, res1 = outputs[0]
            pkg2, res2 = outputs[1]
            self.assertEqual([f["id"] for f in res1["figures"]], [f["id"] for f in res2["figures"]])
            self.assertEqual([t["id"] for t in res1["tables"]], [t["id"] for t in res2["tables"]])
            rels = [
                "5.Enrichment/tables/ora/hallmark/c1_ORA_up.tsv",
                "5.Enrichment/tables/gsea/hallmark/c1_GSEA.tsv",
                "5.Enrichment/deep/hallmark/c1/leading_edge/SET_PLANTED.tsv",
                "5.Enrichment/deep/hallmark/c1/ora_bubble.png",
                "5.Enrichment/deep/hallmark/c1/ora_bubble.pdf",
                "5.Enrichment/deep/hallmark/c1/gsea_ridge.png",
                "5.Enrichment/deep/hallmark/c1/gsea_core_heatmap.png",
                "5.Enrichment/deep/enrichment_deep_manifest.json",
            ]
            for rel in rels:
                first, second = pkg1 / rel, pkg2 / rel
                self.assertTrue(first.is_file(), rel)
                self.assertTrue(second.is_file(), rel)
                self.assertEqual(self._hash(first), self._hash(second), f"not byte-identical: {rel}")
            curve1 = sorted((pkg1 / "5.Enrichment/deep/hallmark/c1/curves").glob("*.png"))
            curve2 = sorted((pkg2 / "5.Enrichment/deep/hallmark/c1/curves").glob("*.png"))
            self.assertEqual([p.name for p in curve1], [p.name for p in curve2])
            for a, b in zip(curve1, curve2):
                self.assertEqual(self._hash(a), self._hash(b), f"curve not identical: {a.name}")


class DeepEnrichmentMultiContrast(unittest.TestCase):
    def test_multi_contrast_cross_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = _synthetic(root)
            base_diff = data["differential"]
            flipped = base_diff.copy()
            flipped["stat"] = -flipped["stat"]
            flipped["log2FoldChange"] = -flipped["log2FoldChange"]
            ctx = dict(data["ctx"])
            ctx["differential"] = {"c1": base_diff, "c2": flipped}
            ctx["contrasts"] = [
                {"id": "c1", "reference": "Control", "target": "Treated", "variable": "treatment"},
                {"id": "c2", "reference": "Treated", "target": "Control", "variable": "treatment"},
            ]
            ctx["gene_sets"] = {"hallmark": data["hallmark"]}
            ctx["out_dir"] = root / "pkg_multi"
            ctx["top_n"] = 1
            result = run_enrichment_deep(root / "pkg_multi", ctx)
            ids = [f["id"] for f in result["figures"]]
            self.assertIn("cross:multi:de_venn_upset", ids)
            self.assertIn("cross:multi:shared_pathway_heatmap", ids)
            self.assertIn("cross:multi:de_contrast_overlap", [t["id"] for t in result["tables"]])
            self.assertIn("cross:multi:shared_pathways", [t["id"] for t in result["tables"]])
            venn = root / "pkg_multi" / "5.Enrichment" / "deep" / "cross_contrast" / "de_contrast_overlap.png"
            shared = (root / "pkg_multi" / "5.Enrichment" / "deep" / "cross_contrast"
                      / "shared_pathway_heatmap.png")
            self.assertTrue(venn.is_file())
            self.assertTrue(shared.is_file())
            self.assertEqual(result["summary"]["n_contrasts"], 2)
            for fig in result["figures"]:
                self.assertTrue((root / "pkg_multi" / fig["png"]).is_file(), fig["id"])


if __name__ == "__main__":
    unittest.main()
