"""Delivery layer tests: numbered directories, readmes with hashes, static tree, rnaseq mapping."""

import json
import tempfile
import unittest
from pathlib import Path

from omicsflow.deliver import (
    LEVEL_NAMES,
    DeliveryError,
    deliver,
    format_tree,
    map_rnaseq,
    refresh,
    sha256_file,
)

FIXTURES = Path(__file__).resolve().parent / "fixtures"
DAY1_PIPELINE_OUT = FIXTURES / "rnaseq_day1" / "pipeline_out"


def _fake_engine_dir(tmp: Path) -> Path:
    out = tmp / "engine"
    (out / "differential").mkdir(parents=True, exist_ok=True)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    (out / "differential" / "c1.tsv").write_text(
        "gene_id\tgene_name\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\n"
        "G1\tgene1\t100.0\t2.0\t0.3\t6.0\t0.001\t0.01\n", encoding="utf-8")
    (out / "plots" / "pca.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"0" * 64)
    (out / "normalised_counts.tsv").write_text("gene_id\tS1\nG1\t10\n", encoding="utf-8")
    (out / "vst_counts.tsv").write_text("gene_id\tS1\nG1\t3.2\n", encoding="utf-8")
    (out / "engine.json").write_text(json.dumps({
        "engine": "pydeseq2", "engine_version": "0.7.0", "python": "3.13.9", "alpha": 0.1,
        "counts_rounded": True, "non_integer_cells": 790, "n_genes": 2, "n_samples": 2,
        "inputs": {"counts": "counts.tsv", "observations": "observations.tsv", "contrasts": "contrasts.yaml"},
        "figures": {"pca": "plots/pca.png"},
        "contrasts": [{"id": "c1", "target": "treat", "reference": "ctrl", "design": "~ group",
                       "n_significant": 1, "n_up": 1, "n_down": 0, "n_tested": 2,
                       "table": "differential/c1.tsv"}],
    }), encoding="utf-8")
    return out


def _fake_enrichment_dir(tmp: Path) -> Path:
    out = tmp / "enrichment"
    (out / "enrichment").mkdir(parents=True, exist_ok=True)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    (out / "enrichment" / "c1_gsea.tsv").write_text("Term\tNES\tFDR q-val\nSET_A\t1.2\t0.1\n", encoding="utf-8")
    (out / "plots" / "c1_enrichment.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"1" * 64)
    (out / "enrichment.json").write_text(json.dumps({
        "method": "gseapy.prerank", "gseapy_version": "1.3.2", "gmt": "sets.gmt",
        "n_gene_sets_in_gmt": 50,
        "parameters": {"metric": "stat", "min_size": 10, "seed": 123, "offline": True},
        "contrasts": [{"id": "c1", "n_ranked_genes": 60, "n_gene_sets_tested": 3, "n_significant": 1,
                       "fdr_threshold": 0.25, "table": "enrichment/c1_gsea.tsv",
                       "figure": "plots/c1_enrichment.png",
                       "top_terms": [{"term": "SET_A", "nes": 1.2, "fdr": 0.1}]}],
    }), encoding="utf-8")
    return out


class DeliverEngineOutputTest(unittest.TestCase):
    def test_builds_all_seven_levels(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            meta = deliver(package, differential=_fake_engine_dir(tmp_path),
                           enrichment=_fake_enrichment_dir(tmp_path), project="unit-test")
            for level in LEVEL_NAMES:
                self.assertTrue((package / level).is_dir(), level)
                self.assertTrue((package / level / "readme.txt").is_file(), level)
            self.assertTrue((package / "delivery.json").is_file())
            self.assertTrue((package / "result_tree.html").is_file())
            self.assertEqual(meta["files"]["4.Differential"], 5)  # 1 table + 1 plot + 3 top-level files
            self.assertEqual(meta["files"]["5.Enrichment"], 3)
            self.assertEqual(meta["files"]["1.QC"], 0)
            self.assertEqual(meta["project"], "unit-test")
            self.assertIn("4.Differential", format_tree(package))

    def test_readme_lists_files_with_size_and_sha256(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            deliver(package, differential=_fake_engine_dir(tmp_path))
            readme = (package / "4.Differential" / "readme.txt").read_text(encoding="utf-8")
            table = package / "4.Differential" / "differential" / "c1.tsv"
            self.assertIn(sha256_file(table), readme)
            self.assertIn(f"{table.stat().st_size} B", readme)
            self.assertIn("alpha = 0.1", readme)
            self.assertIn("标准列", readme)

    def test_tree_is_one_offline_browser(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            deliver(package, differential=_fake_engine_dir(tmp_path))
            tree = (package / "result_tree.html").read_text(encoding="utf-8")
            readme = (package / "00.ReadMe.html").read_text(encoding="utf-8")
            # static, self-contained: no external script/link/CDN/URL
            self.assertNotIn("<script src", tree)
            self.assertNotIn("<link ", tree)
            self.assertNotIn("http://", tree)
            self.assertNotIn("https://", tree)
            # inventory snapshots the real files on disk
            self.assertIn("4.Differential/differential/c1.tsv", tree)
            self.assertIn("4.Differential/plots/pca.png", tree)
            # both entry points carry the same offline browser
            self.assertEqual(tree, readme)
            # inline inventory JSON present
            self.assertIn('id="inventory"', tree)

    def test_browser_excludes_itself_and_lists_real_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            deliver(package, differential=_fake_engine_dir(tmp_path))
            tree = (package / "result_tree.html").read_text(encoding="utf-8")
            for self_file in ("00.ReadMe.html", "result_tree.html", "MD5.txt", "delivery.json"):
                self.assertNotIn(f'"{self_file}"', tree)
            self.assertIn("c1.tsv", tree)

    def test_browser_embeds_figures_and_resolves_png_alias(self):
        import json as _json
        import re as _re
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp) / "pkg"
            (package / "figures").mkdir(parents=True)
            (package / "figures" / "f1.png").write_bytes(b"\x89PNG\r\n")
            figs = [{"id": "f1", "file_png": "figures/f1.png", "title_zh": "图一",
                     "title_en": "Fig 1", "caption_zh": "c", "caption_en": "c",
                     "how_to_read_zh": "h", "how_to_read_en": "h"}]
            from omicsflow.deliver import render_delivery_browser
            render_delivery_browser(package, title="t", figures=figs)
            tree = (package / "result_tree.html").read_text(encoding="utf-8")
            inv = _json.loads(_re.search(r'id="inventory"[^>]*>(.*?)</script>', tree, _re.S).group(1))
            self.assertEqual(inv["figures"][0]["path"], "figures/f1.png")
            self.assertEqual(inv["stats"]["figures"], 1)
            self.assertIn("figures/f1.png", tree)
            self.assertNotIn("http://", tree)
            self.assertNotIn("https://", tree)
            self.assertNotIn("<script src", tree)

    def test_inputs_land_in_supfile(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            inputs = tmp_path / "inputs"
            inputs.mkdir()
            for name in ("design.yaml", "observations.tsv", "contrasts.yaml"):
                (inputs / name).write_text("x\n", encoding="utf-8")
            package = tmp_path / "package"
            deliver(package, inputs=inputs)
            self.assertEqual(meta_files(package, "0.SupFile"), 3)
            self.assertTrue((package / "0.SupFile" / "inputs" / "design.yaml").is_file())

    def test_refuses_a_foreign_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            foreign = tmp_path / "not-a-package"
            foreign.mkdir()
            (foreign / "important.txt").write_text("do not touch\n", encoding="utf-8")
            with self.assertRaises(DeliveryError):
                deliver(foreign, differential=_fake_engine_dir(tmp_path))
            self.assertTrue((foreign / "important.txt").is_file())

    def test_rebuild_over_its_own_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            deliver(package, differential=_fake_engine_dir(tmp_path))
            stale = package / "4.Differential" / "differential" / "stale.tsv"
            stale.write_text("old\n", encoding="utf-8")
            meta = deliver(package, differential=_fake_engine_dir(tmp_path))
            self.assertFalse(stale.exists())
            self.assertEqual(meta["files"]["4.Differential"], 5)

    def test_refresh_picks_up_a_new_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            deliver(package, differential=_fake_engine_dir(tmp_path))
            (package / "6.Report" / "report.html").write_text("<html></html>\n", encoding="utf-8")
            meta = refresh(package)
            self.assertEqual(meta["files"]["6.Report"], 1)
            self.assertIn("report.html", (package / "result_tree.html").read_text(encoding="utf-8"))


class RnaseqMappingTest(unittest.TestCase):
    def test_fixture_maps_to_qc_mapping_quant(self):
        mapped, unmapped = map_rnaseq(DAY1_PIPELINE_OUT)
        levels = {level for _, level in mapped}
        self.assertEqual(levels, {"0.SupFile", "1.QC", "2.Mapping", "3.Quant"})
        self.assertEqual(unmapped, ["extra_tool/WT_REP1.something.txt"])

    def test_package_from_the_fixture(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp) / "package"
            meta = deliver(package, rnaseq=DAY1_PIPELINE_OUT, project="day1")
            self.assertEqual(meta["files"]["1.QC"], 10)      # fastqc 4 + trimgalore 1 + fq_lint 1 + bbsplit 1 + multiqc 3
            self.assertEqual(meta["files"]["2.Mapping"], 5)   # bam, bai, rseqc, qualimap x2
            self.assertEqual(meta["files"]["3.Quant"], 9)       # star_salmon 5 + salmon 4
            self.assertEqual(meta["files"]["4.Differential"], 0)
            self.assertTrue((package / "0.SupFile" / "unmapped" / "extra_tool" / "WT_REP1.something.txt").is_file())
            self.assertEqual(meta["rnaseq"]["unmapped_files"], ["extra_tool/WT_REP1.something.txt"])
            readme = (package / "3.Quant" / "readme.txt").read_text(encoding="utf-8")
            self.assertIn("nf-core/rnaseq 3.28.0", readme)


def meta_files(package: Path, level: str) -> int:
    return json.loads((package / "delivery.json").read_text(encoding="utf-8"))["files"][level]


if __name__ == "__main__":
    unittest.main()
