"""Gene set registry tests (OP 2.4): GO/Hallmark offline files, versions, checksums, KEGG licence."""

from __future__ import annotations

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from omicsflow import cli
from omicsflow.enrichment import identify_gene_set
from omicsflow.genesets import (
    GENESETS_SCHEMA,
    GenesetError,
    describe_gene_set,
    fetch_gene_set,
    list_gene_sets,
    load_registry,
    resolve_gene_set,
)
from omicsflow.project import EnrichmentSpec, Project, init_project, run_project
from omicsflow.validation import validate_project

ROOT = Path(__file__).resolve().parents[1]
DEMO_COUNTS = ROOT / "omicsflow" / "datasets" / "demo" / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
DEMO_SHEET = ROOT / "omicsflow" / "datasets" / "demo" / "SRP254919.samplesheet.csv"


class RegistryTest(unittest.TestCase):
    def test_registry_schema_and_collections(self):
        registry = load_registry()
        self.assertEqual(registry["schema"], GENESETS_SCHEMA)
        for collection in ("hallmark", "go:cc", "go:mf", "go:bp", "kegg"):
            self.assertIn(collection, registry["collections"])
        rows = list_gene_sets()
        by_key = {(r["collection"], r["organism"]): r for r in rows}
        for collection in ("hallmark", "go:cc", "go:mf"):
            for organism in ("mouse", "human"):
                self.assertTrue(by_key[(collection, organism)]["available"])
                self.assertTrue(by_key[(collection, organism)]["bundled"])
                self.assertIn("CC BY 4.0", by_key[(collection, organism)]["licence"])
        kegg = by_key[("kegg", None)]
        self.assertFalse(kegg["available"])
        self.assertIn("Kanehisa", kegg["licence"])

    def test_bundled_go_and_hallmark_files_verify(self):
        for collection in ("hallmark", "go:cc", "go:mf"):
            for organism in ("mouse", "human"):
                resolved = resolve_gene_set(collection, organism)
                self.assertTrue(resolved["path"].is_file())
                self.assertLess(resolved["path"].stat().st_size, 2 * 1024 * 1024)
                meta = resolved["metadata"]
                self.assertEqual(meta["collection"], collection)
                self.assertEqual(meta["organism"], organism)
                self.assertTrue(meta["release"])
                self.assertTrue(meta["source_url"].startswith("https://data.broadinstitute.org/"))
                self.assertGreaterEqual(meta["n_gene_sets"], 50)
                # number of lines really matches the registered gene-set count
                lines = [l for l in resolved["path"].read_text(encoding="utf-8").splitlines() if l.strip()]
                self.assertEqual(len(lines), meta["n_gene_sets"])

    def test_go_cc_file_is_recognised_by_content(self):
        resolved = resolve_gene_set("go:cc", "human")
        organism, label = identify_gene_set(resolved["path"])
        self.assertEqual(organism, "human")
        self.assertIn("GO Cellular Component", label)
        meta = describe_gene_set(resolved["path"])
        self.assertTrue(meta["registered"])
        self.assertEqual(meta["release"], "2023.2.Hs")

    def test_unregistered_gmt_is_described_without_lying(self):
        with tempfile.TemporaryDirectory() as tmp:
            gmt = Path(tmp) / "my_kegg.gmt"
            gmt.write_text("K1\tdesc\ta\tb\nK2\tdesc\tc\td\n", encoding="utf-8")
            meta = describe_gene_set(gmt)
            self.assertFalse(meta["registered"])
            self.assertIsNone(meta["collection"])
            self.assertIsNone(meta["organism"])
            self.assertEqual(meta["n_gene_sets"], 2)
            self.assertEqual(identify_gene_set(gmt), (None, None))

    def test_go_bp_requires_fetch_when_cache_is_empty(self):
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.dict(os.environ, {"OMICSFLOW_GENESETS_DIR": tmp}, clear=False):
            with self.assertRaises(GenesetError) as ctx:
                resolve_gene_set("go:bp", "mouse")
            self.assertIn("genesets fetch go:bp", ctx.exception.hint or "")
            self.assertIn("尚未下载", str(ctx.exception))
            # bundled collections are unaffected by the cache dir
            self.assertTrue(resolve_gene_set("go:cc", "mouse")["path"].is_file())

    def test_kegg_is_blocked_with_licence_explanation(self):
        with self.assertRaises(GenesetError) as ctx:
            resolve_gene_set("kegg", "mouse")
        self.assertIn("不内置", str(ctx.exception))
        self.assertIn("--gmt", ctx.exception.hint or "")
        with self.assertRaises(GenesetError):
            fetch_gene_set("kegg", "mouse")

    def test_fetch_bundled_collection_returns_existing_file(self):
        path = fetch_gene_set("go:cc", "mouse")
        self.assertTrue(path.is_file())
        self.assertEqual(path.name, "m5.go.cc.v2023.2.Mm.symbols.gmt")

    def test_unknown_collection_and_organism(self):
        with self.assertRaises(GenesetError):
            resolve_gene_set("reactome", "human")
        with self.assertRaises(GenesetError):
            resolve_gene_set("go:cc", "rat")

    def test_cli_list_and_show(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = cli.main(["genesets", "list"])
        self.assertEqual(rc, 0)
        text = out.getvalue()
        self.assertIn("go:cc", text)
        self.assertIn("go:bp", text)
        self.assertIn("kegg", text)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = cli.main(["genesets", "show", "go:mf", "--organism", "human"])
        self.assertEqual(rc, 0)
        payload = json.loads(out.getvalue())
        self.assertEqual(payload["collection"], "go:mf")
        self.assertEqual(payload["release"], "2023.2.Hs")

    def test_cli_list_json(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = cli.main(["genesets", "list", "--json"])
        self.assertEqual(rc, 0)
        rows = json.loads(out.getvalue())
        self.assertTrue(any(row["collection"] == "go:cc" for row in rows))


class ProjectGeneSetTest(unittest.TestCase):
    def test_enrichment_spec_accepts_go_and_rejects_kegg(self):
        spec = EnrichmentSpec(organism="mouse", gene_set="go:cc")
        self.assertEqual(spec.gene_set, "go:cc")
        with self.assertRaises(Exception) as ctx:
            EnrichmentSpec(organism="mouse", gene_set="kegg")
        self.assertIn("KEGG", str(ctx.exception))
        with self.assertRaises(Exception) as ctx:
            EnrichmentSpec(organism="mouse", gene_set="go:cc", gmt="x.gmt")
        self.assertIn("只能填一个", str(ctx.exception))

    def test_validation_reports_missing_go_bp_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            directory = tmp / "proj"
            init_project(directory, name="geneset test", counts=DEMO_COUNTS, samplesheet=DEMO_SHEET,
                         assume_yes=True, enrichment=EnrichmentSpec(organism="mouse", gene_set="go:bp"),
                         created="2026-12-16 10:00:00 +0800")
            with mock.patch.dict(os.environ, {"OMICSFLOW_GENESETS_DIR": str(tmp / "empty")}, clear=False):
                report = validate_project(directory)
            codes = [issue.code for issue in report.errors]
            self.assertIn("E_BUNDLED_GMT_MISSING", codes)

    def test_manifest_records_gene_set_version(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "proj"
            init_project(directory, name="geneset manifest", counts=DEMO_COUNTS, samplesheet=DEMO_SHEET,
                         assume_yes=True,
                         enrichment=EnrichmentSpec(organism="mouse", gene_set="go:cc", permutations=10),
                         created="2026-12-16 10:00:00 +0800")
            manifest = run_project(directory)
            gene_sets = manifest["gene_sets"]
            self.assertEqual(gene_sets["collection"], "go:cc")
            self.assertEqual(gene_sets["organism"], "mouse")
            self.assertEqual(gene_sets["release"], "2023.2.Mm")
            self.assertTrue(gene_sets["registered"])
            self.assertIn("CC BY 4.0", gene_sets["licence"])
            self.assertEqual(len(gene_sets["sha256"]), 64)
            info = json.loads((directory / "work" / "enrichment" / "enrichment.json").read_text(encoding="utf-8"))
            self.assertEqual(info["gene_set"]["collection"], "go:cc")
            self.assertEqual(info["gene_set_label"], gene_sets["label"])


if __name__ == "__main__":
    unittest.main()