"""Known-truth and independent-reference tests for the WGCNA downstream module (B5)."""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.rnaseq_wgcna import run_wgcna

ROOT = Path(__file__).resolve().parents[1]
REF_SCRIPT = ROOT / "scripts" / "references" / "wgcna_ref.R"

SEED = 20261219
N_SAMPLES = 24
N_GENES = 300
MODULE_SIZE = 50
N_HUB = 10


def _has_wgcna() -> bool:
    if shutil.which("Rscript") is None:
        return False
    try:
        proc = subprocess.run(
            ["Rscript", "-e", "suppressPackageStartupMessages(library(WGCNA)); cat('ok')"],
            capture_output=True, text=True, timeout=120,
        )
        return proc.returncode == 0 and "ok" in proc.stdout
    except Exception:  # noqa: BLE001
        return False


def _has_clusterprofiler() -> bool:
    if shutil.which("Rscript") is None:
        return False
    try:
        proc = subprocess.run(
            ["Rscript", "-e", "cat(requireNamespace('clusterProfiler', quietly=TRUE))"],
            capture_output=True, text=True, timeout=120,
        )
        return proc.returncode == 0 and "TRUE" in proc.stdout
    except Exception:  # noqa: BLE001
        return False


def make_synthetic(seed: int = SEED) -> tuple[dict, pd.DataFrame, list[str]]:
    """24 samples x 300 genes with three planted co-expression modules.

    Module 1 genes (G001-G050) are driven by a latent factor strongly correlated with the
    binary treatment trait (Treated > Control); modules 2 and 3 are independent latent
    factors; the remaining 150 genes are noise.  The first 10 module-1 genes carry higher
    loadings (planted hubs).
    """
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(1, N_SAMPLES + 1)]
    group_values = ["Control"] * 12 + ["Treated"] * 12
    trait = (np.array(group_values) == "Treated").astype(float)
    genes = [f"G{i:03d}" for i in range(1, N_GENES + 1)]

    base = rng.normal(8, 1.5, size=N_GENES)
    f1 = 1.4 * trait + rng.normal(0, 0.35, N_SAMPLES)
    f2 = rng.normal(0, 1.0, N_SAMPLES)
    f3 = rng.normal(0, 1.0, N_SAMPLES)
    x = np.zeros((N_GENES, N_SAMPLES))

    load1 = np.linspace(1.5, 0.8, MODULE_SIZE) * rng.uniform(0.85, 1.15, MODULE_SIZE)
    x[:MODULE_SIZE] = (base[:MODULE_SIZE, None] + load1[:, None] * f1[None, :]
                       + rng.normal(0, 0.35, (MODULE_SIZE, N_SAMPLES)))
    load2 = rng.uniform(0.8, 1.3, MODULE_SIZE)
    x[MODULE_SIZE:2 * MODULE_SIZE] = (base[MODULE_SIZE:2 * MODULE_SIZE, None]
                                      + load2[:, None] * f2[None, :]
                                      + rng.normal(0, 0.4, (MODULE_SIZE, N_SAMPLES)))
    load3 = rng.uniform(0.8, 1.3, MODULE_SIZE)
    x[2 * MODULE_SIZE:3 * MODULE_SIZE] = (base[2 * MODULE_SIZE:3 * MODULE_SIZE, None]
                                          + load3[:, None] * f3[None, :]
                                          + rng.normal(0, 0.4, (MODULE_SIZE, N_SAMPLES)))
    x[3 * MODULE_SIZE:] = (base[3 * MODULE_SIZE:, None]
                           + rng.normal(0, 1.0, (N_GENES - 3 * MODULE_SIZE, N_SAMPLES)))

    vst = pd.DataFrame(x, index=pd.Index(genes, name="gene_id"), columns=samples)
    gene_names = pd.Series([f"Gene{i:03d}" for i in range(1, N_GENES + 1)],
                           index=genes, name="gene_name")
    groups = pd.Series(group_values, index=samples, name="treatment")
    observations = pd.DataFrame({
        "sample": samples,
        "treatment": group_values,
        "age": np.round(rng.uniform(30, 70, N_SAMPLES), 3),
    })
    samplesheet = observations[["sample", "treatment"]].copy()
    contrasts = [{
        "id": "treatment_Control_Treated",
        "variable": "treatment",
        "reference": "Control",
        "target": "Treated",
    }]
    ctx = {
        "vst": vst,
        "gene_names": gene_names,
        "groups": groups,
        "observations": observations,
        "samplesheet": samplesheet,
        "contrasts": contrasts,
        "organism": "mouse",
        "alpha": 0.1,
        "lfc_threshold": 1.0,
        "seed": seed,
        "reproducible": True,
    }
    truth = pd.DataFrame({
        "gene_id": genes,
        "planted_module": (["M1"] * MODULE_SIZE + ["M2"] * MODULE_SIZE
                           + ["M3"] * MODULE_SIZE + ["noise"] * (N_GENES - 3 * MODULE_SIZE)),
        "loading": np.concatenate([load1, load2, load3,
                                   np.zeros(N_GENES - 3 * MODULE_SIZE)]),
    })
    return ctx, truth, samples


@unittest.skipUnless(_has_wgcna(), "需要 Rscript + WGCNA/dynamicTreeCut")
class WgcnaEndToEndTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory(prefix="omicsflow_wgcna_test_")
        cls.root = Path(cls._tmp.name)
        cls.ctx, cls.truth, cls.samples = make_synthetic()
        cls.package1 = cls.root / "package1"
        cls.package2 = cls.root / "package2"
        cls.res1 = run_wgcna(cls.package1, cls.ctx)
        cls.res2 = run_wgcna(cls.package2, cls.ctx)
        cls.out1 = cls.package1 / "8.WGCNA"

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def _table(self, table_id: str) -> pd.DataFrame:
        for entry in self.res1["tables"]:
            if entry["id"] == table_id:
                path = self.package1 / entry["path"]
                return pd.read_csv(path, sep="\t")
        self.fail(f"table id not found: {table_id}")

    def test_outputs_manifest_and_files(self) -> None:
        self.assertEqual(self.res1["family"], "wgcna")
        self.assertFalse(self.res1.get("skipped", False))
        self.assertFalse(self.res1.get("error"))
        self.assertGreaterEqual(len(self.res1["figures"]), 20)
        self.assertGreaterEqual(len(self.res1["tables"]), 20)
        self.assertEqual(len({f["id"] for f in self.res1["figures"]}), len(self.res1["figures"]))
        self.assertEqual(len({t["id"] for t in self.res1["tables"]}), len(self.res1["tables"]))

        manifest_path = self.out1 / "manifest.json"
        self.assertTrue(manifest_path.is_file())
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["family"], "wgcna")
        self.assertGreaterEqual(len(manifest["figures"]), 20)
        self.assertGreaterEqual(len(manifest["tables"]), 20)

        for fig in self.res1["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertTrue(fig["title"].strip())
            self.assertTrue(fig["caption"].strip())
            self.assertTrue(fig["how_to"].strip())
            self.assertTrue(fig["method"].strip())
            self.assertTrue(fig["png"].startswith("8.WGCNA/figures/"))
            self.assertTrue(fig["pdf"].startswith("8.WGCNA/figures/"))
            self.assertFalse(fig["png"].startswith("/"))
            png = self.package1 / fig["png"]
            pdf = self.package1 / fig["pdf"]
            self.assertTrue(png.is_file(), fig["png"])
            self.assertTrue(pdf.is_file(), fig["pdf"])
            self.assertGreater(png.stat().st_size, 1000, fig["png"])
            self.assertGreater(pdf.stat().st_size, 500, fig["pdf"])
            pdf_bytes = pdf.read_bytes()
            self.assertTrue(pdf_bytes.startswith(b"%PDF"))
            self.assertNotIn(b"CreationDate", pdf_bytes, fig["pdf"])
            self.assertNotIn(b"ModDate", pdf_bytes, fig["pdf"])

        for tab in self.res1["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertTrue(tab["path"].startswith("8.WGCNA/tables/"))
            self.assertGreater(tab["rows"], 0, tab["id"])
            self.assertGreater(tab["columns"], 0, tab["id"])
            path = self.package1 / tab["path"]
            self.assertTrue(path.is_file(), tab["path"])
            self.assertGreater(path.stat().st_size, 0, tab["path"])

        for entry in manifest["figures"]:
            for key in ("id", "title", "caption_zh", "how_to_zh", "png", "pdf", "n", "test"):
                self.assertIn(key, entry)
            self.assertIsInstance(entry["n"], int)
            self.assertGreater(entry["n"], 0)
            self.assertTrue(str(entry["test"]).strip())
        for entry in manifest["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, entry)

        summary = self.res1["summary"]
        self.assertGreaterEqual(summary["n_modules"], 3)
        self.assertEqual(summary["n_samples"], N_SAMPLES)
        self.assertFalse(summary["enrichment_ran"])
        self.assertIn("gene_sets", summary["enrichment_note"])
        # per-module outputs exist: 4 figures and 4 tables per non-grey module
        for label in summary["modules"]:
            self.assertTrue(any(f["id"].startswith(f"W_M") and label in f["id"] for f in self.res1["figures"]))
            self.assertTrue(any(t["id"].endswith(f"_{label}_genes") or label in t["id"] for t in self.res1["tables"]))

    def test_planted_modules_trait_direction_and_hubs(self) -> None:
        from scipy import stats

        assign = self._table("T3_module_assignments")
        merged = assign.merge(self.truth, on="gene_id")
        self.assertEqual(len(merged), N_GENES)
        majority: dict[str, str] = {}
        for planted in ("M1", "M2", "M3"):
            sub = merged[merged["planted_module"] == planted]
            counts = sub["module"].value_counts()
            top_module = str(counts.index[0])
            fraction = counts.iloc[0] / len(sub)
            self.assertGreaterEqual(fraction, 0.70, msg=f"{planted}: {counts.to_dict()}")
            # Hypergeometric enrichment of planted genes in their majority module.
            total = len(assign)
            k = int(counts.iloc[0])
            big_k = int((assign["module"] == top_module).sum())
            p = float(stats.hypergeom.sf(k - 1, total, big_k, len(sub)))
            self.assertLess(p, 1e-12, msg=f"{planted} -> {top_module}: p={p}")
            majority[planted] = top_module
        self.assertEqual(len(set(majority.values())), 3)

        mt = self._table("T6_module_trait_correlation")
        self.assertIn("treatment_Treated", set(mt["trait"]))
        self.assertIn("age", set(mt["trait"]))
        row_m1 = mt[(mt["module"] == majority["M1"]) & (mt["trait"] == "treatment_Treated")]
        self.assertEqual(len(row_m1), 1)
        self.assertGreater(float(row_m1["correlation"].iloc[0]), 0.5)
        self.assertLess(float(row_m1["p_value"].iloc[0]), 1e-4)
        # Independent modules should not show a comparably strong treatment correlation.
        for other in ("M2", "M3"):
            row = mt[(mt["module"] == majority[other]) & (mt["trait"] == "treatment_Treated")]
            self.assertEqual(len(row), 1)
            self.assertLess(abs(float(row["correlation"].iloc[0])), 0.5)

        module_summary = self._table("T7_module_summary")
        m1_label = module_summary.loc[module_summary["module"] == majority["M1"], "module_label"].iloc[0]
        hubs = pd.read_csv(self.out1 / "tables" / f"module_{m1_label}_hub_genes.tsv", sep="\t").sort_values("rank")
        self.assertGreaterEqual(len(hubs), 5)
        for col in ("kME", "GS", "p_value"):
            self.assertIn(col, hubs.columns)
        true_m1 = set(self.truth.loc[self.truth["planted_module"] == "M1", "gene_id"])
        planted_hubs = set(
            self.truth.loc[self.truth["planted_module"] == "M1"]
            .sort_values("loading", ascending=False)
            .head(N_HUB)["gene_id"]
        )
        top_hubs = set(hubs.head(5)["gene_id"])
        self.assertTrue(top_hubs.issubset(true_m1), msg=f"top hubs {top_hubs} not in M1")
        self.assertGreaterEqual(len(top_hubs & planted_hubs), 3)
        self.assertEqual(str(hubs.iloc[0]["gene_id"]), str(module_summary.loc[
            module_summary["module"] == majority["M1"], "hub_gene"].iloc[0]))

    def test_independent_r_reference_matches(self) -> None:
        ref_dir = self.root / "reference"
        ref_dir.mkdir(parents=True, exist_ok=True)
        vst = self.ctx["vst"].copy()
        vst.index.name = "gene_id"
        vst_path = ref_dir / "vst.tsv"
        vst.to_csv(vst_path, sep="\t", index_label="gene_id")
        groups = self.ctx["groups"]
        traits = pd.DataFrame({
            "sample": self.samples,
            "treatment_Treated": (groups.reindex(self.samples).to_numpy() == "Treated").astype(float),
            "treatment_Control": (groups.reindex(self.samples).to_numpy() == "Control").astype(float),
            "age": self.ctx["observations"].set_index("sample").reindex(self.samples)["age"].to_numpy(),
        })
        traits_path = ref_dir / "traits.tsv"
        traits.to_csv(traits_path, sep="\t", index=False)
        ref_out = ref_dir / "ref.tsv"
        proc = subprocess.run(
            ["Rscript", str(REF_SCRIPT), str(vst_path), str(traits_path),
             str(self.out1 / "tables" / "module_assignments.tsv"), str(ref_out),
             "6", "signed", "pearson"],
            capture_output=True, text=True, timeout=180,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout[-500:] + proc.stderr[-500:])
        ref = pd.read_csv(ref_out, sep="\t")
        self.assertGreaterEqual(len(ref), 9)

        mt = self._table("T6_module_trait_correlation")
        merged = ref.merge(mt, on=["module", "trait"], suffixes=("_ref", "_ours"))
        self.assertEqual(len(merged), len(ref))
        np.testing.assert_allclose(merged["cor"], merged["correlation"], atol=1e-6, rtol=1e-5)
        np.testing.assert_allclose(merged["p_value_ref"], merged["p_value_ours"], atol=1e-12, rtol=1e-4)

        module_summary = self._table("T7_module_summary")
        hub_tabs = {
            row.module: pd.read_csv(
                self.out1 / "tables" / f"module_{row.module_label}_hub_genes.tsv", sep="\t"
            )
            for row in module_summary.itertuples()
        }
        first_trait = ref.groupby("module").head(1)
        for row in first_trait.itertuples():
            ours = hub_tabs[row.module].sort_values("rank").iloc[0]
            self.assertEqual(str(ours["gene_id"]), str(row.top_gene_id))
            self.assertAlmostEqual(float(ours["kME"]), float(row.top_gene_kME), places=6)
            self.assertAlmostEqual(float(ours["kME_p"]), float(row.top_gene_kME_p), places=10)
            self.assertEqual(str(ours["gene_id"]), str(row.adjacency_top_gene))
            summary_hub = module_summary[module_summary["module"] == row.module].iloc[0]
            self.assertEqual(str(summary_hub["hub_gene"]), str(row.top_gene_id))

    def test_repeated_run_tables_are_byte_identical(self) -> None:
        self.assertEqual(len(self.res1["tables"]), len(self.res2["tables"]))
        for tab in self.res1["tables"]:
            p1 = self.package1 / tab["path"]
            p2 = self.package2 / tab["path"]
            self.assertTrue(p2.is_file(), tab["path"])
            self.assertEqual(p1.read_bytes(), p2.read_bytes(), msg=f"table not deterministic: {tab['path']}")
        m1 = (self.package1 / "8.WGCNA" / "manifest.json").read_bytes()
        m2 = (self.package2 / "8.WGCNA" / "manifest.json").read_bytes()
        self.assertEqual(m1, m2)
        for fig in self.res1["figures"]:
            pdf1 = (self.package1 / fig["pdf"]).read_bytes()
            pdf2 = (self.package2 / fig["pdf"]).read_bytes()
            self.assertEqual(pdf1, pdf2, msg=f"PDF not deterministic: {fig['pdf']}")

    def test_no_absolute_paths_or_sample_name_leak(self) -> None:
        forbidden_text = [
            str(self.root), str(self.package1), str(ROOT), "/tmp/", "/private/", "/Users/",
        ]
        manifest_path = self.out1 / "manifest.json"
        manifest_text = manifest_path.read_text(encoding="utf-8")
        for token in forbidden_text:
            self.assertNotIn(token, manifest_text)
        for sample in self.samples:
            self.assertNotIn(sample, manifest_text)
        serialized = json.dumps(self.res1, ensure_ascii=False)
        for token in forbidden_text:
            self.assertNotIn(token, serialized)
        for sample in self.samples:
            self.assertNotIn(sample, serialized)
        for fig in self.res1["figures"]:
            for key in ("png", "pdf"):
                self.assertFalse(fig[key].startswith("/"))
                self.assertNotIn("..", fig[key].split("/"))
        for tab in self.res1["tables"]:
            self.assertFalse(tab["path"].startswith("/"))
            self.assertNotIn("..", tab["path"].split("/"))
            text = (self.package1 / tab["path"]).read_text(encoding="utf-8")
            for token in forbidden_text:
                self.assertNotIn(token, text, msg=tab["path"])

    def test_insufficient_input_returns_skipped_structure(self) -> None:
        tiny = {
            "vst": pd.DataFrame(
                np.ones((5, 4)),
                index=pd.Index([f"G{i}" for i in range(5)], name="gene_id"),
                columns=["S1", "S2", "S3", "S4"],
            ),
            "groups": pd.Series(["A", "A", "B", "B"], index=["S1", "S2", "S3", "S4"], name="group"),
            "contrasts": [],
        }
        with tempfile.TemporaryDirectory() as tmp:
            res = run_wgcna(Path(tmp) / "package", tiny)
        self.assertEqual(res["family"], "wgcna")
        self.assertEqual(res["figures"], [])
        self.assertEqual(res["tables"], [])
        self.assertTrue(res.get("skipped", False))
        self.assertTrue(str(res.get("error", "")).strip())
        self.assertEqual(res["summary"], {})


@unittest.skipUnless(_has_wgcna() and _has_clusterprofiler(), "需要 Rscript + WGCNA + clusterProfiler")
class WgcnaEnrichmentTest(unittest.TestCase):
    def test_gene_sets_enrichment_is_written_when_provided(self) -> None:
        ctx, _, _ = make_synthetic()
        ctx = dict(ctx)
        ctx["gene_sets"] = {
            "Mod1_signal": [f"G{i:03d}" for i in range(1, 51)],
            "Mod2_signal": [f"G{i:03d}" for i in range(51, 101)],
            "Random_set": [f"G{i:03d}" for i in range(151, 201)],
        }
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp) / "package"
            res = run_wgcna(package, ctx)
            self.assertFalse(res.get("skipped", False), msg=res.get("error"))
            self.assertTrue(res["summary"]["enrichment_ran"])
            table_ids = {t["id"] for t in res["tables"]}
            self.assertIn("T10_module_enrichment", table_ids)
            entry = next(t for t in res["tables"] if t["id"] == "T10_module_enrichment")
            df = pd.read_csv(package / entry["path"], sep="\t")
            self.assertGreater(len(df), 0)
            best = df.sort_values("p_value").iloc[0]
            self.assertIn(best["term"], {"Mod1_signal", "Mod2_signal"})
            self.assertLess(float(best["p_value"]), 1e-6)
            self.assertTrue(any(f["id"] == "W10_module_enrichment" for f in res["figures"]))


if __name__ == "__main__":
    unittest.main()
