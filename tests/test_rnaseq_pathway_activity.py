"""Tests for the pathway-activity (ssGSEA/GSVA) family (Epic V2-B6)."""

from __future__ import annotations

import hashlib
import json
import math
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from omicsflow import rnaseq_pathway_activity as mod

REPO_ROOT = Path(__file__).resolve().parents[1]
R_REFERENCE = REPO_ROOT / "scripts" / "references" / "pathway_activity_ref.R"
FAMILY_DIR = Path("9.Advanced") / "pathway_activity"


def _tree_hashes(base: Path) -> dict[str, str]:
    return {
        p.relative_to(base).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(base.rglob("*")) if p.is_file()
    }


def _build_synthetic(root: Path) -> tuple[Path, dict, str]:
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    n_genes, n_samples = 200, 12
    gene_ids = [f"G{i:03d}" for i in range(n_genes)]
    symbols = [f"SYM{i:03d}" for i in range(n_genes)]
    samples = [f"S{i:02d}" for i in range(n_samples)]
    values = rng.normal(8.0, 1.2, size=(n_genes, n_samples))
    # planted 15-gene hallmark-like pathway up-regulated in Treated
    planted_symbols = symbols[:15]
    values[:15, 6:] += 2.5
    vst = pd.DataFrame(values, index=pd.Index(gene_ids, name="gene_id"), columns=samples)
    gene_names = pd.Series(symbols, index=gene_ids)
    groups = pd.Series(["Control"] * 6 + ["Treated"] * 6, index=samples)
    differential = pd.DataFrame({
        "gene_id": gene_ids,
        "gene_name": symbols,
        "log2FoldChange": np.r_[np.full(15, 2.0), rng.normal(0.0, 0.15, n_genes - 15)],
        "padj": np.r_[np.full(15, 1e-4), rng.uniform(0.1, 1.0, n_genes - 15)],
    })
    gmt = root / "synthetic_hallmark.gmt"
    sets = {"HALLMARK_PLANTED": planted_symbols}
    remaining = symbols[15:]
    for k in range(24):
        start = (k * 7) % len(remaining)
        members = [remaining[(start + j) % len(remaining)] for j in range(25)]
        sets[f"HALLMARK_NOISE_{k + 1:02d}"] = members
    with gmt.open("w", encoding="utf-8") as handle:
        for term, members in sets.items():
            handle.write(term + "\tna\t" + "\t".join(members) + "\n")
    package = root / "package"
    package.mkdir(parents=True, exist_ok=True)
    ctx = {
        "vst": vst, "normalised": vst, "counts": vst,
        "gene_names": gene_names,
        "differential": {"treatment_Control_Treated": differential},
        "contrasts": [{"id": "treatment_Control_Treated", "variable": "treatment",
                       "reference": "Control", "target": "Treated"}],
        "groups": groups,
        "samplesheet": pd.DataFrame({"sample": samples, "treatment": groups}),
        "observations": pd.DataFrame({"sample": samples, "treatment": groups}),
        "organism": "human", "alpha": 0.05, "lfc_threshold": 1.0,
        "seed": 123, "reproducible": True,
        "gene_sets": {"hallmark": gmt},
        "out_dir": package,
    }
    return package, ctx, "HALLMARK_PLANTED"


class PathwayActivityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="omicsflow_pathway_"))
        cls.addClassCleanup(shutil.rmtree, cls.tmp, True)
        cls.package1, cls.ctx, cls.planted = _build_synthetic(cls.tmp / "run1")
        cls.result1 = mod.run_pathway_activity(cls.package1, cls.ctx)
        cls.package2 = cls.tmp / "run2" / "package"
        cls.package2.mkdir(parents=True, exist_ok=True)
        ctx2 = dict(cls.ctx)
        ctx2["out_dir"] = cls.package2
        cls.result2 = mod.run_pathway_activity(cls.package2, ctx2)

    def test_known_truth_and_output_counts(self):
        res = self.result1
        self.assertEqual(res["family"], "pathway_activity")
        self.assertGreaterEqual(len(res["figures"]), 25)
        self.assertGreaterEqual(len(res["tables"]), 8)
        for fig in res["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertTrue(fig["png"] and not fig["png"].startswith("/"))
            self.assertGreater((self.package1 / fig["png"]).stat().st_size, 0)
            self.assertGreater((self.package1 / fig["pdf"]).stat().st_size, 0)
        for tab in res["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertFalse(tab["path"].startswith("/"))
            self.assertGreater((self.package1 / tab["path"]).stat().st_size, 0)

        diff = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "pathway_differential.tsv", sep="\t")
        planted = diff[diff["pathway"] == self.planted]
        self.assertEqual(len(planted), 1)
        row = planted.iloc[0]
        self.assertGreater(row["mean_difference"], 0.5)
        self.assertLess(row["t_padj"], 0.05)
        self.assertLess(row["wilcoxon_padj"], 0.05)
        self.assertGreater(row["cohens_d"], 0.5)
        top = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "pathway_top.tsv", sep="\t")
        self.assertIn(self.planted, top.head(5)["pathway"].tolist())
        up = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "pathway_upregulated.tsv", sep="\t")
        self.assertIn(self.planted, up["pathway"].tolist())
        self.assertIn(self.planted, res["summary"]["headline"])
        self.assertGreater(res["summary"]["value"], 0)
        self.assertTrue(res["summary"]["figure"])

    def test_manifest_complete_and_relative_paths(self):
        manifest_path = self.package1 / FAMILY_DIR / "manifest.json"
        self.assertTrue(manifest_path.is_file())
        text = manifest_path.read_text(encoding="utf-8")
        self.assertGreater(len(text), 100)
        self.assertNotIn("/Users/", text)
        manifest = json.loads(text)
        self.assertEqual(manifest["family"], "pathway_activity")
        self.assertEqual(manifest["n_figures"], len(self.result1["figures"]))
        self.assertEqual(manifest["n_tables"], len(self.result1["tables"]))
        self.assertEqual(len(manifest["figures"]), manifest["n_figures"])
        self.assertEqual(len(manifest["tables"]), manifest["n_tables"])
        for record in manifest["figures"]:
            self.assertFalse(str(record["png"]).startswith("/"))
            self.assertFalse(str(record["pdf"]).startswith("/"))
        for record in manifest["tables"]:
            self.assertFalse(str(record["path"]).startswith("/"))

    def test_r_reference_agreement(self):
        if shutil.which("Rscript") is None or not R_REFERENCE.is_file():
            self.skipTest("Rscript or pathway_activity_ref.R not available")
        work = self.tmp / "r_ref"
        work.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(42)
        n_genes, n_samples = 200, 12
        symbols = [f"SYM{i:03d}" for i in range(n_genes)]
        samples = [f"S{i:02d}" for i in range(n_samples)]
        values = rng.normal(8.0, 1.2, size=(n_genes, n_samples))
        values[:15, 6:] += 2.5
        symbol_expr = pd.DataFrame(values, index=symbols, columns=samples)
        symbol_expr.to_csv(work / "expr.tsv", sep="\t")
        gmt = self.ctx["gene_sets"]["hallmark"]
        out = work / "r_gsva.tsv"
        proc = subprocess.run(
            ["Rscript", str(R_REFERENCE), "--expr", str(work / "expr.tsv"),
             "--gmt", str(gmt), "--out", str(out), "--min-size", "5", "--max-size", "500"],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr[-1000:])
        r_scores = pd.read_csv(out, sep="\t", index_col=0)
        py_scores = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "pathway_activity_matrix.tsv",
                                sep="\t", index_col=0)
        r_scores = r_scores.reindex(index=py_scores.index, columns=py_scores.columns)
        py_vals = py_scores.to_numpy(dtype=float).ravel()
        r_vals = r_scores.to_numpy(dtype=float).ravel()
        mask = np.isfinite(py_vals) & np.isfinite(r_vals)
        self.assertGreaterEqual(mask.sum(), 100)
        corr = float(np.corrcoef(py_vals[mask], r_vals[mask])[0, 1])
        self.assertGreaterEqual(corr, 0.95)
        # direction agreement of planted pathway mean difference
        ref_idx = [i for i, s in enumerate(py_scores.index) if s in {f"S{j:02d}" for j in range(6)}]
        tgt_idx = [i for i, s in enumerate(py_scores.index) if s in {f"S{j:02d}" for j in range(6, 12)}]
        for scores, label in ((py_scores, "python"), (r_scores, "R")):
            vals = scores[self.planted].to_numpy(dtype=float)
            diff = float(vals[tgt_idx].mean() - vals[ref_idx].mean())
            self.assertGreater(diff, 0.0, msg=f"{label} planted direction")

    def test_repeated_run_byte_identical(self):
        hashes1 = _tree_hashes(self.package1 / FAMILY_DIR)
        hashes2 = _tree_hashes(self.package2 / FAMILY_DIR)
        self.assertTrue(hashes1)
        self.assertEqual(set(hashes1), set(hashes2))
        mismatched = [name for name in hashes1 if hashes1[name] != hashes2[name]]
        self.assertEqual(mismatched, [], msg=f"non-deterministic outputs: {mismatched[:10]}")


if __name__ == "__main__":
    unittest.main()
