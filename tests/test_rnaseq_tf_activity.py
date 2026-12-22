"""Tests for the transcription-factor activity (ULM/WME) family (Epic V2-B6)."""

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

from omicsflow import rnaseq_tf_activity as mod

REPO_ROOT = Path(__file__).resolve().parents[1]
R_REFERENCE = REPO_ROOT / "scripts" / "references" / "tf_activity_ref.R"
FAMILY_DIR = Path("9.Advanced") / "tf_activity"


def _tree_hashes(base: Path) -> dict[str, str]:
    return {
        p.relative_to(base).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(base.rglob("*")) if p.is_file()
    }


def _build_synthetic(root: Path) -> tuple[Path, dict, dict[str, list[str]]]:
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(7)
    tfs = ["TF1", "TF2", "TF3"]
    targets = {tf: [f"T{tf[-1]}_{i:02d}" for i in range(20)] for tf in tfs}
    background = [f"BG{i:03d}" for i in range(60)]
    genes = sum(targets.values(), []) + background
    samples = [f"S{i:02d}" for i in range(12)]
    values = rng.normal(8.0, 1.0, size=(len(genes), 12))
    tf1_rows = [genes.index(g) for g in targets["TF1"]]
    values[tf1_rows, 6:] += 2.5
    vst = pd.DataFrame(values, index=pd.Index(genes, name="gene_id"), columns=samples)
    gene_names = pd.Series(genes, index=genes)
    groups = pd.Series(["Control"] * 6 + ["Treated"] * 6, index=samples)
    network = pd.DataFrame([
        {"source": tf, "target": tgt,
         "mor": 1 if i % 3 else -1,
         "mode": "activation" if (i % 3) else "repression",
         "confidence": float(0.5 + i % 4)}
        for tf in tfs for i, tgt in enumerate(targets[tf])
    ])
    lfc = [2.0 if g in targets["TF1"] else float(rng.normal(0.0, 0.3)) for g in genes]
    padj = [1e-4 if g in targets["TF1"] else float(rng.uniform(0.1, 1.0)) for g in genes]
    differential = pd.DataFrame({"gene_id": genes, "gene_name": genes,
                                 "log2FoldChange": lfc, "padj": padj})
    gmt = root / "synthetic_pathways.gmt"
    with gmt.open("w", encoding="utf-8") as handle:
        handle.write("HALLMARK_TF1_TARGETS\tna\t" + "\t".join(targets["TF1"]) + "\n")
        handle.write("HALLMARK_BG_SET\tna\t" + "\t".join(background[:30]) + "\n")
        handle.write("HALLMARK_TF2_TARGETS\tna\t" + "\t".join(targets["TF2"]) + "\n")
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
        "tf_network": network,
        "out_dir": package,
    }
    return package, ctx, targets


class TfActivityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="omicsflow_tf_"))
        cls.addClassCleanup(shutil.rmtree, cls.tmp, True)
        cls.package1, cls.ctx, cls.targets = _build_synthetic(cls.tmp / "run1")
        cls.result1 = mod.run_tf_activity(cls.package1, cls.ctx)
        cls.package2 = cls.tmp / "run2" / "package"
        cls.package2.mkdir(parents=True, exist_ok=True)
        ctx2 = dict(cls.ctx)
        ctx2["out_dir"] = cls.package2
        cls.result2 = mod.run_tf_activity(cls.package2, ctx2)

    def test_known_truth_and_output_counts(self):
        res = self.result1
        self.assertEqual(res["family"], "tf_activity")
        self.assertGreaterEqual(len(res["figures"]), 15)
        self.assertGreaterEqual(len(res["tables"]), 8)
        for fig in res["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertFalse(fig["png"].startswith("/"))
            self.assertGreater((self.package1 / fig["png"]).stat().st_size, 0)
            self.assertGreater((self.package1 / fig["pdf"]).stat().st_size, 0)
        for tab in res["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertFalse(tab["path"].startswith("/"))
            self.assertGreater((self.package1 / tab["path"]).stat().st_size, 0)

        diff = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "tf_differential.tsv", sep="\t")
        tf1 = diff[diff["tf"] == "TF1"]
        self.assertEqual(len(tf1), 1)
        row = tf1.iloc[0]
        self.assertGreater(row["mean_difference"], 0.5)
        self.assertLess(row["t_padj"], 0.05)
        self.assertGreater(row["cohens_d"], 0.5)
        top = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "tf_top.tsv", sep="\t")
        self.assertIn("TF1", top.head(3)["tf"].tolist())
        self.assertIn("TF1", res["summary"]["headline"])
        self.assertGreater(res["summary"]["value"], 0)
        self.assertTrue(res["summary"]["figure"])

    def test_manifest_complete_and_relative_paths(self):
        manifest_path = self.package1 / FAMILY_DIR / "manifest.json"
        self.assertTrue(manifest_path.is_file())
        text = manifest_path.read_text(encoding="utf-8")
        self.assertGreater(len(text), 100)
        self.assertNotIn("/Users/", text)
        manifest = json.loads(text)
        self.assertEqual(manifest["family"], "tf_activity")
        self.assertEqual(manifest["n_figures"], len(self.result1["figures"]))
        self.assertEqual(manifest["n_tables"], len(self.result1["tables"]))
        for record in manifest["figures"]:
            self.assertFalse(str(record["png"]).startswith("/"))
            self.assertFalse(str(record["pdf"]).startswith("/"))
        for record in manifest["tables"]:
            self.assertFalse(str(record["path"]).startswith("/"))

    def test_r_reference_agreement(self):
        if shutil.which("Rscript") is None or not R_REFERENCE.is_file():
            self.skipTest("Rscript or tf_activity_ref.R not available")
        work = self.tmp / "r_ref"
        work.mkdir(parents=True, exist_ok=True)
        # rebuild the same expression matrix as in the fixture
        rng = np.random.default_rng(7)
        tfs = ["TF1", "TF2", "TF3"]
        targets = {tf: [f"T{tf[-1]}_{i:02d}" for i in range(20)] for tf in tfs}
        background = [f"BG{i:03d}" for i in range(60)]
        genes = sum(targets.values(), []) + background
        samples = [f"S{i:02d}" for i in range(12)]
        values = rng.normal(8.0, 1.0, size=(len(genes), 12))
        rows = [genes.index(g) for g in targets["TF1"]]
        values[rows, 6:] += 2.5
        expr = pd.DataFrame(values, index=genes, columns=samples)
        expr.to_csv(work / "expr.tsv", sep="\t")
        network = self.ctx["tf_network"]
        network[["source", "target", "mor"]].to_csv(work / "network.tsv", sep="\t", index=False)
        out = work / "r_ulm.tsv"
        proc = subprocess.run(
            ["Rscript", str(R_REFERENCE), "--expr", str(work / "expr.tsv"),
             "--network", str(work / "network.tsv"), "--out", str(out), "--minsize", "5"],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr[-1000:])
        r_scores = pd.read_csv(out, sep="\t", index_col=0)
        py_scores = pd.read_csv(self.package1 / FAMILY_DIR / "tables" / "tf_activity_matrix.tsv",
                                sep="\t", index_col=0)
        r_scores = r_scores.reindex(index=py_scores.index, columns=py_scores.columns)
        py_vals = py_scores.to_numpy(dtype=float).ravel()
        r_vals = r_scores.to_numpy(dtype=float).ravel()
        mask = np.isfinite(py_vals) & np.isfinite(r_vals)
        self.assertGreaterEqual(mask.sum(), 10)
        corr = float(np.corrcoef(py_vals[mask], r_vals[mask])[0, 1])
        self.assertGreaterEqual(corr, 0.95)
        ref_idx = [i for i, s in enumerate(py_scores.index) if s in {f"S{j:02d}" for j in range(6)}]
        tgt_idx = [i for i, s in enumerate(py_scores.index) if s in {f"S{j:02d}" for j in range(6, 12)}]
        for scores, label in ((py_scores, "python"), (r_scores, "R")):
            vals = scores["TF1"].to_numpy(dtype=float)
            diff = float(vals[tgt_idx].mean() - vals[ref_idx].mean())
            self.assertGreater(diff, 0.0, msg=f"{label} TF1 direction")

    def test_missing_network_degrades_gracefully(self):
        package = self.tmp / "missing_network"
        package.mkdir(parents=True, exist_ok=True)
        ctx = dict(self.ctx)
        ctx["tf_network"] = self.tmp / "definitely_missing_network.tsv"
        ctx["out_dir"] = package
        res = mod.run_tf_activity(package, ctx)
        self.assertEqual(res["family"], "tf_activity")
        self.assertEqual(res["figures"], [])
        self.assertEqual(res["tables"], [])
        self.assertIn("skipped", res["summary"].get("status", ""))
        self.assertTrue(res["summary"]["detail"])
        manifest = package / FAMILY_DIR / "manifest.json"
        self.assertTrue(manifest.is_file())
        self.assertGreater(manifest.stat().st_size, 0)
        self.assertEqual(json.loads(manifest.read_text(encoding="utf-8"))["family"], "tf_activity")

    def test_repeated_run_byte_identical(self):
        hashes1 = _tree_hashes(self.package1 / FAMILY_DIR)
        hashes2 = _tree_hashes(self.package2 / FAMILY_DIR)
        self.assertTrue(hashes1)
        self.assertEqual(set(hashes1), set(hashes2))
        mismatched = [name for name in hashes1 if hashes1[name] != hashes2[name]]
        self.assertEqual(mismatched, [], msg=f"non-deterministic outputs: {mismatched[:10]}")


if __name__ == "__main__":
    unittest.main()
