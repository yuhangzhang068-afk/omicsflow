"""Known-truth, independent-reference and contract tests for the integration module."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.rnaseq_integration import run_integration

ROOT = Path(__file__).resolve().parents[1]
REF_SCRIPT = ROOT / "scripts" / "references" / "integration_ref.R"
BASE_REL = Path("9.Advanced") / "integration"
SINGLE_OMICS_NOTE = "未提供独立第二组学层；执行转录组内多视图（表达+通路）整合框架，additional_omics 可供扩展"
SEED = 20261219
N_SAMPLES = 48
N_GENES = 200
CJK_RE = re.compile(r"[\u4e00-\u9fff]")


def _has_rscript() -> bool:
    return shutil.which("Rscript") is not None and REF_SCRIPT.is_file()


def _tree_hashes(base: Path) -> dict[str, str]:
    return {
        p.relative_to(base).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(base.rglob("*")) if p.is_file()
    }


def make_synthetic(root: Path, seed: int = SEED) -> tuple[dict, np.ndarray, np.ndarray]:
    """48 samples, 3 shared sample clusters / 2 shared latent factors, 3 views."""
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    samples = [f"S{i:03d}" for i in range(1, N_SAMPLES + 1)]
    truth = np.array([0] * 16 + [1] * 16 + [2] * 16)
    centers = np.array([[2.0, 0.0], [0.0, 2.0], [-2.0, -2.0]])
    latent = centers[truth] + rng.normal(0.0, 0.35, size=(N_SAMPLES, 2))
    genes = [f"G{i:03d}" for i in range(1, N_GENES + 1)]
    x = rng.normal(8.0, 1.0, size=(N_GENES, N_SAMPLES))
    for i in range(30):
        x[i] += 1.3 * latent[:, 0] + rng.normal(0.0, 0.4, size=N_SAMPLES)
    for i in range(30, 60):
        x[i] += 1.3 * latent[:, 1] + rng.normal(0.0, 0.4, size=N_SAMPLES)
    vst = pd.DataFrame(x, index=pd.Index(genes, name="gene_id"), columns=samples)

    prot = rng.normal(0.0, 1.0, size=(N_SAMPLES, 40))
    for j in range(20):
        prot[:, j] = 0.9 * latent[:, 0] + rng.normal(0.0, 0.35, size=N_SAMPLES)
    for j in range(20, 40):
        prot[:, j] = 0.9 * latent[:, 1] + rng.normal(0.0, 0.35, size=N_SAMPLES)
    protein = pd.DataFrame(prot, index=samples, columns=[f"P{j:02d}" for j in range(1, 41)])

    metab = rng.normal(0.0, 1.0, size=(N_SAMPLES, 30))
    for j in range(15):
        metab[:, j] = 0.8 * latent[:, 1] + rng.normal(0.0, 0.4, size=N_SAMPLES)
    for j in range(15, 30):
        metab[:, j] = 0.8 * latent[:, 0] + rng.normal(0.0, 0.4, size=N_SAMPLES)
    metabolite = pd.DataFrame(metab, index=samples, columns=[f"M{j:02d}" for j in range(1, 31)])

    gmt = root / "synthetic_pathways.gmt"
    with gmt.open("w", encoding="utf-8") as handle:
        handle.write("PATH_A_F1\tna\t" + "\t".join(genes[:30]) + "\n")
        handle.write("PATH_B_F2\tna\t" + "\t".join(genes[30:60]) + "\n")
        handle.write("PATH_NOISE\tna\t" + "\t".join(genes[100:130]) + "\n")

    groups = [f"C{t + 1}" for t in truth]
    ctx = {
        "vst": vst, "normalised": vst, "counts": vst,
        "gene_names": pd.Series(genes, index=genes),
        "groups": pd.Series(groups, index=samples, name="cluster"),
        "samplesheet": pd.DataFrame({"sample": samples, "group": groups}),
        "observations": pd.DataFrame({"sample": samples, "group": groups}),
        "design": {"group_column": "group"},
        "contrasts": [], "organism": "human", "alpha": 0.05, "lfc_threshold": 1.0,
        "seed": 123, "reproducible": True,
        "gene_sets": {"hallmark": gmt},
        "additional_omics": {"protein": protein, "metabolite": metabolite},
    }
    return ctx, latent, truth


class MultiViewIntegrationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp = Path(tempfile.mkdtemp(prefix="integration_test_"))
        cls.ctx, cls.latent, cls.truth = make_synthetic(cls.tmp / "fixtures")
        cls.pkg1 = cls.tmp / "package1"
        cls.pkg2 = cls.tmp / "package2"
        cls.res1 = run_integration(cls.pkg1, cls.ctx)
        cls.res2 = run_integration(cls.pkg2, cls.ctx)
        cls.base = cls.pkg1 / BASE_REL
        cls.tables = cls.base / "tables"
        cls.figures = cls.base / "figures"

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp, ignore_errors=True)

    # ------------------------------------------------------------------ contract
    def test_outputs_contract_and_counts(self) -> None:
        res = self.res1
        self.assertEqual(res["family"], "integration")
        self.assertFalse(res["skipped"])
        self.assertGreaterEqual(len(res["figures"]), 10)
        self.assertGreaterEqual(len(res["tables"]), 10)
        fig_ids = [f["id"] for f in res["figures"]]
        tab_ids = [t["id"] for t in res["tables"]]
        self.assertEqual(len(fig_ids), len(set(fig_ids)))
        self.assertEqual(len(tab_ids), len(set(tab_ids)))
        for fig in res["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertIsInstance(fig["params"], dict)
            for key in ("caption", "how_to", "method"):
                self.assertRegex(fig[key], CJK_RE)
            for key in ("png", "pdf"):
                rel = fig[key]
                self.assertFalse(rel.startswith("/"))
                self.assertTrue(rel.startswith("9.Advanced/integration/figures/"))
                path = self.pkg1 / rel
                self.assertTrue(path.is_file() and path.stat().st_size > 0)
            self.assertEqual(Path(fig["png"]).stem, Path(fig["pdf"]).stem)
            png = (self.pkg1 / fig["png"]).read_bytes()
            pdf = (self.pkg1 / fig["pdf"]).read_bytes()
            self.assertTrue(png.startswith(b"\x89PNG"))
            self.assertTrue(pdf.startswith(b"%PDF"))
            self.assertNotIn(b"CreationDate", pdf)
            self.assertNotIn(b"ModDate", pdf)
        for tab in res["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            rel = tab["path"]
            self.assertFalse(rel.startswith("/"))
            self.assertTrue(rel.startswith("9.Advanced/integration/tables/"))
            path = self.pkg1 / rel
            self.assertTrue(path.is_file() and path.stat().st_size > 0)
            frame = pd.read_csv(path, sep="\t")
            self.assertEqual(tab["rows"], len(frame))
            self.assertEqual(tab["columns"], frame.shape[1])
            self.assertGreater(tab["rows"], 0)
            self.assertGreater(tab["columns"], 0)
            self.assertRegex(tab["caption"], CJK_RE)
        manifest_path = self.base / "manifest.json"
        self.assertTrue(manifest_path.is_file())
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["family"], "integration")
        self.assertEqual(manifest["n_figures"], len(res["figures"]))
        self.assertEqual(manifest["n_tables"], len(res["tables"]))
        summary = res["summary"]
        self.assertEqual(summary["status"], "ok")
        self.assertTrue(summary["has_additional_omics"])
        self.assertFalse(summary["transcriptome_only"])
        self.assertEqual(summary["n_views"], 4)
        self.assertEqual({v["key"] for v in summary["views"]},
                         {"expression", "pathway", "additional:protein", "additional:metabolite"})
        # no empty tables
        for tab in res["tables"]:
            self.assertGreater(tab["rows"], 0, msg=tab["id"])

    # ------------------------------------------------------------------ known truth
    def test_known_truth_clusters_shared_factors_and_cross_view(self) -> None:
        from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

        assign = pd.read_csv(self.tables / "cluster_assignments.tsv", sep="\t")
        self.assertEqual(len(assign), N_SAMPLES)
        clusters = assign["cluster"].astype(str).to_numpy()
        truth_labels = np.array([f"C{t + 1}" for t in self.truth])
        ari = adjusted_rand_score(truth_labels, clusters)
        nmi = normalized_mutual_info_score(truth_labels, clusters)
        self.assertGreater(ari, 0.8)
        self.assertGreater(nmi, 0.8)
        gm = pd.read_csv(self.tables / "cluster_group_metrics.tsv", sep="\t").iloc[0]
        self.assertGreater(float(gm["ari"]), 0.8)
        self.assertGreater(float(gm["nmi"]), 0.8)
        self.assertLess(float(gm["p_value"]), 0.001)

        # shared latent factors recovered by joint factors
        joint = pd.read_csv(self.tables / "joint_factors.tsv", sep="\t")
        factor_cols = [c for c in joint.columns if c.startswith("joint_factor")]
        self.assertGreaterEqual(len(factor_cols), 2)
        design = joint[factor_cols].to_numpy(dtype=float)
        design = np.column_stack([np.ones(len(design)), design])
        for dim in range(2):
            y = self.latent[:, dim]
            coef, *_ = np.linalg.lstsq(design, y, rcond=None)
            pred = design @ coef
            r2 = 1.0 - float(np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2))
            self.assertGreater(r2, 0.7, msg=f"latent factor {dim + 1} not recovered (R2={r2:.3f})")
        jv = pd.read_csv(self.tables / "joint_variance.tsv", sep="\t")
        self.assertGreater(float(jv["variance_explained_pct"].iloc[0]), 20.0)
        self.assertLessEqual(float(jv["variance_explained_pct"].sum()), 100.0 + 1e-6)
        # canonical correlations high (shared factor across views)
        cca = pd.read_csv(self.tables / "cca.tsv", sep="\t")
        self.assertFalse(cca.empty)
        self.assertGreater(float(cca["canonical_correlation"].max()), 0.8)
        # view contributions sum to one for each joint factor
        contrib = pd.read_csv(self.tables / "view_contributions.tsv", sep="\t")
        sums = contrib.groupby("joint_factor")["contribution_fraction"].sum()
        for value in sums.to_numpy(dtype=float):
            self.assertAlmostEqual(float(value), 1.0, places=5)

        # cross-view correlation direction and significance
        cross = pd.read_csv(self.tables / "cross_view_correlation.tsv", sep="\t")
        cross_summary = pd.read_csv(self.tables / "cross_view_summary.tsv", sep="\t")
        self.assertFalse(cross.empty)
        top = cross.iloc[0]
        self.assertGreater(abs(float(top["correlation"])), 0.6)
        self.assertEqual(str(top["direction"]), "positive")
        self.assertTrue(bool(top["significant"]))
        pair_rows = cross_summary[cross_summary["view_pair"] == "expression|additional:protein"]
        self.assertEqual(len(pair_rows), 1)
        row = pair_rows.iloc[0]
        self.assertGreater(float(row["max_abs_correlation"]), 0.6)
        self.assertGreater(float(row["top_correlation"]), 0.0)
        self.assertEqual(str(row["top_direction"]), "positive")
        path_rows = cross_summary[cross_summary["view_pair"] == "expression|pathway"]
        self.assertEqual(len(path_rows), 1)
        self.assertGreater(float(path_rows.iloc[0]["max_abs_correlation"]), 0.7)
        # planted co-regulated pair should correlate positively
        planted_pair = cross[(cross["feature_a"] == "G001") & (cross["feature_b"] == "P01")]
        if not planted_pair.empty:
            self.assertGreater(float(planted_pair.iloc[0]["correlation"]), 0.5)

    # ------------------------------------------------------------------ independent R reference
    @unittest.skipUnless(_has_rscript(), "Rscript is required for the integration reference")
    def test_independent_r_reference_agreement(self) -> None:
        ref = self.tmp / "ref_integration"
        ref.mkdir(parents=True, exist_ok=True)
        load = pd.read_csv(self.tables / "view_loadings.tsv", sep="\t")
        view_order = [v["key"] for v in self.res1["summary"]["views"]]
        views_rows = []
        features_rows = []
        for view in view_order:
            feats = [str(f) for f in load.loc[load["view"] == view, "feature_id"].tolist()]
            if view == "expression":
                mat = self.ctx["vst"].loc[feats].T
                mat.index.name = "sample"
                mat = mat.reset_index()
            elif view == "pathway":
                path_table = pd.read_csv(self.tables / "pathway_activity.tsv", sep="\t")
                mat = path_table[["sample"] + feats].copy()
            elif view.startswith("additional:"):
                name = view.split(":", 1)[1]
                raw = self.ctx["additional_omics"][name][feats].copy()
                raw.insert(0, "sample", raw.index.astype(str))
                mat = raw.reset_index(drop=True)
            else:
                continue
            filename = ref / f"view_{view.replace(':', '_')}.tsv"
            mat.to_csv(filename, sep="\t", index=False)
            views_rows.append({"view": view, "path": str(filename)})
            for feat in feats:
                features_rows.append({"view": view, "feature_id": feat})
        pd.DataFrame(views_rows).to_csv(ref / "views.tsv", sep="\t", index=False)
        pd.DataFrame(features_rows).to_csv(ref / "features.tsv", sep="\t", index=False)
        proc = subprocess.run(
            ["Rscript", str(REF_SCRIPT), "--views", str(ref / "views.tsv"),
             "--features", str(ref / "features.tsv"), "--out-prefix", str(ref / "ref")],
            capture_output=True, text=True, timeout=240,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr[-2000:])
        # per-view PCA variance and joint variance agree numerically
        r_pv = pd.read_csv(ref / "ref_pca_variance.tsv", sep="\t")
        p_pv = pd.read_csv(self.tables / "view_pca_variance.tsv", sep="\t")
        m_pv = r_pv.merge(p_pv, on=["view", "component"], suffixes=("_r", "_py"))
        self.assertEqual(len(m_pv), len(p_pv))
        self.assertLess(float(np.max(np.abs(m_pv["variance_explained_pct_r"]
                                           - m_pv["variance_explained_pct_py"]))), 1e-5)
        self.assertLess(float(np.max(np.abs(m_pv["singular_value_r"]
                                           - m_pv["singular_value_py"]))), 1e-5)
        r_jv = pd.read_csv(ref / "ref_joint_variance.tsv", sep="\t")
        p_jv = pd.read_csv(self.tables / "joint_variance.tsv", sep="\t")
        m_jv = r_jv.merge(p_jv, on="factor", suffixes=("_r", "_py"))
        self.assertEqual(len(m_jv), len(p_jv))
        self.assertLess(float(np.max(np.abs(m_jv["variance_explained_pct_r"]
                                           - m_jv["variance_explained_pct_py"]))), 1e-5)
        self.assertLess(float(np.max(np.abs(m_jv["singular_value_r"]
                                           - m_jv["singular_value_py"]))), 1e-5)
        r_js = pd.read_csv(ref / "ref_joint_scores.tsv", sep="\t")
        p_js = pd.read_csv(self.tables / "joint_factors.tsv", sep="\t")
        for col in [c for c in p_js.columns if c.startswith("joint_factor")]:
            self.assertLess(float(np.max(np.abs(r_js[col].to_numpy() - p_js[col].to_numpy()))), 1e-4)
        # per-view PCA scores agree up to sign
        r_ps = pd.read_csv(ref / "ref_pca_scores.tsv", sep="\t")
        p_ps = pd.read_csv(self.tables / "view_pca_scores.tsv", sep="\t")
        m_ps = r_ps.merge(p_ps, on=["sample", "view"], suffixes=("_r", "_py"))
        self.assertEqual(len(m_ps), len(p_ps))
        for c in (1, 2, 3):
            a = m_ps[f"PC{c}_r"].to_numpy(dtype=float)
            b = m_ps[f"PC{c}_py"].to_numpy(dtype=float)
            direct = float(np.max(np.abs(a - b)))
            flipped = float(np.max(np.abs(a + b)))
            self.assertLess(min(direct, flipped), 1e-4)
        # canonical correlations agree numerically
        r_cca = pd.read_csv(ref / "ref_cca.tsv", sep="\t")
        p_cca = pd.read_csv(self.tables / "cca.tsv", sep="\t")
        m_cca = r_cca.merge(p_cca[["view_pair", "component", "canonical_correlation"]],
                            on=["view_pair", "component"], suffixes=("_r", "_py"))
        self.assertEqual(len(m_cca), len(r_cca))
        self.assertLess(float(np.max(np.abs(m_cca["canonical_correlation_r"]
                                           - m_cca["canonical_correlation_py"]))), 1e-5)

    # ------------------------------------------------------------------ determinism / hygiene
    def test_repeated_runs_byte_identical(self) -> None:
        h1 = _tree_hashes(self.pkg1 / BASE_REL)
        h2 = _tree_hashes(self.pkg2 / BASE_REL)
        self.assertEqual(h1, h2)
        self.assertTrue(any(name.endswith(".pdf") for name in h1))
        self.assertTrue(any(name.endswith(".tsv") for name in h1))

    def test_no_absolute_paths_or_sample_names_in_manifest(self) -> None:
        manifest_text = (self.base / "manifest.json").read_text(encoding="utf-8")
        forbidden = [str(self.pkg1), str(self.pkg2), str(self.tmp), str(Path.home())]
        for token in forbidden:
            self.assertNotIn(token, manifest_text)
        summary_text = json.dumps(self.res1["summary"], ensure_ascii=False)
        for token in forbidden:
            self.assertNotIn(token, summary_text)
        for sample in self.ctx["vst"].columns:
            self.assertNotIn(str(sample), manifest_text)
            self.assertNotIn(str(sample), summary_text)
        for fig in self.res1["figures"]:
            for key in ("png", "pdf"):
                self.assertFalse(fig[key].startswith("/"))
                self.assertNotIn("..", Path(fig[key]).parts)

    # ------------------------------------------------------------------ degradation / single omics
    def test_empty_and_single_sample_degradation(self) -> None:
        empty = run_integration(self.tmp / "empty", {})
        self.assertTrue(empty.get("skipped"))
        self.assertEqual(empty["status"], "skipped")
        self.assertEqual(empty["figures"], [])
        self.assertEqual(empty["tables"], [])

        one = dict(self.ctx)
        sample = self.ctx["vst"].columns[0]
        one["vst"] = self.ctx["vst"].loc[:, [sample]]
        one["normalised"] = one["vst"]
        one["groups"] = pd.Series(["C1"], index=[sample])
        one["samplesheet"] = pd.DataFrame({"sample": [sample], "group": ["C1"]})
        one["observations"] = pd.DataFrame({"sample": [sample], "group": ["C1"]})
        res_one = run_integration(self.tmp / "single_sample", one)
        self.assertTrue(res_one.get("skipped"))
        self.assertEqual(res_one["figures"], [])
        self.assertEqual(res_one["tables"], [])

        single_group = dict(self.ctx)
        samples = list(self.ctx["vst"].columns)
        single_group["groups"] = pd.Series(["C1"] * len(samples), index=samples, name="group")
        single_group["samplesheet"] = pd.DataFrame({"sample": samples, "group": ["C1"] * len(samples)})
        single_group["observations"] = single_group["samplesheet"]
        res_single = run_integration(self.tmp / "single_group", single_group)
        self.assertTrue(res_single.get("skipped"))
        self.assertEqual(res_single["status"], "skipped")
        self.assertEqual(res_single["figures"], [])
        self.assertEqual(res_single["tables"], [])

    def test_transcriptome_only_note_and_figures(self) -> None:
        root = self.tmp / "tx_only"
        root.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(SEED + 5)
        n = 18
        n_genes = 90
        samples = [f"S{i:02d}" for i in range(1, n + 1)]
        truth = np.array([0] * 6 + [1] * 6 + [2] * 6)
        centers = np.array([[2.0, 0.0], [0.0, 2.0], [-2.0, -2.0]])
        latent = centers[truth] + rng.normal(0.0, 0.3, size=(n, 2))
        genes = [f"G{i:03d}" for i in range(1, n_genes + 1)]
        x = rng.normal(8.0, 1.0, size=(n_genes, n))
        for i in range(15):
            x[i] += 1.3 * latent[:, 0] + rng.normal(0.0, 0.4, size=n)
        for i in range(15, 30):
            x[i] += 1.3 * latent[:, 1] + rng.normal(0.0, 0.4, size=n)
        vst = pd.DataFrame(x, index=pd.Index(genes, name="gene_id"), columns=samples)
        gmt = root / "tx_pathways.gmt"
        with gmt.open("w", encoding="utf-8") as handle:
            handle.write("PATH_TX_A\tna\t" + "\t".join(genes[:15]) + "\n")
            handle.write("PATH_TX_B\tna\t" + "\t".join(genes[15:30]) + "\n")
        groups = [f"C{t + 1}" for t in truth]
        tx_ctx = {
            "vst": vst, "normalised": vst,
            "gene_names": pd.Series(genes, index=genes),
            "groups": pd.Series(groups, index=samples, name="group"),
            "samplesheet": pd.DataFrame({"sample": samples, "group": groups}),
            "contrasts": [], "organism": "human", "alpha": 0.05, "lfc_threshold": 1.0,
            "seed": 7, "reproducible": True,
            "gene_sets": {"hallmark": gmt},
        }
        res = run_integration(root / "package", tx_ctx)
        self.assertFalse(res.get("skipped"))
        self.assertGreaterEqual(len(res["figures"]), 10)
        self.assertGreaterEqual(len(res["tables"]), 10)
        summary = res["summary"]
        self.assertTrue(summary["transcriptome_only"])
        self.assertFalse(summary["has_additional_omics"])
        self.assertEqual(summary["omics_note"], SINGLE_OMICS_NOTE)
        self.assertIn(SINGLE_OMICS_NOTE, summary["note"])
        self.assertIn(SINGLE_OMICS_NOTE, summary["detail"])


if __name__ == "__main__":
    unittest.main()
