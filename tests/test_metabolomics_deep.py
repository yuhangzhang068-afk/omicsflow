"""Known-truth, R-reference, determinism and degradation tests for metabolomics_deep."""

from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from omicsflow.metabolomics import run_metabolomics
from omicsflow.metabolomics_deep import run_metabolomics_deep

ROOT = Path(__file__).resolve().parents[1]
R_SCRIPT = ROOT / "scripts" / "references" / "metabolomics_deep_ref.R"


def _make_synthetic(seed: int = 7) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    rng = np.random.default_rng(seed)
    n_bio, n_qc, p = 60, 6, 40
    groups = ["control"] * 30 + ["treated"] * 30
    qc_orders = [1, 13, 26, 39, 51, 64]
    bio_orders = [o for o in range(1, n_bio + n_qc + 1) if o not in qc_orders]
    samples = [f"B{i:02d}" for i in range(n_bio)] + [f"Q{i:02d}" for i in range(n_qc)]
    group_col = groups + ["QC"] * n_qc
    sample_type = ["sample"] * n_bio + ["QC"] * n_qc
    stage_bio = (["T0"] * 10 + ["T1"] * 10 + ["T2"] * 10) * 2
    time_point = stage_bio + ["TIME_QC"] * n_qc
    injection = bio_orders + qc_orders
    latent1 = np.zeros(n_bio + n_qc)
    latent2 = np.zeros(n_bio + n_qc)
    latent1[:n_bio] = rng.normal(0, 0.5, n_bio)
    latent2[:n_bio] = -0.7 * latent1[:n_bio] + rng.normal(0, 0.35, n_bio)
    base = rng.normal(np.log2(1e5), 0.45, p)
    logx = np.zeros((p, n_bio + n_qc))
    for j in range(n_bio + n_qc):
        logx[:, j] = base + rng.normal(0, 0.22, p)
    for k in range(6):
        logx[k, :n_bio] += 1.0 * latent1[:n_bio]
        logx[6 + k, :n_bio] += 1.0 * latent2[:n_bio]
    treated_idx = [i for i in range(n_bio) if groups[i] == "treated"]
    for k in range(4):
        logx[12 + k, treated_idx] += 1.15
    for k in range(4):
        logx[16 + k, treated_idx] -= 1.15
    stage_num = np.array([{"T0": 0.0, "T1": 1.0, "T2": 2.0}.get(s, np.nan) for s in stage_bio])
    for k in (20, 21):
        logx[k, :n_bio] += 0.65 * stage_num
    for k in (22, 23):
        logx[k, :n_bio] -= 0.65 * stage_num
    dose = np.round(np.clip(2.0 * latent2[:n_bio] / 0.5 + rng.normal(0, 0.25, n_bio), -2, 8), 3)
    for j, order in enumerate(qc_orders):
        logx[:, n_bio + j] = base + rng.normal(0, 0.10, p)
    for k in (38, 39):
        for j, order in enumerate(qc_orders):
            logx[k, n_bio + j] += 0.045 * (order - 1)
    raw = 2 ** logx
    miss_mask = rng.random(raw.shape) < 0.02
    raw[miss_mask] = np.nan
    table = pd.DataFrame(raw, columns=samples)
    table.insert(0, "feature_id", [f"M{i:02d}" for i in range(p)])
    obs = pd.DataFrame({
        "sample": samples, "group": group_col, "sample_type": sample_type,
        "injection_order": injection, "time_point": time_point,
        "dose": list(dose) + [0.0] * n_qc,
    })
    classes = ["Fatty acid"] * 12 + ["Amino acid"] * 8 + ["Carbohydrate"] * 4 + ["Nucleotide"] * 8 + ["Other"] * 8
    annotations = pd.DataFrame({
        "feature_id": [f"M{i:02d}" for i in range(p)],
        "class": classes,
        "subclass": ["subA"] * 20 + ["subB"] * 20,
        "pathway": ["Other"] * p,
    })
    annotations.loc[12:15, "pathway"] = "Energy_up"
    annotations.loc[16:19, "pathway"] = "Energy_down"
    pw_rows = []
    for k in range(12, 16):
        pw_rows.append({"feature_id": f"M{k:02d}", "pathway_id": "PW_UP", "pathway_name": "Upregulated pathway"})
    pw_rows.append({"feature_id": "M24", "pathway_id": "PW_UP", "pathway_name": "Upregulated pathway"})
    for k in range(16, 20):
        pw_rows.append({"feature_id": f"M{k:02d}", "pathway_id": "PW_DOWN", "pathway_name": "Downregulated pathway"})
    pw_rows.append({"feature_id": "M25", "pathway_id": "PW_DOWN", "pathway_name": "Downregulated pathway"})
    for k in range(0, 6):
        pw_rows.append({"feature_id": f"M{k:02d}", "pathway_id": "PW_MOD1", "pathway_name": "Module 1 pathway"})
    for k in range(26, 31):
        pw_rows.append({"feature_id": f"M{k:02d}", "pathway_id": "PW_RAND", "pathway_name": "Random pathway"})
    pathways = pd.DataFrame(pw_rows)
    truth = {
        "de_up": [12, 13, 14, 15],
        "de_down": [16, 17, 18, 19],
        "module1": list(range(0, 6)),
        "module2": list(range(6, 12)),
        "stage_up": [20, 21],
        "stage_down": [22, 23],
    }
    return table, obs, annotations, pathways, truth


def _make_small(seed: int = 11, n_bio: int = 12, p: int = 6) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n_bio)]
    groups = ["A"] * (n_bio // 2) + ["B"] * (n_bio - n_bio // 2)
    logx = np.log2(1e5) + rng.normal(0, 0.3, (p, n_bio))
    if p >= 3:
        logx[0, n_bio // 2:] += 1.0
        logx[1, n_bio // 2:] -= 1.0
    if p >= 5:
        logx[2, :] += 0.6 * rng.normal(0, 1, n_bio)
        logx[3, n_bio // 2:] += 0.9
    raw = 2 ** logx
    raw[rng.random(raw.shape) < 0.03] = np.nan
    table = pd.DataFrame(raw, columns=samples)
    table.insert(0, "feature_id", [f"F{i:02d}.iso.{i}" for i in range(p)])
    obs = pd.DataFrame({"sample": samples, "group": groups})
    return table, obs


def _file_digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class SyntheticKnownTruthTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="omicsflow_metadeep_test_"))
        cls.table, cls.obs, cls.annotations, cls.pathways, cls.truth = _make_synthetic()
        cls.table_path = cls._tmp / "table.tsv"
        cls.obs_path = cls._tmp / "observations.tsv"
        cls.ann_path = cls._tmp / "annotations.tsv"
        cls.pw_path = cls._tmp / "pathways.tsv"
        cls.table.to_csv(cls.table_path, sep="\t", index=False)
        cls.obs.to_csv(cls.obs_path, sep="\t", index=False)
        cls.annotations.to_csv(cls.ann_path, sep="\t", index=False)
        cls.pathways.to_csv(cls.pw_path, sep="\t", index=False)
        cls.pkg = cls._tmp / "pkg"
        cls.manifest = run_metabolomics_deep(
            cls.pkg, cls.table_path, cls.obs_path, reference="control", target="treated",
            annotations=cls.ann_path, pathways=cls.pw_path, seed=123, alpha=0.05,
        )
        cls.manifest_file = json.loads((cls.pkg / "0.SupFile" / "metabolomics_deep_manifest.json").read_text(encoding="utf-8"))
        # base delivery for consistency + processed matrix for the independent R reference
        cls.base_stage = cls._tmp / "base_stage"
        try:
            run_metabolomics(
                cls.table_path, cls.obs_path, cls.base_stage, group_column="group",
                reference="control", target="treated", pathways_path=cls.pw_path,
                cv_folds=5, cv_repeats=1, seed=123, alpha=0.05, make_plots=False,
            )
            cls.base_ok = True
        except Exception:  # noqa: BLE001
            cls.base_ok = False
        cls.r_prefix = cls._tmp / "ref"
        cls.r_ok = False
        if shutil.which("Rscript") and R_SCRIPT.is_file() and (cls.base_stage / "processed_matrix.tsv").is_file():
            cp = subprocess.run(
                [
                    "Rscript", str(R_SCRIPT),
                    "--processed", str(cls.base_stage / "processed_matrix.tsv"),
                    "--obs", str(cls.obs_path), "--group-col", "group",
                    "--reference", "control", "--target", "treated",
                    "--out-prefix", str(cls.r_prefix), "--pathways", str(cls.pw_path),
                    "--alpha", "0.05",
                ],
                capture_output=True, text=True, timeout=300,
            )
            cls.r_ok = cp.returncode == 0

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def _read_table(self, level: str, name: str) -> pd.DataFrame:
        return pd.read_csv(self.pkg / level / "tables" / f"{name}.tsv", sep="\t")

    def test_manifest_contract_and_paths(self):
        m = self.manifest
        self.assertEqual(m["family"], "metabolomics_deep")
        self.assertEqual(set(m.keys()), {"family", "figures", "tables", "summary"})
        self.assertEqual(m, self.manifest_file)
        self.assertGreaterEqual(len(m["figures"]), 100)
        self.assertGreaterEqual(len(m["tables"]), 65)
        fig_ids = [f["id"] for f in m["figures"]]
        tab_ids = [t["id"] for t in m["tables"]]
        self.assertEqual(len(fig_ids), len(set(fig_ids)))
        self.assertEqual(len(tab_ids), len(set(tab_ids)))
        png_digests = set()
        stems = set()
        for fig in m["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertFalse(Path(fig["png"]).is_absolute())
            self.assertFalse(Path(fig["pdf"]).is_absolute())
            self.assertEqual(Path(fig["png"]).stem, Path(fig["pdf"]).stem)
            png_path = self.pkg / fig["png"]
            pdf_path = self.pkg / fig["pdf"]
            self.assertTrue(png_path.is_file(), fig["png"])
            self.assertTrue(pdf_path.is_file(), fig["pdf"])
            stem = (Path(fig["png"]).parent.as_posix(), Path(fig["png"]).stem)
            self.assertNotIn(stem, stems)
            stems.add(stem)
            digest = _file_digest(png_path)
            self.assertNotIn(digest, png_digests, f"duplicate PNG content: {fig['id']}")
            png_digests.add(digest)
        for tab in m["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertFalse(Path(tab["path"]).is_absolute())
            self.assertTrue((self.pkg / tab["path"]).is_file())
            self.assertGreater(tab["rows"], 0)
            self.assertGreater(len(tab["columns"]), 0)
        text = json.dumps(m, ensure_ascii=False)
        self.assertNotIn("/Users/", text)
        self.assertNotIn(str(self._tmp), text)
        self.assertEqual(m["summary"]["n_figures"], len(m["figures"]))
        self.assertEqual(m["summary"]["n_tables"], len(m["tables"]))
        self.assertIn("analyses", m["summary"])
        for lvl in ("1.QC/deep", "3.Quant/deep", "4.Differential/deep", "5.Enrichment/deep", "9.Advanced/metabolomics"):
            self.assertTrue((self.pkg / lvl / "readme.txt").is_file())
            self.assertTrue((self.pkg / lvl / "figures").is_dir())
            self.assertTrue((self.pkg / lvl / "tables").is_dir())

    def test_differential_truth_and_columns(self):
        diff = self._read_table("4.Differential/deep", "differential_deep")
        for col in ("feature_id", "log2FC", "pvalue", "qvalue", "significant", "cohen_d",
                    "vip_plsda", "vip_oplsda", "t_statistic", "wilcoxon_p"):
            self.assertIn(col, diff.columns)
        self.assertEqual(len(diff), 40)
        sig = set(diff.loc[diff["significant"], "feature_id"])
        up = {f"M{k:02d}" for k in self.truth["de_up"]}
        down = {f"M{k:02d}" for k in self.truth["de_down"]}
        planted = up | down
        recall = len(sig & planted) / len(planted)
        self.assertGreaterEqual(recall, 0.875)
        # direction correctness for plantings
        for _, row in diff[diff["feature_id"].isin(planted)].iterrows():
            if row["feature_id"] in up:
                self.assertGreater(row["log2FC"], 0.5)
            else:
                self.assertLess(row["log2FC"], -0.5)
        # false positives are limited
        self.assertLessEqual(len(sig - planted), 3)
        self.assertTrue(diff["vip_plsda"].notna().all())
        self.assertTrue(diff["vip_oplsda"].notna().all())
        self.assertTrue(((diff["qvalue"] >= 0) & (diff["qvalue"] <= 1)).all())
        # match base metabolomics differential when base run succeeded
        if self.base_ok and (self.base_stage / "differential_linear.tsv").is_file():
            base = pd.read_csv(self.base_stage / "differential_linear.tsv", sep="\t")
            merged = diff.merge(base, on="feature_id", suffixes=("_deep", "_base"))
            self.assertEqual(len(merged), len(diff))
            self.assertTrue(np.allclose(merged["log2FC_deep"], merged["log2FC_base"], atol=1e-7))
            self.assertTrue(np.allclose(merged["pvalue_deep"], merged["pvalue_base"], rtol=1e-10, atol=1e-12))
            self.assertTrue(np.allclose(merged["qvalue_deep"], merged["qvalue_base"], rtol=1e-10, atol=1e-12))
        sig_tab = self._read_table("4.Differential/deep", "differential_significant")
        self.assertEqual(len(sig_tab), int(diff["significant"].sum()))

    def test_multivariate_truth_and_permutations(self):
        pls = self._read_table("4.Differential/deep", "plsda_metrics").iloc[0]
        ops = self._read_table("4.Differential/deep", "oplsda_metrics").iloc[0]
        self.assertGreaterEqual(float(pls["balanced_accuracy_mean"]), 0.9)
        self.assertGreaterEqual(float(pls["cv_q2"]), 0.5)
        self.assertGreaterEqual(float(pls["r2y"]), 0.75)
        self.assertLessEqual(float(pls["permutation_p_q2"]), 0.05)
        self.assertLessEqual(float(pls["permutation_p_r2y"]), 0.05)
        self.assertGreaterEqual(int(pls["permutation_n"]), 200)
        self.assertEqual(int(ops["n_predictive"]), 1)
        self.assertGreaterEqual(int(ops["n_orthogonal"]), 1)
        self.assertGreaterEqual(float(ops["balanced_accuracy_mean"]), 0.9)
        self.assertGreaterEqual(float(ops["r2y"]), 0.8)
        self.assertGreaterEqual(float(ops["cv_q2"]), 0.5)
        self.assertLessEqual(float(ops["permutation_p_q2"]), 0.05)
        self.assertLessEqual(float(ops["permutation_p_r2y"]), 0.05)
        self.assertIn("OPLS", str(ops["method"]))
        self.assertIn("PLS", str(pls["method"]))
        # permutation tables have >=200 rows and finite null values
        for name in ("plsda_permutation", "oplsda_permutation"):
            perm = self._read_table("4.Differential/deep", name)
            self.assertGreaterEqual(len(perm), 200)
            self.assertTrue(np.isfinite(perm["r2y_perm"].astype(float)).sum() > 150)
            self.assertTrue(np.isfinite(perm["q2_perm"].astype(float)).sum() > 150)
        # OPLS predictive score separates groups in-sample
        sc = self._read_table("4.Differential/deep", "oplsda_scores")
        ref_vals = sc.loc[sc["group"] == "control", "predictive_score"].astype(float)
        tgt_vals = sc.loc[sc["group"] == "treated", "predictive_score"].astype(float)
        self.assertGreaterEqual(abs(float(tgt_vals.mean() - ref_vals.mean())), 2.0)
        self.assertEqual(len(self._read_table("4.Differential/deep", "plsda_scores")), 60)
        self.assertEqual(len(self._read_table("4.Differential/deep", "oplsda_scores")), 60)
        self.assertEqual(len(self._read_table("4.Differential/deep", "plsda_vip")), 40)
        self.assertEqual(len(self._read_table("4.Differential/deep", "oplsda_vip")), 40)

    def test_roc_evaluation(self):
        roc = self._read_table("9.Advanced/metabolomics", "roc_metrics")
        models = set(roc["model"])
        for expected in ("PLS-DA", "OPLS-DA", "Top metabolite", "Logistic top5"):
            self.assertIn(expected, models)
        self.assertTrue((roc["auc"].astype(float) >= 0.85).all(), roc[["model", "auc"]])
        self.assertTrue((roc["average_precision"].astype(float) >= 0.85).all())
        self.assertTrue(roc["note"].astype(str).str.contains("exploratory").all())
        oof = self._read_table("9.Advanced/metabolomics", "roc_oof_predictions")
        self.assertEqual(len(oof), 60)
        for col in ("plsda_oof", "oplsda_oof", "top_metabolite_oof", "logistic_top5_oof"):
            self.assertIn(col, oof.columns)
            self.assertTrue(oof[col].notna().all())
        self.assertGreater(len(self._read_table("9.Advanced/metabolomics", "roc_curve_data")), 10)
        self.assertGreater(len(self._read_table("9.Advanced/metabolomics", "precision_recall_data")), 10)
        readme = (self.pkg / "9.Advanced/metabolomics/readme.txt").read_text(encoding="utf-8")
        self.assertIn("exploratory", readme.lower())

    def test_annotation_pathway_and_gsea(self):
        ann_status = self._read_table("3.Quant/deep", "annotation_status").iloc[0]
        self.assertEqual(ann_status["status"], "AVAILABLE")
        self.assertAlmostEqual(float(ann_status["coverage_class_pct"]), 100.0, delta=0.01)
        cls = self._read_table("3.Quant/deep", "annotation_class_summary")
        self.assertEqual(int(cls["n_features"].sum()), 40)
        self.assertEqual(set(cls["class"]), {"Fatty acid", "Amino acid", "Carbohydrate", "Nucleotide", "Other"})
        ann_tab = self._read_table("3.Quant/deep", "metabolite_annotation")
        self.assertEqual(len(ann_tab), 40)
        self.assertTrue(ann_tab["annotated"].all())
        fig_ids = {f["id"].rsplit(".", 1)[-1] for f in self.manifest["figures"]}
        self.assertIn("annotation_class_pie", fig_ids)
        self.assertIn("annotation_class_bar", fig_ids)
        self.assertIn("annotation_pathway_bar", fig_ids)
        diff = self._read_table("4.Differential/deep", "differential_deep")
        sig = set(diff.loc[diff["significant"], "feature_id"])
        pe = self._read_table("5.Enrichment/deep", "pathway_enrichment")
        pe_idx = pe.set_index("pathway_id")
        for pid, planted in (("PW_UP", {f"M{k:02d}" for k in self.truth["de_up"]}),
                             ("PW_DOWN", {f"M{k:02d}" for k in self.truth["de_down"]})):
            self.assertIn(pid, pe_idx.index)
            row = pe_idx.loc[pid]
            self.assertTrue(bool(row["significant"]))
            self.assertLess(float(row["qvalue"]), 0.05)
            self.assertGreaterEqual(int(row["n_significant_in_pathway"]), 4)
            # independent hypergeometric expectation
            N, M, n, k = 40, 5, len(sig), int(row["n_significant_in_pathway"])
            expected_p = float(hypergeom.sf(k - 1, N, M, n)) if n > 0 else 1.0
            self.assertAlmostEqual(float(row["pvalue"]), expected_p, places=10)
        self.assertGreaterEqual(len(pe[pe["significant"]]), 2)
        gs = self._read_table("5.Enrichment/deep", "gsea_results").set_index("pathway_id")
        self.assertEqual(gs.loc["PW_UP", "direction"], "enriched_up")
        self.assertEqual(gs.loc["PW_DOWN", "direction"], "enriched_down")
        self.assertLess(float(gs.loc["PW_UP", "pvalue"]), 0.05)
        self.assertLess(float(gs.loc["PW_DOWN", "pvalue"]), 0.05)
        self.assertGreater(float(gs.loc["PW_UP", "nes"]), 1.0)
        self.assertLess(float(gs.loc["PW_DOWN", "nes"]), -1.0)
        self.assertGreater(len(self._read_table("5.Enrichment/deep", "gsea_running_scores")), 20)
        kegg = self._read_table("5.Enrichment/deep", "kegg_network_status").iloc[0]
        self.assertIn("DISABLED", str(kegg["status"]))
        self.assertFalse(bool(kegg["generated"]))
        self.assertNotIn("kegg_network", {f["id"].rsplit(".", 1)[-1] for f in self.manifest["figures"]})

    def test_kmeans_stage_correlation_modules(self):
        km = self._read_table("9.Advanced/metabolomics", "kmeans_selection")
        self.assertEqual(sorted(km["k"].astype(int).tolist()), [2, 3, 4])
        self.assertEqual(int(km["selected"].astype(bool).sum()), 1)
        members = self._read_table("9.Advanced/metabolomics", "kmeans_members")
        self.assertEqual(len(members), 40)
        for k in (2, 3, 4):
            cdf = self._read_table("9.Advanced/metabolomics", f"kmeans_centers_k{k}")
            self.assertEqual(len(cdf), k)
        sil = self._read_table("9.Advanced/metabolomics", "kmeans_silhouette")
        self.assertTrue(sil["silhouette"].notna().all())
        # stage metadata
        st = self._read_table("9.Advanced/metabolomics", "stage_specific_metabolites")
        self.assertEqual(st["analysis_mode"].iloc[0], "stage_metadata")
        self.assertEqual(st["stage_column"].iloc[0], "time_point")
        planted_stage = {f"M{k:02d}": ("T2" if k in self.truth["stage_up"] else "T0") for k in self.truth["stage_up"] + self.truth["stage_down"]}
        hits = 0
        for fid, peak in planted_stage.items():
            row = st[st["feature_id"] == fid]
            self.assertEqual(len(row), 1)
            if bool(row["significant"].iloc[0]) and row["peak_stage"].iloc[0] == peak:
                hits += 1
        self.assertGreaterEqual(hits, 3)
        # correlations: module1 positive within, module2 positive within, cross negative
        cp = self._read_table("9.Advanced/metabolomics", "correlation_pairs")
        m1 = {f"M{k:02d}" for k in self.truth["module1"]}
        m2 = {f"M{k:02d}" for k in self.truth["module2"]}
        w1 = cp[(cp["feature_a"].isin(m1)) & (cp["feature_b"].isin(m1))]["pearson_r"].astype(float)
        w2 = cp[(cp["feature_a"].isin(m2)) & (cp["feature_b"].isin(m2))]["pearson_r"].astype(float)
        cross = cp[((cp["feature_a"].isin(m1)) & (cp["feature_b"].isin(m2))) |
                   ((cp["feature_a"].isin(m2)) & (cp["feature_b"].isin(m1)))]["pearson_r"].astype(float)
        self.assertGreater(len(w1), 10)
        self.assertGreater(float(w1.mean()), 0.4)
        self.assertGreater(float(w2.mean()), 0.4)
        self.assertLess(float(cross.mean()), -0.2)
        self.assertTrue(pd.read_csv(self.pkg / "9.Advanced/metabolomics/tables/correlation_pearson.tsv", sep="\t").shape[0] == 40)
        sig_pairs = self._read_table("9.Advanced/metabolomics", "correlation_significant_pairs")
        self.assertGreater(len(sig_pairs), 10)
        self.assertGreater(len(self._read_table("9.Advanced/metabolomics", "chord_pairs")), 5)
        self.assertGreater(len(self._read_table("9.Advanced/metabolomics", "network_edges")), 5)
        # metadata association
        assoc = self._read_table("9.Advanced/metabolomics", "metabolite_metadata_association")
        self.assertTrue({"group", "dose", "time_point", "injection_order"} <= set(assoc["metadata_column"]))
        dose_sig = assoc[(assoc["metadata_column"] == "dose") & (assoc["significant"].astype(bool))]
        self.assertGreaterEqual(len(set(dose_sig["feature_id"]) & m2), 4)
        dose_rows = assoc[(assoc["metadata_column"] == "dose") & (assoc["feature_id"].isin(m2))]
        self.assertGreater(float(dose_rows["statistic"].astype(float).mean()), 0.2)
        group_de = assoc[(assoc["metadata_column"] == "group") & (assoc["feature_id"].isin({f"M{k:02d}" for k in self.truth["de_up"]}))]
        self.assertTrue((group_de["significant"].astype(bool)).all())
        self.assertTrue((group_de["signed_score"].astype(float) > 0).all())
        # WGCNA-style modules
        mod_members = self._read_table("9.Advanced/metabolomics", "wgcna_module_members")
        self.assertEqual(len(mod_members), 40)
        self.assertGreaterEqual(mod_members["module"].nunique(), 2)
        mods = self._read_table("9.Advanced/metabolomics", "wgcna_module_summary")
        self.assertEqual(len(mods), mod_members["module"].nunique())
        self.assertIn("co-expression", " ".join(mods["method"].astype(str)).lower())
        trait = self._read_table("9.Advanced/metabolomics", "wgcna_module_trait_correlation")
        self.assertIn("group", " ".join(trait["trait"].astype(str)))
        self.assertTrue(trait["qvalue"].notna().all())
        eig = self._read_table("9.Advanced/metabolomics", "wgcna_module_eigengenes")
        self.assertEqual(len(eig), 60)
        for fname in ("module_dendrogram", "module_eigengene_heatmap", "module_trait_heatmap",
                      "module_eigengene_group_boxplot", "module_trait_scatter", "module_membership_bar"):
            self.assertIn(fname, {f["id"].rsplit(".", 1)[-1] for f in self.manifest["figures"]})

    def test_r_reference_matches(self):
        if not self.r_ok:
            self.skipTest("Rscript or base processed matrix unavailable")
        diff = self._read_table("4.Differential/deep", "differential_deep")
        rlin = pd.read_csv(str(self.r_prefix) + "_linear.tsv", sep="\t")
        merged = diff.merge(rlin, on="feature_id", suffixes=("_deep", "_r"))
        self.assertEqual(len(merged), len(diff))
        self.assertTrue(np.allclose(merged["log2FC_deep"], merged["log2FC_r"], atol=1e-5))
        self.assertTrue(np.allclose(merged["pvalue_deep"], merged["pvalue_r"], rtol=1e-5, atol=1e-10))
        self.assertTrue(np.allclose(merged["qvalue_deep"], merged["qvalue_r"], rtol=1e-5, atol=1e-10))
        # PCA score correlation (allow sign/scale differences from sd vs ddof=0)
        rpca = pd.read_csv(str(self.r_prefix) + "_pca_scores.tsv", sep="\t")
        dpca = self._read_table("4.Differential/deep", "pca_scores")
        merged = dpca.merge(rpca, on="sample", suffixes=("_deep", "_r"))
        self.assertEqual(len(merged), 60)
        for pc in ("PC1", "PC2", "PC3"):
            corr = abs(float(np.corrcoef(merged[f"{pc}_deep"], merged[f"{pc}_r"])[0, 1]))
            self.assertGreaterEqual(corr, 0.999, f"{pc} correlation {corr}")
        rvar = pd.read_csv(str(self.r_prefix) + "_pca_variance.tsv", sep="\t")
        dvar = self._read_table("4.Differential/deep", "pca_variance")
        self.assertTrue(np.allclose(dvar["variance_explained"].astype(float).to_numpy()[:5],
                                    rvar["variance_explained"].astype(float).to_numpy()[:5], atol=1e-6))
        # correlations
        rcor = pd.read_csv(str(self.r_prefix) + "_correlations.tsv", sep="\t")
        dcor = self._read_table("9.Advanced/metabolomics", "correlation_pairs")
        merged = dcor.merge(rcor, on=["feature_a", "feature_b"], suffixes=("_deep", "_r"))
        self.assertEqual(len(merged), len(dcor))
        self.assertTrue(np.allclose(merged["pearson_r_deep"], merged["pearson_r_r"], atol=1e-6))
        self.assertTrue(np.allclose(merged["pearson_p_deep"], merged["pearson_p_r"], rtol=1e-4, atol=1e-10))
        self.assertTrue(np.allclose(merged["spearman_rho_deep"], merged["spearman_rho_r"], atol=1e-6))
        self.assertTrue(np.allclose(merged["spearman_p_deep"], merged["spearman_p_r"], rtol=1e-4, atol=1e-10))
        # enrichment p values
        if (Path(str(self.r_prefix) + "_enrichment.tsv")).is_file():
            renr = pd.read_csv(str(self.r_prefix) + "_enrichment.tsv", sep="\t")
            denr = self._read_table("5.Enrichment/deep", "pathway_enrichment")
            merged = denr.merge(renr, on="pathway_id", suffixes=("_deep", "_r"))
            self.assertEqual(len(merged), len(denr))
            self.assertTrue(np.allclose(merged["pvalue_deep"], merged["pvalue_r"], atol=1e-9))
            self.assertTrue(np.allclose(merged["qvalue_deep"], merged["qvalue_r"], atol=1e-9))
        # decomposition file exists (ropls or base SVD) and fallback works explicitly
        decomp_path = Path(str(self.r_prefix) + "_decomposition_scores.tsv")
        self.assertTrue(decomp_path.is_file())
        decomp = pd.read_csv(decomp_path, sep="\t")
        self.assertEqual(len(decomp), 60)
        self.assertIn(str(decomp["method"].iloc[0]), {"ropls_opls", "base_svd"})
        self.assertTrue(np.isfinite(decomp.iloc[:, 2].astype(float)).all())
        if shutil.which("Rscript"):
            prefix2 = self._tmp / "ref_svd"
            cp = subprocess.run(
                [
                    "Rscript", str(R_SCRIPT),
                    "--processed", str(self.base_stage / "processed_matrix.tsv"),
                    "--obs", str(self.obs_path), "--group-col", "group",
                    "--reference", "control", "--target", "treated",
                    "--out-prefix", str(prefix2), "--no-optional",
                ],
                capture_output=True, text=True, timeout=300,
            )
            self.assertEqual(cp.returncode, 0, cp.stderr[-500:])
            decomp2 = pd.read_csv(str(prefix2) + "_decomposition_scores.tsv", sep="\t")
            self.assertEqual(str(decomp2["method"].iloc[0]), "base_svd")


class DeterminismAndDegradationTest(unittest.TestCase):
    def test_byte_identical_repeat(self):
        with tempfile.TemporaryDirectory(prefix="omicsflow_metadeep_repeat_") as tmp:
            tmp = Path(tmp)
            table, obs = _make_small(seed=11, n_bio=12, p=4)
            table_path = tmp / "table.tsv"
            obs_path = tmp / "obs.tsv"
            table.to_csv(table_path, sep="\t", index=False)
            obs.to_csv(obs_path, sep="\t", index=False)
            pkg1 = tmp / "pkg1"
            pkg2 = tmp / "pkg2"
            m1 = run_metabolomics_deep(pkg1, table_path, obs_path, reference="A", target="B", seed=123)
            m2 = run_metabolomics_deep(pkg2, table_path, obs_path, reference="A", target="B", seed=123)
            self.assertEqual(m1, m2)
            self.assertEqual(m1["summary"]["n_figures"], len(m1["figures"]))
            self.assertEqual(m1["summary"]["level_errors"], {})
            mf1 = pkg1 / "0.SupFile/metabolomics_deep_manifest.json"
            mf2 = pkg2 / "0.SupFile/metabolomics_deep_manifest.json"
            self.assertEqual(_file_digest(mf1), _file_digest(mf2))
            figs = m1["figures"]
            tabs = m1["tables"]
            self.assertGreater(len(figs), 20)
            self.assertGreater(len(tabs), 30)
            fig_paths = {fig["png"] for fig in figs}
            self.assertEqual(len(fig_paths), len(figs), "figure filenames collided")
            for fig in figs:
                for ext in ("png", "pdf"):
                    p1, p2 = pkg1 / fig[ext], pkg2 / fig[ext]
                    self.assertTrue(p1.is_file())
                    self.assertEqual(_file_digest(p1), _file_digest(p2), f"{fig['id']} {ext} bytes differ")
            for tab in tabs:
                p1, p2 = pkg1 / tab["path"], pkg2 / tab["path"]
                self.assertTrue(p1.is_file())
                self.assertEqual(_file_digest(p1), _file_digest(p2), f"{tab['id']} bytes differ")

    def test_no_annotation_is_honest_not_applicable(self):
        with tempfile.TemporaryDirectory(prefix="omicsflow_metadeep_noann_") as tmp:
            tmp = Path(tmp)
            table, obs = _make_small(seed=13, n_bio=12, p=4)
            table_path, obs_path = tmp / "table.tsv", tmp / "obs.tsv"
            table.to_csv(table_path, sep="\t", index=False)
            obs.to_csv(obs_path, sep="\t", index=False)
            pkg = tmp / "pkg"
            m = run_metabolomics_deep(pkg, table_path, obs_path, reference="A", target="B", seed=123)
            self.assertEqual(m["summary"]["analyses"]["annotation"], "NOT_APPLICABLE")
            status = pd.read_csv(pkg / "3.Quant/deep/tables/annotation_status.tsv", sep="\t").iloc[0]
            self.assertEqual(status["status"], "NOT_APPLICABLE")
            ann = pd.read_csv(pkg / "3.Quant/deep/tables/metabolite_annotation.tsv", sep="\t")
            self.assertIn("NOT_APPLICABLE", set(ann["status"].astype(str)))
            fig_names = {f["id"].rsplit(".", 1)[-1] for f in m["figures"]}
            self.assertNotIn("annotation_class_pie", fig_names)
            self.assertNotIn("annotation_pathway_bar", fig_names)
            self.assertIn("annotation_coverage_plot", fig_names)
            self.assertTrue((pkg / "3.Quant/deep/NOT_APPLICABLE.txt").is_file())
            self.assertEqual(m["summary"]["analyses"]["pathway_enrichment"], "NOT_APPLICABLE")
            self.assertEqual(m["summary"]["analyses"]["gsea"], "NOT_APPLICABLE")
            kegg = pd.read_csv(pkg / "5.Enrichment/deep/tables/kegg_network_status.tsv", sep="\t").iloc[0]
            self.assertIn("DISABLED", str(kegg["status"]))
            pe = pd.read_csv(pkg / "5.Enrichment/deep/tables/pathway_enrichment.tsv", sep="\t").iloc[0]
            self.assertEqual(pe["status"], "NOT_APPLICABLE")
            # no KEGG / pathway figures fabricated
            self.assertNotIn("kegg_network", fig_names)
            self.assertNotIn("pathway_enrichment_bar", fig_names)
            self.assertNotIn("gsea_running_plot", fig_names)

    def test_single_group_and_few_features_degrade(self):
        with tempfile.TemporaryDirectory(prefix="omicsflow_metadeep_edge_") as tmp:
            tmp = Path(tmp)
            # single group
            table, obs = _make_small(seed=17, n_bio=10, p=5)
            obs["group"] = "only_one"
            t1, o1 = tmp / "t1.tsv", tmp / "o1.tsv"
            table.to_csv(t1, sep="\t", index=False)
            obs.to_csv(o1, sep="\t", index=False)
            pkg1 = tmp / "pkg_single"
            m1 = run_metabolomics_deep(pkg1, t1, o1, reference=None, target=None, seed=123)
            self.assertEqual(m1["family"], "metabolomics_deep")
            self.assertTrue((pkg1 / "0.SupFile/metabolomics_deep_manifest.json").is_file())
            for name in ("differential", "plsda", "oplsda", "roc"):
                self.assertEqual(m1["summary"]["analyses"][name], "NOT_APPLICABLE", name)
            self.assertEqual(m1["summary"]["level_errors"], {})
            for fig in m1["figures"]:
                self.assertTrue((pkg1 / fig["png"]).is_file())
            # few features, two groups each 4 samples
            small_table, small_obs = _make_small(seed=19, n_bio=8, p=2)
            t2, o2 = tmp / "t2.tsv", tmp / "o2.tsv"
            small_table.to_csv(t2, sep="\t", index=False)
            small_obs.to_csv(o2, sep="\t", index=False)
            pkg2 = tmp / "pkg_few"
            m2 = run_metabolomics_deep(pkg2, t2, o2, reference="A", target="B", seed=123)
            self.assertEqual(m2["family"], "metabolomics_deep")
            self.assertEqual(m2["summary"]["level_errors"], {})
            self.assertTrue((pkg2 / "0.SupFile/metabolomics_deep_manifest.json").is_file())
            for tab in m2["tables"]:
                self.assertTrue((pkg2 / tab["path"]).is_file())
            readme = (pkg2 / "4.Differential/deep/readme.txt").read_text(encoding="utf-8")
            self.assertTrue(len(readme) > 50)

    def test_empty_input_degrades_without_crash(self):
        with tempfile.TemporaryDirectory(prefix="omicsflow_metadeep_empty_") as tmp:
            tmp = Path(tmp)
            empty_table = tmp / "empty.tsv"
            empty_table.write_text("feature_id\tS1\n", encoding="utf-8")
            obs = pd.DataFrame({"sample": ["S1", "S2"], "group": ["A", "B"]})
            obs_path = tmp / "obs.tsv"
            obs.to_csv(obs_path, sep="\t", index=False)
            pkg = tmp / "pkg"
            m = run_metabolomics_deep(pkg, empty_table, obs_path, reference="A", target="B")
            self.assertEqual(m["family"], "metabolomics_deep")
            self.assertEqual(m["figures"], [])
            self.assertEqual(m["tables"], [])
            self.assertEqual(m["summary"]["status"], "NOT_APPLICABLE")
            self.assertTrue((pkg / "0.SupFile/metabolomics_deep_manifest.json").is_file())
            self.assertTrue((pkg / "1.QC/deep/readme.txt").is_file())
            self.assertNotIn(str(tmp), json.dumps(m, ensure_ascii=False))

    def test_reuse_existing_processed_and_differential(self):
        with tempfile.TemporaryDirectory(prefix="omicsflow_metadeep_reuse_") as tmp:
            tmp = Path(tmp)
            table, obs = _make_small(seed=23, n_bio=12, p=5)
            tpath, opath = tmp / "table.tsv", tmp / "obs.tsv"
            table.to_csv(tpath, sep="\t", index=False)
            obs.to_csv(opath, sep="\t", index=False)
            base_stage = tmp / "base_stage"
            run_metabolomics(
                tpath, opath, base_stage, group_column="group", reference="A", target="B",
                cv_folds=5, cv_repeats=1, seed=123, alpha=0.05, make_plots=False,
            )
            pkg = tmp / "pkg"
            (pkg / "3.Quant").mkdir(parents=True, exist_ok=True)
            (pkg / "4.Differential").mkdir(parents=True, exist_ok=True)
            shutil.copy2(base_stage / "processed_matrix.tsv", pkg / "3.Quant/processed_matrix.tsv")
            shutil.copy2(base_stage / "differential_linear.tsv", pkg / "4.Differential/differential_linear.tsv")
            if (base_stage / "metabolomics.json").is_file():
                shutil.copy2(base_stage / "metabolomics.json", pkg / "4.Differential/metabolomics.json")
            m = run_metabolomics_deep(pkg, tpath, opath, reference="A", target="B", seed=123, alpha=0.05)
            self.assertTrue(m["summary"]["consistency"]["processed_matrix_reused"])
            self.assertTrue(m["summary"]["consistency"]["differential_linear_reused"])
            self.assertEqual(m["summary"]["level_errors"], {})
            deep = pd.read_csv(pkg / "4.Differential/deep/tables/differential_deep.tsv", sep="\t")
            existing = pd.read_csv(base_stage / "differential_linear.tsv", sep="\t")
            merged = deep.merge(existing, on="feature_id", suffixes=("_deep", "_existing"))
            self.assertEqual(len(merged), len(deep))
            self.assertTrue(np.allclose(merged["log2FC_deep"], merged["log2FC_existing"], atol=1e-9))
            self.assertTrue(np.allclose(merged["pvalue_deep"], merged["pvalue_existing"], rtol=1e-10, atol=1e-12))
            self.assertTrue(np.allclose(merged["qvalue_deep"], merged["qvalue_existing"], rtol=1e-10, atol=1e-12))
            # PLS-DA metrics should agree with base metabolomics.json when present
            if (base_stage / "metabolomics.json").is_file():
                base_json = json.loads((base_stage / "metabolomics.json").read_text(encoding="utf-8"))
                ex = base_json.get("plsda") or {}
                if "balanced_accuracy_mean" in ex:
                    pls = pd.read_csv(pkg / "4.Differential/deep/tables/plsda_metrics.tsv", sep="\t").iloc[0]
                    self.assertAlmostEqual(float(pls["balanced_accuracy_mean"]), float(ex["balanced_accuracy_mean"]), places=4)
                    self.assertAlmostEqual(float(pls["cv_q2"]), float(ex["cv_q2"]), places=4)


if __name__ == "__main__":
    unittest.main()
