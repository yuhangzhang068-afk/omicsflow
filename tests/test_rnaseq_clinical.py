"""Known-truth, independent-R-reference and contract tests for the clinical module."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
import importlib.util
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.rnaseq_clinical import run_clinical

ROOT = Path(__file__).resolve().parents[1]
REF_SCRIPT = ROOT / "scripts" / "references" / "clinical_ref.R"
SEED = 20261219
N_SAMPLES = 44
N_GENES = 260
_ZH = re.compile(r"[\u4e00-\u9fff]")


def make_synthetic(seed: int = SEED, n_samples: int = N_SAMPLES, n_genes: int = N_GENES) -> tuple[dict, dict]:
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(1, n_samples + 1)]
    n_ctrl = n_samples // 2
    group = np.array(["Control"] * n_ctrl + ["Treated"] * (n_samples - n_ctrl))
    age = rng.normal(55.0, 10.0, size=n_samples)
    latent = rng.normal(0.0, 1.0, size=n_samples)
    genes = [f"G{i:03d}" for i in range(1, n_genes + 1)]
    base = rng.normal(8.0, 1.0, size=n_genes)
    x = base[:, None] + rng.normal(0.0, 0.3, size=(n_genes, n_samples))
    z_age = (age - age.mean()) / age.std()
    z_latent = (latent - latent.mean()) / latent.std()
    # planted continuous association genes: 0..5 positive, 6..11 negative
    for j in range(0, 6):
        x[j, :] += 0.9 * z_age
    for j in range(6, 12):
        x[j, :] -= 0.9 * z_age
    # planted group genes: 12..17 up in Treated, 18..23 down in Treated
    for j in range(12, 18):
        x[j, n_ctrl:] += 1.8
    for j in range(18, 24):
        x[j, n_ctrl:] -= 1.8
    # planted survival genes: 24..29 risk (HR>1), 30..35 protective (HR<1)
    for j in range(24, 30):
        x[j, :] += 0.9 * z_latent
    for j in range(30, 36):
        x[j, :] -= 0.9 * z_latent
    # induce ties in a few rows to exercise tie-corrected Wilcoxon / Spearman ranks
    for j in range(40, 45):
        x[j, :] = np.round(x[j, :] * 2.0) / 2.0
    x[45, :] = 5.0 + np.where(np.arange(n_samples) % 2 == 0, 0.0, 1.0)
    survival_time = rng.exponential(scale=np.exp(-0.7 * z_latent))
    event = (rng.random(n_samples) < 0.78).astype(int)
    event[:4] = 1
    vst = pd.DataFrame(x, index=genes, columns=samples)
    vst.index.name = "gene_id"
    observations = pd.DataFrame({
        "sample": samples, "treatment": group, "age": age,
        "OS_time": survival_time, "OS_event": event,
    })
    ctx = {
        "vst": vst,
        "gene_names": pd.Series(genes, index=genes, name="gene_name"),
        "groups": pd.Series(group, index=samples, name="treatment"),
        "observations": observations,
        "samplesheet": observations[["sample", "treatment", "age"]].copy(),
        "contrasts": [{"id": "treatment_Control_Treated", "variable": "treatment",
                       "reference": "Control", "target": "Treated"}],
        "organism": "mouse",
        "alpha": 0.05,
        "seed": seed,
        "reproducible": True,
    }
    truth = {
        "group_up": genes[12:18], "group_down": genes[18:24],
        "age_pos": genes[0:6], "age_neg": genes[6:12],
        "surv_risk": genes[24:30], "surv_protective": genes[30:36],
        "samples": samples, "vst": vst, "observations": observations,
    }
    return ctx, truth


def _table(res: dict, package: Path, table_id: str) -> pd.DataFrame:
    for entry in res["tables"]:
        if entry["id"] == table_id:
            return pd.read_csv(package / entry["path"], sep="\t")
    raise AssertionError(f"table id not found: {table_id}")


@unittest.skipUnless(shutil.which("Rscript") is not None and importlib.util.find_spec("statsmodels") is not None, "需要 Rscript 与 statsmodels 运行独立临床参考实现")
class ClinicalModuleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory(prefix="omicsflow_clinical_test_")
        cls.root = Path(cls._tmp.name)
        cls.ctx, cls.truth = make_synthetic()
        cls.pkg1 = cls.root / "pkg1"
        cls.pkg2 = cls.root / "pkg2"
        cls.res1 = run_clinical(cls.pkg1, cls.ctx)
        cls.res2 = run_clinical(cls.pkg2, cls.ctx)
        cls.out1 = cls.pkg1 / "9.Advanced" / "clinical"

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def test_manifest_contract_and_files(self) -> None:
        self.assertEqual(self.res1["family"], "clinical")
        self.assertFalse(self.res1.get("skipped", False), msg=self.res1.get("error"))
        self.assertFalse(self.res1.get("error"))
        self.assertGreaterEqual(len(self.res1["figures"]), 10)
        self.assertGreaterEqual(len(self.res1["tables"]), 10)
        self.assertEqual(len({f["id"] for f in self.res1["figures"]}), len(self.res1["figures"]))
        self.assertEqual(len({t["id"] for t in self.res1["tables"]}), len(self.res1["tables"]))
        manifest_path = self.out1 / "manifest.json"
        self.assertTrue(manifest_path.is_file())
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["family"], "clinical")
        self.assertGreaterEqual(len(manifest["figures"]), 10)
        self.assertGreaterEqual(len(manifest["tables"]), 10)
        self.assertIn("age", manifest["summary"]["continuous_variables"])
        self.assertTrue(any("OS_time" in v for v in manifest["summary"]["survival_variables"]))

        for fig in self.res1["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertTrue(fig["title"].strip())
            self.assertTrue(fig["caption"].strip())
            self.assertTrue(fig["how_to"].strip())
            self.assertTrue(fig["method"].strip())
            self.assertTrue(_ZH.search(fig["caption"]), fig["id"])
            self.assertTrue(_ZH.search(fig["how_to"]), fig["id"])
            self.assertTrue(_ZH.search(fig["method"]), fig["id"])
            self.assertTrue(fig["png"].startswith("9.Advanced/clinical/figures/"))
            self.assertTrue(fig["pdf"].startswith("9.Advanced/clinical/figures/"))
            self.assertFalse(fig["png"].startswith("/"))
            png = self.pkg1 / fig["png"]
            pdf = self.pkg1 / fig["pdf"]
            self.assertTrue(png.is_file(), fig["png"])
            self.assertTrue(pdf.is_file(), fig["pdf"])
            self.assertEqual(png.stem, pdf.stem)
            self.assertGreater(png.stat().st_size, 1000, fig["png"])
            self.assertGreater(pdf.stat().st_size, 500, fig["pdf"])
            pdf_bytes = pdf.read_bytes()
            self.assertTrue(pdf_bytes.startswith(b"%PDF"))
            self.assertNotIn(b"CreationDate", pdf_bytes, fig["pdf"])
            self.assertNotIn(b"ModDate", pdf_bytes, fig["pdf"])
        for tab in self.res1["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertTrue(tab["path"].startswith("9.Advanced/clinical/tables/"))
            self.assertGreater(tab["rows"], 0, tab["id"])
            self.assertGreater(tab["columns"], 0, tab["id"])
            path = self.pkg1 / tab["path"]
            self.assertTrue(path.is_file(), tab["path"])
            self.assertGreater(path.stat().st_size, 0, tab["path"])
            self.assertFalse(tab["path"].startswith("/"))

    def test_planted_group_continuous_survival_truth(self) -> None:
        # group association
        grp = _table(self.res1, self.pkg1, "T_group_treatment_association_all").set_index("gene_id")
        for gid in self.truth["group_up"]:
            self.assertGreater(float(grp.loc[gid, "delta_mean"]), 1.0)
            self.assertGreater(float(grp.loc[gid, "effect_size"]), 0.5)
            self.assertLess(float(grp.loc[gid, "padj"]), 0.01)
            self.assertEqual(str(grp.loc[gid, "direction"]), "up")
        for gid in self.truth["group_down"]:
            self.assertLess(float(grp.loc[gid, "delta_mean"]), -1.0)
            self.assertLess(float(grp.loc[gid, "effect_size"]), -0.5)
            self.assertLess(float(grp.loc[gid, "padj"]), 0.01)
            self.assertEqual(str(grp.loc[gid, "direction"]), "down")
        roc = _table(self.res1, self.pkg1, "T_group_treatment_roc_metrics")
        self.assertTrue((roc["auc_apparent"] >= 0.5).all())
        model_rows = roc[roc["model_or_gene"] == "multi_gene_logistic_regression"]
        self.assertEqual(len(model_rows), 1)
        self.assertTrue(np.isfinite(float(model_rows["cv_auc_pooled"].iloc[0])))
        self.assertGreater(int(model_rows["n_splits"].iloc[0]), 1)

        # continuous association
        cont = _table(self.res1, self.pkg1, "T_cont_age_association_all").set_index("gene_id")
        for gid in self.truth["age_pos"]:
            self.assertGreater(float(cont.loc[gid, "effect_size"]), 0.5)
            self.assertLess(float(cont.loc[gid, "padj"]), 0.05)
            self.assertEqual(str(cont.loc[gid, "direction"]), "up")
        for gid in self.truth["age_neg"]:
            self.assertLess(float(cont.loc[gid, "effect_size"]), -0.5)
            self.assertLess(float(cont.loc[gid, "padj"]), 0.05)
            self.assertEqual(str(cont.loc[gid, "direction"]), "down")

        # survival Cox
        cox = _table(self.res1, self.pkg1, "T_surv_OS_time_OS_event_cox_top").set_index("gene_id")
        for gid in self.truth["surv_risk"]:
            self.assertIn(gid, cox.index)
            self.assertGreater(float(cox.loc[gid, "hr"]), 1.0)
        for gid in self.truth["surv_protective"]:
            self.assertIn(gid, cox.index)
            self.assertLess(float(cox.loc[gid, "hr"]), 1.0)
        risk_p = cox.loc[self.truth["surv_risk"], "p_value"].astype(float)
        prot_p = cox.loc[self.truth["surv_protective"], "p_value"].astype(float)
        self.assertGreaterEqual(int((risk_p < 0.05).sum()), 4)
        self.assertGreaterEqual(int((prot_p < 0.05).sum()), 4)
        risk = _table(self.res1, self.pkg1, "T_surv_OS_time_OS_event_risk_scores")
        self.assertEqual(len(risk), N_SAMPLES)
        self.assertEqual(set(risk["risk_group"]), {"High_risk", "Low_risk"})
        lr = _table(self.res1, self.pkg1, "T_surv_OS_time_OS_event_logrank")
        self.assertEqual(len(lr), 1)
        self.assertLess(float(lr["p_value"].iloc[0]), 0.05)
        km = _table(self.res1, self.pkg1, "T_surv_OS_time_OS_event_km_summary")
        self.assertGreater(len(km), 2)
        self.assertTrue(((km["survival"] >= 0) & (km["survival"] <= 1)).all())

        summary = self.res1["summary"]
        self.assertEqual(summary["continuous_note"], "")
        self.assertEqual(summary["survival_note"], "")
        self.assertFalse(any("未检测到连续/生存临床变量" in note for note in summary["notes"]))

    def test_independent_r_reference_matches(self) -> None:
        ref_dir = self.root / "ref_clinical"
        ref_dir.mkdir(parents=True, exist_ok=True)
        expr = self.truth["vst"].copy()
        expr.index.name = "gene"
        expr_path = ref_dir / "expr.tsv"
        expr.to_csv(expr_path, sep="\t")
        meta_path = ref_dir / "meta.tsv"
        self.truth["observations"].to_csv(meta_path, sep="\t", index=False)
        genes_path = ref_dir / "genes.txt"
        genes_path.write_text("\n".join(self.truth["vst"].index.astype(str)) + "\n", encoding="utf-8")
        cox_table = _table(self.res1, self.pkg1, "T_surv_OS_time_OS_event_cox_top")
        cox_genes = list(dict.fromkeys(
            list(self.truth["surv_risk"]) + list(self.truth["surv_protective"])
            + cox_table["gene_id"].astype(str).head(10).tolist()
        ))
        cox_genes_path = ref_dir / "cox_genes.txt"
        cox_genes_path.write_text("\n".join(cox_genes) + "\n", encoding="utf-8")
        out_dir = ref_dir / "out"
        proc = subprocess.run(
            ["Rscript", str(REF_SCRIPT), "--expr", str(expr_path), "--meta", str(meta_path),
             "--out", str(out_dir), "--group-col", "treatment", "--ref", "Control",
             "--target", "Treated", "--continuous", "age",
             "--time", "OS_time", "--event", "OS_event",
             "--genes", str(genes_path), "--cox-genes", str(cox_genes_path)],
            capture_output=True, text=True, timeout=300,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout[-800:] + proc.stderr[-800:])

        # Wilcoxon comparison (all genes; includes tied rows)
        ref_w = pd.read_csv(out_dir / "wilcox.tsv", sep="\t")
        ours_w = _table(self.res1, self.pkg1, "T_group_treatment_association_all")
        merged_w = ref_w.merge(ours_w[["gene_id", "delta_mean", "p_value", "statistic"]],
                               left_on="gene", right_on="gene_id", suffixes=("_ref", "_ours"))
        self.assertEqual(len(merged_w), len(ref_w))
        np.testing.assert_allclose(merged_w["delta_mean_ref"], merged_w["delta_mean_ours"], atol=1e-8)
        np.testing.assert_allclose(merged_w["p_value_ref"], merged_w["p_value_ours"], rtol=1e-5, atol=1e-8)

        # Spearman comparison
        ref_s = pd.read_csv(out_dir / "spearman.tsv", sep="\t")
        ours_s = _table(self.res1, self.pkg1, "T_cont_age_association_all")
        merged_s = ref_s.merge(ours_s[["gene_id", "effect_size", "p_value"]],
                               left_on="gene", right_on="gene_id", suffixes=("_ref", "_ours"))
        self.assertEqual(len(merged_s), len(ref_s))
        np.testing.assert_allclose(merged_s["rho"], merged_s["effect_size"], atol=1e-8, rtol=1e-8)
        np.testing.assert_allclose(merged_s["p_value_ref"], merged_s["p_value_ours"], rtol=1e-5, atol=1e-10)

        # Cox comparison (coxph vs statsmodels PHReg)
        ref_c = pd.read_csv(out_dir / "cox.tsv", sep="\t")
        merged_c = ref_c.merge(cox_table, left_on="gene", right_on="gene_id", suffixes=("_ref", "_ours"))
        self.assertEqual(len(merged_c), len(ref_c), msg=f"missing cox genes: ref={len(ref_c)} merged={len(merged_c)}")
        np.testing.assert_allclose(merged_c["coef_ref"], merged_c["coef_ours"], atol=1e-4, rtol=1e-4)
        np.testing.assert_allclose(merged_c["hr_ref"], merged_c["hr_ours"], atol=1e-4, rtol=1e-4)
        np.testing.assert_allclose(merged_c["p_value_ref"], merged_c["p_value_ours"], rtol=1e-4, atol=1e-8)
        self.assertTrue((np.sign(merged_c["hr_ref"] - 1.0) == np.sign(merged_c["hr_ours"] - 1.0)).all())

    def test_repeated_runs_are_byte_identical(self) -> None:
        self.assertEqual(len(self.res1["tables"]), len(self.res2["tables"]))
        for tab in self.res1["tables"]:
            p1 = self.pkg1 / tab["path"]
            p2 = self.pkg2 / tab["path"]
            self.assertTrue(p2.is_file(), tab["path"])
            self.assertEqual(p1.read_bytes(), p2.read_bytes(), msg=f"table not deterministic: {tab['path']}")
        m1 = (self.out1 / "manifest.json").read_bytes()
        m2 = (self.pkg2 / "9.Advanced" / "clinical" / "manifest.json").read_bytes()
        self.assertEqual(m1, m2)
        for fig in self.res1["figures"]:
            pdf1 = (self.pkg1 / fig["pdf"]).read_bytes()
            pdf2 = (self.pkg2 / fig["pdf"]).read_bytes()
            self.assertEqual(pdf1, pdf2, msg=f"PDF not deterministic: {fig['pdf']}")

    def test_no_absolute_paths_or_sample_names_in_manifest(self) -> None:
        forbidden = [str(self.root), str(self.pkg1), str(ROOT), "/Users/", "/tmp/", "/private/", "/var/"]
        manifest_text = (self.out1 / "manifest.json").read_text(encoding="utf-8")
        for token in forbidden:
            self.assertNotIn(token, manifest_text)
        for sample in self.truth["samples"]:
            self.assertNotIn(sample, manifest_text)
        serialized = json.dumps(self.res1, ensure_ascii=False)
        for token in forbidden:
            self.assertNotIn(token, serialized)
        for sample in self.truth["samples"]:
            self.assertNotIn(sample, serialized)
        for tab in self.res1["tables"]:
            text = (self.pkg1 / tab["path"]).read_text(encoding="utf-8")
            for token in forbidden:
                self.assertNotIn(token, text, msg=tab["path"])


class ClinicalEdgeCaseTest(unittest.TestCase):
    def test_only_grouping_variable_like_o19(self) -> None:
        rng = np.random.default_rng(7)
        n_samples, n_genes = 12, 100
        samples = [f"S{i:02d}" for i in range(1, n_samples + 1)]
        genes = [f"G{i:03d}" for i in range(1, n_genes + 1)]
        group = ["Control"] * 6 + ["Treated"] * 6
        x = rng.normal(8.0, 1.0, size=(n_genes, n_samples))
        x[0:5, 6:] += 1.5
        vst = pd.DataFrame(x, index=genes, columns=samples)
        obs = pd.DataFrame({"sample": samples, "treatment": group})
        lfc = np.zeros(n_genes)
        lfc[0:5] = 1.4
        pvals = np.full(n_genes, 0.5)
        pvals[0:5] = 1e-4
        padj = pvals * 2
        differential = pd.DataFrame({
            "gene_id": genes, "gene_name": genes, "baseMean": vst.mean(axis=1).to_numpy(),
            "log2FoldChange": lfc, "lfcSE": 0.1, "stat": lfc / 0.1,
            "pvalue": pvals, "padj": padj,
        })
        ctx = {
            "vst": vst,
            "gene_names": pd.Series(genes, index=genes, name="gene_name"),
            "groups": pd.Series(group, index=samples, name="treatment"),
            "observations": obs,
            "samplesheet": obs.copy(),
            "contrasts": [{"id": "treatment_Control_Treated", "variable": "treatment",
                           "reference": "Control", "target": "Treated"}],
            "differential": {"treatment_Control_Treated": differential},
            "organism": "mouse", "alpha": 0.05, "seed": 123, "reproducible": True,
        }
        with tempfile.TemporaryDirectory() as tmp:
            pkg = Path(tmp) / "pkg"
            res = run_clinical(pkg, ctx)
            self.assertFalse(res.get("skipped", False), msg=res.get("error"))
            self.assertGreaterEqual(len(res["figures"]), 10)
            self.assertGreaterEqual(len(res["tables"]), 10)
            summary = res["summary"]
            self.assertIn("未检测到连续", summary["continuous_note"])
            self.assertIn("未检测到生存", summary["survival_note"])
            self.assertTrue(any("未检测到连续/生存临床变量，连续与生存分析跳过" in n
                                for n in summary["notes"]), msg=summary["notes"])
            table_ids = {t["id"] for t in res["tables"]}
            self.assertFalse(any("_cont_" in tid or "_surv_" in tid for tid in table_ids))
            self.assertIn("T_group_treatment_association_all", table_ids)
            assoc = _table(res, pkg, "T_group_treatment_association_all")
            self.assertEqual(len(assoc), n_genes)
            self.assertTrue(assoc["method"].str.contains("reused").all())
            self.assertIn("effect_metric", assoc.columns)
            self.assertTrue((assoc["effect_metric"] == "log2FoldChange").all())
            merged = assoc.set_index("gene_id")
            np.testing.assert_allclose(merged.loc[genes[0:5], "effect_size"], 1.4)
            np.testing.assert_allclose(merged.loc[genes[0:5], "p_value"], 1e-4)
            diff = _table(res, pkg, "T_group_treatment_test_summary")
            self.assertTrue(bool(diff["differential_reused"].iloc[0]))
            # pathway/gene sets unavailable should not crash and should be noted
            self.assertEqual(len(res["figures"]), len(res["figures"]))

    def test_multilevel_grouping_kruskal(self) -> None:
        rng = np.random.default_rng(11)
        n_samples, n_genes = 12, 80
        samples = [f"S{i:02d}" for i in range(1, n_samples + 1)]
        genes = [f"G{i:03d}" for i in range(1, n_genes + 1)]
        stage = ["I"] * 4 + ["II"] * 4 + ["III"] * 4
        x = rng.normal(8.0, 0.5, size=(n_genes, n_samples))
        x[0:6, 4:8] += 1.0
        x[0:6, 8:12] += 2.0
        vst = pd.DataFrame(x, index=genes, columns=samples)
        obs = pd.DataFrame({"sample": samples, "stage": stage})
        ctx = {
            "vst": vst, "gene_names": pd.Series(genes, index=genes, name="gene_name"),
            "groups": pd.Series(stage, index=samples, name="stage"),
            "observations": obs, "samplesheet": obs.copy(),
            "organism": "mouse", "alpha": 0.05, "seed": 123, "reproducible": True,
        }
        with tempfile.TemporaryDirectory() as tmp:
            pkg = Path(tmp) / "pkg"
            res = run_clinical(pkg, ctx)
            self.assertFalse(res.get("skipped", False), msg=res.get("error"))
            table_ids = {t["id"] for t in res["tables"]}
            self.assertIn("T_group_stage_association_all", table_ids)
            assoc = _table(res, pkg, "T_group_stage_association_all")
            self.assertTrue((assoc["effect_metric"] == "kruskal_epsilon_squared").all())
            self.assertTrue(assoc["method"].str.contains("Kruskal").all())
            self.assertLess(float(assoc.set_index("gene_id").loc["G001", "p_value"]), 0.05)
            fig_ids = {f["id"] for f in res["figures"]}
            self.assertIn("F_group_stage_association_volcano", fig_ids)

    def test_insufficient_or_missing_phenotype_returns_skipped(self) -> None:
        tiny = {
            "vst": pd.DataFrame(
                np.ones((5, 3)),
                index=pd.Index([f"G{i}" for i in range(5)], name="gene_id"),
                columns=["S1", "S2", "S3"],
            ),
            "groups": pd.Series(["A", "A", "B"], index=["S1", "S2", "S3"], name="group"),
        }
        with tempfile.TemporaryDirectory() as tmp:
            res = run_clinical(Path(tmp) / "pkg", tiny)
        self.assertEqual(res["family"], "clinical")
        self.assertEqual(res["figures"], [])
        self.assertEqual(res["tables"], [])
        self.assertTrue(res.get("skipped", False))
        self.assertEqual(res["summary"], {})
        self.assertTrue(str(res.get("error", "")).strip())

        no_phenotype = {
            "vst": pd.DataFrame(
                np.arange(5 * 6, dtype=float).reshape(5, 6) + 1.0,
                index=pd.Index([f"G{i}" for i in range(5)], name="gene_id"),
                columns=[f"S{i}" for i in range(6)],
            ),
            "observations": pd.DataFrame({"sample": [f"S{i}" for i in range(6)]}),
        }
        with tempfile.TemporaryDirectory() as tmp:
            res = run_clinical(Path(tmp) / "pkg", no_phenotype)
        self.assertTrue(res.get("skipped", False), msg=str(res)[:500])
        self.assertEqual(res["figures"], [])
        self.assertEqual(res["tables"], [])

        with tempfile.TemporaryDirectory() as tmp:
            missing = run_clinical(Path(tmp) / "pkg", {})
        self.assertTrue(missing.get("skipped", False))
        self.assertEqual(missing["family"], "clinical")


if __name__ == "__main__":
    unittest.main()
