"""Known-truth, independent-reference and contract tests for the ML biomarker module."""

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
from scipy import stats

from omicsflow.rnaseq_ml import run_ml_biomarkers

ROOT = Path(__file__).resolve().parents[1]
REF_SCRIPT = ROOT / "scripts" / "references" / "ml_ref.R"
BASE_REL = Path("9.Advanced") / "ml_biomarkers"
SEED = 20261219
N_SAMPLES = 80
N_GENES = 200
N_PLANTED = 15
CJK_RE = re.compile(r"[\u4e00-\u9fff]")


def _has_r_ref() -> bool:
    if shutil.which("Rscript") is None or not REF_SCRIPT.is_file():
        return False
    try:
        proc = subprocess.run(
            ["Rscript", "-e",
             "cat(all(sapply(c('glmnet','randomForest','pROC'), requireNamespace, quietly=TRUE)))"],
            capture_output=True, text=True, timeout=120,
        )
        return proc.returncode == 0 and "TRUE" in proc.stdout
    except Exception:  # noqa: BLE001
        return False


def _tree_hashes(base: Path) -> dict[str, str]:
    return {
        p.relative_to(base).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(base.rglob("*")) if p.is_file()
    }


def make_synthetic(seed: int = SEED) -> tuple[dict, set[str]]:
    """80 samples x 200 genes with 15 planted signal genes (higher in Treated)."""
    rng = np.random.default_rng(seed)
    samples = [f"S{i:03d}" for i in range(1, N_SAMPLES + 1)]
    groups = ["Control"] * 40 + ["Treated"] * 40
    is_treated = np.array(groups) == "Treated"
    genes = [f"G{i:03d}" for i in range(1, N_GENES + 1)]
    values = rng.normal(8.0, 1.0, size=(N_GENES, N_SAMPLES))
    for i in range(N_PLANTED):
        values[i] += 1.5 * is_treated.astype(float) + rng.normal(0.0, 1.0, size=N_SAMPLES)
    vst = pd.DataFrame(values, index=pd.Index(genes, name="gene_id"), columns=samples)
    differential = pd.DataFrame({
        "gene_id": genes,
        "gene_name": genes,
        "log2FoldChange": np.r_[np.full(N_PLANTED, 1.5), rng.normal(0.0, 0.1, N_GENES - N_PLANTED)],
        "padj": np.r_[np.full(N_PLANTED, 1e-6), rng.uniform(0.05, 1.0, N_GENES - N_PLANTED)],
    })
    ctx = {
        "vst": vst, "normalised": vst, "counts": vst,
        "gene_names": pd.Series(genes, index=genes),
        "groups": pd.Series(groups, index=samples, name="treatment"),
        "samplesheet": pd.DataFrame({"sample": samples, "treatment": groups}),
        "observations": pd.DataFrame({"sample": samples, "treatment": groups}),
        "design": {"group_column": "treatment"},
        "contrasts": [{"id": "treatment_Control_Treated", "variable": "treatment",
                       "reference": "Control", "target": "Treated"}],
        "differential": {"treatment_Control_Treated": differential},
        "gene_sets": {}, "organism": "human", "alpha": 0.05, "lfc_threshold": 1.0,
        "seed": 123, "reproducible": True,
    }
    planted = {f"G{i:03d}" for i in range(1, N_PLANTED + 1)}
    return ctx, planted


class MLBiomarkerModuleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp = Path(tempfile.mkdtemp(prefix="ml_test_"))
        cls.ctx, cls.planted = make_synthetic()
        cls.pkg1 = cls.tmp / "package1"
        cls.pkg2 = cls.tmp / "package2"
        cls.res1 = run_ml_biomarkers(cls.pkg1, cls.ctx)
        cls.res2 = run_ml_biomarkers(cls.pkg2, cls.ctx)
        cls.base = cls.pkg1 / BASE_REL
        cls.tables = cls.base / "tables"
        cls.figures = cls.base / "figures"

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp, ignore_errors=True)

    # ------------------------------------------------------------------ contract
    def test_outputs_contract_and_counts(self) -> None:
        res = self.res1
        self.assertEqual(res["family"], "ml_biomarkers")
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
                self.assertNotIn(str(self.pkg1), fig[key])
            for key in ("png", "pdf"):
                rel = fig[key]
                self.assertFalse(rel.startswith("/"))
                self.assertTrue(rel.startswith("9.Advanced/ml_biomarkers/figures/"))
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
            self.assertTrue(rel.startswith("9.Advanced/ml_biomarkers/tables/"))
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
        self.assertEqual(manifest["family"], "ml_biomarkers")
        self.assertEqual(manifest["n_figures"], len(res["figures"]))
        self.assertEqual(manifest["n_tables"], len(res["tables"]))
        summary = res["summary"]
        self.assertEqual(summary["status"], "ok")
        self.assertEqual(summary["n_figures"], len(res["figures"]))
        self.assertEqual(summary["n_tables"], len(res["tables"]))
        self.assertIn("clinical_use", summary)
        self.assertEqual(summary["clinical_use"], "not_for_clinical_use")

    # ------------------------------------------------------------------ known truth
    def test_known_truth_auc_markers_and_stability(self) -> None:
        model_df = pd.read_csv(self.tables / "model_comparison.tsv", sep="\t")
        self.assertEqual(set(model_df["model"]), {"logistic_l2", "logistic_enet", "svm_linear",
                                                  "svm_rbf", "random_forest"})
        best_auc = float(model_df["auc"].max())
        self.assertGreater(best_auc, 0.8)
        # OOF predictions cover every sample
        oof = pd.read_csv(self.tables / "oof_predictions.tsv", sep="\t")
        self.assertEqual(len(oof), N_SAMPLES)
        self.assertFalse(oof["sample"].duplicated().any())

        top = pd.read_csv(self.tables / "top_markers.tsv", sep="\t")
        top_ids = set(top["gene_id"].astype(str))
        top20 = set(top["gene_id"].astype(str).head(20))
        n_top20 = len(self.planted & top20)
        self.assertGreaterEqual(n_top20, 12)
        # hypergeometric enrichment of planted genes among top 20
        p_enrich = float(stats.hypergeom.sf(n_top20 - 1, N_GENES, N_PLANTED, 20))
        self.assertLess(p_enrich, 1e-6)

        # stability direction correct for planted markers
        planted_top = top[top["gene_id"].astype(str).isin(self.planted)]
        self.assertGreaterEqual(len(planted_top), 12)
        n_pos = int((planted_top["direction"].astype(str) == "positive").sum())
        self.assertGreaterEqual(n_pos, 12)
        self.assertGreater(float(planted_top["mean_bootstrap_coefficient"].mean()), 0.1)
        self.assertGreaterEqual(float(planted_top["stability_frequency"].mean()), 0.8)
        self.assertGreater(float(top["stability_frequency"].max()), 0.8)
        # top marker table has expected annotations
        for col in ("marker_rank", "gene_id", "gene_name", "direction", "stability_frequency",
                    "enet_coefficient", "rf_importance", "univariate_f", "selected_fold_fraction"):
            self.assertIn(col, top.columns)
        self.assertTrue(bool(top["marker_rank"].iloc[0]) == 1)
        candidate = pd.read_csv(self.tables / "candidate_features.tsv", sep="\t")
        self.assertGreaterEqual(len(self.planted & set(candidate["gene_id"].astype(str).head(15))), 10)
        # feature importance table exposes fixed feature list for the R reference
        imp = pd.read_csv(self.tables / "feature_importance.tsv", sep="\t")
        self.assertGreater(len(imp), 0)
        self.assertIn("direction", imp.columns)
        # curves and confusion tables are populated
        roc = pd.read_csv(self.tables / "roc_data.tsv", sep="\t")
        pr = pd.read_csv(self.tables / "pr_data.tsv", sep="\t")
        conf = pd.read_csv(self.tables / "confusion_matrix.tsv", sep="\t")
        self.assertGreater(len(roc), 10)
        self.assertGreater(len(pr), 10)
        self.assertEqual(set(conf["model"]), set(model_df["model"]))

    # ------------------------------------------------------------------ independent R reference
    @unittest.skipUnless(_has_r_ref(), "Rscript with glmnet/randomForest/pROC is required")
    def test_independent_r_reference_agreement(self) -> None:
        ref = self.tmp / "ref"
        ref.mkdir(parents=True, exist_ok=True)
        expr = self.ctx["vst"]
        expr.index.name = "gene_id"
        expr.to_csv(ref / "expr.tsv", sep="\t", index_label="gene_id")
        y = (self.ctx["groups"].reindex(expr.columns).astype(str) == "Treated").astype(int)
        pd.DataFrame({"sample": expr.columns, "y": y.to_numpy()}).to_csv(
            ref / "labels.tsv", sep="\t", index=False)
        folds = pd.read_csv(self.tables / "cv_folds.tsv", sep="\t")
        folds[["sample", "repeat", "fold"]].to_csv(ref / "folds.tsv", sep="\t", index=False)
        ff = pd.read_csv(self.tables / "cv_selected_features.tsv", sep="\t")
        ff[["repeat", "fold", "rank", "gene_id"]].to_csv(
            ref / "fold_features.tsv", sep="\t", index=False)
        imp = pd.read_csv(self.tables / "feature_importance.tsv", sep="\t")
        (ref / "full_features.txt").write_text(
            "\n".join(imp["gene_id"].astype(str).tolist()) + "\n", encoding="utf-8")

        proc = subprocess.run(
            ["Rscript", str(REF_SCRIPT), "--expr", str(ref / "expr.tsv"),
             "--labels", str(ref / "labels.tsv"), "--folds", str(ref / "folds.tsv"),
             "--fold-features", str(ref / "fold_features.tsv"),
             "--full-features", str(ref / "full_features.txt"),
             "--out-prefix", str(ref / "ref"), "--seed", "123"],
            capture_output=True, text=True, timeout=240,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr[-2000:])
        r_metrics = pd.read_csv(ref / "ref_metrics.tsv", sep="\t")
        py_metrics = pd.read_csv(self.tables / "model_comparison.tsv", sep="\t")
        merged = py_metrics.merge(r_metrics, on="model", suffixes=("_py", "_r"))
        self.assertEqual(set(merged["model"]), {"logistic_l2", "logistic_enet", "random_forest"})
        for row in merged.itertuples():
            self.assertLess(abs(float(row.auc_py) - float(row.auc_r)), 0.03,
                            msg=f"AUC mismatch for {row.model}")

        r_coef = pd.read_csv(ref / "ref_coef.tsv", sep="\t")
        for model, col in (("logistic_l2", "l2_coefficient"), ("logistic_enet", "enet_coefficient")):
            sub = r_coef[r_coef["model"] == model][["gene_id", "coefficient"]].merge(
                imp[["gene_id", col]], on="gene_id")
            self.assertEqual(len(sub), len(imp))
            r_vec = sub["coefficient"].to_numpy(dtype=float)
            py_vec = sub[col].to_numpy(dtype=float)
            self.assertGreater(float(np.corrcoef(r_vec, py_vec)[0, 1]), 0.95)
            self.assertGreaterEqual(float((np.sign(r_vec) == np.sign(py_vec)).mean()), 0.9)
            self.assertLess(float(np.max(np.abs(r_vec - py_vec))), 0.2)
        r_imp = pd.read_csv(ref / "ref_importance.tsv", sep="\t")
        merge_imp = r_imp[["gene_id", "rf_gini"]].merge(imp[["gene_id", "rf_importance"]], on="gene_id")
        spearman = float(merge_imp[["rf_gini", "rf_importance"]].corr(method="spearman").iloc[0, 1])
        self.assertGreater(spearman, 0.5)
        top_r = set(merge_imp.nlargest(10, "rf_gini")["gene_id"])
        top_py = set(merge_imp.nlargest(10, "rf_importance")["gene_id"])
        self.assertGreaterEqual(len(top_r & top_py), 7)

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

    # ------------------------------------------------------------------ degradation / small sample
    def test_single_group_and_empty_inputs_skipped(self) -> None:
        single_ctx = dict(self.ctx)
        samples = list(self.ctx["vst"].columns)
        single_ctx["groups"] = pd.Series(["Control"] * len(samples), index=samples, name="treatment")
        single_ctx["samplesheet"] = pd.DataFrame({"sample": samples, "treatment": ["Control"] * len(samples)})
        single_ctx["observations"] = pd.DataFrame({"sample": samples, "treatment": ["Control"] * len(samples)})
        single_ctx["design"] = {"group_column": "treatment"}
        res = run_ml_biomarkers(self.tmp / "single", single_ctx)
        self.assertTrue(res.get("skipped"))
        self.assertEqual(res["status"], "skipped")
        self.assertEqual(res["figures"], [])
        self.assertEqual(res["tables"], [])

        empty = run_ml_biomarkers(self.tmp / "empty", {})
        self.assertTrue(empty.get("skipped"))
        self.assertEqual(empty["figures"], [])
        self.assertEqual(empty["tables"], [])
        self.assertIn("status", empty["summary"])

        too_small_ctx = dict(self.ctx)
        small_samples = list(self.ctx["vst"].columns)[:5]
        too_small_ctx["vst"] = self.ctx["vst"].loc[:, small_samples]
        too_small_ctx["normalised"] = too_small_ctx["vst"]
        res_small = run_ml_biomarkers(self.tmp / "too_small", too_small_ctx)
        self.assertTrue(res_small.get("skipped"))

    def test_small_cohort_warning_and_feature_cap(self) -> None:
        samples = list(self.ctx["vst"].columns)
        chosen = samples[:6] + samples[40:46]
        small_ctx = dict(self.ctx)
        small_ctx["vst"] = self.ctx["vst"].loc[:, chosen]
        small_ctx["normalised"] = small_ctx["vst"]
        small_ctx["counts"] = small_ctx["vst"]
        small_res = run_ml_biomarkers(self.tmp / "small_cohort", small_ctx)
        self.assertFalse(small_res.get("skipped"))
        self.assertGreaterEqual(len(small_res["figures"]), 10)
        self.assertGreaterEqual(len(small_res["tables"]), 10)
        summary = small_res["summary"]
        self.assertTrue(summary["small_sample"])
        self.assertTrue(summary["small_sample_warning"])
        self.assertLessEqual(int(summary["n_features_max"]), 40)
        self.assertGreaterEqual(int(summary["n_features_max"]), 4)
        self.assertEqual(summary["clinical_use"], "not_for_clinical_use")
        text = " ".join([summary.get("note", ""), summary.get("detail", ""),
                         summary.get("clinical_caveat", "")])
        for token in ("探索性", "小样本", "乐观偏倚", "不能作为临床检测"):
            self.assertIn(token, text)
        self.assertIn("探索性、小样本、AUC 乐观偏倚风险，不能作为临床检测", text)
        # all PDFs still valid
        for fig in small_res["figures"]:
            pdf = (self.tmp / "small_cohort" / fig["pdf"]).read_bytes()
            self.assertTrue(pdf.startswith(b"%PDF"))
            self.assertNotIn(b"CreationDate", pdf)


if __name__ == "__main__":
    unittest.main()
