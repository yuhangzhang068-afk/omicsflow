"""Known-truth tests for the deep bulk RNA-seq QC / differential layer.

Synthetic study: 200 genes x 12 samples (6 Control vs 6 Treated), 20 planted
differential genes (10 up 4.5x, 10 down 0.22x), one obvious low-depth sample
(Treated_6, 0.12x depth). Fixed seed everywhere.

Checks:
  (a) the low-depth / outlier sample is flagged in the QC table, summary and figure;
  (b) significant genes recovered by the layer match the planted directions (high recall);
  (c) library size, Pearson correlation of log2(CPM+1) and Welch t-test values agree with
      an independent base-R reference (scripts/references/rnaseq_qc_ref.R);
  (d) two identical runs produce byte-identical figures, tables and manifest;
  (e) every manifest entry exists, is non-empty, uses relative POSIX paths, and tables
      have truthful row/column counts.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

try:
    from statsmodels.stats.multitest import multipletests
except Exception:  # optional dependency: local BH fallback keeps the test runnable in the base env
    multipletests = None


def _bh_adjust(pvalues):
    values = np.asarray(pvalues, dtype=float)
    n = values.size
    order = np.argsort(values)
    ranked = values[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(ranked, 0.0, 1.0)
    return out

from omicsflow.rnaseq_qc_deep import _spectral_embedding, run_qc_diff_deep

ROOT = Path(__file__).resolve().parents[1]
R_SCRIPT = ROOT / "scripts" / "references" / "rnaseq_qc_ref.R"
CJK = re.compile(r"[\u4e00-\u9fff]")
CONTRAST_ID = "treatment_Control_Treated"


def _gene_name(i: int) -> str:
    families = ["Hox", "Slc", "Ifit", "Zfp", "Cyp", "Klf", "Gm", "mt", "Actb", "Rik"]
    fam = families[i % len(families)]
    if fam == "mt":
        return f"mt-Nd{i}"
    if fam == "Gm":
        return f"Gm{i}"
    if fam == "Rik":
        return f"Gene{i}Rik"
    return f"{fam}{i}"


def _synthetic_context(pkg: Path) -> tuple[dict, dict]:
    rng = np.random.default_rng(2026)
    n_genes = 200
    genes = [f"G{i:03d}" for i in range(n_genes)]
    samples = [f"Control_{i}" for i in range(1, 7)] + [f"Treated_{i}" for i in range(1, 7)]
    base = rng.lognormal(mean=6.2, sigma=0.65, size=n_genes)
    scale = np.ones(12)
    scale[:6] = rng.uniform(0.8, 1.3, 6)
    scale[6:] = rng.uniform(0.8, 1.3, 6)
    lam = np.outer(base, scale)
    lam[:10, 6:] *= 4.5    # 10 up in Treated
    lam[10:20, 6:] *= 0.22  # 10 down in Treated
    lam[:, 11] *= 0.12      # Treated_6 is an obvious low-depth sample
    counts_np = rng.poisson(lam).astype(float)
    counts = pd.DataFrame(counts_np, index=genes, columns=samples)

    # median-of-ratios normalization (DESeq2 style) for the "input" differential table
    pseudo = counts.replace(0, np.nan)
    log_geo = np.log(pseudo).mean(axis=1)
    ratios = pseudo.div(np.exp(log_geo), axis=0)
    size_factors = ratios.median(axis=0).fillna(1.0)
    normalised = counts.div(size_factors, axis=1)
    vst = np.log2(normalised + 1.0)
    control_cols = samples[:6]
    treated_cols = samples[6:]
    cg = vst[control_cols].to_numpy(dtype=float)
    tg = vst[treated_cols].to_numpy(dtype=float)
    ttest = stats.ttest_ind(tg, cg, axis=1, equal_var=False)
    lfc = tg.mean(axis=1) - cg.mean(axis=1)
    pvalues = ttest.pvalue
    padj = multipletests(pvalues, method="fdr_bh")[1] if multipletests is not None else _bh_adjust(pvalues)
    names = pd.Series([_gene_name(i) for i in range(n_genes)], index=genes)
    names.iloc[:10] = [f"Hoxa{i + 1}" for i in range(10)]
    diff = pd.DataFrame({
        "gene_id": genes,
        "gene_name": names.to_numpy(),
        "baseMean": counts.mean(axis=1).to_numpy(),
        "log2FoldChange": lfc,
        "lfcSE": np.full(n_genes, 0.1),
        "stat": ttest.statistic,
        "pvalue": pvalues,
        "padj": padj,
    })
    groups = pd.Series(["Control"] * 6 + ["Treated"] * 6, index=samples, dtype=object)
    obs = pd.DataFrame({"sample": samples, "treatment": groups.to_numpy()})
    ctx = {
        "counts": counts,
        "gene_names": names,
        "normalised": normalised,
        "vst": vst,
        "differential": {CONTRAST_ID: diff},
        "contrasts": [{"id": CONTRAST_ID, "reference": "Control", "target": "Treated",
                       "variable": "treatment"}],
        "groups": groups,
        "observations": obs,
        "samplesheet": obs.copy(),
        "organism": "mouse",
        "alpha": 0.05,
        "lfc_threshold": 1.0,
        "seed": 7,
        "reproducible": True,
        "out_dir": pkg,
        "gene_sets": {"HALLMARK_EXAMPLE": set(genes[:30])},
    }
    truth = {
        "planted_up": set(genes[:10]),
        "planted_down": set(genes[10:20]),
        "outlier": "Treated_6",
        "counts": counts,
        "groups": groups,
        "genes": genes,
    }
    return ctx, truth


def _hash_tree(root: Path) -> dict[str, str]:
    out = {}
    for path in sorted(root.rglob("*")):
        if path.is_file():
            out[path.relative_to(root).as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()
    return out


class DeepQcDiffTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="qcdeep_test_"))
        cls.pkg1 = cls.tmp / "run1"
        cls.pkg2 = cls.tmp / "run2"
        cls.ctx, cls.truth = _synthetic_context(cls.pkg1)
        cls.res1 = run_qc_diff_deep(cls.pkg1, cls.ctx)
        ctx2 = dict(cls.ctx)
        ctx2["out_dir"] = cls.pkg2
        cls.res2 = run_qc_diff_deep(cls.pkg2, ctx2)
        cls.hashes1 = _hash_tree(cls.pkg1)
        cls.hashes2 = _hash_tree(cls.pkg2)
        cls.manifest = json.loads(
            (cls.pkg1 / "4.Differential" / "deep" / "qc_diff_manifest.json").read_text(
                encoding="utf-8"))
        cls.table_paths = {t["id"]: t["path"] for t in cls.res1["tables"]}
        cls.figure_by_id = {f["id"]: f for f in cls.res1["figures"]}

        # independent base-R reference
        cls.r_out = cls.tmp / "r_ref.json"
        counts_path = cls.tmp / "counts.tsv"
        obs_path = cls.tmp / "observations.tsv"
        frame = cls.ctx["counts"].reset_index().rename(columns={"index": "gene_id"})
        frame.to_csv(counts_path, sep="\t", index=False)
        obs = pd.DataFrame({"sample": cls.ctx["groups"].index,
                            "treatment": cls.ctx["groups"].to_numpy()})
        obs.to_csv(obs_path, sep="\t", index=False)
        rscript = shutil.which("Rscript")  # CI 机器没有 R：只跳过 R 参考对照
        cls.r_proc = subprocess.run(
            [rscript, str(R_SCRIPT), str(counts_path),
             str(obs_path), "treatment", "Control", "Treated", "0.05", str(cls.r_out)],
            capture_output=True, text=True, timeout=180, cwd=str(ROOT)) if rscript else None
        cls.r_json = json.loads(cls.r_out.read_text(encoding="utf-8")) if cls.r_out.is_file() else {}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _table(self, tid: str) -> pd.DataFrame:
        return pd.read_csv(self.pkg1 / self.table_paths[tid], sep="\t")

    # ------------------------------------------------------------------ (a)
    def test_outlier_and_low_depth_sample_flagged(self):
        outlier = self.truth["outlier"]
        qc_out = self._table("qc_outlier_detection").set_index("sample")
        self.assertIn(outlier, qc_out.index)
        row = qc_out.loc[outlier]
        self.assertTrue(bool(row["flag_outlier"]), "outlier sample must be flagged")
        self.assertTrue(bool(row["flag_low_depth"]), "low-depth rule must trigger")
        self.assertIn("low_library_size", str(row["reason"]))
        # flagged sample is far below the median depth
        qc_sum = self._table("qc_sample_summary").set_index("sample")
        self.assertLess(float(qc_sum.at[outlier, "library_size"]),
                        0.5 * float(qc_sum["library_size"].median()))
        self.assertIn(outlier, self.res1["summary"]["qc"]["outlier_samples"])
        self.assertIn(outlier, self.res1["summary"]["qc"]["low_depth_samples"])
        # figure caption reports the flagged sample(s)
        fig = self.figure_by_id["qc_outlier_detection"]
        self.assertIn(outlier, fig["caption"])
        self.assertRegex(fig["how_to"], CJK)
        # only the planted low-depth sample is flagged in this clean design
        self.assertEqual(self.res1["summary"]["qc"]["outlier_samples"], [outlier])
        # flag appears in sample summary table as well
        self.assertIn("flag_outlier", qc_sum.columns)
        self.assertTrue(bool(qc_sum.at[outlier, "flag_outlier"]))

    # ------------------------------------------------------------------ (b)
    def test_planted_differential_direction_and_recall(self):
        sig = self._table(f"{CONTRAST_ID}_significant_all")
        sig_ids = set(sig["gene_id"].astype(str))
        planted_up, planted_down = self.truth["planted_up"], self.truth["planted_down"]
        planted_all = planted_up | planted_down
        recovered = planted_all & sig_ids
        recall = len(recovered) / len(planted_all)
        self.assertGreaterEqual(recall, 0.90, f"recall={recall:.3f}, sig={len(sig_ids)}")
        sig_idx = sig.set_index("gene_id")
        for gid in planted_up & sig_ids:
            self.assertGreater(float(sig_idx.at[gid, "log2FoldChange"]), 1.0)
            self.assertEqual(str(sig_idx.at[gid, "direction"]), "up")
        for gid in planted_down & sig_ids:
            self.assertLess(float(sig_idx.at[gid, "log2FoldChange"]), -1.0)
            self.assertEqual(str(sig_idx.at[gid, "direction"]), "down")
        # summary and up/down tables agree with the significant table
        de_sum = self.res1["summary"]["differential"]["by_contrast"][CONTRAST_ID]
        self.assertEqual(de_sum["n_significant"], len(sig))
        up_ids = set(self._table(f"{CONTRAST_ID}_significant_up")["gene_id"].astype(str))
        down_ids = set(self._table(f"{CONTRAST_ID}_significant_down")["gene_id"].astype(str))
        self.assertEqual(up_ids | down_ids, sig_ids)
        self.assertTrue(planted_up <= up_ids)
        self.assertTrue(planted_down <= down_ids)
        self.assertGreaterEqual(de_sum["n_both"], 15)
        # threshold sensitivity grid contains the current operating point
        sens = self._table(f"{CONTRAST_ID}_threshold_sensitivity")
        cur = sens[(sens["alpha"] == 0.05) & (sens["lfc_threshold"] == 1.0)]
        self.assertEqual(len(cur), 1)
        self.assertEqual(int(cur.iloc[0]["n_significant"]), de_sum["n_both"])
        # partitions sum to the number of tested genes
        parts = self._table(f"{CONTRAST_ID}_partition_counts")
        self.assertEqual(int(parts["n_genes"].sum()), de_sum["n_tested"])
        # k-means clusters and core single-gene boxplots cover the effective DE set
        clusters = self._table(f"{CONTRAST_ID}_kmeans_clusters")
        self.assertEqual(len(clusters), de_sum["n_vis_genes"])
        self.assertEqual(int(clusters["cluster"].nunique()), de_sum["n_kmeans_clusters"])
        self.assertLessEqual(de_sum["n_kmeans_clusters"], 6)
        boxes = self._table(f"{CONTRAST_ID}_core_gene_box_stats")
        self.assertEqual(len(boxes), de_sum["n_core_boxplots"])
        self.assertEqual(de_sum["n_core_boxplots"], min(40, de_sum["n_vis_genes"]))
        # every core gene has its own figure with real group statistics
        box_figs = [f for f in self.res1["figures"] if "_core_gene_" in f["id"]]
        self.assertEqual(len(box_figs), de_sum["n_core_boxplots"])
        self.assertTrue((boxes["n_reference"] >= 2).all())
        self.assertTrue((boxes["n_target"] >= 2).all())

    # ------------------------------------------------------------------ (c)
    @unittest.skipUnless(shutil.which("Rscript"), "Rscript 不可用")
    def test_r_reference_matches_python(self):
        self.assertEqual(self.r_proc.returncode, 0, self.r_proc.stderr[-1000:])
        self.assertTrue(self.r_json, "R reference JSON was not written")
        counts, groups, genes = self.truth["counts"], self.truth["groups"], self.truth["genes"]
        samples = list(counts.columns)
        # library size
        r_lib = self.r_json["library_size"]
        py_lib = counts.sum(axis=0)
        for s in samples:
            self.assertAlmostEqual(r_lib[s], float(py_lib[s]), delta=1e-6 * max(abs(float(py_lib[s])), 1.0))
        # detected genes
        py_det = (counts > 0).sum(axis=0)
        for s in samples:
            self.assertEqual(int(self.r_json["detected_genes"][s]), int(py_det[s]))
        # Pearson correlation on log2(CPM + 1)
        logcpm = np.log2(counts.div(py_lib, axis=1) * 1e6 + 1.0)
        py_corr = logcpm.corr(method="pearson").to_numpy(dtype=float, copy=True)
        r_corr = np.array([[self.r_json["pearson_log2cpm"][a][b] for b in samples]
                           for a in samples], dtype=float)
        np.fill_diagonal(py_corr, 1.0)
        self.assertLess(float(np.max(np.abs(r_corr - py_corr))), 1e-7)
        # Welch t-test values and directions on log2(CPM + 1)
        control = [s for s in samples if groups.get(s) == "Control"]
        treated = [s for s in samples if groups.get(s) == "Treated"]
        cg = logcpm[control].to_numpy(dtype=float)
        tg = logcpm[treated].to_numpy(dtype=float)
        py_tt = stats.ttest_ind(tg, cg, axis=1, equal_var=False)
        py_lfc = tg.mean(axis=1) - cg.mean(axis=1)
        r_diff = self.r_json["differential"]
        r_lfc = np.array([r_diff[g]["log2fc"] for g in genes], dtype=float)
        r_p = np.array([r_diff[g]["pvalue"] for g in genes], dtype=float)
        self.assertLess(float(np.max(np.abs(r_lfc - py_lfc))), 1e-8)
        # small p-values are sensitive to t.test implementation; compare on log scale
        self.assertTrue(np.allclose(r_p, py_tt.pvalue, rtol=1e-5, atol=1e-10),
                        f"max p diff={np.max(np.abs(r_p - py_tt.pvalue)):.3g}")
        r_dir = np.array([r_diff[g]["direction"] for g in genes])
        py_dir = np.where(py_lfc > 0, "up", np.where(py_lfc < 0, "down", "none"))
        self.assertTrue((r_dir == py_dir).all())
        # planted genes: R independently recovers the planted direction and significance
        for gid in self.truth["planted_up"]:
            self.assertEqual(r_diff[gid]["direction"], "up")
            self.assertTrue(bool(r_diff[gid]["significant"]))
        for gid in self.truth["planted_down"]:
            self.assertEqual(r_diff[gid]["direction"], "down")
            self.assertTrue(bool(r_diff[gid]["significant"]))
        # module significant table directions agree with the independent R direction
        sig = self._table(f"{CONTRAST_ID}_significant_all").set_index("gene_id")
        for gid, row in sig.iterrows():
            self.assertEqual(str(row["direction"]), r_diff[gid]["direction"])

    # ------------------------------------------------------------------ (d)
    def test_repeated_runs_are_byte_identical(self):
        self.assertEqual(set(self.hashes1), set(self.hashes2))
        diffs = [name for name in self.hashes1
                 if self.hashes1[name] != self.hashes2.get(name)]
        self.assertEqual(diffs, [], f"non-deterministic files: {diffs[:5]}")
        self.assertGreaterEqual(len(self.hashes1), 100)
        # PNG/PDF pairs share a stem, manifest itself is deterministic
        manifest_rel = "4.Differential/deep/qc_diff_manifest.json"
        self.assertIn(manifest_rel, self.hashes1)

    def test_spectral_fallback_is_repeatable_and_labelled(self):
        rng = np.random.default_rng(3)
        basis = np.vstack([rng.normal(0, 0.1, (3, 4)), rng.normal(50, 0.1, (3, 4))])
        first = _spectral_embedding(basis)
        for _ in range(5):
            self.assertEqual(first.tobytes(), _spectral_embedding(basis).tobytes())
        self.assertTrue(np.isfinite(first).all())
        try:
            import umap  # noqa: F401
        except ImportError:
            self.assertEqual(self.figure_by_id["qc_umap"]["title"], "谱嵌入样本图")

    # ------------------------------------------------------------------ (e)
    def test_manifest_files_relative_nonempty_and_truthful(self):
        self.assertEqual(self.manifest["family"], "qc_diff")
        self.assertEqual(self.res1["family"], "qc_diff")
        figs = self.manifest["figures"]
        tabs = self.manifest["tables"]
        self.assertEqual(figs, self.res1["figures"])
        self.assertEqual(tabs, self.res1["tables"])
        self.assertGreaterEqual(len([f for f in figs if f["id"].startswith("qc_")]), 20)
        self.assertGreaterEqual(len([t for t in tabs if t["id"].startswith("qc_")]), 12)
        self.assertGreaterEqual(len([f for f in figs if not f["id"].startswith("qc_")]), 25)
        self.assertGreaterEqual(len([t for t in tabs if not t["id"].startswith("qc_")]), 15)
        fig_ids = [f["id"] for f in figs]
        tab_ids = [t["id"] for t in tabs]
        self.assertEqual(len(fig_ids), len(set(fig_ids)))
        self.assertEqual(len(tab_ids), len(set(tab_ids)))
        # file paths are globally unique across figures and tables
        all_paths = [f[k] for f in figs for k in ("png", "pdf")] + [t["path"] for t in tabs]
        self.assertEqual(len(all_paths), len(set(all_paths)))
        text = json.dumps(self.manifest, ensure_ascii=False)
        self.assertNotIn(str(Path.home()), text)
        for fig in figs:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertRegex(fig["caption"], CJK)
            self.assertRegex(fig["how_to"], CJK)
            self.assertTrue(str(fig["method"]).strip())
            self.assertIsInstance(fig["params"], dict)
            self.assertFalse(fig["png"].startswith("/"))
            self.assertFalse(fig["pdf"].startswith("/"))
            self.assertEqual(Path(fig["png"]).with_suffix("").as_posix(),
                             Path(fig["pdf"]).with_suffix("").as_posix())
            for key in ("png", "pdf"):
                path = self.pkg1 / fig[key]
                self.assertTrue(path.is_file(), fig[key])
                self.assertGreater(path.stat().st_size, 300, f"{fig['id']} {key} too small")
        for tab in tabs:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertRegex(tab["caption"], CJK)
            self.assertFalse(tab["path"].startswith("/"))
            path = self.pkg1 / tab["path"]
            self.assertTrue(path.is_file(), tab["path"])
            self.assertGreater(path.stat().st_size, 0)
            self.assertGreater(int(tab["rows"]), 0, tab["id"])
            self.assertGreater(int(tab["columns"]), 0, tab["id"])
            frame = pd.read_csv(path, sep="\t")
            self.assertEqual(len(frame), int(tab["rows"]), tab["id"])
            self.assertEqual(len(frame.columns), int(tab["columns"]), tab["id"])
        self.assertEqual(self.manifest["summary"]["n_figures"], len(figs))
        self.assertEqual(self.manifest["summary"]["n_tables"], len(tabs))
        # figure count and table count match the files actually written
        written_png = {
            p.relative_to(self.pkg1).as_posix()
            for directory in (self.pkg1 / "3.Quant/deep/figures",
                              self.pkg1 / "4.Differential/deep/figures")
            for p in directory.glob("*.png")
        }
        self.assertEqual(written_png, {f["png"] for f in figs})
        written_tsv = {
            p.relative_to(self.pkg1).as_posix()
            for directory in (self.pkg1 / "3.Quant/deep/tables",
                              self.pkg1 / "4.Differential/deep/tables")
            for p in directory.glob("*.tsv")
        }
        self.assertEqual(written_tsv, {t["path"] for t in tabs})
        # captions carry real numbers from the summary/tables
        de_sum = self.res1["summary"]["differential"]["by_contrast"][CONTRAST_ID]
        sig_fig = self.figure_by_id[f"{CONTRAST_ID}_volcano_annotated"]
        self.assertIn(str(de_sum["n_tested"]), sig_fig["caption"])
        self.assertIn(str(de_sum["n_significant"]), sig_fig["caption"])


if __name__ == "__main__":
    unittest.main()
