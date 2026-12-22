"""Metabolomics downstream tests (OP 4.1–4.3): preprocessing, QC, stats, PLS-DA leakage guard, pathways, outputs."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from omicsflow.metabolomics import (
    MetabolomicsError,
    benjamini_hochberg,
    filter_missing,
    impute_matrix,
    linear_models,
    load_metabolites,
    load_observations,
    normalize_and_transform,
    pathway_enrichment,
    pls_da_cv,
    qc_metrics,
    ratio_models,
    run_metabolomics,
)


def _make_dataset(seed: int = 42, n_features: int = 60, n_per_group: int = 10, true_de: int = 8,
                  with_qc: bool = True, null: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    n_bio = 2 * n_per_group
    samples = [f"A{i}" for i in range(n_per_group)] + [f"B{i}" for i in range(n_per_group)]
    meta_rows = [{"sample": s, "group": "A" if i < n_per_group else "B", "injection_order": i + 1}
                 for i, s in enumerate(samples)]
    n_total = n_bio
    if with_qc:
        qc_samples = [f"QC{i}" for i in range(4)]
        for k, s in enumerate(qc_samples):
            meta_rows.append({"sample": s, "group": "QC", "sample_type": "QC",
                              "injection_order": n_bio + k + 1})
        samples_total = samples + qc_samples
        n_total = len(samples_total)
    else:
        samples_total = samples
    log_base = rng.normal(np.log(1e5), 0.3, n_features)
    X = np.tile(log_base[:, None], (1, n_total))
    X += rng.normal(0, 0.15, size=X.shape)
    if not null:
        for i in range(true_de):
            sign = 1.0 if i % 2 == 0 else -1.0
            X[i, n_per_group:n_bio] += sign * np.log2(2.0)
    base = np.power(2.0, X)
    # 样本级因子（CV 15%）
    fac = rng.lognormal(0, 0.15, n_total)
    data = base * fac[None, :]
    if with_qc:
        # QC 样本：无分组效应，围绕基准（带 15% 噪声）
        data[:, n_bio:] = np.power(2.0, log_base[:, None] + rng.normal(0, 0.15, (n_features, 4)))
    counts = pd.DataFrame(data, index=[f"M{i:03d}" for i in range(n_features)], columns=samples_total)
    meta = pd.DataFrame(meta_rows).set_index("sample")
    return counts, meta


class PreprocessingTest(unittest.TestCase):
    def test_zero_and_blank_are_missing_and_filter(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "t.tsv"
            pd.DataFrame({
                "feature_id": ["F1", "F2", "F3"],
                "S1": [0, 100, 50], "S2": ["NA", 0, 60], "S3": [5, 70, 40], "S4": [6, 80, 30],
            }).to_csv(p, sep="\t", index=False)
            raw = load_metabolites(p)
        self.assertTrue(np.isnan(raw.loc["F1", "S1"]))
        self.assertTrue(np.isnan(raw.loc["F1", "S2"]))
        self.assertTrue(np.isnan(raw.loc["F2", "S2"]))
        kept, dropped = filter_missing(raw, max_missing=0.5)
        self.assertEqual(dropped, [])  # 恰好 50% 缺失按 >0.5 保留
        # 0.25 阈值下 F1 (2/4) 和 F2 都删
        kept2, dropped2 = filter_missing(raw, max_missing=0.25)
        self.assertEqual(sorted(dropped2), ["F1"])
        self.assertEqual(list(kept2.index), ["F2", "F3"])

    def test_impute_knn_matches_nearest_neighbor_and_median_fallback(self):
        # 两个样本完全同型、第三个样本在 F1 缺失；F1 用最近邻（S1/S2 平均）
        raw = pd.DataFrame({
            "S1": [100.0, 10.0, 5.0],
            "S2": [100.0, 10.0, 5.0],
            "S3": [np.nan, 10.0, 5.0],
        }, index=["F1", "F2", "F3"])
        imputed, info = impute_matrix(raw, method="knn", k=2)
        self.assertAlmostEqual(imputed.loc["F1", "S3"], 100.0, places=6)
        self.assertEqual(info["n_missing_cells"], 1)
        self.assertEqual(info["imputed_per_feature"], {"F1": 1})
        imputed_med, _ = impute_matrix(raw, method="median")
        self.assertAlmostEqual(imputed_med.loc["F1", "S3"], 100.0, places=6)
        # 单点观测无法做 knn 时回退中位数
        raw2 = pd.DataFrame({"S1": [np.nan, 10.0], "S2": [20.0, 30.0]}, index=["F1", "F2"])
        imp2, _ = impute_matrix(raw2, method="knn", k=5)
        self.assertAlmostEqual(imp2.loc["F1", "S1"], 20.0, places=6)

    def test_pqn_normalizes_scale_factor_and_log2(self):
        # S1 基准，S2 是 S1 的 4 倍；PQN 后两样本应相等
        raw = pd.DataFrame({
            "S1": [10.0, 20.0, 40.0],
            "S2": [40.0, 80.0, 160.0],
        }, index=["a", "b", "c"])
        meta = pd.DataFrame({"sample": ["S1", "S2"], "group": ["A", "B"]}).set_index("sample")
        proc, info = normalize_and_transform(raw, meta, "group", normalize="pqn", transform="log2")
        self.assertAlmostEqual(float(proc.loc["a", "S1"]), float(proc.loc["a", "S2"]), places=6)
        self.assertAlmostEqual(float(proc.loc["b", "S1"]), float(proc.loc["b", "S2"]), places=6)
        self.assertAlmostEqual(info["pqn_factors"]["S2"] / info["pqn_factors"]["S1"], 4.0, places=4)
        # 无归一化时直接 log2
        proc_none, _ = normalize_and_transform(raw, meta, "group", normalize="none", transform="log2")
        self.assertAlmostEqual(float(proc_none.loc["a", "S1"]), np.log2(10.0), places=6)
        self.assertAlmostEqual(float(proc_none.loc["a", "S2"]), np.log2(40.0), places=6)


class QCMetricsTest(unittest.TestCase):
    def test_qc_cv_and_injection_drift(self):
        rows = []
        for i in range(6):
            rows.append({"sample": f"QC{i}", "group": "QC", "sample_type": "QC",
                         "injection_order": i + 1})
        for i in range(4):
            rows.append({"sample": f"S{i}", "group": "A" if i < 2 else "B", "injection_order": 7 + i})
        meta = pd.DataFrame(rows).set_index("sample")
        # F_drift 随进样顺序翻倍/步：drift rho=1；F_const 恒定
        qc_vals = 100.0 * (1.3 ** np.arange(6))
        counts = pd.DataFrame({
            "F_drift": list(qc_vals) + [100.0, 101.0, 99.0, 100.0],
            "F_const": [100.0] * 6 + [100.0, 100.0, 100.0, 100.0],
        }, index=list(meta.index)).T
        df, summary = qc_metrics(counts, meta, "group", "injection_order")
        self.assertAlmostEqual(float(df.at["F_drift", "drift_spearman"]), 1.0, places=4)
        self.assertTrue(bool(df.at["F_drift", "drift_flag"]))
        self.assertFalse(bool(df.at["F_const", "drift_flag"]))
        self.assertEqual(int(df.at["F_const", "qc_cv_pct"]), 0)
        self.assertAlmostEqual(float(df.at["F_const", "qc_cv_pct"]), 0.0, places=4)
        self.assertEqual(summary["n_qc_samples"], 6)
        self.assertGreater(summary["n_drift_features"], 0)
        # 漂移百分比：6 个 QC 点从 order 1 到 6，2^(slope*5)-1 = 1.3^5-1
        self.assertAlmostEqual(float(df.at["F_drift", "drift_pct"]), (1.3 ** 5 - 1) * 100, delta=1.0)

    def test_no_qc_samples_gives_warning_fields(self):
        counts = pd.DataFrame({"S1": [10.0, 20.0], "S2": [12.0, 18.0]}, index=["a", "b"])
        meta = pd.DataFrame({"sample": ["S1", "S2"], "group": ["A", "B"]}).set_index("sample")
        df, summary = qc_metrics(counts, meta, "group", None)
        self.assertEqual(summary["n_qc_samples"], 0)
        self.assertIsNone(summary["qc_cv_median_pct"])
        self.assertTrue(df["qc_cv_pct"].isna().all())


class LinearRatioTest(unittest.TestCase):
    def test_linear_model_matches_pooled_ttest_and_bh(self):
        rng = np.random.default_rng(1)
        n = 8
        samples = [f"A{i}" for i in range(n)] + [f"B{i}" for i in range(n)]
        meta = pd.DataFrame({"sample": samples, "group": ["A"] * n + ["B"] * n}).set_index("sample")
        X = rng.normal(0, 0.1, (5, 2 * n))
        X[0, n:] += 1.0
        proc = pd.DataFrame(X, index=[f"F{i}" for i in range(5)], columns=samples)
        df, info = linear_models(proc, meta, "group", "A", "B", alpha=0.05)
        # 第一行与独立 pooled t 检验 p 一致
        ref = stats.ttest_ind(X[0, n:], X[0, :n], equal_var=True).pvalue
        self.assertAlmostEqual(float(df.loc[0, "pvalue"]), float(ref), places=6)
        self.assertAlmostEqual(float(df.loc[0, "log2FC"]), float(X[0, n:].mean() - X[0, :n].mean()), places=5)
        self.assertTrue(bool(df.loc[0, "significant"]))
        self.assertEqual(info["n_features"], 5)
        self.assertEqual(info["design_columns"], ["Intercept", "group"])
        q = benjamini_hochberg(np.array([0.01, 0.04, np.nan, 0.03]))
        np.testing.assert_allclose(q[[0, 1, 3]], [0.03, 0.04, 0.04], atol=1e-12)
        self.assertTrue(np.isnan(q[2]))

    def test_collinear_covariate_raises(self):
        samples = [f"S{i}" for i in range(8)]
        meta = pd.DataFrame({
            "sample": samples,
            "group": ["A"] * 4 + ["B"] * 4,
            "batch": ["A"] * 4 + ["B"] * 4,  # 与分组完全混杂
        }).set_index("sample")
        proc = pd.DataFrame(np.arange(16.0).reshape(2, 8), index=["F1", "F2"], columns=samples)
        with self.assertRaises(MetabolomicsError) as ctx:
            linear_models(proc, meta, "group", "A", "B", covariates=["batch"])
        self.assertEqual(ctx.exception.code, "E_META_DESIGN")

    def test_ratio_model_family(self):
        rng = np.random.default_rng(2)
        n = 8
        samples = [f"S{i}" for i in range(2 * n)]
        meta = pd.DataFrame({"sample": samples, "group": ["A"] * n + ["B"] * n}).set_index("sample")
        proc = pd.DataFrame(rng.normal(0, 0.1, (4, 2 * n)), index=["F1", "F2", "F3", "F4"], columns=samples)
        proc.loc["F1", samples[n:]] += 1.0
        proc.loc["F2", samples[n:]] -= 1.0
        ratios = pd.DataFrame({
            "ratio_id": ["R_sig", "R_null"],
            "numerator": ["F1", "F3"],
            "denominator": ["F2", "F4"],
        })
        df, info = ratio_models(proc, ratios, meta, "group", "A", "B", alpha=0.05)
        self.assertAlmostEqual(float(df.loc[0, "log2FC"]), 2.0, delta=0.2)
        self.assertTrue(bool(df.loc[0, "significant"]))
        self.assertEqual(info["n_ratios"], 2)
        self.assertEqual(info["family"], "ratio")


class PlsDaTest(unittest.TestCase):
    def test_signal_gives_high_cv_accuracy(self):
        counts, meta = _make_dataset(seed=3, n_features=30, n_per_group=8, true_de=10)
        proc = np.log2(counts[[s for s in meta.index if meta.at[s, "group"] != "QC"]])
        bio = meta.loc[proc.columns]
        folds, metrics = pls_da_cv(proc, bio, "group", "A", "B", n_folds=4, n_repeats=2, max_components=2, seed=1)
        self.assertGreaterEqual(metrics["balanced_accuracy_mean"], 0.85)
        self.assertEqual(len(folds), 8)
        self.assertLessEqual(metrics["balanced_accuracy_mean"], 1.0)
        self.assertLessEqual(metrics["balanced_accuracy_sd"], 0.25)

    def test_null_labels_do_not_leak_with_top_k(self):
        rng = np.random.default_rng(9)
        n_samples = 26
        n_features = 200
        samples = [f"S{i}" for i in range(n_samples)]
        proc = pd.DataFrame(rng.normal(0, 1, (n_features, n_samples)),
                            index=[f"F{i}" for i in range(n_features)], columns=samples)
        meta = pd.DataFrame({"sample": samples,
                             "group": ["A"] * (n_samples // 2) + ["B"] * (n_samples // 2)}).set_index("sample")
        folds, metrics = pls_da_cv(proc, meta, "group", "A", "B", n_folds=5, n_repeats=2,
                                   max_components=2, top_k=3, seed=7)
        # 若 top_k 用全数据标签做筛选会造成泄漏、CV 明显偏高；防泄漏时应接近随机
        self.assertLessEqual(metrics["balanced_accuracy_mean"], 0.75)
        self.assertGreaterEqual(metrics["balanced_accuracy_mean"], 0.15)


class PathwayAndEndToEndTest(unittest.TestCase):
    def test_pathway_hypergeometric_known_value(self):
        linear = pd.DataFrame({
            "feature_id": [f"F{i}" for i in range(10)],
            "significant": [True, True, True, False, False, False, False, False, False, False],
        })
        pathways = pd.DataFrame({
            "feature_id": ["F0", "F1", "F2", "F3"],
            "pathway_id": ["P1"] * 4,
            "pathway_name": ["All three sig"] * 4,
        })
        df, info = pathway_enrichment(linear, pathways, alpha=0.05)
        # k=3, M=4, N=10, n=3 -> P(X>=3) = C(4,3)/C(10,3) = 4/120 = 0.03333（超几何上尾含 k=3,4；M=4 so k max 3）
        expected = stats.hypergeom.sf(2, 10, 4, 3)
        self.assertAlmostEqual(float(df.loc[0, "pvalue"]), float(expected), places=10)
        self.assertEqual(df.loc[0, "pathway_id"], "P1")
        self.assertEqual(info["n_significant_features"], 3)

    def test_run_metabolomics_end_to_end_outputs_and_figure_numbers(self):
        counts, meta = _make_dataset(seed=5, n_features=24, n_per_group=8, true_de=6, with_qc=True)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            table = counts.copy()
            table.insert(0, "feature_id", table.index)
            tpath = tmp / "quant.tsv"
            opath = tmp / "obs.tsv"
            table.to_csv(tpath, sep="\t", index=False)
            meta.reset_index().to_csv(opath, sep="\t", index=False)
            # 注入 ~3% 缺失
            df = pd.read_csv(tpath, sep="\t")
            rng = np.random.default_rng(4)
            sample_cols = list(counts.columns)
            for r in range(1, df.shape[0]):
                for c in sample_cols:
                    if rng.random() < 0.03:
                        df.at[r, c] = np.nan
            df.to_csv(tpath, sep="\t", index=False)
            ratios = pd.DataFrame({"ratio_id": ["R1"], "numerator": ["M000"], "denominator": ["M001"]})
            ratios.to_csv(tmp / "ratios.tsv", sep="\t", index=False)
            pathways = pd.DataFrame({
                "feature_id": [f"M{i:03d}" for i in range(10)],
                "pathway_id": ["PW1"] * 10,
                "pathway_name": ["Pathway one"] * 10,
            })
            pathways.to_csv(tmp / "pathways.tsv", sep="\t", index=False)
            out = tmp / "out"
            res = run_metabolomics(tpath, opath, out, ratios_path=tmp / "ratios.tsv",
                                   pathways_path=tmp / "pathways.tsv", cv_folds=4, cv_repeats=1, seed=3)
            for fname in ("metabolomics.json", "metabolomics_report.md", "processed_matrix.tsv",
                          "qc_metrics.tsv", "differential_linear.tsv", "differential_ratio.tsv",
                          "plsda_cv.tsv", "pathways.tsv", "figures/pca.png", "figures/volcano.png",
                          "figures/data/volcano_data.tsv", "figures/data/pca_scores.tsv"):
                self.assertTrue((out / fname).exists(), msg=fname)
            saved = json.loads((out / "metabolomics.json").read_text(encoding="utf-8"))
            self.assertEqual(saved["input"]["n_qc_samples"], 4)
            self.assertEqual(saved["ratio"]["family"], "ratio")
            self.assertEqual(saved["pathways"]["n_pathways"], 1)
            # 图数据可核对：volcano_data.tsv 与 differential_linear.tsv 的 log2FC/p 完全一致
            lin = pd.read_csv(out / "differential_linear.tsv", sep="\t")
            vol = pd.read_csv(out / "figures/data/volcano_data.tsv", sep="\t")
            self.assertEqual(list(lin["feature_id"]), list(vol["feature_id"]))
            np.testing.assert_allclose(lin["log2FC"], vol["log2FC"], atol=1e-9)
            np.testing.assert_allclose(lin["pvalue"], vol["pvalue"], rtol=1e-12)
            # 处理矩阵无缺失、维度正确
            proc = pd.read_csv(out / "processed_matrix.tsv", sep="\t")
            self.assertFalse(proc.isna().any().any())
            self.assertEqual(proc.shape[0], saved["input"]["n_features_filtered"])
            # 报告里包含规则与章节
            report = (out / "metabolomics_report.md").read_text(encoding="utf-8")
            self.assertIn("线性模型家族", report)
            self.assertIn("PLS-DA", report)


if __name__ == "__main__":
    unittest.main()