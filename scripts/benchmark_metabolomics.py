#!/usr/bin/env python3
"""Known-truth benchmark for metabolomics pipeline (OP 4.1–4.3).

Pre-registered design & criteria: docs/METABOLOMICS_RULES.md §4 (written before this ran).
Public-tool reference comparisons: R lm (OLS), impute::impute.knn, R-calculated PQN factors.
Usage: .venv/bin/python scripts/benchmark_metabolomics.py
Writes docs/BENCHMARK_METABOLOMICS.md and docs/BENCHMARK_METABOLOMICS.json.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from omicsflow.metabolomics import (  # noqa: E402
    filter_missing, impute_matrix, linear_models, load_metabolites, load_observations,
    normalize_and_transform, run_metabolomics,
)

SEED_MIXED = 20261220
SEED_NULL = 20261221
N_FEATURES = 120
N_PER_GROUP = 12
N_QC = 6
N_DE_EACH = 10
N_MODULES = 5
BASE_MEAN = 1e5
BASE_SD_LN = 0.5
MODULE_SD_LOG2 = 0.25
NOISE_SD_LOG2 = 0.25
SAMPLE_FACTOR_CV = 0.15
MISSING_RATE = 0.05
EXTRA_MASK_RATE = 0.05
ALPHA = 0.05


def simulate(seed: int, *, with_de: bool = True) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Return (raw with NaN missing, meta, truth, true_raw_no_missing)."""
    rng = np.random.default_rng(seed)
    n_bio = 2 * N_PER_GROUP
    n_total = n_bio + N_QC
    bio = [f"A{i}" for i in range(N_PER_GROUP)] + [f"B{i}" for i in range(N_PER_GROUP)]
    qc = [f"QC{i}" for i in range(N_QC)]
    samples = bio + qc
    rows = [{"sample": s, "group": "A" if i < N_PER_GROUP else "B",
             "injection_order": i + 1, "sample_type": "sample"} for i, s in enumerate(bio)]
    rows += [{"sample": s, "group": "QC", "injection_order": n_bio + k + 1,
              "sample_type": "QC"} for k, s in enumerate(qc)]
    meta = pd.DataFrame(rows).set_index("sample")

    base_l2 = rng.normal(np.log2(BASE_MEAN), BASE_SD_LN / np.log(2), N_FEATURES)
    modules = np.repeat(np.arange(N_MODULES), N_FEATURES // N_MODULES)
    latent = rng.normal(0, MODULE_SD_LOG2, (N_MODULES, n_total))
    noise = rng.normal(0, NOISE_SD_LOG2, (N_FEATURES, n_total))
    l2 = base_l2[:, None] + latent[modules] + noise
    true_lfc = np.zeros(N_FEATURES)
    if with_de:
        for i in range(N_DE_EACH):
            true_lfc[i] = 1.0
            l2[i, N_PER_GROUP:n_bio] += 1.0
        for i in range(N_DE_EACH, 2 * N_DE_EACH):
            true_lfc[i] = -1.0
            l2[i, N_PER_GROUP:n_bio] -= 1.0
    factors = rng.lognormal(0.0, SAMPLE_FACTOR_CV, n_total)
    raw_full = np.power(2.0, l2) * factors[None, :]
    raw_full_df = pd.DataFrame(raw_full, index=[f"M{i:03d}" for i in range(N_FEATURES)], columns=samples)

    raw = raw_full_df.copy()
    mask = rng.random(raw.shape) < MISSING_RATE
    # 每个 feature 最多缺 20% 样本（规则）
    max_missing = int(np.floor(0.20 * n_total))
    for i in range(N_FEATURES):
        idx = np.where(mask[i])[0]
        if len(idx) > max_missing:
            keep = rng.choice(idx, size=max_missing, replace=False)
            mask[i] = False
            mask[i, keep] = True
    raw_arr = raw.to_numpy(dtype=float, copy=True)
    raw_arr[mask] = np.nan
    raw = pd.DataFrame(raw_arr, index=raw_full_df.index, columns=samples)
    truth = pd.DataFrame({
        "feature_id": raw.index,
        "true_log2fc": true_lfc,
        "class": np.where(true_lfc > 0, "up_target", np.where(true_lfc < 0, "down_target", "null")),
    })
    return raw, meta, truth, raw_full_df


def make_ratios() -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = [
        ("R_true_1", "M000", "M010", 2.0), ("R_true_2", "M001", "M011", 2.0),
        ("R_true_3", "M012", "M002", -2.0), ("R_true_4", "M003", "M013", 2.0),
        ("R_true_5", "M014", "M004", -2.0),
        ("R_null_1", "M020", "M021", 0.0), ("R_null_2", "M022", "M023", 0.0),
        ("R_null_3", "M024", "M025", 0.0), ("R_null_4", "M026", "M027", 0.0),
        ("R_null_5", "M028", "M029", 0.0),
    ]
    ratios = pd.DataFrame([{"ratio_id": r[0], "numerator": r[1], "denominator": r[2]} for r in rows])
    truth = pd.DataFrame([{"ratio_id": r[0], "true_log2fc": r[3],
                           "class": "true" if r[3] != 0 else "null"} for r in rows])
    return ratios, truth


def make_pathways() -> pd.DataFrame:
    rows = []
    for i in range(20):
        rows.append({"feature_id": f"M{i:03d}", "pathway_id": "PW_DE", "pathway_name": "Planted DE module"})
    for k in range(5):
        start = 20 + k * 20
        for i in range(start, start + 20):
            rows.append({"feature_id": f"M{i:03d}", "pathway_id": f"PW_N{k+1}",
                         "pathway_name": f"Null pathway {k+1}"})
    return pd.DataFrame(rows)


def _write_inputs(d: Path, raw: pd.DataFrame, meta: pd.DataFrame) -> tuple[Path, Path]:
    d.mkdir(parents=True, exist_ok=True)
    table = raw.copy()
    table.insert(0, "feature_id", table.index)
    tpath, opath = d / "quant.tsv", d / "obs.tsv"
    table.to_csv(tpath, sep="\t", index=False, na_rep="")
    meta.reset_index().to_csv(opath, sep="\t", index=False)
    return tpath, opath


def _run_r(args: list[str]) -> None:
    script = ROOT / "scripts" / "metabolomics" / "reference_check.R"
    proc = subprocess.run(["Rscript", str(script)] + args, capture_output=True, text=True, timeout=1200)
    if proc.returncode != 0:
        raise RuntimeError("R reference failed: " + proc.stderr[-1000:])


def score_linear(linear: pd.DataFrame, truth: pd.DataFrame) -> dict:
    m = truth.merge(linear, on="feature_id", how="left")
    de = m[m["class"] != "null"]
    null = m[m["class"] == "null"]
    det = de[de["significant"].fillna(False).astype(bool)]
    tp = int(len(det))
    fp = int(null["significant"].fillna(False).astype(bool).sum())
    correct = int(((det["class"] == "up_target") & (det["log2FC"] > 0) |
                   (det["class"] == "down_target") & (det["log2FC"] < 0)).sum())
    calls = tp + fp
    return {
        "n_true_de": int(len(de)), "n_null": int(len(null)),
        "calls": calls, "true_positives": tp, "false_positives": fp,
        "recall": round(tp / len(de), 4), "fpr_null": round(fp / len(null), 4),
        "direction_accuracy": round(correct / tp, 4) if tp else None,
        "fdp": round(fp / calls, 4) if calls >= 5 else None,
    }


def score_ratio(ratio_out: pd.DataFrame, truth: pd.DataFrame) -> dict:
    m = truth.merge(ratio_out, on="ratio_id", how="left")
    true = m[m["class"] == "true"]
    null = m[m["class"] == "null"]
    det = true[true["significant"].fillna(False).astype(bool)]
    correct = int((np.sign(det["log2FC"]) == np.sign(det["true_log2fc"])).sum())
    tp = int(len(det))
    fp = int(null["significant"].fillna(False).astype(bool).sum())
    return {
        "n_true": int(len(true)), "n_null": int(len(null)),
        "calls": tp + fp, "true_positives": tp, "false_positives": fp,
        "recall": round(tp / len(true), 4), "fpr_null": round(fp / len(null), 4),
        "direction_accuracy": round(correct / tp, 4) if tp else None,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(ROOT / "docs"))
    parser.add_argument("--cache-dir", default=str(ROOT / ".cache" / "w4_meta_bench"))
    args = parser.parse_args()
    out_dir, cache = Path(args.out_dir), Path(args.cache_dir)
    started = time.time()

    raw_m, meta_m, truth_m, true_raw_m = simulate(SEED_MIXED, with_de=True)
    raw_n, meta_n, truth_n, _ = simulate(SEED_NULL, with_de=False)
    ratios_df, ratios_truth = make_ratios()
    pathways_df = make_pathways()

    work = cache / "mixed"
    tpath, opath = _write_inputs(work, raw_m, meta_m)
    ratios_df.to_csv(work / "ratios.tsv", sep="\t", index=False)
    pathways_df.to_csv(work / "pathways.tsv", sep="\t", index=False)
    res_m = run_metabolomics(tpath, opath, work / "out", ratios_path=work / "ratios.tsv",
                             pathways_path=work / "pathways.tsv", alpha=ALPHA, seed=123)
    linear_m = pd.read_csv(work / "out" / "differential_linear.tsv", sep="\t")
    ratio_m = pd.read_csv(work / "out" / "differential_ratio.tsv", sep="\t")
    lin_score = score_linear(linear_m, truth_m)
    ratio_score = score_ratio(ratio_m, ratios_truth)

    # 纯 null 数据集（PLS-DA 防泄漏用）
    work_n = cache / "null"
    tpath_n, opath_n = _write_inputs(work_n, raw_n, meta_n)
    res_n = run_metabolomics(tpath_n, opath_n, work_n / "out", alpha=ALPHA, seed=123)

    # ---- 公开工具对照 1：R lm p 值与 log2FC ----
    filtered, dropped = filter_missing(raw_m, 0.5)
    imputed, _ = impute_matrix(filtered, method="knn", k=5)
    processed, norm_info = normalize_and_transform(imputed, meta_m, "group", "pqn", "log2")
    bio_meta = meta_m.loc[meta_m["group"].isin(["A", "B"])]
    X, _, names, samples = linear_models.__globals__["_design_matrix"](bio_meta, "group", "A", "B", None)
    work.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(X, columns=names).to_csv(work / "lm_design.tsv", sep="\t", index=False)
    y_df = processed[samples].T
    y_df.to_csv(work / "lm_values.tsv", sep="\t", index=False)
    _run_r(["--mode", "lm", "--x", str(work / "lm_design.tsv"), "--y", str(work / "lm_values.tsv"),
            "--out", str(work / "r_lm.tsv")])
    r_lm = pd.read_csv(work / "r_lm.tsv", sep="\t")
    our_lm = linear_models(processed, bio_meta, "group", "A", "B", alpha=ALPHA)[0]
    cmp_lm = our_lm.merge(r_lm, on="feature_id", suffixes=("_ours", "_r"))

    # ---- 公开工具对照 2：KNN 插补 vs R impute::impute.knn ----
    rng = np.random.default_rng(SEED_MIXED + 7)
    mask_extra = (rng.random(raw_m.shape) < EXTRA_MASK_RATE) & raw_m.notna().to_numpy()
    masked = raw_m.copy()
    masked_arr = masked.to_numpy(dtype=float, copy=True)
    masked_arr[mask_extra] = np.nan
    masked = pd.DataFrame(masked_arr, index=raw_m.index, columns=raw_m.columns)
    filt_masked, _ = filter_missing(masked, 0.5)
    our_imp, _ = impute_matrix(filt_masked, method="knn", k=5)
    mt = masked.copy()
    mt.insert(0, "feature_id", mt.index)
    mt.to_csv(work / "knn_matrix.tsv", sep="\t", index=False, na_rep="")
    _run_r(["--mode", "knn", "--matrix", str(work / "knn_matrix.tsv"), "--out", str(work / "r_knn.tsv")])
    r_knn = pd.read_csv(work / "r_knn.tsv", sep="\t").set_index("feature_id")
    rows_idx, cols_idx = np.where(mask_extra)
    feats = list(raw_m.index)
    cols = list(raw_m.columns)
    true_vals = np.log2(true_raw_m.to_numpy(dtype=float)[rows_idx, cols_idx])
    our_vals = np.log2(our_imp.to_numpy(dtype=float)[rows_idx, cols_idx])
    r_vals = np.log2(r_knn.loc[[feats[i] for i in rows_idx], [cols[j] for j in cols_idx]].to_numpy(dtype=float).diagonal()
                     if False else np.array([r_knn.loc[feats[i], cols[j]] for i, j in zip(rows_idx, cols_idx)]))
    our_rmse = float(np.sqrt(np.mean((our_vals - true_vals) ** 2)))
    r_rmse = float(np.sqrt(np.mean((r_vals - true_vals) ** 2)))

    # ---- 公开工具对照 3：PQN 因子 ----
    imp_mt = imputed.copy()
    imp_mt.insert(0, "feature_id", imp_mt.index)
    imp_mt.to_csv(work / "pqn_matrix.tsv", sep="\t", index=False)
    qc_samples = [s for s in meta_m.index if meta_m.at[s, "group"] == "QC"]
    (work / "qc.txt").write_text("\n".join(qc_samples))
    _run_r(["--mode", "pqn", "--matrix", str(work / "pqn_matrix.tsv"), "--qc", str(work / "qc.txt"),
            "--out", str(work / "r_pqn.tsv")])
    r_pqn = pd.read_csv(work / "r_pqn.tsv", sep="\t").set_index("sample")["pqn_factor"]
    our_fac = pd.Series(norm_info["pqn_factors"])
    pqn_rel_diff = float(np.max(np.abs(our_fac.loc[r_pqn.index] - r_pqn) / r_pqn))

    # ---- 检查 ----
    mixed_pls = res_m["plsda"]["balanced_accuracy_mean"]
    null_pls = res_n["plsda"]["balanced_accuracy_mean"]
    qc_cv = res_m["qc"]["qc_cv_median_pct"]
    pw = pd.read_csv(work / "out" / "pathways.tsv", sep="\t") if (work / "out" / "pathways.tsv").exists() else None
    pw_de_p = float(pw.loc[pw["pathway_id"] == "PW_DE", "qvalue"].iloc[0]) if pw is not None and len(pw) else None
    lm_p_diff = float((cmp_lm["pvalue_ours"] - cmp_lm["pvalue_r"]).abs().max())
    lm_lfc_diff = float((cmp_lm["log2FC_ours"] - cmp_lm["log2FC_r"]).abs().max())

    checks = {
        "features_retained_all": {"value": len(dropped) == 0, "threshold": "all 120 retained (>50% missing filter)", "passed": len(dropped) == 0},
        "imputation_rmse_vs_r": {"value": {"ours": round(our_rmse, 4), "r_impute_knn": round(r_rmse, 4), "ratio": round(our_rmse / r_rmse, 4) if r_rmse > 0 else None, "n_masked": int(mask_extra.sum())}, "threshold": "ours <= 1.25 x R", "passed": bool(np.isfinite(our_rmse) and np.isfinite(r_rmse) and our_rmse <= 1.25 * r_rmse)},
        "qc_cv_median_in_range": {"value": qc_cv, "threshold": "[10, 35]", "passed": bool(qc_cv is not None and 10.0 <= qc_cv <= 35.0)},
        "linear_recall": {"value": lin_score["recall"], "threshold": ">= 0.70", "passed": lin_score["recall"] >= 0.70},
        "linear_fpr_null": {"value": lin_score["fpr_null"], "threshold": "<= 0.10", "passed": lin_score["fpr_null"] <= 0.10},
        "linear_direction_accuracy": {"value": lin_score["direction_accuracy"], "threshold": ">= 0.90", "passed": bool(lin_score["direction_accuracy"] is not None and lin_score["direction_accuracy"] >= 0.90)},
        "linear_fdp": {"value": lin_score["fdp"], "threshold": "<= 0.20 (calls>=5)", "passed": bool(lin_score["fdp"] is None or lin_score["fdp"] <= 0.20)},
        "ratio_recall": {"value": ratio_score["recall"], "threshold": ">= 0.70", "passed": ratio_score["recall"] >= 0.70},
        "ratio_fpr_null": {"value": ratio_score["fpr_null"], "threshold": "<= 0.20", "passed": ratio_score["fpr_null"] <= 0.20},
        "plsda_mixed_cv_ba": {"value": mixed_pls, "threshold": ">= 0.80", "passed": bool(mixed_pls is not None and mixed_pls >= 0.80)},
        "plsda_null_cv_ba": {"value": null_pls, "threshold": "<= 0.65 (leakage guard)", "passed": bool(null_pls is not None and null_pls <= 0.65)},
        "reference_lm_p": {"value": lm_p_diff, "threshold": "max abs diff <= 1e-6", "passed": lm_p_diff <= 1e-6},
        "reference_lm_lfc": {"value": lm_lfc_diff, "threshold": "max abs diff <= 1e-6", "passed": lm_lfc_diff <= 1e-6},
        "reference_pqn_factor": {"value": pqn_rel_diff, "threshold": "max rel diff <= 1e-6", "passed": pqn_rel_diff <= 1e-6},
    }
    for k in ("imputation_rmse_vs_r",):
        pass
    failures = [k for k, v in checks.items() if not v["passed"]]
    status = "PASS" if not failures else "FAIL"
    report = {
        "schema": "omicsflow.metabolomics_benchmark/1",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "seconds": round(time.time() - started, 2),
        "seeds": {"mixed": SEED_MIXED, "null": SEED_NULL},
        "design": {"n_features": N_FEATURES, "n_per_group": N_PER_GROUP, "n_qc": N_QC,
                   "n_de_each": N_DE_EACH, "alpha": ALPHA,
                   "module_sd_log2": MODULE_SD_LOG2, "noise_sd_log2": NOISE_SD_LOG2,
                   "missing_rate": MISSING_RATE, "extra_mask_rate": EXTRA_MASK_RATE},
        "linear": lin_score, "ratio": ratio_score,
        "plsda": {"mixed": res_m["plsda"], "null": res_n["plsda"]},
        "qc": res_m["qc"],
        "pathway": {"PW_DE_qvalue": pw_de_p,
                    "n_significant_pathways": int(res_m["pathways"].get("n_significant_pathways", 0))},
        "reference": {"lm_max_abs_p_diff": lm_p_diff, "lm_max_abs_log2fc_diff": lm_lfc_diff,
                      "knn_rmse_ours": round(our_rmse, 4), "knn_rmse_r": round(r_rmse, 4),
                      "pqn_max_rel_diff": pqn_rel_diff},
        "checks": checks, "failures": failures, "status": status,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "BENCHMARK_METABOLOMICS.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# 代谢组已知真值验证与公开工具对照（OP 4.1–4.3）", "",
        f"生成时间：{report['generated']}；耗时 {report['seconds']} 秒；规则预登记见 `docs/METABOLOMICS_RULES.md` §4。", "",
        f"**总结论：{status}**", "",
        "## 模拟设计", "",
        "- 120 个代谢物 × 24 个生物学样本（12 vs 12）+ 6 个 QC 样本；5 个共调控模块；20 个强差异（10 个 log2FC=+1，10 个=−1）；40 个 null",
        "- 模块潜变量与个体噪声 sd=0.25（log2 尺度），样本因子 CV 15%，缺失 5% MCAR（单 feature ≤20%）；另加 5% 人工 mask 用于插补对照",
        "- 10 个预登记比值（5 个真差异 |log2FC|=2，5 个 null）；6 条预登记通路（1 条含全部真 DE）",
        "- 混合数据 seed 20261220，纯 null 数据 seed 20261221；线性/比值家族 BH q<0.05；PLS-DA 外层 5 折×3 次",
        "", "## 结果", "", "| 检查 | 值 | 标准 | 结果 |", "|---|---|---|---|",
    ]
    for k, v in checks.items():
        val = v["value"]
        if isinstance(val, dict):
            val = json.dumps(val, ensure_ascii=False)
        lines.append(f"| {k} | {val} | {v['threshold']} | {'PASS' if v['passed'] else 'FAIL'} |")
    lines += [
        "", "## 细节", "",
        f"- 线性模型家族：调用 {lin_score['calls']}（TP {lin_score['true_positives']}，FP {lin_score['false_positives']}），"
        f"召回 {lin_score['recall']}、FPR {lin_score['fpr_null']}、方向 {lin_score['direction_accuracy']}、FDP {lin_score['fdp']}",
        f"- 比值家族：调用 {ratio_score['calls']}（TP {ratio_score['true_positives']}，FP {ratio_score['false_positives']}），"
        f"召回 {ratio_score['recall']}、FPR {ratio_score['fpr_null']}、方向 {ratio_score['direction_accuracy']}",
        f"- PLS-DA：混合数据 CV 平衡准确率 {mixed_pls}（in-sample {res_m['plsda']['in_sample_balanced_accuracy']}），"
        f"纯 null 数据 CV 平衡准确率 {null_pls}（in-sample {res_n['plsda']['in_sample_balanced_accuracy']}）",
        f"- 公开工具对照：R lm 的 p 最大差 {lm_p_diff:.2e}、log2FC 最大差 {lm_lfc_diff:.2e}；"
        f"KNN 插补 log2 RMSE 自写 {our_rmse:.4f} vs R impute::impute.knn {r_rmse:.4f}；PQN 因子最大相对差 {pqn_rel_diff:.2e}",
        f"- 通路结果（描述性）：PW_DE q={pw_de_p}；显著通路数 {report['pathway']['n_significant_pathways']}",
        "", "## 未验证项与说明", "",
        "- 与作者论文“207 项中 72 项”的回归**未验证**：无真实/公开数字，按硬规则不读取课题真实数据；标 [~] 由 Claude 本机执行或待作者提供可公开汇总数字。",
        "- 模拟只覆盖两组、平衡、强效应、无批次/协变量场景；未覆盖真实代谢组的零膨胀、批次效应与不同归一化方法比较。",
        "- PLS-DA 只做两组；多组 PLS-DA 未实现未验证。通路富集仅超几何检验，未与 GSEA/MSEA 类方法对照。",
        "", "## 复现", "", "```bash", ".venv/bin/python scripts/benchmark_metabolomics.py", "```", "",
    ]
    (out_dir / "BENCHMARK_METABOLOMICS.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"[metabolomics-truth] 总结论：{status}（{report['seconds']} 秒）")
    print(f"  linear: recall {lin_score['recall']} FPR {lin_score['fpr_null']} dir {lin_score['direction_accuracy']} FDP {lin_score['fdp']}")
    print(f"  ratio: recall {ratio_score['recall']} FPR {ratio_score['fpr_null']}")
    print(f"  PLS-DA: mixed {mixed_pls} null {null_pls} | QC CV median {qc_cv}%")
    print(f"  imputation RMSE ours {our_rmse:.4f} vs R {r_rmse:.4f}; lm p diff {lm_p_diff:.2e}; pqn diff {pqn_rel_diff:.2e}")
    if failures:
        print("  未达标：" + ", ".join(failures))
    return 0 if status == "PASS" else 3


if __name__ == "__main__":
    raise SystemExit(main())
