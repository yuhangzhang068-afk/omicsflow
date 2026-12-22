# 代谢组已知真值验证与公开工具对照（OP 4.1–4.3）

生成时间：2026-12-16 11:58:21；耗时 1.56 秒；规则预登记见 `docs/METABOLOMICS_RULES.md` §4。

**总结论：PASS**

## 模拟设计

- 120 个代谢物 × 24 个生物学样本（12 vs 12）+ 6 个 QC 样本；5 个共调控模块；20 个强差异（10 个 log2FC=+1，10 个=−1）；40 个 null
- 模块潜变量与个体噪声 sd=0.25（log2 尺度），样本因子 CV 15%，缺失 5% MCAR（单 feature ≤20%）；另加 5% 人工 mask 用于插补对照
- 10 个预登记比值（5 个真差异 |log2FC|=2，5 个 null）；6 条预登记通路（1 条含全部真 DE）
- 混合数据 seed 20261220，纯 null 数据 seed 20261221；线性/比值家族 BH q<0.05；PLS-DA 外层 5 折×3 次

## 结果

| 检查 | 值 | 标准 | 结果 |
|---|---|---|---|
| features_retained_all | True | all 120 retained (>50% missing filter) | PASS |
| imputation_rmse_vs_r | {"ours": 0.3744, "r_impute_knn": 0.3105, "ratio": 1.2058, "n_masked": 174} | ours <= 1.25 x R | PASS |
| qc_cv_median_in_range | 22.3783 | [10, 35] | PASS |
| linear_recall | 1.0 | >= 0.70 | PASS |
| linear_fpr_null | 0.0 | <= 0.10 | PASS |
| linear_direction_accuracy | 1.0 | >= 0.90 | PASS |
| linear_fdp | 0.0 | <= 0.20 (calls>=5) | PASS |
| ratio_recall | 1.0 | >= 0.70 | PASS |
| ratio_fpr_null | 0.2 | <= 0.20 | PASS |
| plsda_mixed_cv_ba | 1.0 | >= 0.80 | PASS |
| plsda_null_cv_ba | 0.505556 | <= 0.65 (leakage guard) | PASS |
| reference_lm_p | 4.984901380566953e-14 | max abs diff <= 1e-6 | PASS |
| reference_lm_lfc | 4.997159578981614e-07 | max abs diff <= 1e-6 | PASS |
| reference_pqn_factor | 4.945608068121559e-07 | max rel diff <= 1e-6 | PASS |

## 细节

- 线性模型家族：调用 20（TP 20，FP 0），召回 1.0、FPR 0.0、方向 1.0、FDP 0.0
- 比值家族：调用 6（TP 5，FP 1），召回 1.0、FPR 0.2、方向 1.0
- PLS-DA：混合数据 CV 平衡准确率 1.0（in-sample 1.0），纯 null 数据 CV 平衡准确率 0.505556（in-sample 0.833333）
- 公开工具对照：R lm 的 p 最大差 4.98e-14、log2FC 最大差 5.00e-07；KNN 插补 log2 RMSE 自写 0.3744 vs R impute::impute.knn 0.3105；PQN 因子最大相对差 4.95e-07
- 通路结果（描述性）：PW_DE q=2.0365059099917005e-22；显著通路数 1

## 未验证项与说明

- 与作者论文“207 项中 72 项”的回归**未验证**：无真实/公开数字，按硬规则不读取课题真实数据；标 [~] 由 Claude 本机执行或待作者提供可公开汇总数字。
- 模拟只覆盖两组、平衡、强效应、无批次/协变量场景；未覆盖真实代谢组的零膨胀、批次效应与不同归一化方法比较。
- PLS-DA 只做两组；多组 PLS-DA 未实现未验证。通路富集仅超几何检验，未与 GSEA/MSEA 类方法对照。

## 复现

```bash
.venv/bin/python scripts/benchmark_metabolomics.py
```
