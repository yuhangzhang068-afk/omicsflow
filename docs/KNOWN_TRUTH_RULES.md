# 已知真值验证规则（预登记，OP 2.5）

> 本文件的判定标准在跑任何基准之前写定（2026-12-16，先于模拟脚本与运行）。脚本：
> `scripts/benchmark_known_truth.py`；实测结果：`docs/BENCHMARK_KNOWN_TRUTH.md`。阈值不针对结果调整。

## 数据（已知真值）

合成负二项计数矩阵，固定随机种子（`numpy.random.default_rng`）：

- 数据集 A（混合）：8,000 个基因 × 12 个样本（6 vs 6，两组各 6 个生物学重复）；真实差异基因 800 个：
  200 个 |log2FC| = 2.0（100 上调 / 100 下调）、300 个 |log2FC| = 1.0（150/150）、300 个 |log2FC| = 0.5（150/150）；
  其余 7,200 个为真实无差异（null）。
- 数据集 B（纯 null）：8,000 个基因 × 12 个样本，全部无差异（用来检查假阳性与 p 值校准）。
- 生成方式：基因基线均值 ~ LogNormal（涵盖低/中/高表达）；样本文库大小因子 ~ LogNormal（几何均值归一到 1）；
  基因离散度 = 0.02 + 1/均值 再乘一个 LogNormal 基因级噪声；组效应按真实 log2FC 乘到处理组均值上；
  计数 ~ NegativeBinomial(mean = 文库因子 × 组均值, dispersion)。
- 真值表（gene_id、true_log2fc、tier：strong/moderate/weak/null）由脚本生成并随结果保存。

## 判定指标（引擎：`omicsflow.engine_pydeseq2.run_differential`，主阈值 padj < 0.05；同时报告 0.1）

对数据集 A 的每个基因：显著 = padj < α；真阳 TP = 显著且真值非 null 且方向与真值一致；假阳 FP = 显著但真值为 null
（或方向相反，归入 FP 并单独计数）；假阴 FN = 真值非 null 但不显著。

| 指标 | 定义 |
|---|---|
| `recall_strong` | |log2FC| = 2.0 的真 DE 基因中被检出的比例 |
| `recall_moderate` | |log2FC| = 1.0 的真 DE 基因中被检出的比例 |
| `recall_weak` | |log2FC| = 0.5 的真 DE 基因中被检出的比例（仅报告） |
| `fpr_null` | 7,200 个真实 null 基因中被判显著的比例（数据集 A） |
| `fdp` | FP / (TP + FP)（数据集 A 中被判显著的基因里假阳占的比例） |
| `direction` | 被检出的真 DE 基因里 log2FC 方向与真值一致的比例 |
| `null_rejections` | 数据集 B（纯 null）中 padj < 0.05 的基因数 |
| `null_p_lt_005` | 数据集 B 中 pvalue < 0.05 的比例 |

## 通过标准（全部满足才算 PASS；任一不满足即 FAIL，不放行）

主阈值 α = 0.05：

| 标准 | 阈值 |
|---|---|
| `recall_strong`（|log2FC| = 2.0） | ≥ 0.90 |
| `recall_moderate`（|log2FC| = 1.0） | ≥ 0.60 |
| `fpr_null`（数据集 A 的 null 基因） | ≤ 0.010 |
| `fdp`（数据集 A 被判显著的基因里假阳比例） | ≤ 0.080 |
| `direction`（真 DE 被检出者的方向一致） | ≥ 0.95 |
| `null_rejections`（纯 null 数据集 B） | ≤ 5 个基因 |
| `null_p_lt_005`（纯 null 数据集 B 的 p < 0.05 比例） | ≤ 0.10 |

- 弱效应（|log2FC| = 0.5）不设通过阈值，只如实记录（6 vs 6、BH 0.05 下它本来就难检出）。
- 同时报告 α = 0.1 的数字，但判定以 α = 0.05 为准；任何指标不达标 → FAIL（不放行），并在结果文档里如实写明。
- 改阈值只能写进 `CHANGELOG.md` 并同步改本文件与单测；不得为通过结果调整。