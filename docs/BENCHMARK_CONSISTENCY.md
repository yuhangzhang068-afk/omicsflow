# 引擎一致性对照实测（OP 2.3）

规则与阈值预先写定在 `docs/CONSISTENCY_RULES.md`（2026-12-16，先于实现与运行）；本文只记录实测数字，**没有为任何数据集调整阈值**。
实现：`omicsflow consistency`（`omicsflow/consistency.py` + `scripts/consistency/run_engine.R`）；R 包只作为本机独立工具调用，不并入本仓库。

环境：Python 3.13.9，PyDESeq2 0.7.0；R 4.6.1，DESeq2 1.52.0，edgeR 4.10.7（limma 3.68.5）。alpha = 0.1。

## 结论

| 数据集 | 对比 | 结论（预登记阈值） | 退出码 |
|---|---|---|---:|
| 演示数据：1,000 基因 × 6 样本 | `treatment_mCherry_hND6`（hND6 vs mCherry） | **FAIL（不放行）** | 3 |
| 规模数据：52,636 基因 × 12 样本（4 个 WT 样本被剔除的 nf-core 测试数据子集） | `treatment_Control_Treated`（Treated vs Control） | **FAIL（不放行）** | 3 |

两个数据集都没通过预登记的一致性阈值，按规则「不达标不放行」：OmicsFlow 的差异分析目前**不标为已验证/成熟**。
差异来自方法本身（独立过滤范围、filterByExpr 过滤、QL vs Wald 检验的功效差异），不是 PyDESeq2 的数值错误：
在共同检验基因上，PyDESeq2 与 DESeq2 的 log2FC Spearman/Pearson 都是 1.000，padj Spearman 为 1.000（演示）/ 0.971（规模）。

## 演示数据（1,000 基因 × 6 样本）

| 引擎 | 检验基因数（padj 非 NA） | 显著基因数（padj < 0.1） |
|---|---:|---:|
| PyDESeq2 | 977 | 5 |
| DESeq2 | 107 | 10 |
| edgeR | 669 | 1 |

| 引擎对 | common_frac | LFC Spearman | LFC Pearson | padj Spearman | 显著 A / B / 共同 | Jaccard | overlap | 方向一致 | 结论 | 未达标项 |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|---|
| PyDESeq2 vs DESeq2 | 0.110 | 1.000 | 1.000 | 1.000 | 4 / 10 / 4 | 0.400 | 1.000 | 1.000 | FAIL | common_frac, jaccard |
| PyDESeq2 vs edgeR | 0.667 | 0.991 | 0.997 | 0.220 | 5 / 1 / 1 | 0.200 | 1.000 | 1.000 | FAIL | common_frac, padj_spearman, jaccard |
| DESeq2 vs edgeR | 1.000 | 0.982 | 0.999 | 0.513 | 10 / 1 / 1 | 0.100 | 1.000 | 1.000 | FAIL | padj_spearman, jaccard |

差异来源：
- DESeq2 默认独立过滤在这个 1,000 基因子集上只保留 107 个基因（其余 padj 为 NA），BH 多重校正只在这 107 个检验上做 → 同样 padj < 0.1 的门槛下得到 10 个显著；PyDESeq2 的独立过滤实现保留 977 个 → 5 个显著。共同 107 个基因上两者 log2FC 与 padj 排序完全一致（Spearman 1.000），4 个 PyDESeq2 显著基因全部被 DESeq2 判显著，DESeq2 多出的 6 个是多重校正分母不同导致。
- edgeR 的 `filterByExpr` 保留 669 个基因，QL F 检验比 Wald 保守，只有 1 个显著；padj 排序与 DESeq2 家族相关 0.22 / 0.51（不同检验方法 + 不同检验基因集）。

## 规模数据（52,636 基因 × 12 样本，6 vs 6）

| 引擎 | 检验基因数（padj 非 NA） | 显著基因数（padj < 0.1） |
|---|---:|---:|
| PyDESeq2 | 10,219 | 45 |
| DESeq2 | 9,677 | 46 |
| edgeR | 14,151 | 0 |

| 引擎对 | common_frac | LFC Spearman | LFC Pearson | padj Spearman | 显著 A / B / 共同 | Jaccard | overlap | 方向一致 | 结论 | 未达标项 |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|---|
| PyDESeq2 vs DESeq2 | 0.947 | 1.000 | 1.000 | 0.971 | 44 / 46 / 44 | 0.957 | 1.000 | 1.000 | FAIL | common_frac |
| PyDESeq2 vs edgeR | 1.000 | 1.000 | 1.000 | 0.743 | 45 / 0 / 0 | 0.000 | 不适用 | 1.000 | FAIL | padj_spearman, jaccard |
| DESeq2 vs edgeR | 1.000 | 1.000 | 1.000 | 0.725 | 46 / 0 / 0 | 0.000 | 不适用 | 1.000 | FAIL | padj_spearman, jaccard |

差异来源：
- PyDESeq2 与 DESeq2 几乎一致：共同 9,677 个基因上 log2FC 相关 1.000、padj Spearman 0.971，PyDESeq2 的 45 个显著基因中 44 个也被 DESeq2 判显著（DESeq2 净多 2 个）。唯一未达标的是 `common_frac` = 9,677 / 10,219 = 0.947，低于 0.95：两者都做独立过滤，但过滤阈值估计方式不同，保留集合相差 542 / 4,897 个基因（另有少量 Cook's 距离置 NA）。
- edgeR 在这份数据上显著基因为 0（最小 padj 0.18；common dispersion 0.040、BCV 0.20、先验自由度中位数 2.05，QL F 检验非常保守；`filterByExpr` 保留 14,151 个基因）。它不认为任何基因在 FDR 0.1 下显著，与另外两个引擎（45 / 46 个）显著集合不重合 → Jaccard 0；padj 排序相关 0.74 / 0.73 仍高于阈值，效应量方向 100% 一致。
- 没有任何证据指向 PyDESeq2 实现错误：它与同模型的 DESeq2 在效应量与 p 值排序上几乎完全相同。

## 复现

```bash
.venv/bin/python -m omicsflow consistency \
  --counts omicsflow/datasets/demo/SRP254919.salmon.merged.gene_counts.top1000cov.tsv \
  --observations <演示项目的 work/inputs/observations.tsv> \
  --contrasts <演示项目的 work/inputs/contrasts.yaml> --out .cache/w2_consistency_demo
```

规模数据：`.cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv`（不入库；52,636 基因 × 24 样本，取 12 个样本，
`observations.tsv` 仅列 `sample,treatment`，Control 6 / Treated 6）。实测耗时：演示数据约 8 秒，规模数据 24.2 秒（含两端 R 进程启动）。