# 引擎一致性对照规则（预登记，OP 2.3）

> 本文件的阈值在跑任何数据集的对照之前写定（2026-12-16，先于实现与运行）。实现见
> `omicsflow/consistency.py` 的 `PAIR_RULES`，R 脚本在 `scripts/consistency/run_engine.R`。
> 对照三个引擎：OmicsFlow 默认的 **PyDESeq2 0.7.0**（Python）、**DESeq2 1.52.0**（R）、**edgeR 4.10.7**（R）。
> R 包是 LGPL-3 / GPL-2 许可，只作为本机独立工具由 `Rscript` 调用，不并入本仓库代码。

## 怎么比

同一计数矩阵、同一 observations.tsv、同一对比（reference → target）、同一 `alpha`（默认 0.1）：

- PyDESeq2：`omicsflow.engine_pydeseq2.run_differential`（Wald 检验，BH 校正）。
- DESeq2：`DESeqDataSetFromMatrix(~ group)` → `DESeq()` → `results(contrast = c("group", target, ref), alpha = alpha)`，默认参数（含独立过滤、Cook's 距离离群替换）。
- edgeR：`filterByExpr` → `calcNormFactors`（TMM）→ `estimateDisp` → `glmQLFit` → `glmQLFTest`，BH 校正。

## 指标（每个对比、每对引擎）

设 A、B 两个引擎，显著 = `padj < alpha`。

| 指标 | 定义 | 说明 |
|---|---|---|
| `common_frac` | 双方 padj 均非 NA 的基因数 / A 检验的基因数 | 防止"比的是被过滤掉后的子集" |
| `lfc_spearman` / `lfc_pearson` | 共同基因上 `log2FoldChange` 的 Spearman / Pearson 相关 | 效应量一致性 |
| `padj_spearman` | 共同基因上 `padj` 的 Spearman 相关 | 排序一致性 |
| `n_sig_a`, `n_sig_b`, `n_both` | 各自显著基因数与共同显著数 | |
| `jaccard` | `n_both / (n_sig_a + n_sig_b − n_both)` | 显著集合重合；双方都为 0 时记为"不适用" |
| `overlap` | `n_both / min(n_sig_a, n_sig_b)` | 较小集合被覆盖的比例；双方都为 0 时不适用 |
| `direction` | 两个引擎中任一显著的基因里，两者 log2FC 同号的比例 | 方向一致 |

## 阈值（全部满足才算 PASS）

| 指标 | PyDESeq2 vs DESeq2 | PyDESeq2 vs edgeR | DESeq2 vs edgeR |
|---|---|---|---|
| `common_frac` | ≥ 0.95 | ≥ 0.95 | ≥ 0.80 |
| `lfc_spearman` | ≥ 0.95 | ≥ 0.90 | ≥ 0.90 |
| `lfc_pearson` | ≥ 0.90 | ≥ 0.85 | ≥ 0.85 |
| `padj_spearman` | ≥ 0.90 | ≥ 0.80 | ≥ 0.80 |
| `jaccard`（有显著基因时） | ≥ 0.60 | ≥ 0.40 | ≥ 0.40 |
| `overlap`（有显著基因时） | ≥ 0.60 | ≥ 0.50 | ≥ 0.50 |
| `direction`（有显著基因时） | ≥ 0.95 | ≥ 0.90 | ≥ 0.90 |

- 一个对比的某一对引擎：任何一项不满足即该对 FAIL；一个数据集的所有对比、所有对都 PASS 才算 `consistency` 通过（退出码 0），否则退出码 3（"需人工"，不放行）。
- PyDESeq2–DESeq2 阈值更严：两者数学上是同一模型（负二项 + 对数链接 + Wald），差异应只来自实现细节（独立过滤、Cook's 距离、离群替换）。
- edgeR 用 TMM 标准化 + 经验贝叶斯 QL F 检验，与 Wald 检验不同，阈值相应放宽；差异来源需在报告里自动解释并列出仅单方显著的基因示例。
- 改阈值只能写进 `CHANGELOG.md` 并同步修改本文件与单测；不得为通过某个数据集单独调整。

## 结果在哪

- 每次运行的对照结果：`<out>/consistency.json` 与 `consistency_report.md`（CLI `omicsflow consistency` 生成，不入库）。
- 汇总实测数字：`docs/BENCHMARK_CONSISTENCY.md`。
## 实测后补充说明（2026-12-16，未改任何阈值）

- 边缘情形澄清：任一引擎显著基因为 0 时 `overlap` 无定义（分母为 0），记"不适用"；`jaccard` 记为 0 照常判不达标。
  首次在规模数据上运行时该情形触发了除零错误（`E_INTERNAL`），修复后重跑；阈值未动。
- 两个数据集的实测结果与结论（均 FAIL，不放行）见 `docs/BENCHMARK_CONSISTENCY.md`。
