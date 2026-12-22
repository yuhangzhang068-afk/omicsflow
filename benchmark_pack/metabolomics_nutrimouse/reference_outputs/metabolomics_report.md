# 代谢组分析报告

## 警示与说明

- **W_NO_QC_SAMPLES**：没有或不足 2 个 QC 样本：无法计算 QC 样本 CV 与进样漂移，数据稳定性未评估。
- **W_NO_INJECTION_ORDER**：缺少 injection_order 或样本不足 3 个：未评估进样顺序漂移。
- **W_NO_RATIOS**：未提供 --ratios：比值家族未运行。
- **W_NO_PATHWAYS**：未提供 --pathways：通路富集未运行。

## 1. 输入与预处理

- 样本：40（生物学 40，QC 0）；分组 reference=wt，target=ppar；协变量：无
- feature：原始 21 → 过滤后 19（缺失比例 > 50% 删除 2 个）
- 缺失插补：knn（缺失单元格 97，涉及 feature 8）
- 归一化：pqn；变换：log2；漂移校正：否

## 2. QC：CV 与进样漂移

- QC 样本数：0；QC CV 中位数：None%（>30% 的 feature：0 个）
- 进样顺序漂移评估：False；漂移 flag 数：0

## 3. 线性模型家族（家族内 BH FDR）

- 测试 feature 19 个，样本 40；设计列：['Intercept', 'group']
- q < 0.05 显著：11 个（上调 5，下调 6）

## 4. 比值家族
- 未运行：未提供 --ratios；比值家族未运行

## 5. PLS-DA 交叉验证（防泄漏）

- 外层 5 折 × 1 次；CV 平衡准确率 0.95 ± 0.068465；灵敏度 0.9；特异度 1.0
- CV Q²：0.797067；in-sample 平衡准确率（仅参考，不计入 CV）：0.975

## 6. 通路富集
- 未运行：未提供 --pathways；通路富集未运行

## 7. 图与数值核对

每个图对应 `figures/data/` 下的 TSV（图中数值即该表数值）：
- pca：`figures/pca.png` ← `figures/data/pca_scores.tsv`
- volcano：`figures/volcano.png` ← `figures/data/volcano_data.tsv`
- qc_cv：`figures/qc_cv.png` ← `figures/data/qc_cv_top.tsv`

规则与阈值预登记：`docs/METABOLOMICS_RULES.md`。
