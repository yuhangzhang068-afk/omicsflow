# 代谢组分析规则（OP 4.1–4.3，预登记）

写定日期：2026-12-16。本文件写在实现与运行**之前**；实测结果只追加在文末“实测后补充”，不回改阈值。

## 1. 输入（4.1）

- 定量表 TSV/CSV：首列 `feature_id`（代谢物 ID，不可重复）；其余列为样本的原始峰面积/强度（非负）。
  `0`、`NA`、`NaN`、空字符串按**缺失**处理（低于检测限）。
- 样本表 TSV：`sample`、`group` 两列；可选 `injection_order`（进样顺序，数值或可解析为数值）、
  `sample_type`（`QC`/`quality control`/`质控` 视为 QC 样本）、`batch` 等协变量列。
- 仅使用样本表中存在的样本；样本表样本必须都在定量表中。

## 2. 缺失值、QC 与归一化（4.1）

- 过滤：缺失比例 > 50% 的 feature 删除（`--max-missing 0.5` 可调）；过滤后为空报 `E_META_EMPTY`。
- 插补（在 log2 尺度，对 >0 的观测取 log2）：
  - `--impute knn`（默认，k=5）：对每个缺失单元格，选与该样本在“共同观测 feature”上欧氏距离最近的 5 个样本，
    取这些样本在该 feature 上 log2 值的加权平均（权重 `1/(d+1e-6)`）；共同观测不足 2 个或可用邻居 < 2 时回退为该 feature 观测中位数。
  - `--impute median`：用该 feature 的观测中位数（log2 尺度）填补后还原。
- QC 指标：
  - **CV%**：若 QC 样本 ≥ 2 个，对每个 feature 计算 QC 样本间的 `sd/mean×100`（原始尺度），
    并输出全样本 CV（`cv_all_pct`）；无 QC 时 `qc_cv_pct` 为空并给 `W_NO_QC_SAMPLES`。
  - **高变异 flag**：QC CV > 30%。
  - **漂移**：有 `injection_order` 时，对每个 feature 在 QC 样本（若 ≥3 个 QC，否则全部样本）计算
    log2 强度与进样顺序的 Spearman 相关 `rho` 与 p 值；`|rho| ≥ 0.50 且 p < 0.05` 记 `drift_flag`。
    同时给 log2 强度对进样顺序的 OLS 斜率 `drift_slope_log2_per_order`，以及整个观测顺序跨度上的
    变化百分比 `drift_pct = (2^(slope×range) − 1)×100`。
  - `--drift-correct`：默认关闭；开启时按 QC 拟合（无 QC 用全部样本）对 log2 强度减去 `slope×(order − median(order))`。
- 归一化（`--normalize pqn|none`，默认 pqn）：概率商归一化（PQN）——参考谱 = 每个 feature 在 QC 样本（若有 ≥3 个 QC）
  或全部样本上的中位数；每个样本取其与参考谱比值（仅参考谱 > 0 的 feature）的中位数作为商因子，整列除以商因子。
- 变换（`--transform log2|none`，默认 log2）：归一化后取 log2（0 用该 feature 最小正值的一半替代）。
- 多变量缩放（仅 PLS-DA 内部）：auto-scaling（均值 0、标准差 1），缩放参数**只在训练折**上计算。

## 3. 统计（4.2）

- **线性模型家族**：对每个 feature 的 log2 归一化值拟合 OLS `y ~ 1 + group + covariates`（`group` 为 reference/target 两组，
  covariates 由 `--covariates` 指定，分类协变量做哑变量）；对 group 系数做双侧 t 检验（自由度 n − 设计矩阵秩），
  家族 = 全部通过过滤的 feature；**家族内 BH FDR**，q < 0.05 判显著。
- **比值家族**：由 `--ratios` 文件（`ratio_id, numerator, denominator`）预定义；`log2(ratio) = log2(numerator) − log2(denominator)`
  （用归一化后的 log2 值相减）；同一 OLS 模型；家族 = 文件内全部比值；**家族内 BH FDR**，q < 0.05 判显著。
  未提供 `--ratios` 时比值家族不运行，并在结果中如实记 `status: "skipped"`。
- **PLS-DA 与交叉验证防泄漏**：
  - 编码：两组时 one-hot 为 2 列（或 1 列 target 指示）；多组 one-hot（本版只做两组）。
  - 外层：分层 K 折（默认 5 折）× R 次重复（默认 3 次，seed 默认 123）。
  - 每一折训练集内完成：auto-scaling 参数估计 → 可选 top-k 单变量特征选择（单因素 ANOVA F，默认不选）→
    内层 5 折 CV 选成分数（候选 1..3，按内层平衡准确率最高，平手取较小成分数）→ 用 sklearn `PLSRegression(n_components=...)` 拟合；
    测试折只用训练折得到的缩放、筛选与模型做预测。**外层测试折不参与任何参数、特征或成分选择。**
  - 指标：外层各折的平衡准确率（balanced accuracy）、两组灵敏度/特异度、汇总均值 ± 标准差；
    `cv_q2 = 1 − Σ(y−ŷ_cv)² / Σ(y−ȳ_train)²`（按 repeated CV 聚合的预测）；同时单独报告 in-sample 准确率（不混入 CV 指标）。
- **通路富集（4.3）**：由 `--pathways` 文件（`feature_id, pathway_id, pathway_name`，可选）定义通路；
  对线性模型家族显著 feature（q<0.05）做超几何检验（背景 = 全部测试 feature，单侧上尾），通路家族内 BH FDR，q<0.05 判显著；
  未提供通路文件时通路分析不运行并如实记录。不内置任何外部通路数据库（KEGG 等许可受限）。

## 4. 已知真值验证（`scripts/benchmark_metabolomics.py`，预登记）

- 模拟设计（seed 20261220 混合 / 20261221 纯 null）：
  - 120 个代谢物 × 24 个样本（12 vs 12，reference=A，target=B）+ 6 个 QC 样本（同一混合池，真实值 = 各组基准均值）。
  - 5 个共调控模块（每模块 24 个 feature）：基准强度 LogNormal(log(1e5), 0.5)（自然对数尺度），log2 强度再加模块潜变量与个体噪声；
    模块潜变量 ~ N(0, 0.25²)、个体噪声 ~ N(0, 0.25²)（log2 尺度，标准差 0.25，避免方差/标准差歧义）；还原为线性强度后乘随机样本因子（CV 15%）。
  - target 组 20 个强差异：10 个 log2FC=+1（2 倍）、10 个 −1（1/2）；其余 100 个不变。
  - 缺失值：5% 随机缺失（MCAR），同一 feature 最多缺 20% 样本；注入顺序 1..30，运行顺序与分组无关。
  - 比值家族：10 个预登记比值 = 5 个真差异（1 个上调 feature / 1 个下调 feature → |log2 ratio FC| = 2）+ 5 个 null（null/null）。
- 判定标准（α=0.05；线性/比值家族 BH q<0.05；PLS-DA 外层 5 折×3 次）：
  1. 缺失处理：所有 feature 缺失比例 < 50% 应全部保留；在人工留出的已知值上（额外 5% mask）我们的 KNN 插补 log2 RMSE 有限且 ≤ R `impute::impute.knn` 的 RMSE × 1.25（公开工具对照）。
  2. QC：中位 QC CV 在 10%–35% 之间；存在 ≥1 个漂移 flag 不设阈值（漂移检测仅报告）。
  3. 线性模型家族：强差异召回 ≥ 0.70；null FPR ≤ 0.10；方向正确率 ≥ 0.90；假发现比例 FDP ≤ 0.20（calls ≥ 5 时）。
  4. 比值家族：真差异比值召回 ≥ 0.70；null 比值 FPR ≤ 0.20。
  5. PLS-DA：混合数据外层 CV 平衡准确率均值 ≥ 0.80；纯 null 标签数据外层 CV 平衡准确率均值 ≤ 0.65（防泄漏检查），且该数据 in-sample 训练准确率单独报告。
- 全部达标才算 PASS；否则如实记 FAIL、不调整阈值、不换种子。

## 5. 与作者论文已知结果回归（4.2 验收）

作者论文的“207 项中 72 项”需要真实/未公开课题数据；按硬规则不读取课题真实数据、不交给任何模型。
该项标记为 `[~]`，由 Claude 本机执行或待作者提供可公开的汇总数字（不涉及原始数据）。

## 实测后补充

（待运行后追加。）
## 6. 实测后补充（2026-12-16，运行基准之后记录，不改预登记阈值）

- 环境：Python 3.13.9（numpy 2.5.5 / pandas 3.1.2 / scipy 1.18.1 / scikit-learn 1.10.0）；R 4.6.1，`impute` 1.86.0（GPL-2，只本机 Rscript 调用）。
- 基准 `scripts/benchmark_metabolomics.py`（seed 20261220/20261221）实测 **PASS**（约 1.6 秒；详见 `docs/BENCHMARK_METABOLOMICS.md` / `.json`）：
  - 120 feature 全部保留；QC 中位 CV 22.38%（区间 10–35%）；
  - 线性模型家族：调用 20，TP 20 / FP 0，召回 1.000、null FPR 0.000、方向 1.000、FDP 0.000；
  - 比值家族：调用 6，TP 5 / FP 1，召回 1.000、null FPR 0.200（恰在阈值边界）；
  - PLS-DA：混合数据 CV 平衡准确率 1.000，纯 null 数据 CV 0.506（≤0.65，未见泄漏）；top_k 在训练折内选择；
  - 通路（描述性）：PW_DE q 显著，仅该通路显著；
  - 公开工具对照：自写 OLS 与 R `lm` 的 p 最大绝对差 4.98e-14、log2FC 最大差同量级；自写 KNN（样本近邻）log2 RMSE 0.3744 vs R `impute::impute.knn`（feature 近邻）0.3105，比值 1.206 ≤1.25；PQN 因子与 R 独立计算最大相对差 4.95e-7（≤1e-6）。
- 实现细节说明（不改变预登记）：KNN 插补用样本近邻（与 R impute.knn 的 feature 近邻方向不同），因此不是逐值对照而是同数据留出 5% mask 上的 RMSE 对照；`--ratios`/`--pathways` 由用户提供，软件不内置任何通路库。
- **未验证**：与作者论文“207 项中 72 项”回归——无公开数字，按硬规则不读取真实课题数据；TODO 4.2 标 [~]，由 Claude 本机执行。真实代谢组的零膨胀、批次/协变量混杂、多组 PLS-DA、不同归一化方法比较均未在基准中覆盖。
