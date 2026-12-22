# 16S 扩增子分析规则（OP 3.2–3.4，预登记）

写定日期：2026-12-16。本文件写在实现与运行**之前**；实测结果只追加在文末“实测后补充”，不回改阈值。
适用范围：`omicsflow amplicon`（16S/宏基因组物种计数表下游）与 `scripts/benchmark_amplicon.py`（合成菌群已知真值）。

## 1. 输入与过滤（3.2）

- 物种计数表 TSV：首列 `feature_id`；可选 `taxonomy` 列（原样带出）；其余列为样本原始计数（非负整数）。
- 样本表 TSV：含 `sample` 与 `group` 两列（可用 `--group-column` 改分组列名）；可选
  `control_type` / `sample_type` / `is_negative_control` 列。
- 过滤（先于 CLR、α/β 多样性、差异丰度）：保留同时满足
  **总计数 ≥ 10** 且 **在 ≥ 10% 的样本中检出（计数 > 0）** 的 feature（检出样本数至少 1）。
  过滤前后 feature 数写入结果 JSON；过滤后 0 个 feature 报 `E_AMPLICON_EMPTY`。
- CLR：伪计数 0.5，`clr(x_ij) = log(x_ij + 0.5) − mean_i log(x_ij + 0.5)`（样本内跨 feature 求均值）。

## 2. α / β 多样性、PERMANOVA、PERMDISP（3.2）

- α 多样性（过滤后原始计数，按样本）：Observed（检出 feature 数）、Shannon（自然对数）、
  Simpson（`1 − Σ p_i²`，p_i 为样本内相对丰度）；按组给均值与标准差。
- β 多样性距离（过滤后计数）：Bray-Curtis、Jaccard（二元，只看 >0）、Aitchison（CLR 后欧氏距离）。
- PERMANOVA：置换 999 次（固定 seed，默认 123），统计量 pseudo-F 与 R²，
  `p = (1 + #{F_perm ≥ F_obs}) / (permutations + 1)`；α = 0.05。
  单因素按分组（默认使用两组的样本；多组时对全部分组做总体检验，差异丰度仍只用 reference/target 两组的样本）。
- PERMDISP：对距离矩阵做 PCoA（仅取正特征值轴），计算各样本到所在组质心的欧氏距离，
  对“到质心距离”做单因素 ANOVA F 并同样用 999 次置换求 p；α = 0.05。
  若 PERMANOVA 显著且 PERMDISP 也显著，报告必须写明“组间差异可能由组内离散度不同驱动”。

## 3. 差异丰度多方法共识（3.2）

四个方法各自独立运行（R 侧通过 `scripts/amplicon/run_da_methods.R` 本机 `Rscript` 调用，不并入 OmicsFlow 代码）：

| 方法 | 包与版本 | 许可 | 设置 |
|---|---|---|---|
| ANCOM-BC2 | ANCOMBC 2.14.0 | Artistic-2.0 | `ancombc2(taxa_are_rows=TRUE, fix_formula="~ group", group="group", p_adj_method="BH", struc_zero=FALSE, pseudo_sens=FALSE)`，取 `lfc_group<target>`、`p_group<target>`、`q_group<target>` |
| MaAsLin2 | Maaslin2 1.26.0 | MIT + file LICENSE | `normalization="CLR"`, `transform="NONE"`, `analysis_method="LM"`, `reference="group,<reference>"`, BH q |
| LinDA | MicrobiomeStat 1.4 | GPL-3 | `linda(feature.dat=counts（feature × sample）, meta.dat=meta, formula="~ group", alpha=0.1, n.cores=1)`，取 `group<target>` 的 `log2FoldChange/pvalue/padj` |
| ALDEx2 | ALDEx2 1.44.0 | GPL (>= 3) | `aldex(counts, conditions, mc.samples=128, test="t", effect=TRUE, denom="all")`，取 `diff.btw`（效应）、`we.ep`（p）、`we.eBH`（q） |

- 每组样本数：R 侧不做额外过滤（Python 已按第 1 节过滤）；要求 reference 与 target 各至少 2 个样本，否则报 `E_AMPLICON_GROUP`。
- 显著：各方法 `q < 0.10`（`--alpha-da` 可改，默认 0.10）。
- 效应方向统一为“target 相对 reference”：`effect > 0` 记 `+`（target 高），`< 0` 记 `−`。
- 共识：**至少 2 个方法可用且显著，并且所有显著方法方向一致** → `consensus_significant = true`；
  ≥2 个显著但方向不一致 → 记 `direction_consistent = false`，不算共识阳性。
  某个方法运行失败时在 `da_methods.<method>.status` 记为 `failed` 并附错误摘要，**不用缺失方法凑数**；
  可用方法少于 2 个时 `consensus_significant` 全部为 false 并在结果里给出 `W_DA_METHODS_FEW` 警告。
- 输出：`amplicon.json`、`amplicon_report.md`、`alpha_diversity.tsv`、`permanova.tsv`、
  `differential_consensus.tsv`（含每方法 q 值与方向、consensus 列）、`da/<method>.tsv`。

## 4. 低生物量与污染提示（3.4，文案预登记）

触发规则与固定文案（写入 `warnings` 数组，同时在报告顶部列出；不因有警告而中止分析）：

1. **`W_NO_NEGATIVE_CONTROL`**：样本表中找不到阴性对照（`control_type` / `sample_type` / `group`
   的取值忽略大小写匹配 `neg`、`negative`、`blank`、`阴性`、`空白`、`nc`、`blank control`、`negative_control`，
   或 `is_negative_control` 为 `true/1/yes/是`）。
   文案：“未提供阴性对照（空白对照）：无法区分真实菌群信号与试剂/环境污染，所有物种检出与组间差异只能作为探索性结果，不应据此下强结论；建议补做采样空白与提取空白对照。”
2. **`W_LOW_BIOMASS`**：任一样本过滤前总读数 < 1000 reads 判为低生物量样本。
   文案：“以下样本总读数低于 1000 reads，属于低生物量样本，易受污染与随机波动影响：<样本列表>；相关样本的结果不应单独作为结论依据。”
3. **`W_CONTAMINATION_SUSPECTED`**：存在阴性对照时，某个 feature 在阴性对照中的平均相对丰度
   > 1% 且 ≥ 5 × 生物学样本（非对照）平均相对丰度。
   文案：“阴性对照中检测到高相对丰度或高于生物学样本的类群：<feature 列表>；疑似试剂/环境污染，建议剔除或去污染后重分析，不宜直接解释其组间差异。”
4. 没有阴性对照时，**不得**输出“未发现污染”之类结论；只有 `W_NO_NEGATIVE_CONTROL` 警示。

## 5. 已知真值验证（3.3，`scripts/benchmark_amplicon.py` 预登记）

- 模拟设计：60 个 feature；16 个样本（8 vs 8，reference=A，target=B）；
  基准相对丰度 ~ LogNormal(meanlog=0, sdlog=1.2) 归一化；深度 per sample ~ LogNormal(log(5000), sd=0.3)；
  target 组 20 个 feature 改变：10 个 log2FC = +1.5（4 倍）、10 个为 −1.5（1/4），其余 40 个不变；
  Gamma-Poisson（NB）抽样，离散度 dispersion = 0.05；seed = 20261218。
- 判定标准（α = 0.05 / α_DA = 0.10）：
  1. PERMANOVA（Bray-Curtis，999 置换）p < 0.05 且 R² ≥ 0.10；
  2. 相对丰度重建：每个样本 observed 与 true proportion 的 Spearman 相关均值 ≥ 0.90；true proportion ≥ 0.005 的 feature 的 `|log2(obs/true)|` 中位数 ≤ 0.5；
  3. 强差异真值 feature（20 个）的共识召回 ≥ 0.60；
  4. 不变 feature（40 个）的共识假阳性率 ≤ 0.05；
  5. 共识检出真阳性的方向正确率 ≥ 0.90；
  6. 若共识阳性数 ≥ 5，假发现比例（FP / calls）≤ 0.20。
- 另生成纯 null 数据集（seed = 20261219，无差异 feature）：共识假阳性率 ≤ 0.05 且显著共识数 ≤ 2。
- 全部达标才算 PASS；否则如实记 FAIL、不调整阈值/不换种子。

## 6. 与作者论文数字回归（3.2 验收）

仓库与共享目录内没有作者论文的 16S 数字或公开数据；按硬规则不读取真实/未发表数据。
该项如实记为“未验证：待作者提供可公开的论文数字（不涉及原始课题数据）”。

## 实测后补充

（2026-12-16，完成实现与首次运行后追加；未改动以上任何阈值。）

- **实现位置**：`omicsflow/amplicon.py`（过滤/CLR/α/β/PERMANOVA/PERMDISP/警示）、`scripts/amplicon/run_da_methods.R`（4 个 R 方法）、
  `scripts/benchmark_amplicon.py`（3.3 基准）、`tests/test_amplicon.py` 与 `tests/test_amplicon_truth.py`。
- **3.2 试跑（探针数据 30 taxa × 8 样本，4 vs 4）**：四个 R 方法均运行成功（约 5 秒）；共识逻辑与输出格式核对通过。
  修复过的实现问题：`linda` 的 `feature.dat` 方向必须是 feature × sample（最初传了转置，导致 feature 名变成 sample 名）；
  `linda` 参数是 `mean.abund.filter` 不是 `mean.filter`；ANCOMBC 2.14.0 的 `ancombc2` 无 `nproc` 参数、需 `meta_data`。
- **3.2 作者论文数字回归**：未验证——仓库与共享目录无公开的 16S 数字/数据，硬规则禁止读取真实课题数据；待作者提供可公开的数字后在
  “实测后补充”记录比对结果（不改上文预登记规则）。
- **3.3 已知真值**：按 §5 设计运行，**PASS**（10.5 秒，详见 `docs/BENCHMARK_AMPLICON.md` / `.json`）：
  PERMANOVA Bray-Curtis p=0.001、R²=0.4573；相对丰度 Spearman 均值 0.971、log2 偏差绝对值中位数 0.2364；
  强差异召回 1.000、方向正确率 1.000、不变 feature FPR 0.05（2/40，**恰在阈值边界**）、共识 FDP 0.0909（22 个共识阳性中 2 个假阳）；
  纯 null 数据集共识阳性 0 个、FPR 0.0。四个方法在两套数据上状态均为 ok。
- **实现细节记录**：Jaccard（二元）距离在全样本都检出同一批 taxa 时所有距离为 0，PERMANOVA F=0、p=1（数学上正确，不是错误；报告已自动加“Jaccard 距离说明”，避免误读为两组无差异）。
- **波次 3 收尾修正（2026-12-16）**：初版 PERMDISP 只用 PCoA 正特征轴算到组质心距离，与 `vegan::betadisper(type="centroid", bias.adjust=FALSE)` 不一致（Bray-Curtis 探针数据 F=2.4816 vs vegan 9.8728）。查明 vegan 使用 Lingoes 校正（正轴距离² − 负轴距离² 再开方），已改为同一做法，F 与 vegan 一致；这不是改阈值，只是修正实现以对齐参考实现。修正后不重跑 3.3 阈值结论（Lingoes 校正对其 PERMDISP 检验的 p 值影响已由 `scripts/benchmark_amplicon_vegan.py` 对照覆盖）。
- **与 vegan 数值对照（3.3 数据，60 taxa × 16 样本，999 置换）**：Bray-Curtis / Jaccard / Aitchison 三种距离上，PERMANOVA F 与 R² 完全一致（相对误差 0），PERMDISP F 完全一致（相对误差 0）；p 值因置换随机性，绝对差 ≤ 0.05（均在容差 0.10 内）。详见 `docs/BENCHMARK_AMPLICON_VEGAN.md` / `.json` 与测试 `tests/test_amplicon_vegan.py`。
- **3.4 状态**：警示规则与预登记文案已实现并写入 JSON/报告/Markdown；**文案尚未经作者审阅**（TODO 3.4 标记 `[~]`，待作者确认）。
- **3.1 状态**：上游 nf-core/ampliseq / DADA2 需要运行容器（Docker），按计划需作者批准；未运行、TODO 未勾。
